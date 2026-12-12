"""Restricted pure-Python AST evaluator for `.ftq` files (`S2` hardened).

Disallows imports, loops with unbounded `while`, lambdas, generators,
floating-point literals or calls, the `/` division operator, private/dunder
attribute access, recursion, and arbitrary-precision / sequence / string /
DAG-comparison DoS vectors.
"""

from __future__ import annotations

import ast
from dataclasses import dataclass
from typing import Any

from .units import (
    MAX_INT_BITS,
    MAX_RAT_STR_LEN,
    MAX_STR_LEN,
    Qubits,
    Rat,
    Rounds,
    Ticks,
    ceil_div,
    check_int_bits,
    exact_fraction,
    floor_div,
    format_int_capped,
    format_rat_capped,
    precheck_int_mul,
    precheck_int_pow,
    qubits,
    rat,
    rounds,
    rounds_to_ticks,
    ticks,
)

MAX_STEPS_DEFAULT = 200000
MAX_DEPTH_DEFAULT = 16
MAX_RANGE_LEN = 50000
MAX_ALLOC_ITEMS = 200000
MAX_INCLUDE_DEPTH = 4
MAX_TOTAL_INCLUDES = 16

_FORBIDDEN_NAMES = frozenset({
    "__import__",
    "__builtins__",
    "eval",
    "exec",
    "compile",
    "open",
    "globals",
    "locals",
    "vars",
    "dir",
    "getattr",
    "setattr",
    "delattr",
    "hasattr",
    "input",
    "print",
    "float",
    "complex",
    "type",
    "object",
    "super",
    "classmethod",
    "staticmethod",
    "property",
    "memoryview",
    "bytes",
    "bytearray",
})

_SAFE_METHODS: dict[type, frozenset[str]] = {
    str: frozenset({"upper", "lower", "strip", "lstrip", "rstrip", "split", "join", "startswith", "endswith", "replace"}),
    list: frozenset({"append", "extend", "copy"}),
    dict: frozenset({"get", "keys", "values", "items", "copy"}),
    Rat: frozenset({"to_json"}),
}


def _safe_floordiv(a: Any, b: Any) -> Any:
    if isinstance(a, (Ticks, Rounds, Qubits)) or isinstance(b, (Ticks, Rounds, Qubits)):
        raise ValueError("DIV-FORBIDDEN: '//' on clock/qubit objects requires integer helper")
    if isinstance(a, Rat) or isinstance(b, Rat):
        raise ValueError("DIV-FORBIDDEN: '//' on Rat forbidden; use integers")
    res = a // b
    if type(res) is int:
        check_int_bits(res, "floordiv")
    return res


def _safe_mod(a: Any, b: Any) -> Any:
    if isinstance(a, Rat) or isinstance(b, Rat):
        raise ValueError("INVALID-OP: '%' on Rat forbidden")
    res = a % b
    if type(res) is int:
        check_int_bits(res, "mod")
    return res


def _safe_pow(a: Any, b: Any) -> Any:
    if isinstance(b, bool) or type(b) is not int:
        raise ValueError(f"SANDBOX-LIMIT: exponent must be int, got {b!r}")
    if isinstance(a, Rat):
        return a ** b
    if isinstance(a, bool) or type(a) is not int:
        raise ValueError(f"INVALID-OP: '**' base must be int or Rat, got {a!r}")
    if b < 0 or b > 1024:
        raise ValueError(f"SANDBOX-LIMIT: int exponent must be in [0, 1024], got {b!r}")
    precheck_int_pow(a, b, label="int **")
    res = a ** b
    check_int_bits(res, "int **")
    return res


def _range_len_checked(args: list[Any], max_range: int = MAX_RANGE_LEN) -> int:
    if not (1 <= len(args) <= 3):
        raise ValueError(f"CALL-ERROR: range() expects 1-3 int args, got {len(args)}")
    for idx, a in enumerate(args):
        if isinstance(a, bool) or type(a) is not int:
            raise ValueError(f"INVALID-INT: range() arg[{idx}] must be int, got {a!r}")
        check_int_bits(a, f"range.arg[{idx}]")
    if len(args) == 1:
        start, stop, step = 0, args[0], 1
    elif len(args) == 2:
        start, stop, step = args[0], args[1], 1
    else:
        start, stop, step = args[0], args[1], args[2]
    if step == 0:
        raise ValueError("range() arg 3 must not be zero")
    if step > 0:
        n = 0 if stop <= start else (stop - start + step - 1) // step
    else:
        n = 0 if stop >= start else (start - stop + (-step) - 1) // (-step)
    if n > max_range:
        raise ValueError(f"SANDBOX-LIMIT: range length {n} > {max_range}")
    return n


@dataclass(frozen=True)
class _UserFunc:
    name: str
    args: ast.arguments
    body: list[ast.stmt]
    closure: dict[str, Any]


class _ReturnSignal(Exception):
    def __init__(self, value: Any):
        super().__init__()
        self.value = value


@dataclass(frozen=True)
class _BoundSandboxMethod:
    evaluator: _SandboxEvaluator
    obj: Any
    name: str

    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        return self.evaluator._invoke_bound_method(self.obj, self.name, list(args), kwargs)


class _FtqNamespace:
    """Frozen exported namespace from an included `.ftq` module."""

    def __init__(self, name: str, exports: dict[str, Any]) -> None:
        self._name = str(name)
        self._exports = dict(exports)

    def get_export(self, key: str) -> Any:
        if not isinstance(key, str) or key.startswith("_"):
            raise ValueError(f"SANDBOX-FORBIDDEN: private attribute {key!r} on module {self._name!r}")
        if key not in self._exports:
            raise ValueError(f"NAME-ERROR: module {self._name!r} has no export {key!r}")
        return self._exports[key]

    def __getitem__(self, key: str) -> Any:
        return self.get_export(key)

    def __repr__(self) -> str:
        return f"<ftq_module {self._name!r}>"


def _check_ident(name: str, where: str) -> None:
    if name in _FORBIDDEN_NAMES or name.startswith("__") or (name.startswith("_") and name != "_"):
        raise ValueError(f"SANDBOX-FORBIDDEN: identifier {name!r} forbidden in {where}")


def _validate_ast(tree: ast.Module) -> None:
    """Statically validate AST allow-list, zero-float/zero-div rules, and acyclic call graph."""
    allowed_nodes = (
        ast.Module,
        ast.Assign,
        ast.AugAssign,
        ast.AnnAssign,
        ast.If,
        ast.For,
        ast.FunctionDef,
        ast.Return,
        ast.Expr,
        ast.Assert,
        ast.Pass,
        ast.Constant,
        ast.Name,
        ast.Load,
        ast.Store,
        ast.List,
        ast.Tuple,
        ast.Dict,
        ast.ListComp,
        ast.DictComp,
        ast.comprehension,
        ast.Call,
        ast.keyword,
        ast.Attribute,
        ast.Subscript,
        ast.Slice,
        ast.BinOp,
        ast.UnaryOp,
        ast.BoolOp,
        ast.Compare,
        ast.IfExp,
        ast.JoinedStr,
        ast.FormattedValue,
        ast.Add,
        ast.Sub,
        ast.Mult,
        ast.FloorDiv,
        ast.Mod,
        ast.Pow,
        ast.UAdd,
        ast.USub,
        ast.Not,
        ast.And,
        ast.Or,
        ast.Eq,
        ast.NotEq,
        ast.Lt,
        ast.LtE,
        ast.Gt,
        ast.GtE,
        ast.In,
        ast.NotIn,
        ast.Is,
        ast.IsNot,
        ast.arguments,
        ast.arg,
    )

    fn_defs: dict[str, ast.FunctionDef] = {}
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            raise ValueError("SANDBOX-FORBIDDEN: imports are forbidden in FTQL")
        if isinstance(node, ast.Div):
            raise ValueError("DIV-FORBIDDEN: '/' operator is forbidden in FTQL; use rat(p, q) or '//'")
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            raise ValueError(f"FLOAT-FORBIDDEN: float literal {node.value!r} forbidden in FTQL")
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and len(node.value) > MAX_STR_LEN:
            raise ValueError(f"SANDBOX-LIMIT: string literal length {len(node.value)} > {MAX_STR_LEN}")
        if isinstance(node, ast.Constant) and type(node.value) is int:
            check_int_bits(node.value, "literal")
        if not isinstance(node, allowed_nodes):
            raise ValueError(f"SANDBOX-FORBIDDEN: unsupported AST construct {type(node).__name__}")
        if isinstance(node, ast.Attribute):
            if node.attr.startswith("_"):
                raise ValueError(f"SANDBOX-FORBIDDEN: private/dunder attribute {node.attr!r} forbidden")
        elif isinstance(node, ast.Name):
            _check_ident(node.id, "Name")
        elif isinstance(node, ast.FunctionDef):
            _check_ident(node.name, "FunctionDef")
            if node.decorator_list:
                raise ValueError("SANDBOX-FORBIDDEN: function decorators forbidden in FTQL")
            if node.args.vararg is not None or node.args.kwarg is not None or node.args.kwonlyargs or node.args.posonlyargs:
                raise ValueError("SANDBOX-FORBIDDEN: *args/**kwargs/kwonly/posonly args forbidden in FTQL")
            fn_defs[node.name] = node
        elif isinstance(node, ast.arg):
            _check_ident(node.arg, "arg")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            raise ValueError("DIV-FORBIDDEN: '/=' operator is forbidden in FTQL")
        elif isinstance(node, ast.FormattedValue):
            if node.format_spec is not None or node.conversion != -1:
                raise ValueError("SANDBOX-FORBIDDEN: format_spec and conversion flags forbidden in f-strings")

    call_edges: dict[str, set[str]] = {fname: set() for fname in fn_defs}
    for fname, fnode in fn_defs.items():
        for sub in ast.walk(fnode):
            if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name) and sub.func.id in fn_defs:
                call_edges[fname].add(sub.func.id)

    state: dict[str, int] = {}

    def _dfs(cur: str) -> None:
        st = state.get(cur, 0)
        if st == 1:
            raise ValueError(f"SANDBOX-LIMIT: recursive def cycle involving {cur!r} is forbidden")
        if st == 2:
            return
        state[cur] = 1
        for nxt in sorted(call_edges.get(cur, ())):
            _dfs(nxt)
        state[cur] = 2

    for fname in sorted(fn_defs):
        _dfs(fname)


class _SandboxEvaluator:
    def __init__(
        self,
        builtins_map: dict[str, Any],
        max_steps: int,
        max_depth: int,
        max_alloc: int,
        *,
        include_resolver: Any = None,
    ):
        self.max_steps = max_steps
        self.max_depth = max_depth
        self.max_alloc = max_alloc
        self.steps = 0
        self.alloc_items = 0
        self.depth = 0
        self.include_depth = 0
        self.total_includes = 0
        self.active_includes: list[str] = []
        self.include_resolver = include_resolver
        self.active_stack: list[str] = []
        self.builtins_map = dict(builtins_map)
        self._install_tracked_builtins()

    def _tick(self, cost: int = 1) -> None:
        self.steps += cost
        if self.steps > self.max_steps:
            raise ValueError(f"SANDBOX-LIMIT: exceeded step limit ({self.max_steps})")

    def _alloc(self, count: int) -> None:
        if count < 0:
            count = 0
        self.alloc_items += count
        if self.alloc_items > self.max_alloc:
            raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")

    def _check_hashable_key(self, key: Any, *, _depth: int = 0) -> None:
        self._tick(1)
        if _depth > 32:
            raise ValueError("SANDBOX-LIMIT: hashable key nesting depth > 32")
        if isinstance(key, str):
            self._tick(len(key) // 64)
            return
        if isinstance(key, tuple):
            for el in key:
                self._check_hashable_key(el, _depth=_depth + 1)
            return
        if isinstance(key, (int, bool, Rat, Ticks, Rounds, Qubits)) or key is None:
            return
        hash(key)

    def _safe_str_val(self, val: Any) -> str:
        if isinstance(val, str):
            res = val
        elif type(val) is int:
            res = format_int_capped(val, max_len=MAX_STR_LEN, label="str")
        elif isinstance(val, Rat):
            res = format_rat_capped(val, max_len=MAX_STR_LEN, label="str")
        elif isinstance(val, (bool, Ticks, Rounds, Qubits)) or val is None:
            res = str(val)
        elif isinstance(val, (list, tuple, dict)):
            # Serialize bounded containers safely via tracked pieces
            parts: list[str] = []
            self._format_container_str(val, parts, depth=0)
            res = "".join(parts)
        else:
            res = str(val)
        if len(res) > MAX_STR_LEN:
            raise ValueError(f"SANDBOX-LIMIT: string length {len(res)} > {MAX_STR_LEN}")
        self._tick(1 + len(res) // 64)
        self._alloc(len(res))
        return res

    def _format_container_str(self, val: Any, parts: list[str], depth: int) -> None:
        if depth > 16:
            raise ValueError("SANDBOX-LIMIT: container formatting depth > 16")
        self._tick(1)
        if isinstance(val, list):
            parts.append("[")
            for idx, el in enumerate(val):
                if idx > 0:
                    parts.append(", ")
                if isinstance(el, (list, tuple, dict)):
                    self._format_container_str(el, parts, depth + 1)
                elif isinstance(el, str):
                    parts.append(repr(el))
                else:
                    parts.append(self._safe_str_val(el))
            parts.append("]")
            return
        if isinstance(val, tuple):
            parts.append("(")
            for idx, el in enumerate(val):
                if idx > 0:
                    parts.append(", ")
                if isinstance(el, (list, tuple, dict)):
                    self._format_container_str(el, parts, depth + 1)
                elif isinstance(el, str):
                    parts.append(repr(el))
                else:
                    parts.append(self._safe_str_val(el))
            if len(val) == 1:
                parts.append(",")
            parts.append(")")
            return
        if isinstance(val, dict):
            parts.append("{")
            for idx, (k, v) in enumerate(val.items()):
                if idx > 0:
                    parts.append(", ")
                parts.append(repr(k) if isinstance(k, str) else self._safe_str_val(k))
                parts.append(": ")
                if isinstance(v, (list, tuple, dict)):
                    self._format_container_str(v, parts, depth + 1)
                elif isinstance(v, str):
                    parts.append(repr(v))
                else:
                    parts.append(self._safe_str_val(v))
            parts.append("}")

    def _iter_items_tracked(self, seq: Any, *, charge_alloc: bool = False) -> list[Any]:
        if isinstance(seq, range):
            n = _range_len_checked([seq.start, seq.stop, seq.step])
            if self.steps + n > self.max_steps:
                self._tick(self.max_steps - self.steps + 1)
            self._tick(n)
            out = list(seq)
            if charge_alloc:
                self._alloc(n)
            return out
        if isinstance(seq, dict):
            keys = list(seq.keys())
            n = len(keys)
            self._tick(n)
            if charge_alloc:
                self._alloc(n)
            return keys
        if isinstance(seq, str):
            n = len(seq)
            if self.steps + n > self.max_steps:
                self._tick(self.max_steps - self.steps + 1)
            self._tick(n)
            if charge_alloc:
                self._alloc(n)
            return list(seq)
        if isinstance(seq, (list, tuple)):
            n = len(seq)
            if self.steps + n > self.max_steps:
                self._tick(self.max_steps - self.steps + 1)
            self._tick(n)
            out = list(seq)
            if charge_alloc:
                self._alloc(n)
            return out
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported iterable type {type(seq).__name__}")

    def _safe_cmp_str(self, op: ast.cmpop, a: str, b: str) -> bool:
        la, lb = len(a), len(b)
        min_l = la if la < lb else lb
        pos = 0
        chunk = 1024
        while pos < min_l:
            end = min(min_l, pos + chunk)
            if a[pos:end] == b[pos:end]:
                self._tick(end - pos)
                pos = end
            else:
                for i in range(pos, end):
                    self._tick(1)
                    if a[i] != b[i]:
                        if isinstance(op, ast.Eq):
                            return False
                        if isinstance(op, ast.NotEq):
                            return True
                        if isinstance(op, (ast.Lt, ast.LtE)):
                            return a[i] < b[i]
                        if isinstance(op, (ast.Gt, ast.GtE)):
                            return a[i] > b[i]
        self._tick(1)
        if isinstance(op, ast.Eq):
            return la == lb
        if isinstance(op, ast.NotEq):
            return la != lb
        if isinstance(op, ast.Lt):
            return la < lb
        if isinstance(op, ast.LtE):
            return la <= lb
        if isinstance(op, ast.Gt):
            return la > lb
        if isinstance(op, ast.GtE):
            return la >= lb
        raise ValueError(f"SANDBOX-FORBIDDEN: comparator {type(op).__name__}")

    def _safe_cmp(self, op: ast.cmpop, left: Any, right: Any) -> bool:
        if isinstance(op, ast.Is):
            return left is right
        if isinstance(op, ast.IsNot):
            return left is not right
        if isinstance(op, ast.In):
            return self._safe_contains(left, right)
        if isinstance(op, ast.NotIn):
            return not self._safe_contains(left, right)

        if isinstance(left, str) and isinstance(right, str):
            return self._safe_cmp_str(op, left, right)

        if type(left) is list and type(right) is list or type(left) is tuple and type(right) is tuple:
            self._tick(1)
            la, lb = len(left), len(right)
            if isinstance(op, ast.Eq):
                if la != lb:
                    return False
                for x, y in zip(left, right):
                    if not self._safe_cmp(ast.Eq(), x, y):
                        return False
                return True
            if isinstance(op, ast.NotEq):
                if la != lb:
                    return True
                for x, y in zip(left, right):
                    if not self._safe_cmp(ast.Eq(), x, y):
                        return True
                return False
            for x, y in zip(left, right):
                if not self._safe_cmp(ast.Eq(), x, y):
                    return self._safe_cmp(op, x, y)
            return self._safe_cmp(op, la, lb)

        if isinstance(left, dict) and isinstance(right, dict):
            self._tick(1)
            if not isinstance(op, (ast.Eq, ast.NotEq)):
                raise TypeError(f"'<' not supported between instances of 'dict' and 'dict'")
            if len(left) != len(right):
                return isinstance(op, ast.NotEq)
            for k, v in left.items():
                self._tick(1)
                if k not in right or not self._safe_cmp(ast.Eq(), v, right[k]):
                    return isinstance(op, ast.NotEq)
            return isinstance(op, ast.Eq)

        self._tick(1)
        if isinstance(op, ast.Eq):
            return bool(left == right)
        if isinstance(op, ast.NotEq):
            return bool(left != right)
        if isinstance(op, ast.Lt):
            return bool(left < right)
        if isinstance(op, ast.LtE):
            return bool(left <= right)
        if isinstance(op, ast.Gt):
            return bool(left > right)
        if isinstance(op, ast.GtE):
            return bool(left >= right)
        raise ValueError(f"SANDBOX-FORBIDDEN: comparator {type(op).__name__}")

    def _safe_contains(self, item: Any, container: Any) -> bool:
        if isinstance(container, range):
            self._tick(1)
            rlen = _range_len_checked([container.start, container.stop, container.step])
            if rlen == 0:
                return False
            if isinstance(item, bool):
                n = 1 if item else 0
            elif type(item) is int:
                n = item
            elif isinstance(item, Rat):
                if item.value.denominator != 1:
                    return False
                n = item.value.numerator
            else:
                return False
            st, sp, step = container.start, container.stop, container.step
            if step > 0:
                return st <= n < sp and (n - st) % step == 0
            return sp < n <= st and (st - n) % (-step) == 0

        if isinstance(container, str):
            if not isinstance(item, str):
                raise ValueError("TYPE-ERROR: 'in <string>' requires string as left operand")
            self._tick(1 + len(container) // 64)
            return item in container

        if isinstance(container, dict):
            self._check_hashable_key(item)
            return item in container

        if isinstance(container, (list, tuple)):
            for el in container:
                if self._safe_cmp(ast.Eq(), item, el):
                    return True
            self._tick(1)
            return False

        raise ValueError(f"SANDBOX-FORBIDDEN: 'in' unsupported on {type(container).__name__}")

    def _apply_binop(self, op_type: type, left: Any, right: Any) -> Any:
        if op_type is ast.Mult:
            if isinstance(left, str) and type(right) is int:
                k = right if right > 0 else 0
                if len(left) > 0 and k > (MAX_STR_LEN // len(left) + 1):
                    raise ValueError(f"SANDBOX-LIMIT: string repetition exceeds MAX_STR_LEN ({MAX_STR_LEN})")
                n = len(left) * k
                if n > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: string repetition {n} > {MAX_STR_LEN}")
                self._alloc(n)
                return left * k
            if isinstance(right, str) and type(left) is int:
                k = left if left > 0 else 0
                if len(right) > 0 and k > (MAX_STR_LEN // len(right) + 1):
                    raise ValueError(f"SANDBOX-LIMIT: string repetition exceeds MAX_STR_LEN ({MAX_STR_LEN})")
                n = len(right) * k
                if n > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: string repetition {n} > {MAX_STR_LEN}")
                self._alloc(n)
                return k * right
            if isinstance(left, (list, tuple)) and type(right) is int:
                k = right if right > 0 else 0
                if k > self.max_alloc or len(left) * k > self.max_alloc - self.alloc_items:
                    raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")
                self._alloc(len(left) * k)
                return left * k
            if isinstance(right, (list, tuple)) and type(left) is int:
                k = left if left > 0 else 0
                if k > self.max_alloc or len(right) * k > self.max_alloc - self.alloc_items:
                    raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")
                self._alloc(len(right) * k)
                return k * right
            if type(left) is int and type(right) is int:
                precheck_int_mul(left, right, label="int '*'")
                res = left * right
                check_int_bits(res, "int '*'")
                return res
        elif op_type is ast.Add:
            if isinstance(left, str) and isinstance(right, str):
                n = len(left) + len(right)
                if n > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: string concat length {n} > {MAX_STR_LEN}")
                self._alloc(n)
                return left + right
            if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)):
                self._alloc(len(left) + len(right))
                return left + right
            if type(left) is int and type(right) is int:
                check_int_bits(left, "int '+' lhs")
                check_int_bits(right, "int '+' rhs")
                res = left + right
                check_int_bits(res, "int '+' result")
                return res
        elif op_type is ast.Sub:
            if type(left) is int and type(right) is int:
                check_int_bits(left, "int '-' lhs")
                check_int_bits(right, "int '-' rhs")
                res = left - right
                check_int_bits(res, "int '-' result")
                return res
        elif op_type is ast.FloorDiv:
            return _safe_floordiv(left, right)
        elif op_type is ast.Mod:
            return _safe_mod(left, right)
        elif op_type is ast.Pow:
            return _safe_pow(left, right)

        op_fn = _BIN_OPS.get(op_type)
        if op_fn is None:
            raise ValueError(f"SANDBOX-FORBIDDEN: binop {op_type.__name__} forbidden")
        if op_type in (ast.Add, ast.Sub, ast.Mult) and isinstance(left, int) and isinstance(right, int):
            li = int(left)
            ri = int(right)
            check_int_bits(li, f"binop {op_type.__name__} lhs")
            check_int_bits(ri, f"binop {op_type.__name__} rhs")
            if op_type is ast.Mult:
                precheck_int_mul(li, ri, label="int '*'")
        res = op_fn(left, right)
        if isinstance(res, int) and not isinstance(res, bool):
            check_int_bits(res, f"binop {op_type.__name__} result")
        elif isinstance(res, Rat):
            check_int_bits(res.value.numerator, f"binop {op_type.__name__} num")
            check_int_bits(res.value.denominator, f"binop {op_type.__name__} den")
        elif isinstance(res, (Qubits, Ticks, Rounds)):
            check_int_bits(res.value, f"binop {op_type.__name__} unit")
        return res

    def _safe_sorted(self, seq: Any, *, reverse: bool = False) -> list[Any]:
        items = self._iter_items_tracked(seq, charge_alloc=True)
        n = len(items)
        if n <= 1:
            return items
        # Iterative bottom-up merge sort with single pre-allocated scratch buffer (no O(n log n) alloc bloat)
        self._alloc(n)
        buf = [None] * n
        arr = items
        width = 1
        while width < n:
            for left in range(0, n, 2 * width):
                mid = min(left + width, n)
                right = min(left + 2 * width, n)
                if mid >= right:
                    for k in range(left, right):
                        buf[k] = arr[k]
                    continue
                # Fast adaptive check (Timsort-style single boundary compare)
                if not reverse:
                    in_order = self._safe_cmp(ast.LtE(), arr[mid - 1], arr[mid])
                else:
                    in_order = self._safe_cmp(ast.GtE(), arr[mid - 1], arr[mid])
                if in_order:
                    for k in range(left, right):
                        buf[k] = arr[k]
                    continue
                i, j, k = left, mid, left
                while i < mid and j < right:
                    if not reverse:
                        take_left = self._safe_cmp(ast.LtE(), arr[i], arr[j])
                    else:
                        take_left = self._safe_cmp(ast.GtE(), arr[i], arr[j])
                    if take_left:
                        buf[k] = arr[i]
                        i += 1
                    else:
                        buf[k] = arr[j]
                        j += 1
                    k += 1
                while i < mid:
                    buf[k] = arr[i]
                    i += 1
                    k += 1
                while j < right:
                    buf[k] = arr[j]
                    j += 1
                    k += 1
            arr, buf = buf, arr
            width *= 2
        return list(arr)

    def _invoke_bound_method(self, obj: Any, mname: str, pos_args: list[Any], kw_args: dict[str, Any]) -> Any:
        if kw_args:
            raise ValueError(f"CALL-ERROR: .{mname}() keyword arguments not supported")
        self._tick(1)
        if isinstance(obj, list):
            if mname == "append":
                self._alloc(1)
                return obj.append(*pos_args)
            if mname == "extend":
                items = self._iter_items_tracked(pos_args[0], charge_alloc=True) if pos_args else []
                return obj.extend(items)
            if mname == "copy":
                self._tick(len(obj))
                self._alloc(len(obj))
                return obj.copy(*pos_args)
        elif isinstance(obj, dict):
            if mname == "copy":
                self._tick(len(obj))
                self._alloc(len(obj))
                return obj.copy(*pos_args)
            if mname == "get":
                return obj.get(*pos_args)
            if mname == "keys":
                ks = list(obj.keys())
                self._tick(len(ks))
                self._alloc(len(ks))
                return ks
            if mname == "values":
                vs = list(obj.values())
                self._tick(len(vs))
                self._alloc(len(vs))
                return vs
            if mname == "items":
                its = list(obj.items())
                self._tick(len(its))
                self._alloc(len(its))
                return its
        elif isinstance(obj, str):
            if mname == "split":
                self._tick(1 + len(obj) // 16)
                res = obj.split(*pos_args)
                self._alloc(len(res))
                return res
            if mname == "join":
                if len(pos_args) != 1:
                    raise ValueError("CALL-ERROR: str.join() expects 1 argument")
                seq = self._iter_items_tracked(pos_args[0], charge_alloc=False)
                parts: list[str] = []
                total_len = 0
                sep_len = len(obj)
                for idx, el in enumerate(seq):
                    if not isinstance(el, str):
                        raise ValueError("TYPE-ERROR: str.join() elements must be str")
                    add_len = len(el) + (sep_len if idx > 0 else 0)
                    if total_len + add_len > MAX_STR_LEN:
                        raise ValueError(f"SANDBOX-LIMIT: str.join() exceeds MAX_STR_LEN ({MAX_STR_LEN})")
                    total_len += add_len
                    parts.append(el)
                self._alloc(total_len)
                return obj.join(parts)
            if mname == "replace":
                if len(pos_args) < 2 or len(pos_args) > 3:
                    raise ValueError("CALL-ERROR: str.replace() expects 2 or 3 arguments")
                old_s, new_s = pos_args[0], pos_args[1]
                if not isinstance(old_s, str) or not isinstance(new_s, str):
                    raise ValueError("TYPE-ERROR: str.replace() requires str arguments")
                self._tick(max(1, len(obj)))
                cnt = obj.count(old_s) if old_s else (len(obj) + 1)
                if len(pos_args) == 3:
                    c_arg = pos_args[2]
                    if not isinstance(c_arg, int):
                        raise ValueError("TYPE-ERROR: str.replace() count must be int")
                    c_int = int(c_arg)
                    if c_int >= 0:
                        cnt = min(cnt, c_int)
                out_len = len(obj) + cnt * (len(new_s) - len(old_s))
                if out_len > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: str.replace() exceeds MAX_STR_LEN ({MAX_STR_LEN})")
                self._alloc(out_len)
                return obj.replace(*pos_args)
            if mname in ("upper", "lower", "strip", "lstrip", "rstrip"):
                self._tick(1 + len(obj) // 16)
                res = getattr(obj, mname)(*pos_args)
                self._alloc(len(res))
                return res
            if mname in ("startswith", "endswith"):
                self._tick(1)
                return getattr(obj, mname)(*pos_args)
        elif isinstance(obj, Rat) and mname == "to_json":
            return obj.to_json(*pos_args)
        raise ValueError(f"SANDBOX-FORBIDDEN: method .{mname} on {type(obj).__name__} forbidden")

    def _install_tracked_builtins(self) -> None:
        ev = self

        def _t_len(obj: Any) -> int:
            ev._tick(1)
            if isinstance(obj, range):
                return _range_len_checked([obj.start, obj.stop, obj.step])
            return len(obj)

        def _t_range(*args: Any) -> range:
            ev._tick(1)
            _range_len_checked(list(args))
            return range(*args)

        def _t_sum(seq: Any, start: Any = 0) -> Any:
            acc = start
            for el in ev._iter_items_tracked(seq, charge_alloc=False):
                acc = ev._apply_binop(ast.Add, acc, el)
            return acc

        def _t_min(*args: Any) -> Any:
            if len(args) == 1:
                seq = ev._iter_items_tracked(args[0], charge_alloc=False)
                if not seq:
                    raise ValueError("min() arg is an empty sequence")
                best = seq[0]
                for el in seq[1:]:
                    if ev._safe_cmp(ast.Lt(), el, best):
                        best = el
                return best
            if not args:
                raise ValueError("min() expected at least 1 argument")
            best = args[0]
            for el in args[1:]:
                if ev._safe_cmp(ast.Lt(), el, best):
                    best = el
            return best

        def _t_max(*args: Any) -> Any:
            if len(args) == 1:
                seq = ev._iter_items_tracked(args[0], charge_alloc=False)
                if not seq:
                    raise ValueError("max() arg is an empty sequence")
                best = seq[0]
                for el in seq[1:]:
                    if ev._safe_cmp(ast.Gt(), el, best):
                        best = el
                return best
            if not args:
                raise ValueError("max() expected at least 1 argument")
            best = args[0]
            for el in args[1:]:
                if ev._safe_cmp(ast.Gt(), el, best):
                    best = el
            return best

        def _t_all(seq: Any) -> bool:
            for el in ev._iter_items_tracked(seq, charge_alloc=False):
                if not el:
                    return False
            return True

        def _t_any(seq: Any) -> bool:
            for el in ev._iter_items_tracked(seq, charge_alloc=False):
                if el:
                    return True
            return False

        def _t_sorted(seq: Any, *, reverse: bool = False) -> list[Any]:
            return ev._safe_sorted(seq, reverse=bool(reverse))

        def _t_list(seq: Any = ()) -> list[Any]:
            return ev._iter_items_tracked(seq, charge_alloc=True) if seq != () else []

        def _t_tuple(seq: Any = ()) -> tuple[Any, ...]:
            return tuple(ev._iter_items_tracked(seq, charge_alloc=True)) if seq != () else ()

        def _t_dict(*args: Any, **kwargs: Any) -> dict[Any, Any]:
            ev._tick(1)
            if not args:
                ev._alloc(len(kwargs))
                return dict(kwargs)
            if len(args) != 1:
                raise ValueError("dict() takes at most 1 positional argument")
            arg0 = args[0]
            if isinstance(arg0, dict):
                ev._tick(len(arg0))
                ev._alloc(len(arg0) + len(kwargs))
                d = dict(arg0)
                d.update(kwargs)
                return d
            items = ev._iter_items_tracked(arg0, charge_alloc=True)
            out_d: dict[Any, Any] = {}
            for pair in items:
                if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                    raise ValueError("dict() sequence element has length != 2")
                ev._check_hashable_key(pair[0])
                out_d[pair[0]] = pair[1]
            out_d.update(kwargs)
            ev._alloc(len(out_d))
            return out_d

        def _t_enumerate(seq: Any, start: int = 0) -> list[tuple[int, Any]]:
            if isinstance(start, bool) or type(start) is not int:
                raise ValueError("enumerate() start must be int")
            check_int_bits(start, "enumerate.start")
            items = ev._iter_items_tracked(seq, charge_alloc=True)
            return [(start + idx, el) for idx, el in enumerate(items)]

        def _t_zip(*seqs: Any) -> list[tuple[Any, ...]]:
            if not seqs:
                return []
            lists = [ev._iter_items_tracked(s, charge_alloc=False) for s in seqs]
            m = min(len(x) for x in lists)
            ev._alloc(m)
            return [tuple(lst[i] for lst in lists) for i in range(m)]

        def _t_str(val: Any = "") -> str:
            return ev._safe_str_val(val)

        def _t_int(val: Any = 0) -> int:
            ev._tick(1)
            if isinstance(val, (float, complex)):
                return _raise_float(val)
            if isinstance(val, str):
                from .units import _parse_signed_int_str
                return _parse_signed_int_str(val, max_bits=MAX_INT_BITS, label="int()")
            if isinstance(val, Rat):
                res = int(val.value)
                check_int_bits(res, "int(Rat)")
                return res
            res = int(val)
            check_int_bits(res, "int()")
            return res

        def _t_abs(val: Any) -> Any:
            ev._tick(1)
            if isinstance(val, (float, complex)):
                return _raise_float(val)
            res = abs(val)
            if type(res) is int:
                check_int_bits(res, "abs()")
            return res

        self.builtins_map.update({
            "len": _t_len,
            "range": _t_range,
            "sum": _t_sum,
            "min": _t_min,
            "max": _t_max,
            "all": _t_all,
            "any": _t_any,
            "sorted": _t_sorted,
            "list": _t_list,
            "tuple": _t_tuple,
            "dict": _t_dict,
            "enumerate": _t_enumerate,
            "zip": _t_zip,
            "str": _t_str,
            "int": _t_int,
            "abs": _t_abs,
            "include_ftq": ev._builtin_include,
        })

    def _builtin_include(self, path: Any, sha256: Any = None) -> _FtqNamespace:
        self._tick(1)
        if not isinstance(path, str) or not path:
            raise ValueError("CALL-ERROR: include_ftq(path, sha256) requires non-empty str path")
        if self.include_resolver is None:
            raise ValueError("SANDBOX-FORBIDDEN: include_ftq requires ir include_resolver")
        if self.include_depth >= MAX_INCLUDE_DEPTH:
            raise ValueError(f"SANDBOX-LIMIT: exceeded include_ftq max depth ({MAX_INCLUDE_DEPTH})")
        self.total_includes += 1
        if self.total_includes > MAX_TOTAL_INCLUDES:
            raise ValueError(f"SANDBOX-LIMIT: exceeded max total include_ftq calls ({MAX_TOTAL_INCLUDES})")
        with self.include_resolver(path, sha256) as (canon_id, inc_src):
            if canon_id in self.active_includes:
                raise ValueError(f"INCLUDE-CYCLE: cyclic include_ftq involving {canon_id!r}")
            try:
                inc_tree = ast.parse(inc_src, mode="exec")
            except SyntaxError as exc:
                raise ValueError(f"FTQL-SYNTAX-ERROR: {path}: {exc}") from exc
            _validate_ast(inc_tree)
            self.include_depth += 1
            self.active_includes.append(canon_id)
            try:
                inc_env = self.run_module(inc_tree)
            finally:
                self.active_includes.pop()
                self.include_depth -= 1
            exports = {
                k: v
                for k, v in inc_env.items()
                if not k.startswith("_") and k not in self.builtins_map
            }
            return _FtqNamespace(canon_id, exports)

    def run_module(self, tree: ast.Module) -> dict[str, Any]:
        env: dict[str, Any] = dict(self.builtins_map)
        for stmt in tree.body:
            self._exec_stmt(stmt, env, in_func=False)
        return env

    def _assign_target(self, target: ast.AST, val: Any, env: dict[str, Any]) -> None:
        if isinstance(target, ast.Name):
            _check_ident(target.id, "assignment")
            if target.id in self.builtins_map:
                raise ValueError(f"SANDBOX-FORBIDDEN: cannot overwrite builtin {target.id!r}")
            env[target.id] = val
            return
        if isinstance(target, (ast.Tuple, ast.List)):
            seq = self._iter_items_tracked(val, charge_alloc=False) if isinstance(val, (range, str, dict)) else list(val)
            if len(seq) != len(target.elts):
                raise ValueError(f"UNPACK-ERROR: expected {len(target.elts)} values, got {len(seq)}")
            for sub_t, sub_v in zip(target.elts, seq):
                self._assign_target(sub_t, sub_v, env)
            return
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported assignment target {type(target).__name__}")

    def _exec_stmt(self, stmt: ast.stmt, env: dict[str, Any], *, in_func: bool) -> None:
        self._tick()
        if isinstance(stmt, ast.Pass):
            return
        if isinstance(stmt, ast.Expr):
            self._eval_expr(stmt.value, env)
            return
        if isinstance(stmt, ast.Assign):
            val = self._eval_expr(stmt.value, env)
            for tgt in stmt.targets:
                self._assign_target(tgt, val, env)
            return
        if isinstance(stmt, ast.AnnAssign):
            if stmt.value is not None:
                val = self._eval_expr(stmt.value, env)
                self._assign_target(stmt.target, val, env)
            return
        if isinstance(stmt, ast.AugAssign):
            if not isinstance(stmt.target, ast.Name):
                raise ValueError("SANDBOX-FORBIDDEN: augmented assign requires variable name")
            if stmt.target.id in self.builtins_map:
                raise ValueError(f"SANDBOX-FORBIDDEN: cannot overwrite builtin {stmt.target.id!r}")
            cur = self._lookup(stmt.target.id, env)
            rhs = self._eval_expr(stmt.value, env)
            env[stmt.target.id] = self._apply_binop(type(stmt.op), cur, rhs)
            return
        if isinstance(stmt, ast.Assert):
            ok = self._eval_expr(stmt.test, env)
            if not ok:
                msg = self._eval_expr(stmt.msg, env) if stmt.msg is not None else "assert failed"
                raise ValueError(f"FTQL-ASSERT-FAILED: {msg}")
            return
        if isinstance(stmt, ast.If):
            cond = self._eval_expr(stmt.test, env)
            branch = stmt.body if cond else stmt.orelse
            for sub in branch:
                self._exec_stmt(sub, env, in_func=in_func)
            return
        if isinstance(stmt, ast.For):
            iterable = self._eval_expr(stmt.iter, env)
            seq = self._iter_items_tracked(iterable, charge_alloc=False)
            for item in seq:
                self._tick(1)
                self._assign_target(stmt.target, item, env)
                for sub in stmt.body:
                    self._exec_stmt(sub, env, in_func=in_func)
            if stmt.orelse:
                for sub in stmt.orelse:
                    self._exec_stmt(sub, env, in_func=in_func)
            return
        if isinstance(stmt, ast.FunctionDef):
            if stmt.name in self.builtins_map:
                raise ValueError(f"SANDBOX-FORBIDDEN: cannot redefine builtin {stmt.name!r}")
            env[stmt.name] = _UserFunc(
                name=stmt.name,
                args=stmt.args,
                body=list(stmt.body),
                closure=dict(env),
            )
            return
        if isinstance(stmt, ast.Return):
            if not in_func:
                raise ValueError("SANDBOX-FORBIDDEN: return outside function")
            val = self._eval_expr(stmt.value, env) if stmt.value is not None else None
            raise _ReturnSignal(val)
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported statement {type(stmt).__name__}")

    def _lookup(self, name: str, env: dict[str, Any]) -> Any:
        _check_ident(name, "lookup")
        if name not in env:
            raise ValueError(f"NAME-ERROR: undefined symbol {name!r}")
        return env[name]

    def _call_user_func(self, fn: _UserFunc, pos_args: list[Any], kw_args: dict[str, Any]) -> Any:
        if fn.name in self.active_stack:
            raise ValueError(f"SANDBOX-LIMIT: recursive call to {fn.name!r} forbidden")
        if self.depth >= self.max_depth:
            raise ValueError(f"SANDBOX-LIMIT: exceeded call depth {self.max_depth}")
        arg_names = [a.arg for a in fn.args.args]
        n_args = len(arg_names)
        defaults = fn.args.defaults
        n_req = n_args - len(defaults)
        if len(pos_args) > n_args:
            raise ValueError(f"CALL-ERROR: {fn.name}() takes {n_args} arguments, got {len(pos_args)}")
        bound: dict[str, Any] = dict(self.builtins_map)
        for k, v in fn.closure.items():
            if k not in self.builtins_map:
                bound[k] = v
        assigned_params: set[str] = set()
        for idx, val in enumerate(pos_args):
            pname = arg_names[idx]
            bound[pname] = val
            assigned_params.add(pname)
        for k, v in kw_args.items():
            if k not in arg_names:
                raise ValueError(f"CALL-ERROR: {fn.name}() got unexpected keyword {k!r}")
            if k in assigned_params:
                raise ValueError(f"CALL-ERROR: {fn.name}() got multiple values for {k!r}")
            bound[k] = v
            assigned_params.add(k)
        for idx in range(n_args):
            aname = arg_names[idx]
            if aname not in assigned_params:
                def_idx = idx - n_req
                if def_idx < 0:
                    raise ValueError(f"CALL-ERROR: {fn.name}() missing required argument {aname!r}")
                bound[aname] = self._eval_expr(fn.args.defaults[def_idx], fn.closure)
                assigned_params.add(aname)
        self.depth += 1
        self.active_stack.append(fn.name)
        try:
            for s in fn.body:
                self._exec_stmt(s, bound, in_func=True)
            return None
        except _ReturnSignal as ret:
            return ret.value
        finally:
            self.active_stack.pop()
            self.depth -= 1

    def _eval_comp_gens(self, gens: list[ast.comprehension], idx: int, env: dict[str, Any], emit_fn) -> None:
        if idx >= len(gens):
            emit_fn(env)
            return
        comp = gens[idx]
        if comp.is_async:
            raise ValueError("SANDBOX-FORBIDDEN: async comprehension forbidden")
        iterable = self._eval_expr(comp.iter, env)
        seq = self._iter_items_tracked(iterable, charge_alloc=False)
        for item in seq:
            self._tick(1)
            sub_env = dict(env)
            self._assign_target(comp.target, item, sub_env)
            if all(self._eval_expr(cond, sub_env) for cond in comp.ifs):
                self._eval_comp_gens(gens, idx + 1, sub_env, emit_fn)

    def _eval_expr(self, expr: ast.AST, env: dict[str, Any]) -> Any:
        self._tick()
        if isinstance(expr, ast.Constant):
            if isinstance(expr.value, (float, complex)):
                raise ValueError(f"FLOAT-FORBIDDEN: {expr.value!r}")
            return expr.value
        if isinstance(expr, ast.Name):
            return self._lookup(expr.id, env)
        if isinstance(expr, ast.List):
            res = [self._eval_expr(e, env) for e in expr.elts]
            self._alloc(len(res))
            return res
        if isinstance(expr, ast.Tuple):
            res = tuple(self._eval_expr(e, env) for e in expr.elts)
            self._alloc(len(res))
            return res
        if isinstance(expr, ast.Dict):
            out: dict[Any, Any] = {}
            for k_node, v_node in zip(expr.keys, expr.values):
                if k_node is None:
                    val = self._eval_expr(v_node, env)
                    if not isinstance(val, dict):
                        raise ValueError("DICT-UNPACK-ERROR: expected dict for **unpack")
                    for dk in self._iter_items_tracked(val, charge_alloc=False):
                        out[dk] = val[dk]
                else:
                    k_val = self._eval_expr(k_node, env)
                    self._check_hashable_key(k_val)
                    out[k_val] = self._eval_expr(v_node, env)
            self._alloc(len(out))
            return out
        if isinstance(expr, ast.ListComp):
            out_l: list[Any] = []
            def _emit(e_env: dict[str, Any]) -> None:
                out_l.append(self._eval_expr(expr.elt, e_env))
                self._alloc(1)
            self._eval_comp_gens(expr.generators, 0, env, _emit)
            return out_l
        if isinstance(expr, ast.DictComp):
            out_d: dict[Any, Any] = {}
            def _emit_d(e_env: dict[str, Any]) -> None:
                k_v = self._eval_expr(expr.key, e_env)
                self._check_hashable_key(k_v)
                v_v = self._eval_expr(expr.value, e_env)
                out_d[k_v] = v_v
                self._alloc(1)
            self._eval_comp_gens(expr.generators, 0, env, _emit_d)
            return out_d
        if isinstance(expr, ast.UnaryOp):
            val = self._eval_expr(expr.operand, env)
            if isinstance(expr.op, ast.UAdd):
                return +val
            if isinstance(expr.op, ast.USub):
                res = -val
                if type(res) is int:
                    check_int_bits(res, "int unary '-'")
                return res
            if isinstance(expr.op, ast.Not):
                return not val
            raise ValueError(f"SANDBOX-FORBIDDEN: unary op {type(expr.op).__name__}")
        if isinstance(expr, ast.BinOp):
            if isinstance(expr.op, ast.Div):
                raise ValueError("DIV-FORBIDDEN: '/' operator forbidden in FTQL")
            left = self._eval_expr(expr.left, env)
            right = self._eval_expr(expr.right, env)
            return self._apply_binop(type(expr.op), left, right)
        if isinstance(expr, ast.BoolOp):
            if isinstance(expr.op, ast.And):
                res: Any = True
                for val_n in expr.values:
                    res = self._eval_expr(val_n, env)
                    if not res:
                        return res
                return res
            if isinstance(expr.op, ast.Or):
                res = False
                for val_n in expr.values:
                    res = self._eval_expr(val_n, env)
                    if res:
                        return res
                return res
            raise ValueError("SANDBOX-FORBIDDEN: unknown BoolOp")
        if isinstance(expr, ast.Compare):
            left = self._eval_expr(expr.left, env)
            for op, cmp_node in zip(expr.ops, expr.comparators):
                right = self._eval_expr(cmp_node, env)
                if not self._safe_cmp(op, left, right):
                    return False
                left = right
            return True
        if isinstance(expr, ast.IfExp):
            cond = self._eval_expr(expr.test, env)
            return self._eval_expr(expr.body if cond else expr.orelse, env)
        if isinstance(expr, ast.Subscript):
            obj = self._eval_expr(expr.value, env)
            if isinstance(expr.slice, ast.Slice):
                lo = self._eval_expr(expr.slice.lower, env) if expr.slice.lower is not None else None
                hi = self._eval_expr(expr.slice.upper, env) if expr.slice.upper is not None else None
                step = self._eval_expr(expr.slice.step, env) if expr.slice.step is not None else None
                sl = slice(lo, hi, step)
                if isinstance(obj, (list, tuple, str, range)):
                    n_obj = _range_len_checked([obj.start, obj.stop, obj.step]) if isinstance(obj, range) else len(obj)
                    s_a, s_b, s_c = sl.indices(n_obj)
                    n_out = _range_len_checked([s_a, s_b, s_c], max_range=max(MAX_RANGE_LEN, self.max_alloc))
                    if isinstance(obj, str) and n_out > MAX_STR_LEN:
                        raise ValueError(f"SANDBOX-LIMIT: str slice length {n_out} > {MAX_STR_LEN}")
                    self._tick(max(1, n_out))
                    self._alloc(n_out if not isinstance(obj, range) else 1)
                return obj[sl]
            key = self._eval_expr(expr.slice, env)
            return obj[key]
        if isinstance(expr, ast.Attribute):
            if expr.attr.startswith("_"):
                raise ValueError(f"SANDBOX-FORBIDDEN: private attribute {expr.attr!r}")
            obj = self._eval_expr(expr.value, env)
            allowed = _SAFE_METHODS.get(type(obj))
            if allowed and expr.attr in allowed:
                return _BoundSandboxMethod(self, obj, expr.attr)
            if isinstance(obj, _FtqNamespace):
                self._tick(1)
                return obj.get_export(expr.attr)
            if isinstance(obj, (Ticks, Rounds, Qubits)) and expr.attr in ("count", "kappa"):
                return getattr(obj, expr.attr)
            raise ValueError(f"SANDBOX-FORBIDDEN: attribute access .{expr.attr} on {type(obj).__name__} forbidden")
        if isinstance(expr, ast.Call):
            fn_obj = self._eval_expr(expr.func, env)
            pos_args: list[Any] = [self._eval_expr(a, env) for a in expr.args]
            kw_args: dict[str, Any] = {}
            for kw in expr.keywords:
                if kw.arg is None:
                    dval = self._eval_expr(kw.value, env)
                    if not isinstance(dval, dict):
                        raise ValueError("CALL-ERROR: **kwargs must be a dict")
                    kw_args.update(dval)
                else:
                    kw_args[kw.arg] = self._eval_expr(kw.value, env)
            if isinstance(fn_obj, _UserFunc):
                return self._call_user_func(fn_obj, pos_args, kw_args)
            if isinstance(fn_obj, _BoundSandboxMethod):
                return fn_obj(*pos_args, **kw_args)
            if callable(fn_obj):
                return fn_obj(*pos_args, **kw_args)
            raise ValueError(f"CALL-ERROR: object of type {type(fn_obj).__name__} is not callable")
        if isinstance(expr, ast.JoinedStr):
            parts: list[str] = []
            total_len = 0
            for val_n in expr.values:
                if isinstance(val_n, ast.Constant):
                    ps = self._safe_str_val(val_n.value)
                elif isinstance(val_n, ast.FormattedValue):
                    if val_n.format_spec is not None or val_n.conversion != -1:
                        raise ValueError("SANDBOX-FORBIDDEN: format_spec and conversion flags forbidden in f-strings")
                    ps = self._safe_str_val(self._eval_expr(val_n.value, env))
                else:
                    raise ValueError("SANDBOX-FORBIDDEN: invalid f-string component")
                total_len += len(ps)
                if total_len > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: formatted f-string length {total_len} > {MAX_STR_LEN}")
                parts.append(ps)
            return "".join(parts)
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported expression {type(expr).__name__}")


_BIN_OPS = {
    ast.Add: lambda a, b: a + b,
    ast.Sub: lambda a, b: a - b,
    ast.Mult: lambda a, b: a * b,
    ast.FloorDiv: _safe_floordiv,
    ast.Mod: _safe_mod,
    ast.Pow: _safe_pow,
}


def _safe_builtins(extra_api: dict[str, Any]) -> dict[str, Any]:
    base: dict[str, Any] = {
        "True": True,
        "False": False,
        "None": None,
        "len": len,
        "range": range,
        "min": min,
        "max": max,
        "sum": sum,
        "abs": abs,
        "sorted": sorted,
        "enumerate": enumerate,
        "zip": zip,
        "all": all,
        "any": any,
        "int": int,
        "str": str,
        "bool": bool,
        "list": list,
        "dict": dict,
        "tuple": tuple,
        "ceil_div": ceil_div,
        "floor_div": floor_div,
        "rat": rat,
        "ticks": ticks,
        "rounds": rounds,
        "rounds_to_ticks": rounds_to_ticks,
        "qubits": qubits,
    }
    base.update(extra_api)
    return base


def _raise_float(val: Any) -> int:
    raise ValueError(f"FLOAT-FORBIDDEN: float argument {val!r} forbidden")


def eval_ftq_source(
    source_text: str,
    *,
    extra_api: dict[str, Any] | None = None,
    max_steps: int = MAX_STEPS_DEFAULT,
    max_depth: int = MAX_DEPTH_DEFAULT,
    max_alloc: int = MAX_ALLOC_ITEMS,
    return_env: bool = False,
    include_resolver: Any = None,
) -> dict[str, Any]:
    """Parse, statically sandbox-check, and deterministically evaluate an FTQL `.ftq` program."""
    if not isinstance(source_text, str):
        raise ValueError("FTQL source must be text")
    try:
        tree = ast.parse(source_text, mode="exec")
    except SyntaxError as exc:
        raise ValueError(f"FTQL-SYNTAX-ERROR: {exc}") from exc
    _validate_ast(tree)
    builtins_map = _safe_builtins(extra_api or {})
    ev = _SandboxEvaluator(
        builtins_map,
        max_steps=max_steps,
        max_depth=max_depth,
        max_alloc=max_alloc,
        include_resolver=include_resolver,
    )
    env = ev.run_module(tree)
    if return_env:
        return env
    if "ENTRY" not in env:
        raise ValueError("FTQL-MISSING-ENTRY: .ftq script must bind top-level ENTRY = entry(...)")
    entry_obj = env["ENTRY"]
    if not isinstance(entry_obj, dict) or entry_obj.get("_ftql_kind") != "entry":
        raise ValueError("FTQL-INVALID-ENTRY: top-level ENTRY must be constructed via entry(...)")
    return entry_obj
