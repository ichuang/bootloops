"""Hermetic, zero-float, resource-bounded AST sandbox interpreter for `.ftq` files."""

from __future__ import annotations

import ast
from dataclasses import dataclass
from typing import Any

from .units import Rat, Ticks, Rounds, Qubits

MAX_STEPS_DEFAULT = 200000
MAX_DEPTH_DEFAULT = 16
MAX_RANGE_LEN = 50000
MAX_ALLOC_ITEMS = 200000

_FORBIDDEN_NAMES = frozenset({
    "__import__",
    "__builtins__",
    "open",
    "eval",
    "exec",
    "compile",
    "getattr",
    "setattr",
    "delattr",
    "hasattr",
    "type",
    "object",
    "vars",
    "dir",
    "globals",
    "locals",
    "breakpoint",
    "input",
    "print",
    "super",
    "memoryview",
    "bytearray",
    "bytes",
    "complex",
    "float",
})

_SAFE_METHODS: dict[type, frozenset[str]] = {
    str: frozenset({"upper", "lower", "strip", "lstrip", "rstrip", "split", "join", "startswith", "endswith", "replace"}),
    list: frozenset({"append", "extend", "copy"}),
    dict: frozenset({"get", "keys", "values", "items", "copy"}),
    Rat: frozenset({"to_json"}),
}

_BIN_OPS = {
    ast.Add: lambda a, b: a + b,
    ast.Sub: lambda a, b: a - b,
    ast.Mult: lambda a, b: a * b,
    ast.FloorDiv: lambda a, b: _safe_floordiv(a, b),
    ast.Mod: lambda a, b: _safe_mod(a, b),
    ast.Pow: lambda a, b: _safe_pow(a, b),
}


def _safe_floordiv(a: Any, b: Any) -> Any:
    if isinstance(a, bool) or isinstance(b, bool) or type(a) is not int or type(b) is not int:
        raise ValueError(f"INVALID-OP: '//' requires exact integer operands, got ({a!r}, {b!r})")
    if b == 0:
        raise ZeroDivisionError("integer division by zero")
    return a // b


def _safe_mod(a: Any, b: Any) -> Any:
    if isinstance(a, bool) or isinstance(b, bool) or type(a) is not int or type(b) is not int:
        raise ValueError(f"INVALID-OP: '%' requires exact integer operands, got ({a!r}, {b!r})")
    if b == 0:
        raise ZeroDivisionError("integer modulo by zero")
    return a % b


def _safe_pow(a: Any, b: Any) -> Any:
    if isinstance(b, bool) or type(b) is not int or b < 0 or b > 1024:
        raise ValueError(f"SANDBOX-LIMIT: exponent must be int in [0, 1024], got {b!r}")
    if isinstance(a, bool) or not isinstance(a, (int, Rat)):
        raise ValueError(f"INVALID-OP: '**' base must be int or Rat, got {a!r}")
    return a ** b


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

    # Enforce acyclic function call graph (no direct or mutual recursion)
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
    def __init__(self, builtins_map: dict[str, Any], max_steps: int, max_depth: int, max_alloc: int):
        self.builtins_map = builtins_map
        self.max_steps = max_steps
        self.max_depth = max_depth
        self.max_alloc = max_alloc
        self.steps = 0
        self.alloc_items = 0
        self.depth = 0
        self.active_stack: list[str] = []

    def _tick(self, cost: int = 1) -> None:
        self.steps += cost
        if self.steps > self.max_steps:
            raise ValueError(f"SANDBOX-LIMIT: exceeded step limit ({self.max_steps})")

    def _alloc(self, count: int) -> None:
        self.alloc_items += count
        if self.alloc_items > self.max_alloc:
            raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")

    def _track_seq_op(self, op_type: type, left: Any, right: Any) -> None:
        if op_type is ast.Mult:
            if isinstance(left, (list, tuple, str)) and type(right) is int:
                n = len(left) * right if right > 0 else 0
                if right > self.max_alloc or n > self.max_alloc - self.alloc_items:
                    raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")
                self._alloc(n)
            elif isinstance(right, (list, tuple, str)) and type(left) is int:
                n = len(right) * left if left > 0 else 0
                if left > self.max_alloc or n > self.max_alloc - self.alloc_items:
                    raise ValueError(f"SANDBOX-LIMIT: exceeded allocation limit ({self.max_alloc})")
                self._alloc(n)
        elif op_type is ast.Add:
            if isinstance(left, (list, tuple, str)) and isinstance(right, (list, tuple, str)):
                self._alloc(len(left) + len(right))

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
            seq = list(val)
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
            op_fn = _BIN_OPS.get(type(stmt.op))
            if op_fn is None:
                raise ValueError(f"SANDBOX-FORBIDDEN: operator {type(stmt.op).__name__} forbidden")
            self._track_seq_op(type(stmt.op), cur, rhs)
            env[stmt.target.id] = op_fn(cur, rhs)
            return
        if isinstance(stmt, ast.Assert):
            ok = self._eval_expr(stmt.test, env)
            if not ok:
                msg = self._eval_expr(stmt.msg, env) if stmt.msg is not None else "assertion failed"
                raise ValueError(f"FTQL-ASSERTION-FAILED: {msg}")
            return
        if isinstance(stmt, ast.If):
            branch = stmt.body if self._eval_expr(stmt.test, env) else stmt.orelse
            for sub in branch:
                self._exec_stmt(sub, env, in_func=in_func)
            return
        if isinstance(stmt, ast.For):
            iterable = self._eval_expr(stmt.iter, env)
            if not isinstance(iterable, (list, tuple, dict, str, range)):
                raise ValueError(f"SANDBOX-FORBIDDEN: cannot iterate over {type(iterable).__name__}")
            if isinstance(iterable, range) and len(iterable) > MAX_RANGE_LEN:
                raise ValueError(f"SANDBOX-LIMIT: range length {len(iterable)} > {MAX_RANGE_LEN}")
            items = sorted(iterable.keys(), key=lambda x: repr(x)) if isinstance(iterable, dict) else iterable
            for item in items:
                self._assign_target(stmt.target, item, env)
                for sub in stmt.body:
                    self._exec_stmt(sub, env, in_func=in_func)
            return
        if isinstance(stmt, ast.FunctionDef):
            if in_func:
                raise ValueError("SANDBOX-FORBIDDEN: nested functions are forbidden in FTQL")
            env[stmt.name] = _UserFunc(
                name=stmt.name,
                args=stmt.args,
                body=stmt.body,
                closure=env,
            )
            return
        if isinstance(stmt, ast.Return):
            if not in_func:
                raise ValueError("SYNTAX-ERROR: return outside function")
            val = self._eval_expr(stmt.value, env) if stmt.value is not None else None
            raise _ReturnSignal(val)
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported statement {type(stmt).__name__}")

    def _lookup(self, name: str, env: dict[str, Any]) -> Any:
        _check_ident(name, "lookup")
        if name in env:
            return env[name]
        raise ValueError(f"NAME-ERROR: undefined symbol {name!r}")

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
        for idx, val in enumerate(pos_args):
            bound[arg_names[idx]] = val
        for k, v in kw_args.items():
            if k not in arg_names:
                raise ValueError(f"CALL-ERROR: {fn.name}() got unexpected keyword {k!r}")
            if k in bound:
                raise ValueError(f"CALL-ERROR: {fn.name}() got multiple values for {k!r}")
            bound[k] = v
        for idx in range(n_args):
            aname = arg_names[idx]
            if aname not in bound:
                def_idx = idx - n_req
                if def_idx < 0:
                    raise ValueError(f"CALL-ERROR: {fn.name}() missing required argument {aname!r}")
                bound[aname] = self._eval_expr(fn.args.defaults[def_idx], fn.closure)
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
        if isinstance(iterable, range) and len(iterable) > MAX_RANGE_LEN:
            raise ValueError(f"SANDBOX-LIMIT: range length {len(iterable)} > {MAX_RANGE_LEN}")
        seq = sorted(iterable.keys(), key=lambda x: repr(x)) if isinstance(iterable, dict) else iterable
        for item in seq:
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
            out = {}
            for k_node, v_node in zip(expr.keys, expr.values):
                if k_node is None:
                    val = self._eval_expr(v_node, env)
                    if not isinstance(val, dict):
                        raise ValueError("DICT-UNPACK-ERROR: expected dict for **unpack")
                    for dk in sorted(val.keys(), key=lambda x: repr(x)):
                        out[dk] = val[dk]
                else:
                    k_val = self._eval_expr(k_node, env)
                    out[k_val] = self._eval_expr(v_node, env)
            self._alloc(len(out))
            return out
        if isinstance(expr, ast.ListComp):
            out: list[Any] = []
            def _emit(e_env: dict[str, Any]) -> None:
                out.append(self._eval_expr(expr.elt, e_env))
                self._alloc(1)
            self._eval_comp_gens(expr.generators, 0, env, _emit)
            return out
        if isinstance(expr, ast.DictComp):
            out_d: dict[Any, Any] = {}
            def _emit_d(e_env: dict[str, Any]) -> None:
                k_v = self._eval_expr(expr.key, e_env)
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
                return -val
            if isinstance(expr.op, ast.Not):
                return not val
            raise ValueError(f"SANDBOX-FORBIDDEN: unary op {type(expr.op).__name__}")
        if isinstance(expr, ast.BinOp):
            if isinstance(expr.op, ast.Div):
                raise ValueError("DIV-FORBIDDEN: '/' operator forbidden in FTQL")
            left = self._eval_expr(expr.left, env)
            right = self._eval_expr(expr.right, env)
            op_fn = _BIN_OPS.get(type(expr.op))
            if op_fn is None:
                raise ValueError(f"SANDBOX-FORBIDDEN: binop {type(expr.op).__name__} forbidden")
            self._track_seq_op(type(expr.op), left, right)
            return op_fn(left, right)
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
                if isinstance(op, ast.Eq):
                    ok = (left == right)
                elif isinstance(op, ast.NotEq):
                    ok = (left != right)
                elif isinstance(op, ast.Lt):
                    ok = (left < right)
                elif isinstance(op, ast.LtE):
                    ok = (left <= right)
                elif isinstance(op, ast.Gt):
                    ok = (left > right)
                elif isinstance(op, ast.GtE):
                    ok = (left >= right)
                elif isinstance(op, ast.In):
                    ok = (left in right)
                elif isinstance(op, ast.NotIn):
                    ok = (left not in right)
                elif isinstance(op, ast.Is):
                    ok = (left is right)
                elif isinstance(op, ast.IsNot):
                    ok = (left is not right)
                else:
                    raise ValueError(f"SANDBOX-FORBIDDEN: comparator {type(op).__name__}")
                if not ok:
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
                return obj[slice(lo, hi, step)]
            key = self._eval_expr(expr.slice, env)
            return obj[key]
        if isinstance(expr, ast.Attribute):
            if expr.attr.startswith("_"):
                raise ValueError(f"SANDBOX-FORBIDDEN: private attribute {expr.attr!r}")
            obj = self._eval_expr(expr.value, env)
            allowed = _SAFE_METHODS.get(type(obj))
            if allowed and expr.attr in allowed:
                return getattr(obj, expr.attr)
            if isinstance(obj, (Ticks, Rounds, Qubits)) and expr.attr in ("count", "kappa"):
                return getattr(obj, expr.attr)
            raise ValueError(f"SANDBOX-FORBIDDEN: attribute access .{expr.attr} on {type(obj).__name__} forbidden")
        if isinstance(expr, ast.Call):
            fn_obj = self._eval_expr(expr.func, env)
            pos_args: list[Any] = []
            for a in expr.args:
                pos_args.append(self._eval_expr(a, env))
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
            if callable(fn_obj):
                self_obj = getattr(fn_obj, "__self__", None)
                mname = getattr(fn_obj, "__name__", None)
                if isinstance(self_obj, list):
                    if mname == "append":
                        self._alloc(1)
                    elif mname == "extend" and pos_args:
                        seq = pos_args[0]
                        if isinstance(seq, (list, tuple, str, dict, range)):
                            if isinstance(seq, range) and len(seq) > MAX_RANGE_LEN:
                                raise ValueError(f"SANDBOX-LIMIT: range length {len(seq)} > {MAX_RANGE_LEN}")
                            self._alloc(len(seq))
                    elif mname == "copy":
                        self._alloc(len(self_obj))
                elif isinstance(self_obj, dict) and mname == "copy":
                    self._alloc(len(self_obj))
                if fn_obj is range and len(pos_args) >= 1:
                    r_obj = range(*pos_args)
                    if len(r_obj) > MAX_RANGE_LEN:
                        raise ValueError(f"SANDBOX-LIMIT: range length {len(r_obj)} > {MAX_RANGE_LEN}")
                    return r_obj
                return fn_obj(*pos_args, **kw_args)
            raise ValueError(f"CALL-ERROR: object of type {type(fn_obj).__name__} is not callable")
        if isinstance(expr, ast.JoinedStr):
            parts = []
            for val_n in expr.values:
                if isinstance(val_n, ast.Constant):
                    parts.append(str(val_n.value))
                elif isinstance(val_n, ast.FormattedValue):
                    parts.append(str(self._eval_expr(val_n.value, env)))
                else:
                    raise ValueError("SANDBOX-FORBIDDEN: invalid f-string component")
            return "".join(parts)
        raise ValueError(f"SANDBOX-FORBIDDEN: unsupported expression {type(expr).__name__}")


def _safe_builtins(extra_api: dict[str, Any]) -> dict[str, Any]:
    from .units import ceil_div, floor_div, qubits, rat, rounds, rounds_to_ticks, ticks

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
        "sorted": lambda seq: sorted(seq),
        "enumerate": enumerate,
        "zip": zip,
        "all": all,
        "any": any,
        "int": lambda x: int(x) if not isinstance(x, float) else _raise_float(x),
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
) -> dict[str, Any]:
    """Parse, statically sandbox-check, and deterministically evaluate an FTQL `.ftq` program."""
    if not isinstance(source_text, str):
        raise ValueError("FTQL source must be text")
    tree = ast.parse(source_text, mode="exec")
    _validate_ast(tree)
    builtins_map = _safe_builtins(extra_api or {})
    evaluator = _SandboxEvaluator(builtins_map, max_steps=max_steps, max_depth=max_depth, max_alloc=max_alloc)
    env = evaluator.run_module(tree)
    if "ENTRY" not in env:
        raise ValueError("FTQL-MISSING-ENTRY: .ftq script must bind top-level ENTRY = entry(...)")
    entry_obj = env["ENTRY"]
    if not isinstance(entry_obj, dict) or entry_obj.get("_ftql_kind") != "entry":
        raise ValueError("FTQL-INVALID-ENTRY: top-level ENTRY must be constructed via entry(...)")
    return entry_obj
