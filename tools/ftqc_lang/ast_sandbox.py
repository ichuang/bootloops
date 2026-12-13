"""Restricted pure-Python AST evaluator for `.ftq` files (`S2` hardened).

Disallows imports, loops with unbounded `while`, lambdas, generators,
floating-point literals or calls, the `/` division operator, private/dunder
attribute access, recursion, and arbitrary-precision / sequence / string /
DAG-comparison DoS vectors.
"""

from __future__ import annotations

import ast
from collections.abc import Callable, Iterator
from dataclasses import dataclass
import io
import re
import sys
import tokenize
from typing import Any

from .units import (
    DEFAULT_MAX_ARITH_GAS,
    MAX_ALLOC_WORDS,
    MAX_INT_BITS,
    MAX_RAT_STR_LEN,
    MAX_STR_LEN,
    Qubits,
    Rat,
    Rounds,
    Ticks,
    _safe_err_val,
    _unlimited_int_str_digits,
    _words_for_int,
    beta_int,
    beta_rat,
    ceil_div,
    check_int_bits,
    decimal_bits_ub,
    exact_fraction,
    floor_div,
    format_int_capped,
    format_rat_capped,
    g_mul_cost,
    gamma_1_cost,
    gamma_2_cost,
    precheck_int_mul,
    precheck_int_pow,
    qubits,
    rat,
    rounds,
    rounds_to_ticks,
    sandbox_scalar_context,
    ticks,
)

MAX_STEPS_DEFAULT = 200000
MAX_DEPTH_DEFAULT = 16
MAX_RANGE_LEN = 50000
MAX_ALLOC_ITEMS = 200000
MAX_SOURCE_BYTES = 2 * 1024 * 1024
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


def _safe_floordiv(
    a: Any,
    b: Any,
    *,
    gas_fn: Callable[[int], None] | None = None,
) -> Any:
    if isinstance(a, (Ticks, Rounds, Qubits)) or isinstance(b, (Ticks, Rounds, Qubits)):
        raise ValueError("DIV-FORBIDDEN: '//' on clock/qubit objects requires integer helper")
    if isinstance(a, Rat) or isinstance(b, Rat):
        raise ValueError("DIV-FORBIDDEN: '//' on Rat forbidden; use integers")
    if isinstance(a, bool) or isinstance(b, bool) or type(a) is not int or type(b) is not int:
        raise ValueError(f"INVALID-OP: '//' expects integers, got ({type(a).__name__}, {type(b).__name__})")
    if b == 0:
        raise ValueError("ZERO-DIVISION: integer '//' division by zero")
    if gas_fn is not None:
        gas_fn(g_mul_cost(beta_int(a), beta_int(b)))
    res = floor_div(a, b)
    return check_int_bits(res, "floordiv")


def _safe_mod(
    a: Any,
    b: Any,
    *,
    gas_fn: Callable[[int], None] | None = None,
) -> Any:
    if isinstance(a, str):
        raise ValueError("SANDBOX-FORBIDDEN: '%' string formatting is forbidden")
    if isinstance(a, Rat) or isinstance(b, Rat):
        raise ValueError("INVALID-OP: '%' on Rat forbidden")
    if isinstance(a, bool) or isinstance(b, bool) or type(a) is not int or type(b) is not int:
        raise ValueError(f"INVALID-OP: '%' expects integers, got ({type(a).__name__}, {type(b).__name__})")
    if b == 0:
        raise ValueError("ZERO-DIVISION: integer '%' modulo by zero")
    if gas_fn is not None:
        gas_fn(g_mul_cost(beta_int(a), beta_int(b)))
    res = a % b
    return check_int_bits(res, "mod")


def _safe_lshift(
    a: Any,
    b: Any,
    *,
    max_int_bits: int | None = None,
    gas_fn: Callable[[int], None] | None = None,
    alloc_words_fn: Callable[[int], None] | None = None,
) -> Any:
    if isinstance(a, bool) or isinstance(b, bool) or type(a) is not int or type(b) is not int:
        raise ValueError(f"INVALID-OP: '<<' expects integers, got ({type(a).__name__}, {type(b).__name__})")
    if b < 0:
        raise ValueError(f"SANDBOX-FORBIDDEN: negative left shift ({b}) is forbidden")
    if b > 1_000_000:
        raise ValueError(f"SANDBOX-LIMIT: left shift exponent {b} > 1_000_000")
    if a == 0:
        if gas_fn is not None:
            gas_fn(1)
        if alloc_words_fn is not None:
            alloc_words_fn(1)
        return check_int_bits(0, "lshift", max_int_bits=max_int_bits)
    b_ub = beta_int(a) + b
    if max_int_bits is not None and b_ub > max_int_bits:
        raise ValueError(f"SANDBOX-LIMIT: lshift result (~{b_ub} bits) exceeds max_int_bits={max_int_bits}")
    if gas_fn is not None:
        gas_fn(gamma_2_cost(b_ub))
    res = a << b
    check_int_bits(res, "lshift", max_int_bits=max_int_bits)
    if alloc_words_fn is not None:
        alloc_words_fn(_words_for_int(res))
    return res


def _safe_pow(
    a: Any,
    b: Any,
    *,
    max_int_bits: int | None = None,
    gas_fn: Callable[[int], None] | None = None,
    alloc_words_fn: Callable[[int], None] | None = None,
) -> Any:
    if isinstance(b, bool) or type(b) is not int:
        raise ValueError(f"SANDBOX-LIMIT: exponent must be int, got {_safe_err_val(b)}")
    if isinstance(a, Rat):
        return a ** b
    if isinstance(a, bool) or type(a) is not int:
        raise ValueError(f"INVALID-OP: '**' base must be int or Rat, got {_safe_err_val(a)}")
    if b < 0 or b > 1024:
        raise ValueError(f"SANDBOX-LIMIT: int exponent must be in [0, 1024], got {b}")
    precheck_int_pow(a, b, label="int **", max_int_bits=max_int_bits)
    if (-1 <= a <= 1) or b == 0:
        if gas_fn is not None:
            gas_fn(1)
        res_u = check_int_bits(a ** b, "int **", max_int_bits=max_int_bits)
        if alloc_words_fn is not None:
            alloc_words_fn(1)
        return res_u
    b_ub = b * beta_int(a)
    if gas_fn is not None:
        gas_fn(gamma_2_cost(b_ub))
    res = a ** b
    check_int_bits(res, "int **", max_int_bits=max_int_bits)
    if alloc_words_fn is not None:
        alloc_words_fn(_words_for_int(res))
    return res


def _range_len_checked(
    args: list[Any],
    max_range: int = MAX_RANGE_LEN,
    *,
    max_int_bits: int | None = None,
    gas_fn: Callable[[int], None] | None = None,
) -> int:
    if not (1 <= len(args) <= 3):
        raise ValueError(f"CALL-ERROR: range() expects 1-3 int args, got {len(args)}")
    for idx, a in enumerate(args):
        if isinstance(a, bool) or type(a) is not int:
            raise ValueError(f"INVALID-INT: range() arg[{idx}] must be int, got {_safe_err_val(a)}")
        check_int_bits(a, f"range.arg[{idx}]", max_int_bits=max_int_bits)
    if len(args) == 1:
        start, stop, step = 0, args[0], 1
    elif len(args) == 2:
        start, stop, step = args[0], args[1], 1
    else:
        start, stop, step = args[0], args[1], args[2]
    if step == 0:
        raise ValueError("range() arg 3 must not be zero")
    b_span = max(beta_int(start), beta_int(stop))
    if gas_fn is not None:
        gas_fn(gamma_1_cost(max(b_span, beta_int(step))))
        if step > 1 or step < -1:
            gas_fn(g_mul_cost(b_span + 1, beta_int(step)))
    if step > 0:
        n = 0 if stop <= start else (stop - start + step - 1) // step
    else:
        n = 0 if stop >= start else (start - stop + (-step) - 1) // (-step)
    if n > max_range:
        raise ValueError(f"SANDBOX-LIMIT: range length {n} > {max_range}")
    return n



_MAX_CONTAINER_DEPTH = 32


def _kmp_contains(sub: str, s: str, step_fn: Callable[[int], None]) -> bool:
    """Linear-time KMP substring check metering steps against sandbox limit."""
    m = len(sub)
    n = len(s)
    if m > n:
        step_fn(1)
        return False
    if m == 0:
        step_fn(1)
        return True
    lps = [0] * m
    length = 0
    i = 1
    step_acc = 0
    while i < m:
        step_acc += 1
        if step_acc >= 256:
            step_fn(step_acc)
            step_acc = 0
        if sub[i] == sub[length]:
            length += 1
            lps[i] = length
            i += 1
        elif length != 0:
            length = lps[length - 1]
        else:
            lps[i] = 0
            i += 1
    i = 0
    j = 0
    while i < n:
        step_acc += 1
        if step_acc >= 256:
            step_fn(step_acc)
            step_acc = 0
        if s[i] == sub[j]:
            i += 1
            j += 1
            if j == m:
                if step_acc > 0:
                    step_fn(step_acc)
                return True
        elif j != 0:
            j = lps[j - 1]
        else:
            i += 1
    if step_acc > 0:
        step_fn(step_acc)
    return False


_NUM_LIT_RE = re.compile(r"0[xX][0-9a-fA-F_]+|0[oO][0-7_]+|0[bB][01_]+|[0-9][0-9_]*")


def _meter_raw_num_token(
    raw: str,
    *,
    max_int_bits: int | None,
    charge_gas_fn: Callable[[int], None],
) -> None:
    lower = raw.lower()
    is_hex = lower.startswith("0x")
    if "." in raw or "j" in lower or ((not is_hex) and ("e" in lower)):
        # Leave float/complex literals for AST validator to reject as FLOAT-FORBIDDEN
        return
    s = raw.replace("_", "")
    sl = s.lower()
    if sl.startswith("0x"):
        digits = sl[2:]
        radix = "hex"
        b_lit = 4 * len(digits)
    elif sl.startswith("0o"):
        digits = sl[2:]
        radix = "oct"
        b_lit = 3 * len(digits)
    elif sl.startswith("0b"):
        digits = sl[2:]
        radix = "bin"
        b_lit = len(digits)
    else:
        digits = s
        radix = "dec"
        b_lit = decimal_bits_ub(len(digits))
    if not digits:
        return
    charge_gas_fn(gamma_2_cost(b_lit))
    if max_int_bits is not None:
        if radix == "dec" and len(digits) == 1:
            if int(digits).bit_length() > max_int_bits:
                raise ValueError(
                    f"SANDBOX-LIMIT: integer literal exceeds max_int_bits={max_int_bits}"
                )
        elif radix != "dec":
            val = int(s, 0)
            if val.bit_length() > max_int_bits:
                raise ValueError(
                    f"SANDBOX-LIMIT: integer literal exceeds max_int_bits={max_int_bits}"
                )
        elif b_lit > max_int_bits:
            if len(digits) * 30102 // 100000 >= max_int_bits:
                raise ValueError(
                    f"SANDBOX-LIMIT: decimal literal exceeds max_int_bits={max_int_bits}"
                )
            val = int(digits)
            if val.bit_length() > max_int_bits:
                raise ValueError(
                    f"SANDBOX-LIMIT: integer literal exceeds max_int_bits={max_int_bits}"
                )


def _scan_and_meter_numeric_literals(
    source: str,
    *,
    max_int_bits: int | None,
    charge_gas_fn: Callable[[int], None],
) -> None:
    """Pre-AST Rule 1 tokenizer scan: meter integer literals (including Python < 3.12 f-strings) before ast.parse()."""
    try:
        tok_iter = tokenize.generate_tokens(io.StringIO(source).readline)
        for tok in tok_iter:
            if tok.type == tokenize.NUMBER:
                _meter_raw_num_token(tok.string, max_int_bits=max_int_bits, charge_gas_fn=charge_gas_fn)
            elif sys.version_info < (3, 12) and tok.type == tokenize.STRING:
                raw_s = tok.string
                q_pos = min((i for i in (raw_s.find("'"), raw_s.find('"')) if i >= 0), default=-1)
                if q_pos >= 0 and "f" in raw_s[:q_pos].lower():
                    for m in _NUM_LIT_RE.finditer(raw_s[q_pos:]):
                        _meter_raw_num_token(m.group(0), max_int_bits=max_int_bits, charge_gas_fn=charge_gas_fn)
    except tokenize.TokenError as exc:
        raise ValueError(f"FTQL-SYNTAX-ERROR: {exc}") from exc


def _meter_scalar_key(
    key: Any,
    charge_gas_fn: Callable[[int], None],
    charge_step_fn: Callable[[int], None],
    *,
    host_wrap: bool = False,
) -> None:
    """Enforce P-FTQL-2' strict scalar dict/set keys (None, bool, int, str) and linear O(B)/O(L) cost."""
    if key is None or type(key) is bool:
        charge_gas_fn(1)
        if not host_wrap:
            charge_step_fn(1)
        return
    if type(key) is int:
        charge_gas_fn(gamma_1_cost(beta_int(key)))
        if not host_wrap:
            charge_step_fn(1)
        return
    if type(key) is str:
        if len(key) > MAX_STR_LEN:
            raise ValueError(f"SANDBOX-LIMIT: string key exceeds MAX_STR_LEN ({MAX_STR_LEN})")
        str_cost = 1 + (len(key) // 8)
        if host_wrap:
            charge_gas_fn(str_cost)
        else:
            charge_step_fn(str_cost)
        return
    raise ValueError(
        f"SANDBOX-FORBIDDEN: dict/set keys must be scalar (None, bool, int, str); got {type(key).__name__}"
    )


def _encode_scalar_key(key: Any) -> bytes:
    """Canonical P-FTQL-2' scalar trie key encoding unifying bool with int (False==0, True==1)."""
    if key is None:
        return b"\x00"
    if type(key) is bool:
        key = 1 if key else 0
    if type(key) is int:
        if key == 0:
            return b"\x01"
        neg = key < 0
        ak = -key if neg else key
        blen = (ak.bit_length() + 7) // 8
        return (b"\x03" if neg else b"\x02") + ak.to_bytes(blen, "big")
    if type(key) is str:
        return b"\x04" + key.encode("utf-8")
    raise ValueError(
        f"SANDBOX-FORBIDDEN: dict/set keys must be scalar (None, bool, int, str); got {type(key).__name__}"
    )


def _bytes_to_nibbles(raw: bytes) -> tuple[int, ...]:
    out: list[int] = []
    for b in raw:
        out.append((b >> 4) & 0xF)
        out.append(b & 0xF)
    return tuple(out)


class _DictSlot:
    __slots__ = ("key", "val", "key_nibbles", "prev", "next", "alive")

    def __init__(self, key: Any, val: Any, key_nibbles: tuple[int, ...]):
        self.key = key
        self.val = val
        self.key_nibbles = key_nibbles
        self.prev: _DictSlot | None = None
        self.next: _DictSlot | None = None
        self.alive = True


class _TrieNode:
    __slots__ = ("edge", "children", "leaf_slot", "child_count")

    def __init__(self, edge: tuple[int, ...] = ()):
        self.edge = edge
        self.children: list[_TrieNode | None] = [None] * 16
        self.leaf_slot: _DictSlot | None = None
        self.child_count = 0


class _SandboxDict:
    """R4 [F1]: Deterministic compressed 16-ary Patricia trie dict (no Python dict hashing)."""

    def __init__(self, ev: _SandboxEvaluator | None = None):
        self._ev = ev
        self._root = _TrieNode(())
        self._head: _DictSlot | None = None
        self._tail: _DictSlot | None = None
        self._len = 0

    def _charge_key(self, key: Any) -> tuple[int, ...]:
        if self._ev is not None:
            _meter_scalar_key(key, self._ev._charge_gas, self._ev._tick, host_wrap=False)
        raw = _encode_scalar_key(key)
        return _bytes_to_nibbles(raw)

    def _charge_host_key(self, key: Any) -> tuple[int, ...]:
        if self._ev is not None:
            _meter_scalar_key(key, self._ev._charge_gas, self._ev._tick, host_wrap=True)
        raw = _encode_scalar_key(key)
        return _bytes_to_nibbles(raw)

    def _tick_op(self, n: int = 1) -> None:
        if self._ev is not None:
            self._ev._tick(n)

    def _alloc_item(self, n: int = 1) -> None:
        if self._ev is not None:
            self._ev._alloc(n)

    def _find_slot(self, nibs: tuple[int, ...]) -> _DictSlot | None:
        node = self._root
        pos = 0
        total = len(nibs)
        while True:
            el = len(node.edge)
            if pos + el > total:
                return None
            if node.edge != nibs[pos : pos + el]:
                return None
            pos += el
            if pos == total:
                return node.leaf_slot
            ch = node.children[nibs[pos]]
            if ch is None:
                return None
            node = ch

    def _append_slot(self, slot: _DictSlot) -> None:
        if self._tail is None:
            self._head = slot
            self._tail = slot
        else:
            slot.prev = self._tail
            self._tail.next = slot
            self._tail = slot
        self._len += 1

    def _unlink_slot(self, slot: _DictSlot) -> None:
        if not slot.alive:
            return
        slot.alive = False
        if slot.prev is not None:
            slot.prev.next = slot.next
        else:
            self._head = slot.next
        if slot.next is not None:
            slot.next.prev = slot.prev
        else:
            self._tail = slot.prev
        slot.prev = None
        slot.next = None
        self._len -= 1

    def __setitem__(self, key: Any, val: Any) -> None:
        nibs = self._charge_key(key)
        self._insert_nibs(nibs, key, val)

    def _set_host_entry(self, key: Any, val: Any) -> None:
        nibs = self._charge_host_key(key)
        self._insert_nibs(nibs, key, val)

    def _insert_nibs(self, nibs: tuple[int, ...], key: Any, val: Any) -> None:
        node = self._root
        pos = 0
        total = len(nibs)
        while True:
            edge = node.edge
            el = len(edge)
            rem = total - pos
            k = 0
            limit = el if el < rem else rem
            while k < limit and edge[k] == nibs[pos + k]:
                k += 1
            if k < el:
                suffix_node = _TrieNode(edge[k:])
                suffix_node.children = node.children
                suffix_node.leaf_slot = node.leaf_slot
                suffix_node.child_count = node.child_count

                node.edge = edge[:k]
                node.children = [None] * 16
                node.children[edge[k]] = suffix_node
                node.leaf_slot = None
                node.child_count = 1
                pos += k
                self._alloc_item(1)
                slot = _DictSlot(key, val, nibs)
                if pos == total:
                    node.leaf_slot = slot
                else:
                    leaf = _TrieNode(nibs[pos:])
                    leaf.leaf_slot = slot
                    node.children[nibs[pos]] = leaf
                    node.child_count += 1
                self._append_slot(slot)
                return

            pos += el
            if pos == total:
                if node.leaf_slot is not None:
                    node.leaf_slot.val = val
                    return
                self._alloc_item(1)
                slot = _DictSlot(key, val, nibs)
                node.leaf_slot = slot
                self._append_slot(slot)
                return

            idx = nibs[pos]
            ch = node.children[idx]
            if ch is None:
                self._alloc_item(1)
                slot = _DictSlot(key, val, nibs)
                leaf = _TrieNode(nibs[pos:])
                leaf.leaf_slot = slot
                node.children[idx] = leaf
                node.child_count += 1
                self._append_slot(slot)
                return
            node = ch

    def _delete_nibs(self, nibs: tuple[int, ...]) -> _DictSlot | None:
        node = self._root
        path: list[tuple[_TrieNode, int]] = []
        pos = 0
        total = len(nibs)
        while True:
            self._tick_op(1)
            el = len(node.edge)
            if pos + el > total or node.edge != nibs[pos : pos + el]:
                return None
            pos += el
            if pos == total:
                break
            idx = nibs[pos]
            ch = node.children[idx]
            if ch is None:
                return None
            path.append((node, idx))
            node = ch

        slot = node.leaf_slot
        if slot is None:
            return None
        node.leaf_slot = None
        self._unlink_slot(slot)

        cur = node
        while path:
            parent, p_idx = path.pop()
            if cur.leaf_slot is None and cur.child_count == 0:
                parent.children[p_idx] = None
                parent.child_count -= 1
                cur = parent
                continue
            if cur.leaf_slot is None and cur.child_count == 1:
                only_ch = None
                for c in cur.children:
                    if c is not None:
                        only_ch = c
                        break
                if only_ch is not None:
                    only_ch.edge = cur.edge + only_ch.edge
                    parent.children[p_idx] = only_ch
            break
        return slot

    def __getitem__(self, key: Any) -> Any:
        nibs = self._charge_key(key)
        slot = self._find_slot(nibs)
        if slot is None:
            raise ValueError(f"KEY-ERROR: key {_safe_err_val(key)} not found")
        return slot.val

    def __delitem__(self, key: Any) -> None:
        nibs = self._charge_key(key)
        slot = self._delete_nibs(nibs)
        if slot is None:
            raise ValueError(f"KEY-ERROR: key {_safe_err_val(key)} not found")

    def __contains__(self, key: Any) -> bool:
        try:
            nibs = self._charge_key(key)
        except ValueError as exc:
            if "SANDBOX-FORBIDDEN: dict/set keys" in str(exc):
                return False
            raise
        return self._find_slot(nibs) is not None

    def __len__(self) -> int:
        self._tick_op(1)
        return self._len

    def __bool__(self) -> bool:
        return self._len > 0

    def __iter__(self) -> Iterator[Any]:
        cur = self._head
        while cur is not None:
            self._tick_op(1)
            yield cur.key
            cur = cur.next

    def get(self, key: Any, default: Any = None) -> Any:
        nibs = self._charge_key(key)
        slot = self._find_slot(nibs)
        return default if slot is None else slot.val

    def setdefault(self, key: Any, default: Any = None) -> Any:
        nibs = self._charge_key(key)
        slot = self._find_slot(nibs)
        if slot is not None:
            return slot.val
        self[key] = default
        return default

    def pop(self, key: Any, *args: Any) -> Any:
        if len(args) > 1:
            raise ValueError("CALL-ERROR: dict.pop expects 1 or 2 arguments")
        nibs = self._charge_key(key)
        slot = self._delete_nibs(nibs)
        if slot is not None:
            return slot.val
        if args:
            return args[0]
        raise ValueError(f"KEY-ERROR: key {_safe_err_val(key)} not found")

    def clear(self) -> None:
        self._tick_op(1)
        self._root = _TrieNode(())
        self._head = None
        self._tail = None
        self._len = 0

    def keys(self) -> list[Any]:
        out: list[Any] = []
        cur = self._head
        while cur is not None:
            self._tick_op(1)
            self._alloc_item(1)
            out.append(cur.key)
            cur = cur.next
        return out

    def values(self) -> list[Any]:
        out: list[Any] = []
        cur = self._head
        while cur is not None:
            self._tick_op(1)
            self._alloc_item(1)
            out.append(cur.val)
            cur = cur.next
        return out

    def items(self) -> list[tuple[Any, Any]]:
        out: list[tuple[Any, Any]] = []
        cur = self._head
        while cur is not None:
            self._tick_op(1)
            self._alloc_item(1)
            out.append((cur.key, cur.val))
            cur = cur.next
        return out

    def copy(self) -> _SandboxDict:
        out = _SandboxDict(self._ev)
        cur = self._head
        while cur is not None:
            out[cur.key] = cur.val
            cur = cur.next
        return out

    def update(self, other: Any = None, **kwargs: Any) -> None:
        if other is not None:
            if isinstance(other, (_SandboxDict, dict)):
                for k, v in other.items():
                    self[k] = v
            else:
                seq = self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other
                for pair in seq:
                    if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                        raise ValueError("CALL-ERROR: dict.update sequence element must have length 2")
                    self[pair[0]] = pair[1]
        for k, v in kwargs.items():
            self[k] = v

    def __or__(self, other: Any) -> _SandboxDict:
        if not isinstance(other, (_SandboxDict, dict)):
            raise ValueError(f"TYPE-ERROR: unsupported operand for '|': dict and {type(other).__name__}")
        res = self.copy()
        res.update(other)
        return res

    def __repr__(self) -> str:
        return f"<SandboxDict len={self._len}>"


class _SandboxSet:
    """R4 [F1]: Deterministic compressed 16-ary Patricia trie set."""

    def __init__(self, iterable: Any = (), ev: _SandboxEvaluator | None = None):
        self._ev = ev
        self._d = _SandboxDict(ev)
        for item in iterable:
            self.add(item)

    def add(self, elem: Any) -> None:
        self._d[elem] = True

    def _add_host_elem(self, elem: Any) -> None:
        self._d._set_host_entry(elem, True)

    def discard(self, elem: Any) -> None:
        try:
            nibs = self._d._charge_key(elem)
        except ValueError as exc:
            if "SANDBOX-FORBIDDEN: dict/set keys" in str(exc):
                return
            raise
        self._d._delete_nibs(nibs)

    def remove(self, elem: Any) -> None:
        nibs = self._d._charge_key(elem)
        slot = self._d._delete_nibs(nibs)
        if slot is None:
            raise ValueError(f"KEY-ERROR: {_safe_err_val(elem)} not in set")

    def pop(self) -> Any:
        head = self._d._head
        if head is None:
            raise ValueError("KEY-ERROR: pop from empty set")
        key = head.key
        self.remove(key)
        return key

    def clear(self) -> None:
        self._d.clear()

    def copy(self) -> _SandboxSet:
        res = _SandboxSet((), self._ev)
        res._d = self._d.copy()
        return res

    def __contains__(self, elem: Any) -> bool:
        return elem in self._d

    def __len__(self) -> int:
        return len(self._d)

    def __bool__(self) -> bool:
        return bool(self._d)

    def __iter__(self) -> Iterator[Any]:
        return iter(self._d)

    def union(self, other: Any) -> _SandboxSet:
        res = self.copy()
        it = self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other
        for el in it:
            res.add(el)
        return res

    def intersection(self, other: Any) -> _SandboxSet:
        other_s = other if isinstance(other, _SandboxSet) else _SandboxSet(
            self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other,
            self._ev,
        )
        res = _SandboxSet((), self._ev)
        for el in self:
            if el in other_s:
                res.add(el)
        return res

    def difference(self, other: Any) -> _SandboxSet:
        other_s = other if isinstance(other, _SandboxSet) else _SandboxSet(
            self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other,
            self._ev,
        )
        res = _SandboxSet((), self._ev)
        for el in self:
            if el not in other_s:
                res.add(el)
        return res

    def symmetric_difference(self, other: Any) -> _SandboxSet:
        other_s = other if isinstance(other, _SandboxSet) else _SandboxSet(
            self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other,
            self._ev,
        )
        res = _SandboxSet((), self._ev)
        for el in self:
            if el not in other_s:
                res.add(el)
        for el in other_s:
            if el not in self:
                res.add(el)
        return res

    def issubset(self, other: Any) -> bool:
        other_s = other if isinstance(other, (_SandboxSet, _SandboxDict)) else _SandboxSet(
            self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other,
            self._ev,
        )
        for el in self:
            if el not in other_s:
                return False
        return True

    def issuperset(self, other: Any) -> bool:
        it = self._ev._iter_items_tracked(other, charge_alloc=False) if self._ev is not None else other
        for el in it:
            if el not in self:
                return False
        return True

    def __or__(self, other: Any) -> _SandboxSet:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported operand for '|': set and {type(other).__name__}")
        return self.union(other)

    def __and__(self, other: Any) -> _SandboxSet:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported operand for '&': set and {type(other).__name__}")
        return self.intersection(other)

    def __sub__(self, other: Any) -> _SandboxSet:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported operand for '-': set and {type(other).__name__}")
        return self.difference(other)

    def __xor__(self, other: Any) -> _SandboxSet:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported operand for '^': set and {type(other).__name__}")
        return self.symmetric_difference(other)

    def __le__(self, other: Any) -> bool:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported comparison '<=' between set and {type(other).__name__}")
        return self.issubset(other)

    def __ge__(self, other: Any) -> bool:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported comparison '>=' between set and {type(other).__name__}")
        return self.issuperset(other)

    def __lt__(self, other: Any) -> bool:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported comparison '<' between set and {type(other).__name__}")
        return len(self) < len(other) and self.issubset(other)

    def __gt__(self, other: Any) -> bool:
        if not isinstance(other, _SandboxSet):
            raise ValueError(f"TYPE-ERROR: unsupported comparison '>' between set and {type(other).__name__}")
        return len(self) > len(other) and self.issuperset(other)

    def __eq__(self, other: Any) -> bool:
        if not isinstance(other, _SandboxSet):
            return False
        return len(self) == len(other) and self.issubset(other)

    def __repr__(self) -> str:
        return f"<SandboxSet len={len(self)}>"


class _SandboxRange:
    """R4 [F2] & R3 [S2]: Gas-metered range enforcing per-element traversal cost and O(1) modular membership."""

    def __init__(self, start: int, stop: int, step: int, length: int, ev: _SandboxEvaluator):
        self.start = start
        self.stop = stop
        self.step = step
        self.length = length
        self._ev = ev

    def __len__(self) -> int:
        self._ev._tick(1)
        return self.length

    def __bool__(self) -> bool:
        return self.length > 0

    def __iter__(self) -> Iterator[int]:
        cur = self.start
        step = self.step
        b_step = beta_int(step)
        for _ in range(self.length):
            self._ev._tick(1)
            b_cur = beta_int(cur)
            self._ev._charge_gas(gamma_1_cost(max(b_cur, b_step)))
            self._ev._alloc_words(1 + (b_cur // 64))
            check_int_bits(cur, "range.elem", max_int_bits=self._ev.max_int_bits)
            yield cur
            cur += step

    def __reversed__(self) -> Iterator[int]:
        last = self.start + (self.length - 1) * self.step if self.length > 0 else self.start
        cur = last
        step = -self.step
        b_step = beta_int(step)
        for _ in range(self.length):
            self._ev._tick(1)
            b_cur = beta_int(cur)
            self._ev._charge_gas(gamma_1_cost(max(b_cur, b_step)))
            self._ev._alloc_words(1 + (b_cur // 64))
            check_int_bits(cur, "range.elem", max_int_bits=self._ev.max_int_bits)
            yield cur
            cur += step

    def __getitem__(self, idx: Any) -> Any:
        if isinstance(idx, slice):
            sa, sb, sc = idx.indices(self.length)
            new_step = self.step * sc
            new_start = self.start + sa * self.step
            new_stop = self.start + sb * self.step
            self._ev._charge_gas(gamma_1_cost(max(beta_int(new_start), beta_int(new_stop), beta_int(new_step))))
            n = _range_len_checked([new_start, new_stop, new_step], max_int_bits=self._ev.max_int_bits, gas_fn=self._ev._charge_gas)
            return _SandboxRange(new_start, new_stop, new_step, n, self._ev)
        if isinstance(idx, bool) or type(idx) is not int:
            raise ValueError(f"CALL-ERROR: range index must be int, got {type(idx).__name__}")
        self._ev._tick(1)
        if idx < 0:
            idx += self.length
        if idx < 0 or idx >= self.length:
            raise ValueError("INDEX-ERROR: range index out of range")
        self._ev._charge_gas(g_mul_cost(beta_int(idx), beta_int(self.step)))
        val = self.start + idx * self.step
        self._ev._charge_gas(gamma_1_cost(max(beta_int(self.start), beta_int(val))))
        self._ev._alloc_words(_words_for_int(val))
        return check_int_bits(val, "range.getitem", max_int_bits=self._ev.max_int_bits)

    def contains_item(self, item: Any) -> bool:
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
        b_max = max(beta_int(n), beta_int(self.start), beta_int(self.stop))
        self._ev._charge_gas(gamma_1_cost(b_max))
        self._ev._tick(1)
        if self.length <= 0:
            return False
        if self.step > 0:
            if not (self.start <= n < self.stop):
                return False
            self._ev._charge_gas(g_mul_cost(beta_int(self.step), b_max))
            return ((n - self.start) % self.step) == 0
        if not (self.stop < n <= self.start):
            return False
        self._ev._charge_gas(g_mul_cost(beta_int(-self.step), b_max))
        return ((self.start - n) % (-self.step)) == 0

    def __repr__(self) -> str:
        return "<ftq-range>"


def _consume_boundary_budget(budget: list[int] | None) -> list[int]:
    if budget is None:
        return [MAX_ALLOC_ITEMS]
    budget[0] -= 1
    if budget[0] < 0:
        raise ValueError("SANDBOX-LIMIT: host boundary traversal exceeded node budget")
    return budget


def _wrap_from_host(
    val: Any,
    ev: _SandboxEvaluator,
    *,
    _depth: int = 0,
    _budget: list[int] | None = None,
) -> Any:
    """Wrap host plain dict/set returns into metered Patricia trie containers with node budget."""
    b = _consume_boundary_budget(_budget if _budget is not None else [ev.max_alloc])
    if _depth > _MAX_CONTAINER_DEPTH:
        return val
    if isinstance(val, (_SandboxDict, _SandboxSet, _SandboxRange)):
        return val
    if type(val) is dict:
        out = _SandboxDict(ev)
        for k, v in val.items():
            out._set_host_entry(k, _wrap_from_host(v, ev, _depth=_depth + 1, _budget=b))
        return out
    if type(val) is set:
        out_s = _SandboxSet((), ev)
        for el in val:
            out_s._add_host_elem(_wrap_from_host(el, ev, _depth=_depth + 1, _budget=b))
        return out_s
    if type(val) is list:
        return [_wrap_from_host(x, ev, _depth=_depth + 1, _budget=b) for x in val]
    if type(val) is tuple:
        return tuple(_wrap_from_host(x, ev, _depth=_depth + 1, _budget=b) for x in val)
    return val


def _unwrap_for_host(
    val: Any,
    *,
    _depth: int = 0,
    _budget: list[int] | None = None,
) -> Any:
    """Unwrap Patricia trie containers under node-visit budget; forbid non-str dict keys and non-str set elems."""
    b = _consume_boundary_budget(_budget if _budget is not None else [MAX_ALLOC_ITEMS])
    if _depth > _MAX_CONTAINER_DEPTH:
        raise ValueError(f"SANDBOX-LIMIT: container depth > {_MAX_CONTAINER_DEPTH} at host boundary")
    if isinstance(val, _SandboxRange):
        raise ValueError("SANDBOX-FORBIDDEN: cannot export range object at host boundary")
    if isinstance(val, (_UserFunc, _BoundSandboxMethod, _FtqNamespace)):
        raise ValueError(f"SANDBOX-FORBIDDEN: cannot export callable/namespace {type(val).__name__} at host boundary")
    if isinstance(val, _SandboxDict):
        out: dict[str, Any] = {}
        cur = val._head
        while cur is not None:
            if type(cur.key) is not str:
                raise ValueError(
                    f"SANDBOX-FORBIDDEN: host-exported dict keys must be str, got {type(cur.key).__name__}"
                )
            out[cur.key] = _unwrap_for_host(cur.val, _depth=_depth + 1, _budget=b)
            cur = cur.next
        return out
    if isinstance(val, _SandboxSet):
        out_s: set[str] = set()
        cur = val._d._head
        while cur is not None:
            if type(cur.key) is not str:
                raise ValueError(
                    f"SANDBOX-FORBIDDEN: host-exported set elements must be str, got {type(cur.key).__name__}"
                )
            out_s.add(cur.key)
            _consume_boundary_budget(b)
            cur = cur.next
        return out_s
    if type(val) is dict:
        out_d: dict[str, Any] = {}
        for k, v in val.items():
            if type(k) is not str:
                raise ValueError(f"SANDBOX-FORBIDDEN: host-exported dict keys must be str, got {type(k).__name__}")
            out_d[k] = _unwrap_for_host(v, _depth=_depth + 1, _budget=b)
        return out_d
    if type(val) is set:
        out_hs: set[str] = set()
        for x in val:
            if type(x) is not str:
                raise ValueError(
                    f"SANDBOX-FORBIDDEN: host-exported set elements must be str, got {type(x).__name__}"
                )
            _consume_boundary_budget(b)
            out_hs.add(x)
        return out_hs
    if type(val) is list:
        return [_unwrap_for_host(x, _depth=_depth + 1, _budget=b) for x in val]
    if type(val) is tuple:
        return tuple(_unwrap_for_host(x, _depth=_depth + 1, _budget=b) for x in val)
    return val


def _unwrap_env_for_host(env: dict[str, Any], *, max_nodes: int = MAX_ALLOC_ITEMS) -> dict[str, Any]:
    """Unwrap module env for return_env=True callers; re-raise SANDBOX-LIMIT traversal explosions."""
    out: dict[str, Any] = {}
    for k, v in env.items():
        if isinstance(v, (_SandboxDict, _SandboxSet, list, tuple)):
            try:
                out[k] = _unwrap_for_host(v, _budget=[max_nodes])
            except ValueError as exc:
                if str(exc).startswith("SANDBOX-LIMIT:"):
                    raise
                out[k] = v
        else:
            out[k] = v
    return out


_SAFE_METHODS[_SandboxDict] = frozenset({"get", "keys", "values", "items", "copy", "pop", "setdefault", "update", "clear"})
_SAFE_METHODS[_SandboxSet] = frozenset(
    {"add", "discard", "remove", "pop", "clear", "copy", "union", "intersection", "difference", "symmetric_difference", "issubset", "issuperset"}
)


@dataclass(frozen=True)
class _UserFunc:
    name: str
    args: ast.arguments
    body: list[ast.stmt]
    closure: dict[str, Any]

    def __repr__(self) -> str:
        return "<ftq-fn>"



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

    def __repr__(self) -> str:
        return f"<ftq-method {self.name}>"


class _FtqNamespace:
    """Frozen exported namespace from an included `.ftq` module."""

    def __init__(self, name: str, exports: dict[str, Any]) -> None:
        self._name = str(name)
        self._exports = dict(exports)

    def __repr__(self) -> str:
        return f"<ftq-module {self._name}>" 

    def get_export(self, key: str) -> Any:
        if not isinstance(key, str) or key.startswith("_"):
            raise ValueError(f"SANDBOX-FORBIDDEN: private attribute {key!r} on module {self._name!r}")
        if key not in self._exports:
            raise ValueError(f"NAME-ERROR: module {self._name!r} has no export {key!r}")
        return self._exports[key]

    def __getitem__(self, key: str) -> Any:
        return self.get_export(key)

    def __repr__(self) -> str:
        return "<ftq-ns>"


def _check_ident(name: str, where: str) -> None:
    if name in _FORBIDDEN_NAMES or name.startswith("__") or (name.startswith("_") and name != "_"):
        raise ValueError(f"SANDBOX-FORBIDDEN: identifier {name!r} forbidden in {where}")


def _validate_ast(tree: ast.Module, *, max_int_bits: int | None = None) -> None:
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
        ast.Set,
        ast.ListComp,
        ast.DictComp,
        ast.SetComp,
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
        ast.LShift,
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
        if isinstance(node, ast.Constant) and type(node.value) is int and max_int_bits is not None:
            check_int_bits(node.value, "literal", max_int_bits=max_int_bits)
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
        max_alloc_words: int = MAX_ALLOC_WORDS,
        max_int_bits: int | None = None,
        max_arith_gas: int = DEFAULT_MAX_ARITH_GAS,
        initial_arith_gas: int = 0,
        include_resolver: Any = None,
    ):
        self.max_steps = max_steps
        self.max_depth = max_depth
        self.max_alloc = max_alloc
        self.max_alloc_words = max_alloc_words
        self.max_int_bits = max_int_bits
        self.max_arith_gas = max_arith_gas
        self.arith_gas_used = initial_arith_gas
        self.steps = 0
        self.alloc_items = 0
        self.alloc_words = 0
        self.depth = 0
        self.include_depth = 0
        self.total_includes = 0
        self.active_includes: list[str] = []
        self.include_resolver = include_resolver
        self.active_stack: list[str] = []
        self.builtins_map = dict(builtins_map)
        self._install_tracked_builtins()

    def _charge_gas(self, cost: int) -> None:
        if cost < 0:
            cost = 0
        self.arith_gas_used += cost
        if self.arith_gas_used > self.max_arith_gas:
            raise ValueError(
                f"SANDBOX-LIMIT: arithmetic gas {self.arith_gas_used} exceeds max_arith_gas ({self.max_arith_gas})"
            )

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

    def _alloc_words(self, words: int) -> None:
        if words < 0:
            words = 0
        self.alloc_words += words
        if self.alloc_words > self.max_alloc_words:
            raise ValueError(f"SANDBOX-LIMIT: exceeded scalar word allocation limit ({self.max_alloc_words})")

    def _check_hashable_key(self, key: Any, *, _depth: int = 0) -> None:
        _meter_scalar_key(key, self._charge_gas, self._tick)

    def _safe_str_val(self, val: Any) -> str:
        if type(val) is str:
            res = val
        elif type(val) is int:
            res = format_int_capped(val, max_len=MAX_STR_LEN, label="str", gas_charge_fn=self._charge_gas)
        elif isinstance(val, Rat):
            res = format_rat_capped(val, max_len=MAX_STR_LEN, label="str", gas_charge_fn=self._charge_gas)
        elif type(val) is bool or val is None:
            res = str(val)
        elif isinstance(val, (Ticks, Rounds, Qubits)):
            c_s = format_int_capped(val.count, max_len=MAX_STR_LEN, label="str", gas_charge_fn=self._charge_gas)
            res = f"{type(val).__name__.lower()}({c_s})"
        else:
            raise ValueError(
                f"SANDBOX-FORBIDDEN: str() is restricted to scalar types (None, bool, int, str, rat, ticks, rounds, qubits); got {type(val).__name__}"
            )
        if len(res) > MAX_STR_LEN:
            raise ValueError(f"SANDBOX-LIMIT: string length {len(res)} > {MAX_STR_LEN}")
        self._tick(1 + len(res) // 64)
        self._alloc(len(res))
        return res

    def _iter_items_tracked(self, seq: Any, *, charge_alloc: bool = False) -> Any:
        if isinstance(seq, _SandboxRange):
            n = len(seq)
            if not charge_alloc:
                return seq
            if self.steps + n > self.max_steps:
                self._tick(self.max_steps - self.steps + 1)
            out = list(seq)
            self._alloc(n)
            return out
        if isinstance(seq, range):
            n = _range_len_checked([seq.start, seq.stop, seq.step], max_int_bits=self.max_int_bits, gas_fn=self._charge_gas)
            if self.steps + n > self.max_steps:
                self._tick(self.max_steps - self.steps + 1)
            out_r: list[int] = []
            b_step = beta_int(seq.step)
            for item in seq:
                self._tick(1)
                b_it = beta_int(item)
                self._charge_gas(gamma_1_cost(max(b_it, b_step)))
                self._alloc_words(1 + (b_it // 64))
                out_r.append(item)
            if charge_alloc:
                self._alloc(n)
            return out_r
        if isinstance(seq, _SandboxDict):
            return seq.keys()
        if isinstance(seq, dict):
            keys = list(seq.keys())
            n = len(keys)
            self._tick(n)
            if charge_alloc:
                self._alloc(n)
            return keys
        if isinstance(seq, _SandboxSet):
            return seq._d.keys()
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

    def _safe_cmp(self, op: ast.cmpop, left: Any, right: Any, *, _depth: int = 0) -> bool:
        if _depth > _MAX_CONTAINER_DEPTH:
            raise ValueError(f"SANDBOX-LIMIT: comparison depth > {_MAX_CONTAINER_DEPTH}")
        if isinstance(op, (ast.Is, ast.IsNot)):
            self._tick(1)
            if not (left is None or right is None or type(left) is bool or type(right) is bool):
                raise ValueError("SANDBOX-FORBIDDEN: 'is'/'is not' is only allowed with None or bool")
            res_is = left is right
            return res_is if isinstance(op, ast.Is) else not res_is
        if isinstance(op, ast.In):
            return self._safe_contains(left, right)
        if isinstance(op, ast.NotIn):
            return not self._safe_contains(left, right)

        if type(left) is int and type(right) is int:
            b_cmp = min(beta_int(left), beta_int(right)) if isinstance(op, (ast.Eq, ast.NotEq)) else max(beta_int(left), beta_int(right))
            self._charge_gas(gamma_1_cost(b_cmp))
            self._tick(1)
            if isinstance(op, ast.Eq):
                return left == right
            if isinstance(op, ast.NotEq):
                return left != right
            if isinstance(op, ast.Lt):
                return left < right
            if isinstance(op, ast.LtE):
                return left <= right
            if isinstance(op, ast.Gt):
                return left > right
            if isinstance(op, ast.GtE):
                return left >= right

        if isinstance(left, str) and isinstance(right, str):
            return self._safe_cmp_str(op, left, right)

        if (type(left) is list and type(right) is list) or (type(left) is tuple and type(right) is tuple):
            self._tick(1)
            la, lb = len(left), len(right)
            if isinstance(op, ast.Eq):
                if la != lb:
                    return False
                for x, y in zip(left, right):
                    if not self._safe_cmp(ast.Eq(), x, y, _depth=_depth + 1):
                        return False
                return True
            if isinstance(op, ast.NotEq):
                if la != lb:
                    return True
                for x, y in zip(left, right):
                    if not self._safe_cmp(ast.Eq(), x, y, _depth=_depth + 1):
                        return True
                return False
            for x, y in zip(left, right):
                if not self._safe_cmp(ast.Eq(), x, y, _depth=_depth + 1):
                    return self._safe_cmp(op, x, y, _depth=_depth + 1)
            return self._safe_cmp(op, la, lb, _depth=_depth + 1)

        if isinstance(left, _SandboxDict) and isinstance(right, _SandboxDict):
            self._tick(1)
            if not isinstance(op, (ast.Eq, ast.NotEq)):
                raise ValueError(f"TYPE-ERROR: '{type(op).__name__}' not supported between dicts")
            if len(left) != len(right):
                return isinstance(op, ast.NotEq)
            cur = left._head
            while cur is not None:
                nibs = right._charge_key(cur.key)
                slot = right._find_slot(nibs)
                if slot is None or not self._safe_cmp(ast.Eq(), cur.val, slot.val, _depth=_depth + 1):
                    return isinstance(op, ast.NotEq)
                cur = cur.next
            return isinstance(op, ast.Eq)

        if isinstance(left, dict) and isinstance(right, dict):
            self._tick(1)
            if not isinstance(op, (ast.Eq, ast.NotEq)):
                raise ValueError(f"TYPE-ERROR: '{type(op).__name__}' not supported between dicts")
            if len(left) != len(right):
                return isinstance(op, ast.NotEq)
            for k, v in left.items():
                self._tick(1)
                if k not in right or not self._safe_cmp(ast.Eq(), v, right[k], _depth=_depth + 1):
                    return isinstance(op, ast.NotEq)
            return isinstance(op, ast.Eq)

        if isinstance(left, _SandboxSet) and isinstance(right, _SandboxSet):
            self._tick(1)
            if isinstance(op, ast.Eq):
                return left == right
            if isinstance(op, ast.NotEq):
                return left != right
            if isinstance(op, ast.Lt):
                return left < right
            if isinstance(op, ast.LtE):
                return left <= right
            if isinstance(op, ast.Gt):
                return left > right
            if isinstance(op, ast.GtE):
                return left >= right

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
        self._tick(1)
        if isinstance(container, _SandboxRange):
            return container.contains_item(item)
        if isinstance(container, range):
            _range_len_checked([container.start, container.stop, container.step], max_int_bits=self.max_int_bits, gas_fn=self._charge_gas)
            if isinstance(container, range) and not container:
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
            b_max = max(beta_int(n), beta_int(st), beta_int(sp))
            self._charge_gas(gamma_1_cost(b_max))
            self._charge_gas(g_mul_cost(beta_int(step), b_max))
            if step > 0:
                return st <= n < sp and (n - st) % step == 0
            return sp < n <= st and (st - n) % (-step) == 0
        if isinstance(container, str):
            if not isinstance(item, str):
                raise ValueError("TYPE-ERROR: 'in <string>' requires string as left operand")
            return _kmp_contains(item, container, self._tick)
        if isinstance(container, (_SandboxDict, _SandboxSet)):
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
                self._charge_gas(gamma_1_cost(n))
                self._alloc(n)
                return left * k
            if isinstance(right, str) and type(left) is int:
                k = left if left > 0 else 0
                if len(right) > 0 and k > (MAX_STR_LEN // len(right) + 1):
                    raise ValueError(f"SANDBOX-LIMIT: string repetition exceeds MAX_STR_LEN ({MAX_STR_LEN})")
                n = len(right) * k
                if n > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: string repetition {n} > {MAX_STR_LEN}")
                self._charge_gas(gamma_1_cost(n))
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
                precheck_int_mul(left, right, label="int '*'", max_int_bits=self.max_int_bits)
                self._charge_gas(g_mul_cost(beta_int(left), beta_int(right)))
                res = check_int_bits(left * right, "int '*'", max_int_bits=self.max_int_bits)
                self._alloc_words(_words_for_int(res))
                return res
        elif op_type is ast.Add:
            if isinstance(left, str) and isinstance(right, str):
                n = len(left) + len(right)
                if n > MAX_STR_LEN:
                    raise ValueError(f"SANDBOX-LIMIT: string concat length {n} > {MAX_STR_LEN}")
                self._charge_gas(gamma_1_cost(n))
                self._alloc(n)
                return left + right
            if isinstance(left, (list, tuple)) and isinstance(right, (list, tuple)) and type(left) is type(right):
                self._alloc(len(left) + len(right))
                return left + right
            if type(left) is int and type(right) is int:
                check_int_bits(left, "int '+' lhs", max_int_bits=self.max_int_bits)
                check_int_bits(right, "int '+' rhs", max_int_bits=self.max_int_bits)
                self._charge_gas(gamma_1_cost(max(beta_int(left), beta_int(right))))
                res = check_int_bits(left + right, "int '+' result", max_int_bits=self.max_int_bits)
                self._alloc_words(_words_for_int(res))
                return res
        elif op_type is ast.Sub:
            if type(left) is int and type(right) is int:
                check_int_bits(left, "int '-' lhs", max_int_bits=self.max_int_bits)
                check_int_bits(right, "int '-' rhs", max_int_bits=self.max_int_bits)
                self._charge_gas(gamma_1_cost(max(beta_int(left), beta_int(right))))
                res = check_int_bits(left - right, "int '-' result", max_int_bits=self.max_int_bits)
                self._alloc_words(_words_for_int(res))
                return res
        elif op_type is ast.FloorDiv:
            res = _safe_floordiv(left, right, gas_fn=self._charge_gas)
            self._alloc_words(_words_for_int(res))
            return res
        elif op_type is ast.Mod:
            res = _safe_mod(left, right, gas_fn=self._charge_gas)
            self._alloc_words(_words_for_int(res))
            return res
        elif op_type is ast.Pow:
            return _safe_pow(left, right, max_int_bits=self.max_int_bits, gas_fn=self._charge_gas, alloc_words_fn=self._alloc_words)
        elif op_type is ast.LShift:
            return _safe_lshift(left, right, max_int_bits=self.max_int_bits, gas_fn=self._charge_gas, alloc_words_fn=self._alloc_words)

        op_fn = _BIN_OPS.get(op_type)
        if op_fn is None:
            raise ValueError(f"SANDBOX-FORBIDDEN: binop {op_type.__name__} forbidden")
        if op_type in (ast.Add, ast.Sub, ast.Mult) and isinstance(left, int) and isinstance(right, int):
            li = int(left)
            ri = int(right)
            check_int_bits(li, f"binop {op_type.__name__} lhs", max_int_bits=self.max_int_bits)
            check_int_bits(ri, f"binop {op_type.__name__} rhs", max_int_bits=self.max_int_bits)
            if op_type is ast.Mult:
                precheck_int_mul(li, ri, label="int '*'", max_int_bits=self.max_int_bits)
                self._charge_gas(g_mul_cost(beta_int(li), beta_int(ri)))
            else:
                self._charge_gas(gamma_1_cost(max(beta_int(li), beta_int(ri))))
        res = op_fn(left, right)
        if type(res) is int:
            check_int_bits(res, f"binop {op_type.__name__} result", max_int_bits=self.max_int_bits)
        elif isinstance(res, Rat):
            check_int_bits(res.value.numerator, f"binop {op_type.__name__} num", max_int_bits=self.max_int_bits)
            check_int_bits(res.value.denominator, f"binop {op_type.__name__} den", max_int_bits=self.max_int_bits)
        elif isinstance(res, (Qubits, Ticks, Rounds)):
            check_int_bits(res.count, f"binop {op_type.__name__} unit", max_int_bits=self.max_int_bits)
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
        elif isinstance(obj, _SandboxDict):
            if mname in ("copy", "get", "keys", "values", "items", "pop", "setdefault", "update", "clear"):
                return getattr(obj, mname)(*pos_args)
        elif isinstance(obj, _SandboxSet):
            if mname in ("add", "discard", "remove", "pop", "clear", "copy", "union", "intersection", "difference", "symmetric_difference", "issubset", "issuperset"):
                return getattr(obj, mname)(*pos_args)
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
                return _range_len_checked([obj.start, obj.stop, obj.step], max_int_bits=ev.max_int_bits, gas_fn=ev._charge_gas)
            return len(obj)

        def _t_range(*args: Any) -> _SandboxRange:
            ev._tick(1)
            arg_list = list(args)
            n = _range_len_checked(arg_list, max_int_bits=ev.max_int_bits, gas_fn=ev._charge_gas)
            if len(arg_list) == 1:
                st, sp, step = 0, arg_list[0], 1
            elif len(arg_list) == 2:
                st, sp, step = arg_list[0], arg_list[1], 1
            else:
                st, sp, step = arg_list[0], arg_list[1], arg_list[2]
            return _SandboxRange(st, sp, step, n, ev)

        def _t_sum(seq: Any, start: Any = 0) -> Any:
            acc = start
            for el in ev._iter_items_tracked(seq, charge_alloc=False):
                acc = ev._apply_binop(ast.Add, acc, el)
            return acc

        def _t_min(*args: Any) -> Any:
            if len(args) == 1:
                it = iter(ev._iter_items_tracked(args[0], charge_alloc=False))
                try:
                    best = next(it)
                except StopIteration as exc:
                    raise ValueError("min() arg is an empty sequence") from exc
                for el in it:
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
                it = iter(ev._iter_items_tracked(args[0], charge_alloc=False))
                try:
                    best = next(it)
                except StopIteration as exc:
                    raise ValueError("max() arg is an empty sequence") from exc
                for el in it:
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

        def _t_dict(*args: Any, **kwargs: Any) -> _SandboxDict:
            ev._tick(1)
            if len(args) > 1:
                raise ValueError("dict() takes at most 1 positional argument")
            out_d = _SandboxDict(ev)
            if args:
                out_d.update(args[0])
            if kwargs:
                out_d.update(kwargs)
            return out_d

        def _t_set(*args: Any) -> _SandboxSet:
            ev._tick(1)
            if len(args) > 1:
                raise ValueError("set() takes at most 1 positional argument")
            if not args:
                return _SandboxSet((), ev)
            return _SandboxSet(ev._iter_items_tracked(args[0], charge_alloc=False), ev)

        def _t_enumerate(seq: Any, start: int = 0) -> list[tuple[int, Any]]:
            if isinstance(start, bool) or type(start) is not int:
                raise ValueError("enumerate() start must be int")
            check_int_bits(start, "enumerate.start", max_int_bits=ev.max_int_bits)
            items = ev._iter_items_tracked(seq, charge_alloc=True)
            out_e: list[tuple[int, Any]] = []
            cur_i = start
            for el in items:
                ev._tick(1)
                b_ci = beta_int(cur_i)
                ev._charge_gas(gamma_1_cost(b_ci))
                ev._alloc_words(1 + (b_ci // 64))
                check_int_bits(cur_i, "enumerate.idx", max_int_bits=ev.max_int_bits)
                out_e.append((cur_i, el))
                cur_i += 1
            return out_e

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
                return _parse_signed_int_str(val, max_bits=ev.max_int_bits, label="int()", gas_charge_fn=ev._charge_gas)
            if isinstance(val, Rat):
                ev._charge_gas(gamma_2_cost(beta_rat(val)))
                res = int(val.value)
                check_int_bits(res, "int(Rat)", max_int_bits=ev.max_int_bits)
                return res
            res = int(val)
            check_int_bits(res, "int()", max_int_bits=ev.max_int_bits)
            return res

        def _t_abs(val: Any) -> Any:
            ev._tick(1)
            if isinstance(val, (float, complex)):
                return _raise_float(val)
            if isinstance(val, bool):
                return 1 if val else 0
            if type(val) is int:
                check_int_bits(val, "abs().in", max_int_bits=ev.max_int_bits)
                b_v = beta_int(val)
                ev._charge_gas(gamma_1_cost(b_v))
                res = -val if val < 0 else val
                check_int_bits(res, "abs()", max_int_bits=ev.max_int_bits)
                ev._alloc_words(1 + (b_v // 64))
                return res
            if isinstance(val, Rat):
                return abs(val)
            raise ValueError(f"SANDBOX-FORBIDDEN: abs() unsupported on {type(val).__name__}")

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
            "set": _t_set,
            "enumerate": _t_enumerate,
            "zip": _t_zip,
            "str": _t_str,
            "int": _t_int,
            "abs": _t_abs,
            "include_ftq": ev._builtin_include,
        })
        self._native_callable_ids = frozenset(
            id(v)
            for k, v in self.builtins_map.items()
            if k in {
                "len", "range", "sum", "min", "max", "all", "any", "sorted",
                "list", "tuple", "dict", "set", "enumerate", "zip", "str", "int",
                "abs", "bool", "include_ftq", "ceil_div", "floor_div", "rat",
                "ticks", "rounds", "rounds_to_ticks", "qubits",
            } and callable(v)
        )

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
            _scan_and_meter_numeric_literals(
                inc_src,
                max_int_bits=self.max_int_bits,
                charge_gas_fn=self._charge_gas,
            )
            try:
                with _unlimited_int_str_digits():
                    inc_tree = ast.parse(inc_src, mode="exec")
            except SyntaxError as exc:
                raise ValueError(f"FTQL-SYNTAX-ERROR: {path}: {exc}") from exc
            _validate_ast(inc_tree, max_int_bits=self.max_int_bits)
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
            seq = list(self._iter_items_tracked(val, charge_alloc=False)) if isinstance(val, (_SandboxRange, range, str, _SandboxDict, dict, _SandboxSet, set)) else list(val)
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
                msg_raw = self._eval_expr(stmt.msg, env) if stmt.msg is not None else "assert failed"
                msg_s = msg_raw if isinstance(msg_raw, str) and len(msg_raw) <= 256 else _safe_err_val(msg_raw)
                raise ValueError(f"FTQL-ASSERT-FAILED: {msg_s}")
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
            out = _SandboxDict(self)
            for k_node, v_node in zip(expr.keys, expr.values):
                if k_node is None:
                    val = self._eval_expr(v_node, env)
                    if not isinstance(val, (_SandboxDict, dict)):
                        raise ValueError("DICT-UNPACK-ERROR: expected dict for **unpack")
                    out.update(val)
                else:
                    k_val = self._eval_expr(k_node, env)
                    v_val = self._eval_expr(v_node, env)
                    out[k_val] = v_val
            return out
        if isinstance(expr, ast.Set):
            out_s = _SandboxSet((), self)
            for el_n in expr.elts:
                if isinstance(el_n, ast.Starred):
                    for item in self._iter_items_tracked(self._eval_expr(el_n.value, env), charge_alloc=False):
                        out_s.add(item)
                else:
                    out_s.add(self._eval_expr(el_n, env))
            return out_s
        if isinstance(expr, ast.ListComp):
            out_l: list[Any] = []
            def _emit(e_env: dict[str, Any]) -> None:
                out_l.append(self._eval_expr(expr.elt, e_env))
                self._alloc(1)
            self._eval_comp_gens(expr.generators, 0, env, _emit)
            return out_l
        if isinstance(expr, ast.DictComp):
            out_d = _SandboxDict(self)
            def _emit_d(e_env: dict[str, Any]) -> None:
                k_v = self._eval_expr(expr.key, e_env)
                v_v = self._eval_expr(expr.value, e_env)
                out_d[k_v] = v_v
            self._eval_comp_gens(expr.generators, 0, env, _emit_d)
            return out_d
        if isinstance(expr, ast.SetComp):
            out_sc = _SandboxSet((), self)
            def _emit_sc(e_env: dict[str, Any]) -> None:
                out_sc.add(self._eval_expr(expr.elt, e_env))
            self._eval_comp_gens(expr.generators, 0, env, _emit_sc)
            return out_sc
        if isinstance(expr, ast.UnaryOp):
            val = self._eval_expr(expr.operand, env)
            if isinstance(expr.op, ast.UAdd):
                return +val
            if isinstance(expr.op, ast.USub):
                res = -val
                if type(res) is int:
                    self._charge_gas(gamma_1_cost(beta_int(res)))
                    check_int_bits(res, "int unary '-'", max_int_bits=self.max_int_bits)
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
                if isinstance(obj, _SandboxRange):
                    return obj[sl]
                if isinstance(obj, (list, tuple, str, range)):
                    n_obj = _range_len_checked([obj.start, obj.stop, obj.step], max_int_bits=self.max_int_bits, gas_fn=self._charge_gas) if isinstance(obj, range) else len(obj)
                    s_a, s_b, s_c = sl.indices(n_obj)
                    n_out = _range_len_checked([s_a, s_b, s_c], max_range=max(MAX_RANGE_LEN, self.max_alloc), max_int_bits=self.max_int_bits, gas_fn=self._charge_gas)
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
                    if not isinstance(dval, (_SandboxDict, dict)):
                        raise ValueError("CALL-ERROR: **kwargs must be a dict")
                    if isinstance(dval, _SandboxDict):
                        cur_kw = dval._head
                        while cur_kw is not None:
                            if type(cur_kw.key) is not str:
                                raise ValueError("CALL-ERROR: **kwargs keys must be strings")
                            kw_args[cur_kw.key] = cur_kw.val
                            cur_kw = cur_kw.next
                    else:
                        kw_args.update(dval)
                else:
                    kw_args[kw.arg] = self._eval_expr(kw.value, env)
            if isinstance(fn_obj, _UserFunc):
                return self._call_user_func(fn_obj, pos_args, kw_args)
            if isinstance(fn_obj, _BoundSandboxMethod):
                return fn_obj(*pos_args, **kw_args)
            if callable(fn_obj):
                if id(fn_obj) in self._native_callable_ids:
                    return fn_obj(*pos_args, **kw_args)
                b_host = [self.max_alloc]
                host_pos = [_unwrap_for_host(a, _budget=b_host) for a in pos_args]
                host_kw = {k: _unwrap_for_host(v, _budget=b_host) for k, v in kw_args.items()}
                ret = fn_obj(*host_pos, **host_kw)
                return _wrap_from_host(ret, self, _budget=[self.max_alloc])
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
    ast.LShift: _safe_lshift,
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
        "set": set,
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
    max_alloc_words: int = MAX_ALLOC_WORDS,
    max_source_bytes: int = MAX_SOURCE_BYTES,
    max_int_bits: int | None = MAX_INT_BITS,
    max_arith_gas: int = DEFAULT_MAX_ARITH_GAS,
    return_env: bool = False,
    include_resolver: Any = None,
) -> dict[str, Any]:
    """Parse, statically sandbox-check, and deterministically evaluate an FTQL `.ftq` program."""
    if not isinstance(source_text, str):
        raise ValueError("FTQL source must be text")
    src_nbytes = len(source_text.encode("utf-8"))
    if src_nbytes > max_source_bytes:
        raise ValueError(
            f"SANDBOX-LIMIT: source byte size {src_nbytes} exceeds L_src ({max_source_bytes})"
        )
    pre_gas = [0]

    def _charge_pre(cost: int) -> None:
        if cost < 0:
            cost = 0
        pre_gas[0] += cost
        if pre_gas[0] > max_arith_gas:
            raise ValueError(
                f"SANDBOX-LIMIT: arithmetic gas {pre_gas[0]} exceeds max_arith_gas ({max_arith_gas})"
            )

    _scan_and_meter_numeric_literals(
        source_text,
        max_int_bits=max_int_bits,
        charge_gas_fn=_charge_pre,
    )
    try:
        with _unlimited_int_str_digits():
            tree = ast.parse(source_text, mode="exec")
    except SyntaxError as exc:
        raise ValueError(f"FTQL-SYNTAX-ERROR: {exc}") from exc
    _validate_ast(tree, max_int_bits=max_int_bits)
    builtins_map = _safe_builtins(extra_api or {})
    ev = _SandboxEvaluator(
        builtins_map,
        max_steps=max_steps,
        max_depth=max_depth,
        max_alloc=max_alloc,
        max_alloc_words=max_alloc_words,
        max_int_bits=max_int_bits,
        max_arith_gas=max_arith_gas,
        initial_arith_gas=pre_gas[0],
        include_resolver=include_resolver,
    )
    with sandbox_scalar_context(
        max_int_bits=max_int_bits,
        gas_charge_fn=ev._charge_gas,
        alloc_words_fn=ev._alloc_words,
    ):
        env = ev.run_module(tree)
    if return_env:
        return _unwrap_env_for_host(env, max_nodes=max_alloc)
    if "ENTRY" not in env:
        raise ValueError("FTQL-MISSING-ENTRY: .ftq script must bind top-level ENTRY = entry(...)")
    entry_obj = _unwrap_for_host(env["ENTRY"], _budget=[max_alloc])
    if not isinstance(entry_obj, dict) or entry_obj.get("_ftql_kind") != "entry":
        raise ValueError("FTQL-INVALID-ENTRY: top-level ENTRY must be constructed via entry(...)")
    return entry_obj
