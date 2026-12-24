"""Compile a public constant into the end gates of one fixed Cuccaro carry path."""
import argparse
import json
from pathlib import Path

from ftqc_compose.__main__ import digest
from .cuccaro_reverse import ordered_increment_path


def compile_addend(width, addend):
    """Return (prefix, common carry circuit, suffix). Scratch starts and ends at zero."""
    if type(width) is not int or width < 3:
        raise ValueError("expected integer width >= 3")
    if type(addend) is not int or not 0 <= addend < 1 << width:
        raise ValueError("addend must fit the specified width")
    bits = [(addend >> i) & 1 for i in range(width)]
    # Carry K_i uses slot width+i-1. Middle data wires hold Y_i = x_i XOR a_i.
    flips = [(i,) for i in range(1, width-1) if bits[i]]
    if bits[1]:
        flips.append((width,))
    flips.extend((width+i,) for i in range(1, width-1) if bits[i] != bits[i+1])
    # K_1 = a_0 x_0 XOR a_1. The low data wire is unchanged until cleanup.
    load = [(0, width)] if bits[0] else []
    low_sum = [(0,)] if bits[0] else []
    return flips + load, ordered_increment_path(width), load + flips + low_sum


def apply(gates, state):
    for *controls, target in gates:
        if all((state >> q) & 1 for q in controls):
            state ^= 1 << target
    return state


def midpoint(width):
    """Seven gates around the top sum, in standard A,B,C,D,E,F order."""
    if width < 4:
        raise ValueError("two forward stages require at least four bits")
    path = ordered_increment_path(width)
    window = path[width-4:width+3]
    a,b,c = window[0]
    incoming,d,e = window[1]
    top_control,f = window[2]
    wires = (a,b,c,d,e,f)
    if incoming != c or top_control != e or len(set(wires)) != 6:
        raise ValueError("wrong carry, central sum or wire alias")
    gates = tuple(tuple(wires.index(q) for q in gate) for gate in window)
    expected = ((0,1,2),(2,3,4),(4,5),(2,3,4),(2,3),(0,1,2),(0,1))
    if gates != expected:
        raise ValueError("gate order differs from the reverse midpoint")
    return dict(wires=wires, gates=gates)


def report(width=512):
    mask = (1 << width) - 1
    alternate = sum(1 << i for i in range(0, width, 2))
    commands = sorted({0, 1, 2, mask, alternate, mask ^ alternate, 1 << (width-1)})
    trials = 0
    for a in commands:
        prefix, path, suffix = compile_addend(width, a)
        for x in sorted({0, 1, mask, mask//2, alternate, (-a) & mask, (1-a) & mask}):
            if apply(prefix + path + suffix, x) != ((x+a) & mask):
                raise ValueError("sum or cleaned scratch differs from integer addition")
            trials += 1
    # This truth table is the inductive step, valid independently at each place.
    rows = []
    for constant in (0, 1):
        for next_constant in (0, 1):
            for x in (0, 1):
                for carry in (0, 1):
                    stored = (constant ^ next_constant) ^ ((x ^ constant) & (carry ^ constant))
                    if stored ^ next_constant != (x + constant + carry) // 2:
                        raise ValueError("shifted carry differs from majority")
                    rows.append([constant, next_constant, x, carry, stored])
    return dict(width=width, public_constants=2**width, carry_rows=rows,
                clean_scratch=width-1, common_path_gates=len(path),
                common_path_sha256=digest(path), midpoint=midpoint(width),
                full_width_basis_controls=trials, boundaries="ideal reversible gates",
                physical_end_to_end_certified=False)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", type=Path)
    args = cli.parse_args()
    result = json.dumps(report(), indent=2) + "\n"
    if args.verify:
        if result != args.verify.read_text():
            cli.exit(2, "public-frame receipt differs\n")
        print("Verified the all-command logical carry recurrence and midpoint gate order.")
    else:
        print(result, end="")
