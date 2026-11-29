"""A constant-specialized four-bit carry circuit on surface corners with a cold work qubit."""
import argparse
from fractions import Fraction
import json
from math import prod
from pathlib import Path

from .__main__ import digest
from .carry_handoff import _recover
from .protected_pair import transport
from .surface_universal import recovery_table
from ftqc_codes.codes import rotated_surface

P = Fraction(1, 10000)
PATCHES = [tuple(x+i+6*(y+j) for j in range(3) for i in range(3))
           for x,y in ((0,0),(3,0),(0,4),(3,4))]
CORNERS = (8,6,2,0)
PORTS = tuple(p[c] for p,c in zip(PATCHES,CORNERS))
A,B,D,F = PORTS
T = 20
DATA = set().union(*PATCHES)


def compact():
    """Send both positive surface logical strings to the selected corner."""
    rows = [[], [], []]
    for patch,corner in zip(PATCHES,CORNERS):
        y,x = divmod(corner,3)
        row = patch[3*y:3*y+3]
        col = patch[x::3]
        if x == 0:
            row = row[::-1]
        if y == 0:
            col = col[::-1]
        rows[0].extend([("CX",row[0],row[1]), ("CX",col[1],col[0])])
        rows[1].append(("CX",row[1],row[2]))
        rows[2].append(("CX",col[2],col[1]))
    return rows


def fill(row, live):
    sites = [q for _,*qs in row for q in qs]
    if len(sites) != len(set(sites)) or not set(sites) <= live:
        raise ValueError("overlapping gates or unallocated operands")
    for _,*qs in row:
        if any(abs(i//6-j//6) + abs(i%6-j%6) != 1 for i,j in zip(qs,qs[1:])):
            raise ValueError("nonlocal pulse")
    return row + [("I",q) for q in sorted(live - set(sites))]


def ccx(target, path):
    if target not in path or len(set(path)) != 3:
        raise ValueError("invalid three-site Toffoli")
    return [[("H",target)], [("CCZ",*path)], [("H",target)]]


def flips(sites):
    return [("X",site) for site in sites]


def circuit(command):
    if type(command) is not int or not 0 <= command < 16:
        raise ValueError("expected a four-bit command")
    low,second,third,high = [(command >> i) & 1 for i in range(4)]
    # Start the cold meter at zero. Compute c_2 XOR a_2 as a control for c_3.
    load = []
    masks = []
    if low:
        if second:
            masks = [flips([A,B])]
        load = ccx(T, (B,A,T))
    elif second:
        # A is a borrowed bit on the shortest B--T path; restore it exactly.
        load = [[("CX",B,A)], [("CX",A,T)]] * 2
    rows = masks + load
    toggle_t = (low & second) ^ third
    shifts = ([T] if toggle_t else []) + ([D] if third else [])
    if shifts:
        rows.append(flips(shifts))
    rows += ccx(F,(T,D,F)) + [[("CX",T,D)]]
    if toggle_t:
        rows.append(flips([T]))
    rows += load[::-1] + masks
    if low:
        rows.append([("CX",A,B)])
    final = flips(q for q,on in zip(PORTS,(low,second,third,third^high)) if on)
    if final:
        rows.append(final)
    bookend = compact()
    live = DATA | {T}
    return ([fill(r,DATA) for r in bookend] + [fill([("R",T)],live)]
            + [fill(r,live) for r in rows] + [fill(r,DATA) for r in bookend[::-1]])


def cone_counts(layers):
    """Count all locations intersecting the backwards support of each output observable."""
    counts = []
    for patch, corner in zip(PATCHES,CORNERS):
        y,x = divmod(corner,3)
        logical_z = sum(1 << q for q in patch[3*y:3*y+3])
        logical_x = sum(1 << q for q in patch[x::3])
        for observable in ((0,logical_z),(logical_x,0)):
            terms = {observable}
            hits = 0
            for layer in reversed(layers):
                for gate,*sites in layer:
                    mask = sum(1 << q for q in sites)
                    if any((x|z) & mask for x,z in terms):
                        hits += 1
                        if gate in ("H","CX","CCZ"):
                            terms = transport(terms,(gate,*sites))
                        elif gate not in ("I","X","R"):
                            raise ValueError("unknown cone operation")
            counts.append(hits)
    return counts
