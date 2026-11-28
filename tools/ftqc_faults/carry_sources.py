"""Transport physical fault-source sets on the X and Z components of a Pauli expansion.

Each wire holds a pair of immutable sets. If the output error has a Pauli term
with an X (respectively Z) component on this wire, at least one location in
that component's set fired. A single faulty gate has the same source ID on
all its legs. These are necessary support conditions, not independent events.
"""
_ARITY = {"I": 1, "X": 1, "H": 1, "T": 1, "TDG": 1, "CX": 2, "CCZ": 3}


def clean(wires):
    if type(wires) is not int or wires < 1:
        raise ValueError("expected positive wire count")
    return [(frozenset(), frozenset()) for _ in range(wires)]


def advance(incoming, ticks, instance):
    """Propagate the incoming envelope through one fully occupied physical stage."""
    if type(instance) is not str or not instance:
        raise ValueError("expected a nonempty source instance")
    # Keep the input immutable so it can also be used for independent cut replay.
    state = [(frozenset(x), frozenset(z)) for x, z in incoming]
    old_sources = set().union(*(part for pair in state for part in pair))
    for time, tick in enumerate(ticks):
        busy = set()
        for slot, (op, *qs) in enumerate(tick):
            if (op not in _ARITY or len(qs) != _ARITY[op] or len(set(qs)) != len(qs)
                    or any(type(q) is not int or q < 0 or q >= len(state) for q in qs)
                    or busy.intersection(qs)):
                raise ValueError("malformed operation or overlapping tick")
            busy.update(qs)
            site = (instance, time, slot)
            if site in old_sources:
                raise ValueError("duplicate physical source at handoff")
            axes = [list(state[q]) for q in qs]
            if op == "H":
                axes[0].reverse()
            elif op in ("T", "TDG"):
                axes[0][1] |= axes[0][0]
            elif op == "CX":
                axes[1][0] |= axes[0][0]
                axes[0][1] |= axes[1][1]
            elif op == "CCZ":
                # X on either other leg can induce Z here in the CZ expansion.
                for j in range(3):
                    axes[j][1] |= axes[(j+1)%3][0] | axes[(j+2)%3][0]
            for q, (x, z) in zip(qs, axes):
                state[q] = (x | {site}, z | {site})
        if busy != set(range(len(state))):
            raise ValueError("tick must include all live wires and idles")
    return state
