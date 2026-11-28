"""Check the signed logical columns of the physical two-window carry circuit."""

from itertools import product


def _pass_stage(images, ticks):
    """Conjugate X and Z generators, represented as (-1)^s X(x)Z(z)."""
    width = len(images) // 2
    if not isinstance(ticks, (list, tuple)) or not ticks:
        raise ValueError("empty or invalid rail shift section")
    for tick in ticks:
        busy = set()
        for op in tick:
            name, *sites = op
            if (name not in ("CX", "I", "H", "Z") or len(sites) != (2 if name == "CX" else 1)
                    or any(type(q) is not int or not 0 <= q < width for q in sites)
                    or busy.intersection(sites) or len(set(sites)) != len(sites)):
                raise ValueError("invalid physical rail shift operation")
            busy.update(sites)
            if name == "I":
                continue
            source = 1 << sites[0]
            target = 1 << sites[-1]
            for image in images:
                x, z, sign = image
                if name == "CX":
                    if x & source:
                        x ^= target
                    if z & target:
                        z ^= source
                elif name == "H":
                    crosses = bool(x & source), bool(z & source)
                    if crosses[0] != crosses[1]:
                        x ^= source
                        z ^= source
                    if all(crosses):
                        sign ^= 1
                elif x & source:  # conjugation by Z
                    sign ^= 1
                image[:] = x, z, sign
        if len(busy) != width:
            raise ValueError("missing idle or gate at the rail shift cut")


def _walsh_column(old, h, b, t):
    """Four signed branches, with the common denominator two suppressed."""
    for u, v in product(range(2), repeat=2):
        yield old, u + 2*b + 4*v, (-1)**(h*u + t*v)


def _ideal_cuts(old, h, b, t, constants):
    """Reference arithmetic on ordinary binary data and a fully dirty borrower."""
    bits = [(old >> i) & 1 for i in range(5)]

    def output():
        return sum(k << i for i, k in enumerate(bits)), h, b, t

    for i in (0, 1):
        j = 2*i
        bits[j+2] ^= (bits[j] + bits[j+1] + constants[i]) // 2
        yield output()
    # A dirty borrower may already contribute h to the majority after loading
    # the carry. Compensate exactly where the third majority depends on h.
    t ^= h * (b ^ constants[2])
    yield output()
    h ^= bits[4]
    yield output()
    t ^= (h + b + constants[2]) // 2
    yield output()
    h ^= bits[4]
    yield output()


def verify_logical_shift(constants, stages):
    """Prove the six logical cut maps up to an irrelevant common vacuum phase.

    The verifier takes the elementary operations as supplied. It checks every
    input including an unknown borrowed qubit and an unknown carry target.
    """
    if (not isinstance(constants, (tuple, list)) or len(constants) != 3
            or any(type(k) is not int or k not in (0, 1) for k in constants)):
        raise ValueError("expected three public bits")
    if not isinstance(stages, (tuple, list)) or len(stages) != 6:
        raise ValueError("expected two old carries, prebias, load, new carry, and unload")
    images = [[1 << q, 0, 0] for q in range(40)] + [[0, 1 << q, 0] for q in range(40)]
    words = tuple(product(range(32), range(2), range(2), range(2)))
    ideals = {word: list(_ideal_cuts(*word, constants)) for word in words}
    for cut, stage in enumerate(stages):
        _pass_stage(images, stage)
        if any(x or sign for x, _, sign in images[40:]):
            raise ValueError(f"cut {cut+1} fails to preserve the rail vacuum")
        # C X_i X_j |vac> = (C X_i C†)(C X_j C†) C|vac>. The rightmost
        # Z vanishes on the vacuum. The left Z contributes its overlap with
        # the right X. This reads absolute relative signs without a path sum.
        physical = {}
        for old, r in product(range(32), range(8)):
            x, z, sign = images[old]
            other_x, _, other_sign = images[32 + r]
            phase = sign ^ other_sign ^ ((z & other_x).bit_count() % 2)
            physical[old, r] = x ^ other_x, (-1)**phase
        for word in words:
            actual = {}
            for old, r, amplitude in _walsh_column(*word):
                label, sign = physical[old, r]
                actual[label] = actual.get(label, 0) + sign * amplitude
            ideal = {(1 << old) | (1 << (32+r)): amplitude
                     for old, r, amplitude in _walsh_column(*ideals[word][cut])}
            if actual != ideal:
                raise ValueError(f"decoded signed column mismatch at cut {cut+1} for input {word}")
            if cut == 5:
                _, h, b, t = ideals[word][cut]
                incoming = (ideals[word][1][0] >> 4) & 1
                if (h, b, t) != (word[1], word[2], word[3] ^ ((incoming + b + constants[2]) // 2)):
                    raise ArithmeticError("borrower cleanup or new carry mismatch")
    return dict(columns_per_cut=len(words), cuts_verified=len(stages),
                logical_columns_checked=len(words)*len(stages),
                method="signed Pauli conjugation followed by exact Walsh-column comparison",
                borrowed_bit_restored=True, incoming_data_preserved=True,
                ideal_intermediate_recovery=False)


def verify_workload_prefix(width, constants):
    """Bind the eight-window ports to the first three forward carries at width N."""
    from .carry_workload import constant_adder

    if type(width) is not int or not 5 <= width <= 512:
        raise ValueError("a three-forward-carry workload needs width 5..512")
    if (not isinstance(constants, (tuple, list)) or len(constants) != 3
            or any(type(k) is not int or k not in (0, 1) for k in constants)):
        raise ValueError("expected three public bits")
    addend = 1 + sum(bit << (i+1) for i, bit in enumerate(constants))
    tape = constant_adder(width, addend).ops
    # The compiler's known-zero carry is one CCX; its known-one carry has
    # four X conjugations plus X on the target around that CCX.
    prefix_length = sum(1 if bit == 0 else 6 for bit in constants)
    ports = (0, 1, width, 2, width+1, 4, 3, width+2)
    for old, h, b, t in product(range(32), range(2), range(2), range(2)):
        input_word = old | (h << 5) | (b << 6) | (t << 7)
        state = sum(((input_word >> i) & 1) << q for i, q in enumerate(ports))
        for op in tape[:prefix_length]:
            if op.kind not in ("CCX", "X"):
                raise ValueError("unexpected instruction in forward-carry prefix")
            if all((state >> q) & 1 for q in op.qubits[:-1]):
                state ^= 1 << op.qubits[-1]
        final_old, final_h, final_b, final_t = list(_ideal_cuts(old, h, b, t, constants))[-1]
        word = final_old | (final_h << 5) | (final_b << 6) | (final_t << 7)
        expected = sum(((word >> i) & 1) << q for i, q in enumerate(ports))
        if state != expected:
            raise ValueError(f"three-stage physical port map differs from compiled prefix on {input_word}")
    return dict(width=width, representative_addend=addend, prefix_operations=prefix_length,
                physical_logical_wire_ids=list(ports), borrowed_data_index=4,
                next_data_index=3, basis_inputs_checked=256, forward_stages=3)


def _folded_archive(old, h):
    """One-hot column after the row fold and root swap, in closed form."""
    root = 23  # (7,1) in the shifted old grid
    d = old >> 4
    word = (h << root) | (d << 32)
    if d == 0:
        return word | (1 << old)
    # The vertical fold keeps the row-2 source; row 1 acquires its prefix
    # parities. The source at column x contributes to prefix columns >= x.
    if old & 8:
        word |= 1 << old
    x = 2*(old & 3) + ((old >> 2) & 1)
    for column in range(x, 7):
        row1_site = 16 + column//2 + 4*(column % 2)
        word |= 1 << row1_site
    return word


def _basis_image(images, excitations):
    label = sign = 0
    for q in excitations:
        x, z, s = images[q]
        sign ^= s ^ ((z & label).bit_count() % 2)
        label ^= x
    return label, (-1)**sign


def verify_folded_logical_shift(constants, stages):
    """Check true arrival of d at rail 32, its local use, and restoration of h."""
    if (not isinstance(constants, (tuple, list)) or len(constants) != 3
            or any(type(k) is not int or k not in (0, 1) for k in constants)):
        raise ValueError("expected three public bits")
    if not isinstance(stages, (tuple, list)) or len(stages) != 5:
        raise ValueError("expected two old carries, fold and swap, third carry, and return")
    width = 37
    images = [[1 << q, 0, 0] for q in range(width)] + [[0, 1 << q, 0] for q in range(width)]
    words = tuple(product(range(32), range(2), range(2), range(2)))
    for cut, stage in enumerate(stages):
        _pass_stage(images, stage)
        if any(x or sign for x, _, sign in images[width:]):
            raise ValueError(f"folded cut {cut+1} fails to preserve the vacuum")
        for old, h, b, t in words:
            # Independent binary majority action in the logical input order.
            updated = old
            for s in range(min(cut+1, 2)):
                j = 2*s
                jump = (constants[s] + ((updated >> j) & 1) + ((updated >> (j+1)) & 1)) // 2
                updated ^= jump << (j+2)
            new_t = t if cut < 3 else t ^ (((updated >> 4) + b + constants[2]) // 2)
            prefix = _folded_archive(updated, h) if cut in (2,3) else (1 << updated) | (h << 32)
            actual, ideal = {}, {}
            for v in range(2):
                rail = 33 + b + 2*v
                occupied = [old, 32, rail] if h else [old, rail]
                out, sign = _basis_image(images, occupied)
                actual[out] = actual.get(out, 0) + sign * (-1)**(v*t)
                ideal[prefix | (1 << rail)] = (-1)**(v*new_t)
            if actual != ideal:
                raise ValueError(f"folded decoded column mismatch at cut {cut+1} for {(old,h,b,t)}")
    return dict(columns_per_cut=len(words), cuts_verified=5, logical_columns_checked=5*len(words),
                method="signed Pauli images and exact two-term Walsh columns",
                loaded_carry_site=32, evacuated_borrower_site=23,
                borrowed_bit_restored=True, incoming_data_preserved=True,
                ideal_intermediate_recovery=False)
