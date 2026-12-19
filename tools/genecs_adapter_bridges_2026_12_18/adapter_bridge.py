"""Single-sheet CSS Z adapter for two connected port subsets.

Builds a finite alternative to a replicated ladder. Distance evidence belongs
to the separate graph and circuit checkers. No synthesis heuristics are imported.
"""
from ftqc_codes import gf2
from ftqc_gadgets.surgery_geometry import adapter
from ftqc_uhr_cards.hybrid_bridge import _bits, _pair_overlap_vertices, _horton_mcb


def build_adapter(*, n_a, hx_a, hz_a, op_a, n_b, hx_b, hz_b, op_b,
                  axis="Z", m_layers=1, c_links, **unused):
    if axis != "Z" or m_layers != 1:
        raise ValueError("one sheet per side, Z only")
    if not (0 < op_a < 1 << n_a and 0 < op_b < 1 << n_b):
        raise ValueError("invalid port support")
    n = n_a + n_b
    target = op_a | (op_b << n_a)
    ports = _bits(target)
    left = op_a.bit_count()
    right = len(ports) - left
    if not 2 <= c_links <= min(left, right):
        raise ValueError("not enough distinct ports")
    hx = list(hx_a) + [r << n_a for r in hx_b]
    hz = list(hz_a) + [r << n_a for r in hz_b]
    nv = len(ports)
    edges = []
    lookup = {}
    degrees = [0] * nv

    def edge(u, v):
        pair = tuple(sorted((u, v)))
        if pair not in lookup:
            lookup[pair] = len(edges)
            edges.append(pair)
            degrees[u] += 1
            degrees[v] += 1
        return lookup[pair]

    lifts = []
    for row in hx:
        overlap = [i for i, q in enumerate(ports) if (row >> q) & 1]
        if len(overlap) % 2:
            raise ValueError("target anticommutes with an X check")
        pairs = _pair_overlap_vertices(overlap, set(lookup), degrees)
        lifts.append(sum(1 << edge(u, v) for u, v in pairs))
    # Each shore contains a port path. Extra chords supply expansion, which
    # is verified directly for each actual support, never assumed from degree.
    for offset, size in ((0, left), (left, right)):
        for jump in (1, 4, 7):
            for i in range(size):
                j = (i + jump) % size
                if i != j:
                    edge(offset+i, offset+j)
    faces = _horton_mcb(nv, edges)
    internal = len(edges)
    path = [(i, i+1) for i in range(c_links-1)]
    join = adapter(c_links, path, path)
    remap = lambda i: i if i < c_links else left+i-c_links
    idx = [edge(remap(i), remap(j)) for i, j in join["edges"]]
    for mask in join["faces"]:
        faces.append(sum(1 << idx[j] for j in _bits(mask)))
    if len(edges)-internal != c_links or len(faces) != len(edges)-nv+1:
        raise ValueError("wrong adapter dimension")
    incidence = [0]*nv
    for j, (u, v) in enumerate(edges):
        incidence[u] |= 1 << j
        incidence[v] |= 1 << j
    if any((f & row).bit_count() % 2 for row in incidence for f in faces):
        raise ValueError("cycle with boundary")
    if gf2.rank(faces) != len(faces):
        raise ValueError("dependent cycles")
    mx = [r | (l << n) for r, l in zip(hx, lifts)] + [f << n for f in faces]
    mz = hz + [(1 << q) | (row << n) for q, row in zip(ports, incidence)]
    return dict(axis="Z", n_a=n_a, n_b=n_b, n_base=n, n_merged=n+len(edges),
                n_bridge_ancillas=len(edges), m_layers=1, c_links=c_links,
                hx_base=hx, hz_base=hz, hx_merged=mx, hz_merged=mz, v_target=target,
                max_wx=max(map(int.bit_count, mx)), max_wz=max(map(int.bit_count, mz)),
                x_port_min_cut=len(edges)-internal, ports=ports, edges=edges, faces=faces,
                left=left, lifts=lifts, internal=internal)
