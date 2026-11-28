"""Uniform two-pass mesh routing for a cyclic shift of arbitrary quantum symbols."""

from functools import lru_cache

from .carry_rails import physical_round, route_permutation


@lru_cache(maxsize=1024)
def _layout(modulus):
    """Construct the immutable placement once per modulus."""

    def shape(b):
        h, r = divmod(modulus, b)
        width = b + (r+h-1)//h
        height = h + bool(r)
        return width+height, width*height, b, width, height

    _, area, span, width, height = min(shape(b) for b in range(1, modulus+1))
    h, r = divmod(modulus, span)
    # Each cyclic block contains the same span base columns, then a prefix
    # of the extra columns. Their total length is modulus.
    colors = []
    common, extra = divmod(r, h)
    for block in range(h):
        colors.extend(range(span + common + (block < extra)))
    placement = [(j//span)*width + color for j, color in enumerate(colors)]
    if (len(set(placement)) != modulus or len(colors) != modulus or
            any(len({colors[(j+k) % modulus] for k in range(span)}) != span
                for j in range(modulus))):
        raise ArithmeticError("cyclic column spacing or placement collision")
    return width, height, span, tuple(placement)


def mesh_layout(modulus):
    """Fixed placement of the indexed tokens on a rectangle of the square lattice."""
    if type(modulus) is not int or modulus <= 0:
        raise ValueError("expected a positive integer modulus")
    width, height, span, placement = _layout(modulus)
    area = width*height
    return dict(modulus=modulus, width=width, height=height, physical_sites=area,
                placement=list(placement), row_span=span, depth=3*(width+height),
                swap_rounds=width+height, padding_sites=area-modulus)


def _line_pass(lines, targets):
    """Fill unconstrained slots in order and route each line simultaneously."""
    length = len(lines[0])
    layers = [[] for _ in range(length)]
    for line in lines:
        wanted = [targets.get(site) for site in line]
        occupied = {j for j in wanted if j is not None}
        if len(occupied) != sum(j is not None for j in wanted):
            raise ValueError("duplicate target within a mesh line")
        missing = iter(j for j in range(length) if j not in occupied)
        permutation = [next(missing) if target is None else target for target in wanted]
        for t, swaps in enumerate(route_permutation(permutation)):
            layers[t].extend((line[q], line[q+1]) for q in swaps)
    return layers


def mesh_route(modulus, shift):
    """Move indexed source j to j+shift mod modulus, and dummies to dummy sites."""
    if type(shift) is not int:
        raise ValueError("expected an integer shift")
    layout = mesh_layout(modulus)
    width, height, placement = (layout[k] for k in ("width", "height", "placement"))
    rows = [list(range(y*width, (y+1)*width)) for y in range(height)]
    row_targets, column_targets = {}, {}
    for j, source in enumerate(placement):
        target = placement[(j+shift) % modulus]
        column = target % width
        row_targets[source] = column
        column_targets[(source//width)*width + column] = target//width
    return _line_pass(rows, row_targets) + _line_pass(list(zip(*rows)), column_targets)


def verify_mesh(modulus, shift, route):
    """Trace each tensor factor, check dense schedule counts, and expose the dummies."""
    if type(shift) is not int:
        raise ValueError("expected an integer shift")
    layout = mesh_layout(modulus)
    area, width = layout["physical_sites"], layout["width"]
    if not isinstance(route, (list, tuple)) or len(route) != layout["swap_rounds"]:
        raise ValueError("wrong number of physical mesh rounds")
    labels = list(range(area))
    swaps = 0
    for layer in route:
        touched = set()
        for edge in layer:
            if not isinstance(edge, (list, tuple)) or len(edge) != 2:
                raise ValueError("invalid mesh edge")
            a, b = edge
            if any(type(q) is not int or not 0 <= q < area or q in touched for q in edge):
                raise ValueError("invalid or overlapping mesh sites")
            if abs(a//width-b//width) + abs(a%width-b%width) != 1:
                raise ValueError("nonlocal mesh edge")
            touched.update(edge)
            labels[a], labels[b] = labels[b], labels[a]
            swaps += 1
    placement = layout["placement"]
    for j, source in enumerate(placement):
        if labels[placement[(j+shift) % modulus]] != source:
            raise ValueError("incorrect cyclic shift")
    dummy_sites = sorted(set(range(area))-set(placement))
    dummy_sources = [labels[q] for q in dummy_sites]
    if sorted(dummy_sources) != dummy_sites:
        raise ValueError("indexed symbol entered dummy output")
    depth = layout["depth"]
    return dict(**layout, shift=shift % modulus, swaps=swaps, physical_cx=3*swaps,
                physical_idles=depth*area-6*swaps, physical_locations=depth*area-3*swaps,
                qubit_ticks=depth*area, output_rail_cone_size=depth, phase_free=True,
                verified_columns=area, dummy_sites=dummy_sites, dummy_sources=dummy_sources)


def mesh_ticks(modulus, shift, route):
    """Emit one occupied elementary CX or idle per touched register coordinate."""
    width = verify_mesh(modulus, shift, route)["physical_sites"]
    for matching in route:
        yield from physical_round(matching, width=width, layout="plaquettes")
