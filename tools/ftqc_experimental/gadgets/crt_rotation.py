"""Route a known cyclic shift of a one-hot register on a fixed square grid."""

from math import isqrt

from ftqc_gadgets.carry_rails import physical_round, route_permutation


def _parameters(modulus, shift):
    if type(modulus) is not int or modulus < 1 or type(shift) is not int:
        raise ValueError("require a positive integer modulus and an integer shift")
    side = 1 + isqrt(modulus-1)
    dest = [(j+shift) % modulus if j < modulus else j for j in range(side**2)]
    return side, dest


def _columns(side, dest):
    """Decompose a regular source-row/destination-row multigraph into matchings."""
    buckets = [[[] for _ in range(side)] for _ in range(side)]
    for source,target in enumerate(dest):
        buckets[source//side][target//side].append(source)
    colors = [-1]*len(dest)
    for color in range(side):
        owner = [-1]*side

        def augment(row,seen):
            for target, edges in enumerate(buckets[row]):
                if edges and target not in seen:
                    seen.add(target)
                    if owner[target] == -1 or augment(owner[target],seen):
                        owner[target] = row
                        return True
            return False

        for row in range(side):
            if not augment(row,set()):
                raise ArithmeticError("no perfect matching in regular row graph")
        for target,row in enumerate(owner):
            source = buckets[row][target].pop()
            colors[source] = color
    return colors


def _line_pass(labels, lines, keys):
    """Route each line independently and charge the same deadline to every line."""
    layers = [[] for _ in range(len(lines))]
    for line in lines:
        order = [keys[labels[site]] for site in line]
        for t, swaps in enumerate(route_permutation(order)):
            for i in swaps:
                a, b = line[i:i+2]
                layers[t].append((a,b))
                labels[a], labels[b] = labels[b], labels[a]
    return layers


def rotation_route(modulus,shift):
    """Three fixed-length grid passes; return successive disjoint SWAP edge lists."""
    side,dest = _parameters(modulus,shift)
    labels = list(range(side**2))
    rows = [list(range(y*side,(y+1)*side)) for y in range(side)]
    columns = list(zip(*rows))
    route = _line_pass(labels, rows, _columns(side,dest))
    route += _line_pass(labels, columns, [t//side for t in dest])
    route += _line_pass(labels, rows, [t%side for t in dest])
    if any(dest[item] != j for j,item in enumerate(labels)):
        raise ArithmeticError("grid routing did not reach declared destinations")
    return route


def _check_round(edges, side):
    touched = set()
    for pair in edges:
        if not isinstance(pair,(tuple,list)) or len(pair) != 2:
            raise ValueError("invalid grid edge")
        a,b = pair
        if any(type(j) is not int or not 0 <= j < side**2 or j in touched for j in pair):
            raise ValueError("invalid or overlapping grid sites")
        if abs(a//side-b//side) + abs(a%side-b%side) != 1:
            raise ValueError("nonlocal grid edge")
        touched.update(pair)


def rotation_ticks(modulus,shift,route):
    """Generate every elementary CX and idle for an audited route."""
    verify_rotation(modulus,shift,route)
    side = 1+isqrt(modulus-1)
    for matching in route:
        yield from physical_round(matching, width=side**2, layout="plaquettes")


def verify_rotation(modulus,shift,route):
    """Independently trace the source at every grid site, including padding rails."""
    side,dest = _parameters(modulus,shift)
    if not isinstance(route,(list,tuple)) or len(route) != 3*side:
        raise ValueError("expected three side-length grid passes")
    site_source = list(range(side**2))
    swaps = 0
    for layer in route:
        _check_round(layer,side)
        for a,b in layer:
            site_source[a], site_source[b] = site_source[b],site_source[a]
        swaps += len(layer)
    if any(site_source[expected] != source for source,expected in enumerate(dest)):
        raise ValueError("wrong cyclic shift or unrestored padding rail")
    depth = 9*side
    return dict(modulus=modulus,shift=shift%modulus,side=side,physical_sites=side**2,
                swap_rounds=len(route),swaps=swaps,depth=depth,physical_cx=3*swaps,
                physical_idles=depth*side**2-6*swaps,
                physical_locations=depth*side**2-3*swaps,qubit_ticks=depth*side**2,
                output_rail_cone_size=depth,padding_sites=side**2-modulus,
                phase_free=True,verified_columns=side**2)
