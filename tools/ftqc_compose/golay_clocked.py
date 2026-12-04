"""Clocked Steane correction for the signed positive single-level Golay ports."""
from .golay_carry_repair import Circuit, SITE_COUNT, basis, site
from .golay_resource_repair import ResourceCircuit


def encoder_matchings():
    rows, _ = basis()
    pivots = [(r & -r).bit_length() - 1 for r in rows]
    targets = sorted(set(range(SITE_COUNT)) - set(pivots))
    layers = []
    for offset in range(len(targets)):
        edges = []
        for index, (pivot, row) in enumerate(zip(pivots, rows)):
            target = targets[(index + offset) % len(targets)]
            if (row >> target) & 1:
                edges.append((pivot, target))
        if edges:
            layers.append(edges)
    return pivots, layers


class ParallelPreparation:
    def prepare(self, blocks):
        if not blocks:
            return
        pivots, layers = encoder_matchings()
        self.tick(("RESET0", (site(b,j),), None) for b in blocks for j in range(SITE_COUNT))
        self.tick(("H", (site(b,j),), None) for b in blocks for j in pivots)
        for edges in layers:
            self.tick(("CX", (site(b,i),site(b,j)), None) for b in blocks for i,j in edges)


class CarryConsumer(ParallelPreparation, ResourceCircuit):
    """Reserve one already scheduled factory per CCX; no intermediate recovery is granted."""
    def __init__(self, width, count):
        Circuit.__init__(self, width + 3*count)
        self.width = width
        self.count = count
        self.calls = 0
        self.consumptions = []
        # compile_physical requires a nonempty trace marker at the end.
        self.witness = {"interface": "scheduled-factory"}

    def ccx(self, blocks, untouched_inputs):
        if self.calls >= self.count:
            raise ValueError("too few physical sources")
        start = self.width + 3*self.calls
        self.consumptions.append(len(self.layers))
        self.calls += 1
        self.inject(blocks, tuple(range(start,start+3)))

    def hmr(self, block, bit):
        self.transversal("H", [block])
        self.transversal("MZ", [block])
        self.classical_records.append(dict(bit=bit,measurement_tick=len(self.layers),
            sites=[site(block,i) for i in range(SITE_COUNT)],
            decoder="nearest Golay C word; ties minimum integer; return word parity"))
        self.prepare([block])


class Correction(ParallelPreparation, Circuit):
    """One noisy outer-code correction on disjoint data blocks with optional checked ancillas."""
    def __init__(self, physical_sites):
        super().__init__(0)
        self.qubits = physical_sites

    def named(self, name, decoder, **values):
        self.classical_records.append(dict(bit=name, decoder=decoder, measurement_tick=len(self.layers),
                                          **values))
        return name

    def guarded_cx(self, pairs, good):
        """Unitary CX when its block passes; a pair of Hadamards encloses conditional CZ."""
        pairs=list(pairs)
        self.tick(("H",(t,),None) for a,t,key in pairs)
        for gate in ("T","T_if_1_else_TDG"):
            self.tick((gate,(q,),None if gate=="T" else good[key])
                      for a,t,key in pairs for q in (a,t))
        self.tick(("CX",(a,t),None) for a,t,key in pairs)
        for gate in ("TDG","TDG_if_1_else_T"):
            self.tick((gate,(t,),None if gate=="TDG" else good[key]) for a,t,key in pairs)
        self.tick(("CX",(a,t),None) for a,t,key in pairs)
        self.tick(("H",(t,),None) for a,t,key in pairs)

    def cycle(self, blocks, first_aux, label, verified, skip_failed=False, address_bank=None):
        """One pair of separately decoded Steane extractions; every rejection remains a flag."""
        blocks = tuple(blocks)
        n = len(blocks)
        if not n or len(set(blocks))!=n or min(blocks)<0 or max(blocks)>=first_aux:
            raise ValueError("invalid correction block map")
        aux_x, aux_z, test_x, test_z = [list(range(first_aux+k*n, first_aux+(k+1)*n)) for k in range(4)]
        keeper = aux_x + aux_z
        check = test_x + test_z
        self.prepare(keeper + (check if verified else []))
        flags = []
        good = {}
        if skip_failed and not verified:
            raise ValueError("skip needs verified ancillas")
        if verified:
            self.tick(("CX",(site(a,j),site(b,j)),None) for a,b in zip(keeper,check) for j in range(SITE_COUNT))
            self.tick(("MZ",(site(b,j),),None) for b in check for j in range(SITE_COUNT))
            for k,b in zip(keeper,check):
                flags.append(self.named(f"{label}.reject{b}", "word-outside-positive-zero-Golay-support",
                                        sites=[site(b,j) for j in range(SITE_COUNT)]))
                if skip_failed:
                    good[k]=self.named(f"{label}.use{k}", "not", inputs=[flags[-1]])
        if address_bank is not None:
            if not skip_failed or address_bank<first_aux+4*n:
                raise ValueError("addressed recovery needs a disjoint two-block-per-wire dummy bank")
            dummy={d:(address_bank+i,address_bank+n+i) for i,d in enumerate(blocks)}
        def couple(pairs):
            if address_bank is None:
                self.guarded_cx(pairs,good)
                return
            layer=[]
            for a,t,key in pairs:
                q=a if a//SITE_COUNT in dummy else t
                u,v=dummy[q//SITE_COUNT];j=q%SITE_COUNT
                layer.append(("addressed-CX",(a,t,site(u,j),site(v,j)),good[key]))
            self.tick(layer)
        # Unknown data controls |+_L>; a Z measurement exposes only its X syndrome.
        self.tick(("H",(site(b,j),),None) for b in aux_x for j in range(SITE_COUNT))
        pairs=[(site(d,j),site(b,j),b) for d,b in zip(blocks,aux_x) for j in range(SITE_COUNT)]
        if skip_failed:
            couple(pairs)
        else:
            self.tick(("CX",(a,t),None) for a,t,_ in pairs)
        self.tick(("MZ",(site(b,j),),None) for b in aux_x for j in range(SITE_COUNT))
        x_read_tick=len(self.layers)
        # |0_L> controls the unknown data; X readout exposes only its Z syndrome.
        pairs=[(site(b,j),site(d,j),b) for d,b in zip(blocks,aux_z) for j in range(SITE_COUNT)]
        if skip_failed:
            couple(pairs)
        else:
            self.tick(("CX",(a,t),None) for a,t,_ in pairs)
        self.tick(("H",(site(b,j),),None) for b in aux_z for j in range(SITE_COUNT))
        self.tick(("MZ",(site(b,j),),None) for b in aux_z for j in range(SITE_COUNT))
        z_read_tick = len(self.layers)
        for axis, measured in (("X",aux_x), ("Z",aux_z)):
            bits={}
            for d,b in zip(blocks,measured):
                for j in range(SITE_COUNT):
                    bits[d,j]=self.named(f"{label}.{axis}{d}.{j}","Golay minimum-weight syndrome leader bit",
                              sites=[site(b,i) for i in range(SITE_COUNT)],coordinate=j,
                              sample_tick=x_read_tick if axis=="X" else z_read_tick)
                    if skip_failed:
                        bits[d,j]=self.named(f"{label}.apply{axis}{d}.{j}", "all-true",
                                              inputs=[bits[d,j],good[b]])
            if address_bank is not None:
                # Each branch fires the same physical X, or H-X-H for Z, at one address.
                # An unselected data site undergoes its ordinary signed idle noise.
                for gate in (("X",) if axis=="X" else ("H","X","H")):
                    self.tick(("addressed-"+gate,(site(d,j),site(dummy[d][0],j)),bits[d,j])
                              for d in blocks for j in range(SITE_COUNT))
                continue
            if axis=="X":
                self.tick(("H",(site(d,j),),None) for d in blocks for j in range(SITE_COUNT))
            for g in ("T","T","T_if_1_else_TDG","T_if_1_else_TDG"):
                self.tick((g,(site(d,j),),None if g=="T" else bits[d,j]) for d in blocks for j in range(SITE_COUNT))
            if axis=="X":
                self.tick(("H",(site(d,j),),None) for d in blocks for j in range(SITE_COUNT))
        return [] if skip_failed else flags
