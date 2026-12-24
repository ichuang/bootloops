"""Physical Golay CCZ preparation and injection with a noisy offline parity source."""
from .golay_carry_repair import Circuit, SITE_COUNT, _receipt, basis, compile_physical, site

RECIPE = "golay23-offline-ccz-1"


class ResourceCircuit(Circuit):
    def __init__(self, width):
        super().__init__(width + 3)
        self.source = tuple(range(width, width + 3))
        self.calls = 0

    def ccx(self, blocks, untouched_inputs):
        """Construct a real three-block source, then inject only by transversal data operations."""
        src = self.source
        self.calls += 1
        self.prepare(src)
        self.tick(("H", (site(b,i),), None) for b in src for i in range(SITE_COUNT))
        _, support = basis()
        fan = [[("CX",(site(b,j),site(b,support[0])),None) for b in src] for j in support[1:]]
        for layer in fan:
            self.tick(layer)
        if self.witness is None:
            pick = next((i for i,b in enumerate(blocks[:2]) if b in untouched_inputs),None)
            if pick is None:
                raise ValueError("no untouched input control for the source twirl witness")
            b = src[pick]
            self.witness = dict(block=blocks[pick], source_block=b, support=list(support),
                                tick_one_based=len(self.layers), physical_z_pivot=site(b,support[0]),
                                fault_gate=["CX",site(b,support[-1]),site(b,support[0])])
        self.ccz_core([site(b,support[0]) for b in src])
        for layer in reversed(fan):
            self.tick(layer)
        self.inject(blocks, src)

    def inject(self, blocks, src):
        """Consume three prepared CCZ blocks at the clocked transversal interface."""
        self.transversal("H",[blocks[2]])
        self.tick(("CX",(site(b,j),site(s,j)),None)
                  for b,s in zip(blocks,src) for j in range(SITE_COUNT))
        self.tick(("MZ",(site(b,j),),None) for b in src for j in range(SITE_COUNT))
        records = [f"ccz{self.calls}.m{i}" for i in range(3)]
        for name,b in zip(records,src):
            self.classical_records.append(dict(bit=name,measurement_tick=len(self.layers),
                    sites=[site(b,i) for i in range(SITE_COUNT)],
                    decoder="nearest Golay C word; ties minimum integer; return word parity"))
        # Expand (x0 xor m0)(x1 xor m1)(x2 xor m2) xor x0*x1*x2.
        for i in range(3):
            others = [blocks[j] for j in range(3) if i!=j]
            self.conditional_cz(others,records[i])
        for g in ("T","T","T_if_1_else_TDG","T_if_1_else_TDG"):
            self.tick((g,(site(b,j),),None if g=="T" else tuple(records[k] for k in range(3) if k!=i))
                      for i,b in enumerate(blocks) for j in range(SITE_COUNT))
        self.transversal("H",[blocks[2]])


def certify_offline_golay_carry(qasm, task):
    tape, logical = compile_physical(qasm,task,ResourceCircuit)
    proof = _receipt(tape,logical,RECIPE,"UNVERIFIED_CCZ_SOURCE_DEPOLARIZATION")
    proof["source_preparations"] = tape.calls
    proof["external_magic_states"] = 0
    return proof
