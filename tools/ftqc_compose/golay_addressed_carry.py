from .golay_clocked import CarryConsumer
from .golay_carry_repair import site, SITE_COUNT


class AddressedCarryConsumer(CarryConsumer):
    """Fixed-depth carry cleanup with classically selected physical gate addresses."""
    def __init__(self,width,count):
        super().__init__(width,count)
        self.dummy=width+3*count
        self.qubits+=3*SITE_COUNT

    def cx_if(self,a,b,record):
        self.tick(("addressed-CX",(site(a,j),site(b,j),site(self.dummy,j),site(self.dummy+1,j)),record)
                  for j in range(SITE_COUNT))

    def conditional_cz(self,blocks,condition):
        a,b=blocks
        self.transversal("H",[b])
        self.cx_if(a,b,condition)
        self.transversal("H",[b])

    def inject(self,blocks,src):
        a,b,c=blocks
        self.transversal("H",[c])
        self.tick(("CX",(site(d,j),site(s,j)),None) for d,s in zip(blocks,src) for j in range(SITE_COUNT))
        self.tick(("MZ",(site(s,j),),None) for s in src for j in range(SITE_COUNT))
        m=[f"ccz{self.calls}.m{i}" for i in range(3)]
        z=[f"ccz{self.calls}.z{i}" for i in range(3)]
        for s,name in zip(src,m):
            self.classical_records.append(dict(bit=name,measurement_tick=len(self.layers),sites=[site(s,j) for j in range(SITE_COUNT)],
                      decoder="nearest Golay C word; ties minimum integer; return word parity"))
        for i,name in enumerate(z):
            self.classical_records.append(dict(bit=name,measurement_tick=len(self.layers),decoder="all-true",
                                              inputs=[m[k] for k in range(3) if k!=i]))
        self.transversal("H",[c])
        self.cx_if(b,c,m[0])
        self.cx_if(a,c,m[1])
        self.tick(("H",(site(d,j),),None) for d in (b,c) for j in range(SITE_COUNT))
        self.cx_if(a,b,m[2])
        self.transversal("H",[b])
        # H X^z H on each block. The final CCX Hadamard cancels the last H on c.
        self.tick(("H",(site(d,j),),None) for d in blocks for j in range(SITE_COUNT))
        self.tick(("addressed-X",(site(d,j),site(self.dummy+i,j)),z[i])
                  for i,d in enumerate(blocks) for j in range(SITE_COUNT))
        self.tick(("H",(site(d,j),),None) for d in (a,b) for j in range(SITE_COUNT))
