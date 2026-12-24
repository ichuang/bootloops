"""Alternative physical memory schedule for the ordinary-patch carry grid."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from itertools import permutations

from ftqc_codes.codes import rotated_surface
from .grid_carry_repair import GridTape, compile_carry, idle_floor, P

def lookup(checks):
    """Least-weight Pauli section of the measured syndrome (integer tie-break)."""
    answers={}
    for mask in sorted(range(512),key=lambda v:(v.bit_count(),v)):
        syndrome=sum(((mask&h).bit_count()%2)<<i for i,h in enumerate(checks))
        answers.setdefault(syndrome,mask)
    if len(answers)!=16:
        raise ValueError("incomplete syndrome section")
    return [answers[s] for s in range(16)]

def append_check(tape,axis,sites,meter,bit):
    """Physical noisy meter for one stabilizer of one nine-qubit patch."""
    tape.layer("RESET",[meter])
    if axis=="X":
        tape.layer("H",[meter])
    for i in sites:
        if axis=="Z":
            tape.route_cx(i,meter)
        else:
            tape.route_cx(meter,i)
    if axis=="Z":
        tape.layer("H",[meter])
    tape.tick([("MX",(meter,),bit)])

def cycle_template():
    patch=rotated_surface(3)
    tape=GridTape(1,keep=True)
    ordered_z=[patch.hz[i] for i in (3,0,1,2)]
    checks=[("Z",h) for h in ordered_z]+[("X",h) for h in patch.hx]
    # One strip meter directly below the first site column used by each check.
    for bit,(axis,mask) in enumerate(checks):
        sites=[i for i in range(9) if mask>>i&1]
        append_check(tape,axis,sites,9+sites[0]%3,bit)
    x=lookup(ordered_z)
    z=lookup(patch.hx)
    # Two further data ticks, one per Pauli sector. Each active site pulses once.
    return dict(checks=checks,physical_readout_rows=tape.rows,
                meter_active_site_ticks=tape.active,X_from_Z=x,Z_from_X=z,
                max_X=max(mask.bit_count() for mask in x),max_Z=max(mask.bit_count() for mask in z),
                ticks=tape.ticks+2)

def logical_strings():
    patch=rotated_surface(3)
    reps=[]
    for sector,checks,opposite in (("X",patch.hz,448),("Z",patch.hx,73)):
        for mask in range(512):
            if mask.bit_count()==3 and (mask&opposite).bit_count()%2 and all((mask&h).bit_count()%2==0 for h in checks):
                reps.append((sector,mask))
    return reps

def unused_representatives(rows,ticks):
    used=sum(1<<i for i in {i for row in rows[:ticks] for _,qs,_ in row for i in qs if i<9})
    return [(s,m) for s,m in logical_strings() if not (used&m)]

def quiet_control():
    """Search alternative meter locations and within-check visits, with no fault fitting."""
    hist=Counter()
    insufficient=[]
    rz=rotated_surface(3)
    for axis,checks in (("Z",rz.hz),("X",rz.hx)):
        for mask in checks:
            supplied=[i for i in range(9) if mask>>i&1]
            for sites in permutations(supplied):
                for meter in range(9,12):
                    tape=GridTape(1,keep=True)
                    append_check(tape,axis,sites,meter,0)
                    if tape.ticks<11:
                        hist["first check ends before tick 11"]+=1
                    elif unused_representatives(tape.rows,11):
                        hist["untouched logical string for first 11 ticks"]+=1
                    else:
                        hist["no such initial 11-tick witness"]+=1
                        insufficient.append((axis,mask,sites,meter))
    return dict(counts=dict(hist),examples_without_witness=insufficient[:5])

def readout_decoder():
    """Decode nine raw X bits to a logical X bit after a clean CSS input."""
    checks=rotated_surface(3).hx
    corrections=lookup(checks)
    table=[]
    for raw in range(512):
        syndrome=sum(((raw&h).bit_count()%2)<<i for i,h in enumerate(checks))
        table.append(((raw ^ corrections[syndrome])&73).bit_count()%2)
    return table


def readout_error(p=P):
    # Input-to-measurement Pauli error flips an X readout for Y and Z.
    f=2*p/3
    table=readout_decoder()
    wrong=Counter()
    clean=[raw for raw in range(512) if all((raw&h).bit_count()%2==0 for h in rotated_surface(3).hx)]
    for error in range(512):
        differences={table[raw^error]^table[raw] for raw in clean}
        if len(differences)!=1:
            raise ValueError("noncovariant decoder on clean outcomes")
        if differences.pop():
            wrong[error.bit_count()]+=1
    corrected=sum(count*f**w*(1-f)**(9-w) for w,count in wrong.items())
    raw=(1-(1-2*f)**3)/2
    return dict(clean_raw_outcomes=len(clean),weight_census=dict(sorted(wrong.items())),corrected=str(corrected),
                raw=str(raw),p=str(p),premise="encoded noiseless X measurement immediately before nine IID input readout faults")


def corrected_layout(qasm,task):
    base,theorem,init_ticks=compile_carry(qasm,task,record_cuts=True)
    tmp=cycle_template()
    n=base.width//3
    inputs=theorem["ports"]["inputs"]
    # Circuits on disjoint patches and their dedicated three bus sites run in parallel.
    # Before preparation only arbitrary operand patches need restoration. Every
    # logical gate and the end of preparation have another full bank cycle.
    cuts=[(0,inputs),(init_ticks,list(range(n)))]+[(t,list(range(n))) for t in base.cut_ticks]
    rounds=len(cuts); units=sum(len(ws) for t,ws in cuts)
    peak=base.sites
    depth=base.ticks+rounds*tmp["ticks"]
    active=base.active+units*(tmp["meter_active_site_ticks"]+tmp["max_X"]+tmp["max_Z"])
    quiet=unused_representatives(tmp["physical_readout_rows"],18)
    if not quiet:
        raise ValueError("cycle may require a different fault argument")
    low=idle_floor(18)
    metadata=dict(base_schedule_sha256=base.hash.hexdigest(),
                  local_cycle=tmp,insert_before_base_tick=cuts,
                  instantiation="local site 3*r+c maps to r*grid_width+3*w+c; each round has new classical bits per wire; issue X/Z corrections using measured lookup masks",
                  grid_width=base.width,grid_height=4,carry_readout_lookup=readout_decoder(),
                  carry_readout_policy="raw MX bits 9*b through 9*b+8 pack little-endian; use table as the guard for every conditional correction")
    dig=sha256(json.dumps(metadata,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    return dict(recipe="rotated3-serial-checks-per-gate-1",template_schedule_sha256=dig,representation=metadata,
                Q_peak=peak,D_ticks=depth,V_QxD=peak*depth,V_active_worst_branch=active,
                correction_rounds=rounds,corrected_wire_rounds=units,patch_ticks_per_round=tmp["ticks"],
                qasm_sha256=theorem["qasm_sha256"],ideal_channel_proved=True,
                eps_total_lower=str(low),status="EXCLUDES_TARGET",
                initial_logical_string=dict(wire=inputs[0],sector=quiet[0][0],local_mask=quiet[0][1],ticks=18))
