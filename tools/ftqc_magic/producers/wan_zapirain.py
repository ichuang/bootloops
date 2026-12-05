"""Build, contract and verify the off-grid closed d5 point with bounded integer CRT."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as F
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import subprocess
import time

if not __debug__:
    raise RuntimeError("physical evidence production requires Python assertions enabled")

if hasattr(sys,'set_int_max_str_digits'):
    sys.set_int_max_str_digits(100000)
parser=argparse.ArgumentParser()
parser.add_argument('mode',choices=['prepare','build','pilot','component','growth','verify'])
parser.add_argument('release',type=Path)
parser.add_argument('work',type=Path)
parser.add_argument('--p',type=F,help='Required rate match for a new plan (default 1/10000). Workers use their bound plan rate.')
parser.add_argument('--index',type=int,default=0)
parser.add_argument('--central',type=int,default=0)
parser.add_argument('--component',type=int,default=0)
args=parser.parse_args()
root=args.release/'data'
work=args.work
sys.path.insert(0,str(args.release.resolve()))


def get(path):
    return json.loads(path.read_text())


def write(path,obj):
    temp=path.with_suffix(f'.{os.getpid()}.tmp')
    temp.write_text(json.dumps(obj,indent=2)+'\n')
    temp.replace(path)


DEFAULT_RATE=F(1,10000)
RAW_DIGEST='859d925c74712efaae8bab1d944f9e5be4e042e226eeafcc6d7bef9d6fbfbae5'
REVISION='332bc0481843ebc9718e152e92f5ee10f8f0b148'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def provenance(p):
    release=args.release
    names=['data/inputs/soft_cultivation_d5_p0005.stim','data/inputs/d5_soft_source_noise_20260905.json',
           'data/models/growth_frame_model.json','data/models/final_response_plan_c0.json',
           'data/models/final_response_plan_c1.json','data/plan/candidate.json','data/plan/maps.npz']
    files=sorted([release/n for n in names]+list((release/'calculation').glob('*.py'))+list((release/'calculation').glob('*.cpp')))
    digests={str(f.relative_to(release)):sha(f) for f in files}
    if manifest_digest(digests) != "b3d75904f3acb940b7622cc552e7f265f918d6ea68d9afefd3758f9ee4d36b16":
        raise ValueError("upstream circuit, calculation or model files differ from the pinned release")
    assert digests[names[0]]==RAW_DIGEST
    return dict(upstream_git=REVISION,files=digests,first_stage_sha256=sha(work/'first-stage.json'),
                driver_sha256=sha(Path(__file__)),
                prefix_producer_sha256=sha(Path(__file__).with_name('first_stage.py')),
                pauli_transfer_sha256=sha(Path(__file__).resolve().parents[1]/'soft_pauli.py'),
                rate=str(p))


def manifest_digest(manifest):
    return hashlib.sha256(json.dumps(manifest,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def bind(plan,full=False):
    first=get(work/'first-stage.json')
    p=F(plan['p'])
    if not 0<=p<F(1,2) or F(first['p'])!=p or args.p is not None and args.p!=p or first['circuit_sha256']!=RAW_DIGEST:
        raise ValueError('first-stage and requested plan must use the pinned rate and circuit')
    if sha(work/'first-stage.json')!=plan['first_stage_sha256']:
        raise ValueError('first-stage content hash mismatch')
    if full and provenance(p)!=plan['provenance']:
        raise ValueError('staged physical inputs or producer do not match plan manifest')
    if manifest_digest(plan['provenance'])!=plan['manifest_sha256']:
        raise ValueError('physical input manifest digest mismatch')


def bound():
    first=get(work/'first-stage.json')
    p=F(first['p'])
    if not 0<=p<F(1,2) or first['circuit_sha256']!=RAW_DIGEST:
        raise ValueError('first-stage rate or physical source mismatch')
    growth=get(root/'models/growth_frame_model.json')['model']['channels']
    last=get(root/'inputs/d5_soft_source_noise_20260905.json')['channels']
    # The physical probability law gives denominator den(p)*nu per retained site.
    # A deterministic accepted fixed-frame A/B is an integer multiple of 1/1024.
    counts={}
    for sites in [growth,last]:
        for ch in sites:
            nu=ch['outcome_denominator']
            counts[nu]=counts.get(nu,0)+1
    denominators={nu:math.lcm((1-p).denominator,(p/nu).denominator) for nu in counts}
    D=int(first['denominator'])*1024*math.prod(denominators[nu]**c for nu,c in counts.items())
    return D,dict(first_stage_common_denominator=first['denominator'],fixed_frame_denominator=1024,
                  per_site_outcome_denominators=counts,site_common_denominators=denominators,
                  physical_growth_sites=len(growth),physical_final_sites=len(last))


def check_physical_prefix():
    first = get(work/'first-stage.json')
    run = subprocess.run(
        [sys.executable, '-B', '-m', 'ftqc_magic.producers.first_stage', str(args.release),
         '--generate-p', first['p']], check=True, capture_output=True,
    )
    if json.loads(run.stdout) != first:
        raise ValueError('first-stage state differs from independent physical tomography')


def prepare():
    check_physical_prefix()
    D,law=bound()
    p=F(get(work/'first-stage.json')['p'])
    expected=DEFAULT_RATE if args.p is None else args.p
    if p!=expected:
        raise ValueError('first-stage rate differs from requested plan rate')
    M=1;certs=[]
    k=2300999
    while M<=D or len(certs)==0 or certs[-1]['role']!='held_out':
        k+=2
        q=(k<<40)+1
        witness=next((v for v in (3,5,7,11,13,17,19,23) if pow(v,(q-1)//2,q)==q-1),None)
        if witness is None or math.gcd(q,D)!=1:
            continue
        role='reconstruction' if M<=D else 'held_out'
        certs.append(dict(prime=str(q),odd_k=k,power_of_two=40,witness=witness,role=role))
        if role=='reconstruction':M*=q
    manifest=provenance(p)
    write(work/'plan.json',dict(p=str(p),provenance=manifest,manifest_sha256=manifest_digest(manifest),denominator_hex=hex(D),denominator_bits=D.bit_length(),
          denominator_accounting=law,first_stage_sha256=hashlib.sha256((work/'first-stage.json').read_bytes()).hexdigest(),
          reconstruction_count=len(certs)-1,primes=certs))
    print('Bound bits',D.bit_length(),'reconstruction primes',len(certs)-1,'extra',1)


def first_weights(table):
    den=int(table['denominator'])
    return [F(int(table['numerators'][i&7][(i>>3)&7][((i>>7)&1)|(((i>>6)&1)<<1)]),den) for i in range(256)]


def part_paths(index,central,h):
    base=work/f'parts/p{index:04}-{central}-{h}'
    return base.with_suffix('.npy'),base.with_suffix('.json')


def part_binding(plan,index,central,h):
    return dict(p=plan['p'],manifest_sha256=plan['manifest_sha256'],index=index,
                prime=plan['primes'][index]['prime'],central=central,component=h)


def valid_part(plan,index,central,h):
    array,metadata=part_paths(index,central,h)
    if not array.is_file() or not metadata.is_file():
        return False
    d=get(metadata)
    return all(d.get(k)==v for k,v in part_binding(plan,index,central,h).items()) and d.get('npy_sha256')==sha(array)


def component(plan):
    import numpy as np
    from calculation.exact_open_hybrid import exact_open_hybrid
    from calculation.modular_binary_contraction import ModularNetwork, ModularWorkspace,contract_modular
    from calculation.native_modular_binary import BinaryField
    from calculation.rational_binary_network import contract_reference
    q=int(plan['primes'][args.index]['prime'])
    central,h=args.central,args.component
    assert central in (0,1) and h in (0,1)
    if args.mode=='component' and valid_part(plan,args.index,central,h):
        return
    field=BinaryField(q,work/'native')
    saved=get(root/f'models/final_response_plan_c{central}.json')
    net=exact_open_hybrid(get(root/'inputs/d5_soft_source_noise_20260905.json'),F(plan['p']),h)
    keep=sorted(net.boundary_y[:-1]+net.boundary_a)
    net=net.condition({net.boundary_y[-1]:central})
    net.simplify(protected=keep)
    assert keep==saved['output_variables'] and [list(f.scope) for f in net.factors]==saved['scopes']
    vs=saved['conditioning']['conditioned_variables']
    assert len(vs)==7
    compiled=ModularNetwork(net,field)
    workspace=ModularWorkspace()
    total=np.zeros((2,)*len(keep),dtype=np.uint64)
    times=[]
    indices=[0,21,70,127] if args.mode=='pilot' else range(128)
    for j in indices:
        begin=time.monotonic()
        fixed={v:j>>k&1 for k,v in enumerate(vs)}
        value,_=contract_modular(compiled.condition(fixed),saved['conditioning']['plan'],
                         output_variables=keep,workspace=workspace,max_live_bytes=1700*2**20)
        field.add(total,value)
        times.append(time.monotonic()-begin)
        if j==0 and (args.mode=='pilot' or args.index==0):
            for entry in (0,value.size-1):
                bits=map(int,np.unravel_index(entry,value.shape))
                scalar=net.condition(fixed|dict(zip(keep,bits)))
                scalar.simplify()
                got,_=contract_reference(scalar,scalar.plan(),q,max_entries=1<<20)
                assert got==int(value.flat[entry])
    if args.mode=='pilot':
        print(json.dumps(dict(p=plan['p'],prime=q,central=central,component=h,slices=list(indices),seconds=times)),flush=True)
        return
    out,metadata=part_paths(args.index,central,h)
    out.parent.mkdir(exist_ok=True)
    temp=out.with_suffix(f'.{os.getpid()}.tmp.npy')
    np.save(temp,total.transpose(tuple(reversed(range(total.ndim)))).reshape(1024,512))
    digest=sha(temp)
    temp.replace(out)
    write(metadata,part_binding(plan,args.index,central,h)|{'npy_sha256':digest})


def growth(plan):
    import numpy as np
    from calculation.point import PointExecutor
    from calculation.walsh import walsh_low
    began=time.monotonic()
    q=int(plan['primes'][args.index]['prime'])
    comp=[]
    details=[]
    for c in (0,1):
        for h in (0,1):
            if not valid_part(plan,args.index,c,h):
                raise ValueError('component checkpoint does not match bound plan/index/sector/digest')
            details.append(get(part_paths(args.index,c,h)[1])['npy_sha256'])
    for h in (0,1):
        matrix=np.concatenate([np.load(work/f'parts/p{args.index:04}-{central}-{h}.npy',allow_pickle=False) for central in (0,1)],axis=1)
        walsh_low(matrix.reshape(-1),10,q,inverse=True)
        comp.append(matrix)
    A,signed=comp
    diff=(A+np.uint64(q)-signed)%np.uint64(q)
    B=(diff+(diff&np.uint64(1))*np.uint64(q))>>np.uint64(1)
    weights=first_weights(get(work/'first-stage.json'))
    engine=PointExecutor(F(plan['p']),q,weights,np.stack((A,B),axis=1),work/'native')
    chars=[engine.evaluate(i)['residues'] for i in range(8)]
    values={k:sum(x[k] for x in chars)*pow(8,-1,q)%q for k in ['A','B']}
    out=work/f'residues/p{args.index:04}.json'
    out.parent.mkdir(exist_ok=True)
    write(out,dict(index=args.index,prime=str(q),p=plan['p'],manifest_sha256=plan['manifest_sha256'],component_sha256=details,characters=chars,residues=values,seconds=time.monotonic()-began))


def verify(plan):
    check_physical_prefix()
    D,law=bound()
    assert D==int(plan['denominator_hex'],16)
    assert plan['first_stage_sha256']==hashlib.sha256((work/'first-stage.json').read_bytes()).hexdigest()
    M=1; nums={'A':0,'B':0}; seen=set(); records=[]
    for i,cert in enumerate(plan['primes']):
        q=int(cert['prime']);k=cert['odd_k'];m=cert['power_of_two']
        assert q==(k<<m)+1 and k%2==1 and k<1<<m and pow(cert['witness'],(q-1)//2,q)==q-1 and q not in seen
        seen.add(q)
        rec=get(work/f'residues/p{i:04}.json')
        assert rec['p']==plan['p'] and rec['manifest_sha256']==plan['manifest_sha256']
        assert rec['index']==i and int(rec['prime'])==q and len(rec['characters'])==8
        for name in nums:
            values=[c[name] for c in rec['characters']]
            assert all(isinstance(x,int) and 0<=x<q for x in values)
            mean=sum(values)*pow(8,-1,q)%q
            assert mean==rec['residues'][name]
            residue=D*mean%q
            if i<plan['reconstruction_count']:
                assert cert['role']=='reconstruction'
                nums[name]+=M*((residue-nums[name])*pow(M,-1,q)%q)
            else:
                assert cert['role']=='held_out' and M>D and nums[name]%q==residue
        if cert['role']=='reconstruction':M*=q
        records.append(dict(certificate=cert,component_sha256=rec['component_sha256'],characters=rec['characters'],residues=rec['residues']))
    assert len(records)==plan['reconstruction_count']+1 and 0<=nums['B']<=nums['A']<=D and nums['A']>0
    A,B=F(nums['A'],D),F(nums['B'],D)
    values={k:str(v) for k,v in [('A',A),('B',B),('LER',B/A)]}
    with localcontext() as context:
        context.prec = 45
        displays = {key: str(Decimal(value.numerator) / Decimal(value.denominator))
                    for key, value in (("A", A), ("B", B), ("LER", B / A))}
    write(work/'point.json',dict(p=plan['p'],scope='original closed d5 terminal instrument',
          denominator_hex=hex(D),denominator_bits=D.bit_length(),denominator_accounting=law,provenance=plan['provenance'],manifest_sha256=plan['manifest_sha256'],
          first_stage_sha256=plan['first_stage_sha256'],reconstruction_count=plan['reconstruction_count'],
          records=records,exact=values,sha256_fractions={k:hashlib.sha256(v.encode()).hexdigest() for k,v in values.items()},
          displays=displays))


if args.mode=='prepare':
    prepare()
elif args.mode=='build':
    bind(get(work/'plan.json'),full=True)
    import fcntl
    from calculation.native_build import build_library
    with (work/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        libs={}
        for filename in ('modular_binary.cpp','modular_growth.cpp','modular_polynomial_growth.cpp'):
            path,evidence=build_library(filename,work/'native')
            libs[filename]=evidence
        write(work/'build.json',libs)
else:
    plan=get(work/'plan.json')
    bind(plan,full=(args.mode=='verify'))
    if args.mode in ('component','pilot'):
        component(plan)
    elif args.mode=='growth':
        growth(plan)
    else:
        verify(plan)
