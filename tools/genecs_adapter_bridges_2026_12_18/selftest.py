import pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from ftqc_codes import gf2
import adapter_bridge

def check(module):
 for n in (3,4):
  b=module.build_adapter(n_a=n,hx_a=[],hz_a=[],op_a=(1<<n)-1,n_b=n,hx_b=[],hz_b=[],op_b=(1<<n)-1,c_links=n)
  edges=b['edges']; faces=b['faces']; nv=2*n
  assert b['x_port_min_cut']==n
  assert len(set(edges))==len(edges)
  assert sum((a<n)!=(c<n) for a,c in edges)==n
  assert len(faces)==len(edges)-nv+1 and gf2.rank(faces)==len(faces)
  for f in faces:
   degree=[0]*nv
   for i,(a,c) in enumerate(edges):
    if f>>i&1: degree[a]^=1;degree[c]^=1
   assert not any(degree)
  assert all((x&z).bit_count()%2==0 for x in b['hx_merged'] for z in b['hz_merged'])
 for kwargs in ({'axis':'X'},{'m_layers':2},{'c_links':5},{'op_a':0},{'hx_a':[1]}):
  inp=dict(n_a=3,hx_a=[],hz_a=[],op_a=7,n_b=3,hx_b=[],hz_b=[],op_b=7,c_links=3); inp.update(kwargs)
  try: module.build_adapter(**inp)
  except ValueError as exc:
   if 'op_a' in kwargs: assert str(exc)=='invalid port support'
   if 'hx_a' in kwargs: assert 'anticommutes' in str(exc)
  else: raise AssertionError('invalid accepted '+str(kwargs))

if __name__=='__main__':
 check(adapter_bridge)
 print('adapter controls OK')
