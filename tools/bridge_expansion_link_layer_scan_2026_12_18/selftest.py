import graph
from fractions import Fraction

p=[(0,1),(1,2),(2,3)]
k=[(i,j) for i in range(4) for j in range(i+1,4)]
assert graph.search_expansion(4,p,10000)[0]==Fraction(1,2)
assert graph.search_expansion(4,k,10000)[0]==2
assert graph.search_expansion(4,p,1)[0] is None
assert graph.analyze_graph(4,k,[0],[3])['terminal_cut']==3
assert graph.analyze_graph(4,k[:-1],[0],[3])['terminal_cut']==2
x=graph.analyze_graph(4,p,[0],[3]); assert graph.verify_spectral(4,p,x['lambda2_lower_bound'])
assert not graph.verify_spectral(4,p,'9/10')
# Two layers of a three-vertex path. High bits 0,1 are horizontal layer-zero edges.
# The three vertical edges appear once in layer zero, and are ignored.
rows=[(1<<0)|(1<<4)|(1<<8), (1<<4)|(1<<5)|(1<<9), (1<<1)|(1<<5)|(1<<10)]
b={'axis':'Z','n_base':4,'m_layers':2,'hz_base':[0], 'hz_merged':[0]+rows+[0,0,0]}
r=graph.analyze(b,1); assert r['vertices']==3 and r['edge_count']==2 and r['terminal_cut']==1
print('graph controls passed')

assert b['x_port_min_cut']==1 and r['cycle_rank']==0
assert x['spectral_layers']==4
assert graph.verify_spectral(4,k,'399/100')
assert not graph.verify_spectral(4,k,'4')
assert graph.analyze_graph(4,k,[0],[3])['expansion_exact']=='2'
assert graph.search_expansion(4,k[:-1],10000)[0]==Fraction(3,2)
