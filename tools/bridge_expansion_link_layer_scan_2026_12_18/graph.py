"""Exact graph certificates for the bridge campaign. Inputs are explicit base graph edges."""
from fractions import Fraction
from itertools import combinations
import networkx as nx



def analyze_graph(n, edges, ports_a, ports_b, max_vertices=20):
    if n<2 or any(not (0<=u<n and 0<=v<n) for u,v in edges):
        raise ValueError('vertex outside graph')
    g=nx.Graph(); g.add_nodes_from(range(n)); g.add_edges_from(edges)
    if n < 2 or nx.number_of_selfloops(g) or len(g.edges)!=len(edges):
        raise ValueError('expected simple graph with at least two vertices')
    a,b=set(ports_a),set(ports_b)
    if not a or not b or a&b or not a|b <= set(g.nodes):
        raise ValueError('invalid terminal sets')
    flow=nx.DiGraph(); flow.add_nodes_from(g.nodes)
    for u,v in g.edges: flow.add_edge(u,v,capacity=1); flow.add_edge(v,u,capacity=1)
    source,sink=n,n+1
    for u in a: flow.add_edge(source,u,capacity=len(edges)+1)
    for u in b: flow.add_edge(u,sink,capacity=len(edges)+1)
    cut,partition=nx.minimum_cut(flow,source,sink)
    # Bisection uses only exact integer tests on the zero-sum subspace.
    scale=1<<24
    low,high=0,2*n*scale
    while low+1<high:
        mid=(low+high)//2
        if verify_spectral(n,edges,Fraction(mid,scale)): low=mid
        else: high=mid
    q=Fraction(low,scale)
    upper=Fraction(high,scale)
    layers=None
    if low and (2*scale+low-1)//low == (2*scale+high-1)//high:
        layers=(2*scale+low-1)//low
    exact=None; bestset=None
    if n<=max_vertices:
        for k in range(1,n//2+1):
            for s in combinations(range(n),k):
                boundary=sum((u in s)!=(v in s) for u,v in g.edges)
                value=Fraction(boundary,k)
                if exact is None or value<exact: exact=value; bestset=list(s)
    bound=q/2
    return {'vertices':n,'edges':[list(e) for e in sorted(g.edges)],'edge_count':len(g.edges),
            'cycle_rank':len(g.edges)-n+nx.number_connected_components(g),'max_degree':max(dict(g.degree()).values()),
            'terminal_cut':cut,'terminal_cut_shore':sorted(set(partition[0])-{source}),
            'expansion_exact':str(exact) if exact is not None else None,'expansion_witness':bestset,
            'expansion_lower_bound':str(bound),'lambda2_lower_bound':str(q),
            'lambda2_upper_bound':str(upper),'spectral_layers':layers,
            'ports_a':sorted(a),'ports_b':sorted(b),
            'certificate':'integer leading minors on the zero-sum subspace'}


def verify_spectral(n,edges,q):
    """Certify lambda_2 > q by Sylvester's criterion in basis e_i-e_last."""
    q=Fraction(q)
    lap=[[0]*n for _ in range(n)]
    for u,v in edges:
        lap[u][u]+=1; lap[v][v]+=1; lap[u][v]-=1; lap[v][u]-=1
    a=[[q.denominator*(lap[i][j]-lap[i][-1]-lap[-1][j]+lap[-1][-1])
        -q.numerator*(1+int(i==j)) for j in range(n-1)] for i in range(n-1)]
    prev=1
    for k in range(n-1):
        pivot=a[k][k]
        if pivot<=0: return False
        for i in range(k+1,n-1):
            for j in range(i,n-1):
                a[i][j]=(pivot*a[i][j]-a[k][i]*a[k][j])//prev
        prev=pivot
    return True


def analyze(bridge,n_a,max_states=1000000):
    """Extract layer zero from a Z-axis merged bridge and analyze it."""
    if bridge['axis'] != 'Z': raise ValueError('only Z-axis bridges supported')
    rows=bridge['hz_merged'][len(bridge['hz_base']):]
    m=bridge['m_layers']
    if len(rows)%m: raise ValueError('invalid layered check count')
    nv=len(rows)//m; nbase=bridge['n_base']; first=rows[:nv]
    endpoints={}; a=[]; b=[]
    for v,row in enumerate(first):
        low=row & ((1<<nbase)-1)
        if low.bit_count()>1: raise ValueError('multiple data ports per vertex')
        if low:
            q=low.bit_length()-1
            (a if q<n_a else b).append(v)
        high=row>>nbase
        while high:
            bit=high & -high; idx=bit.bit_length()-1
            endpoints.setdefault(idx,[]).append(v); high-=bit
    if any(len(v)>2 for v in endpoints.values()): raise ValueError('invalid edge incidence')
    edges=[tuple(v) for v in endpoints.values() if len(v)==2]
    result=analyze_graph(nv,edges,a,b,max_vertices=0)
    exact,witness,states=search_expansion(nv,edges,max_states)
    bridge["x_port_min_cut"]=result["terminal_cut"]
    result.update(expansion_exact=str(exact) if exact is not None else None,
                  expansion_witness=witness, expansion_search_states=states,
                  expansion_search_complete=exact is not None)
    return result


def search_expansion(n,edges,max_states):
    """Exhaust all subsets with safe boundary pruning, or return no exact result."""
    adj=[set() for _ in range(n)]
    for a,b in edges: adj[a].add(b); adj[b].add(a)
    order=[]; unseen=set(range(n))
    while unseen:
        v=max(unseen,key=lambda x:(len(adj[x]&set(order)),len(adj[x]),-x))
        order.append(v); unseen.remove(v)
    best=Fraction(min(map(len,adj)),1); witness=[min(range(n),key=lambda x:len(adj[x]))]
    assigned={}; states=0; exhausted=False
    def visit(i,size,boundary):
        nonlocal best,witness,states,exhausted
        states+=1
        if states>max_states: exhausted=True; return
        if size>n//2 or boundary>=best*(n//2): return
        if i==n:
            if size:
                val=Fraction(boundary,size)
                if val<best: best=val; witness=[v for v,x in assigned.items() if x]
            return
        v=order[i]
        for choice in (0,1):
            assigned[v]=choice
            visit(i+1,size+choice,boundary+sum(choice!=assigned[u] for u in adj[v] if u in assigned))
            del assigned[v]
            if exhausted:return
    visit(0,0,0)
    return (None,None,states) if exhausted else (best,witness,states)
