# Base graph analysis

`analyze(bridge, n_a, max_states=1000000)` extracts a Z-axis bridge base graph from merged Z-check incidence. It writes the base terminal cut to `bridge["x_port_min_cut"]` and reports edges, port cut, cycle rank, degree, a rational lower bound for the second Laplacian eigenvalue and a corresponding edge-expansion lower bound. It searches all vertex subsets with a safe boundary cutoff and returns an exact expansion and witness only when search completes within the state cap. No exact result is returned after the cap is reached.

`analyze_graph(n, edges, ports_a, ports_b, max_vertices=20)` supports explicit simple graphs and exhaustive enumeration on small graphs. `verify_spectral` checks a proposed positive rational eigenvalue lower bound using integer leading principal minors on the zero-sum subspace. The routine uses fraction-free elimination and may be expensive for large graphs. Pilot on production inputs before scheduling. `selftest.py` checks paths, complete graphs, a planted edge deletion, rejected false spectral certificate and layered incidence extraction.

Requires NetworkX. The eigenvalue interval is open on the left for connected graphs and closed on the right. A null layer count means that the interval did not resolve the ceiling.
