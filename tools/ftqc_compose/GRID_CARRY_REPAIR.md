# Arithmetic on a row of ordinary rotated surface patches

## What the recipe does

`ftqc_compose.grid_carry_repair.evaluate(qasm, task)` proves the admitted eight-bit CQ or QQ carry channel with the existing exact checker, then compiles its normalized gates into a bounded, nearest-neighbor Clifford+T schedule. It uses one positive-stabilizer distance-three CSS patch per logical wire. Qubits of patch w occupy (3w+c,r), with r,c=0,1,2. A fourth horizontal row at y=3 is reserved for routing. Every installed site, including the bus, is charged in every tick. Each route undoes its swaps. Bus qubits can have arbitrary starting states.

## When it applies

Use this data-only standard-grid recipe to study the cost of keeping data encoded throughout coherent and measured carry cleanup. Its input is standard encoded operand data. Every remaining patch is initialized on the clock. The recipe holds data in its original nine-site code throughout. Its lack of active error correction on idle inputs produces a provable failure. A schedule with periodic checked recovery needs a different proof.

## Reading the result

Q_peak counts installed sites. D_ticks is the full deadline. V_QxD counts every site-tick. V_active counts operands of active primitives, maximized over permitted measurement records. A conditional CX replaced by idles still occupies its tick. The all-one measurement record attains that maximum on a basis input, since each HMR on a computational carry produces an unbiased outcome. CX_IF tests the XOR of physical X readouts at local sites 0,3,6 from the indicated earlier bit. Site IDs use y times grid width plus x. The schedule digest is SHA-256 over compact JSON arrays, one tick per line, including a final newline, with gate triples (primitive, array of sites, optional classical index). Unlisted sites have one noisy idle. Complete deterministic output also binds the grid dimensions, classical parities, task and circuit hashes.

**EXCLUDES_TARGET** means a rigorous lower bound on half-diamond error exceeds the task target. The returned rational is neither the actual channel error nor an upper bound. The independently applicable physical lower bound follows an input through 18 consecutive noisy idle ticks. It applies even when an ideal decoder is granted at the end.

## Why the noiseless circuit implements the logical operation

Use row-major patch order, logical Z on sites 6,7,8 and X on 0,3,6. The masks commute with all stabilizers and anticommute with each other. The four pivot Hadamards and controlled fans prepare the positive superposition over the X-check span from reset, which is logical zero. Transversal CX implements binary addition on CSS cosets. For a Toffoli gather two Z parities and one X parity (in a Hadamard-rotated basis), apply the seven-T three-bit phase network and undo the gathering. On all eight simultaneous parity labels its phase is negative iff all three labels are one. This equals the logical Toffoli on all code states and any reference. Local SWAP routes conjugate a single adjacent CX into a CX on the named endpoints. They are linear identities on all other site states. The conditional CZ gathers two Z parities, applies a controlled phase at their roots if selected and ungathers on both branches.

For outcome m of nine X measurements, the amplitude on encoded basis b is proportional to the sum over u in the X-check span of (-1) to the power m·(u+b L_X). Its support is the orthogonal space and its sign ratio is (-1) to the power m·L_X. Each supported outcome thus implements the desired X-measurement bra with a scalar independent of b. Reset and preparation return the measured patch to encoded zero. These proofs compose at the same physical code ports. They establish the zero-fault channel, including measured-branch phases.

## Why the noisy candidate fails

Put two equiprobable X eigenstates on an untouched live input and fix all other logical operands. After t independent idle ticks the one-site Pauli law has probabilities z=(1-(1-4p/3)^t)/4 for each nonidentity and i=1-3z for identity. On the logical Z row, pair each weight-one Z history with its complementary weight-two history, and identity with ZZZ. Members of each pair interchange the two equiprobable input hypotheses and yield indistinguishable paired physical outputs. The other six sites have the same independent law on both hypotheses and can be coupled identically. The sum of lesser masses is 3 i z² + z³. Any future physical process can only decrease distinguishability. Ideal arithmetic separates the two hypotheses perfectly. The triangle inequality therefore lower-bounds the physical half-diamond error by that mass, for any recovery. At p=1/10000 it exceeds 1/1000000 by tick 18. A measurement outcome elsewhere supplies no information identifying these histories.

## Credibility and replay

`PYTHONPATH=tools python3 -B -m unittest ftqc_compose.test_grid_carry_repair` compares exact Pauli histories to the analytic bound, checks all 512 physical measurement outcomes, verifies the preparation span, tests dirty bus routing on every binary generator, detects a changed T sign and refuses a nonadjacent CX. The default ftqc_compose discovery suite includes these tests. For each entrant, replay the exact channel proof, emit and independently count the full tape, and confirm that the chosen arbitrary input is actually untouched for the certified interval. Separate research evidence tests a joined pair and inverse on the A1 operand list. The scope is this specified schedule and boundary.
