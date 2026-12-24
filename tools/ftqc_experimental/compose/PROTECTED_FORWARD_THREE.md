# Three forward Cuccaro carries with concurrent active protection

The 28-tick native-CCZ circuit computes CCX(A,B;C), CCX(C,D;E) and CCX(E,F;G), feeding the physical target of each stage into the next as a control. It measures two surface stabilizers of C between the first two gates and a surface stabilizer of E during the third. With all seven inputs arbitrary and 1,018 held registers, the joint half-diamond distance at elementary rates up to 0.0001 is at most **3.071005 × 10⁻²⁹**. The bank uses **18,002,388,470,514,525 qubits simultaneously** and **18,006,289,735,758,975 distinct sites** over the interval. The initial state is ideally encoded and may share an arbitrary reference. This witness uses a different outer encoding and physical schedule from the [reverse midpoint](PROTECTED_REVERSE.md). [All coordinates, leaf covers and sector histories](examples/protected-forward-three.receipt.json)

## Physical check and common recovery frame

Use the staircase layout of the [35-tick circuit](ACTIVE_SIX_THREE.md). The first two Toffolis and the complete intervening seven-tick C check are identical. The third Toffoli only uses E's bottom row. During its seven ticks, a separate instrument reads the positive E stabilizer Z on sites 0 and 3, using E patch indices in row-major order. It reserves meters immediately to their left for five ticks. The Z-check sequence is the same reset, parity, erase and two-meter readout used by the [two-gate handoff](PROTECTED_PAIR.md). A classical service tick precedes an X on E0 controlled by the recorded parity. All four data and meter sites of this instrument are disjoint from the non-idle gates of the third Toffoli. The compiler assigns all E0/E3 idles to the instrument and prices its meters during their live interval. The two disjoint processes can therefore be ordered with the instrument first in the channel calculation. The physical schedule runs them concurrently.

Take the recovery frame after the first monitored Toffoli. Write U for the full ideal second surface Toffoli. Its controlled operation is the X on the three sites of E's left column, controlled by the two other patches' Z parities. This operator commutes with both the measured E0,E3 Z pair and the X correction at E0, including off the surface codespace. The test independently conjugates both Paulis through the actual signed Clifford preparation and checks that no X reaches a CCZ root. Consequently the monitor's two ideal syndrome projectors and both possible corrections commute through U. The repeated check projects a superposition of Pauli fault terms onto the observed parity. On each retained term with odd X support on E0,E3 the correction adds X on E0. Retaining all possible terms gives a linear cover under products, since the parity displacement is linear.

For faults through the first active check, simulate forward to the frame and apply this syndrome and feedback rule there. For a fault within U, transport its terms backward through the executed prefix, then apply the same rule. For a faulty E measurement circuit, simulate the physical rest of that instrument and pull the resulting displacement backward through U. For the third Toffoli use the executed prefix of the third gate and all of U in reverse. This accounts for reset faults, meter idles, classical record displacements and noisy selected corrections. The terminal recovery is the six-layer product decoder at the common frame conjugated to the physical output by the ideal unitary suffix. The clean E monitor fixes its ideal input exactly. Outside the bad-support union every surviving branch reduces to the ideal encoded output after this recovery. The [support proof](PROTECTED_PAIR.md) bounds all orders, including faults in several instruments. No physical intermediate ideal recovery is used.

## Output action on superpositions

At each layer the first carry C has degree at least the sum of the A and B grades. Immediately before U, the seven independent code columns therefore support ordinary sector-by-sector recovery. After U or the third gate the target word may exceed its original degree. The maximum E degree there is the larger of its own grade and the sum of the C and D grades. Adding F's degree gives a bound strictly below m in every layer. The punctured parity on every output wire therefore extracts its actual output constant by the [concatenated parity argument](PROTECTED_REVERSE.md). The following residual map verifies coherence.

Use input words a+u, b+v, c+w, d+t, e+j, f+s and g+h with uniform independent zero-constant gauges in their input spaces. The three monitored physical gates give the successive words K+W, L+J and M+H, where

    K=c+ab,             W=w+a v+b u+uv,
    L=e+K d,            J=j+K t+d W+W t,
    M=g+L f,            H=h+L s+f J+J s.

The output constants are a,b,K,d,L,f,M. Holding these fixed, add the displayed terms in reverse to recover w,j,h from W,J,H; the other four residual words pass through. This bijection of gauge labels yields exactly the same positive and normalized uniform gauge column for every input, preserving reference entanglement. Each output computational bit can be read locally. Coherent recovery uses one fixed joint residual transformation.

Reproduce the result with

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_protected_forward_three
python3 -B -m ftqc_experimental.compose.protected_forward_three --verify tools/ftqc_experimental/compose/examples/protected-forward-three.receipt.json
~~~

### Appending a fourth stage on these inputs

A 35-tick test extends this exact circuit by CCX(G,H;I) and a concurrent Z check on G. H and I occupy two new surface patches and are charged for every preceding tick. Copying F's input grade to H and G's to I breaks the local parity decoder even at zero noise. At one innermost node take A, D, F and H equal to the four coordinate variables, B the constant one, and all four target words zero. These are allowed monomials of the assigned input grades. The successive carry products have punctured parities 0, 0, 0 and 1; all four true constants are zero. The last product is supported only at the all-ones point. Set all ancestor gauges to zero, B to logical one throughout, and every other node's input gauges to zero. The one wrong parity then contributes one at every ancestor. This is a positive-amplitude component in an ideal computational column, so the prescribed locally extracted fourth output cannot equal zero with certainty. A decoder using additional quantum side information would require a new proof.

A different proposed repair gives H degree zero at every layer, making its evaluation word a repetition of the logical bit. Then a physical Z fault on the H corner of the fourth native CCZ at tick 32 becomes a full logical surface Z row after the parity circuit. The signed-generator test traces it to sites 177, 178 and 179. This acts as logical Z on H at any one outer coordinate. The fault and the measured G stabilizer commute. With only this location noisy at rate p, the final channel mixes the two ideal outputs for H's plus and minus logical inputs with probabilities p and 1−p. Their trace distance becomes 1−2p. Contractivity and the triangle inequality give half-diamond error at least p for any terminal recovery. The two witnesses concern these specified continuations. A redesigned fourth stage and a physical bridge from the three-forward output to the differently graded reverse-midpoint input remain open. [Physical tape and witnesses](examples/forward-four-interface.receipt.json)

The [independent signed fault audit](forward_three_audit.py) reproduces the 28-tick full-bank bound. To replay the 35-tick interface checks run

~~~sh
PYTHONPATH=tools python3 -B -m unittest ftqc_experimental.compose.test_forward_four_interface
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.forward_four_interface --verify tools/ftqc_experimental/compose/examples/forward-four-interface.receipt.json
~~~
