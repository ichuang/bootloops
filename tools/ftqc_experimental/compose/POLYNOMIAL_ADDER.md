# A 264,034-qubit addition of a known 512-bit integer

At independent elementary fault rates up to 0.0001, the full logical channel has half-diamond distance at most **5.3991215 × 10⁻¹¹** for every known 512-bit addend and every input entangled with a reference. Each circuit occupies **264,034 physical qubits for 135 elementary ticks**, or **35,644,590 qubit-ticks**. The arithmetic uses local CXs and idles throughout. The input is an ideally encoded word. The output comparison includes one measured, orthogonal abort flag after a fixed mathematical terminal recovery. A physical conversion between this interface and the packed carry implementation would have to be priced separately.

## Arithmetic and channels

Let B = 2^512 and L = 2^36. Encode |x⟩ into the uniform coherent sum of the L integer labels x+jB. Represent each integer by residues in the 70 consecutive primes from 79 through 467. Their product exceeds (L+1)B, so the components of every translated column remain distinct. Each residue is itself stored in a [polynomial digit code](../../ftqc_codes/POLYNOMIAL_DIGIT.md). Translating its field evaluation sites permutes equal-positive-amplitude codeword terms and implements addition modulo the prime. [Coset arithmetic](../uncompute/CRT_COSET.md).

The endpoint measures whether the translated word is in the range of the initial isometry and issues a classical flag. For an input column that wraps modulo B, the translated and ideal cosets share L−1 of L terms. For an unwrapped column they share all terms. Different output columns are orthogonal. In the ideal addition frame the success Kraus operator is therefore A=I−P/L, where P projects onto wrapping inputs. For an arbitrary input density operator including a reference, the success-branch trace norm difference is at most 2/L by expanding ρ−AρA = (I−A)ρ + Aρ(I−A). The trace of the flagged branch is at most 2/L−1/L². Half the sum bounds the flagged channel distance by 2/L, or **2.9103831 × 10⁻¹¹**. A requirement that preserves coherence between success and failure at an undetected raw output would require the larger isometry error. This decoder measures the flag.

## Physical cost and faults

Each degree-(m+1)/2 polynomial over the prime field of order m uses m field symbols, with symbol distance (m+1)/2. Of the 70 digits, 16 use ten physical qubits per field symbol, 37 use twelve, and 17 use the distance-four code with 24 physical qubits per symbol. On each digit, all of its symbols and padding sites use that digit's chosen binary block. The code and its layout are fixed for all addends. For each physical bit of a symbol, a [two-pass mesh](../../ftqc_gadgets/CYCLIC_MESH.md) routes the requested translation. Every CX and idle occupies one elementary tick. Dummy sites may have arbitrary initial states. Their outputs undergo a known permutation within the dummy set and are discarded. Finished digits idle until the common deadline. Compilation of the public addend is offline. The densely occupied schedule and its upper bound require no mid-circuit resources or correction.

Correctable binary syndromes and field-symbol erasures are used internally by the fixed terminal decoder, then discarded. An out-of-alphabet symbol can be treated as a local erasure. Only the final coset abort flag enters the output. A single physical location can affect two symbols. The [read-two fault bound](../../ftqc_decoders/POLYNOMIAL_SYMBOLS.md) charges this dependence, along with arbitrary Pauli labels on faulty operands. Summing all 70 bounds gives a physical contribution below **2.4887385 × 10⁻¹¹**. All routes have the same deadline for any addend. The [route audit](../../ftqc_gadgets/examples/polynomial-routes-512.receipt.json) exhausts the 18,868 distinct shifts.

The [surface-code Cuccaro comparison](CUCCARO_SCREEN.md) uses peak qubits times physical depth and identifies separately the assumptions for the seven-T forward path and the reversible MAJ/UMA path.

## Replay

From the BootLoops root run

```sh
export PYTHONPATH=tools
python3 -m ftqc_compose verify tools/ftqc_compose/examples/polynomial-adder-512.json tools/ftqc_compose/examples/polynomial-adder-512.receipt.json
python3 -m unittest ftqc_decoders.test_polynomial_channel_oracle
```

The [input](../../ftqc_compose/examples/polynomial-adder-512.json) compiles B−1 as the archived example. The [receipt](../../ftqc_compose/examples/polynomial-adder-512.receipt.json) gives mesh and gate counts, the selected field and binary codes, the two error contributions, and the limiting arithmetic assumptions.
