# Carry pair with a physical cross-grade Bell relay

A `carry-relay` study runs two protected carry stages and teleports the
second carry into a fresh lower-degree block. The decoded output is the
five-block carry permutation together with the identity channel on every
spectator. The input may be entangled with a reference. The input promise
supplies ideally encoded data in a clear frame. A second, explicit supply
promise delivers an independent encoded low-degree plus state and an encoded
high-degree zero state just before the first Bell tick. Realizing this supply
would require its own preparation circuit and error bound.

Use the `carry-handoff` specification fields `constants`, `primitive`,
`levels`, `spectators`, `p` and `target`. The new kind is `carry-relay`.
`service_ticks` is required. A supplied `schedule` overrides the generated
pair tape and undergoes the same physical and exact-unitary checks.
The evaluator accepts one through eight identical levels with 3r < m ≤ 9
and at most 1,024 spectators. Setting `apply_frame` to true adds two noisy
transversal pulse ticks.

## Layout and timing

Every evaluation coordinate has its own seven-site line. The pair acts on
sites 0 through 4. Sites 5 and 6 receive the two ideal ancillas just in
time. CX from 6 to 5 creates the Bell resource. CX from 4 to 5 followed by
MX on 4 and MZ on 5 produces the Bell records. Before terminal decoding,
the five live sites are 0, 1, 2, 3 and 6, of respective grades
r, r, 2r, r, r. The measured sites become vacant. The construction charges
every waiting block, including all spectators, during all Bell, service
and pulse ticks.

- `service_ticks=0` returns a frame record for external processing.
- A positive integer through 2⁶³ − 1 declares a latency for ideal classical
  processing, including distribution when pulses are requested. The bound
  charges that wait to the quantum circuit and assumes the stated service.
- `service_ticks="lookup"` uses the timed hardwired minimum-weight
  controller for both high-degree Bell outcomes. Concatenation levels run
  successively. Parallel binary distribution of the resulting two bits to
  the destination coordinates is included when pulses are requested.
  The receipt gives the classical gate count and workspace bounds under
  the controller's model.
- With `apply_frame=true`, the circuit applies X controlled by the decoded
  Z record and Z controlled by the decoded X record. Every disabled pulse
  is a noisy idle. Physical frame application requires positive service
  latency or the lookup controller.

`physical_qubits` is peak quantum occupancy and `qubit_ticks` is that peak
times the full depth. `occupied_qubit_ticks` sums actual usage across the
pair, Bell measurement and remaining wait. `physical_locations` counts a
joint gate once and charges one location per idle. Factory resources and
off-line hardwiring are external to the quantum totals.

## Bound and interface

The verifier transports fault-source sets through the actual pair tape.
On site 4 each X or Z component of a Pauli term requires at least one of
the corresponding sources to fire. For N sources the event is bounded by
1 − (1 − p)^N. The connector uses those physical cell probabilities before
any recovery. Data faults already present on site 4 can corrupt Bell
readout. Fresh surviving-site faults and waits can corrupt the delivered
block. The disjoint coordinate lines give independent indicator supports
for each fixed sector under the specified location model. The method
allows correlations between Pauli labels and between different blocks.

The held wires use their original pair sources plus one fresh idle source
per connector or frame-service tick. Their terminal recursive CSS recovery
bounds and the transferred block's bound enter a joint union bound. On a
good support all Bell signs and externally decoded outputs agree with the
ideal channel on arbitrary reference-entangled inputs. The resulting
`upper` bounds half the diamond distance. `target_achieved` uses strict
inequality.

`wrong_frame_upper` bounds corruption of a decoded sign.
`output_cell_upper` bounds a raw residual physical mark on each new
coordinate, including after conditional pulses. A following physical
gadget must transport these residual sources and account for a bad frame.
The externally decoded joint bound does not itself supply a clean
physical input for another stage. Geometry for the next gate must also
connect site 6 to its new partners.

For constant pair 11, native CCZ, four copies of (m,r) = (9,2), and 510
spectators, the lookup controller takes 3,844 ticks to decode both Bell
outcomes and 36 ticks to distribute the bits. With physical frame pulses,
the online depth is 3,893 and the peak is 35,251,219,323,397 qubits.
The occupied volume is 136,702,523,931,717,541 qubit-ticks. At p = 10⁻⁴
this circuit's upper bound saturates at one, so the estimate is
inconclusive. At p = 10⁻⁷ the upper bound is 1.02801 × 10⁻³². As a
separate conditional comparison, declaring one tick for ideal decoding
and distribution gives a depth of 14 and an upper bound of 1.91464 × 10⁻¹¹
at p = 10⁻⁴. The timed controller uses the longer service schedule.

Run `PYTHONPATH=tools python3 -m unittest -v ftqc_experimental.compose.test_carry_relay`
from the BootLoops root. The battery checks the old site's source IDs and
rates, rejects inserted resets and invalid level profiles, checks each
lifetime and location count against a hand calculation, and tests the
strict target on all live blocks together.
