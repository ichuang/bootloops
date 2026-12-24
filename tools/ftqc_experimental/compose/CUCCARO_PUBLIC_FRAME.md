# One carry circuit for every public addend

The same seven logical gates at the midpoint occur for every 512-bit public command on the following Cuccaro-derived reversible ripple. All command-dependent pulses occur before or after a common sequence of 1,531 gates. This gives a precise use for a certificate on arbitrary encoded midpoint inputs. Physical preparation of the checkpoint, the other carry gates and their noisy interfaces still need their own joint accounting. The earlier increment path specifies the wire ordering. The new compiler supplies the public masks and the clean carry slots needed for general commands. [Common path](cuccaro_reverse.py) · [Reproducible logical checks](examples/cuccaro-public-frame-512.receipt.json)

Let x_i and a_i be a data bit and a public addend bit. If c_i is the true incoming carry, store K_i = c_i XOR a_i and temporarily set each interior data bit to Y_i = x_i XOR a_i. The outgoing majority bit equals a_i XOR (Y_i AND K_i). Thus a positive-control Toffoli into a slot prepared in a_i XOR a_(i+1) writes exactly K_(i+1). The first incoming slot K_1 is a_1 XOR (a_0 AND x_0), so one optional CNOT suffices to load it from a clean public bit. The top data bit remains x_(n-1) until the central CNOT adds K_(n-1) into it, giving the top sum directly.

On the return pass, undo each forward Toffoli before its two inputs change. This restores the target slot to its initial public bit. The next CNOT from K_i into Y_i writes x_i XOR c_i. The final public X masks produce the interior sum bits, write x_0 XOR a_0 and return every carry slot to zero. No gate contributes a phase. Induction therefore gives exact addition modulo 2^n on arbitrary coherent input, including a reference. The compiler uses n−1 clean carry slots and fits inside the literal baseline register bank. It keeps common nonlinear gates even when a particular command admits further constant folding.

For the two highest forward stages, name the inputs A,B and the target C; the next stage uses C,D and targets E. Write F for the top data bit. The common path executes CCX(A,B;C), CCX(C,D;E), CX(E,F), CCX(C,D;E), CX(C,D), CCX(A,B;C), CX(A,B) in that order. The public masks are outside this interval. A physical error bound for an ideally encoded midpoint with arbitrary inputs therefore applies to the same conditional interface for every command. Installing a mathematical decoder between adjacent intervals would change the experiment.

Tests exhaust every input and command for widths three through six, including scratch restoration, and reject removal of a public carry initialization or reverse gate. The receipt checks the sixteen local truth-table rows, the actual wire labels and common gate order at width 512, and full-width basis inputs including wraparound and alternating commands.

~~~sh
PYTHONPATH=tools python3 -B -m unittest ftqc_experimental.compose.test_cuccaro_public_frame
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.cuccaro_public_frame --verify tools/ftqc_experimental/compose/examples/cuccaro-public-frame-512.receipt.json
~~~
