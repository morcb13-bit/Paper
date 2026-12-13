---
Beating Double Precision with Integers and Addition ― Checking the Icarus Path Against a 60-Digit Reference
---

In the previous article, we sent a probe that never fires its engine after launch out to Jupiter, and used a Jupiter swing-by to drop it inside the radius of the Sun. The main computation advanced the probe using only integers and addition.

【Previous article】
The Icarus Path ― Flying a Zero-Burn Probe from Jupiter into the Sun, with Integers Only
https://dev.to/（URL of the Icarus Path article）

This time there is only one question: **can integers and addition alone compute an orbit accurately?** This is not about how well the physical model matches reality. We measure the accuracy of the computing method itself.

## What we compare

Errors in an orbit computation come from two places:

- **Integration error**: the drift that comes from advancing time in discrete steps
- **Arithmetic error**: the drift that comes from how numbers are represented and calculated

Only the arithmetic error depends on whether we use integers or floating point. So we ran three computations under identical conditions.

| Computation | Number handling |
|---|---|
| Integer version | Integers in picometres (pm). Only three operations: add, add with the sign flipped, compare |
| Double precision (observer side) | Floating point (float64) |
| Numerical reference (observer side) | mpmath, 60 digits |

All three share the same input (launch position and velocity, positions of the Sun and Jupiter at each time), the same list of steps (4,855 steps), and the same integrator (leapfrog: half kick, drift, half kick). The 60-digit run is a numerical reference that runs the same integrator at high precision; it is not the exact solution of the equations of motion. The differences between the three come mainly from the finite precision and rounding of each arithmetic method.

## What we decided before running

| Criterion | Content | Pass |
|---|---|---|
| A1 Whole-path position | Position deviation from the reference (maximum over all steps) | 1 km or less |
| A2 Against double precision | Integer deviation vs. double-precision deviation | Integer within 10× of double |
| A3 Falling step | Index of the step that enters the solar radius | Same as the reference |
| A4 Jupiter closest approach | Closest distance to Jupiter's centre | Within 1 km of the reference |

## There are two orders for the division

In a leapfrog kick, we add "acceleration × dt/2" to the velocity. Gravitational acceleration is GM·d ÷ r³ (d is the direction to the body, r the distance). The step dt is a power of two in seconds, so multiplying by dt/2 is just doubling k−1 times (dt = 2^k).

Written in integers, there are two orders, depending on where the division goes:

- **Order A (divide, then double)**: cut GM·d ÷ r³ to an integer in pm/s², then double it k−1 times
- **Order B (double, then divide)**: double GM·d k−1 times, then divide by r³ once (rounded to nearest)

Both use only add, add with the sign flipped, and compare. The only difference is when the fractional part of the division is dropped. In Order A, the dropped fraction (up to 1 pm/s²) is multiplied by dt/2 as well — up to 2¹⁵ = 32,768 times where the steps are long. And because it truncates toward zero, the dropped part always leans the same way. In Order B, the dropped part is at most 0.5 pm/s per kick, with no bias in direction.

## Results

| | Max deviation, whole path | Deviation at Jupiter closest approach | Falling step |
|---|---|---|---|
| Double precision | 81 m | 8.5 mm | Same as reference |
| Integer, Order A | 6,390 km | 159 m | One step early |
| Integer, Order B | **0.24 m** | **0.73 mm** | Same as reference |

Order B passes A1–A4. Its maximum deviation over the whole path is about 1/346 of double precision's, and about 1/12 at the Jupiter closest approach. Order A fails A1, A2 and A3.

The deviation grows in the same shape for double precision and Order B: it gets larger after Jupiter, on the leg that falls toward the Sun, because a falling orbit amplifies small deviations. What sets the difference is the size of the fraction created at each step.

**Using integers does not in itself limit accuracy. With the order of operations and the word width chosen, integers compute more finely than double precision.**

## Word width

The integers that appear in the Order B computation reach 282 bits at most (observer-side reading). Integers can take whatever width is needed. The double-precision mantissa is 53 bits, and the smallest difference it can represent around 1 AU is about 30 μm (knowledge). Integers in picometres are more than seven orders of magnitude finer.

## Circuit size

If addition and comparison are enough, what arithmetic unit does the machine need? We counted cells after logic synthesis (yosys) onto generic gates.

| Arithmetic unit | Cells |
|---|---|
| Adder + compare, 282 bits (width needed by Order B) | 2,064 |
| Multiplier, 53×53 bits (double-precision mantissa) | 17,016 |
| Divider, 53 bits | 9,522 |

The double-precision multiplier and divider together come to 26,538 cells. The integer version's unit is about 1/13 of that. We compared only the arithmetic units; a real FPU also needs normalisation, rounding and square-root circuits.

On the other hand, one step needs about 18,000 operations in the integer version and about 60 in double precision. Run one at a time on a single unit, the integer version takes longer. What is shown here is that a small unit with neither a multiplier nor an FPU reaches better than double-precision accuracy — not that computation time or power drops.

## The Icarus Path, recomputed

We reran the main computation in Order B and judged the previous article's criteria 1–5 again (`icarus_check.py`).

| Criterion | Verdict | Value |
|---|---|---|
| 1 Falls | Pass | On day 1,103, 658,403 km from the Sun's centre, inside the radius |
| 2 Does not hit Jupiter | Pass | Closest approach 314,788 km (4.40 Jupiter radii), day 508 |
| 4 v∞ ledger | Pass | 13.353 km/s in, 13.352 km/s out |
| 5 Negative control | Pass | Without Jupiter, it gets no closer to the Sun than 0.984 AU |

The point inside the radius agrees with the numerical reference (658,403.495 km) to within 0.12 m. The speed at the moment of falling is 635 km/s.

## Closing

We ran the integer version, double precision and a 60-digit numerical reference with the same input, the same steps and the same integrator, and compared them over the whole path. The orbit advanced with only add, add with the sign flipped and compare followed the reference about 346 times more closely than double precision, and agreed down to the step at which it falls into the Sun. The keys were the order that places the division once, at the end, and a word width that can be as wide as needed. And the arithmetic unit for this is about 1/13 the size of a double-precision multiplier and divider.

---

**Scripts**

`icarus_precision_scripts.zip` (flat, no nested folders)

- `icarus_int.py`: main run, integers and addition only (Order B; `--no-jupiter` for the negative control)
- `icarus_check.py`: criteria 1–5 from the previous article
- `compare_orders.py`: whole-path comparison of Order A, Order B, double precision and the 60-digit reference, with operation counts (criteria A1–A4)
- `b13_roots.py`: B13 library (ladder division)
- `icarus_input.json`: integer input for the main run (same as the previous article)
- `alu.v`, `mulc.v`, `divc.v`, `synth.sh`: logic synthesis of the arithmetic units (yosys, `pip install yowasp-yosys`)
- Outputs: `compare_orders_out.json`, `synth_out.txt`, `icarus_int_main_out.txt`, `icarus_int_nojup_out.txt`, `icarus_check_out.txt`, `icarus_int_main_out.json`, `icarus_int_nojup_out.json`

**Data and sources**

- Input and ephemeris: same as the previous article (astropy built-in ephemeris, rotated to ecliptic J2000)
- Gravitational parameters and radii: IAU nominal values (Sun GM 1.32712440018×10²⁰ m³/s², solar radius 695,700 km), Jupiter GM 1.26686534×10¹⁷ m³/s², Jupiter equatorial radius 71,492 km
- Numerical reference: mpmath (60 digits)
- Logic synthesis: Yosys 0.71 (YoWASP build), `synth -flatten` then `abc -g AND,NAND,OR,NOR,XOR,XNOR,MUX`

**【Code】
https://github.com/morcb13-bit/Paper/tree/main/（folder in this repository）
