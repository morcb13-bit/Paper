---
Falling into the Sun on Composed Ellipses and Hyperbolas ― Walking the Three-Body Path with Addition
---

In the previous article, we sent a probe that never fires its engine after launch out to Jupiter, and used a Jupiter swing-by to drop it inside the radius of the Sun. That main computation evaluated Newton's formula (acceleration = GM·d ÷ r³) with integers and addition.

【Previous article】
The Icarus Path ― Flying a Zero-Burn Probe from Jupiter into the Sun, with Integers Only
https://dev.to/（URL of the Icarus Path article）

Evaluating a formula with integers only replaces the formula's arithmetic with addition. It is not an automaton that advances a state by a fixed rule. Ellipses and hyperbolas can be drawn directly as integer points, so an orbit should be able to simply walk along them. This time we follow the same journey by walking on integer conic sections, without any formula that needs division.

## Walking on a curve

Put the Sun (or Jupiter) at the origin, align the curve's axis with x, and walk on a lattice with 1 km spacing. An ellipse and a hyperbola with a focus at the origin are the points where the following value F is 0:

- Ellipse: F = b²(x + c)² + a²y² − a²b²
- Hyperbola: F = b²(x − c)² − a²y² − a²b²

a and c are integers (km), and b² is the difference of a² and c², so the focus lands exactly on the origin.

The rule for one step is just this:

- Among the neighbouring lattice points in the direction of travel (straight or diagonal), move to the one where F is closest to 0.
- Update F, and how F changes when moving to each neighbour, by adding fixed constants (2b² and 2a²).

**The clock is area.** We use Kepler's second law directly: the line to the Sun sweeps equal areas in equal times (knowledge). At each step we add A₂ += x·dy − y·dx. Since dx and dy are −1, 0 or 1, this only adds or subtracts a coordinate. A₂ is twice the swept area, and the elapsed time is A₂ divided by twice the areal velocity. The only division is when the time is read out.

We compared this clock with the Kepler time of the same lattice curve (60 digits, observer side):

| Curve | Span walked | Max difference, area clock vs Kepler time |
|---|---|---|
| Sun ellipse after launch | 469 days | 0.000002 s |
| Hyperbola near Jupiter | 80 days | 0.012 s |
| Sun ellipse after Jupiter | 570 days | 0.0002 s |

Walking on the curve and counting time by area agree almost exactly.

## Splitting into two bodies leaves out the three-body part

First, we ran the journey in the simplest form. Outside Jupiter's sphere of influence (radius 48.2 million km, knowledge) the probe walks a Sun ellipse; inside, a Jupiter hyperbola; at the boundary it switches curves (patched conics).

There are only three switches: at launch, on entering the sphere of influence and on leaving it. The whole journey takes 1,706,761,758 steps, each of them only add, add with the sign flipped, and compare. The probe enters the solar radius (695,699 km from the centre). Without switching at Jupiter, it gets no closer to the Sun than 0.9835 AU (negative control).

However, the closest approach to Jupiter and the arrival day differ from the three-body reference (described below):

| | Jupiter closest approach | Arrival |
|---|---|---|
| Three-body reference | 323,022 km | day 1,110.23 |
| Three switches | 339,693 km (+5.2%) | day 1,119.22 (+9.0 days) |

A conic section arises only in a two-body problem, where just two bodies attract each other. The three-body problem of the Sun, Jupiter and the probe (the restricted three-body problem, ignoring the probe's mass) has no closed path like an ellipse or a hyperbola (knowledge). This difference is what the two-body split leaves out.

## Composing the ellipse and the hyperbola

Seen from Jupiter, the probe is never captured, from the start of the journey to the end. The two-body path of the probe and Jupiter is always a hyperbola. So we compose the Sun ellipse and the Jupiter hyperbola at every step (a splitting method that combines two-body solutions, knowledge).

One step h has three parts:

1. Walk the Sun ellipse for h/2.
2. Walk the Jupiter hyperbola for h, then take back the straight-line part (velocity × h). What remains is only the bending by Jupiter.
3. Walk the Sun ellipse for h/2.

Moving into and out of the Sun's frame or Jupiter's frame is only adding or subtracting position and velocity (a Galilean transformation). At the start of each part, the curve is re-derived from the current position and velocity; this is where division and a square root are used. The walking inside each part — several billion steps in total — is only add, add with the sign flipped, and compare.

The step is chosen by comparing the distances to the Sun and Jupiter, as a power of two in seconds (from 32 s to about 18 hours). The pass by Jupiter takes about three hours, so the step is fine there.

**Figure 1: Falling into the Sun on composed ellipses and hyperbolas** (orbit_compose.html)
@[codepen](（CodePen URL）)

## Results

The comparison is with a three-body reference (observer side, floating point). Using the same ephemeris (astropy built-in, hourly), we solved the equations of motion of the probe pulled by the Sun and Jupiter at the same time, with an 8th-order Runge–Kutta method. Changing the tolerance through 10⁻¹¹, 10⁻¹² and 10⁻¹³ moves the closest approach by only 0.04 km and the arrival by only 4 s.

We fixed three pass criteria before running:

- The probe enters the solar radius.
- The Jupiter closest approach is within 5% of the reference.
- The arrival day is within 5 days of the reference.

| Computation | Jupiter closest approach | vs reference | Arrival | vs reference | Falls in |
|---|---|---|---|---|---|
| Three-body reference | 323,022 km | ― | day 1,110.23 | ― | ✓ |
| Composed, fixed step 2¹⁶ s | 278,972 km | −13.6% | ― | ― | ✗ |
| Composed, step chosen by distance | 317,590 km | −1.7% | day 1,106.52 | −3.7 days | ✓ |
| Composed, that step halved | 320,606 km | −0.75% | day 1,109.29 | −0.9 days | ✓ |
| Three switches | 339,693 km | +5.2% | day 1,119.22 | +9.0 days | ✓ |
| Previous article (leapfrog, integers) | 314,788 km | −2.5% | day 1,103.89 | −6.3 days | ✓ |

- **Composed, step chosen by distance:** meets all three criteria.
- **That step halved:** the difference at Jupiter shrinks by a factor of 2.2 and the arrival difference by 3.9. The finer the step, the closer the composed path comes to the three-body path.
- **Fixed 18-hour step:** cannot resolve the encounter with Jupiter, and the probe does not fall into the Sun. The step needs to be chosen by the distance to the bodies.

The curves were re-derived about 14,600 times with the distance-chosen step, and about 29,200 times with half of it.

## The Lorentz transformation and four dimensions

Walking on a hyperbola is a hyperbolic rotation, which has the same form as a Lorentz transformation (knowledge).

- **On the same hyperbola, composition is adding angles.** Two hyperbolic rotations in a row make one rotation by the sum of their hyperbolic angles (rapidities). The hyperbolic angle is twice the area of the sector swept on the hyperbola. Advancing the area clock and stacking hyperbolic rotations are the same operation.
- **Changing frames is only shifting.** Changing between the Sun's frame and Jupiter's frame is a Galilean transformation, the limit of the Lorentz transformation as the speed of light goes to infinity. All it does is add position and velocity.
- **The only difference from four-dimensional rotation is one sign.** A Lorentz transformation is a rotation in the six planes of four-dimensional space-time. In the three space–space planes it is an ordinary rotation; in the three planes containing time it is a hyperbolic rotation that keeps t² − x². The only difference from ordinary four-dimensional rotation is that the time axis has the opposite sign.

In this figure, the Sun ellipse (a circle's rotation, stretched) and the Jupiter hyperbola (a hyperbolic rotation) are mixed at every step.

## Closing

We walked on integer conic sections without any formula that needs division. One step only moves to a neighbouring lattice point by addition. The clock is the swept area.

Splitting into two bodies alone missed the three-body part. Composing the Sun ellipse and the Jupiter hyperbola at every step, and changing frames by addition, made the path converge to the three-body path: −1.7% at closest approach and −3.7 days at arrival with the distance-chosen step, and −0.75% and −0.9 days with half that step. The zero-burn probe curls round the front of Jupiter on composed ellipses and hyperbolas and falls into the Sun.

---

**Scripts**

`orbit_compose_scripts.zip` (flat, no nested folders)

- `walk.c`: the automaton that walks on a curve (C; add, add with the sign flipped, compare). `gcc -O3 -o walk walk.c`
- `conic_lib.py`: re-deriving curves, changing frames, positions of the bodies
- `journey.py`: the three-switch journey (`--no-jupiter` for the negative control)
- `kepler_check.py`: area clock vs Kepler time
- `compose.py`: composing the ellipse and the hyperbola (`grid` = step chosen by distance, `grid2` = half of it, a number k = fixed step 2^k s)
- `ref3body.py`: the three-body reference (observer side, 8th-order Runge–Kutta)
- `ephem.py`, `make_ephem_int.py`: hourly ephemeris and its integer table
- `icarus_int.py`, `b13_roots.py`: doubling multiplication and ladder division (B13 library)
- `icarus_input.json`: launch position, velocity and step list (same as the previous article)
- `make_figure_data.py`, `build_figure.py`, `figure_template.html`: build the moving figure
- `criteria.md`: criteria fixed before running
- Outputs: `kepler_check_out.json`, `journey_out.json`, `journey_nojup_out.json`, `conics.json`, `compose_grid_out.json`, `compose_grid2_out.json`, `compose_16_out.json`, `ref3body_1e-11.json`, `ref3body_1e-12.json`, `ref3body_1e-13.json`

**Data and sources**

- Ephemeris: astropy built-in (rotated to ecliptic J2000), hourly
- Gravitational parameters and radii: IAU nominal values (Sun GM 1.32712440018×10²⁰ m³/s², solar radius 695,700 km), Jupiter GM 1.26686534×10¹⁷ m³/s², Jupiter equatorial radius 71,492 km
- Three-body reference: SciPy solve_ivp (DOP853)

**【Code】
https://github.com/morcb13-bit/Paper/tree/main/（folder in this repository）
