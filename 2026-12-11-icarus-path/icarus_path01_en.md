---
title: "The Icarus Path — Flying a Zero-Burn Probe from Jupiter into the Sun with Integers Only"
published: true
tags: space, simulation, python, astronomy
---

At 07:47 JST on 10 December 2026, JAXA's Mio separated from ESA's MPO in orbit around Mercury. After an eight-year cruise and nine gravity assists, the two orbiters are finally circling Mercury on their own.

https://dev.to/morc_b13/bepicolombo-two-eyes-on-mercury-mpo-and-mio-after-nine-flybys-3bb2

In the previous article I followed BepiColombo's route with animated figures and propagated part of its orbit with addition-only tools. This is the sequel. This time I launch a probe of my own, under one rule: **after launch it never fires an engine**. The target is not Mercury but the Sun itself. The question is whether gravity alone can trace the path of Icarus, whose wax wings melted and dropped him into the Sun.

## Falling is harder than escaping

A rocket leaving Earth already moves around the Sun with Earth at about 30 km/s (known value).

- **To escape the solar system** from Earth's distance you need about 42 km/s relative to the Sun. You already have 30 km/s, so adding about 12 km/s along Earth's motion is enough (known value).
- **To fall straight into the Sun** you have to cancel all 30 km/s of sideways speed.

Cancelling 30 km/s is far harder than adding 12 km/s. The Sun is right there in the sky, yet it is one of the hardest places to reach. It is the same reason Mercury is "close but far", only stronger.

## Two paths

Instead of burning fuel, we ask planets to take the sideways speed away.

**The Venus path** is how NASA's Parker Solar Probe works. Each Venus flyby lowers the closest point to the Sun (perihelion). But however many times you fly past the same planet, the size of your speed relative to it (v∞) does not change; only its direction does. So there is a floor to how low the perihelion can go. Since 24 December 2024 Parker has kept to an orbit that passes 9.86 solar radii from the Sun's centre, about 6.2 million km from the surface, at about 690,000 km/h (known values). It gets close, but it never falls in.

**The Jupiter path** goes outward first, to Jupiter. Passing in front of Jupiter (on the side it is moving towards), the probe hands its orbital momentum around the Sun to Jupiter and then falls straight in. Going the long way out is what gets you to the Sun. Passing behind Jupiter does the opposite: the probe gains momentum and leaves the solar system. That is the side Voyager used (known).

## The people behind the gravity assist

The idea that a planet's gravity can speed up a spacecraft goes back to a paper Yuri Kondratyuk wrote in 1918–19 and published in 1938. In the early 1960s Michael Minovitch worked out concrete trajectories by computation. Mariner 10 then flew the first real Venus-to-Mercury path (known).

Giuseppe "Bepi" Colombo took the next step. He showed that after Mariner 10's first pass of Mercury, setting its solar orbital period to twice Mercury's would let it meet Mercury again and again. His name is on BepiColombo, now orbiting Mercury.

## What was fixed before running

Before flying the Jupiter path for real, I wrote down what result would mean what.

| Criterion | Content |
|---|---|
| 1 Falls in | distance from the Sun's centre goes inside the solar radius (695,700 km) |
| 2 Misses Jupiter | closest approach to Jupiter's centre stays outside Jupiter's radius (71,492 km) |
| 3 Launch speed | v∞ relative to Earth lies in the pre-estimated window (about 10.6–12.2 km/s) |
| 4 v∞ bookkeeping | speed relative to Jupiter is the same before and after the flyby to within 1% |
| 5 Negative control | with Jupiter's gravity switched off, the same launch does not fall into the Sun |

The window in criterion 3 is a planar estimate for a pass in front of Jupiter. Speed relative to Jupiter must exceed Jupiter's orbital speed (about 13 km/s), and the bend available near Jupiter's cloud tops must be enough. Both hold only in a narrow band of launch speeds. That band is about the same as the roughly 12 km/s needed to escape the solar system.

## How the computation is built

The work is split into two stages.

**Preparation (observer side, floating point).** I stepped launch dates for 2027–2032 every 4 days and flight times to Jupiter every 10 days. For each pair I solved the Earth-to-Jupiter transfer (a Lambert solution) and kept those where Jupiter could cancel the sideways speed. The cheapest one with margin was **launch on 25 December 2028, reaching Jupiter in 510 days**. A differential correction then chose exactly where to pass Jupiter so the probe heads for the Sun, which fixed the launch velocity. Planet positions come from astropy's built-in ephemeris.

**The run (integers and addition only).** The launch position and velocity, and the Sun's and Jupiter's positions at every step time, are handed over as integers in picometres. From there `icarus_int.py` moves the probe under the Sun's and Jupiter's gravity alone.

- Steps are powers of two in seconds (32 s to about 18 h). Velocity × time is just the velocity doubled k times.
- Multiplication is double-and-add. Division is the doubling ladder subtracted from the top (`ladder_div` from the B13 library). Square roots start from the previous value and are refined with ladder divisions.
- The only operations are: add, add with the sign flipped, and compare.

I ran it with and without Jupiter's gravity. Each run took about three seconds.

## Results

The integer run was judged against the criteria fixed beforehand (`icarus_check.py`).

| Criterion | Verdict | Value |
|---|---|---|
| 1 Falls in | pass | inside the solar radius on day 1,103, 692,031 km from the centre |
| 2 Misses Jupiter | pass | closest approach 314,788 km (4.40 Jupiter radii), day 508 |
| 3 Launch speed | pass | 10.685 km/s relative to Earth |
| 4 v∞ bookkeeping | pass | 13.353 km/s on entry, 13.352 km/s on exit |
| 5 Negative control | pass | without Jupiter the probe comes no closer than 0.984 AU |

The itinerary:

- 25 Dec 2028: launch, 40.9 km/s relative to the Sun
- 17 May 2030: passes in front of Jupiter; speed relative to the Sun drops from 14.9 km/s to 5.5 km/s
- 2 Jan 2032: crosses the solar radius at 619 km/s

The probe's orbital momentum around the Sun (angular momentum) fell from 5.64×10⁹ km²/s before Jupiter to 3.38×10⁶ km²/s just before impact, roughly 1/1,700. Handing that momentum to Jupiter is why it falls.

The floating-point preparation and the integer run agree at closest approach to Jupiter (314,788 km in both).

The figure below shows the three years, Sun-centred and seen from ecliptic north. It zooms in automatically near the Sun. The dotted ellipse is Parker's orbit, for comparison. The lower-right panel magnifies the Jupiter flyby in the plane of the pass, with Jupiter to scale: the probe passes 314,788 km from its centre (4.40 Jupiter radii) and never touches it.

<!-- CodePen slot: icarus_path_en.html (Icarus path — to the Sun via Jupiter with zero burns) -->
{% codepen https://codepen.io/editor/morcb13-bit/pen/01a262b4-0ffe-71ee-8af3-67098e27e8cb %}

## The three years as addresses

As in the previous article, here are the sizes read on the B13 address ladder (Planck length is address 0, each step is a factor of 13, 13^k).

| Place | Address |
|---|---|
| near Jupiter (5.38 AU from the Sun) | 41.921 |
| Earth's orbit (1 AU) | 41.265 |
| Parker's perihelion (9.86 solar radii) | 40.063 |
| the Sun's surface (solar radius) | 39.171 |

Parker keeps circling just above address 40 and never goes below it. The zero-burn probe first climbs to 41.9, then in three years crosses the 40 boundary and comes down to the Sun's surface at 39.2.

## Closing

In the last episode of the 1966 *Astro Boy* anime, Astro carries a capsule meant to calm a disturbance on the Sun and flies into it himself. His rocket's guidance had failed, so he went under his own power.

Going straight in like Astro means cancelling the 30 km/s of sideways speed inherited from Earth by yourself. With zero burns you can still reach the Sun, but you have to go out to Jupiter and spend three years falling.

Mio and MPO start observing Mercury in April 2027. Our Icarus, launched at the end of 2028, reaches the Sun on New Year 2032.

---

**Scripts run**

`icarus_scripts.zip` (flat)

- `search_window.py`: launch-window search (observer side, floating point)
- `ephem.py`: hourly table of Sun and planet positions (`python3 ephem.py 2028-12-25 1800` builds ephem.npz)
- `lambert_mod.py`, `fly_float.py`, `target.py`: aim the Jupiter pass and fix the launch velocity (observer side)
- `make_input.py`: builds the integer input `icarus_input.json`
- `icarus_int.py`: the run, integers and addition only (`--no-jupiter` for the negative control)
- `icarus_check.py`: verdicts for criteria 1–5
- `b13_roots.py`: B13 library (ladder division)
- `icarus_build_html.py`: builds the animated figure
- Outputs: `target_out.txt`, `icarus_int_main_out.txt`, `icarus_int_nojup_out.txt`, `icarus_check_out.txt`, `icarus_int_main_out.json`, `icarus_int_nojup_out.json`

**Data and sources**

- Planet positions: astropy built-in ephemeris (rotated to ecliptic J2000)
- Constants: IAU nominal values (solar GM 1.32712440018×10²⁰ m³/s², solar radius 695,700 km); Jupiter GM 1.26686534×10¹⁷ m³/s², equatorial radius 71,492 km
- JAXA ISAS, "Mio separated in Mercury orbit": https://www.isas.jaxa.jp/topics/004720.html
- NASA, "After Latest Swing Past Sun, NASA's Parker Solar Probe Checks in": https://science.nasa.gov/blogs/parker-solar-probe/2026/09/10/after-latest-swing-past-sun-nasas-parker-solar-probe-checks-in/
- NASA, "NASA's Parker Solar Probe Sails Through 25th Sun Flyby": https://science.nasa.gov/blogs/parker-solar-probe/2025/09/18/nasas-parker-solar-probe-sails-through-25th-sun-flyby
- WHPI, "Parker Solar Probe 26th Perihelion": https://whpi.hao.ucar.edu/whpi_campaign-psp26p.php
- Wikipedia, "Gravity assist": https://en.wikipedia.org/wiki/Gravity_assist
- Wikipedia, "Michael Minovitch": https://en.wikipedia.org/wiki/Michael_Minovitch
