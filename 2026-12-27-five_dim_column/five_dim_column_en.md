---
title: "I Built a Five-Dimensional Graph — and Dropping an Axis Changed the Story"
published: false
tags: datavisualization, math, javascript, statistics
---

A light one for the end of the year.

A graph on paper has two dimensions. Draw it in perspective and you get three. Beyond that, I assumed, you were stuck.

A moving figure changes that. **You can simply rotate.** Mix a new axis into the rotation and it comes onto the screen a little at a time. Axes you don't need can be dropped, and any two can be swapped. So you can build **a graph that lets you choose which dimension to stop at**.

I made three, and each one showed something different. (The labels inside the figures are in Japanese; the text below tells you what to look for.)

## 1. Gravity is depth, time is a step count

Space first. Five axes:

| Axis | Meaning |
|---|---|
| 1–3 | position x, y, z |
| 4 | gravity, read as the *depth* of space |
| 5 | time, read as the number of steps an automaton has taken |

There are only three rules. If the neighbouring cells differ in depth, add the difference to the velocity. Add the velocity to the position. Add 1 to the step count.

**Figure 1: a five-dimensional graph** (five_dim_graph.html)
@[codepen](CodePen address goes here ← paste `five_dim_graph.html`)

You are looking at the same paths of the same nine particles throughout, yet the shape depends on where you stop.

- x and y only: **rings**.
- Add depth: a **funnel**.
- Add the step count: **helices**.

These are not three phenomena. They are one path in five dimensions, stopped in three places.

I ran it for 20,000 steps and checked:

- **Movement per step** is at most 1 along every one of the five axes.
- **Subtracting in reverse order** brings all nine particles back to their original integers.
- **Control**: with the depth made flat, nothing orbits; the particles leave in straight lines.

Satellites fit on the same five axes. The faster a satellite moves and the deeper it sits, the fewer ticks its clock makes in a given number of steps. A GPS clock gains 38.5 microseconds a day on the ground: it loses 7.2 to speed and gains 45.7 from sitting in a shallower place. (The figure does not read out clocks yet.)

## 2. A galaxy is six-dimensional

Next, a simulated collision between the Milky Way and Andromeda. Each star has three positions and three velocities, so the data are six-dimensional from the start.

**Figure 2: where do you stop?** (multi_dim_graph.html)
@[codepen](CodePen address goes here ← paste `multi_dim_graph.html`)

I counted how often a star's nearest neighbour comes from the same galaxy. Pure chance gives 54%.

| Moment | 3 position axes | 3 velocity axes | all 6 |
|---|---|---|---|
| Overlapping | 95% | 100% | 100% |
| Farthest apart | 100% | 66% | 100% |
| After merging | 63% | 59% | 72% |

While the galaxies overlap, they look mixed in position but split cleanly in velocity. When they are far apart, it is the other way round. **Swapping axes is enough to reveal what was hidden.**

Even after the merger, all six axes together keep a faint trace of where each star came from. It fell short of the bar I had set in advance, though: I asked for at least 10 points above position alone and got 9.3. In the control, with velocities shuffled among stars, the figure was 60%, with no gain.

## 3. An opinion poll is five-dimensional too

At this point you notice that it doesn't have to be space.

Sex, age, region, education, voting intention: five axes again. A public dataset covers a survey taken before Chile's 1988 plebiscite, which asked whether General Pinochet should stay in power for another eight years. I placed the 2,521 people with complete answers on a five-dimensional grid.

**Figure 3: a poll on a five-dimensional graph** (survey_graph.html)
@[codepen](CodePen address goes here ← paste `survey_graph.html`)

With a poll there are two ways to drop an axis:

- **Add up** the head counts along it.
- **Cut a window**, keeping only the people with one value.

Adding up is literally addition. Drop the five axes in any order and you get the same integers; I checked every order.

### The story was hiding in the axis I dropped

Stop at age and vote, and support for "Yes" rises with age: 30% of people in their twenties, 42% of those 50 and over.

Now cut a window on education:

| | "Yes", twenties | "Yes", 50 and over |
|---|---|---|
| Everyone added up | 30% | 42% |
| Primary education only | 43% | 42% |
| Secondary only | 26% | 42% |
| Post-secondary only | 25% | 35% |

Among people with primary education, the slope is gone. The reason sits in the dropped axis. In this survey 25% of people in their twenties had primary education only, against 66% of those 50 and over, and that group leaned about 40% "Yes" at every age. Their weight in the older groups made part of the overall slope. Only part: the slope survives in the other two education groups.

One pattern was stubborn. "No" rises with education, 26% → 38% → 51%. Cut by sex, by age or by region, all 10 groups large enough to count kept the same order. In 1,000 control runs with votes shuffled among people, all 10 never lined up once.

- I picked both questions after looking at the tables. These are not predictions that came true.
- Groups with fewer than 30 people at any education level were not counted.
- None of this says education changed anyone's mind. The two line up, and that is all the data show.
- The survey dates from April and May, not from the vote in October, which "No" won with about 56%.

## Where do you stop?

Side by side, the three figures do the same thing: place tuples of integers, choose some axes, and add up or cut the rest. Turning rings into a funnel, pulling two mixed galaxies apart, making an age slope vanish: each time, only the stopping place moved.

Every two-dimensional chart has dropped an axis somewhere. So when a chart shows you a slope, it is worth asking what was dropped.

Rotate it, and you can see a little of it.

---

Scripts and results are on GitHub (`five_dim_scripts.zip`; see README.md).

<!-- GitHub address goes here -->

The calculations inside the figures use integers. Percentages, initial speeds and screen placement are observer-side decimals. Figure 1 is a model in which one mark stands for a Planck length or a Planck time; it does not show real bodies at real size. Figure 2 draws 1 kpc and 8 km/s at the same length, and the percentages depend on that choice. The galaxy run comes from chapter 39 of *Nature Knows Only Addition 08 ― The Shape of the Universe*, and the GPS figures were checked in chapter 9 of the same book.

Poll data: `Chile` in the R package carData (FLACSO/Chile, April–May 1988, 2,700 respondents; used in J. Fox's regression textbook). https://search.r-project.org/CRAN/refmans/carData/html/Chile.html
179 people with no answer for education, age or vote were left out, and no weights were applied. Plebiscite result: https://en.wikipedia.org/wiki/1988_Chilean_presidential_referendum
