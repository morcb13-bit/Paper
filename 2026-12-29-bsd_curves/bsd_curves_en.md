---
title: "Elliptic Curves and the BSD Conjecture: Same Stride, Added or Subtracted"
published: false
tags: math, numbertheory, visualization, javascript
---

In papers dated December 25, 2026, OpenAI claims a proof of the full Birch and Swinnerton-Dyer (BSD) conjecture (https://github.com/openai/math). As of December 28, outside verification was still under way.

This article does not check that proof. The BSD conjecture ties together two things: **points on a curve** and **landings on prime boards**. I turned both into moving figures, computed with integers. Nothing here is a proof or a claim.

I mark what was already known as [known], script output as [computed], and what I take from the figures as [read].

## Three curves

The starting curve appears as an example in one of the papers.

    y² + y = x³ + x² − 2x

Put Y = 2y + 1 and the right side depends on x alone.

    Y² = 4x³ + 4x² − 8x + 1

Now multiply the left side by d, and let d be 1, −1 and −2. That gives three curves.

    d·Y² = 4x³ + 4x² − 8x + 1

The right side is the same for all three. Only d differs, yet the number of independent steps (the rank) is 2, 1 and 0. [known]

## Adding points makes more points

Points on an elliptic curve can be added. Join two points with a line and it meets the curve in one more place. Flip that place over the x-axis and you have the sum. To add a point to itself, use the tangent. [known]

If you start from points whose x and Y are fractions, every sum is a fraction too.

**Figure 1: growing points by addition** (bsd_curve_points_en.html)
@[codepen](CodePen address goes here ← paste `bsd_curve_points_en.html`)

| Curve | Starting points | Points made with up to 4 steps |
|---|---|---|
| d = 1 | P(−1, 3) and Q(0, 1) | 80 |
| d = −1 | R(−13/4, 33/4) | 8 |
| d = −2 | none | 0 |

[computed]

80 is 9×9 − 1 and 8 is 9 − 1. P and Q each run from −4 to +4 steps, which is 9 choices, and so does R. The case where nothing is added is left out. No two combinations gave the same point.

The points of d = 1 grow in two directions and those of d = −1 in one. On d = −2 there is no point to start from. That is what 2, 1 and 0 independent steps mean.

I also looked from the other side, searching every fraction x with denominator up to 149 and numerator up to 600 in absolute value. For d = 1 there were 23 values of x, and combinations of P and Q reach all of them. For d = −1 there was only R, and for d = −2 there were none. [computed]

Look at where the curves live in Figure 1. The d = 1 curve sits only where the right side is positive, and the other two only where it is negative. They divide the same right side between them, so their places are swapped.

## Landing on prime boards

Next, put the same curves on a prime board. The board is p by p, we look only at remainders after dividing by p, and we mark each address where the equation holds. Those are the landings.

The number of landings scatters around p, so I keep only the difference from p.

| p | d = 1 | d = −1 | d = −2 |
|---|---|---|---|
| 3 | +2 | −2 | +2 |
| 5 | +3 | +3 | −3 |
| 7 | +5 | −5 | −5 |
| 11 | +4 | −4 | +4 |
| 13 | +3 | +3 | −3 |
| 17 | +6 | +6 | +6 |

[computed]

The size of the difference is always the same for all three. Only the sign changes, and the remainder of p after dividing by 8 decides it. [known]

| p mod 8 | d = −1 compared with d = 1 | d = −2 compared with d = 1 |
|---|---|---|
| 1 | same | same |
| 3 | opposite | same |
| 5 | same | opposite |
| 7 | opposite | opposite |

When two boards have opposite signs, columns with two dots and empty columns trade places. It is the same pattern as the swapped places in Figure 1. [read]

**Figure 2: same stride, added or subtracted** (bsd_three_ledgers_en.html)
@[codepen](CodePen address goes here ← paste `bsd_three_ledgers_en.html`)

## Choosing the scale

Now pile the differences up in the order of the primes. This needs one decision about how to pile them.

Larger boards have larger differences. Added as they are, the large boards drive everything. So I count every board as the same one lap. One lap is 527280 (3120×13²) ticks, and for each board I compute

    difference × 527280 ÷ p

cut it toward zero to an integer, and add it.

This scale is close to the idea the BSD conjecture started from. Birch and Swinnerton-Dyer multiplied the ratios of landings to p, prime by prime, and conjectured that the rank decides how fast the product grows. [known] Figure 2 adds the deviations of those ratios as integers instead of multiplying the ratios.

## Test: does the order hold?

In Figure 2 the three lines appear in the order 2, 1, 0 from the top. I tested this after every single board.

- **Pass**: at that stage, line 2 > line 1 > line 0 holds strictly. A tie fails.
- **Control**: the same differences piled up without dividing by p.

### Which boards are included

The test covers the odd primes from 3 to 5987 except 389, which makes 781 boards.

- **p = 2** is out because the substitution Y = 2y + 1 is not possible there.
- **p = 389** is out because of the discriminant. For the cubic on the right side it is 6224 = 2⁴×389, and on a board where it becomes 0 the cubic has a double root. [known] Among odd primes this happens only at 389, with the double root at x = 299. [computed] There the curve crosses itself and no longer meets the condition for an elliptic curve.

### Result

| | Every board as one lap | Added as they are (control) |
|---|---|---|
| Boards | 781 | 781 |
| Stages where the order holds | 775 | 496 |
| Stages where it fails | 6 | 285 |
| Last failure | p = 17 | p = 4691 |

[computed]

With every board as one lap, only the first 6 boards fail (p = 3, 5, 7, 11, 13, 17). Through all 775 stages from p = 19 to 5987 the order holds board after board, with no ties.

The number 527280 is not what matters. With laps of 13 or 3120 ticks, or with exact fractions and no cutting, the same 6 boards fail. What matters is **counting every board as the same one lap**.

With 389 included there are 782 boards, and the same 6 fail. The control then fails 287 times.

### Gaps between the lines

These are the narrowest gaps from p = 19 on.

| Gap | Minimum | In laps | At |
|---|---|---|---|
| 2 steps and 1 step | 1,306,546 | about 2.48 | p = 59 |
| 1 step and 0 steps | 67,094 | about 0.127 | p = 19 |

[computed]

These gaps were observed up to 5987. They do not guarantee that the order continues beyond that.

## What decides the order

Since the three curves differ only in sign, the gaps can be written with the differences of d = 1 alone. A gap stays put on boards where the signs agree and moves only where they are opposite.

- **Line 2 is above line 1** when the sum over primes that leave 3 after dividing by 4 is positive.
- **Line 1 is above line 0** when the sum over primes that leave 5 after dividing by 8 is larger than the sum over those that leave 3.

At all 781 stages, the gaps computed this way matched the actual gaps. [computed]

A question about three curves becomes a question about one curve, with its differences sorted by the remainders of the primes.

## What these figures cannot tell you

- The step counts 2, 1 and 0 are known values added as labels. I did not read them off the lines in Figure 2.
- Only 781 boards were examined. The BSD conjecture is about a limit over all primes.
- The full conjecture involves real quantities, the period and the heights. Neither appears in these figures.

## Closing

We looked at three curves with the same right side in two places.

On the curves, adding points gave two directions, one direction, and no starting point. On the prime boards, the stride was always the same for all three, and only adding or subtracting differed.

With every board counted as one lap, that adding and subtracting lined up as 2, 1, 0 at 775 stages, all but the first 6. Without that common lap, the order broke 285 times. The shape that appears in a sequence of integers depends on what you add, and also on the scale you add it in.

---

The scripts and the values for all 781 boards are in `bsd_curves_scripts.zip` (flat, no nested folders). The figures compute in integers and use decimals only to place things on screen.

- OpenAI papers: https://github.com/openai/math (the example curve is in "Synthetic arithmetic cohomology III")
- Verification status: https://en.wikipedia.org/wiki/Birch_and_Swinnerton-Dyer_conjecture (as of December 28, 2026)
