---
title: "Addition Schemes Only at the Border — Counting a+b=c on 13^k Addresses"
published: false
tags: math, numbertheory, abc, b13
---

## Introduction

On December 7, 2026, Anthropic mathematician Levent Alpöge posted on X that he and an anonymous colleague, working heavily with Claude, had obtained the abc conjecture over number fields along with several other results. What is public so far are the theorem statements written in Lean; the proofs are still placeholders (`sorry`). Until the proofs appear, no one outside can check them.

This article does not follow that proof. The abc conjecture is a question written with a single addition, a+b=c. From the standpoint of *Nature Knows Only Addition*, we count a+b=c using addition and integer comparison only, and see what shows up. It is neither a proof nor a disproof — only counts over a finite range.

## Writing the abc conjecture in B13 terms

Let a, b, c be coprime positive integers with a+b=c.

Split a number n into its **visited addresses** and its **stacked part**:

- Visited addresses rad(n): the product of the distinct primes dividing n (how many times each divides is discarded)
- Stacked part s(n): the rest, so n = rad(n)·s(n)

For example, 9 = 3·3 has visited address 3 and stacked part 3.

Since a, b, c are coprime, their addresses do not overlap. The condition c > rad(abc) then becomes a single integer comparison:

$$
c > \mathrm{rad}(a)\,\mathrm{rad}(b)\,\mathrm{rad}(c)
\iff
s(c) > \mathrm{rad}(a)\,\mathrm{rad}(b)
$$

When **the stacked part of c exceeds the product of the addresses visited by a and b**, we call the triple an exceptional triple.

The smallest exceptional triple is 1+8=9: s(9)=3, rad(1)·rad(8)=2, and 3>2.

In the language of existing mathematics (an observer-side summary), the abc conjecture says:

> For every ε>0, there are only finitely many coprime a+b=c with c > rad(abc)^{1+ε}.

With ε=0 (no margin) there are infinitely many exceptional triples; demand any margin at all and only finitely many remain. In this article the margin is written with **integer powers**.

| Margin exponent | Test |
|---|---|
| 1 | c > rad |
| 1.05 | c²⁰ > rad²¹ |
| 1.1 | c¹⁰ > rad¹¹ |
| 1.2 | c⁵ > rad⁶ |
| 1.25 | c⁴ > rad⁵ |
| 1.3 | c¹⁰ > rad¹³ |
| 1.5 | c² > rad³ |
| 2 | c > rad² |

Every test is an integer comparison; no logarithms or decimals are used.

## Range

We count **all** coprime a+b=c (a<b) with c ≤ 13^k (k=1–4, 13⁴=28561). Up to 13⁴ there are 123,982,615 triples.

As a check on the counting, there are 31 exceptional triples (c>rad) with c<1000 and 120 with c<10⁴, both matching the table published by ABC@Home.

## Test 1: Are exceptional triples biased toward 2 and 3?

In a coprime a+b=c, exactly one of a, b, c is even. Since 2 is visited by every triple, it cannot be compared.

3 is visited by roughly 3 out of 4 triples overall. We compared the number of exceptional triples visiting 3 against 1000 control draws of the same size taken at random from all triples.

| Range | Exceptional | Visiting 3 | Control range (1000 draws) |
|---|---|---|---|
| 13³ | 49 | 44 | 27–47 |
| 13⁴ | 225 | 206 | 149–185 |

Counting up to 13⁴, exceptional triples lean toward address 3 beyond the control range.

On the other hand, counting exceptional triples by c mod 13 (the lowest base-13 address), all 13 addresses stay inside the control range. No bias in where c lands on the lowest address is visible.

The only exceptional triple whose rad is made of 2 and 3 alone, up to 13⁴, is 1+8=9.

## Test 2: Raising the margin — addition versus swapping

### Criteria (fixed before running)

- What is counted: the number of exceptional triples for each of the 8 exponents above.
- Control: keep a and b, and replace only c with **a value of c that actually occurs**, drawn within the same address band (13^{k-1} < c ≤ 13^k), redrawing until it is coprime to a and b. The size distribution of c is the same as for addition; the only difference is whether it was obtained by adding.
- The control is drawn 3 times; its min–max is the range.
- Verdict: if the addition count exceeds the control maximum, "above"; if below the minimum, "below"; otherwise "inside".

### Results

Cumulative up to c ≤ 13⁴.

| Exponent | Test | a+b=c | Swap range | Verdict |
|---|---|---|---|---|
| 1 | c > rad | 225 | 173–197 | above |
| 1.05 | c²⁰ > rad²¹ | 140 | 110–119 | above |
| 1.1 | c¹⁰ > rad¹¹ | 91 | 72–83 | above |
| 1.2 | c⁵ > rad⁶ | 35 | 31–35 | inside |
| 1.25 | c⁴ > rad⁵ | 20 | 17–23 | inside |
| 1.3 | c¹⁰ > rad¹³ | 8 | 8–16 | inside |
| 1.5 | c² > rad³ | 1 | 2–5 | below |
| 2 | c > rad² | 0 | 0–1 | inside |

The single triple counted at exponent 1.5 is 1+4374=4375, i.e. 1 + 2·3⁷ = 5⁴·7.

{% codepen https://codepen.io/editor/morcb13-bit/pen/01a258e3-8d2c-7e4b-8ce5-038fe4b9b77d %}
<!-- CodePen: abc_exponent_sweep_en.html (Raising the margin — exceptions of a+b=c versus the swap control) -->

Press play and the address rises one band at a time from 13¹ to 13⁴. Red is addition; the grey band is the swap control.

### Reading

At the border with no margin (exponents 1–1.1), addition produces clearly more exceptional triples than swapping. Addition has a mechanism that lines up the stacked part of c.

One example of that mechanism (observer-side summary, known fact): subtracting 1 from a power of 3 stacks up 2s, so 1 + (9ⁿ − 1) = 9ⁿ gives exceptional triples without end. 1+80=81 in our list is one of them.

As the margin rises, the red line moves from above the band into it, and at exponent 1.5 falls below it. The mechanism of addition works only at the border and fades as soon as a little margin is demanded.

Translated back into the language of existing mathematics, this makes the shape of the abc conjecture — infinite at ε=0, finite for ε>0 — visible, up to 13⁴, as the difference between adding and swapping.

## What can and cannot be said

What can be said (counted up to 13⁴)

- Exceptional triples lean toward address 3.
- No bias is visible in where c lands on the lowest base-13 address.
- At the border with no margin, addition creates more exceptional triples than a size-matched swap. When a margin is demanded, the difference disappears, and at exponent 1.5 it reverses.

What cannot be said

- Whether the abc conjecture is true. The count covers only a finite range up to 13⁴, and only the exponent part. The constant attached to the conjecture cannot be handled by finite counting.
- The verdicts at exponents 1.2–1.3 are weak, since the control was drawn only 3 times.
- At which exponent the mechanism of addition vanishes as the address rises further cannot be decided in this range.

## Closing

The abc conjecture is a question written with one addition. Counting it, addition schemes to line up the stacked part of c only at the border; once a margin is demanded, that scheme becomes indistinguishable from swapping. We cannot prove it, but using addition alone we came close to the point where "finite for 1+ε" looks like the only way things could be.

When the proof by Alpöge and Claude is released, we intend to read, from the B13 side, how it handles the relation between addition and prime factors.

## Code

- `abc_scan.py`: counts all exceptional triples with c ≤ 13^k and compares the bias toward 3 and the lowest base-13 address against controls (Test 1)
- `abc_sweep.py`: counts for each of the 8 exponents and compares against the swap control (Test 2)
- `exc_13_3.json` / `exc_13_4.json`: lists of exceptional triples (a, b, c, rad)
- `sweep_seed13.json` / `sweep_seed26.json` / `sweep_seed39.json`: counts from Test 2
