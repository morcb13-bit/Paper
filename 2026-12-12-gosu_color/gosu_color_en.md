---
title: "What Is Color? Drawing Gosu Blue and Gold, Silver, Copper by Addition"
published: false
tags: b13, chemistry, color, javascript
---

Gosu, the pigment used to paint blue-and-white porcelain, is a dull brownish gray while it sits on the brush. After firing in the kiln, the same line turns a vivid indigo blue. The element is still cobalt. The only thing that changed is how the cobalt is arranged.

This article draws color as **a sum of bands of light**. Gosu before and after firing, gold, silver and copper, and cobalt in tetrahedral and octahedral surroundings are all laid out with the same addition. This time the figures and the colors themselves take the lead.

## 1. Color is a sum of 13 bands

Split white light into 13 bands from 395 to 755 nm, 30 nm apart. The eye takes in R, G and B from each band with a fixed weight. If an object returns $K_k$ out of 12 units of band k, the color you see is:

$$
(R,G,B) = \sum_{k=0}^{12} K_k \times (r_k, g_k, b_k)
$$

Multiplication can be written as repeated addition, so the color is decided by integer addition alone.

In existing terms, this is the integral of spectral reflectance $S(\lambda)$ times the color-matching functions

$$
R = \int S(\lambda)\,\bar r(\lambda)\,d\lambda
$$

cut into 13 addresses and turned into a sum.

The band weights $(r_k, g_k, b_k)$ are the **observer-side choice**: the color-matching functions rounded to integers 0 to 13 over 13 bands. They are balanced so that white (every band returned at 12) gives R=G=B=624.

## 2. Gold, silver and copper return different light

{% codepen https://codepen.io/XXXXX %}
<!-- CodePen: gosu_fig1_metals.html -->

A metal **reflects** light through the lattice of its metallic bonds. The three metals differ in how much of each band they return.

| Band (nm) | 395 | 425 | 455 | 485 | 515 | 545 | 575 | 605 | 635 | 665–755 |
|---|---|---|---|---|---|---|---|---|---|---|
| Silver | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 | 11 |
| Gold | 4 | 4 | 4 | 5 | 7 | 10 | 11 | 12 | 12 | 12 |
| Copper | 4 | 5 | 6 | 6 | 6 | 6 | 8 | 11 | 12 | 12 |

Adding these up gives the following colors.

| | Returned R / G / B |
|---|---|
| Silver | 572 / 572 / 572 |
| Gold | 575 / 464 / 253 |
| Copper | 522 / 376 / 288 |

Silver returns nearly every band equally, so it stays at R=G=B and shines white. Gold absorbs the short (blue) side and looks yellow. Copper's absorption reaches into the green, so it looks redder.

Chapter 11 of Book 6 in this series read this difference as a difference in each metal's solid structure (its lattice). Gosu shows the same thing from the side of **transmission** rather than reflection.

## 3. In the kiln, black turns indigo

{% codepen https://codepen.io/XXXXX %}
<!-- CodePen: gosu_fig2_firing.html -->

Before firing, gosu is mainly a crystalline powder of cobalt oxide (Co₃O₄). It absorbs almost every band (1 per band), so it looks black.

As the kiln heats up, Co₃O₄ turns into cobalt(II) oxide (CoO) at about 900 °C. Above 1,200 °C the glaze melts into glass. The cobalt then leaves the crystal and spreads through the glass one ion at a time, as Co²⁺.

Around each dispersed cobalt, **four** oxygens sit at the corners of a regular tetrahedron. This is called **tetrahedral coordination**. Cobalt in this shape absorbs only the yellow-to-red bands and lets blue through.

| Band (nm) | 395 | 425 | 455 | 485 | 515 | 545 | 575 | 605 | 635 | 665 | 695 | 725 | 755 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Gosu (tetrahedral) | 9 | 11 | 12 | 10 | 6 | 2 | 1 | 1 | 2 | 6 | 9 | 11 | 12 |

Light passes through the glass, comes back off the white porcelain body underneath, and passes through the glass again on its way to the eye. The summed color is R / G / B = 182 / 211 / 508. Indigo looks so clear on white porcelain because the white body acts as the mirror that sends the light back.

## 4. Four neighbors make blue, six make pink

{% codepen https://codepen.io/XXXXX %}
<!-- CodePen: gosu_fig3_tetra_octa.html -->

The same Co²⁺ surrounded by **six** oxygens (or waters) sits at the center of a regular octahedron. This is **octahedral coordination**. Cobalt in water takes this shape and looks pale pink.

| Band (nm) | 395 | 425 | 455 | 485 | 515 | 545 | 575 | 605–755 |
|---|---|---|---|---|---|---|---|---|
| Cobalt (octahedral) | 12 | 11 | 9 | 7 | 4 | 5 | 9 | 12 |

The summed color is R / G / B = 567 / 370 / 443: a pink in which green is the smallest.

The difference between the tetrahedron and the octahedron can be checked with integer coordinates alone.

- Tetrahedron corners: (1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1)
- Octahedron corners: (±1,0,0), (0,±1,0), (0,0,±1)

Apply **inversion**, which flips every sign. The octahedron lands on itself. The tetrahedron does not: it becomes the opposite tetrahedron. Together with the original, its 8 points are the corners of a cube, and the pair of tetrahedra is the **stellated octahedron**.

Chemistry textbooks explain that d-d transitions are strong inside a shape that does not land on itself under inversion (one with no center of symmetry) and weak inside one that does (the Laporte rule). That is why a small amount of tetrahedral gosu gives a deep indigo, while octahedral cobalt stays a pale pink.

The tetrahedron and the stellated octahedron, which this series has used to build the shapes of things, appear here as the shapes that decide how strong a color is.

## 5. Gold and gosu swap the light they absorb

{% codepen https://codepen.io/XXXXX %}
<!-- CodePen: gosu_fig4_complement.html -->

The absorbed light can be turned into a color with the same addition as the returned light. The amount absorbed in each band is 12 − K.

| | Returned R / G / B | Absorbed R / G / B |
|---|---|---|
| Gold | 575 / 464 / 253 | 49 / 160 / 371 |
| Gosu (tetrahedral) | 182 / 211 / 508 | 442 / 413 / 116 |

The light gold absorbs has the largest B: it is blue. The light gosu absorbs has the smallest B: it is yellow-orange. Gold absorbs blue and returns yellow; gosu absorbs yellow-orange and returns blue. The roles of the absorbed bands and the returned bands are exactly swapped.

For both, returned plus absorbed adds back to white (624 / 624 / 624). Color is not what was subtracted from white. It is **how the remaining bands add up**.

## 6. Tests run on the B13 side

The criteria were fixed before running, and each is written so that it returns NG if the inequality goes the wrong way. The script is `gosu_color.py`, and the results are in `gosu_color_result.json`.

| ID | Criterion | Result |
|---|---|---|
| T0 | Negative control: white (12 per band) and silver (11 per band) give R=G=B | OK |
| T1 | Unfired gosu: largest component ×10 ≤ white (black) | OK (52×10 = 520 ≤ 624) |
| T2 | Gold: R ≥ G > B | OK |
| T3 | Copper: R > G > B, and R−G larger than gold's | OK (146 > 111) |
| T4 | Gosu (tetrahedral): B is largest | OK |
| T5 | Cobalt (octahedral): G is smallest | OK |
| T6 | Light absorbed by gold has largest B; light absorbed by gosu has smallest B | OK |
| T7 | Tetrahedron does not land on itself under inversion, and with its inverse fills the 8 cube corners; octahedron lands on itself | OK |
| NG check | Gold with its bands reversed fails T2 | Failed (NG can be returned) |

Attribution is split as follows.

- **Inputs (held as knowledge, not derived on the B13 side)**
  - The amount each band returns (reflectance and absorption spectra rounded to 12 steps)
  - The eye's weights (color-matching functions, rounded)
  - The temperature landmarks of 900 °C and 1,200 °C
  - The Laporte rule
- **Run on the B13 side**
  - Color synthesis by integer addition over 13 bands (T0–T6)
  - Shape test by inverting integer coordinates (T7)

What these tests support is twofold. Cutting the textbook absorption and reflection bands into 13 addresses and adding them reproduces the colors we see. And the difference between a tetrahedron and an octahedron can be decided just by flipping signs. The positions of the absorption bands themselves were not derived from B13.

## Summary

When gosu turns from black to indigo, the element cobalt does not change.

- As a crystalline powder, it absorbs every band and looks black.
- Surrounded by four oxygens in a tetrahedron inside glass, it absorbs only yellow to red and becomes indigo.
- Surrounded by six in an octahedron, it becomes pale pink.

Just as gold, silver and copper return different colors because of their different lattices, what decides color is how the atoms are arranged: the shape. And color itself can be drawn with integer addition alone, as the sum of the remaining bands of light over 13 addresses.
