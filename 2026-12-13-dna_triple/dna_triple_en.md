---
title: "A Triple-Helix Staircase That Closes in 4D: Tetrahedral Rings and the Major and Minor Grooves of DNA"
published: false
tags: dna, geometry, polytope, b13
---

## Introduction

Joining regular tetrahedra face to face, one after another, produces a triple-helix staircase made of three strands. This shape is called the Boerdijk–Coxeter helix.

DNA is a double helix. In this article we look at DNA as "a triple helix with one of its three seats left empty," and check, using only integer addition, whether this view conflicts with the shape of DNA described in textbooks. It continues the line of reading DNA as the shadow of a four-dimensional shape.

## 1. The tetrahedral helix does not close in 3D

In the Boerdijk–Coxeter helix, each new vertex turns about 131.8° around the axis. This angle is not 360° divided by an integer, so however many tetrahedra are joined, the helix never returns to its starting direction: in 3D it does not close.

@[codepen](XXXXX)
<!-- CodePen: dna_fig1_flat.html -->

## 2. In the 4D 600-cell it closes after 30

The 600-cell is the regular four-dimensional polytope made of 600 tetrahedra, with 120 vertices. All vertex coordinates can be written as pairs in Z[φ] ($a + b\varphi$ with integers $a, b$).

We join tetrahedra face to face inside it: the next vertex is the other tetrahedron's vertex across the face just reached. Starting from any tetrahedron in any order, we obtained [computed]:

| Item | Result |
|---|---|
| Length at which the helix first returns | 30 (from every start) |
| Cut at 29 or 31 | does not close |
| The three strands | each is a great decagon of 10 vertices |
| Number of rings | 240 |
| Rings covering the 600 tetrahedra without overlap | 20 |
| Great decagons used as strands | 72 (all of them) |
| Rings sharing one great decagon | 10 each |

A strand is a great decagon when neighbouring vertices satisfy the relation below. Multiplying by φ is addition only: $(a + b\varphi)\varphi = b + (a+b)\varphi$.

$$v_{k-1} + v_{k+1} = \varphi\, v_k$$

The helix that never closes in 3D becomes a ring after exactly 30 tetrahedra in 4D.

@[codepen](XXXXX)
<!-- CodePen: dna_fig2_ring4d.html -->

## 3. Fill two of three seats and the grooves are 1:2

The three seats of the triple helix are evenly spaced at every height. Counting vertices along the helix, the seats cycle "strand 0, strand 1, strand 2, strand 0, …".

Filling only two and counting steps between seats [computed]:

| Case | Steps between seats |
|---|---|
| Two strands in three seats | 1 : 2 |
| Control: two in two seats | 1 : 1 |
| Control: three in three seats | 1 : 1 : 1 |

In textbook B-DNA the grooves between the two backbones are unequal: about 12 Å (minor) and 22 Å (major). |22 − 2×12| = 2 is smaller than |22 − 12| = 10, so the three-seat model (1:2) is closer to the textbook values than an evenly spaced two-strand model (1:1).

@[codepen](XXXXX)
<!-- CodePen: dna_fig3_grooves.html -->

## 4. The empty seat and the major groove

In the three-seat model, the empty third seat sits in the middle of the major groove. Textbooks say:

- In triplex DNA (such as H-DNA), a third strand enters the major groove and forms Hoogsteen base pairs.
- Transcription factors and other proteins read the base sequence mainly from the major groove.

## 5. What was checked

| Input (given as knowledge) | Computed (run on the B13 side) |
|---|---|
| Vertex coordinates of the 600-cell | The helix closes at 30, not at 29 or 31 |
| B-DNA grooves: minor ≈ 12 Å, major ≈ 22 Å | All three strands are great decagons |
| Triplex DNA; reading in the major groove | 20 rings cover the 600 tetrahedra |
| | Groove ratio 1:2 for two strands in three seats |

**What can be said**

- The tetrahedral triple helix does not close in 3D and closes after exactly 30 tetrahedra in the 600-cell.
- All three of its strands are great decagons.
- Viewing DNA as a triple helix with one empty seat does not conflict with the textbook ratio of the grooves; the empty seat falls where textbooks place a third strand or a reading protein.

**What cannot be said**

- The 1:2 ratio follows once three seats are assumed; it is not derived from B13.
- We do not claim that the DNA molecule actually has the shape of a 600-cell ring.

## Closing

The staircase of face-joined tetrahedra never closes in 3D, and closes into a ring of 30 inside the 4D 600-cell. Seen as this triple helix with one strand missing, DNA lines up without contradiction with the 1:2 groove ratio and with a third strand entering the major groove.

The script (dna_triple_helix.py) and its output (dna_triple_helix_result.json) are in the ZIP (dna_triple_scripts.zip).
