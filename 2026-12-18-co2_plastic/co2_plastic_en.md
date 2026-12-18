---
title: "Add One CO₂ and You Get a Plastic ― The N That Comes for a Carbon Vertex, and a Two-Point Salt Bridge ―"
published: true
tags: chemistry, co2, polymer, automaton
---

On December 18, 2026, a research group from RIKEN and the University of Tokyo announced that they had rapidly synthesized a "supramolecular plastic" from carbon dioxide (CO₂) at room temperature and pressure (published in Science).

https://www.riken.jp/press/2026/20261218_1/index.html

According to the release, the recipe is simply to mix a polyvalent amine with a polyvalent guanidine and bubble CO₂ through it. No catalyst is used. CO₂ becomes part of the linkage: carbamate and guanidinium groups form salt bridges. Aggregates grow within about 2 seconds of contact with CO₂, and under a sudden impact the storage modulus is about 122 times higher than under slow loading. Treating the material with aqueous calcium hydroxide pulls the CO₂ out as calcium carbonate, so the monomers can be recovered and the plastic made again (everything so far is from the release).

Mix, add one CO₂, and things connect; hand the CO₂ to calcium, and they come apart. It is a cycle made of an addition and an addition in reverse. In this article I draw that cycle with the same rules as Volume 07, *The Shape of Life* (one Sierpinski gasket per atom). On the B13 side I checked:

- atom bookkeeping (when the link forms, and when it comes apart)
- why one of the two strong C=O double bonds of CO₂ becomes single
- whether the salt bridge can be placed by gasket contacts, and how many points hold it
- whether that number of points produces impact hardening in an automaton
- how CO₂ is taken back out as calcium carbonate

I am not a chemist, and I am not claiming any new discovery. This is "what it looks like through the discrete eyes of B13."

## 1. Model molecules

The real materials are polyvalent (many arms), but here I use a one-arm model. Structural formulas are borrowed from the textbook.

| Role | Model molecule | Formula |
|---|---|---|
| Amine | methylamine CH₃–NH₂ | CH₅N |
| Guanidine | methylguanidine CH₃–NH–C(=NH)–NH₂ | C₂H₇N₃ |
| Anion formed | carbamate CH₃–NH–C(=O)–O⁻ | C₂H₄NO₂⁻ |
| Cation formed | guanidinium CH₃–NH–C(=NH₂⁺)–NH₂ | C₂H₈N₃⁺ |
| Partner for recovery | calcium hydroxide Ca(OH)₂ | CaH₂O₂ |

The carbon of CO₂ attaches to the amine N to make a carbamate, and the released H⁺ moves to the guanidine to make guanidinium. Both ions are really resonance hybrids with electrons spread over three arms, but here each is placed in one Lewis form (one C=O, one C=N).

## 2. Bookkeeping

Atoms and charge, counted with addition only:

| | C | H | N | O | Ca | Charge |
|---|---|---|---|---|---|---|
| CH₃NH₂ + CO₂ + C₂H₇N₃ | 4 | 12 | 4 | 2 | 0 | 0 |
| carbamate⁻ + guanidinium⁺ | 4 | 12 | 4 | 2 | 0 | 0 |

Both sides match. Remove CO₂ and you are short 1 C and 2 O, so they no longer match.

The reverse works the same way:

$$
\text{carbamate}^- + \text{guanidinium}^+ + \text{Ca(OH)}_2 \longrightarrow \text{CaCO}_3 + \text{CH}_3\text{NH}_2 + \text{C}_2\text{H}_7\text{N}_3 + \text{H}_2\text{O}
$$

Both sides have C 4, H 14, N 4, O 4, Ca 1. Remove Ca(OH)₂ and they no longer match.

The one carbon and two oxygens added as CO₂ move unchanged into CaCO₃ when the link is undone. The amine and the guanidine return to their original forms.

## 3. Placement rules

The rules are the same as in Volume 07.

| Atom | Gasket level | Edge of the enclosing cube |
|---|---|---|
| Hydrogen H (period 1) | 1 | 6 |
| Carbon C, nitrogen N, oxygen O (period 2) | 2 | 12 |
| Phosphorus P (period 3) | 3 | 24 |
| Calcium Ca (period 4) | 4 | 48 |

In Volume 07 the gasket level equals the period. With this ladder, the smallest tetrahedron is the same size for every atom (cube edge 3). Calcium, which appears for the first time in this article, is in period 4, so it gets level 4.

| Bond | How the gaskets touch |
|---|---|
| Single | share one vertex (reflect through that vertex) |
| Double | share one edge (reflect through the edge midpoint) |
| H | take the partner's small corner tetrahedron and reflect it through that vertex |
| Not bonded | share no vertex, interiors do not overlap (two atoms bonded to the same atom may share) |

Hydrogen bonds follow Volume 07, Chapter 3:

> The donor N carries an H; an outer vertex of that H coincides with a free vertex of the acceptor.

A salt bridge is a charged hydrogen bond, and no new rule was added for it. The ionic bond between Ca²⁺ and O⁻ is likewise drawn as a "point": a gasket vertex of Ca coinciding with a free vertex of O. Charge does not appear anywhere in the rules.

## 4. The N comes for one carbon vertex

The C=O double bonds of CO₂ are strong and do not normally open easily. Yet here one of them becomes single at room temperature, without a catalyst. Why?

### The carbon has only four vertices

The carbon of CO₂ shares one edge with each O. Two edges use up all four vertices of its tetrahedron. No vertex is free.

| | How it shares | Vertices used |
|---|---|---|
| C of CO₂ | edge (O) + edge (O) | 2 + 2 = 4 |
| C of carbamate | edge (C=O) + vertex (O⁻) + vertex (N) | 2 + 1 + 1 = 4 |

Now the amine N comes to take one of the carbon's vertices. The carbon has only four, so one seat must be vacated, and only an O edge can give one up. The O on the side the N approaches reduces its edge (2 vertices) to a single vertex. 2 + 2 is rearranged into 2 + 1 + 1, and the N sits on the freed vertex.

If the N were seated while the O stayed on its edge, the arms sitting on the carbon's vertices would total 2 + 2 + 1 = 5, more than the 4 vertices. The placement rules alone (atoms bonded to the same atom may share a vertex) do not reject this; the vertex count does.

### A free vertex moves from N to O

From the placed coordinates I counted the vertices not shared by any bond (free vertices):

| | Before | After |
|---|---|---|
| Amine N | 1 | 0 |
| O on the side the N approaches | 2 | 3 |
| The other O | 2 | 2 |
| Carbon | 0 | 0 |

The N loses one free vertex and the O gains one. One free vertex has moved from the N, through the carbon, to the O. The N with one fewer free vertex is +, the O with one more is −.

In textbook terms this is the step where the lone pair of the amine N attacks the CO₂ carbon (nucleophilic addition) and the C=O π electrons move onto the O, making O⁻. The free-vertex count matches the way electron flow is counted with curved arrows. When one H of the N moves to the guanidine, the N goes back to one free vertex (the + leaves the N and the guanidine becomes +).

What the rules do not contain is why the N goes for the carbon in the first place (electron polarization, energy). The rules can say only this: if the N sits down, an O edge has to become a vertex.

**Figure 3: CO₂ opens and closes again ― re-seating the four vertices of the carbon ―** (co2_fig3_cycle.html)

![Figure 3](co2_fig3_cycle.gif)

CodePen (moving figure, code): URL of co2_fig3_cycle.html

In Figure 3 the tetrahedron of the CO₂ carbon never moves from start to finish. All that changes is who sits on its four vertices. Every stage satisfies the rules (0 overlaps, 0 vertex shares outside the rules). The last stage (taking the CO₂ back out) is explained in Section 7.

## 5. A salt bridge held at two points

First I counted the valid placements of each ion on its own (central atom fixed to one cell; swapping H atoms on the same atom counts once).

| Molecule | Atoms | Placements |
|---|---|---|
| CO₂ | 3 | 3 |
| Carbamate | 9 | 72 |
| Guanidinium | 13 | 216 |

None violated the rules.

Next I moved the guanidinium by the 24 rotations of the cubic lattice and integer translations, looking for placements with salt-bridge points to the carbamate. A point is where an outer vertex of a guanidinium N–H hydrogen coincides with a free vertex of a carbamate O. Placements where the two molecules share any other vertex, or overlap, are excluded.

**Figure 1: The two-point salt bridge made by CO₂** (co2_fig1_bridge.html)

![Figure 1](co2_fig1_bridge.gif)

CodePen (moving figure, code): URL of co2_fig1_bridge.html

| | Placements |
|---|---|
| Held at 2 points | 3,888 |
| Held at 3 points | 0 |

Every 2-point placement has "one H from each of two different N atoms, landing on each of the two O atoms." Only two donor–acceptor patterns occur:

| O hit by the H of the double-bonded N (=NH₂⁺) | O hit by the H of a single-bonded N | Placements |
|---|---|---|
| O⁻ (single-bonded O) | O of C=O (H from NH₂) | 2,592 |
| O⁻ (single-bonded O) | O of C=O (H from the NH carrying CH₃) | 1,296 |

The 2 : 1 ratio comes from NH₂ having two H atoms and NH having one.

The pairing is fixed:

- The H on the edge-bonded N lands on the vertex-bonded O.
- The H on a vertex-bonded N lands on the edge-bonded O.

Edges and vertices interlock crosswise. The opposite pairing (edge N → edge O) occurred 0 times.

In the Lewis forms, + sits on the edge-bonded N (=NH₂⁺) and − on the vertex-bonded O (O⁻). Although charge is not in the rules, the only surviving placements are those where the + N faces the − O. The O⁻ that received the freed vertex in Section 4 is exactly the partner of the + in the salt bridge.

Checks that the test can say NG:

- Shifting a found 2-point placement by half a lattice step (6 directions) leaves 0 placements with both points.
- Removing the H atoms from the guanidinium N atoms leaves no donor vertices, so no point can form.

Replacing guanidinium with methylammonium CH₃–NH₃⁺, whose H atoms all sit on a single N, gave 0 placements with 2 points. To reach both O atoms at once, the H atoms must be split between two different N atoms. Guanidinium is a Y with three N arms on one carbon; carbamate is a Y with two O and one N on one carbon. The two Ys interlock with two arms.

## 6. One step per point released ― hardening under impact

The salt bridge is held at 2 points. So I made just one assumption, "releasing one point takes one step," and built an integer automaton.

- 12 bridges connect two plates. The upper plate shifts by one every k steps (k = 1 is impact; larger k is slower).
- While a bridge still carries displacement, it releases one point per step. When its points reach 0 it re-grips on the spot: its displacement returns to 0 and its points are restored.
- At each step where the plate shifts, I record the sum of bridge displacements (force σ), and take the sum R of σ over 60 shifts as the stiffness. Every k gives exactly 60 records, so R values can be compared directly.

**Figure 2: One step per point ― hardening under impact ―** (co2_fig2_impact.html)

![Figure 2](co2_fig2_impact.gif)

CodePen (moving figure, code): URL of co2_fig2_impact.html

| Bridge | Impact (k = 1) | Every 2 steps | Every 3, 4, 6, 10 steps | Impact : slow |
|---|---|---|---|---|
| Covalent (never releases) | 21,960 | 21,960 | 21,960 | 1 : 1 |
| 1-point bridge | 720 | 720 | 720 | 1 : 1 |
| 2-point salt bridge | 1,080 | 720 | 720 | 3 : 2 |

- The covalent case does not depend on speed (a check that the tool is not broken).
- The 1-point bridge does not depend on speed either: even when pushed every step, it has already released and re-gripped by the next step.
- Only the 2-point salt bridge gets stiffer when pushed every step. It is pushed again while still releasing, so σ alternates between 12 and 24. Pushed every 2 steps or slower, it has always finished releasing, and σ stays at 12.

Stiffening happens only when the interval between pushes is shorter than the number of steps needed to release a bridge. The fact that the salt bridge is held at 2 points is itself the reason it is "stiffer when pushed fast."

In textbook terms this is the behavior of a Maxwell model, a spring (the bridge) in series with a dashpot (the time to release and re-grip). Here that time is not given by a formula; it is counted as the number of points (2) released one step at a time.

The real materials are polyvalent. If a monomer with m arms can move only after every arm has released its points, the release takes 2m steps. With the same automaton, impact versus slow (every 20 steps):

| Arms m | Release steps | Impact : slow |
|---|---|---|
| 1 | 2 | 3 : 2 |
| 2 | 4 | 5 : 2 |
| 3 | 6 | 7 : 2 |

Each extra arm adds 2 to the left-hand number.

## 7. An O takes the N's seat ― taking the CO₂ back out

The last stage of Figure 3 shows the CO₂ being removed with calcium hydroxide.

- The N leaves its seat on the carbon, and the O of a hydroxide ion takes the same seat. The carbon still uses 2 + 1 + 1 = 4 vertices. The tetrahedron the O occupies is exactly the one the N occupied before. Neither the carbon nor the two O atoms move; only the occupant changes from N to O. The result is a carbonate ion (one C=O and two O⁻).
- Then Ca²⁺ (a level-4 gasket) arrives.

Keeping the carbonate fixed, I moved the Ca through the same two orientations used by every other atom and integer translations, and counted placements with points. Only placements where the outer tetrahedron of Ca overlaps no carbonate atom and shares no vertex other than the points are counted.

| O atoms touched by Ca | Placements |
|---|---|
| one point on each of the two O⁻ (2 points) | 84 |
| one point on the C=O oxygen and one on an O⁻ (2 points) | 60 |
| 2 or more points on a single O | 577 |
| 1 point on a single O | 920 |

There are placements where Ca is held by one point on each of the two O⁻: the charge 2 of Ca²⁺ matches the 2 points. However, 2-point holds are not limited to the two O⁻; pairs of the C=O oxygen and an O⁻ also occur. One cannot go as far as "the charge is 2, so the 2 points must be on the two O⁻."

Shifting a found placement by half the smallest tetrahedron (3) leaves 0 placements with both points. With a level-3 Ca (the size of P), only 2 placements put 2 points on the two O⁻.

When the link forms, the N comes for a carbon vertex and an O edge opens. When the CO₂ is taken out, an O replaces that same N in the same seat. The carbon of CO₂ never moves, and its vertex count never leaves 4.

## 8. What is not yet known

- Why the N goes for the carbon (electron polarization, energy) is not in the placement rules. The rules say only that if the N sits down, an O edge has to open.
- The factor of 122 does not appear. The ratio in the Section 6 automaton is (release steps + 1) : 2, so reaching 122 would need 243 release steps. Nothing in the present model determines such a number. Crowding in the network (whether a free partner is available for re-gripping) is not yet included.
- Carbamate and guanidinium were placed in a single Lewis form. How to place the resonance-delocalized forms by edge sharing is not decided.
- Placement uses a one-arm model. A network of many-armed monomers was not placed.
- The level of calcium (4) was set from Volume 07's "level = period." The arrangement inside a CaCO₃ crystal was not examined.
- The ~2-second growth rate was not examined.
- In Figure 3, the motion between stages uses decimals for drawing; only the placement at each stage was checked against the rules.

## 9. Scripts

| Test | Script | What it checks |
|---|---|---|
| K1 | co2_bridge.py | bookkeeping for formation and recovery (C, H, N, O, Ca, charge); negative controls (remove CO₂, remove Ca(OH)₂) |
| K2a | co2_bridge.py | placements of CO₂, carbamate, guanidinium; vertices used by the central carbon |
| K2b | co2_bridge.py | number and pairing of salt-bridge points; negative controls (half-step shift, remove H); observation (methylammonium) |
| K3 | impact_automaton.py | push speed vs stiffness R; controls (covalent, 1-point bridge); observation (m arms) |
| K4 | co2_cycle.py | placement at each stage with the carbon fixed; carbon vertex count; free vertices of N, O, C; total arms when N is seated with O still on its edge |
| K5 | ca_place.py | points between a level-4 Ca and carbonate, and their pairing; negative control (half-step shift); observation (level-3 Ca) |
| Fig. 1, 2 | build_figs.py | writes the figures from co2_bridge_fig.json |
| Fig. 3 | build_fig3.py | writes the figure from co2_cycle.json and ca_place.json |

Standard Python only (co2_bridge.py takes about a minute). Judgments use integers, addition and comparison; decimals appear only for drawing. The criteria were written in harness.md before running.

## Closing

The carbon of CO₂ uses up its four vertices with two edges. When the amine N comes to take one, only an O edge can give up a seat. The O on the side the N approaches reduces its edge to a vertex, and 2 + 2 becomes 2 + 1 + 1. In that move one free vertex passes from the N to the O, making the N + and the O −. That is the textbook nucleophilic addition, counted exactly as the curved arrows count it.

The guanidinium Y then interlocks with the carbamate Y by two arms. The only way they interlock is edge-N onto vertex-O and vertex-N onto edge-O, so + and − face each other exactly. A cation with only one N cannot make these two points. A bridge held at two points takes two steps to release, and pushing faster than those two steps makes it stiffer. A 1-point bridge never stiffens, however it is pushed.

To take the CO₂ out, an O sits in the very seat the N had occupied, making a carbonate ion, and the level-4 calcium is held by two points on the two O⁻. The carbon of CO₂ never moves from start to finish, and its count of four vertices never changes. All that changes is who sits in its four seats. Through B13 eyes, both adding one CO₂ and taking it back out can be counted as re-seating. The factor of 122 does not yet appear in this article's model.
