## Add One CO₂ and You Get a Plastic ― The N That Comes for a Carbon Vertex, and a Two-Point Salt Bridge

Companion code for the article (Japanese on Zenn, English on DEV), written in response to the RIKEN / University of Tokyo press release of 2026-12-18 on supramolecular plastics made from CO₂.
https://www.riken.jp/press/2026/20261218_1/index.html

One Sierpinski gasket per atom (gasket level = period: H 1; C, N, O 2; Ca 4), the same rules as *Nature Knows Only Addition 07 ― The Shape of Life ―*. Judgments use integers, addition and comparison only.

| Test | Script | Result |
|---|---|---|
| K1 bookkeeping | co2_bridge.py | formation and recovery (with Ca(OH)₂) balance; removing CO₂ or Ca(OH)₂ breaks the balance |
| K2a placement | co2_bridge.py | CO₂ 3, carbamate 72, guanidinium 216 placements; the CO₂ carbon goes from 2+2 to 2+1+1 vertices |
| K2b salt bridge | co2_bridge.py | 3,888 two-point placements, 0 three-point; always edge-N → vertex-O and vertex-N → edge-O; methylammonium gives 0 |
| K3 impact hardening | impact_automaton.py | 2-point bridge: impact : slow = 3 : 2; 1-point bridge and covalent: 1 : 1 |
| K4 CO₂ opens and closes | co2_cycle.py | carbon never moves, always 4 vertices; one free vertex moves from N (1→0) to O (2→3); recovery puts O in the N's exact seat |
| K5 Ca as a level-4 gasket | ca_place.py | 84 placements with one point on each of the two O⁻ (60 more with C=O O + O⁻) |

Files
- `harness.md` ― criteria written before running (Japanese)
- `co2_bridge.py` → `co2_bridge_out.txt`, `co2_bridge_counts.json`, `co2_bridge_fig.json`
- `impact_automaton.py` → `impact_automaton_out.txt`
- `co2_cycle.py` → `co2_cycle_out.txt`, `co2_cycle.json`
- `ca_place.py` → `ca_place_out.txt`, `ca_place.json`
- `build_figs.py` → `co2_fig1_bridge.html`, `co2_fig2_impact.html`
- `build_fig3.py` → `co2_fig3_cycle.html` (moving figures, one figure per file)

Run with standard Python 3, in this order: `python3 co2_bridge.py` (about 1 minute), `python3 impact_automaton.py`, `python3 co2_cycle.py`, `python3 ca_place.py`, `python3 build_figs.py`, `python3 build_fig3.py`.

---

## CO₂ を一つ足すとプラスチックになる ― 炭素の頂点を一つ取りに来る N と、二点の塩橋 ―

理研・東大の発表（2026-12-18、CO₂ から超分子プラスチック）を受けた記事のコードです。原子一つにギャスケット一つ（07巻『生命の形』と同じ決めごと、段の数＝周期の数、Ca は 4 段）、判定は整数と足し算・比較だけです。基準は走らせる前に `harness.md` に書きました。

© 2026 MORC.B13　コードは MIT ライセンス
