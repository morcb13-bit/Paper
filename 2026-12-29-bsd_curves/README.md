## Elliptic Curves and the BSD Conjecture: Same Stride, Added or Subtracted

Companion code for the article (Japanese on Zenn, English on DEV). Three curves d·Y² = 4x³+4x²−8x+1 with d = 1, −1, −2 (ranks 2, 1, 0; known values) are shown in two places: as points added on the curves, and as landings on prime boards. This is a visualization with integer arithmetic. It is not a proof or a claim.

| Test | Script | Result |
|---|---|---|
| C1 excluded board | bsd_curve_check.py | discriminant 6224 = 2⁴·389; among odd primes up to 5987 only 389 has a double root (x = 299) |
| C2 sign rule mod 8 | bsd_curve_check.py | 0 mismatches for p < 1000 |
| C3 adding points | bsd_curve_check.py | up to 4 steps: 80, 8 points, all distinct and on the curves; control (Y shifted by 1): 0 on the curve |
| C4 search | bsd_curve_check.py | denominators ≤ 149, numerators ≤ 600: 23, 1, 0 values of x; all are reached from the starting points |
| L1 order at every stage | bsd_order_check.js | 781 boards: holds at 775, fails at p = 3, 5, 7, 11, 13, 17; control without scaling fails 285 times |
| L2 other scales | bsd_order_check.js | laps of 13, 3120 and exact fractions: the same 6 failures |
| L3 with 389 | bsd_order_check.js 389 | 782 boards: the same 6 failures; control 287 |

Files
- `bsd_curve_check.py` → `bsd_curve_check_out.txt`
- `bsd_order_check.js` → `bsd_781_boards.csv`, `bsd_order_check_out.txt`
- `bsd_curve_points.html`, `bsd_three_ledgers.html` (moving figures, Japanese), `*_en.html` (English); one figure per file

Columns of `bsd_781_boards.csv`: board number, prime p, landings for d = 1, −1, −2, differences from p, running sums (one lap = 527280 ticks, cut toward zero), and 1 if the order 2 > 1 > 0 holds at that stage.

Run: `python3 bsd_curve_check.py` (a few seconds), `node bsd_order_check.js`, `node bsd_order_check.js 389`. No extra packages.

---

## 楕円曲線とBSD予想 ― 同じ歩幅を、足すか引くか

記事のコードです。右辺が同じ三本の曲線を、曲線の上の点の足し算と、素数の盤への着地の二か所で見ます。計算は整数と分数だけで行います。証明でも主張でもありません。`bsd_781_boards.csv` には、全 781 枚の着地の数、差、累積、順序の判定が入っています。

© 2026 MORC.B13　コードは MIT ライセンス
