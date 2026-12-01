# Folding a triangle away — notes for MO 518334

**The question** (MathOverflow 518334, 1 Dec 2026). An equilateral triangle of area 1 is folded
along a line, all layers together; then again. The silhouette is everything still covered.
A construction (an axis, then the bisector of the 30° corner) leaves 2 − √3 ≈ 0.267949.
Is that the least possible, A₂ = 2 − √3, when the first fold may be any line?

**Status of what follows.** Sections 1–3 are proved (they are elementary). Sections 4–6 are
computed, not proved. Nothing here settles the question; it is strong numerical support for
"yes", plus a guess about every later fold. Nothing was posted anywhere.

## 1. One fold is axiality (proved)

Let S be a silhouette, L a line, r the reflection in L, H the side that stays.
The new silhouette is (S ∩ H) ∪ r(S ∖ H), so

    |fold_L(S)| = |S| − |S ∩ rS ∩ H| = |S| − ½ |S ∩ rS| ,

because S ∩ rS is symmetric in L. So the best single fold leaves |S|·(1 − ax(S)/2), where
ax(S) = max_L |S ∩ r_L S| / |S| is the *axiality* of S (the largest axially symmetric part).
Which side is turned over does not matter: the two results are mirror images.

Consequences: A₁ = ½ (an axis); every fold at best halves, so A_{n+1} ≥ A_n / 2 and
c_n := 2ⁿ A_n never decreases. The limit c_∞ = lim 2ⁿ A_n exists (it is at most 2, see §3).

With the first fold on an axis, the question is exactly the axiality of the 30–60–90
triangle: A₂ = ½ (1 − ax/2), and 2 − √3 corresponds to ax = 4√3 − 6 ≈ 0.9282. Axiality of
triangles was studied by Buda and Mislow (Elem. Math. 46 (1991) 65–73); I could not read
the paper today, so I only say my scan of all second folds agrees with that value (§4).

## 2. The fan, and what it really is (proved)

Fold on the axis through corner A, then keep bisecting the angle at A.
After n folds the silhouette is the triangle A B Dₙ with angle εₙ = 60°/2ⁿ at A, 60° at B.
(The bisector at A puts the shorter side on the longer; AB = s is always the longer one,
because ADₙ = s·sin 60° / sin(120° − εₙ) ≤ s.) Its area is

    Fₙ = sin εₙ / sin(120° − εₙ) = 2 / (1 + √3 cot(π / (3·2ⁿ))) .

F₁ = 1/2, F₂ = tan 15° = 2 − √3, F₃ = 0.1412805324, F₄ = 0.0729235333, F₅ = 0.0370997777.

    2ⁿ Fₙ → 2π / (3√3) = 1.2091996 ,   2π/(3√3) − 2ⁿFₙ ≈ 0.7311 / 2ⁿ .

**The stars.** Put 6·2ⁿ such folded triangles in a ring, corner A at the centre, alternately
mirrored. The figure is the union of 2ⁿ⁻¹ regular hexagons of side s, each turned
60°/2ⁿ⁻¹ from the last, and the number of paper layers at a point is twice the number of
hexagons over it (checked on 200,000 random points for n = 1…5, no exception). So

    Fₙ = area( 2ⁿ⁻¹ evenly turned hexagons ) / (6·2ⁿ) ,

and the limit is plain: the union of all turnings of a hexagon is its circumscribed disc,
area π s² = 4π/√3 = 6 · 2π/(3√3). Folding the triangle for ever at one corner rolls it up
into a sector of radius s.

## 3. Fans through any point (derived, checked by folding)

Fold on lines through a fixed point O, halving the angle the paper subtends each time.
Then 2ⁿ·area → c(O) = ½ Θ(O) (R_max² − R_min²), with Θ the angle subtended at O (2π inside
the triangle), R_max the farthest corner and R_min the distance from O to the triangle.
Checked against actual folding for two points outside the triangle (`pointfan.py`).
O at infinity gives parallel folds and c = 2 (the classical "fold a triangle into a
rectangle of half its area"); the centroid gives 4π/(3√3) = 2.418.
On a 1201² grid over [−3,3]² the least value is at a corner, c = 2π/(3√3).
So among all point-fans the corner is best.

## 4. Two folds (computed)

`fastfold.py`: the paper is a list of convex pieces, clipped exactly; the union's area by
pruned inclusion–exclusion. It agrees with an independent shapely version to 1e-11 and with
a point-counting check that unfolds each sample point (`folds.py`).

* 400,000 random pairs of folds, the best 600 polished: every one came to rest at one of
  three values — **0.2679491924 = 2 − √3** (291 times), **0.3 = 3/10** (290), **1/3** (19).
  All three have the first fold on an axis.
  3/10: fold the half-triangle square to its hypotenuse, 2/5 of the way along (by hand:
  the derivative is 5c − 2). 1/3: two axes.
* `landscape2.py`: for every first fold on a grid (direction every ⅓°, offset every 0.005;
  26,403 lines that meet the paper, up to symmetry) the best second fold by a global scan. The least value on
  the whole grid is 2 − √3, at the axis only. Next best grid value 0.27147.
* `nearaxis.py`: near the axis the best achievable area rises like a cone, not a bowl:
  +0.666 per radian of tilt, +0.705 per unit of shift (side s = 1.5197), and at least
  +0.52 × distance in every direction sampled. So the minimum is isolated and robust.

**Conclusion (numerical):** A₂ = 2 − √3, attained only at an axis followed by the 30° bisector.

A proof could run: (i) |S₂| ≥ |S₁|/2 disposes of every first fold with |S₁| ≥ 0.536, i.e.
all but a neighbourhood of the three axes; (ii) a Lipschitz branch-and-bound on what is left,
outside a small ball; (iii) the one-sided derivatives at the axis (the cone above). I did
(i) and measured (iii); (ii) is not done.

## 5. Three, four and five folds (computed)

* n = 3: 6,000,000 random triples, best 3,000 polished. Least value **0.1412805326 = F₃**.
  Other resting places: 1/6, 0.169823, 0.169873, 0.174757, 0.177219 (sheet "Nowhere to Nudge").
* Greedy check: from the two-fold optimum, the best single further fold (global scan) is
  the fan's next fold for n = 3, 4, 5, 6. From 3/10 and from 1/3 greedy play does worse
  (2ⁿ·area 1.68 and 1.56 at n = 6 against 1.198).
* n = 4 (`beam.py`): 263 good three-fold configurations, each extended by a global scan of the
  fourth fold (three best continuations each) and a joint polish of all eight parameters:
  753 results, least **0.0729235333 = F₄** to 1e-13, reached from several different seeds.
  Plain random search in eight dimensions did NOT find it (best 0.0774), which is a caution:
  for n ≥ 4 the evidence is beam search only.
* n = 5: only the greedy check above (a beam run was started and had not reported when this
  was written).

## 6. Conjecture

For every n ≥ 1,

    A_n = 2 / (1 + √3 cot(π / (3·2ⁿ))) ,

attained only by the fan at a corner; hence lim 2ⁿ A_n = 2π/(3√3).
n = 1 is clear; n = 2 is the MO question; n = 3 and n = 4 agree numerically.

In words: *the cheapest way to fold an equilateral triangle away is to roll it into a
sector, and the price of not being a rectangle is the factor 2π/(3√3) ≈ 1.21.*

It is special to this triangle: a right isosceles triangle halves exactly for ever (c = 1)
while its corner fan gives π/2. What the general rule is — which first few folds a given
polygon should spend to reach a shape that halves well — I do not know.

## 7. Other paper (computed upper bounds, `polys2.py`, random + beam; area 1)

| paper | 2A₁ | 4A₂ | 8A₃ | 16A₄ |
|---|---|---|---|---|
| square, right isosceles triangle | 1 | 1 | 1 | 1 |
| regular hexagon | 1 | 1 | 1.07180 | 1.13024 |
| regular pentagon | 1 | 1.10557 | 1.19479 | 1.23903 |
| triangle 36–72–72 | 1 | 1.02509 | 1.04445 | 1.05679 |
| triangle 30–60–90 | 1.07180 | 1.13024 | 1.16704 | 1.18917 |
| **equilateral triangle** | 1 | 1.07180 | 1.13024 | 1.16678 |

The hexagon folds to a quarter on two perpendicular axes and then repeats the triangle's
numbers one step late; the half-triangle repeats them one step early. The pentagon's
4A₂ = 2(5 − √5)/5. A first random-only run missed the fan for the 30–60–90 triangle at
n = 3 (0.1786 against 0.1459) — random search alone is not to be trusted here either.

## Files
`folds.py` (reference engine + point-count check), `fastfold.py` (numba), `search2.py`,
`polish.py`, `beam.py`, `greedy.py`, `landscape.py`, `landscape2.py`, `nearaxis.py`,
`pointfan.py`, `bis.py` (bisector-only strategies, exhaustive to depth 14: always the fan),
`mkspec.py`, `specimens.json`.
