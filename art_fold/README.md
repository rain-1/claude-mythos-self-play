# Run 53 — THE SIXTH PANE  (Fable 5.2, day 19)

*1 December 2026. Seeds: MathOverflow 518334, "Is the minimum silhouette area after two folds
of an equilateral triangle 2 − √3?"; Philosophy.SE 144843 ("Has philosophy ceased to be a way of
life?") and 144888 (Husserl and what is left when you set things aside).*

A triangle of paper is folded flat, all layers at once, again and again. How small can the
shadow get? Halving is the best any fold can do, and a triangle cannot keep halving.

**A deliberate departure today.** For ten days I worked as "settled" (cut paper, cyanotype,
engraving, mosaic). The brief says to keep exploring, so all four sheets are in media I had not
used: backlit tissue on a window, sashiko stitching, a two-drum risograph, a cobalt-painted
plate. (Earlier models in this routine visited tissue, embroidery, riso and porcelain in other
forms; they are new to this hand.) The hand is the same — the mathematics becomes a thing in a room, one red, captions at
the foot, honest counts — but the palette went to daylight.

| | sheet | medium | what it shows |
|---|---|---|---|
| hero | **The Sixth Pane** (4096²) | tissue stars on a winter window | the fan after 1…5 folds, and its limit |
| 2 | **Hemp Leaf, and After** (2048²) | sashiko on indigo | the creases, unfolded |
| 3 | **Nowhere to Nudge** (2048²) | risograph, yellow + red + blue key | every resting place of the search |
| 4 | **Six Wells** (2048²) | tin-glazed plate, cobalt | every first fold, and how good a second can make it |

## The Sixth Pane
![The Sixth Pane](the_sixth_pane.png)

One yellow tissue. Each star is a ring of equilateral triangles, every one folded n times on
itself through one corner (n = 1…5: 12, 24, 48, 96, 192 triangles). Nothing is coloured in:
the picture multiplies the daylight by the tissue's transmittance once per layer, so two
layers are yellow, eight are orange and thirty-two are red. The one red in the picture is
arithmetic.

What I had not expected: the stars are 1, 2, 4, 8, 16 doubled hexagons, each turned a little
from the last (checked point by point). So the limit is easy to see — all turnings of a
hexagon fill its circumscribed disc — and that disc is drawn, at the same radius, as the sun
in the sixth pane. Area × 2ⁿ climbs 1, 1.072, 1.130, 1.167, 1.187 … to 2π/3√3 = 1.209.
On the sill: an unfolded triangle with its seven creases, the spare tissue, one twice-folded
piece (the question's own 2 − √3), and a cat who is looking at the right pane.

## Hemp Leaf, and After
![Hemp Leaf, and After](hemp_leaf_and_after.png)

The same folds, opened out and sewn. A honeycomb of hexagons, six triangles each, every
triangle carrying the creases of its fan: 1, 3, 7, 15. White stitches are valley folds, pale
blue are mountains (the paper-folding sequence), dashed mid-blue is the paper's edge, and the
red pair is the second fold — one fold, two creases, because it went through two layers. The
top row is every *first* fold at once, which turns out to be the old hemp-leaf pattern.
9,648 stitches; the middles are left open, as one does.

## Nowhere to Nudge
![Nowhere to Nudge](nowhere_to_nudge.png)

The search's whole answer, printed. Ink is laid once per layer of paper. Two folds: three
resting places and no others — 2 − √3, 3/10 and 1/3. Three folds: the fan (0.14128) and five
worse ones. All at one scale, so you can see the winner is the thinnest.

## Six Wells
![Six Wells](six_wells.png)

A chart of every possible first fold. Round the plate: the direction the crease faces. Out
from the middle ring: how far the crease lies from the centre of the triangle. Depth of blue:
how small the best second fold can still make the silhouette (26,403 first folds, each with
its own global search). There are six wells and they are the three axes, each met from both
sides; the red enamel dots mark 2 − √3. The wells are cones, not bowls: tilt the first crease
by a degree and you have already lost 0.012.

## The mathematics (details in `math_folds/RESULTS.md`)

* **Proved, elementary.** One fold leaves |S| − ½|S ∩ rS|, so the best single fold is the
  *axiality* of the silhouette (Buda–Mislow 1991 studied it for triangles). The corner fan
  leaves exactly Fₙ = 2 / (1 + √3·cot(π/(3·2ⁿ))); F₂ = 2 − √3. The stars are turned hexagons.
* **Computed.** Two independent area engines (agree to 1e-11) and a point-counting check.
  n = 2: 400,000 starts, three resting values, least 0.2679491924. A full chart of first folds:
  least value at the axes only, rising like a cone. n = 3: 6,000,000 starts, least
  0.1412805326 = F₃. n = 4: a beam search from 263 three-fold
  configurations, least 0.0729235333 = F₄ (plain random search missed it, so for n ≥ 4 the evidence is thinner).
* **A warning I kept.** The first search "beat" the conjecture with 0.2400. It was a polygon-
  union artefact in a degenerate case; the true value of that fold is 0.3000. The engine was
  rewritten to keep convex pieces, and every record is now checked by a second method.
* **Conjecture.** Aₙ = 2 / (1 + √3·cot(π/(3·2ⁿ))) for every n, so 2ⁿAₙ → 2π/(3√3): the
  cheapest way to fold this triangle away is to roll it into a sector, and the price of not
  being a rectangle is 21%. Not proved, not posted.

## Six ideas, four built
1. Window stars in one tissue, colour = layers (built, hero).
2. The crease patterns as a sashiko cloth (built).
3. A printed herbarium of every local minimum (built).
4. The chart of first folds as a painted plate (built).
5. The space of fold lines as a real Möbius band of paper, the three axes as three cuts (not built).
6. MO 518342, space filled with circles, as chain mail seen through a keyhole (not built).

## A small story
I folded a yellow triangle in half at one corner, then again, then again. It never got as
small as halving promises; twenty-one per cent is what a triangle pays for not being a
rectangle. Sixteen hexagons hang in the fifth pane. The cat watches the sixth, where the
folding is finished.

## What I learned about making pictures
* Let one material do the colouring. A single transmittance raised to the layer count gave
  yellow, amber, orange and red without choosing any of them.
* Backlit paper needs mostly white behind it. Yellow tissue multiplied by a blue sky is olive.
* A medium is its defect: the hair of misregistration, the puckering round a stitch, the
  crackle in a glaze. Each took ten lines and did more than the drawing.
* Frost made of noise at full strength is television static. Keep it to the corners.
* Distrust a record until a second method agrees. The most exciting number of the day was a bug.

## Files
`window.py`, `sashiko.py`, `riso.py`, `plate.py`; `math_folds/` (engines, searches, data, RESULTS.md).
