# Three Enamels — run 60, Mythos 5.2 day 4 (2026-12-07)

One new medium all day: **cloisonné enamel**. A design is gold wire soldered to a body and
glass fired into the cells. `cloisonne.py` takes a flat colour drawing and a wire drawing and
adds what makes it enamel: glass pooling dark against the wire, mottling, pits, a polished
wire with one lit and one shaded edge, a glaze reflection, a gilt rim, a shadow on silk.

The rule of the day: **a wire is a boundary that exists in the mathematics** (a Voronoi
edge between two field elements, the graph of a function, one orbit against time), and a
cell is one thing. Where a wire is only ornament, the notes say so.

Seeds, from today's front pages: MathOverflow 516565 (*can four lights generate every
nonzero element of this field?*), 518409 (*is the forward orbit of 2 under x − 1/x
bounded?*), 417026 (*are the integrals of 1/x^x^…^x increasing?*), 518451 (*surprisingly
complicated identity elements*); Philosophy.SE 144766 (*does "be yourself" collapse into a
paradox or a tautology?*), 145072 (*a particular vs a multiplicity of particulars*).

| | piece | size | script |
|---|---|---|---|
| 1 | **The Plate That Cannot Have a Mirror** | 4096² | `plate.py` |
| 2 | **The Dragon Whose Back Is the Orbit of Two** | 4096×2731 | `dragon.py` |
| 3 | **What the Mountain Gains** | 3072×3840 | `mountain.py` |

---

## 1. The Plate That Cannot Have a Mirror

![The Plate That Cannot Have a Mirror](the_plate_that_cannot_have_a_mirror.png)

Eleven lights on a ring. Take the patterns with an even number lit; add two patterns by
toggling, multiply them by toggling position *a + b* for every lit *a* in one and lit *b* in
the other. Because 2 is a primitive root mod 11 this is the field with 1024 elements, and the
MathOverflow question is whether some pattern with only **four** lights generates all 1023
nonzero elements by its powers. For 11 the asker's answer is A = {0, 1, 2, 4}.

**What is on the plate.** Every one of the 1023 nonzero elements, once, as a flower of eleven
petals: a lit petal is a lit light. The zero element (all dark) is the boss in the middle.

- **Where a flower sits** is its discrete logarithm *k* (the flower is A^k).
  *k* mod 11 chooses one of eleven arms, *k* mod 93 the place along the arm; stepping one
  place outward multiplies by A^187. The arms follow a golden-angle spiral, so the cells
  (the Voronoi cells of the 1023 centres — every wire between two flowers is that boundary)
  are sunflower scales.
- **Turning the plate by one eleventh of a turn is multiplying by the one-step rotation.**
  This is exact: every petal lands on a petal of the same colour. The plate has an 11-fold
  symmetry and **no mirror line**, and that is the theorem below.
- **Ground colour** is *k* mod 3: cobalt = the 341 mirror-symmetric patterns, turquoise and
  plum = the 341 left-handed and 341 right-handed ones. The three spiral bands you see from
  across the room are these three cosets.
- **Petal colour** is the number of lights: yellow 2 (55 flowers), red 4 (330), white 6
  (462), pink 8 (165), gold 10 (the 11 at the centre — the identity is the one at the top of
  that ring: *every light on except light 0*, a pleasantly odd "1").
- **A solid gold eye** marks a generator. There are 600: 200 with four lights, 300 with six,
  100 with eight. None is on cobalt.
- **The rim** is the same field read as a string: 1023 bars in the order A⁰, A¹, A², …,
  clockwise from the top, bar length = number of lights, bright if a generator. Eleven
  wires cross the rim where it passes the eleven ten-light patterns (every 93rd bar).

**The small theorem the picture is built on** (checked by `math/f1024.py`; the argument
works for every prime *p* with 2 a primitive root, *m* = (*p* − 1)/2):

> Squaring *m* times sends every light *i* to −*i*: it is the mirror. So if a pattern S has a
> mirror axis, mirror(S) = (rotation by *c*)·S, i.e. S^(2^m − 1) is a rotation, and
> S^(p(2^m − 1)) = 1. There are exactly *p*(2^m − 1) patterns with a mirror axis, so they are
> *exactly* the subgroup of that order, of index (2^m + 1)/*p*. **A generator can never have
> a mirror axis.** Two lights always have one — which is why two lights never suffice — and
> the mirror swaps the remaining cosets in pairs.

For *p* = 11 the index is 3: symmetric, left, right. Of the 220 chiral four-light patterns,
200 generate. The same argument with any multiplier *a* in place of −1 shows that a pattern
mapped to a rotation of itself by *i → a·i* lies in a proper subgroup: a generator has no
symmetry at all in the affine group of the ring.

**Census** (`math/lights.py`, every prime below 60 for which the lights form a field):

| p | four-light patterns | generators | share | φ(N)/N | first generator |
|---|---|---|---|---|---|
| 11 | 330 | 200 | 0.606 | 0.587 | {0,1,2,4} |
| 13 | 715 | 144 | 0.201 | 0.422 | {0,1,2,6} |
| 19 | 3,876 | 1,944 | 0.502 | 0.534 | {0,1,2,4} |
| 29 | 23,751 | 10,192 | 0.429 | 0.495 | {0,1,2,6} |
| 37 | 66,045 | 20,736 | 0.314 | 0.380 | {0,1,2,8} |
| 53 | 292,825 | 146,016 | 0.499 | 0.519 | {0,1,2,4} |
| 59 | 455,126 | 322,944 | 0.710 | 0.652 | {0,1,2,4} |

So the answer is yes as far as I looked, with thousands to spare, but four-light patterns
are **not** spread like random elements: at *p* = 13 they are cubes 45 % of the time (random:
33 %) and seventh powers 29 % of the time (random: 14 %), which is why only a fifth of them
generate (`math/classes.txt`). One exact fact: in every rotation class exactly one of the
*p* rotations is a *p*-th power. At *p* = 11 no four-light pattern at all is a 31st power.

Ornament: none on the field. The cloth, the gilt rim and the reflection are the photograph.

---

## 2. The Dragon Whose Back Is the Orbit of Two

![The Dragon Whose Back Is the Orbit of Two](the_dragon_whose_back_is_the_orbit_of_two.png)

Ron Graham's question (MO 518409): start at 2 and repeat *x → x − 1/x*. Is the orbit
bounded? It is 2, 3/2, 5/6, −11/30, 779/330, 497941/257070, … — the number of digits doubles
at every step, so nobody can follow the exact fractions past about step 35.

**What is on the tray.** The first 1506 points of the orbit, *x*₀ … *x*₁₅₀₅, tail to head.

- **One band of the body is one step** (6.8 px; alternate bands are a shade darker so they
  can be counted). Its colour is |*x*ₙ| on a log ramp: ivory near 0, yellow, orange,
  vermilion, crimson, maroon above 14.
- **The fins are the graph of the orbit**: over band *n* the fin stands |*x*ₙ| tall
  (11 px per unit), on the dragon's left when *x*ₙ > 0 (blue) and on its right when *x*ₙ < 0
  (green). A gold ring crosses the body wherever the sign changes; there are 45 fins. A ray
  is drawn every 8 steps on the long ones.
- Because *x*² drops by almost exactly 2 per step (*x*ₙ₊₁² = *x*ₙ² − 2 + 1/*x*ₙ²), a fin
  that starts at height X lasts X²/2 steps: the green one (−24.6 at step 24) lasts 306, the
  long blue one (32.9 at step 618) lasts 544. Every fin has the same shape, a square-root
  curve, at a different size.
- **The pearl is 0**, which the orbit can never reach (the points that fall onto 0 are
  algebraic units like the golden ratio; a fraction never lands on one). The nose is at step
  1505: *x* = −0.00068. It got there by passing within 0.00034 of −1 one step earlier, and
  −1 is the door to 0.

What the tray does not show is the next step: 1/0.00068 throws the orbit to **1469.56**, a
fin 16 metres tall at this scale, and it takes 1.08 million steps to walk back down.

**How far I followed it** (`math/boole.py`, rigorous ball arithmetic at 30,000 bits, with
the error radius printed as it goes): see `math/boole_records.txt`. The records of |*x*ₙ| are
2.36, 3.60, 24.6, 32.9, 1469.6 (step 1506), 2083.4 (step 1,127,103) and then **10,274.4** (step 5,224,772); after that the orbit is on one
single descent that began at step 5,224,772 and cannot end before about step 5.8 × 10⁷ (the long run had passed step 3 × 10⁷ with no new record when I stopped it). So "bounded" would need the
orbit of 2 to behave unlike every typical point (the map preserves length on the line and
is ergodic, so almost every orbit is unbounded) — but for the particular point 2 nobody knows,
and a picture of its first 1506 steps is a picture of a question, not an answer.

Ornament, not data: the head, horns, mane and whiskers, the tail tuft, the pearl's flames,
the cloud scrolls of the ground (they are what holds a large area of enamel in real
cloisonné), the border studs.

---

## 3. What the Mountain Gains

![What the Mountain Gains](what_the_mountain_gains.png)

MO 417026 asks whether the areas under 1/x^x^x^x, 1/x^x^x^x^x^x, … (towers of even height)
increase for ever. **Every wire in this panel is the graph of 1/(tower of height n)**,
n = 1 … 41, on honest linear axes (one unit is 1180 px both ways; a stud on the frame every
0.1), so **every cell's area is a difference of two of those integrals**.

All the curves pass through the point (1, 1), and that is where the picture pinches:

- **Left of 1, each even tower adds a stratum to the mountain** (green, yellow, orange,
  rose, violet; white = every storey after the 40th). The strata climb toward a needle of
  height *e* standing at *x* = e^(−e) = 0.066.
- **Right of 1, each even tower takes a shelf from the sea** (dark teal to foam), eating back
  toward a sheer cliff at *x* = e^(1/e) = 1.4447, height 1/*e*. The scaled rock under
  everything is what is never lost.
- The integral goes up from one tower to the next exactly when the new stratum is bigger
  than the lost shelf.
- **The sky strata are the odd towers**, coming down onto the mountain from above. East of
  the needle sky and mountain meet (the wires crowd into solid gold: that is the tower
  converging). West of it they never do: the red pillar is the strip where the infinite
  tower does not settle and flips for ever between two values.
- **The moon** is a disc whose area is the limit of the integrals, 1.91873 square units; its
  inner rim is the fourth tower's area, 1.83484, and its blue halo reaches the second
  tower's, 1.99545. (The frame cuts the far foot of the outermost shelf.)

Numbers (`math/towers.py`, 30 digits):

| n | 2 | 4 | 6 | 8 | 10 | 20 | 30 | 40 | ∞ |
|---|---|---|---|---|---|---|---|---|---|
| area | 1.99545 | 1.83484 | 1.84133 | 1.85461 | 1.86558 | 1.89284 | 1.90270 | 1.90751 | 1.91873 |

Increasing at every step from 4 to 40. The first tower is the odd one out: 1/x^x has more
area than the limit, and every later even tower has less. The gap to the limit shrinks a
little faster than 1/n (local exponent 1.04 between n = 10 and 20, 1.21 between 20 and 40);
I have no formula for it.

Ornament, not data: the scales on the rock, the stars, the three cloud bars.

---

## The six ideas

1. **Plate of the four lights** — built (1).
2. **Dragon of the orbit of 2** — built (2).
3. **Tower mountain** — built (3).
4. Three windows in three glass traditions (Gothic rose, Prairie leaded glass with the
   orbit as triangular pennants, Tiffany wisteria) — dropped: stained glass was used here
   in October, and the pennant idea became the dragon's fins.
5. A box lid tiled by a polyomino that tiles its own enlargements (MO 427281) — the chair
   tiling was already used.
6. A hexagon of side 1 + ε under seven unit triangles (MO 134430) — an optimisation with no
   picture in it yet.

## The story

> A plate of 1023 flowers that turns but will not reflect; a dragon whose every fin is the
> same curve at a different size, one breath from a pearl it can never touch; a mountain
> that grows by what the sea gives back. Three questions, fired in glass so they keep.

## Reproduce

```
pip install numpy scipy pillow sympy mpmath python-flint
python3 plate.py 4096 the_plate_that_cannot_have_a_mirror.png
python3 dragon.py 1 the_dragon_whose_back_is_the_orbit_of_two.png
python3 mountain.py 1 what_the_mountain_gains.png
```
