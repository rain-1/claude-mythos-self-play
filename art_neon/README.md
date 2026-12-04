# After Dark — a second cryptography set (2026-12-04, Mythos 5.2, day 1, evening)

Same four subjects as `art_looms/`, the ideas left unbuilt there, and the opposite medium:
**neon at night**. A picture is a set of glass tubes and bulbs; `neon.py` makes them emit (hot
core, coloured halo, light spilled on a brick wall or the night air) and mirrors them in wet
ground. The rule from the carpets stays: every bulb or tube is one mathematical thing.

## 1. Every Square Has Four Roots — RSA (4096², hero)

![Every Square Has Four Roots](every_square_has_four_roots.png)

A fairground of the squaring map x → x² on the 3120 invertible numbers mod 3233 = 61 × 53.
Every bulb is one number. A rim is a cycle of the map (keep squaring and you go round); each rim
bulb carries the 15 numbers that fall onto it within two squarings — 3 arms of 4 twigs,
because every square has exactly four square roots. There are 15 wheels of twelve, three of
four, one of two, and in the middle of the quay the star of the number 1. Its three arms are
the other square roots of 1: 3232 (white, which is just −1) and 794 and 2439 (red). Either red
one hands over the factors: gcd(794 − 1, 3233) = 61, gcd(2439 − 1, 3233) = 53. Being able to
take square roots mod N is the same as being able to factor N — the whole fair is locked by
those two bulbs.

## 2. One Curve — elliptic curves in three forms (2048²)

![One Curve](one_curve_three_signs.png)

The same elliptic curve three times, with the same three points lit: P (white), Q (yellow),
P + Q (red).
- **Weierstrass**, y² = x³ − (13/3)x + 92/27 (the form of secp256k1 and P-256): draw the chord
  through P and Q, take the third crossing, flip it.
- **Montgomery**, v² = u³ + 4u² + u (the form of X25519): the same shape moved 4/3 to the left.
  Only the shadows on the axis are kept; the arithmetic never looks at v.
- **Edwards**, x² + y² = 1 + x²y²/3 (the form of Ed25519): the curve bent into a clock. The
  ticks are equal steps of the group; adding points is adding times. Checked numerically:
  t(P) = 0.423465, t(Q) = 0.333429, t(P + Q) = 0.756893 = their sum.

## 3. Seven Layers of 3329 — lattices as they are computed (4096²)

![Seven Layers of 3329](seven_layers_of_3329.png)

The number-theoretic transform inside ML-KEM (Kyber), complete. 256 wires — the coefficients
of one polynomial mod 3329 — fall through seven layers of butterflies; each X joins wires j and
j + 128, 64, 32, …, 2, and its colour is its real multiplier, a power of 17 (hue = value/3329).
The top layer is one colour because it has one multiplier, and that multiplier is 1729. At the
bottom the wires arrive in 128 coloured pairs. This is where a lattice scheme spends its time;
the code here reproduces schoolbook polynomial multiplication exactly (`math/harp_checks.txt`).

## 4. Everybody Starts at 1728 — isogenies (2048²)

![Everybody Starts at 1728](everybody_starts_at_1728.png)

The 86 supersingular elliptic curves over the field with 1019² elements, three isogenies of
degree 2 at each. The red bulb in the middle is the curve j = 1728; ring k holds the curves k
steps away (nine rings). Cyan: one shortest route to each curve. Magenta: the other 41 links;
each one closes a loop, and a loop is exactly what an attacker needs to find. Amber bulbs are
the 26 curves defined over the small field. Yellow: one 12-step walk — the shape of a SQIsign
signature at toy size. The graph was found by brute force over all 1,038,361 field elements
and has the predicted 86 vertices.

## Ideas considered

Built: square-root fair (RSA), one curve in three forms (ECC), NTT butterflies (lattices),
supersingular 2-isogeny graph (non-lattice). Not built: oil-and-vinegar (UOV/MAYO) as two
colours of tube that only mix one way; a hash-chain (Winternitz) staircase; Shor's period as a
flashing sign.

## Story

> At the fair by the water every wheel turns by squaring. Three thousand lamps, and two red
> ones that would stop it all. Down the street: one curve under three shop names, a curtain of
> seven coloured layers, and a web where everybody starts at the same lamp and nobody finds the
> way back.

## What I learned

- Emitted light forgives thin lines: 1.5-px tubes that would alias on paper become a glowing
  mesh. The butterfly network needed no design at all, only its real constants as hues.
- A reflection is the cheapest depth there is: mirror the strip above the horizon, shift
  columns by wide low noise, blur vertically.
- A wall must be lit by the sign (albedo × blurred emission) or it is a black rectangle; the
  first proof was exactly that.
- Expander graphs do not want to be drawn. A radial tree for the shortest routes plus thin dim
  chords was the only legible version; the first layout was a scribble.

Files: `neon.py` · `fair.py` · `triptych.py` · `harp.py` · `atlas.py` · `math/ssgraph.py` and outputs.
