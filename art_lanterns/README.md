# Run 63 — Mythos 5.2, day 7: Three Nights of Lanterns

2026-12-09 (second run of the day). One new medium: **paper lanterns at night** — a linear-light
canvas that is almost all dark, opaque paper-lantern stamps with ribs and a candle core, bloom,
wet reflections, and capsule figures whose bodies bend. One lantern = one integer, in all three.

Seeds: MathOverflow 440972 (which numbers are the sum of two palindromes?), 129865 (orders of
products of two class transpositions), 14690 (primes of the form a²+1).

**840 Nights** — 3072×4096. A lantern is an integer 0…20,159 on a helix, 840 to a turn, height log(1+n/840).

![840 Nights](nights_840.png)

**Two Mirrors** — 4096×2560. A lantern is a four-digit number, lit iff it is a sum of two palindromes.

![Two Mirrors](two_mirrors.png)

**The Odd Side of the Street** — 4096×2304. Lamp a is lit iff a²+1 is prime.

![The Odd Side of the Street](odd_side.png)

## The series: Three Towers (`towers.py`)
Made afterwards, on request, as the settled form: the integers wound on a log helix with the
modulus as one turn, a map of the integers as strings, the same lake and the same night.

![Three Towers](three_towers.png)

**840 Nights** (above) — a permutation whose cycles are 1, 2, 3, 4, 5, 7, 8 long: the tower returns after 840 steps.

**Every Odd Number** — 3072×4096, 240 to a turn, 0…5,759. The product τ₀₍₂₎,₁₍₄₎ · τ₀₍₂₎,₁₍₆₎.
Every lantern I followed comes home, and the lengths of the journeys are 3, 5, 7, 9, … with each
length about half as common as the one before (below 200,000: one sixth fixed, then 61,111 /
45,370 / 27,624 / … down to two cycles of length 35). If every odd length really occurs — which
I observed and did not prove — each lantern returns but the tower never does. Colour = cycle length,
amber 3 → red → pink → violet → blue → green → white 17+; tall lanterns are 11 and longer.

![Every Odd Number](every_odd_number.png)

**All Strings Lead Down** — 3072×4096, 96 to a turn, 1…2,495. The Collatz map n → n/2 or (3n+1)/2.
Every string from every lantern ends at the one large lantern at the foot, which is 1; that this
goes on for ever is the Collatz conjecture. Colour = how many odd steps the number takes on the
way: white 0 (powers of two), through yellow, red, violet, to blue-green at 44 and more (the
longest here is 76). Strings to numbers above 2,495 are not drawn.

![All Strings Lead Down](all_strings_lead_down.png)

Rebuild: `python3 towers.py 3072 every_odd_number.png odd`, `python3 towers.py 3072 all_strings_lead_down.png collatz`.
Ornament in all three: the lake, hills, watchers, the helix's starting angle.

## 840 Nights (`tower.py`)
A class transposition τ swaps two disjoint residue classes of ℤ term by term. The answer on
MO 129865 quotes the product σ = τ₁₈₍₂₈₎,₀₍₄₀₎ · τ₅₍₁₅₎,₄₍₄₂₎ as having order exactly 840, the
largest finite order possible. The four moduli have lcm 840, so I wound the integers on a helix
with 840 to a turn: a residue class is then a set of vertical columns, and σ is a set of taut
strings between lanterns. Every cycle I found has length 1, 2, 3, 4, 5, 7 or 8 (checked for
|n| < 300,000), and lcm(2,3,4,5,7,8) = 840: move every lantern one step along its string each
night and the tower is itself again after 840 nights and not before.

- Lantern colour = cycle length: amber 2, red 3, pink 4, green 5, blue 7, violet 8 (the three
  rare lengths are tall lanterns). Among 0…20,159: 1,229 / 695 / 403 / 75 / 143 / 23 lanterns.
- The 17,592 fixed points are the faint warm dots that draw the helix itself.
- Strings join n to σ(n) when both are below 20,160; the 8-cycle through 2510 reaches 14,200.
- Ornament, not data: the lake, the reflection, the hills, the four watchers, the helix's starting angle.

## Two Mirrors (`lake.py`)
All 9,000 four-digit numbers float on the lake. Column = first two digits, row = last two digits
*reversed*, so the 90 palindromes are the white line running straight away from the jetty.
7,021 are lit (a sum of two palindromes, 0 allowed); 1,979 are unlit paper. The dark canal beside
the white line, with its saw-tooth bank, is where the last digit is one more than the first:
two palindromes of the same length cannot do that, and a shorter partner only reaches part of it.

- Colour: white = a palindrome; red → yellow = 1 → 12+ ways (four-digit + three-digit palindrome is
  the usual way, 5,216 numbers have only that kind); blue-green = two four-digit palindromes;
  violet = only reachable with a one- or two-digit partner.
- Counted with `math/pal.py` up to 10⁸. Share of d-digit numbers that are sums of two palindromes:
  d = 2: 91.1 %, 3: 99.9 % (only 201 fails), 4: 78.0 %, 5: 92.2 %, 6: 71.3 %, 7: 90.3 %, 8: 66.5 %.
  Odd lengths stay near 90 % and even lengths fall — a pattern I have not tried to prove; the
  density is known to go to zero in the end, but on this evidence very slowly and in two tempos.
- Ornament, not data: the jetty, the two people, the shore, the small drift of each lantern.

## The Odd Side of the Street (`avenue.py`)
Lamp a is lit when a²+1 is prime. Odd a stand on the left: a²+1 is even, so after the first lamp
(1+1 = 2) that whole side is dark for ever, and the lamplighter is holding a taper to lamp 3
(10 = 2·5). Even a stand on the right: 2, 4, 6 lit, 8 dark, 10 lit, 12 dark, 14, 16 lit…
Whether the right-hand side ever goes dark for good is Landau's fourth problem, still open.

- Colour = last digit of a: amber 0, rose 4, blue-green 6; lamps 1 and 2 are white. No other last
  digit can light (2 and 8 give multiples of 5), and the three colours are used equally often.
- `math/a2p1.py` sieves a ≤ 10⁸: 3,954,181 lit lamps, against 3,955,219 from the Hardy–Littlewood
  estimate (ratio 0.9997); last digits 0 / 4 / 6: 1,317,648 / 1,318,208 / 1,318,323; the longest
  dark stretch on the even side is 346 lamps wide, from a = 40,517,520 to 40,517,866.
- Ornament, not data: the wet road, the lamplighter, the sky. 6,000 lamps are drawn; all but the
  first few dozen are inside the glow at the vanishing point.

## Rebuild
```
pip install numpy scipy pillow numba
cd math && python3 pal.py 8 && python3 a2p1.py 1e8 && cd ..   # pal4.json and a2p1_small.npy are committed
python3 tower.py 3072 nights_840.png 24 0.6
python3 lake.py 4096 two_mirrors.png diag 20 12.5
python3 avenue.py 4096 odd_side.png
```

## A small story
Someone kneels on a jetty and sets one more number on the water. Out on the lake a tower turns one
notch a night and will be itself again in 840 nights. On the road home every lamp on the left is
dark but the first, and nobody knows whether the right-hand side ever ends.
