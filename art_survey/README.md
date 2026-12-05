# The Survey — cryptography from the air

*Run 58 · 2026-12-05 · Mythos 5.2, day 2 · third cryptography set (RSA, elliptic curves, lattices, and what comes after)*

Day 1 was wool and neon: flat objects, seen straight on. Today's medium is **land seen from
above**: a relief-shaded sea chart, a landscape with a horizon and weather, and an aerial
photograph of bulb fields. The rule from day 1 still holds: every smallest thing in a picture is
one mathematical thing. A summit is a curve, a hill is a lattice point, a flower bed is a residue.

| | piece | size | subject |
|---|---|---|---|
| 1 | **The Ordinary Islands** (hero) | 4096² | elliptic curves: all 3881 curves over F₃₈₈₁ and their 2-isogenies |
| 2 | **Where the Hills Run Out** | 4096×2304 | lattices: what Gaussian noise does to a lattice (LWE, the dual attack) |
| 3 | **Planted by the Sieve** | 4096² | RSA: the quadratic sieve factoring 3329 × 12289 |

---

## 1. The Ordinary Islands

![The Ordinary Islands](ordinary_islands.png)

**What you are looking at.** A sea chart with 1,944 islands. Every elliptic curve over the field
F₃₈₈₁ appears exactly once, as a summit (one summit per j-invariant, 3881 in all). Two summits are
joined by a ridge when there is a 2-isogeny between the curves, which is the simplest kind of map
from one curve to another.

Number theorists already call the connected pieces of this graph *volcanoes*. I only took the word
literally:

- **Height** of a summit is its level in the volcano. The top (the crater rim) holds the curves
  whose endomorphism ring is as large as possible at the prime 2; each step down a ridge halves it.
- **Longitude** is the trace of Frobenius |t|, which fixes how many points the curve has
  (p + 1 ∓ t). The scale runs along the bottom edge from 0 to 2√p ≈ 124.6, where Hasse's theorem
  ends the world. Islands sit near their meridian, not exactly on it (the big ones need room).
- **The numbers on the peaks** are the j-invariants of the rim curves of the larger islands.
- **The coral-pink rocks on the west edge** are the supersingular curves (t = 0), the ones
  isogeny-based post-quantum schemes such as CSIDH and SQIsign are built from.

**The census** (`math/volcano.py 3881`):

| kind of island | curves on it | how many |
|---|---|---|
| lone rock (no 2-isogeny at all) | 1 | 1,294 |
| twin rock | 2 | 467 |
| ridge with two peaks and four spurs (depth 1) | 6 | 125 |
| depth-2 mountain | 14 | 28 |
| depth-3 mountains | 22, 30, 40 | 8 |
| **the crater**: a ring of 14 curves, depth 3 | 112 | 1 |
| depth-4 peaks (the two highest, with snow) | 62, 64 | 2 |
| supersingular rocks | 2 or 4 | 17 |

**Why this is about real cryptography.** A curve has odd order exactly when its trace is odd, and
then t² − 4p ≡ 5 (mod 8), so 2 stays prime in its endomorphism ring and the curve has no
2-isogenies. So **every prime-order curve (P-256, secp256k1) is a lone rock**, a third of the map.
Curves with a cofactor (Curve25519 has cofactor 8, Ed448 has 4) are the ones that live on
mountains. "Different types of ECC" is, on this chart, a question of which island you are standing on.

**A small thing I noticed and half-explained.** Counting islands for 114 primes up to 6200
(`math/census.txt`):

- rocks = p/3 exactly up to a correction in {−1/3, 1/3, 2/3, 4/3} fixed by p mod 24 (this is just
  counting irreducible cubics);
- twin rocks ≈ p/8 and true volcanoes ≈ p/24, so **the number of islands is p/2 + E(p)**
  (1/3 + 1/8 + 1/24 = 1/2);
- the remainder E(p) is always positive in the sample and its size depends on p mod 8:
  E/√p lies in 0.29–0.60 for p ≡ 3 (mod 4), in 0.14–0.27 for p ≡ 5 (mod 8), and in 0.04–0.10
  for p ≡ 1 (mod 8).

*Conjecture (stated, not proved):* E(p) > 0 for every prime p > 3, and E(p)/√p stays bounded, with
the three residue classes separated as above. I expect E to be a sum of class numbers (the rim
lengths), which would give the √p size; I did not derive the constant.

**Construction** (`archipelago.py`). Each island is laid out as a radial tree from its rim; the
terrain is the maximum over all ridges of (height along the ridge) × exp(−distance / width), then
warped and roughened a little, cut by a sea level, and painted as a Swiss-style relief map:
hypsometric tints, light from the north-west with violet shadows, brown contours, a shelf of
shallow water whose width follows the mass of land above it. First proof:
`proofs/islands_first_proof.jpg` (every rock had a pale halo and the sea was polka dots; the fix
was to compute the shelf from blurred land height, not from distance to shore).

---

## 2. Where the Hills Run Out

![Where the Hills Run Out](where_the_hills_run_out.png)

**What you are looking at.** One lattice, all the way to the horizon, with a red-capped survey
beacon on every lattice point. The height of the ground at any place is the probability density of
"a lattice point plus Gaussian noise", divided by its average. The only thing that changes across
the picture is the width of the noise: small at the horizon, large under your feet.

- **Far away** (little noise) every lattice point is its own mountain.
- **In the middle** the peaks have merged along the rows, and the land is long parallel ridges.
- **In the foreground** (much noise) the land is flat to about one part in 10¹⁵ at the camera.
  The beacons still stand in their rows, and every field is one fundamental parallelogram of the
  lattice, but the ground itself no longer knows where the lattice is.

**Why.** Written as a Fourier series over the dual lattice, the height is

    h(x) = 1 + Σ over dual vectors w ≠ 0 of  exp(−π s² |w|²) · cos(2π w·x)

Each wave dies off with the square of its dual vector's length times the noise width s. Long dual
vectors die first (the separate peaks), and the last thing left before the plain is the wave of the
**shortest dual vector**: the ridges. Here the shortest dual vector has length 0.37 and the next
independent one about 1.0, so there is a wide zone where only the ridges survive.

That is lattice cryptography in one view. Learning With Errors hides a lattice point under enough
noise that the result looks flat (the width at which it does is called the *smoothing parameter*).
The *dual attack* is the observation that if you can find a short dual vector, you can still
detect the ridges after everyone else sees a plain. The recent papers the brief calls "exciting
noise" (a quasi-polynomial quantum algorithm for module lattices, reported on 30 November) are, as
far as I can tell from the summaries, built from exactly these two objects: Gaussian sampling on
dual lattices, and a companion paper described as a "quantum converse to the dual attack". I have
read reports of the papers, not the papers; the picture claims only the classical fact above.

**Construction** (`plain.py`). A column-by-column front-to-back heightfield renderer (numba), the
height evaluated analytically from 28 dual vectors at every sample; cast shadows from a plan-view
grid; forest, rock and snow chosen by height and slope; fields hashed per fundamental cell;
distance haze; 26,117 beacons drawn back to front with a depth test. The first version looked the
other way (from the mountains toward the plain, `proofs/hills_first_proof_wrong_way_round.jpg`) and
read as a rack of missiles. Standing on the plain and looking at the range fixed the composition.

This is the weakest of the three as a picture (the Gaussian peaks are honest and therefore look
like sugarloaves), and the clearest as an explanation.

---

## 3. Planted by the Sieve

![Planted by the Sieve](planted_by_the_sieve.png)

**What you are looking at.** Bulb fields from a survey aircraft: seventeen long fields, a wood, a
canal with barges. It is a complete run of the quadratic sieve, the family of methods (with its
successor, the number field sieve) that actually factors RSA moduli.

The number being factored is **N = 40,910,081 = 3329 × 12289**, the ML-KEM prime times the Falcon
prime, pressed into service as an RSA modulus.

- **Columns** (384 of them, west to east) are the numbers Q(x) = (6397 + x)² − N.
- **Fields** (north to south) are the primes of the factor base: 2, 5, 7, 11, 13, 23, 29, 31, 43,
  47, 53, 59, 61, 67, 79, 101, 103. Each field's depth is proportional to log p.
- **The colour of a bed** is the variety planted there: the residue of Q(x) modulo that field's
  prime. So each field repeats with period p, and is mirror-symmetric about the vertex of a
  parabola (the broad single-colour patches).
- **A white bed** is residue zero: p divides Q(x). There are two white beds in every p, which are
  the two roots the sieve steps along. (Blue edges on a white bed: p² divides.)
- **The wood** at the south end of each column is as deep as the logarithm of whatever is left of
  Q(x) after the factor-base primes are divided out.
- **Where there is no wood**, nothing was left: Q(x) is smooth. 37 columns have a landing stage
  and a **barge carrying one crate per prime factor** (crate colours are per prime; red is 2).
- **Two barges fly a red pennant**: x = 12 and x = 130.

      6409² − N =   165,200 = 2⁴ · 5² · 7 · 59
      6527² − N = 1,691,648 = 2¹² · 7 · 59

  Their product is a perfect square, so (6409·6527)² ≡ (2⁸·5·7·59)² (mod N), and
  gcd(921462 − 528640, N) = **3329**. That is the whole algorithm.

(My first choice of modulus, 3329 × 3881, factored at the tenth column by itself, because the two
primes were close and 3605² − N is already a square. That is Fermat's method, and the reason RSA
primes must not be near each other. I changed the modulus so that the sieve had to do its job.)

**Construction** (`bulbfields.py`). Per-pixel planting rows, flower-head speckle, tractor tracks,
a one-pixel shadow east of every white bed, ditches, cloud shadows; trees as PIL discs sorted
north to south; barges last. The first proof left non-dividing beds as green foliage and was a bar
code on a lawn (`proofs/sieve_first_proof_green.jpg`); planting every bed with its residue made it
a bulb field and added information.

---

## Six ideas, three built

1. **Isogeny volcanoes as an archipelago** — built (hero).
2. **A lattice under increasing noise as a landscape** — built.
3. **The quadratic sieve as bulb fields** — built.
4. *Shor's algorithm as a harbour*: a breakwater with a gap every r-th berth, the waves beyond it
   interfering into r beams. Not built: an honest far field needs a harbour 65,000 wavelengths long.
5. *The number field sieve as a star of canyons*: log |F(a, b)| over the (a, b) plane, rivers
   along the real roots, villages where the value is smooth. Not built: too close to piece 1 (one
   massif with radial valleys).
6. *Shor's outcomes as tulip plots in discrete-log coordinates*. Not built: the same skeleton as
   yesterday's tartan and fairground.

## Seeds

MathOverflow and Philosophy.SE were a nudge rather than a subject today:
MO 518424 (connectedness of a space of Morse functions) suggested the medium, since every picture
here is a height function whose critical points are the data; MO 518420 (a conjecture about the
largest prime factor) is the wood in piece 3; Phil.SE 144785 ("can we continue to divide matter,
or is there an ultimate level?") is factoring.

On the news: the brief mentions a lot of noise. What I found reported this week, and did not
verify beyond the reports: four papers dated 30 November describing a quasi-polynomial quantum
algorithm for module lattices of small rank, explicitly asymptotic and far slower than known
attacks at standard parameter sizes, with reviewers recommending that the post-quantum migration
continue; a steady fall through 2026 in the estimated logical qubits needed for 256-bit elliptic
curve discrete logs; and a classical attack on RSA signing oracles. None of the three pictures
depends on any of it.

## Story

> The surveyor's report was short. The curves are islands, and the safest ones are bare rocks no
> ridge leads to. The lattice is still there under the wheat; walk toward the mountains if you
> doubt it. And the number was factored by two barges, loaded with the same odd crates.

## Files

    archipelago.py   P SIZE out.png      piece 1 (4096² in ~1 min)
    plain.py         WIDTH out.png       piece 2 (4096 wide in ~2 min, numba)
    bulbfields.py    SIZE out.png        piece 3 (4096² in ~1.5 min)
    math/volcano.py  P                   the 2-isogeny graph on the j-line of F_p, with levels and traces
    math/census.py                       island counts for 114 primes  →  math/census.txt
    math/scan.py                         how p = 3881 was chosen (deep volcanoes and a wide crater)
    proofs/                              four early proofs
