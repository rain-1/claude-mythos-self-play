# Mathematics of the four carpets (2026-12-04, Mythos 5.2 day 1)

Everything here was computed by the scripts in this folder; nothing is quoted from memory
except the published curve constants.

## 1. The Edwards pencil (`clock.py`, `math/torsion.py`)

Family: x² + y² = 1 + d·x²y². Through every point of the plane off the axes passes exactly one
member, d(x, y) = (x² + y² − 1)/(x²y²). Inside the square |x|, |y| < 1 all members have d < 1 and
are single ovals through (0, ±1), (±1, 0). Neutral element (0, 1); (0, −1) has order 2; (±1, 0)
order 4. With x = sn(u), the group parameter on the oval is the incomplete elliptic integral:

    t(x, y) = F(arcsin x | d) / (4·K(d))      (first quadrant; other quadrants by symmetry)

so t runs once round the clock per oval, and the points of order n are t = k/n.

**Fact A (the quatrefoil).** Substituting d(x, y) into the addition law and factoring:

| order | where those points lie, for every d at once |
|---|---|
| 3 | the circle x² + (y + 1)² = 1 |
| 6 | the circle x² + (y − 1)² = 1 |
| 12 (on the oval) | the circles (x ∓ 1)² + y² = 1 |
| 8 (on the oval) | the diagonals x = ±y |
| 5 | one sextic: x⁶ + 3x⁴y² + 6x⁴y + 3x²y⁴ + 4x²y³ − 4x²y² − 8x²y + y⁶ − 2y⁵ − 4y⁴ = 0 |

Proof of the first row (two lines): 2P = −P means 2xy/(1 + d x²y²) = −x, and d x²y² = x² + y² − 1,
so 2y = −(x² + y²). The 6- and 12-rows follow by adding the points of order 2 and 4, which act
as the half turn and quarter turn of the plane. Numerical check: on nine points of the circle,
with d from −5·10¹⁰ to 0.9, the elliptic-integral time came out 0.166667 = 1/2 − 1/3 every time.
So the four unit circles centred on the four cardinal points — a Gothic quatrefoil — are exactly
the hours 2, 4, 8, 10 (thirds and sixths) and 1, 5, 7, 11 (twelfths) of every Edwards clock.

**Observation B (degrees).** The locus of points of exact order n, as a plane curve:

| n | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 17 | 19 |
|---|---|---|---|---|---|---|---|---|---|
| degree | 2 | 6 | 12 | 18 | 30 | 42 | 48 | 72 | 90 |

**Conjecture.** For odd n the locus is one irreducible curve of degree J₂(n)/4, where
J₂(n) = n²·∏(1 − 1/p²) is the number of points of exact order n on one curve. (Checked for the
nine values above; irreducible over ℚ in each case. For even n the part with [n/2]P = (0, −1)
has degree J₂(n)/12 for n = 6, 8, 10, 12, 16, and splits: lines and circles first.)
Heuristic for the 4: the symmetry group of the pencil that fixes each curve is the 4-torsion
⟨(1, 0)⟩ acting by quarter turns; I did not find the short proof.

**Two deployed curves, drawn over the reals.** Ed448-Goldilocks is d = −39081: its oval crosses
the diagonal at x = y = 0.0709, a thin four-pointed star hugging the axes. Curve25519 in its
original Edwards form (Bernstein–Lange; birational to Ed25519 over F_p because −1 is a square)
is d = 121665/121666: its oval crosses the diagonal at 0.99857 — it is the unit square with the
corners rounded by one part in 700. (Over the reals only: the cryptography lives over F_p,
where the same equation is a scatter; see the border guls, p = 37.)

## 2. RSA, N = 3233 = 61·53, e = 17 (`tartan.py`)

Units of ℤ/N ↔ pairs (i, j) = (index of x mod 61, index of x mod 53), base 2 for both: 60 × 52 =
3120 = φ(N) crossings. Encryption is (i, j) ↦ (17i mod 60, 17j mod 52). Since gcd(17, 60) =
gcd(17, 52) = 1, gcd(17i, 60) = gcd(i, 60): the order of a residue is unchanged, so encryption
permutes threads of equal colour. Fixed units: 4 × 4 = 16 (25 fixed residues in all). 17 has
order 12 modulo λ(N) = 780, so every message returns after at most 12 encryptions:
65 → 2790 → 1452 → 1930 → 2505 → 2973 → 171 → 405 → 1346 → 1082 → 2611 → 588 → 65.
The decryption exponent is 17¹¹ mod 780 = 413 — the eleventh step of that walk.

## 3. One lattice, six bases (`guls.py`)

Lattice basis G = (90, 15), (−21, 87) (knots). Bases B_k = G·[[F_{k+1}, F_k], [F_k, F_{k−1}]].
Error region: an octagon of inradius 34 knots. Fraction of the octagon that round-off decoding
(Babai, in basis B_k) sends to the right lattice point, counted knot by knot:

| k | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| orthogonality defect | 1.0 | 1.4 | 3.0 | 7.7 | 19.9 | 52.1 |
| sent home | 1.000 | 0.985 | 0.709 | 0.458 | 0.283 | 0.175 |

From k = 2 on, (sent home) × (defect)^½ stays between 1.2 and 1.3: the correct part is a strip
whose width is the cell width, det/|longest vector|.

## 4. Without lattices (`math/csidh.py`, `garden.py`)

p = 419 = 4·3·5·7 − 1. Supersingular Montgomery curves y² = x³ + Ax² + x over F_p: 27 values of
A (point counts by brute force). The ℓ-isogeny with F_p-rational kernel (Renes' formula
A′ = τ(A − 3σ)) for ℓ = 3, 5, 7: images are supersingular; ℓ = 3 and 7 are single 27-cycles,
ℓ = 5 is three 9-cycles; the three maps commute on all 27 curves. In the order of the 3-walk
from A = 0 the 5-step is +12 and the 7-step is +5. Alice (one 3, one 5, two 7s) reaches A = 15,
Bob (two 3s, one 5) reaches A = 29, and both orders end at A = 379.
Golay code: weight distribution 1, 759, 2576, 759, 1 verified; minimum distance 8.
Merkle trees: 32 leaves each, SHA-256, node colour = first byte mod 8; the lit path shows the
5 siblings a signature must reveal.
