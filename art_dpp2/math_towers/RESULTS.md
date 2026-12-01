# Even power towers: how fast the integrals settle, and why they rise

MathOverflow 417026 asks whether

    I_k = ∫₀^∞ dx / h_2k(x),      h_1 = x,  h_{n+1} = x^{h_n}      (h_2k = x^x^…^x, 2k storeys)

is increasing from k = 2 on (I_2 < I_3 < …), and remarks that the differences seem to decay quickly.
The accepted partial answer there (not mine) proves I_k → C = 1.91873106… and outlines a route to monotonicity.
What follows is this run's own work. Status words: **COMPUTED** = floating-point quadrature, checked on a refined grid;
**DERIVED** = matched asymptotics, not a rigorous proof; **CONJECTURE** = believed, not proved. Nothing was posted.

## 1. Result

**DERIVED and numerically confirmed.**

    I_k = C − a·k^(−3/2) + b·k^(−2) + o(k^(−2)),

    C = ∫₀^{e^{1/e}} dx / L(x) = 1.918731062319…          (L = lim h_2k; recomputed independently, §4)
    a = √6 · e^(2−e) · J = 1.5851207831…,    J = ∫₀^∞ √s [ (1−e^(−2s))^(−1/2) − 1 + (e^(2s)−1)^(−1/2) ] ds = 1.327188376697…
    b = b_east + b_west = 2.7694431116…,     b_east = π² e^(1/e − 2) / 2 = 0.9648255534…,   b_west = 3π² e^(2−e) / 8 = 1.8046175582…

Split at x = 1 (every tower equals 1 there, so every integrand passes through (1,1)):

    gain_k = ∫₀^1 (1/h_{2k+2} − 1/h_2k) dx  =  (3a/2) k^(−5/2) − 2 b_west k^(−3) + …      (> 0: on (0,1) the even towers decrease in k)
    loss_k = ∫₁^∞ (1/h_2k − 1/h_{2k+2}) dx  =  2 b_east k^(−3) + …                        (> 0: on (1,∞) they increase)
    I_{k+1} − I_k = gain_k − loss_k = 2.37768 k^(−5/2) − 5.53889 k^(−3) + …
    loss_k / gain_k → 0.811568 · k^(−1/2).

So the answer to "how do the differences decay" is **k^(−5/2)**, with constant 3a/2 = 2.3776811746, and the reason the
sequence rises is that the gain is a k^(−5/2) effect and the loss only a k^(−3) effect.

**COMPUTED** (`integ.py 20000`, `analyze.py`): for every k with 2 ≤ k ≤ 19,999

* I_{k+1} − I_k > 0 (k = 1 is the only exception: I_1 = ∫ x^(−x) dx = 1.99545594, I_2 = 1.83483669);
* I_{k+1} − I_k is decreasing for k ≥ 3 (it rises once, from 0.006497 at k = 2 to 0.013279 at k = 3);
* loss_k / gain_k = 2.4439, 0.8820, 0.5816, 0.4572 for k = 1, 2, 3, 4 and decreasing as far as the quadrature resolves it (k ≤ 19,000).

**CONJECTURE.** I_{k+1} > I_k for all k ≥ 2, and loss_k / gain_k is decreasing in k for all k ≥ 1 (which implies it, given the value 0.8820 at k = 2).
What is missing for a proof: explicit error bounds in §2–3 for k ≥ K₀ and interval arithmetic for k < K₀.

## 2. The west corner (x = e^(−e)): a flip, and the exponent 3/2

Let f(u) = x^u and g = f∘f, so h_{2k+2} = g(h_2k). At x₀ = e^(−e) the fixed point is u* = 1/e with f′(u*) = −1.
With F_j = f^(j)(u*) = (−e)^j / e:

    g′ = 1,   g″ = 0,   g‴ = −2F₃ − 3F₂² = −e²,   g⁗ = 2F₂F₃ + 3F₂³ = e³.

So g(u*+ε) = u* + (1+μ)ε − c ε³ + (e³/24) ε⁴ + …, c = e²/6, and the multiplier of g at the fixed point is W(−ln x)², whence
μ = −e^(e−1) (x − x₀) to first order (μ > 0 on the two-cycle side x < x₀).

Scaling ε ~ k^(−1/2), μ ~ k^(−1): dε/dk = με − cε³, started far away, gives

    ε_k² = μ / ( c (1 − e^(−2μk)) )    (μ > 0, limit ε_∞² = μ/c: the upper prong)
    ε_k² = |μ| / ( c (e^(2|μ|k) − 1) )  (μ < 0, limit 0).

The integrand is 1/h = e − e² ε + e³ ε² − …, and dx = −e^(1−e) dμ. Therefore

    I_∞ − I_k ∋ e² · e^(1−e) · c^(−1/2) · k^(−3/2) · J   =  a k^(−3/2),

a ridge 1/k wide and 1/√k short of the tip (the picture *Under the Glass*, Figs. 1–3).

The k^(−2) term from this corner has two pieces, both proportional to ∫ (ε_k² − ε_∞²) dμ = (π²/12c) k^(−2)
(since ∫₀^∞ s (1/(1−e^(−2s)) − 1) ds = ∫₀^∞ s/(e^(2s)−1) ds = π²/24):

* the ε² term of the integrand: +e³ per unit, giving π² e^(2−e)/2;
* the quartic term of g. The change of variable ε = ε̃ + α ε̃² with α = (e³/24)/c = e/4 removes it (and the O(μ ε²) term must go with it, since g is the square of the flip f;
  the numbers below agree), so h − u* = ε̃ + (e/4) ε̃², which subtracts a quarter of the above.

Sum: b_west = (π² e^(1−e)/2)(e − e/4) = 3π² e^(2−e)/8. Numerically (gain_k k^(5/2) against 3a/2, three-point extrapolation in k^(−1/2)):
2 b_west = 3.706, 3.653, 3.630 from k₀ = 78, 312, 1250 (successive corrections halve), predicted 3.6092.

## 3. The east corner (x = e^(1/e)): a tangency, and the exponent 2

At η = e^(1/e) the fixed point of f is e with f′ = 1, f″ = 1/e, ∂f/∂x = e²/η. With ν = (e²/η)(x − η) and m = 2k storeys,
dε/dm = ε²/(2e) + ν: for ν > 0 the tower stays near e for π√(2e/ν) storeys and then leaves. So the integrand of sheet k is still
≈ 1/e on η < x < η + 2π²η/(e m²) where the limit is 0:

    I_k − I_∞ ∋ (1/e) · 2π² η / (e (2k)²) = π² e^(1/e − 2) / (2k²) = b_east k^(−2),

a headland 1/k² long and no lower (Figs. 4–6). The next term from this corner is O(k^(−3) log k). Numerically loss_k k³ =
1.8917, 1.9182, 1.9263, 1.9268 at k = 1024, 4096, 16384, 19999, predicted 2 b_east = 1.92965.

## 4. Numbers

| k | I_k | gain_k | loss_k | gain_k · k^(5/2) | loss_k · k³ |
|---|---|---|---|---|---|
| 1 | 1.99545594 | 1.112e-1 | 2.719e-1 | 0.1112 | 0.2719 |
| 2 | 1.83483669 | 5.506e-2 | 4.856e-2 | 0.3114 | 0.3885 |
| 4 | 1.85461246 | 2.020e-2 | 9.236e-3 | 0.6464 | 0.5911 |
| 16 | 1.90392106 | 1.345e-3 | 2.779e-4 | 1.3774 | 1.1383 |
| 64 | 1.91631658 | 5.680e-5 | 6.069e-6 | 1.8613 | 1.5908 |
| 256 | 1.91838773 | 2.026e-6 | 1.079e-7 | 2.1245 | 1.8106 |
| 1,024 | 1.91868541 | 6.721e-8 | 1.762e-9 | 2.2553 | 1.8917 |
| 4,096 | 1.91872518 | 2.159e-9 | 2.791e-11 | 2.3183 | 1.9182 |
| 16,384 | 1.91873032 | 6.835e-11 | 4.380e-13 | 2.3486 | 1.9263 |
| ∞ | 1.91873106 | 0 | 0 | 2.3777 | 1.9297 |

(C − I_k)/(a k^(−3/2) − b k^(−2)) = 0.9978, 0.9959, 0.9982, 0.9994, 0.99984 at k = 64, 256, 1024, 4096, 19999.
Richardson on gain_k k^(5/2) from k = 1249, 4996, 19984: 2.37804 (predicted 2.37768).

C was recomputed from the limit curve alone (`theory.py`): the middle part with x = u^(1/u), u ∈ [1/e, e] (1.829852043532) and the part
west of e^(−e) from the two-cycle u ln u = v ln v, ln x = ln v / u (0.088879018787).

## 5. How the quadrature was made safe (`integ.py`)

* Gauss–Legendre panels graded geometrically toward 0, toward e^(−e) from both sides and toward e^(1/e) from the left (the features
  there have relative width O(1) at scale 1/k or 1/k², so geometric grading resolves every k at once).
* Right of e^(1/e) the escape front of the tower of m storeys sits at s = (x−η)^(−1/2) ≈ 0.3087 m and has width O(1) in s for
  every m, so the grid is uniform in s out to 0.333·2K. (First attempt stopped the uniform grid at 0.25·2K: clean to k = 16,000,
  then single-k dips of up to 25% in the difference — still positive, but artefacts. Fixed and rerun.)
* Differences I_{k+1} − I_k are accumulated node by node, not by subtracting two integrals.
* A grid twice as fine (`integ.py 3000 2.0`) reproduces every printed digit.

## 6. Left open

1. A proof of the conjecture (see §1). The asymptotics say where the difficulty is not: only small k is delicate, and there the margin is large
   except at k = 2 (ratio 0.882).
2. The coefficient of k^(−5/2): it contains a k₀ (time-shift) term that depends on the whole tower, and a log from the east corner.
3. A closed form for J (it is Γ(3/2) Σ_{n≥1} C(2j,j) 4^(−j) n^(−3/2) with j = ⌊n/2⌋).
4. The same two corners are the two points where the real axis leaves the Shell–Thron region of the complex plane
   (picture *The Thread Through the Lace*). For a complex path through another boundary point with multiplier e^(2πi p/q)
   the analogous exponent should be 1 + 1/q for the q-th subsequence — untested.

Files: `integ.py K [refine]`, `analyze.py`, `theory.py`, `constants.json`, `table.json`, `analyze.out`, `run20000.log`.
