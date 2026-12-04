# The determinant conjecture for blocks of consecutive primes — what I found

**Question** (MathOverflow 518397). Cut the primes into blocks of growing length,
(2,3), (5,7,11), (13,17,19,23), … (block *b* has *b*+1 primes). For a block (p₁,…,pₙ) put
M[i][j] = 1 if pⱼ divides 2^(pᵢ−1) − 1, else 0. Conjecture: det M = 1 for every block with n ≥ 3.
The asker checked n < 4001.

Everything below is my own work of one day: lemmas with proofs, an exhaustive computation, and a
heuristic. Nothing here settles the conjecture. Scripts are in this folder; the large intermediate
files (`*.npz`, `*.npy`) are not committed, the small result files in `data/` are.

## 1. Two lemmas

Write d(q) = ord_q(2), the least d with 2^d ≡ 1 (mod q). Then M[i][j] = 1 iff d(pⱼ) | pᵢ − 1.
The diagonal is 1 (Fermat). Since d(q) | q − 1, an off-diagonal entry is

> **M[p][q] = 1 (p ≠ q)  ⇔  d(q) | p − q.**

Call such an entry a *stray*, and draw an arrow p → q.

**Lemma 1 (rings).** det M = Σ over sets of vertex-disjoint directed cycles of the stray graph of
∏ (−1)^(length−1). In particular **det M = 1 whenever the strays of the block contain no directed
cycle.** (Expand the determinant over permutations; a permutation contributes only if each of its
non-trivial cycles is a cycle of arrows.)

**Lemma 2 (the shortest ring is a pseudoprime).** For primes p ≠ q the following are equivalent:
(a) p → q and q → p; (b) both p and q divide 2^|p−q| − 1; (c) pq is a Fermat pseudoprime to base 2.
*Proof.* (a) says d(q) | p − q and d(p) | p − q, which is (b). For (c): 2^(pq−1) ≡ 2^(q−1) (mod p),
so pq is a pseudoprime iff d(p) | q − 1 and d(q) | p − 1, and d(p) | q − 1 ⇔ d(p) | (p−1) − (p−q)
⇔ d(p) | p − q. ∎

So a block whose only ring is one 2-cycle has determinant 1 − 1 = 0, and the conjecture says, at the
very least, that **no two-factor pseudoprime pq has both factors in one block.** A stray in a block
needs d(q) ≤ (largest − smallest prime of the block) ≈ √(2 q ln q): only primes with an unusually
short order take part at all.

## 2. Computation: true for every block up to 75,819

`orders.py` computes ord_p(2) for **every prime below 2³⁶ = 68,719,476,736** (2,874,398,515 primes;
a segmented sieve that carries the factorisation of p − 1) and keeps the 2,093,620 primes with
d(p) ≤ 12·√(2 p ln p). `boundaries.py` finds the first prime of each block; `analysis.py` lists every
stray of every complete block and looks for cycles.

* complete blocks: **b = 1 … 75,819** (the asker's n < 4001 is b ≤ 3,999; this is 19 times as far in
  block number and about 480 times as far in primes);
* strays: 122,930 in all; 51,617 blocks (68 %) have none; the mean per block creeps from 0.5 to 1.7,
  with a heavy tail (one block has 1,429: a single column whose prime has a tiny order);
* blocks containing a path of two arrows: **13**. Longest path: 2 arrows. **Directed cycles: none.**

> **Proposition.** det M = 1 for every block b with 2 ≤ b ≤ 75,819, i.e. for all blocks made of primes
> below 6.87·10¹⁰. In fact the stray graph of each of these blocks is acyclic.

Checks: orders verified against the definition on random samples and on a brute-force stretch above
2³⁵; block spans never exceed 1.84·√(2p ln p), so the threshold 12 loses nothing; `verify.py`
recomputes det M for b ≤ 150 from the definition with exact Bareiss elimination.

## 3. But the conjecture has been lucky nine times

For a pseudoprime pair q < p let ρ = (number of primes from q to p) / (length of q's block). If ρ < 1
the pair is short enough to lie inside one block. Below 2³⁶ there are exactly **nine** such pairs
(`final.py`; all nine re-verified with `pow`):

| pq | q × p | ord_q(2), ord_p(2) | blocks | ρ |
|---|---|---|---|---|
| 8,745,277 | 2,857 × 3,061 | 102, 204 | 28 → 29 | 0.793 |
| 9,480,461 | 2,971 × 3,191 | 110, 55 | 28 → 29 | 0.793 |
| 42,485,119 | 6,361 × 6,679 | 53, 159 | 40 → 41 | 0.780 |
| 128,027,831 | 11,161 × 11,471 | 310, 155 | 51 → 52 | 0.596 |
| 96,387,738,301 | 309,583 × 311,347 | 441, 882 | 230 → 231 | 0.571 |
| 165,671,852,314,159 | 12,863,881 × 12,878,839 | 2493, 7479 | 1,296 → 1,297 | 0.699 |
| 339,455,847,691,976,801 | 582,551,201 × 582,705,601 | 15440, 77200 | 7,804 → 7,805 | 0.980 |
| 1,572,360,772,690,232,221 | 1,253,821,801 × 1,254,054,421 | 23262, 232620 | 11,226 → 11,227 | 0.986 |
| 122,448,537,914,657,745,337 | 11,065,403,857 × 11,065,889,641 | 6747, 2076 | 31,660 → 31,661 | 0.663 |

**All nine straddle a block boundary.** If the boundary fell at a random place, a pair of relative
length ρ would straddle it with probability ρ; the product of the nine ρ is **0.075**. The expected
number of failures so far was Σ(1 − ρ) = 2.14, and none happened.

That the truth so far is a matter of where the cuts fall is easy to demonstrate:

* **Seven consecutive primes 11, 13, 17, 19, 23, 29, 31 have det M = 0** (341 = 11·31), and so do the
  nine primes 73, …, 109 (7957 = 73·109). No statement about *arbitrary* runs can hold.
* **Start one prime later and the conjecture fails.** With blocks (2), (3,5), (7,11,13), … (lengths
  1, 2, 3, …) the 41st block is the 41 primes 6311, …, 6679; it holds 6361 and 6679, and
  **det M = 0** (recomputed from the definition). The same block appears if one drops the prime 2
  and keeps lengths 2, 3, 4, ….
* Drop the first s primes and then cut blocks of 2, 3, 4, …: among s = 0, …, 399 only **35** offsets
  have no pseudoprime pair inside a block up to 2³⁶ (8.75 %, in line with the 7.5 % above).
  s = 0, the question's own, is one of them. (With block lengths c+1, c+2, … only c = 1, 2, 3, 5
  survive among c < 400, but that census is nearly trivial: a first block of 8 or more primes
  already swallows 11 and 31.)

## 4. The same question in other bases: it fails in ten of eleven

Replace 2 by a: M[i][j] = 1 iff pⱼ | a^(pᵢ−1) − 1. Lemmas 1 and 2 hold word for word (with base-a
pseudoprimes). `orders_base.py` + `bases.py` repeat the whole computation for all primes below 2³²
(blocks 4 … 20,161; the first blocks are skipped because they hold 2 or a prime factor of a).

| a | first block with det M = 0 | the pair in it | all failing blocks ≤ 20,161 | pairs with ρ < 1 | of them inside a block | Σ(1 − ρ) |
|---|---|---|---|---|---|---|
| 2 | **none (≤ 75,819)** | | | 9 | 0 | 2.14 |
| 3 | **3,877** | 132,622,057 × 132,668,299 | 3,877 | 5 | 1 | 1.18 |
| 4 | **4** | 29 × 43 | 4, 7, 46, 247, 294 | 23 | 6 | 6.68 |
| 5 | **149** | 118,801 × 119,701 | 149 | 4 | 1 | 1.26 |
| 6 | **4** | 31 × 43 | 4, 19, 46, 1,847, 10,727 | 9 | 5 | 4.03 |
| 7 | **151** | 122,131 × 123,311 | 151 | 8 | 1 | 2.19 |
| 8 | **none (≤ 20,161)** | | | 15 | 0 | 3.59 |
| 9 | **6** | 73 × 97 | 6, 1,086, 3,877 | 10 | 3 | 2.62 |
| 10 | **9** | 211 × 241 | 9, 212 | 5 | 2 | 1.92 |
| 11 | **417** | 1,123,181 × 1,124,443 | 417, 1,573 | 5 | 2 | 2.24 |
| 12 | **43** | 7,489 × 7,681 | 43, 96, 440, 670 | 10 | 4 | 3.12 |
| 13 | **14** | 601 × 641 | 14, 2,734 | 7 | 2 | 2.63 |

> **Theorem (by explicit example).** For each a ∈ {3, 4, 5, 6, 7, 9, 10, 11, 12, 13} the base-a version
> of the conjecture is false: the block listed has determinant 0.

Each first failing block was recomputed from the definition (`verify_base.py`: every entry by `pow`,
the determinant exactly through Lemma 1 and again modulo two large primes). Examples: bases 4 and 6
already fail at block 4 = (29, 31, 37, 41, 43), where 29·43 and 31·41 are pseudoprimes to base 4 and
31·43 = 1333 to base 6; base 3 fails at block 3,877, the 3,878 primes from 132,604,421 on, which
holds 132,622,057 and 132,668,299.

Over the eleven bases 3 … 13 the near-miss count Σ(1 − ρ) predicts **31.5** pairs inside a block;
there are **27** (in 26 failing blocks). The bases are not independent (a pair for base a is a pair
for a², a³; base 9 repeats base 3's block 3,877).

**Base 8 survives too**, up to block 20,161. It inherits base 2's eight near misses below 2³² and
adds seven of its own (among them 241 and 257, two primes apart, with the cut falling between
them); all fifteen straddle. Taking e^(−Σ(1−ρ)) as each base's chance of surviving this far, the
expected number of survivors among the twelve bases 2 … 13 is 1.4. There are two. Nothing here
asks for an explanation beyond chance.

## 5. Heuristic: how many close pairs should there be?

A prime q has d(q) = d for a given divisor d of q − 1 with "probability" φ(d)/(q − 1). If q → p then
d(q) | p − 1 automatically, so the natural partner order for p is again a divisor of p − q; summing
over d ≤ span gives, for the expected number of pseudoprime pairs with ρ < R whose smaller factor
lies in block b,

  E ≈ κ·R² / (b ln b),  so that  **N(ρ < R; blocks ≤ B) ≈ κ R² · ln ln B.**

Both features are visible in the data (`stats.py`):

* per octave of b the number of pairs with ρ < 10 is 46, 65, 57, 64, 53, 69, 42, 48, 36, 31, 32, 28
  for b from 16 to 65,535: roughly ∝ 1/ln b, i.e. constant (≈ 411) per unit of ln ln b;
* by ⌊ρ⌋ = 0, 1, …, 8 the counts are 9, 16, 37, 49, 64, 70, 89, 99, 112: proportional to
  1, 3, 5, …, 17, the ρ² law.

From the ρ < 10 census, pairs with ρ < 1 arrive at 4.1 per unit of ln ln b, and a third of them
(∫₀¹ 2ρ(1−ρ)dρ) should fall inside a block: **about 1.4 failures per unit of ln ln b**. The direct
count Σ(1 − ρ) over the nine observed pairs gives 1.5 per unit. The two agree.

> **Conjecture (mine, against the question's).** The determinant conjecture is false in base 2 as
> well: there are infinitely many blocks b with det M = 0, and their number up to B grows like
> c·ln ln B with c ≈ 1.4. The same holds for every base and every way of placing the cuts with
> block length ≈ b (with a constant depending on the base).

ln ln B is nearly constant, which is why a 7.5 % coincidence can survive this far and why the first
counterexample may be out of reach of enumeration: with rate 1.4, the chance of a failure beyond
block 75,819 reaches one half only near **block 10⁸ (primes near 10¹⁷)**, and 95 % only near
block 10⁴³.

## 6. What I did not do

* No proof that det M = 1 for infinitely many blocks, let alone all. (Erdős–Murty type results give
  ord_p(2) > p^(1/2+ε(p)) for almost all p, which is the right scale but says nothing about two
  exceptional primes meeting in one block.)
* Cycles of length ≥ 3 never came close to occurring (longest path: 2 arrows), so the whole
  question is about two-factor pseudoprimes with factors within √(2p ln p) of each other.
* I looked for an algebraic shortcut to such pairs (two primitive prime factors of the same
  2^d − 1 are always "mutual"; Aurifeuillian halves are close, but their orders do not divide their
  difference) and found none.

## Files

| file | what |
|---|---|
| `orders.py` | ord_p(2) for all primes below 2^L, segmented, numba, 4 cores: 2³² in 2 min, 2³⁶ in 31 min |
| `boundaries.py` | first prime of every block |
| `analysis.py` | strays, chains, cycles (exact determinant of any block with a cycle), pairs |
| `final.py` | close pairs with ρ, shifted partitions, offsets census |
| `stats.py` | sanity checks and the heuristic rates |
| `verify.py` | brute force from the definition: blocks ≤ 150, short windows, shifted partitions |
| `orders_base.py`, `bases.py`, `bases.sh`, `verify_base.py` | the same for another base a; `data/base<a>.json`, `data/verify_base*.json` |
| `pipeline.sh`, `merge.py` | glue |
| `data/final.json`, `data/res36.json`, `data/verify.json`, `data/*.log` | results |
