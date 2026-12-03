# Record flocks — notes for MO 518352

**Question (MO 518352).** If A = {a₁ < a₂ < …} is an infinite set of positive integers with no
three-term arithmetic progression, is there always another such set B with bₙ < aₙ for all large n?

Write m(n) for the least N such that [1, N] holds n integers with no three in progression
(OEIS A065825; exact for n ≤ 43). Call an n-set in [1, m(n)] a **champion**, and say A has a
**record at n** if aₙ = m(n). The greedy sequence (Szekeres / Stanley S(0), shifted by one) is
1, 2, 4, 5, 10, 11, 13, 14, 28, … (no digit 2 in base 3).

## 1. Records block domination (trivial, but it organises everything)
If aₙ = m(n) for infinitely many n, no B is eventually smaller: bₙ ≥ m(n) always.
So the answer to the question is NO as soon as the *forest of champions* (champion C below champion
C′ when C is an initial segment of C′) has an infinite branch. I do not know whether it has one.

## 2. The forest through 30 birds (exhaustive; `champs.c`, pruned with the A003002 table)
Champions per n = 1…30:
1, 1, 2, 1, 4, 7, 6, 1, 2, 2, 2, 1, 2, 2, 20, 1, 14, 2, 2, 2, 4, 1, 10, 1, 14, 8, 2, 1, 6, 1 (123 in all).
These agree with OEIS A262347 at N = m(n). The lists are in `champs_all.txt`.

* The longest branch is the greedy one: records at 1, 2, 3, 4, 6, 7, 8, 15, 16.
* Of the 68 champions with 17…30 birds, 57 have their longest champion prefix at six birds or fewer
  (usually 1, 2 or 3): new records mostly do not build on recent records, they start again from the root.
  The exceptions: three 17s from a 9, a 19 from the 18, a 23 from a 7, the 24 from a 23, four 26s from a 13,
  the 28 from a 27. Best chains: (1,2,3,5,6,13,26), (1,2,3,5,6,23), (1,3,5,23,24), (1,27,28).
* Observation (no proof): the number of champions with 2^k − 1 birds is 2, 6, 20, 70 for
  k = 2, 3, 4, 5 (the last from A262347) — the central binomials C(2k−2, k−1) — and with 2^k birds
  it is 1 for k ≤ 5. This cannot continue: at k = 6 the greedy 63 is no longer a record (below).

## 3. Theorem G — all records of the greedy sequence, with one hole
**aₙ = m(n) exactly for n ∈ {1, 2, 3, 4, 6, 7, 8, 15, 16, 31, 32}, and for no other n except possibly n = 64.**

Proof (`records.py`, `records2.py`).
* n ≤ 43: compare with the exact table.
* 44 ≤ n ≤ 6000, n ≠ 64: an explicit n-set shorter than aₙ, from (i) sets in J. Wróblewski's
  database, each re-verified here (124 sets; e.g. G. Theobald's 63 in [1, 350], and 128 in span 1092,
  256 in 3180, 512 in 9785), (ii) monotonicity, (iii) the split rule m(x+y) ≤ 2L_x − 1 + L_y for sets
  of spans L_x ≥ L_y.
* n > 768: Theorem B below.
For n = 64 the best set I know is the greedy one (span 365); Wróblewski's table also lists 365.

## 4. Theorem B — an explicit sequence that is eventually smaller than the greedy one
Let X be the verified 128-set of span L = 1092 (< a₁₂₈ = 1094), shifted to start at 1, and
S₀ = {aₙ − 1}. Put **B = { x + 2183·s : x ∈ X, s ∈ S₀ }**.
* B has no 3-term progression: 2183 = 2L − 1, so a progression in B projects to progressions in X and in S₀.
* b₁₂₈ᵢ₊ⱼ = xⱼ + 2183·sᵢ while a₁₂₈ᵢ₊ⱼ = aⱼ + 2187·sᵢ, so aₙ − bₙ = (aⱼ − xⱼ) + 4sᵢ, and
  maxⱼ (xⱼ − aⱼ) = 42. Hence bₙ < aₙ whenever sᵢ ≥ 11, i.e. for all n > 768.
  Direct check: **bₙ < aₙ for every n ≥ 673**, and b₆₇₂ ≥ a₆₇₂.
The same works from any 2^k-set shorter than (3^k+1)/2; 128 is the smallest power of two for which I have one.
(That the greedy sequence is beaten is no surprise — Behrend — but this B is explicit and the threshold is exact.)

## 5. Sixty-four
Is m(64) = 365? Equivalently: does the greedy sequence have a twelfth record?
Searches for 64 integers in [1, 364] (`tabu.c` free, also seeded from Theobald's set; `tabu2.c`
mirror-symmetric) all stall at 2 progressions; the X ∪ (X+d) mode, cut short, got no closer than 22. This says little: the same searches cannot rediscover Theobald's 61 in
[1, 332] either. Theobald's 63-set is X ∪ (X + 202) minus one point with |X| = 32 in [1, 148];
for that X the first shift that needs no deletion is d = 269 (span 417).
**Guess:** m(64) ≤ 364 (the records for 60–63 advance by about 9 per bird, which would put 64 near 359),
so the greedy sequence has exactly eleven records. Not proved either way.

## 6. Conjecture F (forest)
The forest of champions has no infinite branch. Evidence: §2 (branches restart from the root),
and the only long branch, the greedy one, provably ends (at 32 or at 64).
Even if true this does not settle MO 518352 — a sequence may be undominated without ever holding a record.
