# Laver tables, one period per row — what was computed and what is only guessed

Seed: MathOverflow 518290, *Does any classical Laver table have first-row period 32?*
Nothing here answers that question. It is a census of **all** rows, made to see whether the
first row's stall at 16 is a private oddity or the local weather. It is the weather.

## Setting
`A_n` is the unique operation on {1,…,2ⁿ} with `a∗1 = a+1 (mod 2ⁿ)` and
`a∗(b∗c) = (a∗b)∗(a∗c)`. Row `a` climbs strictly to 2ⁿ in `p_n(a)` steps (a power of two) and
repeats. `laver.py` stores one period per row, filling rows from a = 2ⁿ−1 downward
(`a∗(b+1) = (a∗b)∗(a+1)` and `a∗b > a`), so the cost is S_n = Σ_a p_n(a), about 2.13ⁿ, not 4ⁿ.
Left self-distributivity was checked exhaustively on A_5; the first rows agree with the
published ones (period of row 1: 2,4,4,8,8,8,8,16 for n = 2..9, then 16 through n = 25).

## Checked facts (assertions in `laver.py`, all rows, n ≤ 19; the first is classical)
1. `p_n(a) ∈ {p_{n−1}(a), 2·p_{n−1}(a)}` for a ≤ 2ⁿ⁻¹, and `p_n(2ⁿ⁻¹ + a) = p_{n−1}(a)`.
2. So with D_n = number of rows a ≤ 2ⁿ⁻¹ whose period doubles from A_{n−1} to A_n,
   the mean of log₂ p over the rows of A_n satisfies m_n = m_{n−1} + D_n / 2ⁿ.
   A row doubles exactly when it has a landing at half height (2ⁿ⁻¹ is one of its values).

## Measured (exact counts, `doubl.py`, `rare.py`, `stable.py`)
D_n for n = 3..25:
3, 5, 11, 15, 22, 28, 47, 57, 74, 88, 126, 146, 179, 205, 297, 335, 398, 448, 583, 649, 756, 838, 1095.
Out of 16.7 million rows in the lower half of A_25, 1095 changed their period.

| n | share of rows with log₂ p ≡ 0, 1, 2, 3 (mod 4) | mean log₂ p |
|---|---|---|
| 9 | 0.2598, 0.0313, 0.5605, 0.1484 | 2.8867 |
| 12 | 0.3047, 0.0068, 0.5667, 0.1218 | 3.0017 |
| 16 | 0.3207, 0.00079, 0.5672, 0.1113 | 3.0348 |
| 20 | 0.3233, 0.00011, 0.5671, 0.1095 | 3.0396 |
| 24 | 0.3237, 0.000024, 0.5671, 0.1092 | 3.0401 |

Shares by period in A_25: 4 → 0.5294, 8 → 0.1019, 16 → 0.3020, 32 → 0.00002, 64 → 0.0355,
128 → 0.0068, 256 → 0.0204, 512 → 0.0000, 1024 → 0.0021, 2048 → 0.0004, 4096 → 0.0012, …
Each step of four in the exponent costs a factor close to 16.

In A_24, among the rows a < 2¹⁶ the exponents that occur are 2,3,4,6,7,8,10,11,12,14,15,16.
No row there has period 32, 512 or 8192. The smallest rows with those periods are
65550 (= 2¹⁶+14), 8323087 and 7340287. The class ≡ 1 (mod 4) is not forbidden, it is a corridor:
row 14 had period 32 in A_17 … A_20 and has 64 from A_21 on. In A_25, 7 rows left 16 for 32 while
62 left 32 for 64.

## Conjectures (measured only; I have no proof of any of them, and have not searched the literature properly)
- **A (a typical flight is short).** Σ D_n/2ⁿ converges; hence the distribution of log₂ p_n(a)
  over a uniform row converges, with mean 3.040… D_n looks sub-exponential
  (log D_n ≈ 1.6·√n fits 7 ≤ n ≤ 25, with a jump at every n ≡ 1 mod 4); any bound D_n = o(2ⁿ/n²) would do.
- **B (the quarter-empty ladder).** The limiting shares of the exponent classes 0,1,2,3 (mod 4)
  are (0.3237…, 0, 0.5671…, 0.1092…): asymptotically no row has period 2^(4k+1).
- **C (sixteen-fold echo).** π(2^(j+4)) / π(2^j) → 1/16 for the limiting shares π.
- B is the same phenomenon as the question: period 16 is a trap for almost every row that reaches it,
  not only for row 1, and 32 is where rows do not stay. That says nothing about whether row 1 ever
  leaves; under the large-cardinal axiom I3 it must (Laver), after more than astronomically many levels.

Whose theorems: the tables, their periods and fact 1 are Laver's and Drápal's; the stall of row 1
is Dougherty–Jech; the bound in the question is its author's. The census and A–C are this run's.
