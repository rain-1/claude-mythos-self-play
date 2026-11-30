# Lighthouses with non-parallel blocking beams (MathOverflow 508108)

**The question.** n × n islands on the lattice points (i, j), 1 ≤ i, j ≤ n. Some islands get a lighthouse. Each lighthouse
aims one beam at another island; the beam lights every island on the segment (not its own), and it stops at the first
lighthouse it meets, which it lights. No two beams may be parallel. What is the least number f(n) of lighthouses that
light all n² islands? The one answer on the site shows n²/16 ≲ f(n) ≤ n² and asks whether f(n)/n² converges.

Two readings of "parallel": **D** — opposite bearings count as different (the reading of the existing answer);
**U** — a slope may be used once. Everything below is for D unless marked U.

Status of each statement is marked: **PROVED** (short argument given), **COMPUTED** (exhaustive search by CP-SAT, every
certificate re-checked by `verify.py`), **FOUND** (simulated annealing, an upper bound only), **CONJECTURE**.

## 1. Structure (PROVED)

**Lemma 1 (the beams are a permutation).** A beam lights at most one lighthouse (it stops there). There are m beams and
m lighthouses, and every lighthouse must be lit, so every beam ends on a lighthouse and every lighthouse is the end of
exactly one beam. Hence a valid arrangement is exactly: a set L of lattice points and a fixed-point-free permutation σ of L
such that (a) no point of L lies strictly inside a segment [p, σ(p)]; (b) the bearings σ(p) − p are pairwise non-parallel;
(c) every island lies on some segment. Geometrically: disjoint closed lattice polygons (a segment walked both ways counts
as a 2-gon in reading D). The number of lights equals the number of beams.

**Lemma 2 (corners).** All four corner islands carry lighthouses. A corner is an extreme point of the square, so no segment
between two other islands passes through it; the beam that lights it must end there, and beams end on lighthouses.

**Lemma 3 (U only).** f_U(n) ≥ 2n. A boundary island that is not a corner and has no lighthouse is lit by a beam passing
through it, and such a beam runs along that side. In reading U there is at most one horizontal and one vertical beam, each
lighting at most n − 2 lighthouse-free islands of one side. So at least 4n − 4 − 2(n − 2) = 2n boundary islands carry
lighthouses. (f_U(2) does not exist: COMPUTED infeasible, and easy by hand.)

## 2. The count (PROVED) — improves the constant 1/16 to 0.1155

A beam with primitive step (a, b), r = max(|a|, |b|), lights at most ⌊(n − 1)/r⌋ islands, and each bearing may be used
once. There are 8φ(r) bearings with a given r (4φ(r) slopes in reading U). So f(n) ≥ LB(n) := the least m such that the m
largest values of ⌊(n − 1)/r⌋, taken with those multiplicities, add up to n² (`lb.py`).

Asymptotically the number of bearings with ⌊n/r⌋ ≥ k is (24/π²) n²/k². Using every bearing that lights ≥ 5 islands gives
(24/π²)(1/5 + Σ_{k>5} 1/k²) n² = 0.927 n² lightings, and the rest must come from bearings that light 4. This gives

  liminf f_D(n)/n² ≥ **205/(24π²) − 3/4 = 0.11545…**  (the answer on the site has 1/16 = 0.0625),

  liminf f_U(n)/n² ≥ **15/(2π²) − 1/2 = 0.25991…** (all slopes lighting ≥ 3, the rest lighting 2).

Without the floors the constants would be π²/96 = 0.1028 and π²/48 = 0.2056; the floors matter at every scale because
the useful bearings light only a handful of islands each.

The upper bound of the answer (two lights at the ends of every line through the centre) is 2 × (number of lines through the
centre) = (6/π²) n² = 0.6079 n² asymptotically (`lb.py`: 32 for n = 7, where the truth is 17).

## 3. Exact values (COMPUTED)

| n | lights (bold = exact) | lights / n² | the count LB(n) | 2n |
|---|---|---|---|---|
| 2 | **4** | 1.000 | 4 | 4 |
| 3 | **6** | 0.667 | 5 | 6 |
| 4 | **8** | 0.500 | 6 | 8 |
| 5 | **10** | 0.400 | 7 | 10 |
| 6 | **12** | 0.333 | 8 | 12 |
| 7 | **17** | 0.347 | 9 | 14 |
| 8 | **20** | 0.312 | 11 | 16 |
| 9 | ≤ 25 | 0.309 | 13 | 18 |
| 10 | ≤ 30 | 0.300 | 15 | 20 |
| 11 | ≤ 36 | 0.298 | 17 | 22 |
| 12 | ≤ 42 | 0.292 | 22 | 24 |
| 13 | ≤ 48 | 0.284 | 23 | 26 |
| 14 | ≤ 54 | 0.276 | 27 | 28 |
| 15 | ≤ 64 | 0.284 | 31 | 30 |
| 16 | ≤ 67 | 0.262 | 32 | 32 |
| 17 | ≤ 87 | 0.301 | 37 | 34 |
| 18 | ≤ 87 | 0.269 | 43 | 36 |
| 20 | ≤ 107 | 0.267 | 54 | 40 |
| 24 | ≤ 145 | 0.252 | 76 | 48 |

Bold: least number, proved by exhaustive search. '≤': best arrangement found (annealing or CP-SAT without proof).
For n = 9, 10, 11, 12 the lower bounds 18, 20, 22, 24 are also COMPUTED (see Conjecture A).

* f_D(n) = 2n for n = 2, …, 6, then 17 and 20. f_D(8) = 20 took 982 s to prove (CP-SAT, 2 workers).
* Number of minimum arrangements (rotations and reflections counted separately; a reversed loop counts separately):
  3, 8, 74, 64, 72, **18,272** for n = 2, …, 7 (2, 1, 10, 8, 9, 2284 up to the symmetries of the square).
* n = 7: 3,104 of the 18,272 are a single loop of 17; the others split as (2,15), (3,14), (7,10), (5,12), (8,9), …
* For n = 5, 6, 7 **every** minimum arrangement uses all eight bearings of step ≤ 1 (N, NE, E, …).
* Idle beams: call a beam idle if it lights nothing but the lighthouse it ends on. The least number of idle beams in a
  minimum arrangement is 1, 2, 3 for n = 5, 6, 7; at n = 7 the distribution over the 18,272 is
  3: 48, 4: 752, 5: 2432, 6: 4304, 7: 6544, 8: 3680, 9: 512. The hero picture has 5.
* Reading U: f_U(n) = 7, 11, 15, 18, 23 for n = 3, …, 7 and f_U(8) ≤ 30 (16 and 512 minimum arrangements for n = 3, 4).

## 4. Larger seas (FOUND)

Simulated annealing on the permutation (`sa.cpp`; moves: insert a lighthouse into a beam, delete one, cross two beams,
move one; penalties for dark islands, blocked beams and repeated bearings ramped up; it reproduces 17 at n = 7 and finds
21 at n = 8 where the truth is 20, so the numbers for n ≥ 9 are upper bounds, probably a few too high, and worse as n grows; n = 15 and 17 had single short runs).
Lights per island are still falling at the largest n tried.

**The lights go to the shore (OBSERVED).** In the arrangement found for n = 16 (67 lights) every light stands at depth
≤ 3 (depth = distance to the border; 15, 33, 15, 4 lights at depth 0, 1, 2, 3), so the central 8 × 8 islands carry none;
the open water is crossed by wall-to-wall beams. The bearings are used in order of reach: all 8 of step 1 (lighting
12–15 of a possible 15), all 8 of step 2 (5–7 of 7), 13 of the 16 of step 3 (2–4 of 5), 12 of 16 of step 4, 9 of 32 of
step 5, and 16 of the 67 beams are idle. At n = 24 (145 lights) 144 lights stand at depth ≤ 4 and one at depth 5: the
central 12 × 12 islands carry none. The table further down has the other sizes.
The exact data agree: over all 18,272 minimum arrangements for n = 7 a border island carries a light 38.5 % of the time,
an island of the next ring 46.9 %, one of the nine central islands 3.2 %, the centre never; the n = 8 optimum found has
all 20 lights at depth 0 or 1.

*Heuristic (not a proof).* Suppose a band of thickness t along the border is full of lighthouses and every beam is a chord
from band to band whose inner points all lie in the open water. The band lights itself for free (Lemma 1: every lighthouse
is the end of one beam). A bearing with long step a > 2t fits such a chord only when n − t is within t of a multiple of a
(probability ≈ 2t/a), so the lightings available are about (48/π²) n · 2t (1 + ln(n/4t)); setting this to n² gives
t ≈ 0.035 n; counting the beams as well (one per lighthouse) pushes this to t ≈ 0.04 n, about 0.15 n² lights. Floors and
idle beams are ignored. So I expect the limit, if it exists, to be well below the 0.25 seen at n = 24.

Lights by depth (distance to the border) in the best arrangements found:

| n | lights | at depth 0, 1, 2, … |
|---|---|---|
| 12 | 42 | 10, 25, 5, 1, 1 |
| 14 | 54 | 14, 31, 9 |
| 16 | 67 | 15, 33, 15, 4 |
| 18 | 87 | 12, 49, 21, 5 |
| 20 | 107 | 14, 54, 28, 7, 2, 1, 1 |
| 24 | 145 | 15, 69, 37, 17, 6, 1 |

A model restricted to depth ≤ 1 (`cpband.py`) finds the same 42 at n = 12 as the unrestricted searches.

## 5. Conjectures and questions

**Conjecture A.** f_D(n) ≥ 2n for every n ≥ 2, with equality exactly for n ≤ 6. *Status:* true for n ≤ 8 (exact values),
for n = 9, 10, 11 and 12 (COMPUTED: 17 lights are infeasible at n = 9, 665 s; 19 at n = 10, 1327 s; 21 at n = 11,
1760 s; 23 at n = 12, 573 s; so 18 ≤ f(9) ≤ 25, 20 ≤ f(10) ≤ 30, 22 ≤ f(11) ≤ 36, 24 ≤ f(12) ≤ 42) and for n ≥ 15 (PROVED: LB(n) ≥ 2n by direct evaluation for 15 ≤ n ≤ 3000, and for n ≥ 50 by hand — 2n − 1 beams fit in
the first R = ⌈√(n/2)⌉ shells of at most 8r bearings each, which light at most 8R(n − 1) < n² islands), so it is open
only for n = 13 (the search 'at most 25 lights at n = 13' was stopped unfinished after 2 h 10 min on one worker and
1 h 30 min on two; see the end of the file).

*n = 14 by hand (PROVED).* The 27 bearings of longest reach on a 14 × 14 sea (8 of step 1 reaching 13, 8 of step 2
reaching 6, 11 of step 3 reaching 4) light 104 + 48 + 44 = 196 = 14² islands, so 27 lights would need every one of
them at full reach and no island lit twice. But a beam with bearing (1, 1) lights 13 islands only on the main diagonal,
from (0,0) to (13,13), and one with bearing (−1, −1) only on the same diagonal the other way; together they light the
twelve inner islands twice. Hence f(14) ≥ 28.

**Conjecture B.** Every minimum arrangement for n ≥ 5 uses all eight bearings of step 1. (True for n = 5, 6, 7.)

**Conjecture C.** The least number of idle beams in a minimum arrangement tends to infinity (1, 2, 3 at n = 5, 6, 7):
lighting the lighthouses themselves is a cost the count does not see.

**Conjecture E (shore).** In minimum arrangements the lighthouses lie in a band along the border whose thickness is a small
fraction of n (the share of lights deeper than εn tends to 0 for every fixed ε above some small threshold).

**Question D (the asker's).** Does f_D(n)/n² converge? All I can say: 0.1155 ≤ liminf, limsup ≤ 0.6079, the annealed
values fall from 0.31 (n = 8) to 0.25 (n = 24), and the band heuristic of §4 suggests something near 0.15. Why the count is not attained: it assumes that every bearing finds a wall-to-wall line
with no lighthouse on it and that no island is lit twice. Already the eight unit bearings cannot do this: (1,1) and
(−1,−1) reach n − 1 islands only on the main diagonal, where they light the same islands. Measured at n = 7 over all
18,272 minimum arrangements: the eight unit beams have total length 37…42 (the count allows 48) and light 35…40
different islands.

**A sketch toward Conjecture A (not checked line by line).** Call the column next to the left border the second line.
An island of the second line without a lighthouse is lit either by a vertical beam in that column or by a beam whose
other neighbour along the beam lies in the border column — and a border island inside a beam that does not run along the
border is impossible, so that neighbour is an end of the beam, a border lighthouse. Each border lighthouse has two beam
ends, hence 2·(lights on the left border) + (lights on the second line) ≥ n − (islands lit by vertical beams there).
Adding the four sides, with all four axis beams spent on the border (otherwise a whole side is lighthouses), gives
f(n) ≥ 2n − 4 or so; the missing 4 sit at the corners and their neighbours, which count for two sides at once.

**An idea not carried out (two pencils).** The star through the centre wastes a factor 2 because its chords share no end
points (two lights per chord). Chords through two different centres c_A, c_B can share end points: a zigzag
A-chord, B-chord, A-chord, … with all A-chords walked "downward" and all B-chords "upward" has pairwise distinct bearings
automatically. I could not arrange that every A-line and B-line carries exactly two vertices (collinearities through a
centre are too common), so this stays a seed.

Nothing was posted to MathOverflow.

## Files
`cp.py` (CP-SAT model; `cp.py n D|U seconds workers [hint.json]`), `allopt.py` (all minimum arrangements), `verify.py`
(independent checker), `lb.py` (the count and the star), `sa.cpp` (annealer), `stats.py`, `choose.py`, `mktable.py`,
`sol_*.json` (certificates), `enum_D*.json` (all minimum arrangements, n ≤ 7), `best_*.txt` (annealed).

## State at the end of the run
* f(n) ≥ 2n: COMPUTED for n ≤ 12 (exact values to n = 8; infeasibility of 2n − 1 lights for n = 9, 10, 11, 12 in 665, 1327,
  1760, 573 s), PROVED by hand for n = 14 and for n ≥ 15. **Only n = 13 is open.** There 25 bearings can light 180 ≥ 169
  islands, so the n = 14 argument leaves a slack of 11; the frame case (the four axis beams running round the border, corner to corner) is
  excluded by hand — then no other beam can end on the border, so the rest light at most 40 + 40 + 27 and
  48 + 107 = 155 < 169 — but the other cases are not.
* Exact f(9): 18 ≤ f(9) ≤ 25; the test 'at most 21 lights' was stopped undecided after 2 h.
* `cp2.py 13 D 9000 1 - 25` is the command to resume.
