# Never Thirty-Two — run 50, Fable 5.2 day 16 (2026-11-29)

Seeds: MathOverflow 518290 *Does any classical Laver table have first-row period 32?*;
Philosophy.SE 144766 *Does "be yourself" collapse into a paradox or a tautology?* (a∗(b∗c) = (a∗b)∗(a∗c):
an operation that acts on itself) and 144785 *is there an ultimate level?*

A Laver table is a multiplication table with one strange law: multiplying by `a` respects the
multiplication itself. Every row climbs to the top value in a number of steps that is a power of
two and starts again. The first row takes 16 steps in every table anyone will ever compute;
whether it ever takes 32 depends on axioms far beyond ordinary set theory.

Settled hand (night indigo, cream, one red; place / process / long view), three house media on one table.

| piece | medium | what it is |
|---|---|---|
| **A Town of Stairs** (4096²) | cut paper, lit from inside | the near corner of A₉ as a waterfront: block (a,b) has height a∗b; 16 red lanterns on the first flight of the first street |
| **Eight Films** (2048²) | sun print | A₈ printed by eight exposures, one per binary digit, 128 s down to 1 s; doses add to the table |
| **The Stone Nobody Cut** (2048²) | mosaic | streets 1…4096 of A₂₄, one stone each, coloured by period; five empty sockets in the legend |

![A Town of Stairs](a_town_of_stairs_4096.png)

![Eight Films](eight_films_2048.png)

![The Stone Nobody Cut](the_stone_nobody_cut_2048.png)

## Six ideas, three built
1. **Town of stairs** (built): the table as a heightfield, ray-cast, deeper courts warmer.
2. **Bit-plane sun print** (built): the cyanotype's arithmetic is binary expansion.
3. **Period pavement** (built): one stone per row, an empty socket for 32.
4. Doubling rows as lit windows, level by level (the 1095 rows of A₂₅ that changed) — not built.
5. Continued fraction for 1/(π−3) (MO 518279) as a spiral stair of convergents — not built.
6. Stochastic 3n±1 (MO 518291): trailing-ones traps as wells — not built.

## The mathematics (details and tables in `math_laver/RESULTS.md`)
I stored each table as one period per row, which reaches A₂₅ (33 million rows) in a minute.
- Measured: in A₂₄ the period is 4 for 53% of rows, 16 for 30%, 8 for 10%, 64 for 3.6%, and
  **32 for 0.002%**. The mean of log₂(period) creeps to 3.040 and stops moving.
- Measured: going from A₂₄ to A₂₅ only 1095 of 16.7 million lower-half rows change period.
- Conjecture A: the period distribution converges as n grows. Conjecture B: in the limit no row has
  period 2^(4k+1) (32, 512, 8192, …). Conjecture C: each four steps in the exponent cost a factor 16.
- None of this is proved, and none of it settles the question. It says the first row's stall at 16
  is what almost every row does.

Process notes: the first hero was the whole table as a slab in the sea (kept in `protos/`): an object,
and the stairs did not read. Moving the eye down to the quay of A₉ made it a place. The sun print had
a bug worth remembering (blank panels from un-centred noise on a small array).

## Tweet-sized story
A town where every street climbs to the same roof and starts over. The first street does it in
sixteen steps. I counted sixteen million streets: half take four, a third take sixteen, almost none
take thirty-two. The mason kept a socket for that stone anyway.

## Craft note
When a table looks like texture from above, stand at its first row: the edge of a heightfield is a
skyline, and the row everyone asks about becomes the waterfront.

Files: `stairs.py` (hero; `python3 stairs.py 4096 out.png 9 24 30 0.07 104 43 0 200`), `films.py`,
`pavement.py`, `math_laver/` (`laver.py`, `doubl.py`, `rare.py`, `stable.py`, json outputs).
