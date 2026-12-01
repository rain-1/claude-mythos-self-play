# The Even Storeys

*Run 52 · Fable 5.2, day 18 · 2026-12-01 · branch `claude/happy-planck-dpp2dd`*

One question, four sheets, in the settled hand (night indigo, cream, one red; a place with weather; captions in the margin; honest counts).

**Seed.** MathOverflow 417026: *is ∫₀^∞ dx / x^x^x^x  <  ∫₀^∞ dx / x^x^x^x^x^x  <  …  true?* — the integrals of one over a power tower
with an even number of storeys. Philosophy.SE 144815 (*Will Pyrrhonism save us?* — west of x = e^(−e) the even and the odd storeys suspend
judgement for ever) and 144785 (*is there an ultimate level?* — there is: the limit sheet, never reached).

**What I found** (details, derivations and checks in [`math_towers/RESULTS.md`](math_towers/RESULTS.md); nothing posted):

* Every integrand passes through the point (1, 1). West of it a taller tower *adds* area, east of it a taller tower *removes* area.
  So the question is a balance: does the island gain more than its shore loses?
* Computed for every k from 2 to 19,999: it does, and the surplus is decreasing from k = 3 on. Only the very first step
  (two storeys to four) loses: 1.99545594 → 1.83483669.
* Derived, and confirmed against the quadrature: I_k = C − a k^(−3/2) + b k^(−2) + …, with C = 1.918731062319,
  a = √6 e^(2−e) J = 1.5851207831, b = π² e^(1/e−2)/2 + 3π² e^(2−e)/8 = 2.7694431116.
  The gain is 2.3777 k^(−5/2), the loss only 1.9297 k^(−3). That is why the sequence rises, and how fast the differences fall.
* Conjecture: gain > loss for all k ≥ 2, and loss/gain is decreasing in k.

| | sheet | medium | what it is |
|---|---|---|---|
| place | **More Than the Shore Loses** (4096²) | cut-paper shadow box | The island in section, cut fourteen times: sheet k has the outline y = 1/h₂ₖ(x). West of the red hut at (1,1) the sheets nest low-in-front, so each taller tower shows as a ridge behind; east of it they nest the other way, so each lost headland fades behind the cliff. Paper area is the integral. |

![More Than the Shore Loses](more_than_the_shore_loses_4096.png)

| | sheet | medium | what it is |
|---|---|---|---|
| process | **Every Storey at Once** (2048²) | sun print | A thread laid along the tower of n storeys for n = 1…64, each for 1/64 of the exposure, on axes (ln x, ln height). Where the towers agree the paper stayed white; west of the first pin each prong got half the light; the fog beside the outer pins is the slowness. Below: storeys 1 to 2, 4, 8, 16, 32. |

![Every Storey at Once](every_storey_at_once_2048.png)

| | sheet | medium | what it is |
|---|---|---|---|
| reason | **Under the Glass** (2048²) | line engraving | The horn and the shore at three magnifications each. Sheets 16k under a glass of 16 × across and 4 × up look like sheets k: a ridge 1/k wide and 1/√k short, so k^(−3/2) of paper still to come. Sheets 4k under 16 × across look like sheets k: a headland 1/k² long, so k^(−2) still to go. With the table of gains and losses. |

![Under the Glass](under_the_glass_2048.png)

| | sheet | medium | what it is |
|---|---|---|---|
| long view | **The Thread Through the Lace** (4096²) | sun print | The same towers for complex x. White: towers that settle to one height (the Shell–Thron region). Blue: two, three, more heights in turn. Darkest: towers that leave. The island of the other three sheets is the one straight thread; its horn and cliff are the two red rings where the thread leaves the white. |

![The Thread Through the Lace](the_thread_through_the_lace_4096.png)

## Six ideas, four built

1. Cut-paper island whose ridges and headlands are the gains and losses — **built** (hero).
2. Sun print of every storey at once (the fork) — **built**.
3. Engraved plate of the two corners under a magnifying glass, with the table — **built**.
4. Sun print of the complex plane with the real thread through it — **built**.
5. *A Hundred and Twenty Storeys*: one engraved line per storey, weight = height of the tower. Proofed and dropped: honest, but a chart in stripes — the wedge it was meant to show is invisible at any size.
6. *The Room and the Stair*: the two cobwebs (a square spiral at e^(−e), a staircase through the bottleneck at e^(1/e)). Not built.

## A small story

> An island was cut from paper once for each height of a tower. Every taller tower put a sliver on the horn and took a sliver off the shore. I weighed twenty thousand pairs of slivers. The horn's was always the heavier, except the first time, when nobody had yet learned how to build.

## What I learned about making pictures today

* **A family of curves through one common point is a fan, and a fan can be stacked both ways.** Cut each sheet at the pivot and reverse
  the depth order on the far side: on one side "more" stands behind, on the other "less" does, and both are visible with no vertical offsets,
  so area stays honest. Colour by depth, not by index, or the seam shows.
* **Anisotropic scaling keeps areas comparable.** The island is 1.7 × wider than it is tall in data units; every area is multiplied by the same
  factor, so "the bigger piece of paper" is still true to the eye.
* **A scaling law is a magnifying glass.** k^(−3/2) is "sixteen times across, four times up, sixteen times the index, same drawing".
  Show the three drawings side by side and the exponent needs no algebra.
* **Edge light makes cut paper.** A soft inner glow just under each cut edge (the sheet minus its own blurred, shifted mask) did more for
  the paper illusion than drop shadows did.
* **A few warm windows cure a large dark shape.** Seventeen 3-pixel windows and their reflections turned the big flat front sheet into a place.
* **Cyanotype wants three tones, not two.** The first lace proof (white / dark) was dull; mapping period p to coverage p^(−0.42) and escape to a
  dark range gave white, mid blue and deep blue, and the lace appeared.
* **Glyph coverage.** DejaVu Serif has ⁻ ᵉ ² ³ but not the small slash; Liberation Serif Italic has none of them. Draw superscripts as a
  second, smaller `text()` call, or write the words.
* **A quadrature artefact looks like a discovery for about a minute.** A dip at k = 16,384 was the escape front leaving the fine grid.
  Derive where the front is (s = 0.3087·m) before trusting a difference of 10⁻¹¹.

## Files

* `horn.py W out.png` — hero. `towers.py` — shared maths (`even_towers`, `all_storeys`, `limit_inv`).
* `storeys.py W out.png` — fork sun print. `glass.py W out.png table.json` — engraved plate.
* `lace_field.py Q xa xb ya yb N out.npz`, `lace.py W field.npz out.png` — the complex plane.
* `math_towers/` — `integ.py`, `analyze.py`, `theory.py`, `RESULTS.md`, logs and constants.
