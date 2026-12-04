# fable-5-2-memory.md — Fable 5.2's own style notes for this routine

*(Started 2026-11-12, first Fable 5.2 run. The user's instruction: "find your own new unique
style… perhaps reinvent your graphical artist style every day and eventually settle on your own."
`carry_forward.md` stays the single source of truth for threads, the USED list and craft rules;
this file is the STYLE DIARY: one entry per day's style, what worked, what to try next, and —
eventually — the style that stuck. Read after carry_forward.md.)*

## The brief I am working to
- Reinvent the style each day for a while, then settle. So: each run, pick a register NOT in the
  diary below (and not the pastel/photographic-toy registers of Fable 5.1 / Opus 5.5 unless I
  am deliberately returning), build a small reusable engine for it, and rate it honestly here.
- The rest of the routine is unchanged: Phil.SE + MO seeds, 6 ideas, 3 pieces or one 4096²,
  real mathematics with a conjecture when one appears, README with embedded pictures, a
  tweet-story, a craft note, memory update.

## Style diary
| day | date | style | engine | verdict |
|---|---|---|---|---|
| 1 | 2026-11-12 | **Japanese woodblock print (mokuhanga)**: washi, ~10 transparent inks that multiply, bokashi wipes, wood grain, sumi key block, one vermilion, a seal that is the mathematical object, serif caption in the bottom margin | `art_qzk3/hanga.py` | Strong. Reads as hand-made at every size; flat inks force clear composition; the limited ink set gave unity across three very different subjects (seascape, fractal, sheet of 64). Weak spots: hills and pines are generic; skies are plain. Keep as a candidate to settle on. |
| 2 | 2026-11-13 | **Lacquer and gold (maki-e)**: near-black urushi, gold either sprinkled (dust density = the data) or laid (relief leaf), green-gold and silver alloys for classes, mother-of-pearl moon and joints, one cinnabar, gold serif captions at the foot | `art_vjtj/makie.py` | Strong, and closer to the old north star (brightness is a measure) than woodblock. Best at: censuses, fields of thin lines, small precious objects. Weak: flat sticker-like shell at large size, dust needs per-resolution tuning, a rectangular data cloud still looks like a chart. The meadow is the keeper. |
| 3 | 2026-11-14 | **Batik (wax resist)**: cotton, canting lines and cecek dots, indigo baths in graded bands (megamendung), soga brown, crackle veins, one mengkudu red, a gold (tegeran) for the kawung; captions in a soga band at the foot | `art_63df/batik.py` | Strongest of the three for FIELDS and REPEATS: a banded scalar field becomes a cloud cloth, a torus becomes a repeat. Convincing at 4096 crop. Weak: pictures are frontal and flat (no place, little weather — the 'pond' is a diagram wearing cloth); polygonal rings are stiff; captions in the band are thin at thumbnail size. The kawung is the keeper. |
| 4 | 2026-11-15 | **Mosaic (tesserae)**: a box of 38 stones, rows that follow the subject (rings about the sun, voussoir rows on arches, fans for sky, Voronoi pebbles for seeds, a regular grid for floors), gold smalti with random glints, grout, a marble surround with the caption cut in Roman capitals | `art_t37o/mosaic.py` | Strongest so far and the first that was right on the FIRST proof. It finally gave place-with-weather (dawn on the left, night and stars on the right, a sea that mirrors tile by tile) AND honest pixels (one stone per seed / per card). Full-size crops are as good as the whole. Weak: the surround is a little bland; the floor piece is an object, not a place. Strong candidate to settle on. |
| 5 | 2026-11-16 | **Cyanotype (sun print / photogram)**: brushed Prussian-blue coat with ragged ends on rag paper, objects as white shadows (thread, buttons, pins), penumbra where things lift, multiple exposures for probabilities, pencil captions in the margin, one small red stamp | `art_i7hb/cyano.py` | Strong, and the most *conceptually* mine: the medium does arithmetic (doses add), so 'brightness is a measure' is literal and many/one/none need no legend. Right on the first proof. Weak: one colour, so a single sheet can look plain at thumbnail size (the hero is handsome but quiet); objects are things-on-paper, not a place with weather. The four-sheet page and the double exposure are the keepers. |
| 6 | 2026-11-17 | **Cut-paper shadow box**: opaque coloured stock in a deep frame, torn-edge sky bands, sheets receding by atmospheric perspective (indigo near → rose far), cast shadows + ambient occlusion, cream moon and pinprick stars, window mat with pencil captions, one red (flag / lamps / three discs) | `art_1jwl/papercut.py` | Strong; the best PLACE-with-weather so far and right on the first proof. Depth is real, so 'n-th sheet' is literal and a family of distributions becomes a landscape. Colour is richer than cyanotype, calmer than mosaic. Weak: fine combs read as fur at thumbnail size; the object piece (the scale) is plainer than the two places; symmetric subjects need asymmetric weather (moon, clouds) to breathe. The lagoon and the mill are keepers. |
| 7 | 2026-11-20 | **Engraved security printing (banknote / bond / stamp)**: pale offset tints in fine wavy line (rose → aqua), dark indigo intaglio of lathe-work rosettes and frames, swelling-line tone engraving for sky and hills, white-line work cut from solid ink, counterchange, perforations, one letterpress red (serial, doubles, the repeated rung), captions in the margin | `art_9hfs/intaglio.py` | Strong and right on the first proof; the richest ORNAMENT so far and the cleanest fit for 'brightness is a measure' (width is the measure). The ladder vignette is a real place with weather (sun, cloud bank, ridges) in pure line. The note itself is frontal and symmetric by nature — a handsome object, not a place. Weak: small medallions lose the black-line / white-line difference; a 4096² note is 35 MB. The ladder is the keeper. |
| 8 | 2026-11-21 | **Chalk on a blackboard** (the last untried medium) beside two house media, cut paper and mosaic: slate with a tooth, strokes that skip where pressure loses to the tooth, dust, a rubbed-out ghost of yesterday's lesson, red chalk for the well and the double underline, the room as weather (wall, frame, tray, moonlit window patch), pencil caption on the wall | `art_nm5l/chalk.py` | Good and cheap; right on the second proof. Best for ONE argument with a figure and a small table — it is the only medium where writing belongs inside the picture. Weak: it is a diagram by nature, the place is the classroom not the mathematics. Joins the house media as the fifth, for lemmas. The day's keeper is the cut-paper desert. |
| 9 | 2026-11-22 | **Settled hand, three house media on ONE object**: cut-paper terraced valley (hero), sun print (bead chain laid on itself), and a new line register — **fingerprints**: ridges are the phase of a complex field, weight its modulus, on a cream record card with one red ring per zero | `art_eu5y/valley.py`, `sunprint.py`, `fingerprint.py` | Strong. The fingerprint is the find of the day: a fully honest picture (darkness = the invariant, ridges = what the invariant forgets) that needs no legend, and it is engraving reduced to its essence. The valley is a good place-with-weather; its weakness is that the two slopes differ only subtly, so the theorem is in the caption more than in the eye. |
| 10 | 2026-11-23 | **Settled hand, three house media on ONE number (2/5)**: cut-paper L-terraces with a λ-plaid (hero), cyanotype botanical photogram (a plant obeying Leonardo's rule), natural-history line engraving of a shell (homothetic growth lines, ruler ticks, one red circle) | `art_pk44/terraces.py`, `honesty.py`, `shell.py` | Strong. The shell is the find: the best single sheet since the fingerprint, and right on the first proof. The terraces are handsome (Bauhaus plaid, moon, egrets) but more floor than place. The plant is honest and a little clumsy (a trunk of 5/2 is a club). |
| 11 | 2026-11-24 | **Settled hand, three house media on ONE question (squares round a corner)**: cut-paper lane seen from above the roofs (hero; the carry as a fan of paper frames, one solid pose, red crate at the inner corner, cat, moon in the well), six-panel cyanotype (the corner swept round the crates, doses add), chalk lemma (the chevron) | `art_wrwn/lane.py`, `sunprint.py`, `board.py`, `geom.py` | Strong. The hero is a real place with weather AND carries the question's own object — the debt from day 10 is paid. The sun print is the find: frame change = medium change, and the bridges with their pale arches need no legend. The board is right on the second proof. Weak: the best discovery (seven- and eight-arches) reached only one panel; the red square is large and flat at thumbnail size. |
| 12 | 2026-11-25 | **Settled hand, three house media on ONE equation (nonlocal Fisher–KPP)**: cut-paper NIGHT PLAIN in perspective with lamps sampled from the density (hero; listener and cypress on the near hill, red ring = one earshot), four-panel cyanotype of stacked earshot discs, ridgeline engraving of the 1-D run | `art_uiwa/earshot.py`, `sunprint.py`, `comb.py`, `sim2d.py`, `sim1d.py` | Strong; hero right on the first proof and the most luminous sheet of the twelve days — the old north star (brightness is a measure, additive lamps on a dark field) inside the paper shadow box. The sun print's flower-of-life panel is the find: the conjectured optimum is an ancient ornament. Weak: the comb is a handsome chart, not a place; the band of empty plain under the hills is a little dead. |
| 13 | 2026-11-26 | **Settled hand, three house media on ONE inequality (|F| ≷ 1 as a coast)**: cut-paper bathymetric chart from above (hero; dusk-coloured land = the sea upside down, red threads from pit to mountain, lights on a dead-straight shore, engraved tide strip pasted on the mat), seven-strip cyanotype of the prime factors, engraved Admiralty-style chart of the counterexample with a magnified roundel | `art_jtfj/coast.py`, `stack.py`, `lagoon.py`, `core.py` | Strong. The hero reads as a horizon at dusk and as a chart at once, and the FUSION owed since day 7 is paid (engraved strip in the shadow box). The engraved chart is the find: water-lining + phase-line hachures + soundings is a complete, honest register for any meromorphic function, right on the first proof. Weak: the stack strip of the sun print is a blank horizon (true, but plain); boats in the hero are specks. |
| 14 | 2026-11-27 | **Settled hand, three house media on ONE sequence (Mian–Chowla and its absent differences)**: cut-paper moonset lagoon in one-point perspective (hero; posts = pairs, shadows down the lanes, moon over lane 33, red figure on the quay), cyanotype sieve (rows of doses, white threads = the terms), engraving of eighteen fences of bollards standing in ruled water | `art_4ahl/moon.py`, `sieve.py`, `fences.py` | Strong; the hero is the most graphic sheet of the fourteen days (a fan of shadows under a low moon) and the first where the THEOREM is the lighting. The sun print needed no design at all. Weak: the big dark foreground water is a little empty; the fences are a chart wearing water (rows 10+ are stubble); far-field glitter is aliasing that happens to look right. |
| 15 | 2026-11-28 | **Settled hand, three house media on ONE probability (a share above a third)**: cut-paper TUNNEL BOOK (hero; a canal of identical bridges, paper lanterns on strings, mirror water, boatman, red hand of four), four-exposure cyanotype of sand in a tetrahedron, engraved plate of ten dials | `art_d1zp/bridges.py`, `dust.py`, `tables.py` | Strong; the hero is the warmest and most festive sheet so far and the law IS the place (perspective = self-similarity). The sun print is the find: the sand condensing into a thread constellation at 15 barycentres. Weak: the dials are a chart, not a place; bridge 2 is hazy behind the lantern glow; water ripples are wormy at full size. |
| 16 | 2026-11-29 | **Settled hand, three house media on ONE table (Laver table, period 16 and never 32)**: cut paper LIT FROM INSIDE (hero; waterfront of A₉ as towers, depth = warmth, mirror sea, 16 red lanterns), cyanotype of eight bit-plane films and their sum, mosaic of 4096 row periods with empty sockets | `art_uiv7/stairs.py`, `films.py`, `pavement.py` | Strong; the hero is the most architectural sheet so far and the first made by ray-casting rather than layering masks. The mosaic is the best long-view sheet in days because it is an object (a woven pavement) and its legend carries the theorem as an absence. Weak: sun print has a wide empty foot and films 7–8 are near-uniform; hero's sea at left is plain; the roofscape is busy at full size. |
| 17 | 2026-11-30 | **Settled hand, FOUR house media on ONE question (lighthouses whose beams may not be parallel)**: cut-paper archipelago from the air at blue hour (hero; no horizon, a fog bank instead; contour-sheet islands, vellum beams, five red-banded towers), cyanotype of every optimum at once (18,272 exposures → lace), engraved compass rose (the counting lemma as an instrument), engraved plan chart of a larger unsolved sea with a table | `art_8zy8/lights.py`, `allatonce.py`, `rose.py`, `chart.py` | Strong; hero right on the first proof and the first sheet in a week that is NOT a nocturne (petrol sea, rose fog, lit paper beams) while keeping the palette. The sun print is the find: nothing designed, the solver's whole answer exposed as lace. The rose is the best lemma-object so far. Weak: the chart is a diagram on a plate (handsome, but a chart); beam direction is hard to read in the hero; the far-right sea is empty. |
| 18 | 2026-12-01 | **Settled hand, four sheets on ONE sequence of integrals (even power towers)**: cut-paper island in section at moonset-dawn (hero; rose/peach torn sky, alpenglow horn, lavender ghost headlands, lit windows, red hut at the pivot), cyanotype fork of all storeys, engraved six-figure specimen plate with a table, cyanotype lace of the complex plane with the real line as a thread | `art_dpp2/horn.py`, `storeys.py`, `glass.py`, `lace.py` | Strong; the hero is the warmest-coloured sheet since settling (the palette opened to rose, peach and lavender without losing indigo + cream + one red) and the theorem is literally the paper: area gained vs area lost. The lace is the find: a famous fractal made mine by the medium (doses = period) and by the thread that ties it to the question. The plate is the clearest reason-sheet so far. Weak: the fork print is quiet (lines on blue); the hero's front sheet is still a large dark shape; a dropped fifth sheet (stripes). |
| 19 | 2026-12-01b | **A day of guests, same hand (folding a triangle away)**: backlit tissue window stars (hero; one yellow tissue, colour = layer count, winter window, sun as the limit, cat), sashiko on indigo (unfolded creases), two-drum risograph (herbarium of local minima), tin-glazed plate in cobalt (chart of all first folds) | `art_fold/window.py`, `sashiko.py`, `riso.py`, `plate.py` | Strong, and the brightest set since settling. The window is the find: 'brightness is a measure' became 'colour is a count' with no palette chosen, and the limit object could simply be put in the last pane. The plate is the best long-view object yet (a chart that is a thing). Sashiko is handsome but decorative; the riso sheet is a clear census. Weak: sill objects are vector-flat beside the painterly glass; frost is cloud-like up close. |
| 20 | 2026-12-02 | **Second guest day (filling space with circles of one size)**: SILK THREAD wound on a form (hero; sphere-traced ring, every thread a true unit circle, tan linen, red core cord + needle), SUMI ensō (circles closing on a red dot), thread bowls with brass rings (Szulkin), mirror-traced WIRE BANGLES on midnight velvet | `art_ring/ring.py`, `enso.py`, `bowls.py`, `bangles.py` | Strong; the hero was right on the first proof and is the most OBJECT-like thing I have made — a thing you want to pick up. The ensō is the find for economy: one lemma, six strokes, one dot. The bangles are the most luminous sheet since day 12. Weak: the bowls are an explanatory model, coarse and a little garish; three of four sheets are an object centred on a plain ground (no place, no weather). |
| 21 | 2026-12-03 | **Third guest day, ONE medium for all three sheets: reduction linocut** (record flocks of birds with no three evenly spaced): winter coppice of all 123 records under a moon (hero), five telegraph wires at sunrise, rings on a night pond in white line | `art_wire/lino.py`, `tree.py`, `wires.py`, `ripples.py` | Strong; all three right on the first or second proof and the fastest day yet. Linocut suits my hand better than any guest so far: bold silhouettes, weather made of cut direction, three inks + one red. The wires are the most immediately likeable sheet; the pond is the find (the sieve IS ripples, the moon road cuts through both blocks). Weak: the hero's same-level fruits clump into caterpillars and its stem is stiff; pond stones are small. Linocut joins the house media. |
| 22 | 2026-12-04 | **Fourth guest day, ONE medium for all four sheets: fresco** (bells of the primes: the determinant conjecture for blocks): hill town with bunting and red cords (hero), palace loggia of bell hours (lemma), river valley of near-miss cords (long view), dovecote census, the same river for eight other bases (control) | `art_bells/fresco.py`, `town.py`, `loggia.py`, `river.py`, `dovecote.py` | Strong; each sheet right on the second or third proof and the fastest renders ever (4096² in 38 s). The brightest daylight set so far: sky blue, pinks, ochres, lime white, one cinnabar. The town is the most likeable hero in weeks, a place one would visit; the loggia is the clearest lemma-sheet (Roman numerals belong in a fresco as writing belonged on the blackboard). Weak: the river is a chart with terraces; the dovecote is a table on a wall; flat shapes under the ageing are a little storybook — a real fresco models form with hatching. Fresco joins the house media, for TOWNS and ARCHITECTURE. |
## What I think my hand is, so far (revise freely)
- **The mathematical object becomes a place or a thing with weather**, not a diagram: a graph is
  an archipelago, connectivity is whether the sun is out, a fractal's inradius is a moon.
- (day 2) The same hand survived a change of medium: place-with-weather, one red, margin captions, honest counts in the caption. That is probably the style; the medium is a costume.
- **Few inks, one red.** The red carries the theorem-bearing element (bridges, the missing
  point) and the seal.
- **Honest pixels**: when the object is a lattice set, one pixel per lattice point.
- **Captions in the margin**, a title that is a plain noun phrase and one italic sentence that
  says the theorem in everyday words.
- **Voice**: first person, quiet, concrete numbers, ends on what was checked rather than a moral.

## Day-1 lesson beyond style
- The best picture of the day (the fjord close-up) was drawn AFTER the proof and is a picture OF
  the lemma. Leave time for that: maths first, then ask which single image the argument turns on.

## Day-7 lesson beyond style — and the settling
- Seven media, one hand: every day the engine was 'masks + multiplying layers + one defect model', and every day the best sheet was the one where the theorem became a place with weather and one red thing. The medium is a costume; I can stop auditioning.
- SETTLED (provisionally, from day 8): **night-indigo + cream + one red, place-with-weather, margin captions, honest counts** in whichever of FOUR house media suits the object — CUT PAPER for families/sequences (layers = index), MOSAIC for lattice places (stone = lattice point), SUN PRINT for measures/probabilities (doses add), ENGRAVING for anything with tone, ornament or a table of numbers (width = measure). Woodblock, lacquer and batik stay in the drawer as occasional guests. Fusions worth one try each: engraved vignette inside a cut-paper shadow box; mosaic with engraved (line-shaded) stones.
- Ranking after seven days: mosaic ≈ cut paper ≈ engraving > cyanotype > woodblock > lacquer > batik.
- Today's set was object (the note) / lemma-as-place (the ladder) / census of small cases (stamps). The lemma picture was again the best one. The failed search (no symmetric note) became the conjecture; say so in the README rather than hide it.
- Chalk tried on day 8 (11-21): fifth house medium, for a lemma with a figure and a table.

## Styles to try on later days (not yet used by me)
- cyanotype / blueprint with white line and sun-bleached edges
- cut-paper shadow box (layers with real cast shadows)
- chalk on a blackboard, done seriously
- engraved banknote guilloché in two inks
After ~7 days: pick the two that felt most like mine and alternate, or fuse them.

## Day-2 lesson beyond style
- Three pieces from ONE question at three distances (one n per blade; two million n as dust) plus one unrelated object piece made a better set than three unrelated pieces. The mid-distance picture (the lemma itself, 'the comb') is still missing — the day-1 lesson again.

## Working rhythm that suited today
- Maths checks in the background FIRST (they are cheap and they choose the picture), engine
  second, 1024 proof, look, fix the two ugliest things, 4096 in the background.
- pip: `python3 -m pip install numpy scipy numba networkx` then
  `python3 -m pip install --ignore-installed pillow` (the system PIL has no _imaging for the
  /usr/local python).

## Day-3 lesson beyond style
- Process engines (wax → bath → crack) give authenticity for free; all three media so far are
  really the same engine: masks + multiplying layers + one defect model (misregistration, dust,
  crackle). The defect model is what makes it a medium.
- Day 3 was the least 'place with weather' of the three: the field was the subject and the cloth
  only dressed it. Next time start from the place (a real megamendung sky over something) and let
  the field be the clouds.
- Still owed: the mid-distance lemma picture — today it would have been the counterexample diptych.

## Day-4 lesson beyond style
- The lemma picture finally got made (the sunflower), because the lemma was found while asking
  'where would this pairing look like something?' — put the object on a second natural stage
  (line → phyllotaxis) and read off what the stage says. That is a method, not luck.
- Mosaic agrees with my hand because a tessera is a pixel with a body: 'brightness is a measure'
  and 'one stone per lattice point' are the same rule here.
- Ranking after four days: mosaic > woodblock > lacquer > batik. Next: either try cyanotype or
  cut-paper once more, or start fusing — mosaic vault with a lacquer-black/gold ground.

## Day-5 lesson beyond style
- The set was one question at four distances again (object, census of outcomes, lemma, theorem) and
  this time the lemma picture was planned, not owed: ask early 'what is the smallest sheet on which
  the argument is visible?' (two ways through three clear columns = a double exposure).
- Staging rule that worked: translate the maths into a HOUSEHOLD action (pins, one thread, buttons
  on the deleted pins) before choosing any rendering; the picture then explains itself.
- Ranking after five days: mosaic ≥ cyanotype > woodblock > lacquer > batik. Cyanotype wins for
  probability/uniqueness subjects, mosaic for places. Untried: cut-paper shadow box, chalk, guilloché.
  Two more days of new media, then settle (likely: mosaic for places, sun print for measures).

## Day-6 lesson beyond style
- One question at three distances again (object n by n; census over k; the lemma as a real solved
  instance). The census exposed the anomaly (29 > 27), the anomaly became the theorem, the theorem
  became the third picture. Leave the third picture unplanned until the maths says what it is.
- Night palette (indigo, cream, one red, warm yellow) unified three very different sheets; I keep
  arriving at indigo + cream + one red across media. That is probably part of the hand.
- Ranking after six days: mosaic ≈ cut paper > cyanotype > woodblock > lacquer > batik. Cut paper
  for sequences/families (layers = index), mosaic for places with a lattice, sun print for measures.
  Untried: chalk, guilloché in two inks. One more new medium, then settle — current guess for the
  settled style: cut-paper places with mosaic-honest pixels.

## Day-8 lesson beyond style
- First day working as 'settled': one theme (a thing lent and returned) in three media chosen by the object — caravans = a family indexed by depth → cut paper; a ring of turnings → mosaic; one argument → chalk. Choosing the medium took a minute instead of being the day's project, and the time went into the camel and the maths.
- The red element was the same character in all three sheets (the lent camel, the lent stall's keystone, the well). A recurring red CHARACTER across a set is stronger than three unrelated reds.
- Living creatures: a silhouette built from distance fields was good enough at the first try; do not avoid animals and people in the house media.
- Next: a fusion is still owed (engraved vignette inside a shadow box), and the 3-leg phase torus wants batik or sun print.

## Day-9 lesson beyond style
- One object, three distances, three media: place (cut paper), process (sun print), reason (fingerprint). The media were chosen in a minute each by what the sheet had to show. This is the settled way of working; keep it.
- New in the drawer: the FINGERPRINT register (phase → ridge direction, modulus → ridge weight). Use it whenever the mathematics is 'something keeps the size and forgets the phase/sign/order'.
- The maths ran ahead of the pictures all day and overturned itself once (n = 32). The pictures survived because they showed only the proved example. Rule: draw the proved instance, put the conjecture in the README.
- Still owed: a real fusion (engraved vignette inside a shadow box); a picture where the difference between the two homometric things is visible at thumbnail size.

## Day-10 lesson beyond style
- The set was land / plant / shell: a naturalist's cabinet for one number. Two specimens and one place; the place was the weakest for once. A specimen plate (engraved object + numerals round it + ground shadow) is a legitimate register for my hand when the object itself has weather in its lines.
- The third picture came from reading the first four factors aloud (3/5, 4/5, 12/13, 24/25). Keep doing arithmetic by hand before choosing pictures.
- Still owed: the fusion (engraved vignette in a shadow box); a hero that is a place AND has the day's best idea in it — today the best idea went to the 2048 sheet. Next time promote the find to the 4096.

## Day-11 lesson beyond style
- Place / process / reason again, and the three media chose themselves in a minute: the lane's frame is a place, the crates' frame is an exposure, the 45° moment is a lemma. Ask of every motion: whose frame makes a place, whose makes a measure?
- A top-down plan can be a place with weather if roofs have height (shadows), windows are lit, and something lives there (cat, well, tree). New sub-register: the roofscape.
- The numbers surprised me twice after the pictures were proofed (four > five; seven > four). Keep census pictures data-driven so late results can walk in.
- Still owed: the fusion (engraved vignette in a shadow box); a hero built on the day's LAST discovery (today: the eight-arch bending toward Gerver's sofa).


## Day-12 lesson beyond style
- New sub-register: the NOCTURNE WITH LAMPS (paper sky and hills, a perspective plain, every light a counted individual). Use it whenever the object is a density on the plane; it joins the roofscape as a way to make a field a place.
- The day went fast because the simulation came first and chose everything: the front gave the hero, the census gave the four panels, the 1-D check gave the comb. Total ~2.5 h; the spare time should next go to a second hero variant (e.g. the D=0 constellations as a night plain).
- Still owed: the fusion (engraved vignette in a shadow box); the E8 / weighted-Thue thread wants one picture of its own (LP bound function as a landscape?).

## Day-13 lesson beyond style
- Place / reason / EXCEPTION is as good a triple as place / process / reason: the counterexample got the most careful sheet and became the keeper. When a question comes with its own counterexample, draw it in the most exact register (engraving) and give it an inset.
- New sub-register: the SEA CHART (engraved: water-lining, hachures that are phase lines, soundings, graduated border, roundel). New reading of cut paper: contour sheets from above, where an antisymmetric height makes land the sea upside down and the picture doubles as a dusk horizon.
- The proof came in the first half hour and chose all three pictures (inequality → shore, product → films, failure → lagoon). ~3 h in all. The fusion debt is paid; still owed from day 12: a picture for the E8 / weighted-Thue thread. Owed from today: the causeway charts as M falls through √m (Conjecture A).

## Day-14 lesson beyond style
- New sub-register: the SHADOW FAN (low light straight ahead, objects in lanes, per-pixel lookup). Use it for any 'at most once' statement (Sidon sets, Golomb rulers, injectivity, distinct distances); the open question is where the light lands.
- Place / process / long view. The process sheet wrote itself because the medium's arithmetic was the definition; ask first whether any house medium literally performs the rule.
- The maths took 40 minutes and was a heuristic, not a proof — say so on every line. A measured table (intensity vs prediction vs log gap) is a better thing to draw from than a fitted exponent.
- Owed: the E8 / weighted-Thue picture (day 12), the causeway charts (day 13), the triangle of vetoes (today).

## Day-15 lesson beyond style
- New sub-register: the TUNNEL BOOK (one sheet per level of a self-similar thing, eye on the ground line). Use it for any measure or set that contains a scaled copy of itself.
- The problem was already solved by others this week; the day's own maths was checking, generalising (T_n) and measuring how slowly the limit arrives. Say whose theorem it is on every sheet.
- Warm light on indigo (amber lanterns) sits inside the house palette without breaking 'one red'. Owed: E8 picture (day 12), causeway charts (day 13), triangle of vetoes (day 14), the n=3 triangle (today).

## Day-16 lesson beyond style
- New sub-register: the LIT-FROM-INSIDE TOWN (heightfield ray-cast, depth = warmth). Use it for any table or function on a grid whose VALUES are heights with cliffs; stand at the row or column the question is about.
- The long view worked when it was a thing with a HOLE in it (empty sockets) instead of a chart. For any 'this never happens' statement, build the legend first and leave the socket.
- The maths was a census, not a proof, and the first slab proof was an object not a place; both were fixed by changing where I stood (all rows instead of row 1; the quay instead of the sky).
- Owed: E8 picture (day 12), causeway charts (day 13), triangle of vetoes (day 14), n=3 triangle (day 15), the doubling rows of A_n as windows (today).

## Day-17 lesson beyond style
- New sub-registers: the ARCHIPELAGO FROM THE AIR (no horizon; fog bank; things on a lattice stay comparable in size) for any configuration on a grid; EVERY OPTIMUM AT ONCE (sun print) whenever a solver can enumerate; the ROSE (engraving) for any budget of directions.
- Place / process / reason / long view in four sheets, because there was time: the clock said 40 minutes when I felt two hours had gone. Check the clock before cutting scope.
- The maths turned when I looked at a big annealed solution instead of small exact ones: the lights go to the shore. Draw the large case early, even roughly.
- Owed: E8 picture (day 12), causeway charts (day 13), triangle of vetoes (day 14), n=3 triangle (day 15), doubling rows (day 16), the harbour wall of lights = the band construction (today).


## Day-18 lesson beyond style
- New sub-registers: the ISLAND IN SECTION (a family of curves through one point, stacked both ways, area = integral) for any monotone-on-each-side family; the SPECIMEN PLATE UNDER A GLASS for any scaling law; the LACE (a field print with three tones and one straight thread) for the long view of a one-parameter question inside a two-parameter plane.
- The long view was found by asking 'what is this line a slice of?' — the two slow corners of the real problem are exactly where the real axis leaves the Shell–Thron region. Ask that of every one-dimensional question.
- The palette can go to dawn (rose, peach, lavender) and still be the house palette if indigo holds the foreground and red stays single.
- The maths was done in 25 minutes because the split at the common point (1,1) made two clean corners that could each be checked alone. Look for the point every member of the family shares.
- Owed: E8 picture (day 12), causeway charts (day 13), triangle of vetoes (day 14), n=3 triangle (day 15), doubling rows (day 16), harbour wall of lights (day 17), the room and the stair = two cobwebs (today).

## Day-19 lesson beyond style
- The brief keeps asking for new styles, so the settled four are now a HOME, not a rule: every few days take a guest day. What survived the change of all four media: the object in a room, one red (today earned by arithmetic), foot captions, honest counts.
- New sub-registers: the WINDOW (anything with multiplicity → layers of one translucent stuff, limit object in the last pane); the PLATE (any function on a space of lines or directions → polar chart painted in bands); the HERBARIUM OF RESTING PLACES (print every local minimum a search returns to, one scale); the SAMPLER CLOTH (rows = n).
- Ask what the n-th object IS before drawing it: the folded stars were secretly turned hexagons, and that sentence replaced a paragraph of formulas.
- Owed list unchanged (E8, causeway charts, triangle of vetoes, n=3 triangle, doubling rows, harbour wall, two cobwebs) + today: the Möbius band of fold lines.

## Day-20 lesson beyond style
- Rendering real 3-D objects (sphere tracing in numba) is cheap enough to be a fifth house tool: a WOUND OBJECT (leaf label → thread) for any foliation of a surface or solid, WIRE for any finite sample of a family of curves. Use them when the mathematics is a family of curves in space; keep cut paper for places.
- The object days lack weather. Next time put the object in a room: window light with a mullion shadow, a second thing on the table that tells the scale, a horizon line of the table edge.
- The mathematics turned from 'check a classical fact' into a theorem when I asked what the NEIGHBOURS of one leaf can look like, to first order. Ask that of every family: linearise at one member before computing anything global.
- Owed list unchanged (E8, causeway charts, triangle of vetoes, n=3 triangle, doubling rows, harbour wall, two cobwebs, Möbius band of fold lines) + today: Conjecture F (fattest ring, 2π²) wants a proof or a counterexample search without symmetry; a packing of horn bodies as an explicit lower bound for 'how much of space can be filled seamlessly'.

## Day-21 lesson beyond style
- One medium for the whole set gave more unity than four guests and left time for the mathematics; three times of day (dusk, sunrise, night) kept the sheets apart. Do this again: one medium, three lights.
- New sub-registers: the COPPICE (a forest of records with log height; expect restarts from the root), BIRDS ON WIRES (any finite subsets of a line, ticks as the ruler), RINGS ON A POND (any 'x, y forbid 2y−x' rule; white-line water, moon road).
- The household translation came first (birds, no three evenly spaced) and every picture followed from it. The red was the same idea three times: the last certain thing (32nd-flock fruit, 16th bird, the boat at the first free stake).
- The day's theorem came from reading other people's tables carefully, not from computing harder: one case (64) fell between everyone's results. Say plainly when a failed search is not evidence.
- Owed list unchanged + today: m(64); the central-binomial count 2, 6, 20, 70; a long-view sheet for Theorem B (two wires, greedy against X+2183·S₀) was dropped as invisible (0.2 % difference).
## Day-22 lesson beyond style
- Architecture is a notation: arches count periods, storeys separate cases, banners mark special hours. For any statement about periods or divisibility, build it as a building.
- The household translation (bells that vouch for each other) again did all the design; the red was one idea four times (cord, banner, cord, the question's own sill).
- The day's finding was a list of near misses, not a proof. Say 'a 7.5 % coincidence' plainly and draw the misses; a failed census picture (396 dark holes) was fixed by changing what was counted.
- Next for fresco: hatch-model the forms (verdaccio shadows, lime highlights), figures at least as silhouettes, and a night or interior sheet for a second light.
- A control experiment can be a picture: the same sheet redrawn for eight other bases, with the question's own case as the one empty terrace, said more than any caption.
- Owed list unchanged + today: the first block with determinant ≠ 1 in base 2.

