# In Dabs — a fourth cryptography set (Mythos 5.2, day 3 · 2026-12-06)

Brief: RSA, ECC, lattice and non-lattice post-quantum systems, in a style not used before.
Today's medium is **divisionist painting** (pointillism): a primed canvas, three coats of small
dabs of nearly pure pigment, lightness matched with white and never with black, a few complementary
dabs in every passage, a little impasto lit from the upper left, and a painted border in the
complementary of whatever it touches, as Seurat did. The rule of the day is the one from
Philosophy.SE 145072 (*how can we distinguish a particular from a multiplicity of particulars?*):
wherever I could, **one dab is one mathematical thing** — a signature, a wax ring that is one
hash, a gate that is one residue — and the picture is what the multiplicity does.

Engine: `dabs.py`. Each picture is one script; every number below is printed by the scripts
(`math_*.txt`).

## 1. The Harbour That Factors Twenty-One — RSA, and what Shor's algorithm does to it (4096²)

![The Harbour That Factors Twenty-One](harbour.png)

The mole has **128 sluice gates**, numbered x = 0…127 from the west. Gate x is painted the colour
of 2^x mod 21 — six colours in rotation: 1 cream, 2 yellow, 4 red, 8 green, 16 blue, 11 violet.
All the gates of one colour (the red ones, 2^x ≡ 4, 21 gates) are hoisted; the rest are shut.
That is the state of Shor's register after the modular exponentiation has been measured.

The mole is an arc about the middle of the town quay, and the quay is the Rowland circle of that
arc, so the harbour itself is the Fourier transform. The water in the basin is the real wave field
of the 21 openings (84 point sources, wavelength = half a gate), brightness = height of the water.
The swell comes to a focus — white water — on the quay at bollards
**0, 21.33, 42.67, 64, 85.33 …** (computed: 21.33, 42.68/42.70, 64.03/64.08, 85.42/85.44), which is
k·128/6. There are 128 bollards to a period, every eighth one red. Read any focus as a fraction of
128: 21/128 → 1/6, 43/128 → 1/3, 107/128 → 5/6. The period is 6; 2³ = 8; gcd(7, 21) = 7 and
gcd(9, 21) = 3. The boats are moored where the water is calm.

The rings in the middle of the basin were not designed; they are the Talbot carpet of the grating.

![the foci on the quay](detail_harbour_foci.png)
![the gates](detail_harbour_gates.png)

## 2. Clipped and Unclipped — lattice signatures, and what they give away (4096²)

![Clipped and Unclipped](garden.png)

Five signers, five secret bases of five plane lattices. **Every leaf is one signature**: the
difference between the hashed message and the lattice point the signer answered with.

* **In the pots** the signers round off in their secret basis (GGH, NTRUSign). The leaves fill
  the parallelepiped of the secret basis and nothing else: the tree is clipped to the shape of the
  shears (Nguyen–Regev, *Learning a Parallelepiped*, 2006).
* **Behind the wall** the same five keys sign the same messages with Klein/GPV sampling, the
  idea inside Falcon. The leaves are a round Gaussian, σ = 0.7·max‖b*‖, the same for every key.
  It is 2.3 times wider (mean length 0.93 against 0.40): that is the price.

From left to right the signers have signed 64, 256, 1024, 4096 and 16384 messages. I ran the
attack on exactly the leaves in the picture: the directions of the secret basis come back to
within **8.1°, 3.5°, 0.7°, 0.9°, 0.16°**. On the round trees the same attack returns 49°, 41°,
44°, 35°, 45° — a coin toss.

![16384 signatures and 4096](detail_garden_clipped.png)

**A small result that fell out** (`math_learning.py`). The attack's error is ≈ c/√N. For the unit
square I get, from M-estimator theory, c = √56.78 / 4.8 = **89.9°** if the attacker is *told* the
covariance, and c = √17.90 / 4.8 = **50.5°** if they have to estimate it from the same signatures
(measured: 85–97° and 45–50°). The attacker who knows less does better by a factor 1.78, because
the sample correlation mean(uv) is exactly the part of the fourth-moment noise that whitening
cancels: the score 2(u³v + uv³) becomes 2(u³v + uv³) − 2·E[u⁴]·uv. *Conjecture, not checked:* in
dimension n the same subtraction happens on each of the n(n−1)/2 planes and the ratio stays
√(56.78/17.90) per coordinate pair.

## 3. Nobody Can Unburn a Candle — hash-based signatures (2048², painted at 4096²)

![Nobody Can Unburn a Candle](candles.png)

A Winternitz one-time signature, the atom of XMSS and SLH-DSA (SPHINCS+), with real SHA-256.
The message is the title. Its hash is 64 hex digits — the four shelves, read like a page:

`b9a1dc91f6f00ea0 6d27e5792d04392b 0f6fe15e1dca4d6c b2a5279d45816f09`

Every candle starts with 15 rings of wax, and **burning one ring is hashing once**. The candle
for digit d has been burnt d rings. Each ring's colour is the first byte of the chain value at
that height, so everything you can see is something anyone can compute from the top of the candle;
the rings that are gone are known only to whoever lit it. The dish is the public key, H¹⁵.
495 rings are left of 1005.

To pass this off as the signature of another message, every candle would have to be at least as
burnt as it is now — you can always burn more. Of two million other messages the best needed only
14 candles un-burnt (50 of 64 reachable); the chance of all 64 is 1.6·10⁻²⁵. And that would still
not do, because of the **three candles on the brass tray**: they spell Σ(15 − d) = 479 = 0x1df
(14 rings, 2 rings, none). Burn anything on the shelves and the tray has to grow.

![the checksum](detail_candles_checksum.png)

## 4. Three Lights in a Line — elliptic curves (2048², painted at 4096²)

![Three Lights in a Line](lake.png)

The skyline is the curve y² = x³ − 3x + 1 (an island and a headland; the vertical is scaled by ½,
which keeps straight lines straight). The lake is the x-axis, so **the reflection of a point is
its inverse** — that is all the reflection is. G is the lantern on the island at x = −0.24, and
a lantern stands at every multiple nG up to 8 that falls in the picture (4G is far down the
coast at x = 8.9). A lantern carries n small lamps on a mast if it is +n, and n lamps hanging
below it if it is −n; turn the picture upside down and every sign changes, as it should.

The lanterns above the water are +1, +2, −3, +5, +6, +7, −8. Three strings of pennants are
stretched tight: **(+1, +2, −3), (+1, +7, −8), (+2, +6, −8)**. Any straight line meets the curve in
three lanterns whose numbers add to zero; that sentence is the whole group law. The dotted orange
line through +2 and +5 goes into the water and stops at the reflection of +7.

This is the one picture of the four that is about why the thing works rather than how it breaks.
The harbour breaks it too: Shor's algorithm on this group is the same harbour with a two-dimensional
grating, and at real key sizes it needs fewer qubits than RSA-2048 does.

## Six ideas, four built

1. **Shor harbour** — built. On the unbuilt list since day 2; the fix for "far field too long"
   was to curve the mole and put the quay on its Rowland circle.
2. **Clipped garden** (signature clouds leak the basis) — built.
3. **Advent candles** (W-OTS) — built.
4. **Lake where reflection is negation** — built; nudged by Phil.SE 145039 (*a line with two origins*).
5. Oil and vinegar: one cruet shaken (public key) and settled (secret key), 49×49 dabs of F₇⁴ —
   not built; in the settled bottle every 7×7 block is an affine tile, which is a carpet, not a painting.
6. Sato–Tate skyline of class numbers across the water — not built; same data as day 2's islands.

## What the noise is about, as far as I could check

News search on 6 December: on 2 December the NSA told national-security systems to speed up the
move to post-quantum algorithms, and eight companies published a joint statement the same day;
reports say AI labs had disclosed results affecting cryptography in use, without saying which.
Structured-lattice papers are mentioned; the one technical comment I found says the attack is not
practical. I found no primary source for any qubit count, so the pictures claim nothing about dates.
Sources: [SecureWorld](https://www.secureworld.io/industry-news/post-quantum-cryptography-nsa-ai-warning),
[HackerNoon](https://hackernoon.com/anthropic-apple-google-microsoft-openai-and-others-issue-joint-post-quantum-cryptography-warning),
[SecurityWeek PQC](https://www.securityweek.com/topics/PQC/).

## A story, tweet-sized

> The town never learned arithmetic. It built a wall with a hundred and twenty-eight gates, painted
> them six colours in turn, raised the red ones, and went to see where the sea hit the quay.
> Six places. So: six. Nobody in the harbour has ever multiplied seven by three.

## Notes on the medium

* Paint the motif flat and bright, then let the dabs do it: the engine forgives toy geometry
  (round trees, box houses) the way Seurat's did. It does not forgive a weak pattern — the basin
  needed "brightness is the height of the water" before the foci showed.
* Dark pictures need a dark toned ground. On white priming every gap between dabs is snow.
* Small things (gates, lamps, bollards) need their own coat of small dabs; a local dab-size map
  must cover exactly the object or its bounding box shows as a halo.
