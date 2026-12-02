# Filling space with circles of one size — notes for MO 518342

**The question** (MathOverflow 518342, after J. D. Hamkins): is there, for some n, a *Borel*
decomposition of ℝⁿ into isometric copies of S¹ (unit circles)? With the axiom of choice ℝ³ is a
union of disjoint unit circles (Conway–Croft; Jonsson–Wästlund); Szulkin (1983) gave an explicit
decomposition of ℝ³ into circles of *unequal* radii. I do not answer the question. What follows
is what I could prove or compute in an hour about the **seamless** part of any such decomposition:
open sets on which the circles vary C¹. Nothing here was posted anywhere.

Status words: PROVED = a complete short argument is given below. CHECKED = numerical only.

## 1. The fat ring (PROVED, classical ingredients; CHECKED in `check.py`)
Let C be a unit circle in ℝ³ and H = {x : dist(x, C) < 1} (the open horn-torus body, volume 2π²).
For 0 < t < 1 the torus dist = t has major radius 1 and tube radius t, and its Villarceau
circles have radius equal to the major radius, i.e. **1, for every t**. One family of them on each
torus, plus C itself, is a partition of H into unit circles. Explicitly, with C in the xy-plane,

    p(θ) = R_z(α) · ( √(1−t²) cos θ,  t + sin θ,  t cos θ ),      0 ≤ t < 1,  α, θ ∈ [0, 2π)

and the fibre through a point with torus coordinates (t, u, v) has label
α = u − atan2(t + cos v, √(1−t²) sin v). `check.py`: curves are planar unit circles to 2e-14,
the label is constant on each to 1e-13, every sampled point of H lies on its own fibre, and 400
random pairs of fibres all have Gauss linking number 1.0000.

## 2. Every two circles are linked (PROVED; CHECKED in `linked.py`)
**Theorem L.** Let U ⊂ ℝ³ be open and connected, and suppose U is C¹-foliated by unit circles
(i.e. there is a C¹ diffeomorphism B × S¹ → U, B a surface, each {b} × S¹ going to a unit circle).
Then every two leaves have linking number ±1.

*Proof.* Fix a leaf K = {(cos θ, sin θ, 0)}. Nearby leaves are g·K with g near the identity in
SE(3); to first order g is a translation v plus a rotation vector w, and the push-off of K, read
in the normal plane of K at θ (radial, axial), is

    J(θ) = ( v_∥ · r̂(θ) ,  v_z + w_x sin θ − w_y cos θ ).

The first component is a pure first harmonic; the second is a constant plus a first harmonic. So
J traces an ellipse centred at (0, v_z); the neighbour is linked with K iff 0 is inside it, which
happens iff |v_z| |v_∥| < |w_∥ · v_∥|. Because the parametrisation is a diffeomorphism, for each
tangent direction d ≠ 0 at b the field J_d has no zero. The directions form a 2-plane S, and
v_z is linear on S, so some d ≠ 0 has v_z = 0. For that d the ellipse is centred at the origin
and, having no zero, winds once: that neighbour is linked. The winding number of J_d cannot change
on the connected set S∖{0} (it could only change through a zero), so all near neighbours are
linked. Linking number is locally constant on pairs of distinct leaves, and the set of such pairs
is connected (B is a connected surface). ∎

`linked.py`: 3,693 random small rigid motions; the rule "linked iff |v_z||v_∥| < |w_∥·v_∥|"
agrees with the exact linking number in all but one case, which sits within O(ε) of the wall.

**Corollary 1 (no parallel stacks).** Unit circles cannot fill an open set as a 2-parameter
family of pairwise unlinked circles. This is exactly what unequal circles do on Szulkin's spheres
(latitudes), and it is why the equal-radius problem is harder.

**Corollary 2 (a seamless piece is small).** If K is a leaf, every other leaf is linked with K and
so crosses the flat unit disc spanned by K. Hence U lies within distance 2 of that disc:
diam U ≤ 6 and vol U ≤ vol N₂(unit disc) = 4π + 4π² + 32π/3 ≈ 85.56.
*So any decomposition of ℝ³ into unit circles, Borel or not, has a seam within 6 units of every
point*: it cannot be C¹ on any open connected set of diameter more than 6.

(That ℝ³ has no globally continuous such decomposition is older and softer: a foliation by
circles of bounded length is a Seifert fibration by Epstein's theorem, and ℝ³ has none.)

## 3. Two special cases with complete answers
**Straight columns do not exist (PROVED).** A family invariant under translations along a line
projects to nested ellipses with semi-major axis 1. Two such ellipses cannot be nested: the inner
one has two points 2 apart strictly inside a region of diameter 2.

**Rings of revolution (PROVED; CHECKED in `profiles.py`, `shells.py`, `families.py`).**
Let the foliation be invariant under rotation about the z-axis. A leaf K (centre (a,0,·), unit
normal n = (sin τ cos ω, sin τ sin ω, cos τ)) and its turned copies are disjoint iff the profile
θ ↦ (ρ, z) is a simple closed curve; neighbouring families are nested profiles.
- *Volume formula.* The solid of revolution inside the swept surface has volume
  **V = 2π² · a · sin τ · |sin ω| = 2π² |det(c, ẑ, n)|** (from V = π∮ρ² dz = π∮|p|² dz).
  Checked to 5e-5 on 3,000 random circles.
- *Leaves must link the axis.* If K does not link the axis, azimuth is a function on K, so some
  antipodal pair of K lies in one meridian half-plane; the profile then has diameter exactly 2
  (the profile map is 1-Lipschitz), and the ellipse argument forbids nesting. A linear programme
  on 600 non-linking circles found no nesting direction (margin 0 up to 2e-3 of noise); on 300
  linking circles it always found one (margin ≥ 0.058).
- *The fattest ring.* Linking the axis forces a < 1, so **V < 2π²**: every rotation-symmetric
  seamless ring is smaller than the horn-torus body, which is the supremum (a → 1, τ, ω → 90°).
  A grid of 225,812 admissible circles agrees (largest 19.34 at the grid edge next to the horn).
- *Not unique.* The family (a, τ) = (t, (1+ε(1−t))·asin t), ω = 90°, is nested for all tested
  |ε| ≤ 0.3: Villarceau's is one of many fillings of (nearly) the same body.

## 4. Conjecture and questions
**Conjecture F (the fattest ring).** A connected open subset of ℝ³ that is C¹-foliated by unit
circles has volume at most 2π² ≈ 19.74, with the horn-torus body as the only extremal set.
Known from the above: 2π² ≤ sup ≤ 85.56, and the conjecture holds for foliations of revolution.

**Question 1.** Is the bound diam U ≤ 6 of Corollary 2 improvable to 4 (the horn body)?

**Question 2 (towards MO 518342).** Call a decomposition *piecewise seamless* if ℝ³ is, up to a
closed nowhere dense set, a union of open sets on which it is C¹. Theorem L says each piece is a
bounded bundle of pairwise linked circles. Can such pieces tile ℝ³ up to a null set? A positive
answer would give an explicit almost-everywhere decomposition; I do not know one. The best
explicit density I can state is that of a packing of horn bodies.

## Files
`check.py` (fat ring), `linked.py` (Theorem L), `profiles.py` (grid over circles, volumes),
`shells.py` (volume formula, LP nesting test), `families.py` (deformed nested families).
