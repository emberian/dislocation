# BCC prismatic-loop collision catalogue

Distances and line lengths use the magnitude of a primitive Burgers vector as the unit. Burgers triples in square brackets use half-lattice units, so `[200]` denotes the physical vector `a₀[100]`. Each numerical row follows one deterministic trajectory in an infinite isotropic elastic medium.

Opposite coaxial gliders annihilated at all three biases. Intersecting gliders synthesized a `[200]` post, a three-component collision attached a single post to an initially unpinned carrier, and two gliders aimed at separate sites on a `160b × 112b` mobile carrier synthesized two flanking `[200]` posts across all six launch geometries (`40.0b` to `89.8b` spacing, zero fixed nodes). Under uniform drive (`0.018–0.030 μ`), the central `[111]` span bowed up to `50.9b`, and in 15 of 18 holds the finite carrier's unpinned outer return arms swept forward in `(1,−1,0)` to reconnect with the bowing span from outside, releasing a free planar `[111]` loop only while severing the two-post complex (`emissions = 0` persistent two-post gates). Lowering the `[200]` transverse Peierls threshold from `∞` to `0.05 μ` preserved full site occupancy on the Class II post through `0.080 μ` (via rank-3 triple-node plane locking) and reproduced the two-site capture and outer-return disassembly on the `s = 4.5R` gate. At offset `0.4R` the measured Class II junction length also changed substantially under mesh refinement.

## The mobile element

For `[111]`, put the six vertices at the following integer vectors times `R/√6`, plus the center.

```text
(2,-1,-1)  (1,1,-2)  (-1,2,-1)  (-2,1,1)  (-1,-1,2)  (1,-2,1)
```

Every edge has length `R` and is perpendicular to the Burgers vector. Taking `b × edge` gives the three distinct {110} plane normals, repeated on the opposite faces. Coordinate sign changes carry the construction to all eight signed axes. The constructor accounts for the determinant of the reflection before choosing the circulation. Its sign argument denotes the sign of `Ω = b·A` in the code's oriented-edge convention. A hexagon carries `Ω = ±3√3 R² |b|/2`. The Burgers vector is crystallographic. The area, and hence the vacancy/interstitial content, is continuous in this DDD model.

For an oriented polygon, `A = ½ Σ xᵢ × xᵢ₊₁`. During a glide displacement an edge sweeps a strip in its glide plane, whose area normal is perpendicular to its Burgers vector. Summing those strips gives `dΩ = 0`. At a facet corner the two planes permit motion only along their common axis. Interior mesh nodes can also move *within* a facet. A finite nonzero projected area gives a positive lower bound on perimeter. For a network the diagnostic sums `½ bᵤᵥ·(xᵤ × xᵥ)` over each edge once. Translation of the origin cancels by Burgers conservation at the nodes.

A zero-stress relaxation test raises one corner of the radius-8 loop by 2 along its axis. It checks the signed volume and the perimeter lower bound at every step, then checks the final maximum nodal speed. At 10,000 steps of duration 8 the perimeter changes from 48.492423 to 48.232919. The initial regular hexagon has perimeter 48. The relaxed perturbed loop retains a small axial corrugation. This test uses the default mesh with zero primitive friction and cross-slip disabled.

### What drives translation

With the code's line sense the external Peach–Koehler resultant is `F = ∮ (σ b) × dx`. Uniform stress factors out and `∮ dx = 0`. The local forces on opposite facets can still tilt the loop. In the symmetric isolated-loop control at resolved shear 0.004, individual corners move and the six-corner centroid stays stationary within numerical precision. Force balance alone does not imply zero arithmetic-mean velocity for an arbitrary distorted loop with unequal nodal drag. [Peach and Koehler, 1950](https://doi.org/10.1103/PhysRev.80.436) · [Equilibrium shape under uniform stress, 1999](https://doi.org/10.1016/S1359-6454(99)00118-4)

For a flat loop positively oriented about `z ∥ b`, set `q = σ b`. Green's theorem gives `F_z = ∮ (q_x dy − q_y dx) = ∫ (∂ₓqₓ + ∂ᵧqᵧ) dA`. In a divergence-free symmetric stress field this equals `−∂_z ∫ q_z dA`, the negative axial gradient of the interaction energy in this convention. A manufactured field has `σ_xz = g x/2`, `σ_yz = g y/2`, `σ_zz = −g z`, their symmetric counterparts and zero other entries. Its divergence vanishes and `F_z = g Ω` for either circulation. The test integrates the affine stress exactly by midpoint evaluation on each edge. A separate dynamics test uses the full spatially varying stress of a second, freely moving coaxial loop at `4R`. Reversing its circulation reverses the first loop's translation. All six target corners undergo the same displacement within `10⁻⁹`.

## Contact mechanics

The Heun predictor samples forces. The accepted increment traces a straight swept chord for each moving edge. The integrator bounds the two moving chords, finds times when the four endpoints become coplanar and checks their finite-segment distances. The coplanarity determinant is a cubic in step time. Its derivative separates the root brackets. Coplanar sweeps use endpoint-on-edge events, including interval endpoints for collinear chords. The integrator lands at the first geometric crossing and processes contact before cross-slip. A contact present initially triggers a static topology pass and force recomputation.

The static handler sorts candidate contacts by distance with a segment-index tie break. Rejected candidates leave the graph untouched. The ordinary zipper budget limits accepted merges and additional geometric intersections remain eligible. At an exact crossing just inside an incompatible corner, the handler can bisect the facet while retaining the corner's other glide plane. Four-node dissociation tests sweep the finite trial displacement against third strands. Permanently sessile edges constrain a topology edit to their line, and a prospective primitive product must have a compatible {110} plane. A contact may dissociate immediately. The contact counter includes these short-lived merges.

The fast-step regression uses two closed non-collinear hexagons, computes both endpoints of the old Heun step and checks that the crossing facets lie outside the capture radius at both samples. The production step shortens the increment and records a reaction. Additional regressions exercise a near-corner crossing, locked-post displacements, a shallow-angle interior crossing, skew, planar and collinear sweeps, and a separated pair. These checks apply to the discrete integrator, with floating-point tolerances and its allowed Burgers reactions.

## Experimental conditions

Use `cargo run --release --bin catalogue` for the numerical rows or pass a section name from the table below. `cargo test --release` includes the geometry, mobility and contact regressions.

| Selector | Initial components and loading |
|---|---|
| `I-`, `I+` | Two radius-8 hexagons on parallel [111] cylinders with opposite or equal volume signs. |
| `II` | Positive [111] and negative [1,−1,−1] hexagons on crossing axes. |
| `load` | Independent load holds on the same saved-in-memory Class II product. |
| `III`, `IIIc` | Third-loop injections into a fresh copy of that product, with the requested and independent third axes respectively. |
| `IVa`, `IVb` | One prismatic loop and a finite freely evolving shear carrier with a straight primary edge and closed return. |
| `build` | Capture under bias followed by loading of the same network, with two or three mobile starting components. |
| `sensitivity` | Selected Class II rows with a smaller timestep and with a finer mesh. |
| `railgun` | Two gliders aimed at separate sites on the front of a 20R by 14R mobile carrier, followed by independent load holds. |
| `load100` | Matched Class II holds with infinite and finite [200] transverse thresholds. |

Except in the stated controls, `μ = |b| = B_glide = 1`, `ν = 0.32`, nonsingular core width `a = 2`, core cutoff `r₀ = 0.5`, tangential drag `0.08`, `l_min = 6`, `l_max = 20`, `r_ann = 1.2`, displacement limit `0.3`, requested step `16`, and `R = 8`. The time unit is `B_glide/μ`. Primitive screw and edge friction are zero. Cross-slip is disabled. The [200] transverse unlocking stress is infinite except in the finite-threshold comparisons below. A locked tip can zip or unzip along the junction line. This imposes sessility without installing fixed nodes. A loading test therefore measures geometric unzipping in this model. The finite-threshold comparisons use the existing segment mobility law with junction drag 50.

Write `u = [111]/√3`, `v = [1,−1,−1]/√3`, `n = (1,−1,0)/√2`, `m = n × u`. Every uniform bias is `τ(n⊗u + u⊗n)`. Elastic fields come from the evolving segments themselves with the repository's nonsingular stress and nodal Peach–Koehler integration. None of these launches prescribes a velocity. Trials end at the stated physical time or when the graph vanishes. Every accepted state is checked for graph invariants and {110} planes on primitive arms.

For Class I the centers are `−2R u` and `2R u + h n`. For Class II they are `−d u` and `−d v + h unit(u×v)` with `d = 4R/|u−v|`. The zero-offset separation is `4R`. Each grid samples the nonnegative offsets in one transverse direction. These are discrete capture offsets for one registration and observation time. They do not determine a two-dimensional cross-section or a continuous critical impact parameter.

The carrier front arm of length `8R` runs along `m` and returns at depth `4R u` on the same (1,−1,0) plane. A finite closed return preserves Burgers conservation and allows the carrier to contract under line tension. To aim a glider at a target line, subtract the chosen facet midpoint from the target point, add a signed axial launch displacement and add `h unit(b̂ × line)`. Facets use zero-based indices in the constructed circulation. Class IV uses negative volume, facet 2 for equal Burgers or facet 3 for the partner, and axial launch `+0.5R`. Class III uses positive volume, facet 2 and `+1.25R`, aiming at the midpoint of the longest [200] segment along its stored edge direction. Where initial cores would overlap, increase the axial standoff by `R/8` until the minimum intercomponent gap exceeds `1.05 r_ann`. This preserves the transverse offset.

## Reading the measurements

The following 125 trajectory and loading rows are rounded at the precision printed by the executable. Across these rows the maximum absolute signed-volume departure was 2.58 × 10⁻⁹ in cubic Burgers units. The time and contact count are cumulative. Paired maxima and minima cover the indicated stage including the initial configuration. `C` counts graph-connected components. A simple loop has degree two everywhere and may be prismatic, planar or a pure [200] loop. `d/R` is the terminal distance between arclength centroids when two components remain. `J` is total ±[200] length in Burgers units. `4` counts degree-four nodes and `S` counts those with primitive arms on four distinct unoriented ⟨111⟩ axes. The generic `detached` count is the maximum number of simultaneous simple components coexisting with a complex after seeing a single joined complex. This observable also includes separation of previously joined inputs. The composition experiment separately checks the slip plane, Burgers vector and continued attachment to a post. `max ΔΩ` is the largest absolute departure from the stage's initial signed volume.


## Class I · collinear gliders

Coaxial opposite-sign loops annihilated at times 3787.4, 3742.5 and 3335.2 as bias increased. At 0.4R every bias left a connected complex with two four-arm nodes and zero net volume. At 0.8R under zero bias, transient contacts left two separate loops. None of the 15 same-sign runs merged. At zero bias their coaxial separation grew from 4R to 6.391R. At 2R offset and the largest bias, two same-sign centroids approached to 2.206R without strand contact. These finite trajectories give neither an equilibrium binding energy nor evidence of double-volume coalescence.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| I− | 0.0 | 0.000 | 3787.4 | 6 | 0/0 | 0 | 0 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 1.85e-13 |
| I− | 0.0 | 0.004 | 3742.5 | 9 | 0/0 | 0 | 0 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 2.90e-11 |
| I− | 0.0 | 0.010 | 3335.2 | 15 | 0/0 | 0 | 0 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 7.92e-11 |
| I− | 0.4 | 0.000 | 24000.0 | 2 | 1/1 | 0 | 16 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 5.19e-11 |
| I− | 0.4 | 0.004 | 24000.0 | 4 | 1/1 | 0 | 20 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | 0.000 | 1.30e-10 |
| I− | 0.4 | 0.010 | 24000.0 | 10 | 1/1 | 0 | 20 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | 0.000 | 1.93e-10 |
| I− | 0.8 | 0.000 | 24000.0 | 2 | 2/2 | 2 | 16 | 2.135 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 1.41e-10 |
| I− | 0.8 | 0.004 | 24000.0 | 4 | 1/1 | 0 | 16 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 2.58e-10 |
| I− | 0.8 | 0.010 | 24000.0 | 8 | 1/1 | 0 | 22 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 1.48e-10 |
| I− | 1.2 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 16 | 1.322 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 5.91e-13 |
| I− | 1.2 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 16 | 1.318 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 2.63e-13 |
| I− | 1.2 | 0.010 | 24000.0 | 6 | 1/1 | 0 | 20 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 2.52e-10 |
| I− | 2.0 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 2.998 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 7.11e-13 |
| I− | 2.0 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 3.736 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 5.26e-13 |
| I− | 2.0 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 4.076 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 4.58e-13 |
| I+ | 0.0 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.391 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 3.01e-12 |
| I+ | 0.0 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.376 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 2.16e-12 |
| I+ | 0.0 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 6.481 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 6.37e-12 |
| I+ | 0.4 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.322 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 1.08e-12 |
| I+ | 0.4 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.235 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 1.25e-12 |
| I+ | 0.4 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 6.284 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 6.31e-12 |
| I+ | 0.8 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.169 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 9.66e-13 |
| I+ | 0.8 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 6.005 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 8.53e-13 |
| I+ | 0.8 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 5.972 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 6.99e-12 |
| I+ | 1.2 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 5.916 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 1.31e-12 |
| I+ | 1.2 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 5.644 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 9.66e-13 |
| I+ | 1.2 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 5.458 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 6.71e-12 |
| I+ | 2.0 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 4.881 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 1.02e-12 |
| I+ | 2.0 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 16 | 3.176 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 9.66e-13 |
| I+ | 2.0 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 20 | 2.206 | 0.000/0.000 | 0/0 | 0/0 | 0 | 332.554 | 6.14e-12 |

## Class II · synthesizing a [200] post

The Frank energy comparison favors the sum. The two incoming squared Burgers magnitudes sum to 2 and the product has magnitude squared 4/3. At zero and 0.004 bias, only zero offset produced [200]. At 0.010 bias, offsets 0 and 0.4R produced [200]. None of the sampled offsets at or above 0.8R produced it. At 0.4R the lower biases left two undissociated four-arm contacts. At zero offset and 0.010 bias the terminal graph is a simple [200] loop. The 0.4R high-bias product retains primitive arms and supplies the post for the next experiments.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| II | 0.0 | 0.000 | 24000.0 | 10 | 1/1 | 0 | 14 | – | 36.566/36.566 | 1/1 | 0/0 | 0 | 0.000 | 4.53e-10 |
| II | 0.0 | 0.004 | 24000.0 | 8 | 1/1 | 0 | 16 | – | 28.177/28.177 | 1/0 | 0/0 | 0 | 0.000 | 2.76e-10 |
| II | 0.0 | 0.010 | 24000.0 | 16 | 1/1 | 1 | 11 | – | 55.614/55.614 | 1/0 | 0/0 | 0 | -0.000 | 2.71e-10 |
| II | 0.4 | 0.000 | 24000.0 | 2 | 1/1 | 0 | 18 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 1.13e-10 |
| II | 0.4 | 0.004 | 24000.0 | 2 | 1/1 | 0 | 19 | – | 0.000/0.000 | 2/2 | 0/0 | 0 | -0.000 | 1.55e-10 |
| II | 0.4 | 0.010 | 24000.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 9.54e-11 |
| II | 0.8 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 14 | 0.746 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 6.79e-13 |
| II | 0.8 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 15 | 0.744 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 8.58e-13 |
| II | 0.8 | 0.010 | 24000.0 | 2 | 2/2 | 2 | 18 | 0.754 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 2.44e-11 |
| II | 1.2 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 1.444 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 5.47e-13 |
| II | 1.2 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 16 | 1.445 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 5.83e-13 |
| II | 1.2 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 18 | 1.614 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 1.69e-12 |
| II | 2.0 | 0.000 | 24000.0 | 0 | 2/2 | 2 | 12 | 3.639 | 0.000/0.000 | 0/0 | 0/0 | 0 | -0.000 | 1.00e-12 |
| II | 2.0 | 0.004 | 24000.0 | 0 | 2/2 | 2 | 12 | 3.858 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 2.91e-13 |
| II | 2.0 | 0.010 | 24000.0 | 0 | 2/2 | 2 | 18 | 3.931 | 0.000/0.000 | 0/0 | 0/0 | 0 | 0.000 | 1.12e-12 |

### Mesh and timestep sensitivity

At 0.010 bias, halving the requested step from 16 to 8 preserved capture at both tested offsets. Reducing the maximum segment length from 20 to 4 and the minimum from 6 to 1.2, with an initial remesh, preserved capture but changed the terminal 0.4R junction length from 4.566 to 27.315 and the terminal four-arm count from two to zero. The coarse off-axis length and topology lack mesh convergence. The zero-offset terminal lengths were 55.614, 55.691 and 55.809.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| half step | 0.0 | 0.010 | 24000.0 | 16 | 1/1 | 1 | 11 | – | 55.691/55.691 | 1/0 | 0/0 | 0 | -0.000 | 2.69e-10 |
| fine mesh | 0.0 | 0.010 | 24000.0 | 76 | 1/1 | 1 | 26 | – | 55.809/55.809 | 1/0 | 0/0 | 0 | -0.000 | 4.16e-10 |
| half step | 0.4 | 0.010 | 24000.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 1.08e-10 |
| fine mesh | 0.4 | 0.010 | 24000.0 | 65 | 1/1 | 0 | 37 | – | 27.315/27.315 | 1/0 | 0/0 | 0 | -0.000 | 6.78e-10 |

### Loading the binary post

Each signed stress starts afresh from the 0.4R, 0.010-bias Class II network at time 24000. Each hold lasts 1200 time units. To track unzipping at the original site, intersect the initial longest [200] interval with the union of collinear [200] intervals at each step. This detects removal from the original site even if a mesh node changes or a second post forms elsewhere. The initial total [200] length was 4.566. All 11 holds retained the original interval, with minimum and terminal occupied fractions of 1.000000 at the printed precision. No unzipping threshold was reached at the sampled loads through ±0.080. Several negative loads increased the total amount of [200] material. A critical stress outside these finite-time tests remains undetermined.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| II load | 0.0 | 0.000 | 25200.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 3.37e-12 |
| II load | 0.0 | 0.004 | 25200.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 1.93e-12 |
| II load | 0.0 | -0.004 | 25200.0 | 14 | 1/1 | 0 | 19 | – | 18.224/18.224 | 2/1 | 0/0 | 0 | 0.000 | 3.82e-10 |
| II load | 0.0 | 0.010 | 25200.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 8.44e-14 |
| II load | 0.0 | -0.010 | 25200.0 | 14 | 1/1 | 0 | 19 | – | 18.224/18.224 | 2/1 | 0/0 | 0 | 0.000 | 3.45e-10 |
| II load | 0.0 | 0.020 | 25200.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 2.76e-12 |
| II load | 0.0 | -0.020 | 25200.0 | 14 | 1/1 | 0 | 20 | – | 9.132/9.132 | 2/2 | 0/0 | 0 | 0.000 | 8.40e-10 |
| II load | 0.0 | 0.040 | 25200.0 | 8 | 1/1 | 0 | 20 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 8.28e-12 |
| II load | 0.0 | -0.040 | 25200.0 | 11 | 1/1 | 0 | 21 | – | 9.132/9.132 | 2/0 | 0/0 | 0 | 0.000 | 7.64e-10 |
| II load | 0.0 | 0.080 | 25200.0 | 10 | 1/1 | 0 | 25 | – | 4.566/4.566 | 2/2 | 0/0 | 0 | -0.000 | 2.65e-10 |
| II load | 0.0 | -0.080 | 25200.0 | 12 | 1/1 | 0 | 25 | – | 9.132/9.132 | 2/0 | 0/0 | 0 | -0.000 | 6.87e-10 |

## Class III · third-loop collisions

The requested [−1,1,1] is the negative of the second Class II Burgers vector. Adding it to [200] returns [111]. Both input axes have equal second and third coordinates, and every integer linear combination retains that property. This excludes the other two ⟨111⟩ axes. The independent-third-axis control instead permits [200] + [−1,1,−1] = [1,1,−1]. Up to line orientation, the three input axes in this control are exactly the separately listed [111], [−1,1,1] and [1,−1,1] triple. A symmetric four-arm node requires four distinct primitive axes and Burgers balance. An undissociated binary crossing has only two axes. [Bulatov et al., *Dislocation multi-junctions and strain hardening*, 2006](https://doi.org/10.1038/nature04658)

The injected loops evolved for 4000 time units. Some contacts produced several four-arm nodes, and one antiparallel trajectory temporarily separated a simple component. Across all 30 histories the symmetric-node count remained zero. These products supply no symmetric pair bounding a primitive segment and no ternary-to-binary strength or regeneration ratio.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| III antiparallel | 0.0 | 0.000 | 28000.0 | 20 | 1/1 | 0 | 28 | – | 9.132/9.132 | 2/1 | 0/0 | 0 | 166.277 | 9.49e-10 |
| III antiparallel | 0.0 | 0.004 | 28000.0 | 19 | 1/1 | 0 | 28 | – | 9.132/9.132 | 2/1 | 0/0 | 0 | 166.277 | 3.89e-10 |
| III antiparallel | 0.0 | 0.010 | 28000.0 | 17 | 1/1 | 0 | 29 | – | 9.132/9.132 | 2/1 | 0/0 | 1 | 166.277 | 2.21e-10 |
| III antiparallel | 0.4 | 0.000 | 28000.0 | 14 | 1/1 | 0 | 26 | – | 4.566/4.566 | 2/1 | 0/0 | 0 | 166.277 | 1.67e-10 |
| III antiparallel | 0.4 | 0.004 | 28000.0 | 16 | 1/1 | 0 | 27 | – | 4.566/4.566 | 3/3 | 0/0 | 0 | 166.277 | 2.33e-10 |
| III antiparallel | 0.4 | 0.010 | 28000.0 | 18 | 1/1 | 0 | 26 | – | 4.566/4.566 | 3/3 | 0/0 | 0 | 166.277 | 2.29e-10 |
| III antiparallel | 0.8 | 0.000 | 28000.0 | 20 | 1/1 | 0 | 29 | – | 18.224/18.224 | 3/2 | 0/0 | 0 | 166.277 | 4.55e-10 |
| III antiparallel | 0.8 | 0.004 | 28000.0 | 20 | 1/1 | 0 | 31 | – | 20.183/20.183 | 4/1 | 0/0 | 0 | 166.277 | 1.13e-10 |
| III antiparallel | 0.8 | 0.010 | 28000.0 | 18 | 1/1 | 0 | 30 | – | 20.183/20.183 | 4/2 | 0/0 | 0 | 166.277 | 1.48e-9 |
| III antiparallel | 1.2 | 0.000 | 28000.0 | 22 | 1/1 | 0 | 33 | – | 18.224/18.224 | 4/4 | 0/0 | 0 | 166.277 | 2.84e-10 |
| III antiparallel | 1.2 | 0.004 | 28000.0 | 16 | 1/1 | 0 | 35 | – | 4.566/4.566 | 5/5 | 0/0 | 0 | 166.277 | 4.55e-10 |
| III antiparallel | 1.2 | 0.010 | 28000.0 | 8 | 2/2 | 1 | 28 | 1.866 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 1.32e-11 |
| III antiparallel | 2.0 | 0.000 | 28000.0 | 8 | 2/2 | 1 | 26 | 2.549 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 5.12e-12 |
| III antiparallel | 2.0 | 0.004 | 28000.0 | 8 | 2/2 | 1 | 26 | 2.560 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 6.03e-12 |
| III antiparallel | 2.0 | 0.010 | 28000.0 | 8 | 2/2 | 1 | 28 | 2.544 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 1.88e-12 |
| III third axis | 0.0 | 0.000 | 28000.0 | 18 | 1/1 | 0 | 29 | – | 18.224/18.224 | 3/2 | 0/0 | 0 | 166.277 | 8.01e-10 |
| III third axis | 0.0 | 0.004 | 28000.0 | 21 | 1/1 | 0 | 30 | – | 13.981/13.981 | 3/3 | 0/0 | 0 | 166.277 | 6.95e-10 |
| III third axis | 0.0 | 0.010 | 28000.0 | 27 | 1/1 | 0 | 30 | – | 13.981/13.981 | 5/3 | 0/0 | 0 | 166.277 | 6.51e-10 |
| III third axis | 0.4 | 0.000 | 28000.0 | 28 | 1/1 | 0 | 29 | – | 18.224/18.224 | 4/2 | 0/0 | 0 | 166.277 | 8.98e-10 |
| III third axis | 0.4 | 0.004 | 28000.0 | 25 | 1/1 | 0 | 29 | – | 18.224/18.224 | 4/3 | 0/0 | 0 | 166.277 | 7.61e-10 |
| III third axis | 0.4 | 0.010 | 28000.0 | 27 | 1/1 | 0 | 32 | – | 16.929/16.924 | 5/2 | 0/0 | 0 | 166.277 | 1.00e-9 |
| III third axis | 0.8 | 0.000 | 28000.0 | 18 | 1/1 | 0 | 29 | – | 18.224/18.224 | 2/2 | 0/0 | 0 | 166.277 | 5.54e-11 |
| III third axis | 0.8 | 0.004 | 28000.0 | 19 | 1/1 | 0 | 31 | – | 18.224/18.224 | 3/3 | 0/0 | 0 | 166.277 | 6.02e-11 |
| III third axis | 0.8 | 0.010 | 28000.0 | 26 | 1/1 | 0 | 34 | – | 13.658/13.658 | 5/3 | 0/0 | 0 | 166.277 | 2.58e-9 |
| III third axis | 1.2 | 0.000 | 28000.0 | 9 | 2/2 | 1 | 27 | 1.973 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 1.20e-10 |
| III third axis | 1.2 | 0.004 | 28000.0 | 9 | 2/2 | 1 | 26 | 2.028 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 5.31e-11 |
| III third axis | 1.2 | 0.010 | 28000.0 | 9 | 2/2 | 1 | 28 | 2.105 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 1.20e-10 |
| III third axis | 2.0 | 0.000 | 28000.0 | 13 | 2/2 | 1 | 29 | 2.002 | 9.705/9.132 | 2/2 | 0/0 | 0 | 166.277 | 8.05e-11 |
| III third axis | 2.0 | 0.004 | 28000.0 | 14 | 2/2 | 1 | 28 | 2.105 | 18.224/18.224 | 2/1 | 0/0 | 0 | 166.277 | 3.34e-10 |
| III third axis | 2.0 | 0.010 | 28000.0 | 10 | 2/2 | 1 | 31 | 2.083 | 4.566/4.566 | 2/2 | 0/0 | 0 | 166.277 | 1.11e-10 |

## Class IV · glider and glissile carrier

All 30 runs ended with one charged loop after 2400 time units. The finite return can shrink and self-react, so the contact count alone cannot identify glider absorption. At zero offset and 0.010 bias the partner glider produced [200] material. Its total length reached 5.991 before disappearing. Loading that captured state earlier gives a different outcome in the composition below. No grid row detached a simple loop from a surviving connected complex.

The zero-offset same-Burgers shots did absorb the carrier into a jogged circuit. Once only one component remained, its primary-plane arm ran between two degree-two corners adjoining different slip planes. Its maximum arc lengths at biases 0, 0.004 and 0.010 were 178.199, 178.551 and 179.161. The corresponding maximum departures from the endpoint chord were 39.960, 40.043 and 40.209. This diagnostic requires an arc longer than 2R, well above one incoming prism facet. No other same-Burgers offset met it. Much of the measured arc follows the carrier return. These mobile jog corners do not establish a stationary Frank–Read source.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IV same | 0.0 | 0.000 | 2400.0 | 12 | 1/1 | 1 | 7 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.86e-10 |
| IV same | 0.0 | 0.004 | 2400.0 | 11 | 1/1 | 1 | 7 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 5.38e-11 |
| IV same | 0.0 | 0.010 | 2400.0 | 14 | 1/1 | 1 | 11 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 8.63e-11 |
| IV same | 0.4 | 0.000 | 2400.0 | 8 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.42e-13 |
| IV same | 0.4 | 0.004 | 2400.0 | 7 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.27e-13 |
| IV same | 0.4 | 0.010 | 2400.0 | 11 | 1/1 | 1 | 10 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.27e-13 |
| IV same | 0.8 | 0.000 | 2400.0 | 10 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.27e-13 |
| IV same | 0.8 | 0.004 | 2400.0 | 8 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.71e-13 |
| IV same | 0.8 | 0.010 | 2400.0 | 10 | 1/1 | 1 | 10 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.71e-13 |
| IV same | 1.2 | 0.000 | 2400.0 | 10 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 4.26e-13 |
| IV same | 1.2 | 0.004 | 2400.0 | 9 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.27e-13 |
| IV same | 1.2 | 0.010 | 2400.0 | 8 | 1/1 | 1 | 10 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.99e-13 |
| IV same | 2.0 | 0.000 | 2400.0 | 10 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.42e-13 |
| IV same | 2.0 | 0.004 | 2400.0 | 9 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.27e-13 |
| IV same | 2.0 | 0.010 | 2400.0 | 9 | 1/1 | 1 | 10 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.99e-13 |
| IV partner | 0.0 | 0.000 | 2400.0 | 17 | 1/1 | 1 | 7 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 8.17e-10 |
| IV partner | 0.0 | 0.004 | 2400.0 | 13 | 1/1 | 1 | 6 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 3.23e-10 |
| IV partner | 0.0 | 0.010 | 2400.0 | 16 | 1/1 | 1 | 6 | – | 5.991/0.000 | 1/0 | 0/0 | 0 | -166.277 | 5.55e-10 |
| IV partner | 0.4 | 0.000 | 2400.0 | 9 | 1/1 | 1 | 7 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 1.71e-13 |
| IV partner | 0.4 | 0.004 | 2400.0 | 11 | 1/1 | 1 | 7 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 1.42e-13 |
| IV partner | 0.4 | 0.010 | 2400.0 | 12 | 1/1 | 1 | 9 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 3.13e-13 |
| IV partner | 0.8 | 0.000 | 2400.0 | 10 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 1.99e-13 |
| IV partner | 0.8 | 0.004 | 2400.0 | 11 | 1/1 | 1 | 7 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 1.99e-13 |
| IV partner | 0.8 | 0.010 | 2400.0 | 11 | 1/1 | 1 | 9 | – | 0.000/0.000 | 1/0 | 0/0 | 0 | -166.277 | 1.99e-13 |
| IV partner | 1.2 | 0.000 | 2400.0 | 11 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 3.13e-13 |
| IV partner | 1.2 | 0.004 | 2400.0 | 7 | 1/1 | 1 | 7 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.84e-13 |
| IV partner | 1.2 | 0.010 | 2400.0 | 7 | 1/1 | 1 | 8 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 3.98e-13 |
| IV partner | 2.0 | 0.000 | 2400.0 | 10 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 2.56e-13 |
| IV partner | 2.0 | 0.004 | 2400.0 | 7 | 1/1 | 1 | 6 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 4.83e-13 |
| IV partner | 2.0 | 0.010 | 2400.0 | 9 | 1/1 | 1 | 8 | – | 0.000/0.000 | 0/0 | 0/0 | 0 | -166.277 | 3.98e-13 |

## Constructive synthesis · pin first, then load

The first experiment reuses the working Class IV partner shot at zero offset. The second starts two prismatic gliders in the Class II geometry at separation 2R and includes the unpinned carrier from time zero. Its front is at `−0.35R n − 2.5R u`. Both initial networks have zero [200] length. No node has a fixed-position flag, and no operator inserts a post. A 0.010 bias acts until a [200] tip shares a node with a primary arm on the original carrier plane, or 1800 time units elapse. The same network then receives a 0.020 uniform load for 1800 time units, extended by 3200 if the attachment survives.

The emission test requires a single connected carrier–post complex to have been seen. It then looks for a separate simple [111] loop wholly on the original carrier plane while the residual post remains attached. This distinguishes a free loop from an internal cycle or the surviving incoming glider. Bow is the greatest distance from a primary mesh node to the chord joining two distinct post tips along the same primary branch. A long bow can include the finite return arm.

The two-component collision formed an attached 2.808-long post at time 169.9. The arm bowed by 51.886 and the attachment survived the first hold. During the extension the [200] population vanished, leaving one charged simple loop. In the three-component trajectory, the graph became connected and an attached post formed at time 627.2. The bow reached 29.842. The last sampled carrier attachment was at time 2199.424 even though [200] material remained at the end. Neither experiment emitted a detached primary-plane loop. These runs built a pinning complex from mobile inputs and did not establish a regenerative source.

| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IV composition capture | 0.0 | 0.010 | 169.9 | 2 | 1/1 | 0 | 20 | – | 2.808/2.808 | 0/0 | 0/0 | 0 | -166.277 | 2.94e-11 |
| IV composition drive | 0.0 | 0.020 | 1969.9 | 8 | 1/1 | 0 | 18 | – | 8.485/8.485 | 0/0 | 0/0 | 0 | -166.277 | 2.18e-10 |
| IV composition extended | 0.0 | 0.020 | 5169.9 | 22 | 1/1 | 1 | 9 | – | 12.617/0.000 | 0/0 | 0/0 | 0 | -166.277 | 9.37e-11 |
| three-body capture | 0.0 | 0.010 | 627.2 | 6 | 1/1 | 0 | 28 | – | 2.808/2.808 | 2/1 | 0/0 | 0 | 0.000 | 1.44e-10 |
| three-body drive | 0.0 | 0.020 | 2427.2 | 33 | 1/1 | 0 | 13 | – | 47.519/47.519 | 3/0 | 0/0 | 0 | 0.000 | 6.17e-10 |

## Two-site synthesis on a closed carrier

The rectangular [111] carrier has vertices `−10R m`, `+10R m`, `+10R m + 14R u` and `−10R m + 14R u` in circuit order. The 160b front and the return 112b behind it are both mobile. The carrier is remeshed before launch. Two separate radius-8 [1,−1,−1] hexagons aim facet midpoints at `±s m`. Facet 2 of the negative circulation and facet 5 of the positive circulation (zero-based vertex order of the constructor) give the same directed tangent. Both launches start at axial offset `+0.22R v`. The launch routine increases the standoff in 0.125R increments until every incoming segment clears the existing network by more than `1.05 r_ann`. All six initial states have three closed components, zero [200] length and zero fixed nodes.

A capture bias of 0.010μ acts for up to 1800 time units. A post is a connected group of [200] edges with a tip on a primary-plane [111] arm. Its center is the length-weighted mean of edge midpoints. Capture requires one connected network with a post at each site. The site windows extend `2R/|v·n|` along `m` to either side of their targets and `3R` along `u` to either side of the initial front. The two windows are disjoint even at the smallest spacing. Each captured network had a directed [111] branch from the left to the right post. The reverse route passes through the outer return. The bow below measures the greatest distance from a central-branch node to its tip-to-tip chord.

| s/R | Volume signs, left/right | Capture time | Center spacing along m (b) | Post lengths, left/right (b) | Initial central bow (b) |
|---:|:---:|---:|---:|---:|---:|
| 2.5 | −/− | 56.555 | 40.026 | 2.808 / 2.808 | 1.519 |
| 2.5 | −/+ | 671.727 | 57.831 | 8.485 / 4.601 | 3.482 |
| 3.5 | −/− | 48.294 | 58.343 | 2.808 / 7.312 | 1.883 |
| 3.5 | −/+ | 679.433 | 73.830 | 8.485 / 4.604 | 3.970 |
| 4.5 | −/− | 53.619 | 71.495 | 2.978 / 2.808 | 2.243 |
| 4.5 | −/+ | 648.541 | 89.840 | 8.485 / 4.583 | 4.599 |

Each drive starts from a fresh copy of its capture state. A detached primary loop must form a separate degree-two component, carry `[111]` throughout, lie on the original `(1,−1,0)` sheet and enclose more than `10⁻⁶ b²` of projected area. An emission additionally requires a residual connected component with attached `[200]` posts on both sides (`sites_end = 2`). A fully released carrier can pass the free-loop test after one or both posts have detached from the central span. Each hold lasts 5500 time units or ends when three simple circuits, including a free primary loop, coexist with zero `[200]` length. A surviving source that emits once receives a further 5500-unit hold.

| s/R | Signs | τ/μ | Threshold/μ | End t | Max bow (b) | Max arc (b) | Last two-post span t | Gap / cos θ before break | End sites | End C | End J (b) | Free loops | Emissions | Max PK/μ | max ΔΩ |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.5 | −/− | 0.018 | ∞ | 5001.211 | 17.023 | 55.408 | 4717.978 | 1.459 / −0.975 | 0 | 3 | 0.000 | 1 | 0 | 0.045600 | 3.26e-10 |
| 2.5 | −/− | 0.024 | ∞ | 1279.607 | 12.764 | 50.289 | 1245.143 | 1.278 / −0.246 | 0 | 3 | 0.000 | 1 | 0 | 0.027784 | 4.75e-10 |
| 2.5 | −/− | 0.030 | ∞ | 807.192 | 11.894 | 48.955 | 787.463 | 1.330 / −0.130 | 0 | 3 | 0.000 | 1 | 0 | 0.029438 | 4.73e-10 |
| 2.5 | −/+ | 0.018 | ∞ | 6171.727 | 27.980 | 80.343 | 4900.221 | 1.233 / −0.819 | 1 | 2 | 18.283 | 0 | 0 | 0.065483 | 1.16e-9 |
| 2.5 | −/+ | 0.024 | ∞ | 4294.922 | 29.163 | 83.723 | 2840.314 | 1.612 / −0.862 | 0 | 3 | 0.000 | 1 | 0 | 0.099476 | 4.03e-10 |
| 2.5 | −/+ | 0.030 | ∞ | 3060.525 | 29.214 | 84.749 | 2126.523 | 1.361 / −0.861 | 0 | 3 | 0.000 | 1 | 0 | 0.101877 | 3.88e-10 |
| 3.5 | −/− | 0.018 | ∞ | 4557.648 | 30.561 | 92.962 | 3759.854 | 1.378 / −0.750 | 0 | 3 | 0.000 | 1 | 0 | 0.045150 | 3.25e-10 |
| 3.5 | −/− | 0.024 | ∞ | 1335.255 | 17.257 | 69.664 | 1157.690 | 1.330 / −0.314 | 0 | 3 | 0.000 | 1 | 0 | 0.030887 | 1.80e-10 |
| 3.5 | −/− | 0.030 | ∞ | 848.362 | 14.865 | 66.772 | 750.870 | 1.329 / −0.162 | 0 | 3 | 0.000 | 1 | 0 | 0.030947 | 1.57e-10 |
| 3.5 | −/+ | 0.018 | ∞ | 6179.433 | 39.915 | 117.995 | 4780.009 | 1.281 / −0.829 | 1 | 2 | 18.283 | 0 | 0 | 0.065691 | 6.19e-10 |
| 3.5 | −/+ | 0.024 | ∞ | 4271.697 | 37.711 | 114.297 | 2918.544 | 1.235 / −0.861 | 0 | 3 | 0.000 | 1 | 0 | 0.097474 | 1.32e-9 |
| 3.5 | −/+ | 0.030 | ∞ | 3079.077 | 35.807 | 111.158 | 2193.780 | 1.232 / −0.862 | 0 | 3 | 0.000 | 1 | 0 | 0.100372 | 1.32e-9 |
| 4.5 | −/− | 0.018 | ∞ | 4754.128 | 37.762 | 119.132 | 3613.976 | 1.239 / −0.953 | 0 | 3 | 0.000 | 1 | 0 | 0.046773 | 3.85e-10 |
| 4.5 | −/− | 0.024 | ∞ | 1502.399 | 18.980 | 86.477 | 1135.802 | 1.221 / −0.505 | 0 | 3 | 0.000 | 1 | 0 | 0.029324 | 2.66e-10 |
| 4.5 | −/− | 0.030 | ∞ | 881.033 | 15.941 | 83.419 | 749.236 | 1.315 / −0.418 | 0 | 3 | 0.000 | 1 | 0 | 0.031424 | 2.53e-10 |
| 4.5 | −/+ | 0.018 | ∞ | 6148.541 | 50.525 | 151.490 | 5000.297 | 1.429 / −0.780 | 1 | 2 | 18.283 | 0 | 0 | 0.064055 | 1.05e-9 |
| 4.5 | −/+ | 0.024 | ∞ | 4269.214 | 45.466 | 141.929 | 3086.141 | 1.366 / −0.835 | 0 | 3 | 0.000 | 1 | 0 | 0.094724 | 1.42e-9 |
| 4.5 | −/+ | 0.030 | ∞ | 3250.490 | 42.202 | 136.198 | 2309.737 | 1.255 / −0.831 | 0 | 3 | 0.000 | 1 | 0 | 0.097221 | 1.44e-9 |
| 4.5 | −/+ | 0.018 | 0.05 (common) | 6148.541 | 50.916 | 152.631 | 5039.787 | 1.288 / −0.962 | 1 | 2 | 25.020 | 0 | 0 | 0.068595 | 1.27e0 |
| 4.5 | −/+ | 0.018 | 0.05 (from 0) | 6148.541 | 50.916 | 152.631 | 5039.787 | 1.288 / −0.740 | 1 | 2 | 25.020 | 0 | 0 | 0.068595 | 1.27e0 |

**Why the finite mobile carrier disassembles instead of cycling as a persistent Frank–Read gun**:
1. **Two-site post assembly works**: All six launch configurations synthesize two flanking `[200]` posts on a single connected network (`C = 1, sites = 2`), and under uniform shear the central `[111]` span bows smoothly up to `50.9b` (`arc = 152.6b` at `s = 4.5R`, `−/+`, `τ = 0.018 μ`).
2. **Outer-return reconnection beats back-closure**: Because the finite `160b × 112b` `[111]` carrier has no external anchor behind the two posts, its outer side and back return arms also move in `(1,−1,0)`. In all 15 runs that release a free planar `[111]` loop (`areas ≈ 2.67 × 10⁴–5.30 × 10⁴ b²`), the outer carrier arm approaches the bowing central span to `1.22–1.61b` with antiparallel orientation (`cos θ` between `−0.13` and `−0.98`) and reconnects with it *from outside*, splitting the network into two separate one-sided complexes (`C = 2`, `sites = 1`) before the remaining post unzips (`C = 3, J = 0`). Thus `free_max = 1` reflects carrier release after gate severance rather than regenerative loop emission (`coexisting_max = 0, emissions = 0`).
3. **Finite `0.05 μ` `[200]` threshold**: Re-running the widest-bowing gate (`s = 4.5R, −/+, τ = 0.018 μ`) at `peierls_junction_100 = 0.05 μ` — both from the common `∞`-threshold capture and from mobile inputs at `0.05 μ` (`t = 648.541`, identical `89.840b` spacing and `8.485 / 4.583b` posts) — yields `50.916b` bow and the same outer-return split (`t = 5051.164`, `emissions = 0`). Once local PK stress reaches `0.068595 μ > 0.05 μ`, an interior degree-2 `[200]` node (`rank_min = 1`) unlocks transversely (`max ΔΩ = 1.27 b³`, since `[200]` motion off its glide cylinder is non-conservative unless assigned a `{011}` slip plane).

## Class II · finite junction threshold

The eight 1200-unit holds start from the same 0.4R Class II product at time 24000. The mobility law compares the midpoint Peach–Koehler force per unit length divided by the junction Burgers magnitude, `|(σ_ext + σ_int)b_J × t̂|/|b_J|`, to the prescribed threshold. Crossing it removes the segment's transverse line constraint. The tip still obeys the adjoining glide planes, the nodal friction and the junction drag. At each accepted geometry the diagnostic evaluates this stress on every [200] segment and recomputes endpoint velocities for segments above threshold.

| Applied τ/μ | Maximum local stress/μ, ∞ and 0.05 | Minimum original interval occupied, ∞ and 0.05 | Final [200] length, ∞ and 0.05 |
|---:|---:|---:|---:|
| 0.010 | 0.041222 | 1.000000 | 4.566 |
| 0.020 | 0.042166 | 1.000000 | 4.566 |
| 0.040 | 0.046210 | 1.000000 | 4.566 |
| 0.080 | 0.060416 | 1.000000 | 4.566 |

Only the 0.080 hold exceeded 0.05 locally. At every above-threshold sample, the incident plane normals had rank three at both endpoints. Their allowed velocity space had dimension zero, and the recomputed transverse speed was zero. Both threshold settings retained the full original site at every sampled load. The largest signed-volume drift across these holds was `2.65 × 10⁻¹⁰ b³`.
