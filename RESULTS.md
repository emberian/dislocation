# RESULTS.md — Verified 3D Dislocation Dynamics Probes, Replication Search, and Physical Bounds

The following commands run the verification, probes and search. Section 3.1 uses the corrected glide mobility. Section 5 records the 104-candidate search launched after the contact fix and before the mobility correction.

```sh
cargo test --release
cargo run --release -- verify
cargo run --release -- probe
cargo run --release -- crosstalk
cargo run --release -- trace
cargo run --release -- search 22
```

Parameters unless noted: non-singular isotropic BCC elasticity ($\mu = 1$, $\nu = 0.32$, core width $a = 2b$, core cutoff $r_0 = 0.5b$, annihilation/reaction capture radius $r_{\text{ann}} = 3b$), primitive $\frac{1}{2}\langle 111 \rangle$ glissile dislocations on $\{110\}$ planes reacting into $\langle 100 \rangle$ binary junctions, an explicit local ⟨100⟩ Peierls threshold of 0.025 μ, and structural/Kirchhoff/in-plane checks (`DislocationNet::check_invariants`).

---

## 1. Kernel & Topological Invariant Verification (`cargo test` & `verify`)

| Check | Measured Value | Target / Tolerance |
| :--- | :--- | :--- |
| Closed-form `segment_stress_nonsingular` vs. 256-pt Gauss–Legendre (6 regimes incl. core & collinear) | $\max \text{rel\_err} < 5 \times 10^{-13}$ | $< 5 \times 10^{-13}$ |
| Closed non-planar loop equilibrium $\|\nabla \cdot \boldsymbol{\sigma}^{\text{ns}}\| / \|\boldsymbol{\sigma}^{\text{ns}}\|_F$ | $8.184 \times 10^{-12}$ | $< 10^{-9}$ |
| Analytical self-force `segment_elastic_self_force_node4` vs. 512-pt self-stress integral | $\text{rel\_err} < 10^{-12}$ (`1.459528e-2` $\mu b^2$) | $< 10^{-12}$ |
| Adaptive `GL8`/`GL4`/`GL2` `segment_pair_pk_forces` nodal-moment accuracy ($d/L \in \{5.0, 1.5, 0.25\}$) | $< 10^{-6},\; < 5 \times 10^{-5},\; < 3 \times 10^{-3}$ | Preserves linear $(1/2 \pm s)$ moment |
| Piecewise-linear `gauss_linking_number` on $R = 50b$ Hopf-linked $\{110\}$ loops ($r_{\text{bind}} = 10b$) | `bound_complexes = 1`, `link_sig = [1]` | Exact integer $\operatorname{Lk} = \pm 1$ |
| Oriented slip-moment $\mathbf{b} \otimes \mathbf{A}$ loop matching (cyclic shift vs. $\mathbf{b} \to -\mathbf{b}$) | Cyclic shift err $< 10^{-12}$; $-\mathbf{b}$ rejected | Gauge-invariant, orientation-faithful |

---

## 2. Two-Plane Superjog Corner Instability (`verify` Part 2)

In BCC crystals, two conjugate $\{110\}$ planes sharing $\mathbf{b} = \frac{1}{2}[111]$ — e.g. $\mathbf{n}_1 = (1\bar{1}0)$ and $\mathbf{n}_2 = (10\bar{1})$ — satisfy $|\hat{\mathbf{n}}_1 \cdot \hat{\mathbf{n}}_2| = \frac{1}{2}$ ($60^\circ$, not $90^\circ$). A naive single-plane shear $\tau_1(\hat{\mathbf{n}}_1 \otimes \hat{\mathbf{b}} + \hat{\mathbf{b}} \otimes \hat{\mathbf{n}}_1)$ leaks $\pm \frac{1}{2}\tau_1$ resolved shear onto $\mathbf{n}_2$.

Using `Mat3::dual_plane_shear(n1, n2, b_hat, 0.015, 0.0)` sets the external resolved shear on $\mathbf{n}_2$ identically to zero ($\hat{\mathbf{n}}_2 \cdot \boldsymbol{\sigma}^{\text{ext}} \cdot \hat{\mathbf{b}} = 0$), isolating pure internal/bowing forces on a Koehler superjogged dipole ($L_0 = 200b$, bridge height $h = 80b$, $36{,}000\,t_0$ bow + $4{,}000\,t_0$ arrest, cross-slip disabled):

| Edge Peierls Friction $\tau_{P,\text{edge}}$ | Segments | Final Line Length | Bridge Span Along $\hat{\mathbf{b}}$ | Active Sources | Detached Loops |
| :--- | ---: | ---: | ---: | ---: | ---: |
| $0.0000\,\mu$ | $102$ | $2672.4\,b$ | **$489.6\,b$** (from $200.0\,b$) | $1$ | $0$ |
| $0.0080\,\mu$ | $70$ | $1649.4\,b$ | **$230.5\,b$** (from $200.0\,b$) | $1$ | $0$ |

**Physical mechanism**: Any single-Burgers network has all $\{110\}$ normals orthogonal to $\mathbf{b}$ ($\operatorname{rank} \le 2$), leaving 1D corner glide along $\pm\hat{\mathbf{b}}$. Sub-critically ($\tau_1 < \tau_{\text{FR}}$), line tension pulls 2-plane corners inward ($L \to 0$). Super-critically ($\tau_1 > \tau_{\text{FR}}$), once the bowing screw span passes semicircle ($\theta > 90^\circ$), its side arms turn into opposite edge segments ($\pm\hat{\mathbf{m}}_1 = \pm(\hat{\mathbf{n}}_1 \times \hat{\mathbf{b}})$), whose external Peach–Koehler force $(\boldsymbol{\sigma}^{\text{ext}}\cdot\mathbf{b}) \times (\pm\hat{\mathbf{m}}_1) = \mp\tau_1 b\,\hat{\mathbf{b}}$ drags the 2-plane corners **outward** at the loop expansion speed (`200b -> 489.6b`), preventing wrap-around self-annihilation behind the bridges (`detached_loops = 0`).

---

## 3. Emission and contact reactions

### 3.1 Tetralock

The active span is 160b, the anchor width is 184b and the initial post length is 88b. Three independent normals, (1,−1,0), (1,0,1) and (0,1,0), give zero endpoint velocity as long as these arms persist. Interior [200] nodes have one assigned plane. Below the junction threshold the code adds two normals perpendicular to the post. At threshold zero those extra normals never activate and the post retains transverse drag 50. The historical setting 0.050 μ is twice the model default and 3.125 times the applied 0.016 μ pulse. The mobility test uses the total local PK force per unit length, so these ratios do not directly predict unlocking. The protocol applies shear for 38,000 t₀ followed by 2,000 t₀ at zero stress, with cross-slip disabled.

At the end of relaxation, `post_segs` counts mesh segments carrying ±[2,0,0] in half-lattice units. `max_post_offset` is the largest lateral distance from one of their endpoints to the nearer of the two original post axes. The probe returns 0.00 for this distance when no post segments survive. `active_sources` counts active complexes under the 180b binding criterion.

### 3.2 Small-Anchor Self-Unzipping (`build_sessile_locked_source`, $W = 38b \ll L = 160b$)
When the anchoring lock loops are much smaller than the active Frank–Read span ($W = 38b, J = 24b$, rank-2 junction line along $\mathbf{n}_{\text{main}} \times \mathbf{n}_{\text{lock}}$), the anchor loops' own shrinking stress $\sim \mu b / (2\pi W) > \tau_{\text{FR}}(L)$ unzips both `[2,0,0]` junctions from behind:
- $\tau_1 = 0.0060\,\mu$: `remaining_[200]_segs = 0`, `active = 0`, `passive_loops = 0` (total collapse).
- $\tau_1 = 0.0120\,\mu$: `remaining_[200]_segs = 0`, `active = 0`, `passive_loops = 1` (anchor destroyed, single unpinned loop left).

### 3.3 Hopf pair

The radius is 60b. Loop A carries ½[111] on (1,−1,0) and B carries ½[−111] on (110). In half-lattice units the two possible products are [0,2,2] and [2,0,0]. Only the latter passes the model's Frank energy filter. The applied shear is resolved on A's plane. Each trajectory starts at |Lk| = 1 and runs to 6000 t₀ with cross-slip disabled.

**Failure traced on the parent revision.** Instrumenting the accepted glide update, point merge, four-arm split, short-edge collapse and coarsening separately gave the following sequence. Times are in t₀. The old spatial hash broke equal-distance ties in unspecified order, so these are individual traces.

| τ/μ | First mixed four-arm contact | Neutral dissociation into two unlinked circuits | Last node removed | Final operator |
|---:|---:|---:|---:|---|
| 0 | 95 | 3560 | 3790.593 | Remesh coarsening |
| 0.004 | 75 | 2830.591 | 4431.716 | Contact merge |
| 0.008 | 65 | 2316.049 | 5814.758 | Contact merge |

The first point merge discarded the approach side. At the neutral split each pair of outgoing arms summed to zero. The trial placed the two pairs at finite offsets, checked final clearance and scored the work of their separating velocities. The winning trial reopened them unlinked. Linking is undefined while the circuits share a point. Once separated each loop could shrink independently. Kirchhoff conservation held throughout.

**Corrected mechanics.** Unreacted distinct glissile lines on intersecting planes experience unilateral core contact. A supporting plane bounds their relative displacement over the accepted linear sweep. A point encounter can become a binary junction when a finite interval of the common plane trace lies inside both capture tubes, the oriented Burgers sum is ⟨100⟩ and the trial tips open under the computed forces. Coarsening and same-line contact also test whether their swept arms pierce a foreign strand. This latter check matters even with correct glide contact, when the hole in a threaded polygon becomes comparable to the capture radius. The test checks every accepted step. The separate attractive-pair test produces a finite ⟨100⟩ connector.

With maximum requested timestep 5 t₀, final lengths at τ/μ = 0, 0.004 and 0.008 were 143.10b, 117.30b and 83.09b. Halving the timestep at 0.004 μ gave |Lk| = 1, six nodes and length 122.24b. The closest distance was 0.123b in the coarser run and 2.000b in the finer run. The glide update constrains relative approach, while local topology edits work at finite capture radius. The surviving link is reproduced more precisely than the final core separation. The finite-time result establishes neither long-time equilibrium nor a cutting stress. Once a real zipper forms, linking of two disjoint circuits is no longer defined.

**OpenDiS cross-check.** OpenDiS revision `7736df5` pins ExaDiS `a1a5deb`. Its retroactive collision module bounds pairs with swept spheres and minimizes segment distance over the timestep as well as over both segments. It splits hit segments as needed, adjusts the collision point for glide constraints and merges the nodes. Its serial topology module tries arm partitions, computes velocities and accepts an opening split by comparing power dissipation with the original node. It also checks short adjacent segments and distinguishes BCC binary-junction geometry. The BCC example uses the proximity collision option, BCC mobility and two sources with an allowed ⟨100⟩ sum. Our supporting-plane update and finite-overlap nucleus are explicit modeling choices. This source comparison gives neither a quantitative validation against ExaDiS trajectories nor a screened-Coulomb cutting stress. [Retroactive collisions](https://github.com/LLNL/exadis/blob/a1a5debb400189f294fcb2a429292c28f757d3e0/src/collision_types/collision_retroactive.cpp) · [Topology](https://github.com/LLNL/exadis/blob/a1a5debb400189f294fcb2a429292c28f757d3e0/src/topology_types/topology_serial.h) · [BCC example](https://github.com/LLNL/exadis/blob/a1a5debb400189f294fcb2a429292c28f757d3e0/examples/04_bcc_junction/test_bcc_junction.py)

---

## 4. Stage-by-Stage Rung 1 Mechanism Traces (`trace`)

### 4.1 Asymmetric 5-Vertex Terrace Source ($L = 240b, h = 158.4b$, $\mathbf{b}\cdot\mathbf{A} = 0$, Stress-Only Period $274{,}000\,t_0$)
A single-Burgers ($\frac{1}{2}[111]$) closed shear loop with one elevated screw span $B \to C$ ($240b$) on $\mathbf{n} = (1\bar{1}0)$, two pure-edge bridges ($158.4b$) on $\mathbf{p} = (10\bar{1})$, and two $45^\circ$-oblique return facets $D \to E \to A$ ineligible for screw cross-slip ($\tau_{P,\text{edge}} = 0.0055\,\mu$, $\tau_{\text{cs}} = 0.010\,\mu$, cross-slip physically enabled throughout all 5 stages):

| Stage | $(\tau_n, \tau_p)/\mu$ | Duration ($t_0$) | Segs | Line Length | Skeleton $(|V^*|, |E^*|)$ | Active / Passive |
| :--- | :---: | ---: | ---: | ---: | :---: | :---: |
| 1. Bow + bridge hold | $(+0.0140, +0.0070)$ | $75{,}000$ | $100$ | $4360.1\,b$ | $(4, 4)$ | $1 / 0$ |
| 2. Cross-slip front transfer | $(+0.0070, +0.0140)$ | $24{,}000$ | $112$ | $4728.1\,b$ | $(8, 8)$ | $1 / 0$ |
| 3. Return to parallel $\mathbf{n}$ | $(+0.0140, +0.0070)$ | $70{,}000$ | $298$ | $13417.3\,b$ | $(12, 12)$ | $1 / 0$ |
| 4. Reverse arm contraction | $(-0.0068, +0.0020)$ | $95{,}000$ | $162$ | $6004.0\,b$ | $(12, 12)$ | $1 / 0$ |
| 5. Zero-stress arrest | $(0, 0)$ | $10{,}000$ | $163$ | $5995.9\,b$ | $(12, 12)$ | $1 / 0$ |

**Why it winds a 12-vertex Koehler spiral instead of detaching a daughter**: Stages 1–3 execute the exact intended $\mathbf{n} \to \mathbf{p} \to \mathbf{n}'$ double-cross-slip transfer (`verts: 4 -> 8 -> 12`), and Stage 4's mild reverse shear ($-0.0068\,\mu$) retracts $55\%$ of the expanded primary-plane perimeter without collapsing the bridges, arresting stably in Stage 5. However, because the exported front returns onto a **parallel $(1\bar{1}0)$ sheet offset by $h_\perp = \frac{\sqrt{3}}{2}\Delta h > r_{\text{ann}}$** (and conservative glide forbids climb across parallel sheets), the antiparallel return arms pass on distinct sheets instead of annihilating to sever the umbilical bridges — converting one 5-vertex terrace into one connected 12-vertex multi-sheet spiral (`active = 1`).

### 4.2 Dual-Species `[2,0,0]` Junction Spine ($L_{\text{junc}} = 240b$, Staggered Diagonal Shear)
Two glissile circuits ($\frac{1}{2}[111]$ on $(1\bar{1}0)$ and $\frac{1}{2}[1\bar{1}\bar{1}]$ on $(101)$) sharing one `[2,0,0]` spine along $\mathbf{e} = \frac{1}{\sqrt{3}}[11\bar{1}]$ with outward-splayed arms balancing zero-stress junction tension:
- Stage 1 ($30\text{k}\,t_0$): `segs = 20`, `[200]_segs = 2`, `active = 1`.
- Stage 2 ($50\text{k}\,t_0$): asymmetric bowing unzips the `[2,0,0]` spine (`[200]_segs = 0`, `segs = 53`).
- Stages 3–5 ($95\text{k}\,t_0$): once unzipped, one circuit contracts away and the other remains an unpinned passive loop (`active = 0, passive = 1`, `segs = 143`).

---

## 5. Four-family search

*(Pending completion of the 104-candidate 22-thread run across `AsymmetricTerrace`, `AsymmetricTerraceExcursion`, `SuperjoggedDipole`, and `DualSpeciesJunction`; full table to be inserted upon exit.)*

---

## 6. Stress windows and link accounting

### 6.1 Exact Worst-Word Peach–Koehler Crosstalk (`crosstalk`)
For a $k$-slot chain along $\hat{\mathbf{n}}_1$ at slot pitch $D$ where slot $m$ carries binary sign state $s_m \in \{+1, -1\}$ ($\mathbf{b} \to \pm\mathbf{b}$ on identical slot geometry, verified free of dangling nodes via `check_invariants`), linear superposition gives the resolved shear at slot $0$'s active bowing midpoint:
$$\tau_0(\mathbf{s}) = \bar{\tau}_0 + \sum_{m \ne 0} c_{0m} s_m, \qquad \max_{\mathbf{s} \in \{\pm 1\}^{k-1}} |\tau_0(\mathbf{s}) - \bar{\tau}_0| = \sum_{m \ne 0} |c_{0m}|.$$
The table gives the measured half-width in units of μ for every pitch and word length in the command. The reference Frank–Read stresses are 0.00129, 0.00378 and 0.01074 μ for spans 900b, 240b and 60b respectively. Opposite extreme words reproduce the sum of absolute coefficients to within 10⁻¹² μ.

| Span, height (b) | Pitch (b) | k=3 | k=5 | k=9 | k=17 |
|---|---:|---:|---:|---:|---:|
| 900, 450 | 80 | 0.00055 | 0.00110 | 0.00210 | 0.00328 |
| | 120 | 0.00055 | 0.00107 | 0.00189 | 0.00224 |
| | 240 | 0.00052 | 0.00088 | 0.00100 | 0.00113 |
| | 480 | 0.00035 | 0.00041 | 0.00046 | 0.00048 |
| 240, 158.4 | 80 | 0.00158 | 0.00249 | 0.00277 | 0.00311 |
| | 120 | 0.00136 | 0.00145 | 0.00172 | 0.00183 |
| | 240 | 0.00009 | 0.00018 | 0.00022 | 0.00024 |
| | 480 | 0.00009 | 0.00011 | 0.00011 | 0.00011 |
| 60, 40 | 80 | 0.00080 | 0.00097 | 0.00104 | 0.00107 |
| | 120 | 0.00038 | 0.00043 | 0.00045 | 0.00046 |
| | 240 | 0.00005 | 0.00006 | 0.00006 | 0.00006 |
| | 480 | 0.00001 | 0.00001 | 0.00001 | 0.00001 |

At k=17 and 80b pitch the extended slot reaches 255.3% of its reference stress. The 240b terrace at 240b pitch reaches 6.3%. A compact closed loop has a far stress of order 1/R³, giving a convergent row sum. These finite-word measurements constrain a specified readout at a specified position.

### 6.2 Two design observations

GPT-6.2 Astra derived the following observations in the Wave 1 review. [Review, §§5–6](reviews/2026-11-28-astra-wave1-review.md)

1. **Second-generation symmetry.** Independent exact translation of each daughter by either **a** or **d** gives positions 2**a**, **a** + **d**, **d** + **a**, 2**d**. Coincidence of the middle descendants leaves their dynamics open. In HighLife (B36/S23), middle replicator descendants annihilate and replication continues in an unbounded Pascal-mod-2 (Sierpiński gasket) pattern. In a crystal opposite-sign loops can annihilate, daughters rotated by a cubic symmetry can follow different paths, and colliding daughters can form another junction or species. Four simultaneous undisturbed translations are a stricter demand than unbounded growth. [David I. Bell’s HighLife examples](https://www.tip.net.au/~dbell/articles/HighLife.zip)
2. **Strand-passage accounting.** For a tree of k−1 unit Hopf bonds with fixed oriented lineages, self-pinches away from other lines preserve the sum of signed links for each pair. Producing two identically oriented copies with no cross-copy links or compensating linked radiation requires at least k−1 units of inter-lineage linking change. With simple passages of one unit, k ≤ 1 + N_cross. Dislocation forest cutting is routine in crystals. The count specifies required events. Their energies, rates and available drive determine whether the cycle can supply them. A junction reaction that mixes lineage labels changes the premises.
