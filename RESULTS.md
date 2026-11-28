# RESULTS.md — Verified 3D Dislocation Dynamics Probes, Replication Search, and Physical Bounds

All numerical results below are reproduced from a clean checkout via:

```sh
cargo test --release
cargo run --release -- verify
cargo run --release -- probe
cargo run --release -- crosstalk
cargo run --release -- trace
cargo run --release -- search 22
```

Parameters unless noted: non-singular isotropic BCC elasticity ($\mu = 1$, $\nu = 0.32$, core width $a = 2b$, core cutoff $r_0 = 0.5b$, annihilation/reaction capture radius $r_{\text{ann}} = 3b$), primitive $\frac{1}{2}\langle 111 \rangle$ glissile dislocations on $\{110\}$ planes reacting into $\langle 100 \rangle$ binary junctions, zero artificial fixed-coordinate node flags, and strict structural/Kirchhoff/in-plane invariant checks (`DislocationNet::check_invariants`).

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

## 3. Rung 0 Loop Emission vs. Small-Anchor Self-Unzipping and Hopf-Link Collapse (`probe`)

### 3.1 Rank-3 0D-Pinned `[2,0,0]` Triple-Junction Source (`build_tetralock_source`, $L = 160b$)
Intersecting $\mathbf{b}_{\text{main}} = \frac{1}{2}[111]$ on $(1\bar{1}0)$, $\mathbf{b}_{\text{lock}} = \frac{1}{2}[1\bar{1}\bar{1}]$ on $(101)$, and $\mathbf{b}_{\text{junc}} = [100]$ (`[2,0,0]` in half-lattice units) on $(010)$ produces triple junctions with
$$\det \begin{pmatrix} 1 & -1 & 0 \\ 1 & 0 & 1 \\ 0 & 1 & 0 \end{pmatrix} = -1 \ne 0 \quad (\operatorname{rank} = 3),$$
locking the source endpoints in **0D ($\mathbf{V} \equiv \mathbf{0}$)** by conservative glide constraints alone, with wide ($W = 1.15L$) anchor closures ($38{,}000\,t_0$ pulse + $2{,}000\,t_0$ relax):

| Applied Shear $\tau_1 / \mu$ | Segments | Total Line Length | Active Complexes | Detached Passive Loops | Outcome |
| :--- | ---: | ---: | ---: | ---: | :--- |
| $0.0040$ | $50$ | $1048.7\,b$ | $1$ | $0$ | Sub-critical bow |
| $0.0080$ | $88$ | $2038.9\,b$ | $1$ | $0$ | Super-critical bow |
| $0.0120$ | $138$ | $3557.1\,b$ | $1$ | $0$ | Kidney wrap around `[2,0,0]` posts |
| **$0.0160$** | $175$ | $4698.5\,b$ | $2$ | **$1$** | **Self-annihilates behind posts; detaches closed Rung 0 loop** |

### 3.2 Small-Anchor Self-Unzipping (`build_sessile_locked_source`, $W = 38b \ll L = 160b$)
When the anchoring lock loops are much smaller than the active Frank–Read span ($W = 38b, J = 24b$, rank-2 junction line along $\mathbf{n}_{\text{main}} \times \mathbf{n}_{\text{lock}}$), the anchor loops' own shrinking stress $\sim \mu b / (2\pi W) > \tau_{\text{FR}}(L)$ unzips both `[2,0,0]` junctions from behind:
- $\tau_1 = 0.0060\,\mu$: `remaining_[200]_segs = 0`, `active = 0`, `passive_loops = 0` (total collapse).
- $\tau_1 = 0.0120\,\mu$: `remaining_[200]_segs = 0`, `active = 0`, `passive_loops = 1` (anchor destroyed, single unpinned loop left).

### 3.3 Catenated Hopf-Link Collapse & Cutting (`build_hopf_linked_loops`, $R = 60b$, $6{,}000\,t_0$)
Testing Schneider's (1977, Fig. 2) catenated memory primitive — two Hopf-linked glissile loops ($\mathbf{b}_1 = \frac{1}{2}[111]$ on $(1\bar{1}0)$, $\mathbf{b}_2 = \frac{1}{2}[\bar{1}11]$ on $(110)$, initial $|\operatorname{Lk}| = 1$):
- $\tau = 0.0040\,\mu$ and $0.0080\,\mu$: both unpinned loops contract under positive line tension $\Gamma_l$, collide at the core, and **annihilate to zero segments** (`complexes = 0, nodes = 0`). Unpinned glissile Hopf links are *not* passive equilibrium memory states at low Peierls friction; surviving zero-stress relaxation requires $R > \Gamma_l / (\tau_P b)$ or multi-plane sessile junctions.
- $\tau = 0.0120,\,0.0160,\,0.0240\,\mu$ (resolved on $(1\bar{1}0)$): Loop 1 expands while unloaded Loop 2 contracts into it and cuts/reconnects (`complexes = 1, max |Lk| = 0`).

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

## 5. Multi-Family Parallel Search Across 104 Rung 1 Candidates (`search`)

*(Pending completion of the 104-candidate 22-thread run across `AsymmetricTerrace`, `AsymmetricTerraceExcursion`, `SuperjoggedDipole`, and `DualSpeciesJunction`; full table to be inserted upon exit.)*

---

## 6. Exact Rung 2b Bounds: Worst-Word $1/r$ Crosstalk and Topological Link Conservation

### 6.1 Exact Worst-Word Peach–Koehler Crosstalk (`crosstalk`)
For a $k$-slot chain along $\hat{\mathbf{n}}_1$ at slot pitch $D$ where slot $m$ carries binary sign state $s_m \in \{+1, -1\}$ ($\mathbf{b} \to \pm\mathbf{b}$ on identical slot geometry, verified free of dangling nodes via `check_invariants`), linear superposition gives the resolved shear at slot $0$'s active bowing midpoint:
$$\tau_0(\mathbf{s}) = \bar{\tau}_0 + \sum_{m \ne 0} c_{0m} s_m, \qquad \max_{\mathbf{s} \in \{\pm 1\}^{k-1}} |\tau_0(\mathbf{s}) - \bar{\tau}_0| = \sum_{m \ne 0} |c_{0m}|.$$
Measured exact worst-word half-width $\sum_{m \ne 0} |c_{0m}|$ (and percentage of $\tau_{\text{FR}}(L)$):

| Slot Architecture | Pitch $D$ ($D/L$) | $k = 3$ | $k = 5$ | $k = 9$ | $k = 17$ | Scaling Regime |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Extended line slot** ($L=900b, h=450b$, $\tau_{\text{FR}} = 0.00129\mu$) | $80b$ ($0.09$) | $0.00055\mu$ ($43.0\%$) | $0.00110\mu$ ($85.3\%$) | $0.00210\mu$ (**$163.5\%$**) | $0.00328\mu$ (**$255.3\%$**) | Logarithmic $H_m$ ($1/r$ unscreened) |
| | $120b$ ($0.13$) | $0.00055\mu$ ($42.7\%$) | $0.00107\mu$ ($83.5\%$) | $0.00189\mu$ (**$146.7\%$**) | $0.00224\mu$ (**$174.4\%$**) | Logarithmic $H_m \to$ dipole |
| | $240b$ ($0.27$) | $0.00052\mu$ ($40.7\%$) | $0.00088\mu$ ($68.0\%$) | $0.00100\mu$ ($78.0\%$) | $0.00113\mu$ ($87.9\%$) | Near-field crossover |
| **Rung-1 terrace slot** ($L=240b, h=158.4b$, $\tau_{\text{FR}} = 0.00378\mu$) | $80b$ ($0.33$) | $0.00158\mu$ ($41.7\%$) | $0.00249\mu$ ($65.8\%$) | $0.00277\mu$ ($73.4\%$) | $0.00311\mu$ ($82.4\%$) | Bound near-field ($D < L$) |
| | $120b$ ($0.50$) | $0.00136\mu$ ($36.1\%$) | $0.00145\mu$ ($38.3\%$) | $0.00172\mu$ ($45.4\%$) | $0.00183\mu$ ($48.4\%$) | Dipole $1/R^2$ crossover |
| | $240b$ ($1.00$) | $0.00009\mu$ ($2.3\%$) | $0.00018\mu$ ($4.8\%$) | $0.00022\mu$ ($5.9\%$) | $0.00024\mu$ ($6.3\%$) | Closed multipole $1/R^3$ |
| | $480b$ ($2.00$) | $0.00009\mu$ ($2.5\%$) | $0.00011\mu$ ($2.8\%$) | $0.00011\mu$ ($3.0\%$) | $0.00011\mu$ ($3.0\%$) | $\zeta(3)$-convergent tail |
| **Compact loop slot** ($L=60b, h=40b$, $\tau_{\text{FR}} = 0.01074\mu$) | $80b$ ($1.33$) | $0.00080\mu$ ($7.4\%$) | $0.00097\mu$ ($9.0\%$) | $0.00104\mu$ ($9.7\%$) | $0.00107\mu$ ($9.9\%$) | $\zeta(3)$-convergent ($< 10\%$ as $k \to \infty$) |
| | $240b$ ($4.00$) | $0.00005\mu$ ($0.5\%$) | $0.00006\mu$ ($0.5\%$) | $0.00006\mu$ ($0.6\%$) | $0.00006\mu$ ($0.6\%$) | $\zeta(3)$-convergent ($< 0.7\%$ as $k \to \infty$) |

### 6.2 Three Exact Structural Obstructions
1. **Second-Generation Translational Coincidence (`a + d` Collision)**: If a deterministic, translation-invariant 1-period map sends an isolated parent $X$ to $(X + \mathbf{a}) \sqcup (X + \mathbf{d})$, independent evolution in generation 2 places the four descendants at $2\mathbf{a},\; \mathbf{a}+\mathbf{d},\; \mathbf{d}+\mathbf{a},\; 2\mathbf{d}$: **the middle two coincide at $\mathbf{a} + \mathbf{d}$**. Any genuine multi-generation crystal replicator ($1 \to 2 \to 4$) must break independent translational invariance via mutual $1/r$ rerouting ($\eta > r_{\text{bind}}/2$), conjugate-plane symmetry breaking, or alternating daughter orientations.
2. **Elastic Binding vs. Crosstalk Dilemma**: In the line-like regime ($D \ll L$, required whenever slots stay within strong elastic dipole binding $D \lesssim h$), worst-word crosstalk grows as $\frac{\mu b}{2\pi D}(H_{\lfloor(k-1)/2\rfloor} + H_{\lceil(k-1)/2\rceil}) \le \delta$, capping $k$ to small integers ($k \le 3\text{–}5$ before $\sum |c_{0m}|$ overwhelms switching margins). Separating compact closed loops to $D \ge L$ restores bounded $\zeta(3)$ crosstalk ($\propto D^{-3}$), **at the price of losing elastic dipole binding** ($\tau_{\text{bind}} \propto D^{-3} \ll \tau_{\text{drive}}$).
3. **Topological Link-Conservation Bound ($k \le 1 + N_{\text{cross}}$)**: If slots at $D \ge L$ are instead held together topologically by a tree of $k-1$ unit Hopf links (Schneider 1977 Model 1), local self-pinch and disjoint cross-slip preserve signed inter-lineage Gauss linking sums $\Lambda_{ij}$. Producing two mutually unlinked, internally Hopf-bound daughters doubles total tree linking from $k-1$ to $2(k-1)$ and therefore requires **at least $k-1$ inter-lineage strand-crossing reconnections per cycle**: $k \le 1 + N_{\text{cross}}$. With self-reconnection only ($N_{\text{cross}} = 0$), $k \le 1$.
