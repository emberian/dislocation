# Level of Description and Concrete Definition of Dislocation Copying

This document resolves the two design problems posed in `START.md`:
1. **Level of description**: choosing between atomistic molecular dynamics (MD) and three-dimensional nodal discrete dislocation dynamics (DDD), with concrete data structures, asymptotic and wall-clock costs, and physical/numerical failure modes.
2. **Definition of copying**: defining what a localized dislocation pattern is, when two patterns are equivalent, what distinguishes loop multiplication from 0-bit source self-reproduction and $k$-bit heritable replication, and how to search for self-copying patterns without baking artificial pinning or cellular-automaton rules into the substrate.

---

## 1. Level of Description: Why Nodal 3D DDD Is Required (and Why Neither Atomistics Nor 2D Suffices)

### 1.1 The physical stress and length-scale window
In a body-centered cubic (BCC) crystal with shear modulus $\mu$, Poisson ratio $\nu$, and primitive Burgers vector magnitude $b = \frac{\sqrt{3}}{2}a_0$ (for $\frac{1}{2}\langle 111 \rangle$ dislocations):
- **Driving stress.** Homogeneous failure in a defect-free crystal gives a bulk comparison scale of order 0.05–0.10 μ. Junction motion and forest cutting have their own local force balances. The simulator probes share no measured Yukawa junction threshold. Low-drive, widely separated bulk loops are one regime, and the tetralock pulse reaches 0.016 μ.
- **Minimum source length scale**: A pinned dislocation segment of span $L$ activates as a Frank–Read source above
  $$\tau_{\text{FR}}(L) \approx \frac{\mu b}{2\pi(1-\nu/2)L}\ln\!\left(\frac{L}{a}\right),$$
  where $a \sim (1.5\text{–}3)\,b$ is the dislocation core radius. With $a = 2b$ and $\nu = 0.32$, activation at $\tau/\mu = 5 \times 10^{-3}$ requires $L \gtrsim 168\,b$ ($L = 120\,b$ activates at $\tau/\mu \approx 6.46 \times 10^{-3}$), and at $\tau/\mu = 2 \times 10^{-3}$ requires $L \gtrsim 528\,b$ (for screw segments, higher edge side-arm energy raises the bowing threshold further by $\sim 1/(1-\nu)$).
- **Minimum decoupling volume**: An emitted loop expands to width $\sim 3L$ before pinching off behind fixed or 3-plane-locked posts, and closed-loop dipole/loop stress ($\sigma_{\text{loop}} \sim \frac{\mu b A_{\text{loop}}}{\pi R^3}$) drops below $1\text{–}5\%$ of $\tau_{\text{FR}}$ at center-to-center separation $R \gtrsim 3L\text{–}6L$. Thus a minimal single-duplication domain spans linear size $D \approx 1500\,b\text{–}4000\,b$.

### 1.2 Quantitative cost of atomistic MD in this window
In a BCC crystal ($2$ ions per cubic cell of edge $a_0 = \frac{2}{\sqrt{3}}b$), a cubic box of edge $D = 2500\,b \approx 2165\,a_0$ contains
$$N_{\text{ions}} = 2 \times (2165)^3 \approx 2.03 \times 10^{10}\text{ ions}.$$
- **Short-range EAM/Lennard-Jones crystal** ($\sim 60$ neighbors/ion): one force step evaluates $\sim 6 \times 10^{11}$ pair interactions. Sub-sonic glide over $\Delta x \sim 1500\,b$ at $v \lesssim 0.05\,c_s$ takes $\gtrsim 3 \times 10^4\,b/c_s \sim 3 \times 10^5$ MD steps per stress cycle ($\sim 2 \times 10^{17}$ pair evaluations per candidate per cycle).
- **Screened Coulomb (Yukawa) white-dwarf/crust crystal** ($V(r) = \frac{Z^2 e^2}{r} e^{-r/\lambda_e}$): accurate shear moduli $b_{11}$ and $c_{44}$ require cutoff $r_c \ge 10\,\lambda_e$ ($\approx 17.5\,a_i$ at $Z = 29.4$, $\approx 30\,a_i$ at $Z = 6$ carbon), giving $\sim 5400\text{–}27\,000$ neighbors per ion (Horowitz & Hughto 2008; Horowitz & Kadau 2009) — roughly $10^2\times$ more pair work per ion-step than Lennard-Jones.

These counts apply to the chosen large, weakly driven bulk system. Near the melting front, GPU Yukawa MD at 10⁷–10⁸ ions can test threading, diffusion and local junction strengths. The chosen cutoff and system size should converge the observable of interest. A universal MD-to-DDD wall-time ratio has yet to be established. [Model limits and community implementations](HORSESHIT.md)

### 1.3 Why 2D point-dislocation models and cellular automata shrink the question
- **2D dislocation dynamics cannot represent the physics**: In 2D (straight parallel infinite lines piercing a plane), dislocation lines cannot curve, bow, pinch off closed loops, form Hopf links, undergo screw cross-slip, or zip 3D binary $\langle 100 \rangle$ junctions. Every mechanism proposed by Frank & Read (1950) and Schneider (1977) is strictly three-dimensional.
- **Lattice cellular automata beg the question**: Replacing continuous nodal positions and $1/r$ Peach–Koehler elasticity with discrete Boolean update rules assumes signal restoration by fiat. The central physical problem is whether *dissipative continuum line elasticity with crystallographic slip constraints* supports discrete, heritable, self-copying states despite $1/r$ elastic crosstalk and line-tension collapse.

### 1.4 Chosen level: 3D Nodal Discrete Dislocation Dynamics with Crystallographic Slip Constraints
We adopt **3D nodal DDD** in the non-singular isotropic continuum formulation of Cai, Arsenlis, Weinberger & Bulatov (2006) and Arsenlis et al. (2007), specialized to **BCC crystallography** ($\frac{1}{2}\langle 111 \rangle$ glissile dislocations on $\{110\}$ planes reacting to form $\langle 100 \rangle$ junction dislocations) in an **open (infinite) elastic crystal** under spatially uniform, time-dependent external stress $\boldsymbol{\sigma}^{\text{ext}}(t)$.

Working in infinite $\mathbb{R}^3$ (rather than a small periodic box) eliminates a major artifact documented in Arsenlis et al. (2007, §2.2): expanding loops wrapping around periodic boundaries and annihilating or colliding with their own periodic images, which could masquerade as self-interaction or destroy escaping radiation loops artificially.

---

## 2. Concrete Data Structures, Invariants, Costs, and Failure Modes

### 2.1 Data structures
1. **Exact crystallographic integers (zero-drift topology)**:
   - `BurgersInt([i32; 3])`: Burgers vector in units of $\frac{1}{2}a_0$. Primitive glissile BCC vectors are the 8 signed permutations of $[\pm 1, \pm 1, \pm 1]$ ($\|\mathbf{b}\| = b$); binary sessile junction vectors are the 6 signed permutations of $[\pm 2, 0, 0]$ ($\|\mathbf{b}\| = \frac{2}{\sqrt{3}}b$), formed via reactions such as
     $$[1, 1, 1] + [1, -1, -1] = [2, 0, 0] \qquad \left(\|\mathbf{b}_{\text{junc}}\|^2 = \tfrac{4}{3}b^2 < b^2 + b^2 = 2b^2\right).$$
   - `PlaneInt([i32; 3])`: slip-plane Miller normal $\mathbf{n} \in \{(1,\bar{1},0), (1,1,0), (1,0,\bar{1}), (1,0,1), (0,1,\bar{1}), (0,1,1)\}$ (canonicalized so the first non-zero entry is $+1$). Conservative glide holds iff exact integer dot product $\mathbf{b} \cdot \mathbf{n} == 0$.
2. **Directed topological graph (`DislocationNet`)**:
   - `nodes: Vec<Option<Node>>` indexed by `NodeId(u32)` with a free-list for $O(1)$ insertion/deletion.
   - Each `Node` stores:
     - `pos: [f64; 3]` (units of $b$),
     - `vel: [f64; 3]` (units of $b / t_0$, where $t_0 = B_0 / \mu$),
     - `force: [f64; 3]` (units of $\mu b^2$),
     - `arms: SmallVec<[Arm; 4]>` where `Arm { to: NodeId, b: [i32; 3], plane: [i32; 3] }`.
   - Each node obeys the same mobility law. A ⟨100⟩ arm with local PK force per length below the specified junction threshold times its Burgers magnitude contributes two additional normals perpendicular to its line. This phenomenological transverse pin acts on the post interior as well as its tips.
3. **Structural invariants verified after every topological step ($O(N_{\text{node}})$)**:
   - **Degree bound**: $\deg(i) \ge 2$ for every active node (no open dislocation endpoints inside the crystal).
   - **Antisymmetry**: $(i \to j, \mathbf{b}, \mathbf{n}) \in \text{arms}[i] \iff (j \to i, -\mathbf{b}, \mathbf{n}) \in \text{arms}[j]$.
   - **Simplicity**: no self-loops ($i \to i$) and at most one segment between any pair $\{i, j\}$ (double edges collapse immediately by summing `b`, deleting the edge if $\mathbf{b}_1 + \mathbf{b}_2 = \mathbf{0}$).
   - **Kirchhoff–Burgers conservation**: $\sum_{a \in \text{arms}[i]} a.\text{b} = [0, 0, 0]$ in exact integer arithmetic at every node $i$.
   - **Conservative-glide orthogonality**: for every glissile $\frac{1}{2}\langle 111 \rangle$ arm, $a.\text{b} \cdot a.\text{plane} == 0$.

### 2.2 Physics operators and computational costs
Let $N_s$ be the number of undirected segments and $N_n$ the number of active nodes ($N_n \le N_s \le \frac{3}{2}N_n$ typically):
1. **Nodal forces ($O(N_s^2)$ direct pairwise evaluation)**:
   - Each segment $e = (\mathbf{x}_1 \to \mathbf{x}_2, \mathbf{b}')$ generates the exact Cai–Arsenlis–Weinberger–Bulatov (2006) non-singular stress tensor $\boldsymbol{\sigma}^{\text{ns}}_e(\mathbf{x}; a)$ in closed analytical form (Cai et al. 2006 Appendix B; Arsenlis et al. 2007 Appendix A).
   - Self-force $\mathbf{f}^{\text{s}}_{ij}$ uses the exact analytical formula (Arsenlis et al. 2007 Appendix A.3) plus core line-tension/torque force $\mathbf{f}^{\text{c}}_{ij} = \epsilon_c(\mathbf{b}_{ij}, \mathbf{t}_{ij})\mathbf{t}_{ij} + (\mathbf{I} - \mathbf{t}_{ij}\otimes\mathbf{t}_{ij})\cdot\partial_{\mathbf{t}}\epsilon_c$ (Eq. 7).
   - Segment–segment Peach–Koehler nodal force $\mathbf{f}^{kl}_{ij} = \| \mathbf{l}_{ij} \| \int_{-1/2}^{1/2} (\tfrac{1}{2}-s)[(\boldsymbol{\sigma}^{\text{ns}}_{kl}(\mathbf{x}_{ij}(s)) \cdot \mathbf{b}_{ij}) \times \mathbf{t}_{ij}]\,ds$ uses distance-adaptive Gauss–Legendre quadrature (`GL8` for $d/\max(L,a) \le 1.2$, `GL4` for $1.2 < d/\max(L,a) \le 5.5$, and `GL2` for $d/\max(L,a) > 5.5$, preserving exact linear nodal moments in the far field and verified against 512-point reference quadrature in unit tests).
   - **Cost**: Direct $O(N_s^2)$ force evaluation requires $\frac{1}{2}N_s^2 \approx 4.5 \times 10^4$ pair integrals at $N_s = 300$, while independent candidate trajectories run embarrassingly in parallel across CPU threads.
2. **Crystallographic subspace projection & anisotropic Peierls mobility ($O(N_n)$)**:
   - Smooth degree-2 nodes split projected forces into tangential node redistribution along the line (`drag_line`, zero Peierls barrier) and transverse physical glide (`drag_glide`, subject to screw/edge Peierls lattice friction $\tau_P^{\langle 111 \rangle}$). Sessile $\langle 100 \rangle$ junction segments evaluate local Peach–Koehler stress per unit length at their midpoint and lock transverse motion below $\tau_P^{\langle 100 \rangle}$.
   - At zero climb ($B_{\text{climb}} \to \infty$), node $i$'s velocity $\mathbf{V}_i$ must satisfy $\mathbf{V}_i \cdot \hat{\mathbf{n}}_a = 0$ for every incident constrained glide plane $\hat{\mathbf{n}}_a$. Orthogonal projection onto $\bigcap_{a \in \text{arms}[i]} \ker(\hat{\mathbf{n}}_a^\top)$ yields:
     - 1 plane $\implies$ 2D planar glide;
     - 2 distinct planes $\mathbf{n}_1, \mathbf{n}_2 \implies$ **1D collinear glide along $\mathbf{n}_1 \times \mathbf{n}_2$**;
     - $\ge 3$ independent planes ($\det[\mathbf{n}_1, \mathbf{n}_2, \mathbf{n}_3] \ne 0$) $\implies$ **0D physical pinning ($\mathbf{V}_i = \mathbf{0}$)** while all three assigned planes persist.
3. **Coherent-chain stress-driven screw cross-slip ($O(N_s)$)**:
   - Maximal contiguous chains of near-screw $\frac{1}{2}\langle 111 \rangle$ segments on a common $\{110\}$ plane whose end-to-end screw projection exceeds $L_{\text{cs}}$ (independent of mesh size $L_{\max}$) evaluate the resolved Peach–Koehler glide force on the two conjugate $\{110\}$ planes $\mathbf{n}' \perp \mathbf{b}$. When $f_{\perp}(\mathbf{n}') > \max(\tau_{\text{cs}} b,\; (1 + \delta_{\text{cs}})|f_{\perp}(\mathbf{n})|)$, the pure-screw central span switches onto $\mathbf{n}'$ with interior degree-2 discretization nodes so it can bow immediately.
4. **Adaptive remeshing and contact reactions**
   - Remeshing bisects segments with $\|\mathbf{l}\| > L_{\max}$ (and physical-to-physical glissile spans lacking an interior node) and coarsens collinear degree-2 nodes while always preserving at least one mobile interior node per physical branch.
   - A spatial hash finds nearby segments. For smooth, distinct Burgers families on intersecting planes the trial zipper spans two capture radii along the intersection, fits inside both capture tubes and must open under the computed velocities. Unreacted cores retain their separation during glide via an inequality on the swept segments. Shortening a threaded loop also requires clearance over the triangle swept by a local merge. The contact solve can scan all segment pairs. [Regression and reference comparison](RESULTS.md#33-hopf-pair)


### 2.3 Key physical and numerical failure modes
1. **Superjog inward-glide collapse (discovered analytically from Peach–Koehler kinematics)**:
   When a $\frac{1}{2}[111]$ screw segment on $\mathbf{n}_1 = (1\bar{1}0)$ cross-slips onto $\mathbf{n}_2 = (01\bar{1})$ by height $h$ and returns to a parallel $(1\bar{1}0)$ plane, the two connecting superjogs of length $h$ are pure-edge segments whose glide plane is $\mathbf{n}_2$ and whose **glide direction is $\pm\hat{\mathbf{b}} = \pm\frac{1}{\sqrt{3}}[111]$**. Although the superjogs cannot move perpendicular to $\mathbf{n}_2$ without climb, bowing of the segment of span $L$ on $\mathbf{n}_1$ pulls its two corner nodes **inward along $\mp\hat{\mathbf{b}}$** — which *is* a conservative glide motion of the superjogs! Without either (i) Peierls friction $\tau_{P,\text{edge}}$ on $\mathbf{n}_2$, (ii) simultaneous resolved shear $\tau_{\mathbf{n}_2,\mathbf{b}}$ holding the superjog dipole apart, or (iii) conversion of the corners into sessile $\langle 100 \rangle$ junctions, a double-cross-slipped Frank–Read source spontaneously collapses its own span $L \to 0$ instead of emitting loops.
2. **Core-regularization pass-through**: If $\tau_{\text{ext}}$ exceeds the maximum regularized dipole attraction $\sim \frac{\mu b}{4\pi(1-\nu)a}$ and $\Delta t$ is too large, opposite-sign segments can cross without triggering annihilation. Prevented by bounding $\tau_{\text{ext}} \ll \frac{\mu b}{4\pi a}$ and enforcing $\max_i \|\mathbf{V}_i\|\Delta t \le \frac{1}{4}r_{\text{ann}}$.
3. **Chord-coarsening plane violation**: Merging two segments with different `glide_plane` values would create a segment violating $\mathbf{l}_{ij} \cdot \mathbf{n} = 0$. Prevented by prohibiting coarsening across plane-change corners unless one segment shrinks below $r_{\text{ann}}$ (annihilating the jog).
4. **Runaway line-length explosion (strain hardening)**: Unbounded driving above $\tau_{\text{FR}}$ causes exponential segment multiplication ($N_s \to 10^5$), blowing up simulation cost without producing cleanly separated daughters. Bounded stress pulses (duty-cycled $\boldsymbol{\sigma}^{\text{ext}}(t)$ followed by zero-stress relaxation) both reflect episodic astrophysical stress storms and enforce clean topological arrest between generations.

---

## 3. Concrete Definition of Copying for Dislocation Patterns

### 3.1 Isolating individuals: the binding graph $\mathcal{B}_{r_{\text{bind}}}(G)$
At the end of a relaxation phase ($\boldsymbol{\sigma}^{\text{ext}} = \mathbf{0}$, network relaxed to quasi-static mechanical equilibrium), let $\{C_1, \dots, C_m\}$ be the connected components of the dislocation graph $G$. Because two Hopf-linked loops or a tightly bound dipole have no shared vertices yet form a single mechanical unit, define the **binding graph** $\mathcal{B}_{r_{\text{bind}}}(G)$ on $\{C_1, \dots, C_m\}$ with an edge $(C_a, C_b)$ iff:
1. **Topological linking**: $|\operatorname{Lk}(\gamma_a, \gamma_b)| \ge 1$ for some fundamental cycles $\gamma_a \subset C_a$, $\gamma_b \subset C_b$, where the Gauss linking number is computed exactly on piecewise-linear cycles, **or**
2. **Elastic binding**: $\min_{\mathbf{x} \in C_a, \mathbf{y} \in C_b} \|\mathbf{x} - \mathbf{y}\| \le r_{\text{bind}}$, where $r_{\text{bind}} = \frac{\mu b}{2\pi \tau_{\text{ref}}}$ is the distance at which monopole-cancelled loop stress ($\sim \frac{\mu b R_{\text{loop}}^2}{R^3}$) or dipole stress ($\sim \frac{\mu b h}{2\pi R^2}$) falls well below activation thresholds (concretely $r_{\text{bind}} = 2 L_0$, twice the reference source span).

Each connected component $\mathcal{P}$ of $\mathcal{B}_{r_{\text{bind}}}(G)$ is a **candidate localized pattern**. A component consisting of a single planar unpinned loop (zero nodes of degree $\ge 3$ and zero plane-change corners) is classified as **passive loop radiation**; all components with $\ge 1$ physical junction node ($\deg \ge 3$), $\ge 2$ distinct glide planes (jogged/cross-slipped topology), or non-zero internal linking $\operatorname{Lk} \ne 0$ are **active complexes**.

### 3.2 Pattern equivalence $\mathcal{P}_1 \cong_\varepsilon \mathcal{P}_2$
Contract every interior degree-2 discretization node $v$ whose two incident arms share the same `(b, plane)` to obtain the **topological skeleton** $\operatorname{Skel}(\mathcal{P}) = (V^*, E^*, \mathbf{L})$:
- $V^*$ contains only physical junction nodes ($\deg \ge 3$) and plane-change corner nodes ($\deg = 2, \mathbf{n}_1 \ne \mathbf{n}_2$).
- Each skeleton branch $e = (u \to w) \in E^*$ carries exact labels $(\mathbf{b}_e \in \mathbb{Z}^3, \mathbf{n}_e \in \mathbb{Z}^3)$ and geometric span $\Delta\mathbf{x}_e = \mathbf{x}_w - \mathbf{x}_u$ (or loop diameter vector for vertex-free cycles).
- $\mathbf{L}$ is the matrix of integer Gauss linking numbers between fundamental cycles of $\operatorname{Skel}(\mathcal{P})$.

Two active complexes satisfy **strict translational equivalence** $\mathcal{P}_1 \cong_\varepsilon \mathcal{P}_2$ (respectively **crystallographic equivalence** $\mathcal{P}_1 \cong_{\varepsilon, O_h} \mathcal{P}_2$) iff there exists a skeleton graph isomorphism $\phi: \operatorname{Skel}(\mathcal{P}_1) \to \operatorname{Skel}(\mathcal{P}_2)$ (and $g = I$, respectively $g \in O_h$) preserving all $(\mathbf{b}_e, \mathbf{n}_e)$, all cycle linking numbers $\mathbf{L}$, and branch spans within relative tolerance $\varepsilon$:
$$d_{\text{span}}(\mathcal{P}_1, \mathcal{P}_2) = \max_{e \in E^*_1} \frac{\|\Delta\mathbf{x}_{\phi(e)} - g(\Delta\mathbf{x}_e)\|}{\max(\|\Delta\mathbf{x}_e\|, b)} \le \varepsilon.$$

### 3.3 The four-rung hierarchy (separating multiplication, autocatalysis, and heredity)
Under a fixed, spatially uniform periodic stress protocol $\boldsymbol{\sigma}^{\text{ext}}(t + T) = \boldsymbol{\sigma}^{\text{ext}}(t)$ in an otherwise defect-free crystal ($\emptyset \xrightarrow{T} \emptyset$):

| Rung | Name | Operational Criterion after Period $T$ | Heritable Information |
| :--- | :--- | :--- | :--- |
| **0** | **Loop multiplication** | $\mathcal{P}(0) \to \mathcal{P}_1 \sqcup R_1 \sqcup \dots \sqcup R_m$ with $\mathcal{P}_1 \cong_\varepsilon \mathcal{P}(0)$ and all $R_k$ passive unpinned loops. Active source count: $1 \to 1$. | $0$ bits (not self-reproduction) |
| **1** | **Source self-reproduction** | $\mathcal{P}(0) \to \mathcal{P}_1 \sqcup \mathcal{P}_2 \sqcup \mathcal{R}$ with $\mathcal{P}_1 \cong_\varepsilon \mathcal{P}(0)$, $\mathcal{P}_2 \cong_\varepsilon \mathcal{P}(0)$, $\operatorname{dist}(\mathcal{P}_1, \mathcal{P}_2) > r_{\text{bind}}$, and isolated $\mathcal{P}_2$ itself duplicates in period $2T$ ($1 \to 2 \to 4$). | $0$ bits (solves Schneider 1977 §5 network replication) |
| **2a** | **Species-heritable copying** | A single blind protocol $\boldsymbol{\sigma}^{\text{ext}}(t)$ (e.g., $O_h$-symmetric multiaxial cycle) duplicates each of $M \ge 2$ distinct states $\{\mathcal{P}^{(s)}\}_{s=1}^M$ faithfully: $\mathcal{P}^{(s)} \to \mathcal{P}_1^{(s)} \sqcup \mathcal{P}_2^{(s)} \sqcup \mathcal{R}$ with $\mathcal{P}_a^{(s)} \cong_\varepsilon \mathcal{P}^{(s)}$ and $\mathcal{P}^{(s)} \not\cong_{2\varepsilon} \mathcal{P}^{(s')}$, where $s$ is bounded by crystallographic species/chirality. | $\log_2 M > 0$ bits (bounded by crystal symmetry) |
| **2b** | **Combinatorial / polymeric copying** | As in 2a, but $s = (s_1, \dots, s_k) \in \Sigma^k$ indexes a *single bound complex* ($\mathcal{B}_{r_{\text{bind}}}$-connected!) of arbitrary length $k$ whose sequence $(s_1, \dots, s_k)$ is copied into a spatially separated bound daughter complex. | $k \log_2 |\Sigma|$ bits (a fixed read/write architecture can have a finite stress margin) |

---

Two qualifications apply to these operational criteria. If two identical translated daughters repeat the same spatial offsets independently, their middle descendants coincide at **a + d**. They may annihilate or react, and a cubic rotation of one daughter changes the next offsets. For a tree of k−1 unit Hopf bonds whose signed lineages persist, **k ≤ 1 + N_cross** counts how many inter-lineage passages the drive must supply. Ordinary forest cutting provides such events. GPT-6.2 Astra derived both design observations. [Wave 1 review](reviews/2026-11-28-astra-wave1-review.md) · [Examples and assumptions](RESULTS.md#62-two-design-observations)

## 4. Concrete Search Space and Experimental Plan

Rather than blindly mutating random 3D tangles (almost all of which either shrink to zero under line tension or explode into unstructured forest hardening), we structure the search constructively up the rungs:

1. **Verification of physical primitives**:
   - Verify $\nabla \cdot \boldsymbol{\sigma}^{\text{ns}} = \mathbf{0}$ and nodal virtual-work consistency $\mathbf{F}_i^{\text{PK}} = -\partial E^{\text{ns}} / \partial \mathbf{x}_i$.
   - Reproduce Rung 0 Frank–Read loop pinch-off from a physically pinned segment (both $3$-plane corner pinning and sessile $[100]$ junction pinning) and verify the direction of superjog drift when $\tau_{P,\text{edge}} = 0$.
2. **Search for Rung 1 (0-bit self-reproducing source in pure crystal)**:
   - Parameterize multi-stage periodic stress protocols $\boldsymbol{\sigma}^{\text{ext}}(t)$:
     - **Stage 1 (Primary bowing)**: shear $\tau_1$ resolved on primary plane $\mathbf{n}_1$ bows a source of span $L_0$ out to radius $\sim L_0$.
     - **Stage 2 (Cross-slip kick)**: pulse $\tau_2$ resolved on cross-slip plane $\mathbf{n}_2 \perp \mathbf{b}$ drives the leading screw front onto $\mathbf{n}_2$ by height $h > h_{\text{pass}}$, creating two edge superjogs of height $h$.
     - **Stage 3 (Return & pinch-off / stabilization)**: return screw front to parallel plane $\mathbf{n}_1$ at offset $h$, emit/separate the parent and daughter complexes by $D_{\text{sep}} > r_{\text{bind}}$, and relax ($\boldsymbol{\sigma}^{\text{ext}} = \mathbf{0}$).
   - Search over $(\tau_1, t_1, \tau_2, t_2, \tau_3, t_3, \tau_{P,\text{edge}}, \tau_{\text{cs}}, L_0)$ and junction-assisted topologies to test whether $\mathcal{P}_2$ stabilizes with span $L_{\text{daughter}} \in [(1-\varepsilon)L_0, (1+\varepsilon)L_0]$ and duplicates again in generation 2 ($1 \to 2 \to 4$).
3. **Search for Rung 2a (multi-species heritable replicators under a single blind multiaxial drive) and Rung 2b (bound multi-slot complexes & $1/r$ crosstalk bound)**:
   - Test an $O_h$-symmetrized 4-subcycle multiaxial protocol driving all four $\frac{1}{2}\langle 111 \rangle$ Burgers species: verify whether each distinct Burgers/chirality state $\mathcal{P}^{(s)}$ ($s \in \{1,\dots,M\}$) selectively duplicates into $\mathcal{P}_1^{(s)} \sqcup \mathcal{P}_2^{(s)}$ without cross-contaminating other states.
   - Bind $k \ge 2$ source slots at spacing $D_{\text{slot}} \le r_{\text{bind}}$ (and via sessile $[100]$ junctions $\frac{1}{2}[111] + \frac{1}{2}[1\bar{1}\bar{1}] = [100]$) encoding $s \in \{0,1\}^k$, measure the Peach–Koehler crosstalk perturbation $\Delta \tau_{\text{slot}}(D_{\text{slot}}, k)$ across slots, and determine either a working bound $k$-bit copier or the quantitative upper bound $I_{\max}$ imposed by $1/r$ elastic interference vs. binding distance.
