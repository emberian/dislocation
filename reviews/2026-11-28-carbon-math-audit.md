# Adversarial Mathematical and Code Audit: Topological Capacity & Screened-Yukawa MD

*Conducted by Gemini 4 Carbon (High) against the Wave-2 `src/capacity.rs`, `CAPACITY.md`, and `yukawa/` modules authored by GPT-6.2 Astra.*

---

## 1. Topological Capacity Census & Book-Embedding Proof (`src/capacity.rs`, `CAPACITY.md`)

### 1.1 Verified exact results
1. **`shapes(vmax, emax)` completeness & digon-suppression invariant (`src/capacity.rs:65–132`)**:
   - **Small shell ($V \le 6$)**: `small_shapes` augments from `(1, [])` by one edge or self-loop per step *before* applying `nonloop >= 2`, so intermediate leaf/bridge states remain reachable. Any connected multigraph with nonzero Burgers labels satisfying Kirchhoff conservation is **2-edge-connected (bridgeless)** ($\sum_{e \in \partial S} \mathbf{b}_e = \mathbf{0}$ forbids $|\partial S| = 1$), so `nonloop >= 2` discards zero admissible shapes.
   - **Shell $7 \le V \le 9, E \le 9$ (including digon $\to$ self-loop suppression)**: Since $2E \le 18 < 21 \le 3V$ and $\deg_G \ge 2$, $G$ contains a vertex $w$ of total degree $2$ connected to $u, v \in V(G) \setminus \{w\}$. Suppressing $w$ yields $H$ on $V - 1 \ge 6$ vertices. When $u = v$ (a 2-cycle $u \leftrightarrow w$ turning into a self-loop $(u,u)$), $|V(G)| \ge 7 \ge 3$ implies $\{u, w\}$ is a proper nonempty cut of $G$ with zero external edges at $w$, so $\operatorname{nonloop}_H(u) = |\partial_H\{u\}| = |\partial_G\{u, w\}| \ge 2$ by 2-edge-connectivity of $G$, and $H$ remains 2-edge-connected. Induction $9 \to 8 \to 7 \to 6$ hits `small_shapes(6, emax)`, and `shapes` reverses both $(u, u) \mapsto (u, n-1, 2)$ and $(u, v) \mapsto (u, n-1, 1) + (v, n-1, 1)$.
2. **Burnside orbit counting (`fixed_labellings`, `Bags::get`, `census` in `src/capacity.rs:138–410`)**:
   - Endpoint-swap transport along ordered cell-orbit pairs `(x_t, y_t)`, self-loop reversal gauge on the 7 unoriented Burgers axes, conjugacy-class indexing of the 48-element signed hyperoctahedral group $B_3$, and Pólya's unordered pair polynomial $\frac{1}{2}[F_g(x,y)^2 + F_{g^2}(x^2,y^2)]$ are algebraically exact.
3. **Constructive 3D spine-plane embedding (`CAPACITY.md`, `chord_certificate`) & `upper_bits`**:
   - Placing junctions on $[1000i, 0, 0]$ and assigning diagonal $\frac{1}{2}\langle 111 \rangle$ edges to $\{110\}$ spine planes (`(0,1,-1)`, `(0,1,1)`) and axial $\langle 100 \rangle$ edges to $\{100\}$ spine planes (`(0,1,0)`, `(0,0,1)`) prevents any single plane subgraph from having a trivalent balanced vertex (sum of 3 odd integers $\ne 0$; sum of 3 unit-axis vectors of norm $2$ $\ne \mathbf{0}$), ruling out $K_{3,3}$ at $E \le 9$ and guaranteeing planarity on every spine plane.
   - `upper_bits` $\binom{14m^2 + m}{m} \le [\mathrm{e}(14m + 1)]^m$ is a rigorous multiset injection for $e \le m = \lfloor E_{\max}/\ell \rfloor$.

### 1.2 Findings & fixes applied
1. **Axial vs. polar $O_h$ action on Burgers vectors (`CAPACITY.md`, `src/capacity.rs`)**:
   - Under a spatial point-group transformation $\mathbf{x}' = M\mathbf{x}$ ($M \in O_h$), a directed dislocation tangent transforms as $\mathbf{t}' = M\mathbf{t}$ and its FS/RH circuit orientation transforms with $\det M$, so physical Burgers vectors are axial: $\mathbf{b}' = (\det M) M \mathbf{b}$ (`src/topology.rs:590`). Under spatial inversion $M = -I$, $\mathbf{b}' = +\mathbf{b}$.
   - `src/capacity.rs` applies the 48-element signed-permutation group $\mathbf{b} \mapsto M\mathbf{b} \cong O \times \{\pm 1_{\mathbf{b}}\}$ (proper cubic rotations $\times$ global Burgers-sign conjugation $\mathbf{b}_e \mapsto -\mathbf{b}_e$). For chiral cages such as $K_4$ ($6$ fixed-frame states), spatial $O_h$ gives two chiral orbits of size $3$, whereas $O \times \{\pm 1_{\mathbf{b}}\}$ merges them into one orbit of size $6$. Because zero-drive continuum DDD forces are strictly quadratic in $\mathbf{b}$, global $\mathbf{b}_e \mapsto -\mathbf{b}_e$ at fixed coordinates leaves zero-stress mechanical equilibrium invariant (so all $6$ fixed-frame $K_4$ states are valid continuum DDD equilibria), whereas atomistic BCC crystals break $\mathbf{b} \mapsto -\mathbf{b}$ (vacancy $\ne$ interstitial). Clarified explicitly in `CAPACITY.md`.
2. **Alphabet membership check on `(V=2, E=2)` cross-slipped 2-corner loops & CLI edge cases (`src/capacity.rs`, `src/bin/capacity.rs`)**:
   - Added alphabet validation on arrested `Signature`s (rejecting opposite parallel open chords `(u, v, ±b)`, $>2$ components, or unlinked 2-component states as `Outcome::OutsideAlphabet` during `relax` witness collection) and guarded zero-witness `log2()` formatting at budget `0` in `src/bin/capacity.rs`.

---

## 2. Screened-Yukawa PPPM Plugin & Delaunay Burgers-Circuit Tracker (`yukawa/`)

### 2.1 Verified exact results
1. **Helmholtz–Ewald split & `pppm/yukawa` C++ KSpace style (`yukawa/model.py`, `yukawa/screened_mesh.py`)**:
   - Real-space potential $v_{\text{real}}(r) = \frac{1}{2r}[e^{\kappa r}\operatorname{erfc}(\alpha r + t) + e^{-\kappa r}\operatorname{erfc}(\alpha r - t)]$ ($t = \kappa/(2\alpha)$) and analytic force $-dv_{\text{real}}/dr$ match LAMMPS `pair_style table ... RSQ` conventions identically.
   - Reciprocal-space influence factor $\frac{\mathbf{k}\cdot\mathbf{q}_m}{k^2 + \kappa^2} e^{-\kappa^2/(4g_E^2)}$, self-energy shift $g_E(1 - e^{-t^2})/\sqrt{\pi} + \frac{1}{2}\kappa\operatorname{erfc}(t)$, $\mathbf{q}=\mathbf{0}$ Yukawa mode $\frac{2\pi e^{-t^2} Q^2}{\mathcal{V}\kappa^2}$, upstream Coulomb background cancellation $+\frac{\pi Q^2}{2\mathcal{V}g_E^2}$, and all six Voigt components of the screened reciprocal virial correction $\Delta\text{vg}_m = 2\left(\frac{1}{s} - \frac{1}{s+\kappa^2}\right)k_\alpha k_\beta$ are exact.
2. **Isochoric cubic modulus calibration (`yukawa/calibrate.py`) & Delaunay Burgers-circuit closure (`yukawa/track.py`)**:
   - Volume-preserving orthorhombic + shear deformations cancel background pressure $P_0(\mathcal{V})$ identically.
   - Pullback of LAMMPS triclinic scaled coordinates `xs, ys, zs` to unstrained reference lengths preserves periodic continuity across tilted faces, and adjacent-tetrahedron center orientation guarantees Stokes-consistent Burgers flux (`unbalanced_nodes == 0`, `open_ends == 0`).

### 2.2 Bugs caught & fixed
1. **$4\pi$ vertical branch-cut atom overlaps in `yukawa/seed.py` (`edge` quadrupole & `crossed_ribbons`)**:
   - Evaluating `np.angle(np.sin((theta + 1j*z)/2))` separately per core introduced a $2\pi$ jump along the vertical cut $\theta \equiv -\pi \pmod{4\pi}$ ($x = c_x - w/2$). For `screw` the jump was tangential to the cut plane, whereas for `edge` and `crossed_ribbons` (`junction --junction lines`) the jump was normal to the cut plane, creating $1{,}280$ (`r_min = 1.47e-4 a_i`) and $6{,}810$ (`r_min = 6.58e-3 a_i`) overlapping atom pairs below the $0.2\,a_i$ table inner cutoff.
   - **Fix**: Paired opposite-sign cores on each glide plane inside the $2\pi$-periodic meromorphic ratio `np.angle(np.sin((t1 + 1j*z)/2) / np.sin((t2 + 1j*z)/2))`, raising `r_min` to $0.888\,a_i$ (`edge`) and $0.916\,a_i$ (`crossed_ribbons`) with zero overlapping atoms.
2. **Junction-loop boundary taper clearance, thermal multi-arm circuit guard, and `box tilt large` (`yukawa/seed.py`, `yukawa/track.py`, `yukawa/model.py`)**:
   - Enlarged default cubic box for `junction` from `26^3` to `32^3` cells so offset loop rims (`max_extent = 0.377 < 0.40`) stay wholly inside the untapered region (`taper = 1.0`); replaced a `ValueError` raise on non-manifold single-family thermal nodes in `track.py:describe` with `area = None`; and added `box tilt large` in `model.py:start()`.
