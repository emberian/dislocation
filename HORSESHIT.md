# HORSESHIT.md — What Is Still Wrong, Fake, or Unfinished Here

A candid audit of every place where the current simulator, models, or search procedures still cut corners on the real physics of white-dwarf Coulomb crystals and accretion-disc plasmas, paired with what it will take to fix each one.

---

## 1. Isotropic $\nu = 0.32$ Elasticity Pretending to Be a White-Dwarf Coulomb Crystal

- **What the code does now**: [`src/elasticity.rs`](src/elasticity.rs) implements the Cai–Arsenlis–Weinberger–Bulatov (2006) non-singular continuum kernel for an **elastically isotropic** solid with default metal Poisson ratio $\nu = 0.32$.
- **Why that is wrong for a white dwarf**:
  1. **Extreme cubic shear anisotropy ($A \approx 8$)**: Horowitz & Hughto (2008, Table II) measured $b_{11} = \frac{1}{2}(c_{11} - c_{12}) \approx 0.0212\,n_i Z^2 e^2 / a_i$ and $c_{44} \approx 0.1700\,n_i Z^2 e^2 / a_i$ in BCC Coulomb crystals — a Zener anisotropy ratio $A = c_{44}/b_{11} \approx 8.0$ (compare Fe $A \approx 2.4$, W $A \approx 1.0$). At $A = 8$, the orientation-dependent line stiffness $\Gamma(\theta) = E(\theta) + E''(\theta)$ can turn **negative** over angular sectors, driving spontaneous sharp kinks/cusps on bowed loops and radically altering whether binary $\langle 100 \rangle$ or ternary $\frac{1}{2}\langle 111 \rangle$ multi-junctions zip or unzip.
  2. **Near-incompressibility ($\nu \approx 0.495\text{–}0.498$)**: Relativistic degenerate electrons supply a bulk modulus $K \gg \mu_{\text{eff}}$ ($K/\mu_{\text{eff}} \sim 10^2\text{–}2.4 \times 10^2$ in C/O cores), pushing the effective isotropic Poisson ratio to $\nu \approx 0.495\text{–}0.498$, not $0.32$.
- **What replaces it**: Non-singular anisotropic Stroh / spherical-harmonic segment elasticity (Yin, Barnett & Cai 2010; Lazar & Po 2015) using the actual $(b_{11}, c_{44}, K)$ tensor of a screened BCC Coulomb lattice, plus immediate $\nu \in \{0.32, 0.495\}$ comparison sweeps in the isotropic kernel.

---

## 2. Deterministic Threshold Screw Cross-Slip Instead of BCC Core Physics

- **What the code does now**: [`apply_cross_slip`](src/network.rs) finds contiguous near-screw chains ($\theta \le 16^\circ$, length $\ge L_{\text{cs}}$) and deterministically switches an 88%-trimmed pure-screw span onto whichever conjugate $\{110\}$ plane has $|\tau_{\text{cand}}| > \max(\tau_{\text{cs}}, 1.15\,|\tau_{\text{cur}}|)$, iterating in segment-index order.
- **Why that is horseshit**:
  1. **Non-planar 3-fold BCC screw cores**: A $\frac{1}{2}\langle 111 \rangle$ screw dislocation in BCC does not sit passively on a discrete $\{110\}$ tag waiting to jump; its core spreads across three $\{110\}$ planes simultaneously, moving by thermally or stress-activated kink-pair nucleation (Arsenlis et al. 2007 Appendix C; Ito & Vitek 2001).
  2. **Sign-blind $|\tau|$ and missing non-Schmid / twinning–antitwinning asymmetry**: Taking $|\tau|$ makes $+\mathbf{s}$ and $-\mathbf{s}$ screw fronts equally eligible under uniform external shear and ignores Escaig (non-glide) stresses and $\{112\}$ twinning/antitwinning bias — the exact physical asymmetries that could selectively cross-slip an advancing front while leaving its opposite return screw behind.
  3. **Sequential mutation bias**: Updating the graph mid-loop changes internal stresses seen by later chains in the same step and depends on node-ID ordering.
- **What replaces it**: Simultaneous snapshot evaluation of kink-pair / pencil-glide screw velocity $\mathbf{v}_{\text{screw}}(\boldsymbol{\sigma})$ (Arsenlis et al. 2007 Appendix C) with explicit signed twinning/antitwinning and Escaig stress terms calibrated from small-box Yukawa atomistics.

---

## 3. Lumped Diagonal Mobility, Hard-Cutoff Peierls Subtraction, and Explicit Stiffness

- **What the code does now**: [`compute_forces_and_velocities`](src/network.rs) sums scalar half-length drags (`drag_glide = 1.0`, `drag_line = 0.08`) per node, subtracts a scalar Peierls force threshold `f_thresh` abruptly, and integrates with an explicit Heun predictor–corrector capped by `max_step_disp = 0.70b` and no step-budget guard in `run_stages`.
- **Why that bites**:
  1. **Missing coupled variational drag matrix**: Arsenlis et al. (2007, Eqs. 8–12) assemble the coupled linear system $\sum_j \mathbf{B}_{ij}\mathbf{V}_j = \mathbf{F}_i$ over segments. Lumping half-lengths onto nodes distorts corner velocities where short bridges meet long bowed arcs.
  2. **Tangential chatter & stiff dipole trapping**: Because `drag_line = 0.08` has $12.5\times$ lower damping than transverse glide and zero Peierls barrier, curvature gradients or close parallel-plane dipoles ($h_\perp \le r_{\text{ann}}$, rightly forbidden from climbing together) can drive rapid tangential/near-core oscillations that crush explicit $\Delta t \to 10^{-2}\,t_0$ for ratusan-thousand substeps.
- **What replaces it**: Sparse assembled nodal mobility solve (`faer` / `nalgebra`), smooth regularized viscoplastic Peierls law $v \propto (\|\tau\| - \tau_P)_+^p$, swept-segment continuous collision detection (`parry3d-f64`), semi-implicit line-tension stepping, and an explicit step-count ceiling in `run_stages`.

---

## 4. Zero Direct Atomistic Calibration on Screened Yukawa Dislocation Cores

- **What is missing in the literature and here**: Horowitz & Kadau (2009), Caplan et al. (2018), Baiko (2024), and Caplan & Yaacoub (2024) simulated bulk shear moduli, homogeneous breaking strain, grain boundaries, and point-defect diffusion in Yukawa crystals — **none of them measured the Peierls barrier, core spreading radius $a$, kink-pair enthalpy, or $\langle 100 \rangle$ junction core energy of an isolated $\frac{1}{2}\langle 111 \rangle$ dislocation in a Yukawa BCC lattice**.
- **Consequence**: Every Peierls threshold (`peierls_edge = 0.0055 mu`, `tau_cs = 0.0095 mu`, `peierls_junction_100 = 0.025 mu`) in our DDD search is currently an uncalibrated material hypothesis! If a classical Yukawa BCC crystal at $\Gamma = 200\text{–}500$ has ultra-low Peierls friction ($\tau_P < 10^{-4}\mu$), then 2-plane superjog bridges *cannot* hold against line tension without active holding shear or 3-plane junctions.
- **What fixes it**: A standalone $5 \times 10^4$-ion periodic quadrupole / cylinder Yukawa molecular-dynamics kernel (`V(r) = (Z^2 e^2 / r) exp(-r / lambda_e)`) that relaxes a single $\frac{1}{2}[111]$ screw and a $(1\bar{1}0)$ edge dislocation and measures $\tau_P^{\text{screw}}$, $\tau_P^{\text{edge}}$, and core width $a$ from first principles.

---

## 5. Direct $O(N_s^2)$ Pair Forces and Degree-4-Only Node Dissociation

- **Direct $O(N_s^2)$ scaling**: Evaluating all $\binom{N_s}{2}$ segment pairs directly is clean and exact up to $N_s \sim 150$, but quadratic blow-up throttles multi-generation crystal runs once bowed spirals and emitted loop clouds reach $N_s \sim 500\text{–}2000$. Replacing far-field pairs ($d > 4L$) with a $p=3$ Barnes–Hut / Fast Multipole octree over closed-circuit slip moments $\mathbf{b}\otimes\mathbf{A}$ cuts step cost from $O(N_s^2)$ to $O(N_s \log N_s)$.
- **Degree $\ge 5$ nodes freeze**: `dissociate_4nodes` only tests degree-4 nodes at a single trial split distance `0.75 * r_dis`. Multi-junction collisions creating degree-5+ nodes are never split, and Bulatov et al.'s (2006) ternary symmetric 4-nodes (`1/2[111] + 1/2[-1,1,1] + 1/2[1,-1,1] -> 1/2[-1,-1,1]`) — which *do* act as indestructible regenerative loop emitters in BCC — have not yet been tested as Rung 1 / Rung 2 scaffolds!

---

## 6. Skeleton Matching Is Not Yet a Certified Return Map (and Accretion-Disc MHD Is Still Untouched)

- **Approximate skeleton matching vs. genuine limit cycles**: Even with oriented loop slip-moments $\mathbf{b}\otimes\mathbf{A}$, branch arc lengths, and rigid translation checks, finding $\mathcal{P}_1, \mathcal{P}_2$ within $\varepsilon = 0.32$ after one period $T$ does not prove stable asymptotic attraction over $n \to \infty$ generations. Worse, our own analytical **Second-Generation Translational Coincidence Obstruction** shows that any deterministic translation-invariant $1 \to 2$ map $X \mapsto (X + \mathbf{a}) \sqcup (X + \mathbf{d})$ puts two of the four second-generation descendants right on top of each other at $\mathbf{a} + \mathbf{d}$ unless near-field elastic interaction or internal state alternation breaks symmetry!
- **Accretion-disc computing (`README.md`'s second problem) has zero simulation code yet**: [`SOURCES.md`](SOURCES.md) §4 proved that Orion's Arm's *Plasma Processor* relies on fictional magnetic-monopole `"magmatter"`, leaving open the real magnetohydrodynamic question: can linked magnetic flux tubes (carrying conserved magnetic helicity $\mathcal{H}_m = \int \mathbf{A}\cdot\mathbf{B}\,d^3x$, the exact continuum twin of Gauss linking on dislocation lines) implement a restoring gate in resistive/Hall MHD? None of that MHD physics is built in this repo yet.
