# A falsifiable mechanism for self-copying crystal defects

## Bottom line

The strongest minimal candidate supported by the stated physics is **stress-driven fission of a closed dislocation loop**, assisted near the crystallization front by rapid point-defect transport. A parent loop expands under epitaxial misfit stress, develops a narrow neck while moving through generic pinning disorder, and reconnects into two closed loops. The two loops can then separate by glide or climb. Each daughter inherits the parent's Burgers vector and, if no cross-slip or point-defect reaction occurs at fission, its loop type and habit/glide system.

This is genuine `1 -> 2` multiplication: the parent may be consumed, but there are two spatially separated, independently mobile descendants. It is not merely a Frank–Read source emitting defects while remaining the only reproductive entity.

The heredity is nevertheless very limited. The robustly inherited state is a **small discrete alphabet**, principally

\[
 g=(\mathbf b,\mathcal P,q),
\]

where `b` is the Burgers vector, `P` is the glide or habit-plane family, and `q` distinguishes shear, vacancy, and interstitial loops. Loop size, shape, line roughness, and pinning history are candidate geometric traits, not automatically heritable information. Nothing in the supplied physics demonstrates copying of an arbitrary dislocation-network graph. Thus this mechanism could support selection among a finite set of defect variants, but by itself it does not answer Schneider's challenge for a rich, network-like, open-ended replicator.

Sustained multiplication is most plausible in a **finite-width active layer near the moving solid–liquid interface**, where liquid-phase epitaxy renews misfit strain and point defects remain mobile. The cold interior can preserve a lineage and can permit purely glide-driven events under sufficient stress, but climb-assisted copying quenches there.

## 1. The copying mechanism

### 1.1 What physically carries the state?

Represent a loop `C` by its oriented line `X(s)`, local tangent `ξ = ∂X/∂s`, and Burgers vector `b`. A Burgers circuit measures `b`; it is not a continuous label that can drift during an event. Away from dislocation nodes, `b` is constant along a line. At a node, with consistently oriented line directions,

\[
 \sum_j \mathbf b_j=0.
\]

For a simple fission of one isolated loop into two, conservation therefore gives

\[
 \mathbf b_1=\mathbf b_2=\mathbf b_0.
\]

This exact constraint is the main reason that dislocations, unlike an amorphous arrangement of generic strain, offer high-fidelity discrete inheritance.

For a BCC lattice with conventional lattice parameter `a0`, candidate Burgers vectors include `a0/2<111>` and `a0<100>`. The shortest vector is an energetically natural candidate, but the allowed stable loops, their cores, and their preferred glide planes must be established for the screened-Coulomb crystal rather than imported uncritically from a metal. Other candidate state variables are:

- **Glide or habit plane `P`.** A shear loop has `b` in its loop plane and can expand conservatively by glide. A prismatic loop has `b` normal to its loop plane and expands by climb; it can translate along its glide prism.
- **Loop type `q`.** Shear, vacancy, and interstitial loops respond differently to normal stress and point-defect chemical potentials.
- **Line character.** The local angle between `b` and `ξ` distinguishes screw, edge, and mixed segments. It controls anisotropic line energy and mobility, although a spatially averaged character is not necessarily an inherited allele.
- **Network connectivity, if networks are considered.** Node degree, edge connectivity, and the Burgers vector on every edge constitute a much larger state space. Simple loop fission does **not** copy this graph, so it cannot be invoked as inherited state for the minimal mechanism.

The large Zener anisotropy, `A ≈ 8`, is useful because differently oriented variants need not be dynamically equivalent. It also means that an isotropic average shear modulus is insufficient: the modulus and mobility for the actual slip system must be used.

### 1.2 How one loop becomes two

A concrete fission cycle is:

1. **Expansion.** A shear loop expands by glide under resolved shear stress. A prismatic loop instead expands by absorbing or emitting point defects under a mechanical and/or chemical climb force.
2. **Neck formation.** Generic pinning at point defects, compositional fluctuations, or an interface makes different parts of the line move at different speeds. Two lobes expand while a narrow waist connects them. The pinning sites need not contain information and must not be arranged as a bespoke copying machine.
3. **Local reconnection.** Opposing sides of the waist enter core range and reconnect. The only permitted topological operation is the ordinary local dislocation reaction, with Burgers-vector conservation. One connected line becomes two closed lines.
4. **Separation and reset.** The two loops move apart by glide, prismatic glide, or climb. Each must remain above its own critical size and survive long enough to undergo another expansion/fission cycle. Otherwise the event is only transient line rearrangement, not reproduction.

Splitting increases line length and hence usually increases line energy. It is therefore not enough to observe a geometric neck: the driving work must pay for the additional line and core energy and for the reconnection barrier.

A useful line-energy estimate is

\[
 E_{\rm line}\sim \oint T(\theta)\,ds,\qquad
 T(\theta)\sim \frac{\mu_{\rm eff}(\theta)b^2}{4\pi}
 \ln\!\left(\frac{R}{r_c}\right),
\]

up to character-dependent and anisotropic factors. Here `r_c` is a core cutoff and `μ_eff` is the modulus for the relevant deformation mode. Expansion against line tension gives the approximate threshold

\[
 \tau_c(R)\simeq \frac{T}{bR}+\tau_{\rm pin}+\tau_{\rm fric}.
\]

The resolved shear stress is

\[
 \tau=\mathbf m\cdot\boldsymbol\sigma\cdot\mathbf n,
\]

where `n` is the slip-plane normal and `m` the slip direction. During expansion through an area `A`, the stress supplies work of order

\[
 W_{\rm mech}=\int \tau b\,dA.
\]

A necessary constant-drive energetics condition for a completed split is schematically

\[
 \Delta E_{\rm line}+\Delta E_{\rm core}+\Delta E_{\rm pin}
 -W_{\rm mech}-W_{\rm pt}<0,
\]

although a thermally activated barrier can remain even when the final state is favorable. `W_pt` is point-defect chemical work for climb-assisted growth; it is zero for a purely conservative shear-loop event.

For a prismatic loop, the climb force per unit length can be written schematically as

\[
 f_{\rm cl}=b\sigma_n+
 s_q\,\frac{b k_BT}{\Omega}
 \ln\!\left(\frac{c_q}{c_q^{\rm eq}}\right),
\]

where `Ω` is the ionic volume, `σ_n` is the relevant normal stress, and `s_q` selects the sign for vacancy or interstitial growth. The logarithmic term must be calculated from actual formation free energies and defect concentrations. **Abundant vacancies and interstitials are not themselves a free-energy source.** If the defects are at equilibrium, their abundance supplies mobility, not chemical work. Epitaxial stress, compression, or a maintained departure from defect equilibrium must supply the energy.

### 1.3 Why the crystallization front is the favorable habitat

Liquid-phase epitaxy provides a repeatedly renewed mechanical drive. Newly frozen material inherits lateral ion coordinates from the substrate while its equilibrium vertical spacing changes with electron density and composition. This produces a misfit eigenstrain and hence shear stress. The large bulk modulus does not suppress this mechanism: `K >> μ` makes volumetric deformation expensive while leaving comparatively soft shear modes available. In particular, stresses associated with the soft modulus `b11 ≈ 0.0212 n_i Z^2e^2/a_i` can be much smaller than a naive pressure-based estimate.

Define `Γ* = Γ/Γ_M`. Using the stated universal-diffusion parametrization,

\[
 D^*(\Gamma^*)=\frac{787}{\Gamma^*}\exp(-20.0\,\Gamma^*).
\]

If the conventional Coulomb-crystal normalization is used, `D_i = D* ω_p a_i^2`, with `ω_p^2=4πn_iZ^2e^2/M_i`; the normalization must be checked when implementing the law. The important physical point is the exponential dependence, not a particular numerical prefactor. Near the front, `Γ* ≲ 1.2`, point-defect formation and correlated migration permit climb, jog motion, and core repair. At `Γ* >> 1.2`, those processes quench.

Let the active layer have thickness `h`, and let the front move at speed `v_f`. A newly frozen parcel resides there for approximately

\[
 t_{\rm res}=h/v_f.
\]

A climb-assisted replicator must satisfy at least

\[
 t_{\rm copy}\lesssim t_{\rm res},
\]

with enough additional time for its daughters to separate. A more detailed criterion uses the climb length required in one generation, `ℓ_cl`, and requires the relevant diffusive transport time `ℓ_cl^2/D_i` not to exceed the available growth time. Pure glide does not have this diffusion restriction and could occur in a deeper stressed region, but it would cease after locally relieving the stress unless another strain source renewed the drive.

The optimal habitat is therefore not exactly the liquid boundary, nor arbitrarily deep in the star. It is the region where three conditions overlap:

1. sufficient unresolved epitaxial stress;
2. enough thermal/defect mobility for the required glide, climb, and reconnection processes; and
3. enough time before the material is carried into the quenched interior.

Copying consumes misfit energy and locally relaxes stress. Continued generations therefore require outward front propagation or another continuing source of strain. A static, uniformly stressed crystal permits at most a transient burst.

### 1.4 A second possible multiplication mechanism: double cross-slip

A pinned segment of length `L` can operate as a Frank–Read source when approximately

\[
 \tau\gtrsim \tau_{\rm FR}\sim \frac{2T}{bL}.
\]

It emits closed loops and regenerates the pinned segment. **By itself this is amplification, not multiplication of sources.** It becomes relevant to strict self-copying only if double cross-slip creates a second independently pinned source on a parallel plane. The original and new sources then both emit loops with the same Burgers vector. Source length and cross-slip plane could affect activation stress and birth rate.

This is a plausible extension to test, not an assumption. If the new segment never becomes an independent source, or if all descendants merely return to one original source, the strict `1 -> 2` test fails. Neither loop fission nor double cross-slip copies an arbitrary network's adjacency graph.

## 2. Mutation, loss, heredity, and selection

### 2.1 Physical error and loss channels

Errors should be counted per attempted fission generation, not per unit simulation time. The main channels are:

- **Cross-slip:** changes the glide plane without changing `b`; it is a plane-family mutation and can also prevent clean fission.
- **Dislocation reactions at collisions:** reactions such as `b1 + b2 -> b3`, when energetically allowed, can change the discrete allele. Coalescence can instead reduce two replicators to one.
- **Climb and point-defect exchange:** absorption or emission changes loop area and can convert or destroy vacancy/interstitial character. Jogs can pin the line or redirect later motion.
- **Thermal nucleation of unrelated loops:** creates new lineages with no parent. It is contamination of the descendant population, not inheritance from the seeded parent.
- **Environmentally controlled reorientation:** local stress or composition, rather than the parent, selects the daughter plane or shape. This can mimic heredity unless different parents are tested in the same environment.
- **Reproductive loss:** shrinkage below the critical radius, annihilation at the front or a boundary, immobilization at pins, collision with another defect, or failure of the neck to reconnect before the stress relaxes.
- **Core-scale reconstruction during pinch-off:** the actual screened-Coulomb core may annihilate the waist, form a jogged segment, or nucleate unrelated defects instead of producing two clean loops. Continuum line dynamics cannot rule any of these out.

For activated channel `j`, an approximate probability during a generation of duration `t_g` is

\[
 p_j=1-\exp\!\left[-t_g\,\nu_j
 \exp\!\left(-\frac{\Delta G_j(\boldsymbol\sigma,T)}{k_BT}\right)\right].
\]

The rates must include stress-assisted, deterministic pathways where appropriate; an Arrhenius expression alone is not a substitute for the dynamics. There is a tradeoff: higher near-front mobility speeds copying but also increases climb, cross-slip, annihilation, and mutation rates.

### 2.2 What makes one variant out-reproduce another?

Different `g` values have different Schmid factors, line tensions, critical radii, mobilities, pinning thresholds, and interactions with point defects. A loop whose Burgers vector and plane align with the dominant epitaxial stress can expand sooner and fission more often. A variant with a large critical radius may shrink or remain pinned under the same stress. Vacancy and interstitial variants can have different survival probabilities under the local chemical potential.

Let `β_g` be the rate of attempted fission per parent, `S_g` the probability that an attempt produces at least two viable, faithful daughters, and `δ_g` the irreversible loss rate. In a simplified well-mixed lineage model,

\[
 \dot n_g=r_g n_g+J_g+\text{mutation fluxes},
 \qquad r_g\simeq \text{(net successful birth rate)}_g-\delta_g,
\]

where `J_g` is the spontaneous-nucleation rate. A successful event consumes one parent and produces two daughters, so its net contribution to the population is `+1`; unsuccessful events can contribute loss. The full event bookkeeping, rather than this scalar approximation, should be used in the simulation.

Competition arises even without direct encounters. Rapid copiers relax the shared misfit stress and can starve slower variants. Prismatic loops can deplete a shared point-defect supersaturation, and variants can compete for a finite density of pinning sites. Thus natural selection requires both heritable differences and a shared limiting resource; different loop energies alone are not selection.

Astrophysical persistence requires more than a positive instantaneous birth rate. The expected number of successful faithful generations during `t_res` must be nonzero and the lineage's net growth must exceed loss. Otherwise freezing preserves isolated defects but does not produce a growing descendant population.

## 3. A minimal first-principles test

### 3.1 The hypothesis and the non-negotiable success test

The sharp hypothesis is:

> For at least two distinct parent loop variants, there is a nonzero range of misfit strain, temperature, and generic pin density in which one parent spontaneously produces two spatially separated, independently mobile daughters, and the daughter-state distribution depends on the parent state after conditioning on the environment.

A successful demonstration must satisfy all of the following:

1. **Multiplication:** at least two viable daughter replicators result from one parent, not one persistent source plus non-reproducing debris.
2. **Separation:** the daughters have no shared line and move apart by more than a core/loop interaction scale; their subsequent dynamics must be independently trackable.
3. **Viability:** each daughter remains above its critical size and survives long enough to attempt another cycle. At least two successive fission generations are required for a claim of replication.
4. **Parent-specific inheritance:** different parents in the same environment produce statistically different descendant states, and the same parent retains its allele across environment swaps.
5. **Nonzero astrophysical window:** fission occurs below homogeneous failure and below the rate of unparented defect production that would erase lineage information, and it occurs rapidly enough for the relevant front residence time.

A Burgers-vector match alone is not sufficient, especially in a line model that enforces its conservation. That conservation is a physical input; spontaneous fission, daughter viability, and nontrivial inheritance are the predictions to be tested.

### 3.2 Mesoscopic model: anisotropic discrete dislocation dynamics

The minimal mesoscopic model is **discrete dislocation dynamics (DDD) coupled to a moving epitaxial eigenstrain field**, not a scalar defect-density equation. A density model cannot measure lineage or topology.

#### State

- Piecewise-linear dislocation lines with node positions `X_a`.
- An oriented Burgers vector `b_e` on every edge, conserved at every node.
- A locally allowed glide plane and a loop-type label where climb is modeled.
- Point-defect concentration fields if climb is included.
- Generic quenched pinning sites or a composition interface, with no pin pattern specially designed for a chosen parent.
- One initial parent loop per run. Do not continually reseed parents or insert daughters by hand.

#### Elasticity and epitaxial drive

Solve anisotropic mechanical equilibrium in a local slab:

\[
 \partial_j\sigma_{ij}=0,\qquad
 \boldsymbol\sigma=\mathsf C:
 \left[\boldsymbol\varepsilon(\mathbf u)-\boldsymbol\varepsilon^*(z,t)\right].
\]

Construct `C` using the relativistic-electron bulk modulus `K`, `c44`, and `b11=(c11-c12)/2` in the stated ratios. Do not replace the crystal by an isotropic medium. The eigenstrain represents liquid-phase epitaxy,

\[
 \boldsymbol\varepsilon^*=\operatorname{diag}
 (\varepsilon_\parallel,\varepsilon_\parallel,\varepsilon_\perp),
\]

with lateral spacing locked to the substrate and vertical spacing determined by local equilibrium density and the mechanical boundary conditions. Scan the stated misfit range `10^-3–0.05`. Both stress-controlled and finite-slab, stress-relaxing calculations are needed: the first identifies thresholds, while the second prevents an unphysical infinite energy reservoir.

Use a local slab periodic in the lateral directions, with a fixed epitaxial substrate at the bottom and a moving solid–liquid boundary at the top. The front advances at `v_f`; newly added material acquires the substrate-locked lateral state. The boundary can absorb dislocations. Temperature and `D_i` follow `Γ*(z)`, so material leaves the active layer as the front advances. There must be no special “replication zone” force: only the elastic, thermal, chemical, and boundary fields enter the dynamics.

#### Line motion

The Peach–Koehler force per unit length is

\[
 \mathbf f_{\rm PK}=(\boldsymbol\sigma\cdot\mathbf b)\times\boldsymbol\xi.
\]

The total force also contains the variational line-tension force, core/anisotropy corrections, pinning, and any osmotic climb force. A convenient overdamped form is

\[
 B_g v_g=f_g,\qquad B_c v_c=f_c,
\]

in the local glide and climb directions, with threshold behavior where appropriate. `B_c` must diverge as `D_i` quenches; glide drag should be measured or bounded independently rather than assumed proportional to diffusion. Thermal noise, if included, must satisfy fluctuation–dissipation and be checked against deterministic stress-assisted pathways.

Cross-slip, jog formation, climb reactions, and line reconnection must be **generic local rules**, with energy barriers and mobilities calibrated from atomistics where possible. In particular, reconnection may depend only on local line geometry, Burgers vectors, separation, and energy change. There must be no rule keyed to “parent,” “generation,” or a desired daughter state. Pinch-off occurs only if the ordinary dynamics reaches core range.

This is the central limitation of DDD: enforcing Burgers conservation makes daughter-`b` agreement partly tautological, and a permissive reconnection rule can manufacture fission. Therefore DDD can determine population dynamics and parameter windows, but it cannot by itself establish that the core-scale fission is physical.

### 3.3 Fidelity and lineage measurements

For each parent allele `g`, record the complete event tree using connected-component and Burgers-circuit analysis. Condition all statistics on the local stress, temperature, composition, and pin realization.

Define:

- `R`: number of separated, viable daughter replicators after an event.
- **Two-copy probability:** `B_g = Pr(R >= 2 | one parent g)`.
- **Faithful two-copy probability:** `F_g = Pr(R >= 2 and every viable daughter has allele g | one parent g)`.
- **Conditional discrete fidelity:** `C_g = F_g/B_g` when `B_g > 0`.
- **Loss:** `L_g = Pr(R < 2 | one parent g)`; separately report annihilation, pinning, coalescence, and front escape.
- **Mutation matrix:** `P(h | g)` for each daughter allele `h`, including cross-slip and reaction products. Report the per-daughter error `1-P(g|g)` as well as the stricter per-generation failure `1-C_g`.
- **Spontaneous background:** `J_g`, measured in identical no-parent controls. Report the fraction of observed descendants attributable to the seeded lineage rather than counting all new loops as copies.

For `N` equally sampled parent alleles, a useful normalized summary is

\[
 \mathcal H=1-\frac{1}{\ln N}\sum_g p_g\,H[P(\cdot|g)],
\]

where `H` is Shannon entropy. `𝓗 = 1` denotes deterministic allele inheritance and `𝓗 = 0` denotes outcomes independent of the parent in the maximally mixed case. This summary must accompany, not replace, the full transition matrix.

For a continuous geometric trait such as radius, estimate the parent–daughter regression

\[
 \beta_R=\frac{\operatorname{Cov}(\ln R_p,\overline{\ln R_d})}
 {\operatorname{Var}(\ln R_p)}
\]

after conditioning on environment. A nonzero correlation in one environment is not enough. Use parent-environment crossovers: two parent types in one environment must remain distinguishable, and one parent type in several environments must retain its discrete allele. If radius or shape is set entirely by current stress and pins, it is phenotype, not heritable genotype.

Finally, measure `t_copy`, net birth and loss rates, and the number of faithful generations completed before quench. Vary line discretization, core cutoff, slab size, pin density, and front speed until event probabilities converge.

### 3.4 Controls and outcomes that falsify the mechanism

The following controls are essential:

- **No misfit/no chemical drive:** no sustained net copying should occur.
- **No parent, same drive:** measures spontaneous defect production and reveals false lineage growth.
- **Different parents, identical environments:** tests whether descendants actually depend on parental state.
- **Same parent, swapped environments:** separates inherited state from environmental templating.
- **Deep-crystal control:** climb-assisted copying should quench with `D_i`; if the proposed mechanism is specifically climb-assisted and continues unchanged, the model is wrong. A glide-only version instead predicts weak diffusion dependence.
- **No generic pins and varied random pins:** determines whether necking requires an improbably specific pin geometry.
- **Stress-relaxing finite domain:** tests whether copying exhausts its own energy supply and whether front renewal is actually sufficient.

The mechanism is falsified or severely restricted if any of the following holds:

1. The expanding loop always reaches the defect-free breaking regime, estimated by the stated `0.05–0.10` shear strain range, before it can neck and fission. Then `τ_c` exceeds the usable stress window.
2. Core-scale evolution produces annihilation or one jogged line rather than two viable loops.
3. Daughters form but shrink, remain permanently pinned, or cannot complete a second generation.
4. Parent identity has no measurable effect on descendant state once environment is controlled.
5. Unrelated nucleation dominates parented births, so there is no meaningful lineage even though defect density rises.
6. The copying time exceeds `t_res`, or stress relaxation stops the process before net population growth.

A negative result for arbitrary network copying would **not** falsify minimal loop-allele replication; conversely, successful loop-allele replication would not demonstrate network replication.

### 3.5 Direct screened-Coulomb atomistics

The decisive core-scale test is molecular dynamics of ions interacting through

\[
 V(r)=\frac{Z^2e^2}{r}e^{-r/\lambda_e},
 \qquad
 M_i\ddot{\mathbf r}_i=-\nabla_i\sum_{j<k}V(r_{jk}),
\]

with the neutralizing degenerate-electron background represented by the screening and pressure model. A minimal study uses a BCC slab, lateral periodic boundaries, and one relaxed parent loop inserted through its displacement field. Apply the same anisotropic misfit and thermal conditions as in DDD, without any topological reconnection rule. Defect identities, Burgers vectors, and connected lineages are measured afterward.

Use two stages:

1. **Local loop simulation.** Determine actual stable Burgers vectors, loop planes, core structures, glide/climb mobilities, pinning strengths, critical stresses, and whether necks reconnect into two loops. Compare variants at equal driving and use multiple thermal seeds. This is the cleanest test of the elementary copier.
2. **Solid–liquid interface simulation.** Maintain a temperature/`Γ` profile and, where feasible, a density or composition gradient so liquid-phase epitaxy itself generates the misfit. Measure the active-layer width, defect supersaturation, natural pinning environment, and absorption at the front. This tests the habitat rather than assuming it.

Thermostats should act as thermal reservoirs and must be checked for artificial suppression or enhancement of slow solid dynamics. System-size and strain-rate convergence are essential. Gigayear front propagation cannot be simulated directly; accelerated MD can falsify local mechanisms and supply rates, but extrapolation to the stellar front requires the mesoscopic model and explicit rate theory.

Atomistics and DDD answer different questions:

- **Atomistics** is first-principles at the core scale and can discover unexpected reactions. It is the required test of whether fission and mutation channels exist. Its limitations are length, time, high strain rates, and rare-event statistics.
- **DDD** is appropriate for many micrometer-to-macroscopic generations, lineage statistics, front transit, stress relaxation, and selection. Its limitations are assumed slip systems, mobility laws, core cutoffs, and reconnection rules.

The strongest minimal program is therefore hybrid: use atomistics to validate or reject the elementary event and parameterize its barriers, then use DDD to test repeated generations and competition. If no physical atomistic fission pathway exists below failure, no mesoscopic population model can rescue the mechanism.

## 4. Scope of the conclusion

The physically defensible proposal is a **finite-alphabet dislocation-loop replicator**, powered by epitaxial shear and, for prismatic variants, nonequilibrium point-defect chemical work. Burgers topology supplies discrete fidelity; front-generated misfit supplies energy; necking and local reconnection supply `1 -> 2` multiplication; stress orientation, mobility, and survival supply selection. The near-front diffusion maximum creates a plausible but demanding active window, while cold material acts mainly as an archive.

This is a sharp, testable extension beyond generic dislocation multiplication, not evidence that such replicators actually occur in white dwarfs. Most importantly, conservation of `b` is not a mechanism for copying an entire defect network. A claim of complex hereditary physiology would require an additional, explicit graph-duplication process and equally direct evidence that descendant connectivity—not just defect type or density—tracks the parent.
