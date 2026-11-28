# Primary-Source Audit

Every outside claim in `README.md` and `sources/47-claude-orions-arm.md` is checked below against primary literature, separating what was read in full, what could not be inspected directly, and where the secondary summaries diverge from the primary texts.

---

## 1. Primary Sources Read in Full

1. **Jean Schneider (1977)**, *"A model for a non-chemical form of life: Crystalline physiology"*, *Origins of Life* **8**(1), 33–38 (`doi:10.1007/BF00930937`, PMID `896190`, received 10 November 1976; Groupe d'Astrophysique Relativiste, Observatoire de Meudon).
   - **What was read**: Complete text of all six pages (Abstract, §§1–5, Acknowledgement, References, and captions of Figures 1–8).
   - **What could not be inspected directly**: The publisher's scanned PDF on SpringerLink is behind institutional authentication, so the bitmap line drawings of Figures 1–8 were not viewed visually; only their captions and Schneider's prose descriptions were read.
2. **Liam Jones (2024)**, *"Crystallographer's Nightmare"*, *Orion's Arm — Encyclopedia Galactica*, `https://www.orionsarm.com/eg-article/6761e62070495` (initially published 2024-12-17), together with companion articles *"Siloen"* (`https://www.orionsarm.com/eg-article/6761eac00a51e`) and *"Crystallographer's Reverie"* (`https://www.orionsarm.com/eg-article/6761ee1e11ca0`). Read in full.
3. **F. C. Frank and W. T. Read, Jr. (1950)**, *"Multiplication Processes for Slow Moving Dislocations"*, *Physical Review* **79**(4), 722–723 (`doi:10.1103/PhysRev.79.722`), and **Frederick Seitz (1950)**, *"Prismatic Dislocations and Prismatic Punching in Crystals"*, *Physical Review* **79**(4), 723–724. Read in full.
4. **Wei Cai, Athanasios Arsenlis, Christopher R. Weinberger, and Vasily V. Bulatov (2006)**, *"A non-singular continuum theory of dislocations"*, *Journal of the Mechanics and Physics of Solids* **54**(3), 561–587 (`doi:10.1016/j.jmps.2005.09.005`).
   - **What was read**: Complete prose text (pp. 561–587, §§1–8 and Appendices A–C).
   - **What could not be inspected directly**: Display-math blocks in the 2006 text extraction were omitted where rasterized in the source PDF; the exact closed-form non-singular stress and nodal-force equations of Cai et al. (2006) were read and verified in full from Appendix A of Arsenlis et al. (2007) below.
5. **A. Arsenlis, W. Cai, M. Tang, M. Rhee, T. Oppelstrup, G. Hommes, T. G. Pierce, and V. V. Bulatov (2007)**, *"Enabling strain hardening simulations with dislocation dynamics"*, *Modelling and Simulation in Materials Science and Engineering* **15**(6), 553–595 (`doi:10.1088/0965-0393/15/6/001`). Read in full, including Appendices A, B, and C (exact analytical non-singular nodal forces, fast multipole expansion, `Mergenode`/`Splitnode` topology, and BCC mobility law).
6. **C. J. Horowitz and J. Hughto (2008)**, *"Molecular Dynamics Simulation of Shear Moduli for Coulomb Crystals"*, *Physical Review E* **78**, 066407 (`arXiv:0812.2650`). Read in full (PDF and text).
7. **C. J. Horowitz and Kai Kadau (2009)**, *"The Breaking Strain of Neutron Star Crust and Gravitational Waves"*, *Physical Review Letters* **102**, 191102 (`doi:10.1103/PhysRevLett.102.191102`, `arXiv:0904.1986`). Read in full (PDF and text).
8. **M. E. Caplan, Andrew Cumming, D. K. Berry, C. J. Horowitz, and R. Mckinven (2018)**, *"Polycrystalline Crusts in Accreting Neutron Stars"*, *The Astrophysical Journal* **860**, 148 (`doi:10.3847/1538-4357/aac2d2`, `arXiv:1804.06942`). Read in full (PDF and text).
9. **D. A. Baiko (2024)**, *"Liquid-phase epitaxy of neutron star crusts and white dwarf cores"*, *Monthly Notices of the Royal Astronomical Society* **528**(1), 408–417 (`doi:10.1093/mnras/stae020`, `arXiv:2312.17544`). Read in full (PDF and text).
10. **M. E. Caplan and D. Yaacoub (2024)**, *"Universal Diffusion in Coulomb Crystals"*, *Physical Review Letters* **133**, 135301 (`doi:10.1103/PhysRevLett.133.135301`, `arXiv:2409.07513`). Read in full (PDF and text).
11. **Todd Drashner (2012)**, *"Plasma Processor"*, *Orion's Arm — Encyclopedia Galactica*, `https://www.orionsarm.com/eg-article/506308cd7f8c1` (initially published 2012-09-26). Read in full.
12. **Orion's Arm Forum Thread `tid=3135` (2017)**, *"Greeting and Quick Question on Baryos"*, `https://www.orionsarm.com/forum/showthread.php?tid=3135` (posts of 2017-09-18 and 2017-09-19), and **R. D. Viollier, D. Trautmann, and G. B. Tupper (1993)**, *"Supermassive neutrino stars and galactic nuclei"*, *Physics Letters B* **306**(1–2), 79–85 (`doi:10.1016/0370-2693(93)91141-9`). Both read in full.

---

## 2. What Jean Schneider (1977) Actually Proposed — and What He Left Unsolved

Checking Schneider (1977) line by line reveals a critical distinction that is blurred in both Jones (2024) and the summary in `sources/47-claude-orions-arm.md`:

### 2.1 Schneider dropped self-replication from his model
In §2 (*"What is Life?"*, pp. 33–34), Schneider cites Eigen (1972) for the standard biological properties (self-reproduction, variability and selection, adaptation, metabolism) and **explicitly sets self-reproduction aside**, restricting his paper to a model of **"central memory"** with three properties:
1. **Stability** against sub-threshold mechanical perturbations;
2. **Rich topological information** independent of exact geometric loop shape;
3. **Read-out / diffusion of information** into the surrounding crystal ("protein synthesis in the case of the cell", *not* DNA replication).

### 2.2 Schneider's two physical constructions (§3, pp. 34–37)
Schneider bases his constructions on four elementary dislocation facts (citing Friedel 1964, *Dislocations*):
- Dislocations are 1D topological line defects characterized by a closed-circuit closure failure, the Burgers vector $\mathbf{b}$, forming closed loops or networks inside a crystal.
- An applied stress $\sigma$ exerts a glide force per unit length $F = b\sigma$ (scalar projection of the Peach–Koehler force).
- Two intertwined (Hopf-linked) dislocation loops of diameter $d$ block each other up to the intersection/cutting stress $\sigma_i \approx \mu b / d$, where $\mu$ is the shear modulus (Fig. 2). Below $\sigma_i$, the catenated topology is mechanically stable.
- A segment of length $l$ pinned at its endpoints bows out and emits closed dislocation loops while regenerating the pinned segment when $\sigma > \mu b / l$ — the Frank–Read source (Figs. 3–4; Frank & Read 1950).

From these, Schneider sketches two models:
- **Model 1 (Catenated loop chains, Figs. 5–6)**: Linear or branched chains of linked dislocation loops whose topological linking pattern stores discrete information, undergoing local link/unlink reactions when stress locally exceeds $\sigma_i$.
- **Model 2 (Network transcription via Frank–Read emission, Figs. 7–8)**: A 3D pinned dislocation network subjected to an oblique stress emits pairs of *interlocked* dislocation loops from adjacent network segments, translating static network topology into mobile catenated loop chains ("similar to protein synthesis starting from DNA").

### 2.3 Schneider's own statement of the replication failure (§5, pp. 37–38)
In his Conclusion (p. 37), Schneider explicitly identifies two unresolved obstacles:
> *"Of course there are still objections which can be made to this model. It is not only too elementary but, for instance, there is a more serious difficulty: networks or chain hardly move globally without being broken or **one does not see what kind of 'replication' mechanism could take the place of networks**."*

This directly sharpens `START.md`:
- A bare Frank–Read source is **not** a replicator. It is a *loop emitter*: its parent state is a **pinned segment**, while its products are **unpinned expanding loops**. An unpinned loop cannot itself act as a Frank–Read source unless a physical mechanism creates new pinning points on or from the daughter loop.
- Even if a secondary pinning process turns an emitted loop into a new Frank–Read source, that alone only achieves **0-bit autocatalytic multiplication** (more sources of generic type), not **heritable copying** of an information-bearing pattern.

### 2.4 Where Schneider placed crystalline physiology (§4–5, pp. 37–38)
- **Interplanetary/interstellar dust**: Rejected (grains too small for complex networks; no sustained mechanical stress).
- **Planetary rocks**: Allowed in principle (seismic stresses), assumed outcompeted by chemistry on Earth.
- **White dwarfs and neutron star crusts**: Driven in Schneider's text by **rotational spin-down** rearrangements (and, for neutron stars, superfluid–crust differential-rotation acoustic waves). Note that Schneider (1977) did *not* mention cooling-induced or crystallization-induced stresses in white dwarfs; Liam Jones added cooling stresses in 2024.
- **Neutron star quantum-crystal cores**: Explicitly rejected by Schneider (§5, p. 38) because dislocations in a quantum neutron crystal decay on timescales of $\sim 10^{-21}\text{ s}$.

### 2.5 Citation history (1977–2026)
In OpenAlex (`W2030127847`), Schneider (1977) has **12 scholarly citations** across 49 years (1984–2023): clay-mineral origin-of-life reviews, isotopic/single-substance biology essays, and SETI/astrobiology surveys. None performs a dislocation-dynamics analysis, simulation, or formalization of copying. The statement in `README.md` that *"Nobody has looked for a self-copying pattern"* is confirmed.

---

## 3. Checking Jones (2024) and White-Dwarf Crystallography Against Primary Microphysics

Checking `sources/47-claude-orions-arm.md` Item 49 and Jones (2024):
- **Quote accuracy**: Exact. Both quoted clauses in `sources/47-claude-orions-arm.md` match Jones (2024, §Biosphere → Context) verbatim, and the publication date (`17 December 2024`) and attribution to Liam Jones and Jean Schneider (1977) match the article's Development Notes.
- **BCC lattice of white-dwarf cores**: Confirmed. One-component and C/O Coulomb plasmas freeze at coupling $\Gamma = Z^2 e^2 / (a_i k_B T) \ge 175.7$ into a **body-centered cubic (BCC)** lattice, the thermodynamically most tightly bound Coulomb crystal (Madelung constant $\zeta_{\text{bcc}} = -0.895\,929\,255\,682$; Horowitz & Hughto 2008; Baiko 2024 §2.2).
- **Elastic constants and strong anisotropy**: Confirmed, with a quantitative caveat for isotropic approximations. Horowitz & Hughto (2008, Table II) find for screened BCC Coulomb crystals at large $\Gamma$:
  $$b_{11} = \tfrac{1}{2}(c_{11} - c_{12}) \approx 0.0212\,\frac{n_i Z^2 e^2}{a_i}, \qquad c_{44} \approx 0.1700\,\frac{n_i Z^2 e^2}{a_i}, \qquad \mu_{\text{eff}} \approx 0.1106\,\frac{n_i Z^2 e^2}{a_i}.$$
  A BCC Coulomb crystal is therefore strongly elastically anisotropic (Zener ratio $A = c_{44}/b_{11} \approx 8.0$). Isotropic elasticity ($\mu = \mu_{\text{eff}}$) captures the $1/r$ Peach–Koehler scaling, line tension, and topological reactions, but quantitative critical stresses on $\{110\}$ vs. $\{112\}$ planes differ from an elastically isotropic metal.
- **Cooling / crystallization stress mechanism**: Confirmed and sharpened by Baiko (2024). Bottom-up liquid-phase epitaxial freezing in a white-dwarf core locks lateral ion positions to underlying frozen layers while vertical plane spacing stretches with decreasing electron density $n_e(r)$ (or contracts across $\langle Z \rangle$ gradients). This builds intrinsic shear/tetragonal strain until crystallites reach phonon-instability breaking strain ($\varepsilon_{\text{crit}} \approx 0.05$ unstretched; $10^{-3}\text{–}10^{-2}$ in near-critical $\{111\}$ epitaxial layers) and fracture/reset. Thus cooling-driven crystallization genuinely supplies episodic mechanical stress without requiring rapid stellar spin-down.
- **Homogeneous plasticity vs. seeded dislocations**: Qualification required. Horowitz & Kadau (2009) showed in 12.8-million-ion MD at high strain rates ($\dot{\varepsilon} = 4 \times 10^{-7} c/\text{fm}$) that *defect-free* BCC Coulomb crystals do not yield at low strain by homogeneous dislocation nucleation; they fail collectively near $\varepsilon \approx 0.1$ (updated to $\sim 0.05$ for worst-case shear orientations by Baiko 2024), and nanoscale voids heal under degenerate electron pressure. Consequently, a dislocation ecology **cannot rely on homogeneous nucleation from perfect bulk crystal**; it must operate in the stress window $\sigma_{\text{Peierls}} < \sigma \ll \sigma_{\text{ideal}} \sim 0.05\,\mu$, seeded by epitaxial/compositional interfaces (Caplan et al. 2018; Baiko 2024) and sustained by dislocation multiplication.
- **Point defects as Frank–Read anchors**: Major physical correction to Jones (2024).
  1. Jones assumes point defects in a white dwarf core are static anchors for Frank–Read sources. Caplan & Yaacoub (2024, *PRL* 133, 135301) show that near the crystallization front ($T \gtrsim 0.8\,T_m$, $\Gamma^* = \Gamma/\Gamma_M \lesssim 1.2$), vacancy–interstitial pairs form despite extreme pressure and migrate rapidly via correlated hole cascades ($D^* = (\alpha/\Gamma^*)e^{-\beta\Gamma^*}$, $\alpha = 787, \beta = 20.0$). Deeper in the cooled core ($\Gamma^* \gg 1.2$), point-defect diffusion quenches exponentially.
  2. More fundamentally, isolated point defects (vacancies or C/O/Ne substitutional ions) exert only short-range core pinning and are bypassed at stresses well below strong network bowing, **and point defects are not copied when a Frank–Read source emits a loop**. As Frank & Read (1950, p. 723) originally noted, robust Frank–Read pinning in pure crystals comes from **network topology itself**: segments turning out of the active glide plane (superjogs from double cross-slip) or **physical 3-nodes bounding sessile junctions** (in BCC, $\frac{1}{2}[\bar{1}11] + \frac{1}{2}[1\bar{1}1] \to [001]$, which lowers $b^2$ from $\frac{3}{2}a_0^2$ to $a_0^2$; Arsenlis et al. 2007 §5.3). Network-node and superjog pinning *can* be created by dislocation dynamics alone, which is essential if a pattern is to copy itself in an otherwise uniform lattice.

---

## 4. Audit of the Other Two Entries in `sources/47-claude-orions-arm.md`

### Item 31 — Plasma Processor (Todd Drashner, 2012-09-26)
- **Quote & metadata**: Exact (`2.98e38 bits per second, per kilogram of computronium`, published `26 September 2012` by Todd Drashner).
- **Bremermann limit check**: Bremermann's mass–energy rate bound is $R_{\max} = m c^2 / h$. With $c = 299\,792\,458\text{ m s}^{-1}$ and $h = 6.626\,070\,15 \times 10^{-34}\text{ J s}$, a $1\text{ kg}$ mass has $c^2/h = 1.356\,39 \times 10^{50}\text{ s}^{-1}$ (or $m c^2 / (\pi \hbar) = 8.635 \times 10^{49}\text{ ops s}^{-1}$ in Margolus–Levitin normalization). The ratio to $2.98 \times 10^{38}\text{ bits s}^{-1}\text{ kg}^{-1}$ is $4.55 \times 10^{11}$ ($\approx 0.5 \times 10^{12}$), confirming the order-of-magnitude statement in `sources/`.
- **Important correction to commentary**: Drashner's article does *not* describe a pure magnetohydrodynamic plasma computer in an accretion disc; it explicitly invokes fictional magnetic-monopole matter (*"magmatter mesh"*) storing state in *"the quantum states of the magelecton clouds associated with the magmatter mesh"*. Removing fictional `magmatter` to ask whether a real magnetized plasma (flux ropes, plasmoids, solitons) can form a restoring logic gate is a clean physical reformulation, not what the OA article itself claims.

### Item 73 — Baryos and the 17 keV Neutrino (Forum `tid=3135`, 2017-09-19; Viollier et al., 1993)
- **Quotes & metadata**: Both quotes (Steve Bowers and Rynn, `09-19-2017`) match `showthread.php?tid=3135` verbatim. Rynn links `0370-2693(93)91141-9`, which is **Viollier, Trautmann & Tupper (1993)**, *Phys. Lett. B* **306**, 79–85.
- **Primary-source check on Viollier et al. (1993)**:
  - Viollier et al. indeed assume Simpson's (later retracted) $m_\nu c^2 = (17.2 \pm 0.5)\text{ keV}$ Dirac neutrino and solve the non-relativistic degenerate Fermi gas Lane–Emden equation ($n = 3/2$).
  - **Correction to Rynn's summary**: Viollier et al. Eq. (14) gives the mass–radius relation
    $$R_0 = 6.8631\text{ lyr}\,\left(\frac{M_\nu}{M_\odot}\right)^{-1/3} g^{-2/3} \left(\frac{17.2\text{ keV}}{m_\nu c^2}\right)^{8/3}.$$
    Radii of *"a few light days"* ($R_0 = 1.09\text{–}17.4\text{ light-days}$) occur in Viollier et al. for **supermassive galactic-center objects of $3 \times 10^6$ to $3 \times 10^9\,M_\odot$**, *not* "several solar masses". At $M_\nu = 3\,M_\odot$ and $m_\nu c^2 = 17.2\text{ keV}$ ($g=2$), $R_0 = 2.99\text{ light-years}$, not light-days. Moreover, Viollier et al. §3 show that equal-$n_\nu, n_{\bar{\nu}}$ Dirac fermion balls of $3 \times 10^9\,M_\odot$ annihilate via $Z^0 \to \nu_e\bar{\nu}_e$ on a timescale $\tau \approx 139\text{ kyr}$, driving an asymptotic 15-Gyr ceiling of $M_A \approx 0.91 \times 10^7\,M_\odot$ ($g=2$). Replacing active neutrinos with keV-scale sterile-neutrino or asymmetric dark-matter fermions (so $Z^0$ annihilation is absent) restores the standard degenerate fermion-ball TOV family, scaling as $M_{\max} \propto m_f^{-2}$ and $R \propto M^{-1/3} m_f^{-8/3}$.
