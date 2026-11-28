# Screened-Coulomb BCC dislocations

## Cold-crystal calibration

A 2,000-ion periodic BCC cell at the screening used by Horowitz and Hughto gives
$b_{11}=0.022186$, $c_{44}=0.169884$, $A=7.6573$ and
$\mu_{\rm eff}=0.110805$ with the native LAMMPS Yukawa interaction at
$r_c=18\lambda_e$. The paper gives 0.0220 and 0.1699 for the two single-crystal
moduli in Table I, and 0.1108 for the long-cutoff angle average. This benchmark
uses $Z=29.4$. The carbon calculation uses $Z=6$. All moduli and stresses quoted
here use $n Z^2e^2/a_i$ as the unit. [Horowitz & Hughto, Tables I–II and Fig. 1](https://arxiv.org/pdf/0812.2650)

The cell has ten conventional BCC periods per side. The imposed deformation has
$x$ and $y$ scale factors $e^{s}$ and $e^{-s}$ and an $xy$ tilt of $sL$. At
$s=\pm10^{-5}$, the differences in the pressure tensor give
$b_{11}/n=-\Delta(P_{xx}-P_{yy})/(8s_0n)$ and
$c_{44}/n=-\Delta P_{xy}/(2s_0n)$, where $s_0=10^{-5}$ and $\Delta$ is the
positive-strain result minus the negative-strain result. Cubic symmetry
decouples the normal and shear strains to first order. The definitions used
throughout are $b_{11}=(c_{11}-c_{12})/2$ and
$\mu_{\rm eff}=(2b_{11}+3c_{44})/5$.

At the same $18\lambda_e$ cutoff, the carbon run gives $b_{11}=0.023591$,
$c_{44}=0.178107$, $A=7.54994$ and $\mu_{\rm eff}=0.116300$. The direct series used LAMMPS release 22 July 2025, update 4, with one
rank. The $18\lambda_e$ rows used six OpenMP threads and the shorter
cutoffs used three. Positive and negative strains gave the following slopes.
[Direct LAMMPS measurements](yukawa/release_elastic.csv)

| Screening | Cutoff | $b_{11}$ | $c_{44}$ | $A$ |
|---|---|---:|---:|---:|
| $Z=29.4$ | $5.95a_0$ | −0.094568 | 0.059217 | unstable |
| $Z=29.4$ | $10\lambda_e$ | 0.006612 | 0.154024 | 23.30 |
| $Z=29.4$ | $13.9\lambda_e$ | 0.021371 | 0.169077 | 7.911 |
| $Z=29.4$ | $18\lambda_e$ | 0.022186 | 0.169884 | 7.657 |
| Carbon | $5.95a_0$ | −1.267427 | −1.065826 | unstable |
| Carbon | $10\lambda_e$ | −0.019777 | 0.133929 | unstable |
| Carbon | $13.9\lambda_e$ | 0.021339 | 0.175847 | 8.241 |
| Carbon | $18\lambda_e$ | 0.023591 | 0.178107 | 7.550 |

A sharp cutoff at ten screening lengths changes the sign of carbon's
tetragonal shear curvature. Even $13.9\lambda_e$ underestimates it by
9.5% relative to $18\lambda_e$. Using either of these shorter carbon
cutoffs for glide would confound lattice friction with the cutoff error.

## Units and force calculation

Set $a_i=m_i=Z^2e^2=k_B=1$. Then $n=3/(4\pi)$, the BCC conventional lattice
constant is $a_0=(8\pi/3)^{1/3}$, $b=\sqrt{3}a_0/2$ and
$\omega_p=\sqrt{4\pi n Z^2e^2/m_i}=\sqrt{3}$. The LAMMPS number following
`pair_style yukawa` is $1/\lambda_e=Z^{1/3}/5.41$ in these units. The amplitude
is 1. The direct calculation shifts the energy at the cutoff and includes every
periodic image inside the cutoff. [LAMMPS Yukawa potential](https://docs.lammps.org/pair_yukawa.html)

The temperature for an input ratio $g=\Gamma/\Gamma_M$ is
$T=1/(g\Gamma_M)$. In the Caplan–Yaacoub melt fit, the screening argument is
$k=n^{-1/3}/\lambda_e$, so
$\Gamma_M=175.7e^k/(1+k+k^2/2)$. This gives the input thermal scale for a
single-species carbon crystal. Here $k=0.54144$ and $\Gamma_M=178.871$.
The input temperatures are 0.0050824, 0.0037271 and 0.0018635 for
ratios 1.1, 1.5 and 3.0, respectively. [Caplan & Yaacoub, Eq. 2](https://arxiv.org/pdf/2409.07513)

Large-cell inputs use the periodic screened Ewald decomposition. For splitting
parameter $g_E$, the short-range potential is the sum of
$e^{\pm\kappa r}\mathrm{erfc}(g_Er\pm\kappa/(2g_E))/(2r)$ over the two signs.
The reciprocal kernel is $4\pi\exp[-(q^2+\kappa^2)/(4g_E^2)]/(q^2+\kappa^2)$.
The generated LAMMPS style includes its finite zero mode, self term, and
screened virial. The pressure is the ionic pair pressure at fixed screening. The real-space table uses cubic splines for the analytic force, $g_E=0.48$ and
$r_c=8.4a_i$. The calibration also compares the accelerated forces, energy per
ion and all six virial components with direct summation on the same distorted
and sheared crystal. A longitudinal BCC displacement at $q=2\pi/(10a_0)$
provides a further frequency check through its projected force and eight NVE
steps against the harmonic lattice sum.

## Reproduction

Use a compute volume for the source checkout, build, generated coordinates and
trajectories. Set `SCRIPTS` to the absolute path of the repository's `yukawa`
directory. The commands below assume Python with NumPy and SciPy and a shell
already running under the applicable resource limits.

```sh
git init lammps
git -C lammps fetch --depth 1 https://github.com/lammps/lammps.git \
  30020142e47377840fdf72d83053f1c01926c12f
git -C lammps checkout --detach FETCH_HEAD
python "$SCRIPTS/screened_mesh.py" lammps
cmake -S lammps/cmake -B lammps/build -D BUILD_MPI=off -D PKG_OPENMP=on \
  -D PKG_KSPACE=on -D PKG_MANYBODY=off -D FFT=KISS -D CMAKE_BUILD_TYPE=Release
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
cmake --build lammps/build -j 6
export LMP="$PWD/lammps/build/lmp"
mkdir calibration
(cd calibration && python "$SCRIPTS/calibrate.py")
```

Each experiment runs in a fresh output directory. It saves the LAMMPS decks,
process IDs, logs, coordinate frames, protocol and measured Burgers circuits.
For example, the first command below requests a strain-controlled screw scan.
The second requests a hot vacancy loop under (001) biaxial extension.

```sh
mkdir screw prismatic-hot
(cd screw && python "$SCRIPTS/experiment.py" screw --calibration ../calibration)
(cd prismatic-hot && python "$SCRIPTS/experiment.py" prismatic \
  --calibration ../calibration --ensemble thermal --ratio 1.1 --eta 0.02)
```

The full sequence of independent zero-temperature, thermal and finite-size
runs is in [campaign.sh](yukawa/campaign.sh). Start it in the same compute
directory as the completed calibration.

## Reading the defect observables

The line geometry has box axes $[111]$, $[1\bar10]$, and $[11\bar2]$. Four
alternating cores cancel the net Burgers vector and the dipole moment. The
core seed uses isotropic elasticity only to place the initial atoms. The force
law determines equilibrium, line motion, and any change in glide plane. The
stress scan records the resolved virial before and after each fixed-strain
relaxation, the individual transverse core displacements, and their angles to
candidate glide planes. Finite-cell motion thresholds require checks against
strain increment, force tolerance, and image spacing before assigning an
isolated-line Peierls stress.

A shear loop cuts a disk on $(10\bar1)$ with $\mathbf b=a_0[111]/2$. The
vacancy prismatic seed removes sites from a disk of thickness $b$ normal to
$[111]$, then closes the gap. Under biaxial misfit the in-plane stretches are
$1+\eta$ and the third stretch keeps volume fixed. Finite-temperature runs
quote the nominal host density for $a_i$ and $\Gamma$ even when the vacancy
disk changes the site occupancy. They start from the inserted defect, equilibrate with Langevin dynamics, then
evolve at fixed energy. The final quench checks which features survive thermal
noise.

The extractor maps each directed Delaunay bond to the nearest BCC translation
and sums three translations around each triangular face. Nonzero closure
defines the Burgers vector on the dual link. The output records signed flux
balance, component lengths, periodic winding and oriented area for closed,
contractible loops. The screw measurement also averages the axial displacement
modulo $b$ along each $[111]$ string and evaluates winding around projected
triangles. Raw Wigner–Seitz occupancy includes the contribution from elastic
distortion near a core. Vacancy transport requires motion of identifiable
sites over successive frames.

For a binary encounter the two input planes are $(1\bar10)$ and $(101)$.
The tracker requires a connected $[100]$ segment with both
$a_0[111]/2$ and $a_0[1\bar1\bar1]/2$ arms at each end and an end-to-end span of at least $2b$. Shorter
candidates remain in the raw circuit measurements. A shear scan applies
displacement along $[100]$ with normal $[011]$ and records the resolved stress
on all three systems. A disappearing parent loop and a verified junction
unzipping under load are distinct observables. An unresolved initial junction
leaves the continuum parameter unconstrained.
