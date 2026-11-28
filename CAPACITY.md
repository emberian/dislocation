# Zero-drive information in a BCC dislocation network

At zero applied stress and zero lattice friction, the DDD model retained **at least 23 fixed-frame states (4.5236 bits), or six states modulo cubic symmetry (2.5850 bits)**, within a Frank budget of 400. These include a four-junction tetrahedral cage and linked prismatic loops. At axial threshold $0.025\mu$, the measured lower bound reaches **42 fixed-frame states (5.3923 bits)** by budget 800.

The count depends on what a readout distinguishes. A Burgers-labelled branch graph gives a finite digital alphabet at a fixed branch cutoff. An exact prismatic volume gives a continuum of states even for one four-corner loop. Both readings are relevant to the question about information in a bounded tangle. [Source question, item 49](sources/47-claude-orions-arm.md)

For example, put a square of side $L$ in the $yz$ plane with Burgers vector along $[100]$. Its alternating glide planes have normals along $y$ and $z$. Each corner can glide only along $x$. Reflection symmetry puts its zero-drive internal force in the loop plane, giving zero projected velocity. Between $25b$ and $30b$ its opposite edges clear the capture radius, and the default mesh leaves each axial side intact. The Frank cost in reduced units is $16L/(3b)\le160$. Its conserved signed volume has magnitude $|\mathbf b|L^2$. Varying $L$ continuously fits infinitely many distinguishable volumes inside the same box and budget, even after translations and cubic rotations or reflections. An atomic site model or a specified volume resolution changes this answer. The DDD model uses continuous coordinates.

## The finite alphabet

One symbol below records a nonempty abstract graph, the exact oriented Burgers label on each branch, and whether two components are linked. Geometry, glide-plane choices, the magnitude of prismatic volume, knot type, and higher link multiplicities are coarsened. A loop with physical corners and a smooth loop have different graphs. Within a graph, varying its size supplies additional realizations of the same symbol.

* The cutoff is **nine branches**. Minimum vertex degree two gives at most nine physical vertices. Results can also be reproduced with a six-vertex cap. One smooth closed loop has zero physical vertices and costs one branch. A plane-switch corner counts as a vertex. Mesh nodes along a single $(\mathbf b,n)$ chain are suppressed.
* The 14 oriented labels are eight signed body diagonals and six signed cubic axes in integer half-lattice units. Reversing an edge negates its label. A self-loop has an independent reversal gauge. Parallel branches between distinct endpoints cannot carry a cancelling pair in the common direction. Repeated equal labels are allowed. A petal returning to a junction has finite arc length.
* At every vertex, the sum of outgoing labels is exactly zero. For example, $(1,1,1)+(1,-1,-1)+(-2,0,0)=0$. The tetrahedral four-arm reaction uses $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$. The quartet with three positive last coordinates and one negative has residual $(0,0,2)$. A finite closed network cannot contain a bridge carrying nonzero flux, since summing Kirchhoff's law on one side gives the flux through that bridge. An isolated open H therefore needs return paths or boundary conditions. [Bulatov et al., *Dislocation multi-junctions and strain hardening*](https://doi.org/10.1038/nature04658)
* The fixed-frame quotient permits vertex and branch relabelling and orientation gauges. It retains the crystal axes. The cubic quotient additionally acts on the entire state with one of the 48 signed coordinate permutations $O \times \{\pm 1_{\mathbf b}\}$ (the 24 proper cubic rotations combined with global Burgers-sign conjugation $\mathbf b_e \mapsto -\mathbf b_e$; under spatial inversion $M=-I$ a physical FS/RH Burgers vector is axial, $\mathbf b'=(\det M)M\mathbf b=+\mathbf b$, so chiral graphs such as $K_4$ form two spatial $O_h$ orbits of size 3 related by $\mathbf b_e \mapsto -\mathbf b_e$). Multiplying every cubic count by 48 would overcount symmetric states.

### Counting and spatial realizability

The census generates connected unlabelled multigraphs, including self-loops. Up to six vertices it augments by one edge and canonicalizes the incidence multiset. Above six vertices, the handshaking lemma forces a degree-two vertex in this shell. Subdividing an edge of a smaller graph therefore suffices, including subdivision of a self-loop. Flux and parallel-cancellation rules are applied after augmentation.

For each graph automorphism and each cubic conjugacy class, the program visits orbits of endpoint pairs. A multiset of labels on the first pair must return to itself after transport around that orbit, including sign reversal when the endpoints swap. The summed flux from each choice enters an integer Kirchhoff recursion. Burnside averaging over vertex permutations gives the number of fixed graph classes for each cubic operation. If $F_g(x,y)$ counts those classes by vertices and branches, the fixed count for unordered pairs is

$$
\tfrac12\big[F_g(x,y)^2+F_{g^2}(x^2,y^2)\big].
$$

This includes component exchange and the relative orientations of distinct components. A second Burnside average gives the cubic column. A direct construction and orbit expansion of all states through three branches independently checks both frame counts. The tetrahedral four-arm cage alone has one fixed-frame state. Swapping the two vertices reverses all four labels and identifies the two tetrahedral sign sets.

**Why the geometry filter admits every graph in this shell.** Each branch may bow within its assigned affine plane, as in the DDD mesh. The chord equations are $n_e\cdot(x_v-x_u)=0$ with $n_e\cdot b_e=0$. Using vertex coordinates solves the cycle-closure equations simultaneously. The following construction gives a particular integer solution and a nonintersecting polygonal embedding.

1. Put all junctions at distinct sites on a common cubic coordinate axis. Every allowed Burgers vector has an allowed plane containing that axis. Choose a $\{110\}$ plane for a diagonal and a $\{100\}$ plane for an axial label. For an edge chain with internal physical corners, put those corners at distinct small offsets from its terminal junction parallel to the chain's Burgers vector. Its first chord lies in the chosen plane, and every remaining chord is parallel to the Burgers vector. Alternate allowed normals to make each corner physical. For a pure corner polygon, put its vertices on its Burgers line and color consecutive branches with distinct normals. Three normals suffice for an odd polygon. A smooth closed branch can curve in a single plane. The integer assignments and residual checks are available with the `embed` command.
2. Draw each branch as an arc in its assigned plane. Each plane subgraph is planar. With at most nine edges, the only possible Kuratowski obstruction is exactly $K_{3,3}$, consuming all nine edges. Each of its vertices would be trivalent. A page containing only diagonal labels cannot balance an odd number of odd coordinates, and a page containing only axial labels cannot balance three unit signed axes. The extra plane used by a pure odd polygon already accounts for degree-two vertices. Loops and multiple edges preserve planarity. Any planar drawing can place its vertices at prescribed distinct points by a plane homeomorphism. Choose polygonal arcs transverse to the finitely many intersection lines with other planes, away from vertices. When drawing the next plane, avoid the finitely many crossing points used on those lines, except at the prescribed shared endpoints. This gives disjoint interiors even where parallel branches share a chord. The endpoints of a self-loop coincide by definition.
3. For two components choose one cycle edge in each. Their planes can be chosen transverse by choosing the coordinate axes of the two constructions independently. Translate the components apart, with the first branch's plane cutting the second branch transversely at an isolated regular point. In that plane extend a thin finger from the first arc, wind around just that piercing, and return alongside the outgoing path. The finger can be placed on the exterior face of the first component's plane drawing, away from the other piercings. This changes the linking of the two chosen cycles by one. The arc interior remains disjoint from the other component. The pair column counts one linked symbol per underlying pair. Further windings would require an additional link alphabet.

This existence argument places no lower bound on clearance after scaling to a particular energy, and no upper bound on the arc length needed by a prescribed crystal region. The numerical realizations use explicit separated arcs. For junction cages the solver also searches plane assignments, row-reduces the chord matrix with $x_0=0$, and selects a separated solution from its nullspace. Each parallel branch gets its own interior mesh node. A model requiring perfectly straight branches between junctions would exclude every theta graph by construction.

### Energy envelope

Let $\ell=L_{\min}(\tau_P,r_{\rm ann})/b>0$ be an independently justified minimum branch **arc** length for the chosen alphabet. In reduced length units the two Frank weights are $1$ and $4/3$. Thus a graph with $e$ branches and $j$ axial branches obeys $E_{\rm Frank}\ge\ell(e+j/3)$. Write $m=\lfloor E_{\max}/\ell\rfloor$. After adding one dummy vertex per smooth loop, at most $m$ vertices are needed. A branch can be specified by two numbered endpoints and one of 14 signed labels. A multiset of at most $m$ such triples, padded with blanks, encodes all the abstract graphs, including unordered component pairs. For $m\ge1$,

$$
\log_2 N_{\rm comb}
\;\le\; \log_2 {14m^2+m\choose m}
\;\le\; m\log_2\!\big[\mathrm e(14m+1)\big]
\;=\;m\log_2 m+O(m).
$$

Connectivity, Kirchhoff conservation and the cubic quotient can only reduce this bound. The finite-shell census gives a sharper upper count by summing rows through $e\le\min(9,m)$. The relaxation convention below rejects branches that enter the core. This permits $\ell=r_{\rm ann}/b$ for that operational count. The mesh coarsening length is a separate discretization parameter. A universal larger $L_{\min}$ cannot be inferred from a Peierls stress alone because a junction's glide subspace and the forces from other branches also determine arrest.

## Exact census

Each row counts graphs with exactly the indicated number of branches. The cumulative bit columns sum both component counts through that branch cutoff before taking the logarithm. All nine prefixes satisfy the multiset envelope above, including when one blank state is added on the finite-count side. The same counts pass the unscaled branch-plane existence test above. The two-component columns require the existence of a linked realization. They retain the relative orientations of the two Burgers assignments.

| Branches | Connected, frame | Connected, cubic | Linked pair, frame | Linked pair, cubic | Cumulative bits, frame | Cumulative bits, cubic |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | 0 | 0 | 2.807 | 1.000 |
| 2 | 28 | 5 | 28 | 5 | 5.977 | 3.585 |
| 3 | 97 | 14 | 196 | 18 | 8.476 | 5.459 |
| 4 | 375 | 38 | 1,085 | 90 | 10.827 | 7.426 |
| 5 | 2,279 | 146 | 5,341 | 341 | 13.204 | 9.364 |
| 6 | 17,787 | 768 | 31,206 | 1,563 | 15.834 | 11.546 |
| 7 | 148,166 | 4,836 | 224,696 | 8,375 | 18.718 | 13.984 |
| 8 | 1,312,750 | 36,165 | 1,826,761 | 54,687 | 21.768 | 16.708 |
| 9 | 12,368,284 | 304,521 | 15,917,862 | 412,350 | 24.925 | 19.652 |
| **Total** | **13,849,773** | **346,495** | **18,007,175** | **477,429** | **24.925** | **19.652** |

The nine-branch alphabet has at most **24.9251 bits in a fixed frame** and **19.6522 bits modulo cubic symmetry**, before imposing the energy or arrest tests. Restricting the same census to six physical vertices gives 13,828,220 connected and 17,965,994 pair symbols in a fixed frame, or 345,502 and 475,311 modulo cubic symmetry. The complete three-branch shell has 132 connected plus 224 pair symbols in a fixed frame and 21 plus 23 in the cubic quotient. The single theta orbit contributes six frame symbols.

## Zero-drive protocol

A realization starts with mean physical branch arc length of 30, 60 or 120 in units of the primitive Burgers magnitude. A smooth loop's entire circumference is one branch. The imposed stress is zero. The glissile screw and edge thresholds both equal the stated diagonal threshold. The axial threshold controls the repository's local Peach–Koehler unlocking law. Core forces, nonlocal elastic forces, three-dimensional glide projection, adaptive stepping, remeshing, cross-slip, collisions and four-node dissociation all run through the normal network integrator. The core width is $2b$, capture radius $3b$, and mesh coarsening and bisection lengths $12b$ and $36b$. The unlocked axial drag is 50 times the nominal glide drag. The zero-friction setting sets both Peierls families to zero and retains the default cross-slip barrier of $0.004\mu$ and minimum coherent screw length of $55b$. The calculation uses infinite-medium elasticity and no manually fixed vertices. A cube of side $E_{\max}b$ suffices for every reported witness within that budget. The width of each connected component is bounded by its total length, and linked components overlap in projection on each coordinate axis. A smaller specified region requires a separate fit test.

The survey covers all three-branch-or-smaller classes. It also includes both parallel four-arm junction classes, the complete four-vertex graph, two assignments on the doubled four-cycle, a triangular prism, prismatic quadrilaterals, and a linked pair of prismatic squares. A second non-flat K4 placement favors rank-three slip-plane intersections. The explicit embedding search and the integer existence construction serve different purposes. The former supplies coordinates, mesh separation and a scale at which forces can be evaluated.

After each accepted DDD step the filter checks network invariants, admissible Burgers and plane labels, the compressed graph in its fixed frame, and the component link signature. Every branch arc and every open-branch endpoint span must stay above the capture radius of 3. Velocities are recomputed at corrected post-remesh coordinates. Arrest requires three consecutive zero-drive steps with maximum speed at most 0.000001. A graph change, core contact, departure from the alphabet, failed invariant or step-limit exit has its own outcome. The Frank cost is recomputed from actual segment lengths at arrest. A state enters the budget curve at the least such cost across its successful realizations. The Frank proxy can increase during relaxation because the DDD force also includes nonlocal elastic terms. Because every zero-drive isotropic DDD force (self, core, and pairwise Peach–Koehler) is quadratic in $\mathbf b$, proper cubic rotations combined with global Burgers-sign conjugation ($\mathbf b_e \mapsto -\mathbf b_e$ at fixed coordinates) supply the full $O \times \{\pm 1_{\mathbf b}\}$ fixed-frame multiplicity of each arrested Burgers-labelled graph (whereas an atomistic crystal distinguishes vacancy from interstitial chirality). A second size, placement or symmetry partner already represented in that orbit adds no extra cubic symbol.

### Witnessed capacity

The 54 canonical placements cover **407 fixed-frame graphs and 53 cubic classes**, including all 356 fixed-frame graphs and 44 cubic classes through three branches. The reported grid ran 810 trajectories, one per placement, scale and threshold pair, with a 12,000-step cap. It recorded 89 arrests, 694 graph changes, 22 departures from the allowed alphabet and five step-limit exits. All 15 prism trajectories left the alphabet despite six initially rank-three vertices. The four-arm and doubled four-cycle seeds reacted. These outcomes describe individual placements. The existence of an arrested placement is sufficient to count its class, while a reacting placement cannot exclude its class.

**The rank-three K4 survives without lattice friction.** At mean initial branch length 30, all four original junctions were pinned by their plane intersections. The interior mesh still moved. In placement B the maximum nodal speed fell below the arrest threshold at elapsed time 145,445.66, with Frank cost 204.87951. The other K4 placement reacted at the same scale and thresholds. Changing the mobility law on the arrested B geometry and rerunning the zero-drive check confirmed the witness in each of the four positive-friction regimes. Direct relaxations at diagonal threshold 0.002 also arrested at the slightly lower cost 203.02392. At diagonal threshold 0.0002, two direct starts were still moving after 64,000 steps. The second initialization changes the existence result for those cases.

At zero friction the other five cubic witnesses were the diagonal and axial prismatic triangles, the diagonal rhombus, the axial square, and two linked axial squares with $|\mathrm{Lk}|=1$. The linked squares have opposite signed volume contributions and zero total volume, so measuring just the scalar sum would miss their component structure. The smooth glissile Hopf seed reacted at all 15 settings. The theta at scale 30 and zero friction first became a single smooth axial loop, which subsequently annihilated.

Counts below include the extended K4 runs. Each entry gives **fixed-frame / cubic** graph classes with at least one witness. The last column takes the union over scales. Counting the empty crystal as an extra symbol would add one to each count.

| Regime | $\tau_{111}/\mu$ | $\tau_{100}/\mu$ | $L_0=30b$ | $60b$ | $120b$ | Union |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 23 / 6 | 17 / 5 | 17 / 5 | **23 / 6** |
| 1 | 0.0002 | 0.005 | 23 / 6 | 17 / 5 | 17 / 5 | **23 / 6** |
| 2 | 0.0002 | 0.025 | 23 / 6 | 17 / 5 | 36 / 11 | **42 / 12** |
| 3 | 0.002 | 0.005 | 23 / 6 | 17 / 5 | 17 / 5 | **23 / 6** |
| 4 | 0.002 | 0.025 | 23 / 6 | 17 / 5 | 36 / 11 | **42 / 12** |

Within the complete three-branch shell, 7 / 2 classes had an arrest witness at axial threshold 0 or 0.005, rising to 26 / 8 at 0.025. The additional classes at 0.025 were a smooth axial loop, two two-petal axial assignments and three three-petal axial assignments. All first appeared at scale 120. Dropping the degree-six bouquets still leaves **32 frame and nine cubic witnesses** at this threshold in the full survey.

The following is a **lower curve in bits**, obtained by taking the base-two logarithm after imposing the budget and deduplicating classes. Each entry gives fixed-frame / cubic bits. The upper endpoint for the entire nine-branch shell is 24.9251 / 19.6522 bits. For example, at budget 400 and zero friction the fixed-frame bracket is **[4.5236, 24.9251] bits**. The finite-shell upper bound holds for every budget. It tightens at smaller budgets if a positive minimum length is specified. With minimum arc length 3 and budget 27, the unrestricted asymptotic envelope gives 75.8824 bits and the exact nine-branch census tightens it to 24.9251 fixed-frame bits.

| Frank budget | Regimes 0, 1, 3 | Regimes 2, 4 |
|---:|---:|---:|
| 100 | 2.0000 / 0.0000 | 2.0000 / 0.0000 |
| 200 | 3.8074 / 2.0000 | 4.0875 / 2.3219 |
| 400 | 4.5236 / 2.5850 | 5.0000 / 3.1699 |
| 800 | 4.5236 / 2.5850 | 5.3923 / 3.5850 |

The full step function can be reconstructed from the following entries. Each threshold is a measured witness cost, rounded to the precision shown. The columns on the right give the increment in class counts. A smaller admissible placement could move a step to lower energy.

| Witness | Minimum measured Frank cost | Regimes | Added frame / cubic |
|---|---:|---|---:|
| Diagonal prismatic triangle | 90 | All | 4 / 1 |
| Diagonal rhombus and axial prismatic triangle | 120 | All | 7 / 2 |
| Axial prismatic square | 160 | All | 3 / 1 |
| Smooth axial glide loop | 160 | 2, 4 | 3 / 1 |
| K4 | 204.87951 in 0–2, 203.02392 in 3–4 | All | 6 / 1 |
| Linked prismatic squares | 320 | All | 3 / 1 |
| Axial two-petal junctions | 320 | 2, 4 | 6 / 2 |
| Axial three-petal junctions | 480 | 2, 4 | 10 / 3 |

High-valence junctions deserve care when interpreting a measured alphabet. The current reaction operator probes dissociation of four-nodes. A three-petal bouquet has a degree-six junction and can have additional dissociation channels in a more complete model. Likewise, exact symmetry can suppress a moving mode at a stationary seed. The operational test measures arrest for the stated deterministic DDD realization. It supplies neither a finite-temperature retention time nor a stability proof against every perturbation.

## Stress-pulse transition graph

The six traceless paths use the symmetric off-diagonals $xy,yz,zx$ and the diagonal differences $xx-yy,yy-zz,zz-xx$. Each tensor has Frobenius norm one before multiplication by its signed amplitude. The three diagonal paths sum to zero. Symmetric deviatoric stress has five independent components. Each probe starts from a fresh arrested realization at regime 4, holds a constant stress for the stated time and then quenches at zero stress. Topology may change during the hold and quench. A destination is recorded only after its post-drive arrest. The basin of the starting realization and the orientation of the stress are part of the experiment.

At scale 30, tensor norm 0.035 and hold time 300, five arrested source realizations in the shell with at most four physical vertices gave 60 signed pulses. **53 returned to the same graph and seven quenches remained unresolved** after 12,000 steps. The six unresolved rhombus cases were both signs on $xy$, $zx$ and $yy-zz$. The remaining unresolved case was positive $yy-zz$ on K4. The two axial prismatic polygons and the diagonal triangle returned on all 12 paths.

At scale 120, tensor norm 0.06 and duration 1,500, ten arrested inputs gave 120 signed pulses. Of these, 55 returned to the same fixed-frame state, 28 arrested in a different state and 37 quenches reached the 3,600-step cap. Each cell gives the negative-pulse destination first and the positive-pulse destination second. A dash marks an unresolved quench.

| Source | $xy$ | $yz$ | $zx$ | $xx-yy$ | $yy-zz$ | $zz-xx$ |
|---|---|---|---|---|---|---|
| Axial glide loop | return / return | return / return | return / return | return / return | return / return | return / return |
| Axial square | return / return | return / return | return / return | return / return | return / return | return / return |
| Axial triangle | — / — | return / return | — / — | return / return | return / return | return / return |
| Diagonal rhombus | — / — | — / — | — / — | — / — | — / — | — / — |
| Diagonal triangle | — / — | — / — | — / — | — / — | — / — | — / — |
| Two $x$ petals | empty / empty | return / return | empty / $x$ loop | unlinked $x,x$ / unlinked $x,x$ | return / return | unlinked $x,x$ / unlinked $x,x$ |
| $x,y$ petals | $x$ loop / $x$ loop | unlinked $x,y$ / unlinked $x,y$ | $y$ loop / $y$ loop | unlinked $x,y$ / unlinked $x,y$ | unlinked $x,y$ / unlinked $x,y$ | unlinked $x,y$ / unlinked $x,y$ |
| Three $x$ petals | — / return | return / return | return / — | return / return | return / return | return / return |
| $x,x,y$ petals | — / — | two $x$ petals / two $x$ petals | return / return | $x$ loop / return | return / two $x$ petals | return / return |
| $x,y,z$ petals | — / $x,z$ petals | $x,y$ petals / — | return / return | return / — | — / $x,y$ petals | $y$ loop / — |

**Selective loss of a branch is a measured write operation.** At scale 120, tensor norm 0.075 and hold time 40,000, the two-petal junction with axial labels along $x$ and $y$ could quench to a single $x$ loop, a single $y$ loop, two unlinked loops, or the empty crystal. The $x$ and $y$ single-loop outputs are distinct fixed-frame symbols in the same cubic class. The two unlinked loops are a measured escape from the connected-or-linked alphabet. The table gives the complete signed graph for this junction and for the smooth axial $x$ loop under the same protocol. A dash denotes a quench that reached the step cap.

| Stress path | Two-petal input, negative | Two-petal input, positive | Single $x$ loop, negative | Single $x$ loop, positive |
|---|---|---|---|---|
| $xy$ | Empty | $x$ loop | $x$ loop | $x$ loop |
| $yz$ | $x$ loop | Unlinked $x$ and $y$ loops | $x$ loop | $x$ loop |
| $zx$ | $y$ loop | $y$ loop | $x$ loop | Empty |
| $xx-yy$ | — | — | $x$ loop | $x$ loop |
| $yy-zz$ | $x$ loop | $x$ loop | $x$ loop | $x$ loop |
| $zz-xx$ | $y$ loop | — | $x$ loop | $x$ loop |

A second run from fresh network instances reproduced all 24 signed outcomes for these two inputs. The sign dependence on $xy$ distinguishes complete erasure from retention of one labelled loop at identical stress norm. From an empty network, the integrator has no homogeneous nucleation operator. The observed erase edges therefore have no return path from empty in this model.

## Reproducing the census and the dynamics

Run the following commands from the project root on a build host. The capacity binary is invoked via `cargo run --release --bin capacity -- census` (while `default-run = "dislocation"` keeps `cargo run --release -- verify` targeting the bulk simulator). The reported long runs used the release profile with optimization level 2, eight codegen units and LTO disabled. The simulation uses four worker threads. The input to `embed` lists two zero-based endpoints followed by three signed integer Burgers components. The `seeds` table gives the graph class, fixed-frame orbit size, physical vertex count, branch count, number of rank-three junctions, link signature and signed prismatic volume at unit mean branch length.

```sh
export CARGO_PROFILE_RELEASE_OPT_LEVEL=2 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=8 CARGO_PROFILE_RELEASE_LTO=false
cargo build --release -j 4 --bin capacity
target/release/capacity census 9 9
target/release/capacity census 6 9
target/release/capacity bound 27 3
target/release/capacity embed 0,1,1,1,1 0,1,1,-1,-1 0,1,-2,0,0
target/release/capacity seeds
target/release/capacity relax 12000 > survey.csv
target/release/capacity transfer K4-1.B 30 0 64000 > cage.csv
target/release/capacity curve survey.csv cage.csv
target/release/capacity product theta-1 30 0 12000
target/release/capacity pulses 12000 30 4
target/release/capacity pulses 3600 120 4 0.06 1500
target/release/capacity pulses 12000 120 4 0.075 40000 glide-100
target/release/capacity pulses 12000 120 4 0.075 40000 bouquet2-5
cargo test --release -j 4
```

The `relax` output gives one row per placement, scale and strength pair, followed by a cumulative energy table. The `pulses` arguments set the step cap per stage, scale, regime index, stress tensor norm and hold duration, in that order. An optional final seed name selects a single source. Pulse outcomes are classified only after removing the drive and relaxing again. Table row order can vary between threads. Collision processing in the shared integrator uses a spatial hash, so cases with tied collision distances can take different reaction paths.
