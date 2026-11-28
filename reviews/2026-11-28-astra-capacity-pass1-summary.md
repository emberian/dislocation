# GPT-6.2 Astra worker summary: astra/topological-capacity, pass 1

Final message of the GPT-6.2 Astra worker for this lane (codex `-o` output), copied from the supervising session's scratch directory on 2026-11-28. Links rewritten from the worker's worktree paths to repository-relative paths; text otherwise unchanged. Later passes changed some of these numbers; see the main results file.

At zero applied stress and zero lattice friction, the DDD model retained **at least 23 fixed-frame states within a Frank budget of 400**, or **4.524 bits**. Modulo cubic symmetry, six states survived, giving **2.585 bits**. They include a tetrahedral K4 cage, four prismatic polygon classes, and a Hopf-linked pair of prismatic squares. The tested theta graph became a single axial loop and then annihilated. [Capacity curve and witnesses](../CAPACITY.md:78)

| Result | Fixed crystal frame | Modulo cubic symmetry |
|---|---:|---:|
| Exact graph census through nine branches | 31,856,948 | 823,924 |
| Witnessed at zero friction, budget 400 | 23 | 6 |
| Witnessed at axial threshold \(0.025\mu\), budget 800 | 42 | 12 |

The mechanical counts are lower bounds. The survey tested all 44 cubic classes through three branches and nine additional classes. The finite census treats linkedness as a binary label. If a readout resolves exact prismatic volume, even one square loop gives a continuum of distinguishable states at finite energy. [Counting conventions and bound](../CAPACITY.md)

**Stress pulses selectively erased branches.** From the same two-petal junction, a negative \(xy\) pulse erased both petals and a positive pulse left one \(x\)-labelled loop. A fresh run reproduced all 24 signed outcomes in the selective-erasure experiment. [Transition graph](../CAPACITY.md:122)

Committed locally on `astra/topological-capacity` at `c92cc64`. The worktree is clean and all 11 release tests passed. With both binaries present, existing simulator commands require `--bin dislocation`.