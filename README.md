# dislocation

Can a driven crystal make a second dislocation network that can itself reproduce? Jean Schneider proposed storing and transcribing information in linked dislocation loops in 1977. He explicitly left reproduction of the source network open. A Frank–Read source that emits a closed loop demonstrates multiplication. To demonstrate source reproduction, the emitted structure must also be able to make a daughter. [Historical sources](SOURCES.md) · [Definitions of the four rungs](REPLICATION.md)

This repository evolves three-dimensional, Burgers-labelled lines under applied stress in an infinite isotropic BCC solid. It includes nonsingular elasticity, glide-plane constraints, remeshing, contact reactions and screw cross-slip. The stellar application motivates the BCC geometry. Junction strength, mobility near melting and crystallization-front dynamics require independent material data. [Model limitations](HORSESHIT.md)

## What the simulations show

- **Emission.** Three assigned glide planes meet at each tetralock tip. The post interior can bow in (010). A separate, adjustable Peierls threshold suppresses that transverse motion when the local force on a ⟨100⟩ arm is small. The probe varies this threshold at fixed applied shear 0.016 μ and reports detached loops, surviving posts and elapsed time. Screened-Coulomb ⟨100⟩ junction core strength is unmeasured. [Tetralock sweep](RESULTS.md#31-tetralock)
- **Link survival.** Two initially Hopf-linked loops carrying distinct Burgers vectors exposed a strand-passage bug in point-contact dissociation. The regression follows the link, any ⟨100⟩ product and the integer Burgers balance throughout contraction. A separate fixture exercises zipping of two attractive strands. [Trajectories and OpenDiS comparison](RESULTS.md#33-hopf-pair)
- **Copying.** The four-family search tests 104 prescribed seeds and stress cycles. A candidate must produce separated active complexes with the parent's Burgers-labelled skeleton. A detached passive loop cannot qualify. [Search outcomes](RESULTS.md#5-four-family-search)
- **Information in a network.** For a fixed geometry and readout, linear elasticity gives an exact worst-word stress shift. Counting zero-stress metastable network skeletons at a fixed energy budget would measure a different quantity, the number of stored states. [Crosstalk measurements](RESULTS.md#6-stress-windows-and-link-accounting)

GPT-6.2 Astra identified two design constraints. Independent identical translations put two second-generation descendants at the same position, `a + d`. Their interaction determines what grows next. For a tree of signed Hopf bonds, `k ≤ 1 + N_cross` counts the inter-lineage strand passages required per generation under the stated lineage assumptions. Forest cutting occurs routinely in crystals. Neither calculation supplies a cutting stress or a bound on growth. [Wave 1 review](reviews/2026-11-28-astra-wave1-review.md) · [Interpretation and examples](RESULTS.md#62-two-design-observations)

## Running the experiments

Use `cargo test --release` for the force, topology and contact tests. The `dislocation` binary accepts `verify`, `probe`, `crosstalk`, `trace` and `search 22`. The results give the complete commands, parameters and stage outcomes. [Results](RESULTS.md) · [Starting question](START.md) · [Source archive](sources/)

## A possible connection to obend

If a candidate periodic orbit is found, obend's Taylor models and hybrid automata could enclose its Poincaré return map. A contraction bound would test whether nearby initial networks return to the orbit after the contact and glide events in one period.
