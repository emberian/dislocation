# GPT-6.2 Astra worker summary: astra/growth-front-climb, pass 1

Final message of the GPT-6.2 Astra worker for this lane (codex `-o` output), copied from the supervising session's scratch directory on 2026-11-28. Links rewritten from the worker's worktree paths to repository-relative paths; text otherwise unchanged. Later passes changed some of these numbers; see the main results file.

**The simulator produced transient 1→2 budding. No single parent reached four simultaneously active descendants.** With an imposed vacancy drive, a threading hairpin split into two disconnected arches on both growth axes. With mechanical misfit and image forces alone, the tested hairpins produced no new outcrops. [Full measurements and reproduction commands](../FRONT_RESULTS.md)

### Copying fidelity

**96 of 112 original outcrops survived 400 b** on both meshes. All 48 tripod tips survived. Eight dipoles closed, accounting for all 16 lost tips. Baseline retention averaged **96.22% per 100 b** geometrically.

| Growth | Baseline tips remaining | Fine-mesh tips remaining | RMS drift in preceding 100 b, baseline / fine |
|---|---:|---:|---:|
| 100 b | 104 | 106 | 5.91 / 8.23 b |
| 200 b | 100 | 100 | 6.06 / 8.26 b |
| 300 b | 98 | 98 | 5.86 / 8.13 b |
| 400 b | 96 | 96 | 5.88 / 8.21 b |

With climb off, 2 b dipoles closed and 3 b dipoles survived in every environment. With climb amplitude 2, the smallest surviving integer spacings were:

| Misfit η | Front speed | Baseline | Fine mesh |
|---:|---:|---:|---:|
| 0.005 | 0.12 | 54 b | 52 b |
| 0.005 | 0.60 | 28 b | 26 b |
| 0.035 | 0.12 | 77 b | 74 b |
| 0.035 | 0.60 | 33 b | 31 b |

The 35 b and 70 b tripod parents remained distinguishable in all eight matched environments. Their final mean spacings differed by **35.25–41.29 b** on the fine mesh. Pooling different environments made their spacing ranges overlap.

### Climb, budding, and competition

- **Climb erased close spacing.** At front speed 0.04, a 15 b dipole retained both tips through 100 b with climb off. With climb on, it closed after **7.60 b** on the baseline mesh. With the additional vacancy drive, two parallel sheets contacted after **4.63 b**, and a tilted prism pierced after **0.924 b**, retaining two tips through 100 b.
- **The two daughter arches separated and kept pace temporarily.** On [001] they coexisted for **36.93 b** of growth and reached a **39.74 b** gap. On [110] the corresponding values were **26.03 b** and **38.20 b**. Refinement gave coexistence distances of **7.47 b** and **28.40 b**. Both [001] descendants eventually disappeared on the fine mesh.
- **Strain depletion changed work more clearly than reproduction.** On [110], the [−1 1 1] variant retained two tips while [111] stayed buried. The shared finite patch retained **93.97%** of its initial stored energy. It reduced the emerging variant’s integrated misfit work from **54.83 to 39.27**, a **28.4%** reduction. The dilute control produced the same endpoint tip counts.

The climb law gave **4,173-fold suppression at 40 b depth**. Permanent arrest of residual glide at 50 b and the imposed vacancy drive are explicit model assumptions. The hairpin lifetime remains mesh-sensitive.

All **15 release tests passed** on the designated build host. The seven requested files are committed locally on `astra/growth-front-climb` at `42a947d`, and the worktree is clean. Cargo now requires `--bin front` or `--bin dislocation` when invoking `cargo run`.