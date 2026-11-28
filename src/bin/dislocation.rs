use std::env;

use dislocation::crystal::{Burgers, SlipPlane};
use dislocation::elasticity::{
    segment_elastic_self_force_node4, segment_stress_nonsingular, ElasticParams,
};
use dislocation::network::{DislocationNet, SimParams};
use dislocation::search::{
    build_asymmetric_terrace_source, build_dual_species_junction_source, build_hopf_linked_loops,
    build_sessile_locked_source, build_superjogged_source, build_tetralock_source,
    evaluate_rung2a_four_species, make_protocol_for_candidate, parallel_search_rung1, run_stages,
    CycleCandidate, SeedKind, StressStage,
};
use dislocation::topology::extract_patterns;
use dislocation::vec3::{Mat3, Vec3};

fn main() {
    let args: Vec<String> = env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("verify");

    match cmd {
        "verify" => cmd_verify(),
        "probe" => cmd_probe(),
        "search" => {
            let threads: usize = args
                .get(2)
                .and_then(|s| s.parse().ok())
                .unwrap_or_else(|| {
                    std::thread::available_parallelism()
                        .map(|n| n.get())
                        .unwrap_or(4)
                });
            cmd_search(threads);
        }
        "crosstalk" => cmd_crosstalk(),
        "trace" => cmd_trace(),
        other => {
            eprintln!(
                "Usage: dislocation [verify | probe | search [threads] | crosstalk | trace]\nUnknown subcommand: {}",
                other
            );
            std::process::exit(1);
        }
    }
}

/// Computes the exact distance along `b_hat` between the centroids of the two conjugate-plane (`n2`) bridges.
fn measure_bridge_span(net: &DislocationNet, bridge_plane: SlipPlane, b_hat: Vec3) -> f64 {
    // Group connected segments on `bridge_plane` into distinct bridge chains
    let mut adj: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
    for s in net.segments() {
        if s.plane == bridge_plane {
            adj.entry(s.u).or_default().push(s.v);
            adj.entry(s.v).or_default().push(s.u);
        }
    }
    let mut vis = std::collections::HashSet::new();
    let mut centroids = Vec::new();
    for &start in adj.keys() {
        if !vis.insert(start) {
            continue;
        }
        let mut stack = vec![start];
        let mut sum = Vec3::ZERO;
        let mut count = 0usize;
        while let Some(u) = stack.pop() {
            sum += net.node(u).pos;
            count += 1;
            if let Some(nbrs) = adj.get(&u) {
                for &v in nbrs {
                    if vis.insert(v) {
                        stack.push(v);
                    }
                }
            }
        }
        centroids.push(sum / (count as f64));
    }
    if centroids.len() < 2 {
        return 0.0;
    }
    let mut max_proj = 0.0f64;
    for i in 0..centroids.len() {
        for j in (i + 1)..centroids.len() {
            max_proj = max_proj.max((centroids[j] - centroids[i]).dot(b_hat).abs());
        }
    }
    max_proj
}

fn cmd_verify() {
    println!("=== 1. Non-singular elasticity & topological invariant checks ===");
    let ep = ElasticParams::default();
    let b = Burgers::B111_PPP.to_cartesian();
    let loop_pts = [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(40.0, 0.0, 0.0),
        Vec3::new(40.0, 30.0, 12.0),
        Vec3::new(0.0, 30.0, 12.0),
    ];
    let eval_s = |p: Vec3| -> Mat3 {
        let mut s = Mat3::ZERO;
        for i in 0..loop_pts.len() {
            s += segment_stress_nonsingular(
                loop_pts[i],
                loop_pts[(i + 1) % loop_pts.len()],
                b,
                p,
                &ep,
            );
        }
        s
    };
    let pt = Vec3::new(17.5, 11.2, 4.3);
    let s0 = eval_s(pt);
    let h = 1e-4;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    let mut div = [0.0; 3];
    for j in 0..3 {
        let sp = eval_s(pt + axes[j] * h);
        let sm = eval_s(pt - axes[j] * h);
        for i in 0..3 {
            div[i] += (sp.0[i][j] - sm.0[i][j]) / (2.0 * h);
        }
    }
    let rel_div = Vec3(div).norm() / s0.frobenius_norm();
    println!(
        "Closed-loop ||div(sigma^ns)|| / ||sigma^ns|| = {:.3e}",
        rel_div
    );
    assert!(rel_div < 1e-9);

    let fs = segment_elastic_self_force_node4(loop_pts[0], loop_pts[1], b, &ep);
    println!(
        "Analytical non-singular self-force magnitude = {:.6e} mu*b^2",
        fs.norm()
    );

    let hopf = build_hopf_linked_loops(50.0);
    let hopf_pats = extract_patterns(&hopf, 10.0);
    println!(
        "Hopf-linked pair (R=50b, r_bind=10b): bound complexes = {}, link_sig = {:?}",
        hopf_pats.len(),
        hopf_pats[0].cycle_link_signature
    );
    assert_eq!(hopf_pats.len(), 1);
    assert_eq!(hopf_pats[0].cycle_link_signature, vec![1]);

    println!("\n=== 2. Isolating superjog corner drift under zero-parasitic dual-plane shear ===");
    // Use `dual_plane_shear(n1, n2, b_hat, 0.015, 0.0)` so external resolved shear on `n2` is identically 0!
    // Any motion of the two `n2` superjogs along `b_hat` comes strictly from bowing-arm Peach-Koehler/line-tension pull!
    let b_src = Burgers::B111_PPP;
    let planes = b_src.slip_planes_110();
    let n1 = planes[0].unit_normal().unwrap();
    let n2 = planes[1].unit_normal().unwrap();
    let b_hat = b_src.to_cartesian().normalized().unwrap();
    let sig_bow = Mat3::dual_plane_shear(n1, n2, b_hat, 0.015, 0.0);

    for &pe in &[0.0, 0.008] {
        let mut p = SimParams::default();
        p.peierls_edge = pe;
        p.enable_cross_slip = false;
        let mut net = build_superjogged_source(Vec3::ZERO, b_src, 200.0, 80.0, 0);
        let stages = [
            StressStage {
                sigma: sig_bow,
                duration: 36_000.0,
                cross_slip_on: false,
            },
            StressStage {
                sigma: Mat3::ZERO,
                duration: 4_000.0,
                cross_slip_on: false,
            },
        ];
        let res = run_stages(&mut net, &stages, &p, 20.0, 1200);
        let pats = extract_patterns(&net, 220.0);
        let active = pats.iter().filter(|x| !x.is_passive_radiation).count();
        let passive = pats.iter().filter(|x| x.is_passive_radiation).count();
        let bridge_span = measure_bridge_span(&net, planes[1], b_hat);
        println!(
            "peierls_edge = {:.4} mu -> ok = {:?}, segs = {:3}, total_len = {:8.1} b, bridge_span = {:6.1} b (init 200b), active = {}, passive_loops = {}",
            pe,
            res.is_ok(),
            net.segments().len(),
            net.total_line_length(),
            bridge_span,
            active,
            passive
        );
    }
}

fn evolve_tetralock(
    net: &mut DislocationNet,
    tau: f64,
    junction_threshold: f64,
) -> Result<(), String> {
    let b = Burgers::B111_PPP;
    let planes = b.slip_planes_110();
    let n1 = planes[0].unit_normal().unwrap();
    let n2 = planes[1].unit_normal().unwrap();
    let b_hat = b.to_cartesian().normalized().unwrap();
    let p = SimParams {
        enable_cross_slip: false,
        peierls_junction_100: junction_threshold,
        ..SimParams::default()
    };
    let stages = [
        StressStage {
            sigma: Mat3::dual_plane_shear(n1, n2, b_hat, tau, 0.0),
            duration: 38_000.0,
            cross_slip_on: false,
        },
        StressStage {
            sigma: Mat3::ZERO,
            duration: 2_000.0,
            cross_slip_on: false,
        },
    ];
    run_stages(net, &stages, &p, 20.0, 1200)
}

fn cmd_probe() {
    let b = Burgers::B111_PPP;
    let planes = b.slip_planes_110();
    let n1 = planes[0].unit_normal().unwrap();
    let n2 = planes[1].unit_normal().unwrap();
    let b_hat = b.to_cartesian().normalized().unwrap();

    println!("=== 1. Probing Rung 0: Rank-3 0D-locked `[2,0,0]` Frank-Read source (`tetralock`, L=160b) ===");
    for &(tau, junction_threshold) in &[
        (0.004, 0.050),
        (0.008, 0.050),
        (0.012, 0.050),
        (0.016, 0.000),
        (0.016, 0.010),
        (0.016, 0.025),
        (0.016, 0.050),
    ] {
        let mut net = build_tetralock_source(Vec3::ZERO, 160.0);
        let res = evolve_tetralock(&mut net, tau, junction_threshold);
        let pats = extract_patterns(&net, 180.0);
        let active = pats.iter().filter(|x| !x.is_passive_radiation).count();
        let passive = pats.iter().filter(|x| x.is_passive_radiation).count();
        let posts: Vec<_> = net
            .segments()
            .into_iter()
            .filter(|s| matches!(s.b.0, [2 | -2, 0, 0]))
            .collect();
        let half = 160.0 / (2.0 * 3.0_f64.sqrt());
        let max_post_offset = posts
            .iter()
            .flat_map(|s| [s.u, s.v])
            .map(|i| {
                let x = net.node(i).pos;
                [-half, half]
                    .into_iter()
                    .map(|h| (x.x() - h).hypot(x.y() - h))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max);
        let passive_b: Vec<_> = pats
            .iter()
            .filter(|x| x.is_passive_radiation)
            .map(|x| x.branches[0].b.0)
            .collect();
        println!(
            "tetralock L=160b, tau = {:.4} mu, junction_threshold = {:.3} mu -> ok = {:?}, segs = {:3}, total_len = {:8.1} b, active_sources = {}, detached_passive_loops = {}, b = {:?}, post_segs = {}, max_post_offset = {:.2} b, t = {:.2}, status = {:?}",
            tau,
            junction_threshold,
            res.is_ok(),
            net.segments().len(),
            net.total_line_length(),
            active,
            passive, passive_b, posts.len(), max_post_offset, net.time, res
        );
    }

    println!("\n=== 2. Small-anchor self-unzipping check: Rank-2 `[2,0,0]` lock with W=38b << L=160b ===");
    for &tau in &[0.006, 0.012] {
        let mut p = SimParams::default();
        p.enable_cross_slip = false;
        p.peierls_junction_100 = 0.05;
        let mut net = build_sessile_locked_source(Vec3::ZERO, b, 160.0);
        let stages = [
            StressStage {
                sigma: Mat3::dual_plane_shear(n1, n2, b_hat, tau, 0.0),
                duration: 20_000.0,
                cross_slip_on: false,
            },
            StressStage {
                sigma: Mat3::ZERO,
                duration: 2_000.0,
                cross_slip_on: false,
            },
        ];
        let res = run_stages(&mut net, &stages, &p, 20.0, 1000);
        let junc_count = net
            .segments()
            .iter()
            .filter(|s| s.b.is_junction_100())
            .count();
        let pats = extract_patterns(&net, 180.0);
        println!(
            "small-anchor W=38b, tau = {:.4} mu -> ok = {:?}, remaining_[200]_segs = {}, active = {}, passive_loops = {}",
            tau,
            res.is_ok(),
            junc_count,
            pats.iter().filter(|x| !x.is_passive_radiation).count(),
            pats.iter().filter(|x| x.is_passive_radiation).count()
        );
    }

    println!("\n=== 3. Probing Hopf-link `<100>` theta-fusion vs cutting barrier (Schneider 1977 Fig. 2) ===");
    for &tau in &[0.0, 0.004, 0.008, 0.012, 0.016, 0.024] {
        let mut p = SimParams::default();
        p.enable_cross_slip = false;
        let mut net = build_hopf_linked_loops(60.0);
        let sig = Mat3::resolved_shear(n1, b_hat, tau);
        let stages = [StressStage {
            sigma: sig,
            duration: 6_000.0,
            cross_slip_on: false,
        }];
        run_stages(&mut net, &stages, &p, 5.0, 800).expect("Hopf probe must reach 6000 t0");
        let pats = extract_patterns(&net, 20.0);
        let max_lk = pats
            .iter()
            .flat_map(|pt| pt.cycle_link_signature.iter().copied())
            .max()
            .unwrap_or(0);
        let junc_segs = net
            .segments()
            .iter()
            .filter(|s| s.b.is_junction_100())
            .count();
        println!(
            "Hopf R=60b at tau = {:.4} mu -> complexes = {}, max |Lk| = {}, [100]_junction_segs = {}, nodes = {}",
            tau,
            pats.len(),
            max_lk,
            junc_segs,
            net.active_node_count()
        );
    }
}

fn cmd_search(threads: usize) {
    println!(
        "=== Parallel Search for Rung 1 & Rung 2a across 4 Seed/Protocol Families ({} threads) ===",
        threads
    );
    let mut grid = Vec::new();

    // Family 1: Asymmetric 5-vertex terrace with 5-stage stress-only protocol (bow+hold -> transfer -> return -> reverse contract -> arrest)
    for &span_l in &[180.0, 240.0] {
        let jog_h = 0.66 * span_l;
        for &tau1 in &[0.012, 0.015] {
            for &t1 in &[55_000.0, 80_000.0] {
                for &tau2 in &[0.013, 0.016] {
                    for &t2 in &[20_000.0, 32_000.0] {
                        for &tau_contract in &[0.0, -0.0065] {
                            grid.push(CycleCandidate {
                                kind: SeedKind::AsymmetricTerrace,
                                span_l,
                                jog_h,
                                tau1,
                                tau_hold: 0.5 * tau1,
                                t1,
                                tau2,
                                t2,
                                tau3: tau1,
                                t3: 0.9 * t1,
                                tau_contract,
                                t_contract: if tau_contract == 0.0 { 0.0 } else { 70_000.0 },
                                t_relax: 10_000.0,
                                peierls_edge: 0.0055,
                                tau_cs: 0.0095,
                            });
                        }
                    }
                }
            }
        }
    }

    // Family 2: Asymmetric terrace with 7-stage 3rd-plane degeneracy excursion (testing Gen-2 `a+d` collision evasion)
    for &span_l in &[200.0, 240.0] {
        let jog_h = 0.66 * span_l;
        for &tau1 in &[0.013, 0.015] {
            for &tau2 in &[0.014, 0.016] {
                grid.push(CycleCandidate {
                    kind: SeedKind::AsymmetricTerraceExcursion,
                    span_l,
                    jog_h,
                    tau1,
                    tau_hold: 0.5 * tau1,
                    t1: 65_000.0,
                    tau2,
                    t2: 24_000.0,
                    tau3: tau1,
                    t3: 60_000.0,
                    tau_contract: -0.0065,
                    t_contract: 75_000.0,
                    t_relax: 10_000.0,
                    peierls_edge: 0.0055,
                    tau_cs: 0.0095,
                });
            }
        }
    }

    // Family 3: Symmetric Koehler superjogged dipole
    for &span_l in &[160.0, 210.0] {
        for &jog_h in &[65.0, 110.0] {
            for &tau1 in &[0.013, 0.016] {
                for &tau2 in &[0.013, 0.016] {
                    grid.push(CycleCandidate {
                        kind: SeedKind::SuperjoggedDipole,
                        span_l,
                        jog_h,
                        tau1,
                        tau_hold: 0.45 * tau1,
                        t1: 50_000.0,
                        tau2,
                        t2: 22_000.0,
                        tau3: tau1,
                        t3: 45_000.0,
                        tau_contract: -0.0055,
                        t_contract: 45_000.0,
                        t_relax: 10_000.0,
                        peierls_edge: 0.0055,
                        tau_cs: 0.0090,
                    });
                }
            }
        }
    }

    // Family 4: Dual-species `[2,0,0]` junction spine (`1/2[111] + 1/2[1,-1,-1] -> [2,0,0]`)
    for &span_l in &[200.0, 240.0] {
        for &arm_w in &[54.0, 78.0] {
            for &u_main in &[0.012, 0.015] {
                for &t_pulse in &[35_000.0, 55_000.0] {
                    grid.push(CycleCandidate {
                        kind: SeedKind::DualSpeciesJunction,
                        span_l,
                        jog_h: arm_w,
                        tau1: u_main,
                        tau_hold: 0.35 * u_main,
                        t1: t_pulse,
                        tau2: u_main,
                        t2: 1.4 * t_pulse,
                        tau3: 0.85 * u_main,
                        t3: 1.2 * t_pulse,
                        tau_contract: -0.003,
                        t_contract: 35_000.0,
                        t_relax: 10_000.0,
                        peierls_edge: 0.0040,
                        tau_cs: 0.0120,
                    });
                }
            }
        }
    }

    println!("Total Rung 1 candidates queued across 4 families: {}", grid.len());
    let outcomes = parallel_search_rung1(grid, threads);

    let inv_failures = outcomes.iter().filter(|o| !o.invariant_ok).count();
    let multi_active: Vec<_> = outcomes
        .iter()
        .filter(|o| o.active_complexes >= 2)
        .collect();
    let mut hits: Vec<_> = outcomes
        .iter()
        .filter(|o| o.matched_copies >= 2)
        .collect();
    hits.sort_by(|a, b| {
        b.gen2_full_crystal_matches
            .cmp(&a.gen2_full_crystal_matches)
            .then_with(|| b.gen2_isolated_matches.cmp(&a.gen2_isolated_matches))
            .then_with(|| b.matched_copies.cmp(&a.matched_copies))
            .then_with(|| a.best_span_err.partial_cmp(&b.best_span_err).unwrap())
    });

    println!(
        "Search summary: total={}, seg_cap/abort={}, >=2_separated_active_complexes={}, >=2_matched_copies={} (gen2_iso>=2: {}, gen2_full>=3: {}).",
        outcomes.len(),
        inv_failures,
        multi_active.len(),
        hits.len(),
        hits.iter().filter(|h| h.gen2_isolated_matches >= 2).count(),
        hits.iter().filter(|h| h.gen2_full_crystal_matches >= 3).count(),
    );

    // Per-family breakdown
    for fam in [
        SeedKind::AsymmetricTerrace,
        SeedKind::AsymmetricTerraceExcursion,
        SeedKind::SuperjoggedDipole,
        SeedKind::DualSpeciesJunction,
    ] {
        let fam_all: Vec<_> = outcomes.iter().filter(|o| o.candidate.kind == fam).collect();
        let fam_act2 = fam_all.iter().filter(|o| o.active_complexes >= 2).count();
        let fam_pass = fam_all.iter().filter(|o| o.passive_loops >= 1).count();
        let fam_hit = fam_all.iter().filter(|o| o.matched_copies >= 2).count();
        println!(
            "  Family {:28?} -> n={:2}, aborted={}, final_with_passive_loops={:2}, >=2_active_complexes={:2}, >=2_matched={:2}",
            fam,
            fam_all.len(),
            fam_all.iter().filter(|o| !o.invariant_ok).count(),
            fam_pass,
            fam_act2,
            fam_hit
        );
    }

    for (rank, h) in hits.iter().take(10).enumerate() {
        println!(
            "  HIT #{:02}: copies={} (gen2_iso={}, gen2_full={}), sep={:6.1}b, span_err={:.3}, active={}, passive={} | {:?}",
            rank + 1,
            h.matched_copies,
            h.gen2_isolated_matches,
            h.gen2_full_crystal_matches,
            h.min_copy_separation,
            h.best_span_err,
            h.active_complexes,
            h.passive_loops,
            h.candidate
        );
    }

    if let Some(best) = hits.first() {
        println!("\n=== Testing Rung 2a (4-species blind O_h multiaxial protocol -> 2 bits) on top candidate ===");
        let r2 = evaluate_rung2a_four_species(&best.candidate);
        for (b_sp, same, nonmatch, sep) in r2 {
            println!(
                "  Species b={:?} -> matched_same_species={}, nonmatching_active={}, min_sep={:.1}b",
                b_sp.0, same, nonmatch, sep
            );
        }
    } else {
        let mut near = multi_active;
        near.sort_by_key(|o| std::cmp::Reverse((o.active_complexes, o.passive_loops)));
        println!(
            "\nTop trajectories producing >= 2 separated active complexes (showing structural divergence from parent):"
        );
        for n in near.iter().take(12) {
            println!(
                "  kind={:?}, L={:.0}b, active={}, passive={}, matched={} | tau1={:.4}, tau2={:.4}, t1={:.0}, t2={:.0}, tc={:.4}",
                n.candidate.kind,
                n.candidate.span_l,
                n.active_complexes,
                n.passive_loops,
                n.matched_copies,
                n.candidate.tau1,
                n.candidate.tau2,
                n.candidate.t1,
                n.candidate.t2,
                n.candidate.tau_contract
            );
        }
    }
}

fn cmd_crosstalk() {
    println!("=== Exact Worst-Word Peach-Koehler Crosstalk Bound Across Multi-Slot Chains (Rung 2b) ===");
    let ep = ElasticParams::default();
    let b_pos = Burgers::B111_PPP;
    let b_neg = b_pos.neg();
    let n_plane = SlipPlane::canonical([1, -1, 0]);
    let p_plane = SlipPlane::canonical([1, 0, -1]);
    let s_hat = b_pos.to_cartesian().normalized().unwrap();
    let n_unit = n_plane.unit_normal().unwrap();
    let p_unit = p_plane.unit_normal().unwrap();
    let m_p = p_unit.cross(s_hat).normalized().unwrap();
    // Chain axis perpendicular to active glide plane `n_unit`
    let chain_axis = n_unit;

    // Compare 3 physical slot architectures encoding binary sign `s_j in {+1, -1}` (`+b` vs `-b`):
    //   1. Extended screw-dominated slot (`span_l = 900b, jog_h = 450b`: unscreened 1/r line regime for D <= 240b)
    //   2. Mesoscopic asymmetric terrace slot (`span_l = 240b, jog_h = 158.4b`: 1/r -> 1/R^2 -> 1/R^3 crossover)
    //   3. Compact closed shear loop (`span_l = 60b, jog_h = 40b`: 1/R^3 zeta(3)-convergent multipole regime)
    for &(label, span_l, jog_h) in &[
        ("Extended line-regime slot (L=900b, h=450b)", 900.0, 450.0),
        ("Rung-1 terrace slot (L=240b, h=158.4b)", 240.0, 158.4),
        ("Compact loop slot (L=60b, h=40b)", 60.0, 40.0),
    ] {
        let tau_fr = (ep.mu / (2.0 * std::f64::consts::PI * (1.0 - 0.5 * ep.nu) * span_l))
            * (span_l / ep.a).ln();
        // Probe at the EXACT midpoint of slot 0's active elevated screw span `B -> C` (`+m_p * jog_h`)!
        let probe_pt = m_p * jog_h;
        println!(
            "\n--- {} | tau_FR(L) = {:.5} mu | probe = active span midpoint ---",
            label, tau_fr
        );

        for &d_pitch in &[80.0, 120.0, 240.0, 480.0] {
            let mut line = format!("  D = {:5.1}b (D/L={:4.2}):", d_pitch, d_pitch / span_l);
            for &k_slots in &[3usize, 5, 9, 17] {
                let half = (k_slots / 2) as i32;
                let mut sum_abs_c = 0.0f64;
                let mut sum_mean = 0.0f64;
                let mut max_net = build_asymmetric_terrace_source(Vec3::ZERO, b_pos, span_l, jog_h);
                let mut min_net = build_asymmetric_terrace_source(Vec3::ZERO, b_pos, span_l, jog_h);
                let sig_self = max_net.internal_stress_at(probe_pt, &ep);

                for m in -half..=half {
                    if m == 0 {
                        continue;
                    }
                    let offset = chain_axis * (m as f64 * d_pitch);
                    let slot_plus = build_asymmetric_terrace_source(offset, b_pos, span_l, jog_h);
                    // Reverse Burgers sign on the identical geometric locus (`b -> -b`) so `s_m in {+1, -1}` is pure sign encoding
                    let mut slot_minus = DislocationNet::new();
                    let mut remap = std::collections::HashMap::new();
                    for id in slot_plus.active_node_ids() {
                        remap.insert(id, slot_minus.alloc_node(slot_plus.node(id).pos));
                    }
                    for seg in slot_plus.segments() {
                        slot_minus.connect(remap[&seg.u], remap[&seg.v], seg.b.neg(), seg.plane);
                    }
                    let _ = b_neg;

                    let tau_plus = slot_plus
                        .internal_stress_at(probe_pt, &ep)
                        .mul_vec(s_hat)
                        .dot(n_unit);
                    let tau_minus = slot_minus
                        .internal_stress_at(probe_pt, &ep)
                        .mul_vec(s_hat)
                        .dot(n_unit);
                    let mean_0m = 0.5 * (tau_plus + tau_minus);
                    let c_0m = 0.5 * (tau_plus - tau_minus);
                    sum_mean += mean_0m;
                    sum_abs_c += c_0m.abs();
                    if c_0m >= 0.0 {
                        max_net.append_network(&slot_plus);
                        min_net.append_network(&slot_minus);
                    } else {
                        max_net.append_network(&slot_minus);
                        min_net.append_network(&slot_plus);
                    }
                }
                // Verify assembled multi-slot networks satisfy all closed-circuit & plane invariants (zero dangling nodes!)
                max_net.check_invariants().unwrap();
                min_net.check_invariants().unwrap();
                let tau_max = (max_net.internal_stress_at(probe_pt, &ep) - sig_self)
                    .mul_vec(s_hat)
                    .dot(n_unit);
                let tau_min = (min_net.internal_stress_at(probe_pt, &ep) - sig_self)
                    .mul_vec(s_hat)
                    .dot(n_unit);
                assert!((0.5 * (tau_max - tau_min) - sum_abs_c).abs() < 1e-12);
                assert!((0.5 * (tau_max + tau_min) - sum_mean).abs() < 1e-12);

                line.push_str(&format!(
                    "  k={:2}: {:.5}mu ({:5.1}% FR)",
                    k_slots,
                    sum_abs_c,
                    100.0 * sum_abs_c / tau_fr
                ));
            }
            println!("{}", line);
        }
    }
}

fn cmd_trace() {
    let b = Burgers::B111_PPP;
    println!("=== Detailed Stage-by-Stage Trace of Asymmetric 5-Vertex Terrace Candidate (L=240b, h=158.4b) ===");
    let cand = CycleCandidate {
        kind: SeedKind::AsymmetricTerrace,
        span_l: 240.0,
        jog_h: 158.4,
        tau1: 0.0140,
        tau_hold: 0.0070,
        t1: 75_000.0,
        tau2: 0.0140,
        t2: 24_000.0,
        tau3: 0.0140,
        t3: 70_000.0,
        tau_contract: -0.0068,
        t_contract: 95_000.0,
        t_relax: 10_000.0,
        peierls_edge: 0.0055,
        tau_cs: 0.0100,
    };
    let mut p = SimParams::default();
    p.peierls_edge = cand.peierls_edge;
    p.peierls_screw = 0.35 * cand.peierls_edge;
    p.tau_cross_slip = cand.tau_cs;
    p.l_min = 20.0;
    p.l_max = 56.0;
    p.cross_slip_min_len = 80.0;

    let mut net = build_asymmetric_terrace_source(Vec3::ZERO, b, cand.span_l, cand.jog_h);
    let stages = make_protocol_for_candidate(b, &cand);
    let labels = [
        "Stage 1: Bow + hold (75k t0)",
        "Stage 2: Cross-slip front transfer (24k t0)",
        "Stage 3: Return & neck completion (70k t0)",
        "Stage 4: Reverse return-arm contraction (95k t0)",
        "Stage 5: Zero-stress arrest (10k t0)",
    ];
    for (label, st) in labels.iter().zip(stages.iter()) {
        let res = run_stages(&mut net, std::slice::from_ref(st), &p, 20.0, 1200);
        let pats = extract_patterns(&net, 384.0);
        println!(
            "  {} -> ok={:?}, segs={:3}, len={:8.1}b, active={}, passive={}",
            label,
            res.is_ok(),
            net.segments().len(),
            net.total_line_length(),
            pats.iter().filter(|x| !x.is_passive_radiation).count(),
            pats.iter().filter(|x| x.is_passive_radiation).count(),
        );
        for (idx, pt) in pats.iter().enumerate() {
            println!(
                "    pat[{}]: passive={}, verts={}, branches={}, len={:.1}b, centroid=({:.0},{:.0},{:.0})",
                idx,
                pt.is_passive_radiation,
                pt.vertex_positions.len(),
                pt.branches.len(),
                pt.total_length,
                pt.centroid.x(),
                pt.centroid.y(),
                pt.centroid.z()
            );
        }
    }

    println!("\n=== Detailed Stage-by-Stage Trace of Dual-Species `[2,0,0]` Junction Source (L_junc=240b) ===");
    let dual_cand = CycleCandidate {
        kind: SeedKind::DualSpeciesJunction,
        span_l: 240.0,
        jog_h: 54.0,
        tau1: 0.012,
        tau_hold: 0.004,
        t1: 30_000.0,
        tau2: 0.012,
        t2: 50_000.0,
        tau3: 0.010,
        t3: 45_000.0,
        tau_contract: -0.003,
        t_contract: 40_000.0,
        t_relax: 10_000.0,
        peierls_edge: 0.0040,
        tau_cs: 0.0120,
    };
    let mut net_d = build_dual_species_junction_source(Vec3::ZERO, 120.0, 168.0, 54.0);
    let stages_d = make_protocol_for_candidate(b, &dual_cand);
    for (idx, st) in stages_d.iter().enumerate() {
        let res = run_stages(&mut net_d, std::slice::from_ref(st), &p, 20.0, 1200);
        let junc_segs = net_d
            .segments()
            .iter()
            .filter(|s| s.b.is_junction_100())
            .count();
        let pats = extract_patterns(&net_d, 384.0);
        println!(
            "  Dual stage {} (dt={:.0}) -> ok={:?}, segs={:3}, [200]_segs={}, active={}, passive={}",
            idx + 1,
            st.duration,
            res.is_ok(),
            net_d.segments().len(),
            junc_segs,
            pats.iter().filter(|x| !x.is_passive_radiation).count(),
            pats.iter().filter(|x| x.is_passive_radiation).count(),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(
        debug_assertions,
        ignore = "long trajectory; run with cargo test --release"
    )]
    fn zero_threshold_tetralock_preserves_glide_planes_through_40000() {
        let mut net = build_tetralock_source(Vec3::ZERO, 160.0);
        evolve_tetralock(&mut net, 0.016, 0.0).unwrap();
        assert!((net.time - 40_000.0).abs() < 1e-8);
        net.check_invariants().unwrap();
    }
}
