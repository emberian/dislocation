use std::env;

use dislocation::crystal::{Burgers, SlipPlane};
use dislocation::elasticity::{
    segment_elastic_self_force_node4, segment_stress_nonsingular, ElasticParams,
};
use dislocation::network::SimParams;
use dislocation::search::{
    build_hopf_linked_loops, build_sessile_locked_source, build_superjogged_source,
    evaluate_rung2a_four_species, parallel_search_rung1, run_stages, CycleCandidate, StressStage,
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
        other => {
            eprintln!(
                "Usage: dislocation [verify | probe | search [threads] | crosstalk]\nUnknown subcommand: {}",
                other
            );
            std::process::exit(1);
        }
    }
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
    println!("Analytical non-singular self-force magnitude = {:.6e} mu*b^2", fs.norm());

    let hopf = build_hopf_linked_loops(50.0);
    let hopf_pats = extract_patterns(&hopf, 10.0); // even with tiny r_bind=10 < radius=50, Lk=1 binds them!
    println!(
        "Hopf-linked pair (R=50b, r_bind=10b): bound complexes = {}, link_sig = {:?}",
        hopf_pats.len(),
        hopf_pats[0].cycle_link_signature
    );
    assert_eq!(hopf_pats.len(), 1);
    assert_eq!(hopf_pats[0].cycle_link_signature, vec![1]);

    println!("\n=== 2. Testing analytical prediction: superjog inward-glide collapse ===");
    // Superjogged source of span L=120b, height h=30b bowed on n1=(1,-1,0) at tau_1 = 0.014 mu:
    // Compare peierls_edge = 0.0 (predicted to collapse span along b!) vs peierls_edge = 0.006 mu!
    let b_src = Burgers::B111_PPP;
    let n1 = SlipPlane::canonical([1, -1, 0]).unit_normal().unwrap();
    let b_hat = b_src.to_cartesian().normalized().unwrap();
    let sig_bow = Mat3::resolved_shear(n1, b_hat, 0.014);

    for &pe in &[0.0, 0.006] {
        let mut p = SimParams::default();
        p.peierls_edge = pe;
        p.enable_cross_slip = false;
        let mut net = build_superjogged_source(Vec3::ZERO, b_src, 120.0, 30.0, 0);
        let stages = [StressStage {
            sigma: sig_bow,
            duration: 2200.0,
            cross_slip_on: false,
        }];
        run_stages(&mut net, &stages, &p, 2.0, 600).unwrap();
        let pats = extract_patterns(&net, 180.0);
        let active = pats.iter().filter(|x| !x.is_passive_radiation).count();
        let passive = pats.iter().filter(|x| x.is_passive_radiation).count();
        println!(
            "peierls_edge = {:.4} mu -> total_len = {:7.1} b, active_sources = {}, emitted_loops = {}",
            pe,
            net.total_line_length(),
            active,
            passive
        );
    }
}

fn cmd_probe() {
    println!("=== Probing Rung 0: Sessile-[200]-junction-locked Frank-Read loop emission ===");
    let b = Burgers::B111_PPP;
    let n1 = SlipPlane::canonical([1, -1, 0]).unit_normal().unwrap();
    let b_hat = b.to_cartesian().normalized().unwrap();

    for &tau in &[0.006, 0.010, 0.014, 0.018] {
        let mut p = SimParams::default();
        p.enable_cross_slip = false;
        p.peierls_junction_100 = 0.04;
        let mut net = build_sessile_locked_source(Vec3::ZERO, b, 130.0);
        let stages = [
            StressStage {
                sigma: Mat3::resolved_shear(n1, b_hat, tau),
                duration: 3200.0,
                cross_slip_on: false,
            },
            StressStage {
                sigma: Mat3::ZERO,
                duration: 200.0,
                cross_slip_on: false,
            },
        ];
        let res = run_stages(&mut net, &stages, &p, 2.5, 800);
        let pats = extract_patterns(&net, 160.0);
        let active = pats.iter().filter(|x| !x.is_passive_radiation).count();
        let passive = pats.iter().filter(|x| x.is_passive_radiation).count();
        println!(
            "tau = {:.4} mu -> ok = {:?}, segs = {:3}, total_len = {:7.1} b, active = {}, passive_loops = {}",
            tau,
            res.is_ok(),
            net.segments().len(),
            net.total_line_length(),
            active,
            passive
        );
    }

    println!("\n=== Probing Hopf-link intersection barrier (Schneider 1977 Fig. 2) ===");
    for &tau in &[0.004, 0.008, 0.015, 0.025] {
        let mut p = SimParams::default();
        p.enable_cross_slip = false;
        let mut net = build_hopf_linked_loops(60.0);
        // Pull the two linked loops in opposite directions!
        let sig = Mat3::resolved_shear(n1, b_hat, tau);
        let stages = [StressStage {
            sigma: sig,
            duration: 1500.0,
            cross_slip_on: false,
        }];
        let _ = run_stages(&mut net, &stages, &p, 2.0, 600);
        let pats = extract_patterns(&net, 20.0);
        let max_lk = pats
            .iter()
            .flat_map(|pt| pt.cycle_link_signature.iter().copied())
            .max()
            .unwrap_or(0);
        println!(
            "Hopf R=60b at tau = {:.4} mu -> complexes = {}, max |Lk| = {}, nodes = {}",
            tau,
            pats.len(),
            max_lk,
            net.active_node_count()
        );
    }
}

fn cmd_search(threads: usize) {
    println!(
        "=== Parallel Search for Rung 1 (0-bit source self-reproduction) on {} threads ===",
        threads
    );
    let mut grid = Vec::new();
    for &span_l in &[100.0, 130.0] {
        for &jog_h in &[28.0, 42.0] {
            for &tau1 in &[0.011, 0.015, 0.019] {
                for &t1 in &[900.0, 1500.0] {
                    for &tau2 in &[0.010, 0.015] {
                        for &t2 in &[500.0, 900.0] {
                            for &tau3 in &[0.012, 0.017] {
                                grid.push(CycleCandidate {
                                    span_l,
                                    jog_h,
                                    tau1,
                                    t1,
                                    tau2,
                                    t2,
                                    tau3,
                                    t3: 1400.0,
                                    t_relax: 400.0,
                                    peierls_edge: 0.005,
                                    tau_cs: 0.004,
                                });
                            }
                        }
                    }
                }
            }
        }
    }
    println!("Total Rung 1 candidates queued: {}", grid.len());
    let outcomes = parallel_search_rung1(grid, threads);

    let mut hits: Vec<_> = outcomes
        .iter()
        .filter(|o| o.matched_copies >= 2)
        .collect();
    hits.sort_by(|a, b| {
        b.gen2_total_matches
            .cmp(&a.gen2_total_matches)
            .then_with(|| b.matched_copies.cmp(&a.matched_copies))
            .then_with(|| a.best_span_err.partial_cmp(&b.best_span_err).unwrap())
    });

    println!(
        "Search complete: {}/{} candidates yielded >= 2 matched active complexes ({} achieved Gen-2 closure >= 2).",
        hits.len(),
        outcomes.len(),
        hits.iter().filter(|h| h.gen2_total_matches >= 2).count()
    );

    for (rank, h) in hits.iter().take(10).enumerate() {
        println!(
            "  #{:02}: copies={} (gen2={}), sep={:6.1}b (r_bind={:5.1}b), span_err={:.3}, active={}, passive={} | {:?}",
            rank + 1,
            h.matched_copies,
            h.gen2_total_matches,
            h.min_copy_separation,
            1.5 * h.candidate.span_l,
            h.best_span_err,
            h.active_complexes,
            h.passive_loops,
            h.candidate
        );
    }

    if let Some(best) = hits.first() {
        println!("\n=== Testing Rung 2a (4-species blind O_h multiaxial protocol -> 2 bits) on top Rung 1 candidate ===");
        let r2 = evaluate_rung2a_four_species(&best.candidate);
        for (b_sp, same, wrong, sep) in r2 {
            println!(
                "  Species b={:?} -> matched_same_species={}, wrong_species={}, min_sep={:.1}b",
                b_sp.0, same, wrong, sep
            );
        }
    } else {
        // Print diagnostic summary of closest near-misses (active_complexes >= 2)
        let mut near: Vec<_> = outcomes
            .iter()
            .filter(|o| o.active_complexes >= 2)
            .collect();
        near.sort_by_key(|o| std::cmp::Reverse(o.active_complexes));
        println!(
            "Near-misses producing >= 2 separated active complexes (not yet within eps=0.30 span tolerance): {}",
            near.len()
        );
        for n in near.iter().take(8) {
            println!(
                "  active={}, passive={}, matched={}, inv_ok={} | {:?}",
                n.active_complexes, n.passive_loops, n.matched_copies, n.invariant_ok, n.candidate
            );
        }
    }
}

fn cmd_crosstalk() {
    println!("=== Measuring 1/r Peach-Koehler crosstalk across bound multi-slot source chains (Rung 2b bound) ===");
    let ep = ElasticParams::default();
    let b_a = Burgers::B111_PPP;
    let b_b = Burgers::B111_PPM; // second distinct species
    let span_l = 120.0;
    let jog_h = 35.0;
    let n1 = SlipPlane::canonical([1, -1, 0]).unit_normal().unwrap();
    let b_hat = b_a.to_cartesian().normalized().unwrap();
    // Chain axis perpendicular to primary glide motion (`u1 = (1,-1,0)/sqrt(2)`)
    let chain_axis = n1;

    // Reference Frank-Read activation stress of a span L=120b source:
    let tau_fr_est = (ep.mu / (2.0 * std::f64::consts::PI * (1.0 - 0.5 * ep.nu) * span_l))
        * (span_l / ep.a).ln();
    println!(
        "Reference source span L = {:.0}b, jog_h = {:.0}b, analytical tau_FR(L) = {:.5} mu",
        span_l, jog_h, tau_fr_est
    );

    for &d_slot in &[40.0, 60.0, 90.0, 120.0, 180.0, 240.0, 360.0] {
        // Compare 5-slot word "11111" vs "01010" (presence/absence or A/B species) at center slot k=2
        let mut net_all_a = build_superjogged_source(Vec3::ZERO, b_a, span_l, jog_h, 0);
        let mut net_alt = build_superjogged_source(Vec3::ZERO, b_a, span_l, jog_h, 0);

        for m in [-2i32, -1, 1, 2] {
            let offset = chain_axis * (m as f64 * d_slot);
            let s_a = build_superjogged_source(offset, b_a, span_l, jog_h, 0);
            for seg in s_a.segments() {
                let u = net_all_a.alloc_node(s_a.node(seg.u).pos);
                let v = net_all_a.alloc_node(s_a.node(seg.v).pos);
                net_all_a.connect(u, v, seg.b, seg.plane);
            }
            let b_choice = if m.abs() == 1 { b_b } else { b_a };
            let s_alt = build_superjogged_source(offset, b_choice, span_l, jog_h, 0);
            for seg in s_alt.segments() {
                let u = net_alt.alloc_node(s_alt.node(seg.u).pos);
                let v = net_alt.alloc_node(s_alt.node(seg.v).pos);
                net_alt.connect(u, v, seg.b, seg.plane);
            }
        }
        // Measure resolved shear perturbation at center slot's primary bowing midpoint `(0, +m2*h/2)`
        let probe_pt = n1
            .cross(b_hat)
            .normalized()
            .unwrap_or(Vec3::ZERO)
            * 0.0;
        let sig_single = build_superjogged_source(Vec3::ZERO, b_a, span_l, jog_h, 0)
            .internal_stress_at(probe_pt, &ep);
        let sig_aaaa = net_all_a.internal_stress_at(probe_pt, &ep) - sig_single;
        let sig_baba = net_alt.internal_stress_at(probe_pt, &ep) - sig_single;

        let tau_aaaa = sig_aaaa.mul_vec(b_hat).dot(n1);
        let tau_baba = sig_baba.mul_vec(b_hat).dot(n1);
        let spread = (tau_aaaa - tau_baba).abs();
        println!(
            "d_slot = {:5.1}b (d/L = {:.2}) -> neighbor tau_shift(AAAA) = {:+.5} mu ({:5.1}% of tau_FR), word-dependent spread |AAAA - BABA| = {:.5} mu ({:5.1}% of tau_FR)",
            d_slot,
            d_slot / span_l,
            tau_aaaa,
            100.0 * tau_aaaa.abs() / tau_fr_est,
            spread,
            100.0 * spread / tau_fr_est
        );
    }
}
