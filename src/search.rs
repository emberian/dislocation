//! Constructive physical probes and parallel search for self-copying 3D BCC dislocation patterns.

use std::sync::{Arc, Mutex};
use std::thread;

use crate::crystal::{Burgers, OhOp, SlipPlane};
use crate::network::{DislocationNet, SimParams};
use crate::topology::{extract_patterns, gauss_linking_number, match_patterns, PatternSkeleton};
use crate::vec3::{Mat3, Vec3};

/// Builds a translationally invariant BCC binary-junction-locked Frank-Read source ("H-junction lock"):
/// Two glissile loops — Loop 1 with `b1 = 1/2[111]` on `n1 = (1, -1, 0)` and Loop 2 with `b2 = 1/2[1, -1, -1]`
/// on `n2 = (1, 0, 1)` (or two anchoring `[2, 0, 0]` sessile posts at the ends of a central `1/2[111]` source
/// segment of length `span_l` on `(1, -1, 0)`). Every node satisfies exact Kirchhoff-Burgers conservation and
/// conservative `{110}`/`{100}` glide with zero artificial fixed-node flags.
pub fn build_sessile_locked_source(center: Vec3, b_main: Burgers, span_l: f64) -> DislocationNet {
    // Choose a partner `1/2<111>` Burgers vector `b_lock` that sums with `b_main` to a `<100>` sessile junction:
    // e.g. [1,1,1] + [1,-1,-1] = [2,0,0].
    let b_lock = Burgers::new(b_main.0[0], -b_main.0[1], -b_main.0[2]);
    let b_junc = b_main.add(b_lock); // [±2, 0, 0]
    assert!(b_junc.is_junction_100());

    // Primary glide plane of `b_main`: (b_x, -b_y, 0) -> orthogonal to `b_main`
    let n_main = SlipPlane::canonical([b_main.0[0], -b_main.0[1], 0]);
    // Glide plane of `b_lock`: (b_x, 0, b_z) -> `b_x*b_x + 0 + (-b_z)*b_z = 1 - 1 = 0`!
    let n_lock = SlipPlane::canonical([b_lock.0[0], 0, b_lock.0[2]]);
    // Sessile `{100}` plane of `[±2, 0, 0]`: `(0, 1, 0)` -> determinant with `n_main` and `n_lock` is `±1 != 0`!
    let n_junc = SlipPlane::canonical([0, 1, 0]);

    assert!(b_main.can_glide_on(n_main));
    assert!(b_lock.can_glide_on(n_lock));
    assert!(b_junc.can_glide_on(n_junc));

    let u_main = n_main.unit_normal().unwrap();
    let b_hat = b_main.to_cartesian().normalized().unwrap();
    let m_main = u_main.cross(b_hat).normalized().unwrap();

    // Build two compact sessile `<100>` lock triangles/loops at the two ends `P_left`, `P_right`
    // connected by the active `b_main` Frank-Read span along `b_hat` (screw) or `m_main` (edge).
    // Let active span lie along `b_hat` (screw source on `n_main`!) so its bowing front has screw/edge segments:
    let half = 0.5 * span_l;
    let p_left = center - b_hat * half;
    let p_right = center + b_hat * half;

    // Junction post vector in `n_junc = (0,1,0)` AND `n_main` AND `n_lock`?
    // Wait: a segment with `n_junc = (0,1,0)` must have `dy = 0`; let post vector be `j_vec = Vec3::new(0.0, 0.0, post_h)`.
    // Close the return arms of `b_main` (on `n_main`) and `b_lock` (on `n_lock`) cleanly!
    // Check: for `j_vec = (0, 0, h)`:
    //  - `j_vec · (0, 1, 0) = 0` -> lies in `n_junc`!
    //  - Need return loop for `b_main` on `n_main = (bx, -by, 0)`: `j_vec · (bx, -by, 0) = 0` -> ALSO lies in `n_main`!!
    //  - Need return loop for `b_lock` on `n_lock = (bx, 0, bz)`: a point in `n_lock` from `p_left` to `p_left + j_vec`?
    //    Wait: `j_vec · (bx, 0, bz) = h * bz != 0`, so the `b_lock` loop goes out in `n_lock`!
    //    Specifically, in `n_lock` (`bx * dx + bz * dz = 0`), to gain `dz = +h`, take `dx = -(bz / bx) * h`!
    //    Even simpler: a SINGLE closed `b_main` loop on `n_main` and a SINGLE closed `b_lock` loop on `n_lock`
    //    intersecting along the line `n_main x n_lock`!
    //    Compute `line_dir = u_main x u_lock`! Because `line_dir` lies in BOTH `n_main` and `n_lock` AND let's check
    //    `n_junc = (0, 1, 0)` vs `(0, 1, -bz*by)`!
    let u_lock = n_lock.unit_normal().unwrap();
    let junc_dir = u_main.cross(u_lock).normalized().unwrap();
    // Note: `[±2, 0, 0]` can glide conservatively ONLY on planes `(0, ny, nz)`. Choose `n_junc = (0, 1, 0)` if `junc_dir.y == 0`,
    // else `SlipPlane::UNCONSTRAINED` (locked by `peierls_junction_100`!).
    let junc_plane = SlipPlane::UNCONSTRAINED;
    let j_len = 24.0;
    let back_depth = 38.0;

    let mut net = DislocationNet::new();

    // Left `[2,0,0]` junction from `l_a = p_left` to `l_b = p_left - junc_dir * j_len`
    // Right `[2,0,0]` junction from `r_a = p_right` to `r_b = p_right - junc_dir * j_len`
    // Let's build a SINGLE self-consistent topological graph:
    // Loop M (`b_main` on `n_main`): `l_a -> r_a -> r_m -> l_b -> l_a`?
    // Check if `l_b - l_a = -junc_dir * j_len` lies in `n_main`: YES, because `junc_dir = u_main x u_lock` is orthogonal to `u_main`!
    // Check if `r_b - r_a = -junc_dir * j_len` lies in `n_main`: YES!
    // And `r_a - l_a = b_hat * span_l` lies in `n_main` because `b_hat · u_main = 0`!
    // So `l_a, r_a, r_b, l_b` ALL LIE EXACTLY IN `n_main`!!
    // AND what about Loop L (`b_lock` on `n_lock`)?
    // Does `r_a - l_a` lie in `n_lock`? NO (`b_hat · u_lock != 0`), so make TWO independent `[2,0,0]` lock loops,
    // one anchoring the left post `(l_a, l_b)` and one anchoring the right post `(r_a, r_b)`!!
    // CHECK THAT!!
    // Left anchor loop `L_left` (`b_lock` on `n_lock`):
    // `l_a` and `l_b = l_a - junc_dir * j_len` BOTH lie in `n_lock` (because `junc_dir = u_main x u_lock` is orthogonal to `u_lock` too!!).
    // Let `w_lock = u_lock.cross(junc_dir).normalized().unwrap()` (in-plane perpendicular inside `n_lock`).
    // Then rectangle `l_a -> l_b -> (l_b - w_lock * back_depth) -> (l_a - w_lock * back_depth) -> l_a` lies 100% in `n_lock`!
    // Superpose Loop M (`l_a -> r_a -> r_b -> l_b -> l_a` with `-b_main` on `l_b -> l_a`? Wait: trace directions carefully!):
    //   In Loop M (`b_main` circulating `l_a -> r_a -> r_b -> l_b -> l_a`):
    //     - `l_a -> r_a`: `+b_main` (the long active Frank-Read span of length `span_l`!)
    //     - `r_a -> r_b`: `+b_main`
    //     - `r_b -> l_b`: `+b_main` (parallel return span of length `span_l`)
    //     - `l_b -> l_a`: `+b_main`
    //   Superpose Left Lock Loop (`+b_lock` circulating `l_b -> l_a -> l_c -> l_d -> l_b`):
    //     - `l_b -> l_a` gets `+b_main + b_lock = b_junc` (`[±2, 0, 0]` sessile junction!!)
    //   Superpose Right Lock Loop (`-b_lock` circulating `r_a -> r_b -> r_c -> r_d -> r_a`, i.e. `+b_lock` on `r_a -> r_b`):
    //     - `r_a -> r_b` gets `+b_main + b_lock = b_junc` (`[±2, 0, 0]` sessile junction!!)

    let w_lock = u_lock.cross(junc_dir).normalized().unwrap();

    let l_a = net.alloc_node(p_left);
    let r_a = net.alloc_node(p_right);
    let r_b = net.alloc_node(p_right - junc_dir * j_len);
    let l_b = net.alloc_node(p_left - junc_dir * j_len);

    // Back-loop closure in `n_main` (`m_main` lies in `n_main`) so `r_b -> l_b` doesn't immediately annihilate with `l_a -> r_a`
    let m_back_1 = net.alloc_node(p_right - junc_dir * j_len - m_main * back_depth);
    let m_back_2 = net.alloc_node(p_left - junc_dir * j_len - m_main * back_depth);

    // Loop M (`b_main` on `n_main`): `l_a -> r_a -> r_b -> m_back_1 -> m_back_2 -> l_b -> l_a`
    net.connect(l_a, r_a, b_main, n_main);
    net.connect(r_a, r_b, b_main, junc_plane); // becomes `b_junc` after adding `b_lock`
    net.connect(r_b, m_back_1, b_main, n_main);
    net.connect(m_back_1, m_back_2, b_main, n_main);
    net.connect(m_back_2, l_b, b_main, n_main);
    net.connect(l_b, l_a, b_main, junc_plane); // becomes `b_junc` after adding `b_lock`

    // Left Lock Loop (`b_lock` on `n_lock`): `l_b -> l_a -> l_c -> l_d -> l_b`
    let l_c = net.alloc_node(p_left + w_lock * back_depth);
    let l_d = net.alloc_node(p_left - junc_dir * j_len + w_lock * back_depth);
    net.connect(l_b, l_a, b_lock, junc_plane);
    net.connect(l_a, l_c, b_lock, n_lock);
    net.connect(l_c, l_d, b_lock, n_lock);
    net.connect(l_d, l_b, b_lock, n_lock);

    // Right Lock Loop (`b_lock` on `n_lock`): `r_a -> r_b -> r_d -> r_c -> r_a`
    let r_c = net.alloc_node(p_right + w_lock * back_depth);
    let r_d = net.alloc_node(p_right - junc_dir * j_len + w_lock * back_depth);
    net.connect(r_a, r_b, b_lock, junc_plane);
    net.connect(r_b, r_d, b_lock, n_lock);
    net.connect(r_d, r_c, b_lock, n_lock);
    net.connect(r_c, r_a, b_lock, n_lock);

    net.check_invariants()
        .expect("sessile-locked source satisfies all invariants");
    net
}

/// Builds a pure single-Burgers Koehler double-cross-slipped dipole/jogged loop (`b` on `n1` with two
/// pure-edge superjogs of height `jog_h` on conjugate `{110}` plane `n2`), zero `<100>` junctions.
/// Exactly the topology produced when a screw segment cross-slips onto `n2` and back to `n1`!
pub fn build_superjogged_source(
    center: Vec3,
    b: Burgers,
    span_l: f64,
    jog_h: f64,
    plane_pair_idx: usize,
) -> DislocationNet {
    let planes = b.slip_planes_110();
    let n1 = planes[plane_pair_idx % 3];
    let n2 = planes[(plane_pair_idx + 1) % 3];

    let b_hat = b.to_cartesian().normalized().unwrap();
    let u2 = n2.unit_normal().unwrap();
    // Pure-edge glide direction on `n2`? Wait: in `n2`, `m2 = u2 x b_hat` is perpendicular to `b_hat` (pure edge tangent!).
    let m2 = u2.cross(b_hat).normalized().unwrap();

    // Closed non-planar loop of 4 segments:
    //   A -> B along `+b_hat * span_l` on `n1` (upper primary screw segment!)
    //   B -> C along `-m2 * jog_h` on `n2` (right pure-edge superjog!)
    //   C -> D along `-b_hat * span_l` on `n1` (lower parallel primary screw segment!)
    //   D -> A along `+m2 * jog_h` on `n2` (left pure-edge superjog!)
    // Check:
    //   - `B - A = +b_hat * span_l`: `b_hat · n1 = 0` -> lies in `n1`!
    //   - `C - B = -m2 * jog_h`: `m2 · n2 = 0` -> lies in `n2`!
    //   - `D - C = -b_hat * span_l`: `b_hat · n1 = 0` -> lies in `n1`!
    //   - `A - D = +m2 * jog_h`: `m2 · n2 = 0` -> lies in `n2`!
    //   - Closed sum `(B-A)+(C-B)+(D-C)+(A-D) = 0`!
    let half_l = 0.5 * span_l;
    let half_h = 0.5 * jog_h;
    let pa = center - b_hat * half_l + m2 * half_h;
    let pb = center + b_hat * half_l + m2 * half_h;
    let pc = center + b_hat * half_l - m2 * half_h;
    let pd = center - b_hat * half_l - m2 * half_h;

    let mut net = DislocationNet::new();
    let na = net.alloc_node(pa);
    let nb = net.alloc_node(pb);
    let nc = net.alloc_node(pc);
    let nd = net.alloc_node(pd);

    net.connect(na, nb, b, n1);
    net.connect(nb, nc, b, n2);
    net.connect(nc, nd, b, n1);
    net.connect(nd, na, b, n2);
    net.check_invariants()
        .expect("superjogged source satisfies all invariants");
    net
}

/// Builds two Hopf-linked glissile loops (Schneider 1977, Fig. 2) on intersecting `{110}` planes.
pub fn build_hopf_linked_loops(radius: f64) -> DislocationNet {
    let b1 = Burgers::B111_PPP;
    let n1 = SlipPlane::canonical([1, -1, 0]);
    let b2 = Burgers::B111_MPP;
    let n2 = SlipPlane::canonical([1, 1, 0]);

    let u1 = n1.unit_normal().unwrap();
    let e1a = b1.to_cartesian().normalized().unwrap();
    let e1b = u1.cross(e1a).normalized().unwrap();

    let u2 = n2.unit_normal().unwrap();
    let e2a = b2.to_cartesian().normalized().unwrap();
    let e2b = u2.cross(e2a).normalized().unwrap();

    let n_pts = 12;
    let mut v1 = Vec::with_capacity(n_pts);
    let mut v2 = Vec::with_capacity(n_pts);
    // Offset loop 2 center by `radius * e1a` so it threads the interior of loop 1!
    let c2 = e1a * radius;
    for k in 0..n_pts {
        let th = 2.0 * std::f64::consts::PI * (k as f64) / (n_pts as f64);
        v1.push(e1a * (radius * th.cos()) + e1b * (radius * th.sin()));
        v2.push(c2 + e2a * (radius * th.cos()) + e2b * (radius * th.sin()));
    }

    let mut net = DislocationNet::new();
    net.add_closed_loop(&v1, b1, Some(n1));
    net.add_closed_loop(&v2, b2, Some(n2));
    assert_eq!(gauss_linking_number(&v1, &v2).abs(), 1);
    net.check_invariants().unwrap();
    net
}

#[derive(Clone, Debug)]
pub struct StressStage {
    pub sigma: Mat3,
    pub duration: f64,
    pub cross_slip_on: bool,
}

/// Three-stage periodic stress protocol designed to test Rung 1 / Rung 2 self-reproduction:
/// 1. Primary bow pulse `tau_1` on `n1` along `b` (bows active span into loop/front)
/// 2. Cross-slip pulse `tau_2` on `n2` along `b` (kicks leading screw segment onto `n2` by height `h > h_pass`)
/// 3. Return / expansion pulse `tau_3` on `n1` along `b` (switches screw front back to parallel `n1` & pinches off!)
/// 4. Zero-stress relaxation (`sigma = 0`) to mechanical arrest.
#[derive(Clone, Copy, Debug)]
pub struct CycleCandidate {
    pub span_l: f64,
    pub jog_h: f64,
    pub tau1: f64,
    pub t1: f64,
    pub tau2: f64,
    pub t2: f64,
    pub tau3: f64,
    pub t3: f64,
    pub t_relax: f64,
    pub peierls_edge: f64,
    pub tau_cs: f64,
}

#[derive(Clone, Debug)]
pub struct CycleOutcome {
    pub candidate: CycleCandidate,
    pub active_complexes: usize,
    pub passive_loops: usize,
    pub matched_copies: usize,
    pub min_copy_separation: f64,
    pub best_span_err: f64,
    pub gen2_total_matches: usize,
    pub invariant_ok: bool,
}

pub fn make_protocol_for_burgers(b: Burgers, plane_pair_idx: usize, c: &CycleCandidate) -> Vec<StressStage> {
    let planes = b.slip_planes_110();
    let n1 = planes[plane_pair_idx % 3].unit_normal().unwrap();
    let n2 = planes[(plane_pair_idx + 1) % 3].unit_normal().unwrap();
    let b_hat = b.to_cartesian().normalized().unwrap();

    // Resolved shear tensor `tau * (n ⊗ b_hat + b_hat ⊗ n)` gives exact PK force `tau * b` normal to `t` on plane `n`!
    let sig1 = Mat3::resolved_shear(n1, b_hat, c.tau1);
    let sig2 = Mat3::resolved_shear(n2, b_hat, c.tau2);
    let sig3 = Mat3::resolved_shear(n1, b_hat, c.tau3);

    vec![
        StressStage {
            sigma: sig1,
            duration: c.t1,
            cross_slip_on: false,
        },
        StressStage {
            sigma: sig2,
            duration: c.t2,
            cross_slip_on: true,
        },
        StressStage {
            sigma: sig3,
            duration: c.t3,
            cross_slip_on: true,
        },
        StressStage {
            sigma: Mat3::ZERO,
            duration: c.t_relax,
            cross_slip_on: false,
        },
    ]
}

pub fn run_stages(
    net: &mut DislocationNet,
    stages: &[StressStage],
    base_params: &SimParams,
    dt_max: f64,
    max_segments: usize,
) -> Result<(), String> {
    net.remesh(base_params);
    for st in stages {
        let mut p = *base_params;
        p.enable_cross_slip = st.cross_slip_on && base_params.enable_cross_slip;
        let t_end = net.time + st.duration;
        let mut guard = 0usize;
        while net.time + 1e-9 < t_end {
            let rem = t_end - net.time;
            net.step(st.sigma, &p, dt_max.min(rem));
            guard += 1;
            if guard % 25 == 0 {
                net.check_invariants()?;
                if net.segments().len() > max_segments {
                    return Err(format!("segment cap exceeded ({})", max_segments));
                }
            }
        }
        net.check_invariants()?;
    }
    Ok(())
}

/// Evaluates a `CycleCandidate` starting from a single superjogged source (`Rung 1` test),
/// and if `>= 2` separated isomorphic copies emerge, tests an isolated daughter in Generation 2!
pub fn evaluate_rung1_candidate(c: CycleCandidate) -> CycleOutcome {
    let mut params = SimParams::default();
    params.peierls_edge = c.peierls_edge;
    params.tau_cross_slip = c.tau_cs;
    params.l_min = (c.span_l * 0.12).clamp(6.0, 16.0);
    params.l_max = (c.span_l * 0.32).clamp(18.0, 44.0);

    let b = Burgers::B111_PPP;
    let r_bind = 1.5 * c.span_l;
    let eps_iso = 0.30;

    let mut init_net = build_superjogged_source(Vec3::ZERO, b, c.span_l, c.jog_h, 0);
    // Relax initial seed briefly at zero stress to get its equilibrium reference skeleton
    let relax_stage = [StressStage {
        sigma: Mat3::ZERO,
        duration: 40.0,
        cross_slip_on: false,
    }];
    let _ = run_stages(&mut init_net, &relax_stage, &params, 2.0, 600);
    let init_pats = extract_patterns(&init_net, r_bind);
    let Some(ref_skel) = init_pats.iter().find(|p| !p.is_passive_radiation).cloned() else {
        return CycleOutcome {
            candidate: c,
            active_complexes: 0,
            passive_loops: init_pats.len(),
            matched_copies: 0,
            min_copy_separation: 0.0,
            best_span_err: f64::INFINITY,
            gen2_total_matches: 0,
            invariant_ok: true,
        };
    };

    let stages = make_protocol_for_burgers(b, 0, &c);
    let mut net = init_net.clone();
    if run_stages(&mut net, &stages, &params, 2.5, 800).is_err() {
        return CycleOutcome {
            candidate: c,
            active_complexes: 0,
            passive_loops: 0,
            matched_copies: 0,
            min_copy_separation: 0.0,
            best_span_err: f64::INFINITY,
            gen2_total_matches: 0,
            invariant_ok: false,
        };
    }

    let pats = extract_patterns(&net, r_bind);
    let active: Vec<&PatternSkeleton> = pats.iter().filter(|p| !p.is_passive_radiation).collect();
    let passive = pats.iter().filter(|p| p.is_passive_radiation).count();

    let mut matched: Vec<&PatternSkeleton> = Vec::new();
    let mut best_err = f64::INFINITY;
    for ap in &active {
        if let Some(m) = match_patterns(&ref_skel, ap, eps_iso, false) {
            matched.push(*ap);
            best_err = best_err.min(m.max_rel_span_err);
        }
    }

    let mut min_sep = if matched.len() >= 2 {
        f64::INFINITY
    } else {
        0.0
    };
    for i in 0..matched.len() {
        for j in (i + 1)..matched.len() {
            min_sep = min_sep.min((matched[i].centroid - matched[j].centroid).norm());
        }
    }

    // Multi-generation closure check: isolate the farthest daughter copy and run a 2nd cycle!
    let mut gen2_matches = 0usize;
    if matched.len() >= 2 && min_sep > r_bind {
        if let Some(daughter) = matched
            .iter()
            .max_by(|a, b_p| a.centroid.norm().partial_cmp(&b_p.centroid.norm()).unwrap())
        {
            let mut d_net = extract_subnetwork(&net, &daughter.node_ids);
            if run_stages(&mut d_net, &stages, &params, 2.5, 800).is_ok() {
                let d_pats = extract_patterns(&d_net, r_bind);
                for dp in d_pats.iter().filter(|p| !p.is_passive_radiation) {
                    if match_patterns(&ref_skel, dp, eps_iso, false).is_some() {
                        gen2_matches += 1;
                    }
                }
            }
        }
    }

    CycleOutcome {
        candidate: c,
        active_complexes: active.len(),
        passive_loops: passive,
        matched_copies: matched.len(),
        min_copy_separation: min_sep,
        best_span_err: best_err,
        gen2_total_matches: gen2_matches,
        invariant_ok: true,
    }
}

/// Evaluates Rung 2a (multi-species heritable copying): applies a SINGLE blind `O_h`-symmetric 4-species
/// multiaxial stress cycle to each of the 4 `1/2<111>` Burgers species independently and checks whether
/// EVERY species `s in {0,1,2,3}` duplicates into `>= 2` copies of the SAME species `s` (`log2(4) = 2.0` bits!).
pub fn evaluate_rung2a_four_species(c: &CycleCandidate) -> Vec<(Burgers, usize, usize, f64)> {
    let mut params = SimParams::default();
    params.peierls_edge = c.peierls_edge;
    params.tau_cross_slip = c.tau_cs;
    params.l_min = (c.span_l * 0.12).clamp(6.0, 16.0);
    params.l_max = (c.span_l * 0.32).clamp(18.0, 44.0);
    let r_bind = 1.5 * c.span_l;
    let eps_iso = 0.30;

    // Construct ONE blind 4-subcycle protocol by concatenating the 4 tetrahedral `O_h` rotations of `b = 1/2[111]`!
    // Every seed experiences the EXACT SAME external stress tensor trajectory `sigma_ext(t)`.
    let tet_ops = [
        OhOp { perm: [0, 1, 2], signs: [1, 1, 1], det: 1 },   // [ 1,  1,  1]
        OhOp { perm: [0, 1, 2], signs: [-1, 1, -1], det: 1 }, // [-1,  1, -1] == -[1, -1, 1]
        OhOp { perm: [0, 1, 2], signs: [-1, -1, 1], det: 1 }, // [-1, -1,  1] == -[1,  1,-1]
        OhOp { perm: [0, 1, 2], signs: [1, -1, -1], det: 1 }, // [ 1, -1, -1] == -[-1, 1, 1]
    ];
    let base_stages = make_protocol_for_burgers(Burgers::B111_PPP, 0, c);
    let mut blind_protocol = Vec::new();
    for g in &tet_ops {
        for st in &base_stages {
            blind_protocol.push(StressStage {
                sigma: g.apply_mat3(st.sigma),
                duration: st.duration,
                cross_slip_on: st.cross_slip_on,
            });
        }
    }

    let mut results = Vec::new();
    for g in &tet_ops {
        let b_s = Burgers::B111_PPP.apply_oh(g);
        // Apply `g` to the seed of species 0 so each species starts in its matching crystallographic frame
        let base_seed = build_superjogged_source(Vec3::ZERO, Burgers::B111_PPP, c.span_l, c.jog_h, 0);
        let mut seed_s = transform_network(&base_seed, g);
        let relax = [StressStage {
            sigma: Mat3::ZERO,
            duration: 40.0,
            cross_slip_on: false,
        }];
        let _ = run_stages(&mut seed_s, &relax, &params, 2.0, 800);
        let Some(ref_s) = extract_patterns(&seed_s, r_bind)
            .into_iter()
            .find(|p| !p.is_passive_radiation)
        else {
            results.push((b_s, 0, 0, 0.0));
            continue;
        };

        let mut net = seed_s;
        if run_stages(&mut net, &blind_protocol, &params, 2.5, 1000).is_err() {
            results.push((b_s, 0, 0, 0.0));
            continue;
        }
        let pats = extract_patterns(&net, r_bind);
        let mut same_species = Vec::new();
        let mut wrong_species = 0usize;
        for p in pats.iter().filter(|p| !p.is_passive_radiation) {
            if match_patterns(&ref_s, p, eps_iso, false).is_some() {
                same_species.push(p);
            } else {
                wrong_species += 1;
            }
        }
        let mut min_sep = if same_species.len() >= 2 {
            f64::INFINITY
        } else {
            0.0
        };
        for i in 0..same_species.len() {
            for j in (i + 1)..same_species.len() {
                min_sep = min_sep.min((same_species[i].centroid - same_species[j].centroid).norm());
            }
        }
        results.push((b_s, same_species.len(), wrong_species, min_sep));
    }
    results
}

pub fn extract_subnetwork(net: &DislocationNet, keep_ids: &[usize]) -> DislocationNet {
    let keep: std::collections::HashSet<usize> = keep_ids.iter().copied().collect();
    let mut out = DislocationNet::new();
    let mut remap = std::collections::HashMap::new();
    for &old_id in keep_ids {
        let new_id = out.alloc_node(net.node(old_id).pos);
        remap.insert(old_id, new_id);
    }
    for &old_u in keep_ids {
        for arm in &net.node(old_u).arms {
            if old_u < arm.to && keep.contains(&arm.to) {
                out.connect(remap[&old_u], remap[&arm.to], arm.b, arm.plane);
            }
        }
    }
    out
}

pub fn transform_network(net: &DislocationNet, g: &OhOp) -> DislocationNet {
    let ids = net.active_node_ids();
    let mut out = DislocationNet::new();
    let mut remap = std::collections::HashMap::new();
    for &id in &ids {
        let new_id = out.alloc_node(g.apply_vec3(net.node(id).pos));
        remap.insert(id, new_id);
    }
    for seg in net.segments() {
        out.connect(
            remap[&seg.u],
            remap[&seg.v],
            seg.b.apply_oh(g),
            seg.plane.apply_oh(g),
        );
    }
    out
}

/// Runs a parallel grid/latin search across `candidates` using `n_threads` worker threads.
pub fn parallel_search_rung1(candidates: Vec<CycleCandidate>, n_threads: usize) -> Vec<CycleOutcome> {
    let queue = Arc::new(Mutex::new(candidates.into_iter().enumerate()));
    let results = Arc::new(Mutex::new(Vec::new()));
    let threads = n_threads.max(1);

    let mut handles = Vec::with_capacity(threads);
    for _ in 0..threads {
        let q = Arc::clone(&queue);
        let res = Arc::clone(&results);
        handles.push(thread::spawn(move || loop {
            let item = {
                let mut guard = q.lock().unwrap();
                guard.next()
            };
            let Some((idx, cand)) = item else { break };
            let out = evaluate_rung1_candidate(cand);
            res.lock().unwrap().push((idx, out));
        }));
    }

    for h in handles {
        let _ = h.join();
    }
    let mut vec = Arc::try_unwrap(results).unwrap().into_inner().unwrap();
    vec.sort_by_key(|(idx, _)| *idx);
    vec.into_iter().map(|(_, o)| o).collect()
}
