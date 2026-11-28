//! Constructive physical probes and parallel search for self-copying 3D BCC dislocation patterns.

use std::sync::{Arc, Mutex};
use std::thread;

use crate::crystal::{Burgers, OhOp, SlipPlane};
use crate::network::{DislocationNet, SimParams};
use crate::topology::{extract_patterns, gauss_linking_number, match_patterns, PatternSkeleton};
use crate::vec3::{Mat3, Vec3};

/// Builds a rank-3 (`det = -1 != 0`) 3-plane crystallographically pinned BCC Frank-Read source ("tetralock"):
/// The active `1/2[111]` span of length `span_l` on `(1, -1, 0)` terminates at triple junctions `l_a`, `r_a`
/// where `(1, -1, 0)` (`b_main = [1,1,1]`), `(1, 0, 1)` (`b_lock = [1,-1,-1]`), and `(0, 1, 0)` (`b_junc = [2,0,0]`)
/// meet with `det([1,-1,0; 1,0,1; 0,1,0]) = -1 != 0`.
/// Consequently `l_a`, `l_b`, `r_a`, `r_b` have exact 0D nullspace (`vel == 0`) by pure conservative glide geometry,
/// while all three assigned planes persist. The mobility law separately applies a
/// configurable transverse Peierls lock on the interior of each `<100>` post.
pub fn build_tetralock_source(center: Vec3, span_l: f64) -> DislocationNet {
    let b_main = Burgers::B111_PPP; // [1, 1, 1]
    let b_lock = Burgers::new(1, -1, -1); // [1, -1, -1]
    let b_junc = b_main.add(b_lock); // [2, 0, 0]
    assert!(b_junc.is_junction_100());

    let n_main = SlipPlane::canonical([1, -1, 0]);
    let n_lock2 = SlipPlane::canonical([1, 0, 1]);
    let n_lock1 = SlipPlane::canonical([1, 1, 0]);
    let n_junc = SlipPlane::canonical([0, 1, 0]);

    let s = span_l / (2.0 * 3.0_f64.sqrt());
    let j_len = 0.55 * span_l;
    let w_anchor = 1.15 * span_l;
    let back_depth = 1.10 * span_l;

    let u_main = n_main.unit_normal().unwrap();
    let b_hat = b_main.to_cartesian().normalized().unwrap();
    let m_main = u_main.cross(b_hat).normalized().unwrap(); // (-1, -1, 2) / sqrt(6)

    let l_a = center + Vec3::new(-s, -s, -s);
    let r_a = center + Vec3::new(s, s, s);
    let l_b = l_a + Vec3::new(0.0, 0.0, -j_len);
    let r_b = r_a + Vec3::new(0.0, 0.0, -j_len);

    let mut net = DislocationNet::new();
    let id_la = net.alloc_node(l_a);
    let id_ra = net.alloc_node(r_a);
    let id_rb = net.alloc_node(r_b);
    let id_lb = net.alloc_node(l_b);
    let id_mb1 = net.alloc_node(r_b - m_main * back_depth);
    let id_mb2 = net.alloc_node(l_b - m_main * back_depth);

    // Main glissile circuit (`b_main` on `n_main`) + `[2,0,0]` posts on `n_junc = (0,1,0)`
    net.connect(id_la, id_ra, b_main, n_main);
    net.connect(id_ra, id_rb, b_junc, n_junc);
    net.connect(id_rb, id_mb1, b_main, n_main);
    net.connect(id_mb1, id_mb2, b_main, n_main);
    net.connect(id_mb2, id_lb, b_main, n_main);
    net.connect(id_lb, id_la, b_junc, n_junc);

    // Left `[1,-1,-1]` anchor circuit closing `id_la -> id_lc -> id_ld -> id_lb`
    let id_lc = net.alloc_node(l_a + Vec3::new(0.0, -w_anchor, 0.0));
    let id_ld = net.alloc_node(l_b + Vec3::new(0.0, -w_anchor, 0.0));
    net.connect(id_la, id_lc, b_lock, n_lock2);
    net.connect(id_lc, id_ld, b_lock, n_lock1);
    net.connect(id_ld, id_lb, b_lock, n_lock2);

    // Right `[1,-1,-1]` anchor circuit closing `id_rb -> id_rd -> id_rc -> id_ra`
    let id_rc = net.alloc_node(r_a + Vec3::new(0.0, w_anchor, 0.0));
    let id_rd = net.alloc_node(r_b + Vec3::new(0.0, w_anchor, 0.0));
    net.connect(id_rb, id_rd, b_lock, n_lock2);
    net.connect(id_rd, id_rc, b_lock, n_lock1);
    net.connect(id_rc, id_ra, b_lock, n_lock2);

    net.check_invariants()
        .expect("tetralock source satisfies all invariants");
    net
}

/// Builds a compact rank-2 `[2,0,0]`-junction-anchored source (`W = 38b, J = 24b`) whose junction line lies along
/// `n_main × n_lock`, illustrating small-anchor line-tension self-unzipping when `R_lock << span_l`.
pub fn build_sessile_locked_source(center: Vec3, b_main: Burgers, span_l: f64) -> DislocationNet {
    let b_lock = Burgers::new(b_main.0[0], -b_main.0[1], -b_main.0[2]);
    let b_junc = b_main.add(b_lock);
    assert!(b_junc.is_junction_100());

    let n_main = SlipPlane::canonical([b_main.0[0], -b_main.0[1], 0]);
    let n_lock = SlipPlane::canonical([b_lock.0[2], 0, -b_lock.0[0]]);
    assert!(b_main.can_glide_on(n_main));
    assert!(b_lock.can_glide_on(n_lock));

    let u_main = n_main.unit_normal().unwrap();
    let u_lock = n_lock.unit_normal().unwrap();
    let b_hat = b_main.to_cartesian().normalized().unwrap();
    let m_main = u_main.cross(b_hat).normalized().unwrap();
    let junc_dir = u_main.cross(u_lock).normalized().unwrap();
    let w_lock = u_lock.cross(junc_dir).normalized().unwrap();

    let half = 0.5 * span_l;
    let p_left = center - b_hat * half;
    let p_right = center + b_hat * half;
    let j_len = 24.0;
    let back_depth = 38.0;
    let junc_plane = SlipPlane::UNCONSTRAINED;

    let mut net = DislocationNet::new();
    let l_a = net.alloc_node(p_left);
    let r_a = net.alloc_node(p_right);
    let r_b = net.alloc_node(p_right - junc_dir * j_len);
    let l_b = net.alloc_node(p_left - junc_dir * j_len);
    let m_back_1 = net.alloc_node(p_right - junc_dir * j_len - m_main * back_depth);
    let m_back_2 = net.alloc_node(p_left - junc_dir * j_len - m_main * back_depth);

    net.connect(l_a, r_a, b_main, n_main);
    net.connect(r_a, r_b, b_junc, junc_plane);
    net.connect(r_b, m_back_1, b_main, n_main);
    net.connect(m_back_1, m_back_2, b_main, n_main);
    net.connect(m_back_2, l_b, b_main, n_main);
    net.connect(l_b, l_a, b_junc, junc_plane);

    let l_c = net.alloc_node(p_left + w_lock * back_depth);
    let l_d = net.alloc_node(p_left - junc_dir * j_len + w_lock * back_depth);
    net.connect(l_a, l_c, b_lock, n_lock);
    net.connect(l_c, l_d, b_lock, n_lock);
    net.connect(l_d, l_b, b_lock, n_lock);

    let r_c = net.alloc_node(p_right + w_lock * back_depth);
    let r_d = net.alloc_node(p_right - junc_dir * j_len + w_lock * back_depth);
    net.connect(r_b, r_d, b_lock, n_lock);
    net.connect(r_d, r_c, b_lock, n_lock);
    net.connect(r_c, r_a, b_lock, n_lock);

    net.check_invariants()
        .expect("sessile-locked source satisfies all invariants");
    net
}

/// Builds a symmetric single-Burgers Koehler double-cross-slipped dipole (`b` on `n1` with two
/// pure-edge superjogs of height `jog_h` on conjugate `{110}` plane `n2`), zero `<100>` junctions.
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
    let m2 = u2.cross(b_hat).normalized().unwrap();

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

/// Proper cubic rotation mapping `Burgers::B111_PPP` (`[1,1,1]`) onto any signed `1/2<111>` Burgers vector `b`.
pub fn proper_oh_for_burgers(b: Burgers) -> OhOp {
    assert!(b.is_glissile_111());
    for g in OhOp::all_48() {
        if g.det == 1 && Burgers::B111_PPP.apply_oh(&g) == b {
            return g;
        }
    }
    unreachable!("every 1/2<111> Burgers vector is a proper O_h image of 1/2[111]");
}

/// Builds an asymmetric 5-vertex single-Burgers terrace source (`b · A = 0`, zero prismatic volume):
/// - One elevated pure-screw span `B -> C` of length `span_l` on primary sheet `n1` at height `jog_h` along `m_p`
/// - Two opposite pure-edge bridges `A -> B` and `C -> D` on conjugate `{110}` plane `n2`
/// - Two oblique mixed-character return facets `D -> E -> A` (`>= 45°` from screw, ineligible for cross-slip)
///   on the lower `n1` sheet, breaking top/bottom symmetry of the rectangular dipole.
pub fn build_asymmetric_terrace_source(
    center: Vec3,
    b: Burgers,
    span_l: f64,
    jog_h: f64,
) -> DislocationNet {
    let b0 = Burgers::B111_PPP;
    let n_plane = SlipPlane::canonical([1, -1, 0]);
    let p_plane = SlipPlane::canonical([1, 0, -1]);
    let s = b0.to_cartesian().normalized().unwrap();
    let n = n_plane.unit_normal().unwrap();
    let p = p_plane.unit_normal().unwrap();
    let m_n = n.cross(s).normalized().unwrap();
    let m_p = p.cross(s).normalized().unwrap();

    let half_l = 0.5 * span_l;
    let ret_skew = 0.10 * span_l;
    let ret_depth = 0.60 * span_l;

    let va = -s * half_l;
    let vb = -s * half_l + m_p * jog_h;
    let vc = s * half_l + m_p * jog_h;
    let vd = s * half_l;
    let ve = s * ret_skew - m_n * ret_depth;

    let mut base = DislocationNet::new();
    let na = base.alloc_node(va);
    let nb = base.alloc_node(vb);
    let nc = base.alloc_node(vc);
    let nd = base.alloc_node(vd);
    let ne = base.alloc_node(ve);

    base.connect(na, nb, b0, p_plane);
    base.connect(nb, nc, b0, n_plane);
    base.connect(nc, nd, b0, p_plane);
    base.connect(nd, ne, b0, n_plane);
    base.connect(ne, na, b0, n_plane);

    let out = if b == b0 {
        base
    } else {
        let g = proper_oh_for_burgers(b);
        transform_network(&base, &g)
    };
    let mut shifted = out;
    for id in shifted.active_node_ids() {
        shifted.node_mut(id).pos += center;
    }
    shifted
        .check_invariants()
        .expect("asymmetric terrace source satisfies all invariants");
    shifted
}

/// Builds a minimal two-species `[2,0,0]`-junction-bonded source (`b_A = 1/2[111]` on `(1,-1,0)` and
/// `b_B = 1/2[1,-1,-1]` on `(1,0,1)`) sharing one sessile `[2,0,0]` spine `U -> V` along `e = (1,1,-1)/sqrt(3)`
/// with outward-splayed return arms balancing the `[2,0,0]` line tension at `U` and `V`.
pub fn build_dual_species_junction_source(
    center: Vec3,
    half_junc: f64,
    arm_ext: f64,
    arm_w: f64,
) -> DislocationNet {
    let b_a = Burgers::B111_PPP;
    let n_a = SlipPlane::canonical([1, -1, 0]);
    let b_b = Burgers::new(1, -1, -1);
    let n_b = SlipPlane::canonical([1, 0, 1]);
    let b_j = b_a.add(b_b); // [2, 0, 0]

    let e = Vec3::new(1.0, 1.0, -1.0) / 3.0_f64.sqrt();
    let u_a = n_a.unit_normal().unwrap();
    let u_b = n_b.unit_normal().unwrap();
    let m_a = u_a.cross(e).normalized().unwrap();
    let m_b = u_b.cross(e).normalized().unwrap();

    let pu = center - e * half_junc;
    let pv = center + e * half_junc;

    let mut net = DislocationNet::new();
    let id_u = net.alloc_node(pu);
    let id_v = net.alloc_node(pv);
    net.connect(id_u, id_v, b_j, SlipPlane::UNCONSTRAINED);

    let a1 = net.alloc_node(center + e * arm_ext + m_a * arm_w);
    let a2 = net.alloc_node(center - e * arm_ext + m_a * arm_w);
    net.connect(id_v, a1, b_a, n_a);
    net.connect(a1, a2, b_a, n_a);
    net.connect(a2, id_u, b_a, n_a);

    let b1 = net.alloc_node(center + e * arm_ext + m_b * arm_w);
    let b2 = net.alloc_node(center - e * arm_ext + m_b * arm_w);
    net.connect(id_v, b1, b_b, n_b);
    net.connect(b1, b2, b_b, n_b);
    net.connect(b2, id_u, b_b, n_b);

    net.check_invariants()
        .expect("dual-species junction source satisfies all invariants");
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeedKind {
    SuperjoggedDipole,
    AsymmetricTerrace,
    AsymmetricTerraceExcursion,
    DualSpeciesJunction,
}

#[derive(Clone, Debug)]
pub struct StressStage {
    pub sigma: Mat3,
    pub duration: f64,
    pub cross_slip_on: bool,
}

/// Time-periodic stress-only candidate protocol (`cross_slip_on = true` throughout all cycle stages:
/// zero mid-cycle material flag switches).
#[derive(Clone, Copy, Debug)]
pub struct CycleCandidate {
    pub kind: SeedKind,
    pub span_l: f64,
    pub jog_h: f64,
    pub tau1: f64,
    pub tau_hold: f64,
    pub t1: f64,
    pub tau2: f64,
    pub t2: f64,
    pub tau3: f64,
    pub t3: f64,
    pub tau_contract: f64,
    pub t_contract: f64,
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
    /// Number of matched copies when the farthest daughter is evolved in isolation from `T` to `2T`.
    pub gen2_isolated_matches: usize,
    /// Number of matched copies when the ENTIRE unedited crystal `G(T)` is evolved from `T` to `2T`
    /// (testing mutual elastic interference and the `2a, a+d, d+a, 2d` translational coincidence).
    pub gen2_full_crystal_matches: usize,
    pub invariant_ok: bool,
}

pub fn build_seed_for_candidate(c: &CycleCandidate, b: Burgers) -> DislocationNet {
    match c.kind {
        SeedKind::SuperjoggedDipole => build_superjogged_source(Vec3::ZERO, b, c.span_l, c.jog_h, 0),
        SeedKind::AsymmetricTerrace | SeedKind::AsymmetricTerraceExcursion => {
            build_asymmetric_terrace_source(Vec3::ZERO, b, c.span_l, c.jog_h)
        }
        SeedKind::DualSpeciesJunction => {
            build_dual_species_junction_source(Vec3::ZERO, 0.5 * c.span_l, 0.70 * c.span_l, c.jog_h)
        }
    }
}

pub fn make_protocol_for_candidate(b: Burgers, c: &CycleCandidate) -> Vec<StressStage> {
    match c.kind {
        SeedKind::DualSpeciesJunction => {
            // Diagonal shear `sigma = sqrt(6) * diag(0, -u, -v)` controls resolved shear `u` on `A` and `v` on `B`!
            let diag_uv = |u: f64, v: f64| -> Mat3 {
                let s6 = 6.0_f64.sqrt();
                Mat3([
                    [0.0, 0.0, 0.0],
                    [0.0, -u * s6, 0.0],
                    [0.0, 0.0, -v * s6],
                ])
            };
            vec![
                StressStage {
                    sigma: diag_uv(-c.tau1, -c.tau_hold),
                    duration: c.t1,
                    cross_slip_on: true,
                },
                StressStage {
                    sigma: diag_uv(-c.tau_hold, -c.tau2),
                    duration: c.t2,
                    cross_slip_on: true,
                },
                StressStage {
                    sigma: diag_uv(-c.tau3, -c.tau3),
                    duration: c.t3,
                    cross_slip_on: true,
                },
                StressStage {
                    sigma: diag_uv(-c.tau_contract, -c.tau_contract),
                    duration: c.t_contract,
                    cross_slip_on: true,
                },
                StressStage {
                    sigma: Mat3::ZERO,
                    duration: c.t_relax,
                    cross_slip_on: true,
                },
            ]
        }
        _ => {
            // For `B111_PPP`: `n = (1,-1,0)/sqrt(2)`, `p = (1,0,-1)/sqrt(2)`, `s = (1,1,1)/sqrt(3)`
            let g = proper_oh_for_burgers(b);
            let n = g.apply_vec3(SlipPlane::canonical([1, -1, 0]).unit_normal().unwrap());
            let p = g.apply_vec3(SlipPlane::canonical([1, 0, -1]).unit_normal().unwrap());
            let s = b.to_cartesian().normalized().unwrap();

            let mut stages = Vec::with_capacity(7);
            // Stage 1: Primary bow + simultaneous `tau_hold` opposing inward bridge loss
            stages.push(StressStage {
                sigma: Mat3::dual_plane_shear(n, p, s, c.tau1, c.tau_hold),
                duration: c.t1,
                cross_slip_on: true,
            });
            if c.kind == SeedKind::AsymmetricTerraceExcursion {
                // Intentional 3rd-plane `(0,1,-1)` degeneracy excursion to break `a + d` Gen-2 symmetry via `sigma_int`
                stages.push(StressStage {
                    sigma: Mat3::dual_plane_shear(n, p, s, 0.0, c.tau2),
                    duration: 1.5 * c.t2,
                    cross_slip_on: true,
                });
                stages.push(StressStage {
                    sigma: Mat3::dual_plane_shear(n, p, s, c.tau1, c.tau_hold),
                    duration: 0.7 * c.t1,
                    cross_slip_on: true,
                });
            }
            // Stage 2: Cross-slip front transfer onto `p` (keeping `0.5 * tau2` on `n` to break 3rd-plane tie)
            stages.push(StressStage {
                sigma: Mat3::dual_plane_shear(n, p, s, 0.5 * c.tau2, c.tau2),
                duration: c.t2,
                cross_slip_on: true,
            });
            // Stage 3: Return shifted screw front to parallel `n` sheet & pinch neck
            stages.push(StressStage {
                sigma: Mat3::dual_plane_shear(n, p, s, c.tau3, c.tau_hold),
                duration: c.t3,
                cross_slip_on: true,
            });
            // Stage 4: Mild reverse primary shear to contract oversized free return arms without collapsing compact spans
            if c.t_contract > 0.0 {
                stages.push(StressStage {
                    sigma: Mat3::dual_plane_shear(n, p, s, c.tau_contract, 0.25 * c.tau_hold),
                    duration: c.t_contract,
                    cross_slip_on: true,
                });
            }
            // Stage 5: Zero-stress mechanical arrest
            stages.push(StressStage {
                sigma: Mat3::ZERO,
                duration: c.t_relax,
                cross_slip_on: true,
            });
            stages
        }
    }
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
            if guard % 20 == 0 {
                net.check_invariants()?;
                if net.segments().len() > max_segments {
                    return Err(format!("segment cap exceeded ({})", max_segments));
                }
                if guard > 25_000 {
                    return Err("stage step budget exceeded (stiff chatter)".to_string());
                }
            }
        }
        net.check_invariants()?;
    }
    Ok(())
}

/// Evaluates a `CycleCandidate` for Rung 1 (0-bit source self-reproduction), testing BOTH
/// isolated-daughter closure and full unedited two-period crystal evolution `G(0) -> G(T) -> G(2T)`.
pub fn evaluate_rung1_candidate(c: CycleCandidate) -> CycleOutcome {
    let mut params = SimParams::default();
    params.peierls_edge = c.peierls_edge;
    params.peierls_screw = (0.35 * c.peierls_edge).max(2.0e-4);
    params.tau_cross_slip = c.tau_cs;
    params.l_min = (c.span_l * 0.10).clamp(8.0, 20.0);
    params.l_max = (c.span_l * 0.28).clamp(22.0, 56.0);
    params.cross_slip_min_len = (c.span_l * 0.35).clamp(40.0, 95.0);

    let b = Burgers::B111_PPP;
    let r_bind = 1.6 * c.span_l;
    let eps_iso = 0.32;
    let dt_max = 20.0;

    let mut init_net = build_seed_for_candidate(&c, b);
    let relax_stage = [StressStage {
        sigma: Mat3::ZERO,
        duration: 400.0,
        cross_slip_on: true,
    }];
    if run_stages(&mut init_net, &relax_stage, &params, 10.0, 600).is_err() {
        return CycleOutcome {
            candidate: c,
            active_complexes: 0,
            passive_loops: 0,
            matched_copies: 0,
            min_copy_separation: 0.0,
            best_span_err: f64::INFINITY,
            gen2_isolated_matches: 0,
            gen2_full_crystal_matches: 0,
            invariant_ok: false,
        };
    }
    let init_pats = extract_patterns(&init_net, r_bind);
    let Some(ref_skel) = init_pats.iter().find(|p| !p.is_passive_radiation).cloned() else {
        return CycleOutcome {
            candidate: c,
            active_complexes: 0,
            passive_loops: init_pats.len(),
            matched_copies: 0,
            min_copy_separation: 0.0,
            best_span_err: f64::INFINITY,
            gen2_isolated_matches: 0,
            gen2_full_crystal_matches: 0,
            invariant_ok: true,
        };
    };

    let stages = make_protocol_for_candidate(b, &c);
    let mut net = init_net.clone();
    if run_stages(&mut net, &stages, &params, dt_max, 900).is_err() {
        return CycleOutcome {
            candidate: c,
            active_complexes: 0,
            passive_loops: 0,
            matched_copies: 0,
            min_copy_separation: 0.0,
            best_span_err: f64::INFINITY,
            gen2_isolated_matches: 0,
            gen2_full_crystal_matches: 0,
            invariant_ok: false,
        };
    }

    let pats = extract_patterns(&net, r_bind);
    let active: Vec<&PatternSkeleton> = pats.iter().filter(|p| !p.is_passive_radiation).collect();
    let passive = pats.iter().filter(|p| p.is_passive_radiation).count();

    let mut matched: Vec<&PatternSkeleton> = Vec::new();
    let mut worst_matched_err = 0.0f64;
    let mut best_err = f64::INFINITY;
    for ap in &active {
        if let Some(m) = match_patterns(&ref_skel, ap, eps_iso, false) {
            matched.push(*ap);
            best_err = best_err.min(m.max_rel_span_err);
            worst_matched_err = worst_matched_err.max(m.max_rel_span_err);
        }
    }
    let _ = worst_matched_err;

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

    let mut gen2_iso = 0usize;
    let mut gen2_full = 0usize;
    if matched.len() >= 2 {
        if let Some(daughter) = matched
            .iter()
            .max_by(|a, b_p| a.centroid.norm().partial_cmp(&b_p.centroid.norm()).unwrap())
        {
            let mut d_net = extract_subnetwork(&net, &daughter.node_ids);
            if run_stages(&mut d_net, &stages, &params, dt_max, 900).is_ok() {
                let d_pats = extract_patterns(&d_net, r_bind);
                for dp in d_pats.iter().filter(|p| !p.is_passive_radiation) {
                    if match_patterns(&ref_skel, dp, eps_iso, false).is_some() {
                        gen2_iso += 1;
                    }
                }
            }
        }

        let mut full_net = net.clone();
        if run_stages(&mut full_net, &stages, &params, dt_max, 1400).is_ok() {
            let f_pats = extract_patterns(&full_net, r_bind);
            for fp in f_pats.iter().filter(|p| !p.is_passive_radiation) {
                if match_patterns(&ref_skel, fp, eps_iso, false).is_some() {
                    gen2_full += 1;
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
        gen2_isolated_matches: gen2_iso,
        gen2_full_crystal_matches: gen2_full,
        invariant_ok: true,
    }
}

/// Evaluates Rung 2a (multi-species heritable copying): applies ONE blind 4-subcycle protocol
/// to each of the 4 `1/2<111>` Burgers species independently under strict translational matching (`allow_oh = false`)
/// so the 4 species remain distinct information states (`log2(4) = 2.0` bits).
pub fn evaluate_rung2a_four_species(c: &CycleCandidate) -> Vec<(Burgers, usize, usize, f64)> {
    let mut params = SimParams::default();
    params.peierls_edge = c.peierls_edge;
    params.peierls_screw = (0.35 * c.peierls_edge).max(2.0e-4);
    params.tau_cross_slip = c.tau_cs;
    params.l_min = (c.span_l * 0.10).clamp(8.0, 20.0);
    params.l_max = (c.span_l * 0.28).clamp(22.0, 56.0);
    params.cross_slip_min_len = (c.span_l * 0.35).clamp(40.0, 95.0);
    let r_bind = 1.6 * c.span_l;
    let eps_iso = 0.32;

    let tet_ops = [
        OhOp { perm: [0, 1, 2], signs: [1, 1, 1], det: 1 },
        OhOp { perm: [0, 1, 2], signs: [-1, 1, -1], det: 1 },
        OhOp { perm: [0, 1, 2], signs: [-1, -1, 1], det: 1 },
        OhOp { perm: [0, 1, 2], signs: [1, -1, -1], det: 1 },
    ];
    let base_stages = make_protocol_for_candidate(Burgers::B111_PPP, c);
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
        let base_seed = build_seed_for_candidate(c, Burgers::B111_PPP);
        let mut seed_s = transform_network(&base_seed, g);
        let relax = [StressStage {
            sigma: Mat3::ZERO,
            duration: 400.0,
            cross_slip_on: true,
        }];
        if run_stages(&mut seed_s, &relax, &params, 10.0, 800).is_err() {
            results.push((b_s, 0, 0, 0.0));
            continue;
        }
        let Some(ref_s) = extract_patterns(&seed_s, r_bind)
            .into_iter()
            .find(|p| !p.is_passive_radiation)
        else {
            results.push((b_s, 0, 0, 0.0));
            continue;
        };

        let mut net = seed_s;
        if run_stages(&mut net, &blind_protocol, &params, 20.0, 1200).is_err() {
            results.push((b_s, 0, 0, 0.0));
            continue;
        }
        let pats = extract_patterns(&net, r_bind);
        let mut same_species = Vec::new();
        let mut nonmatching_active = 0usize;
        for p in pats.iter().filter(|p| !p.is_passive_radiation) {
            if match_patterns(&ref_s, p, eps_iso, false).is_some() {
                same_species.push(p);
            } else {
                nonmatching_active += 1;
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
        results.push((b_s, same_species.len(), nonmatching_active, min_sep));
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
        let new_b = if g.det > 0 {
            seg.b.apply_oh(g)
        } else {
            seg.b.apply_oh(g).neg()
        };
        out.connect(remap[&seg.u], remap[&seg.v], new_b, seg.plane.apply_oh(g));
    }
    out
}

/// Runs a parallel search across `candidates` using `n_threads` worker threads, propagating any worker panic.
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
        h.join().expect("parallel search worker thread panicked");
    }
    let mut vec = Arc::try_unwrap(results).unwrap().into_inner().unwrap();
    vec.sort_by_key(|(idx, _)| *idx);
    vec.into_iter().map(|(_, o)| o).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_seed_constructors_satisfy_invariants_and_tetralock_pins_in_0d() {
        let mut tetra = build_tetralock_source(Vec3::ZERO, 160.0);
        tetra.check_invariants().unwrap();
        // Isolate the rank-three plane constraint from transverse junction friction.
        let params = SimParams { peierls_junction_100: 0.0, ..SimParams::default() };
        let sig = Mat3([
            [0.011, -0.009, 0.007],
            [-0.009, -0.004, 0.012],
            [0.007, 0.012, -0.007],
        ]);
        tetra.compute_forces_and_velocities(sig, &params);
        // Nodes 0 (`l_a`), 1 (`r_a`), 2 (`r_b`), 3 (`l_b`) sit at rank-3 `(1,-1,0) ∩ (1,0,1) ∩ (0,1,0)` intersections!
        for pinned_id in [0usize, 1, 2, 3] {
            assert!(
                tetra.node(pinned_id).vel.norm() < 1e-15,
                "tetralock node {} moved with vel {:?}",
                pinned_id,
                tetra.node(pinned_id).vel
            );
        }

        for b in Burgers::FOUR_111 {
            let terr = build_asymmetric_terrace_source(Vec3::new(10.0, -5.0, 3.0), b, 240.0, 158.4);
            terr.check_invariants().unwrap();
        }

        let dual = build_dual_species_junction_source(Vec3::ZERO, 120.0, 168.0, 54.0);
        dual.check_invariants().unwrap();
    }
}
