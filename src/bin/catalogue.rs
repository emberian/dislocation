//! Reproduce the finite BCC collision experiments in CATALOGUE.md.
#[path = "catalogue/railgun.rs"]
mod railgun;

use dislocation::catalogue::{build_prismatic_hexagon, prismatic_volume};
use dislocation::crystal::{Burgers, SlipPlane};
use dislocation::network::{DislocationNet, SimParams};
use dislocation::vec3::{segment_closest_points, Mat3, Vec3};

const A: Burgers = Burgers::B111_PPP;
const B: Burgers = Burgers::new(1, -1, -1);
const J: Burgers = Burgers::new(2, 0, 0);
const R: f64 = 8.;
const OFFSETS: [f64; 5] = [0., 0.4, 0.8, 1.2, 2.];
const BIASES: [f64; 3] = [0., 0.004, 0.010];
fn is_post(b: Burgers) -> bool {
    b == J || b == J.neg()
}

fn normal() -> Vec3 {
    SlipPlane([1, -1, 0]).unit_normal().unwrap()
}
fn bias(tau: f64) -> Mat3 {
    Mat3::resolved_shear(normal(), A.to_cartesian(), tau)
}
fn params() -> SimParams {
    SimParams {
        peierls_junction_100: f64::INFINITY,
        peierls_edge: 0.,
        peierls_screw: 0.,
        enable_cross_slip: false,
        l_min: 6.,
        l_max: 20.,
        r_ann: 1.2,
        max_step_disp: 0.3,
        ..SimParams::default()
    }
}

#[derive(Default)]
struct State {
    components: usize,
    simple: usize,
    segs: usize,
    j100: f64,
    four: usize,
    symmetric: usize,
    sep: Option<f64>,
    pieces: Vec<Vec<usize>>,
}

fn state(net: &DislocationNet) -> State {
    let mut s = State::default();
    let mut seen = vec![false; net.nodes.len()];
    let mut centers = Vec::new();
    for root in net.active_node_ids() {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut stack = vec![root];
        let mut members = Vec::new();
        let mut simple = true;
        let (mut moment, mut length) = (Vec3::ZERO, 0.);
        while let Some(id) = stack.pop() {
            members.push(id);
            let node = net.node(id);
            simple &= node.arms.len() == 2;
            if node.arms.len() == 4 {
                s.four += 1;
                if node.arms.iter().enumerate().all(|(i, a)| {
                    a.b.is_glissile_111()
                        && node.arms[..i]
                            .iter()
                            .all(|b| a.b != b.b && a.b != b.b.neg())
                }) {
                    s.symmetric += 1;
                }
            }
            for arm in &node.arms {
                if !seen[arm.to] {
                    stack.push(arm.to);
                    seen[arm.to] = true;
                }
                if id >= arm.to {
                    continue;
                }
                let q = net.node(arm.to).pos;
                let len = (q - node.pos).norm();
                moment += (q + node.pos) * (0.5 * len);
                length += len;
                s.segs += 1;
                if is_post(arm.b) {
                    s.j100 += len;
                }
            }
        }
        s.pieces.push(members);
        centers.push(moment / length);
        s.components += 1;
        s.simple += simple as usize;
    }
    if centers.len() == 2 {
        s.sep = Some((centers[0] - centers[1]).norm());
    }
    s
}

struct Observation {
    peak_j: f64,
    peak_four: usize,
    peak_sym: usize,
    min_components: usize,
    emitted: usize,
    peak_volume_error: f64,
    first_symmetric: Option<DislocationNet>,
    lost_post: Option<f64>,
}

// Once all reactants have joined, a detached closed degree-two component
// coexisting with the residual source records a possible emission.
fn advance(net: &mut DislocationNet, tau: f64, duration: f64) -> Observation {
    evolve(net, tau, duration, &params(), 16., |_, _| false)
}

fn evolve(
    net: &mut DislocationNet,
    tau: f64,
    duration: f64,
    p: &SimParams,
    dt_max: f64,
    mut stop: impl FnMut(&DislocationNet, &State) -> bool,
) -> Observation {
    let end = net.time + duration;
    let omega = prismatic_volume(net);
    let initial = state(net);
    let mut obs = Observation {
        peak_j: initial.j100,
        peak_four: initial.four,
        peak_sym: initial.symmetric,
        min_components: initial.components,
        emitted: 0,
        peak_volume_error: 0.,
        first_symmetric: None,
        lost_post: None,
    };
    let mut joined = initial.components == 1 && initial.simple == 0;
    while net.time < end && net.active_node_count() > 0 {
        let dt = net.step(bias(tau), p, (end - net.time).min(dt_max));
        assert!(dt.is_finite() && dt > 0.);
        net.check_invariants().unwrap();
        if let Some(s) = net
            .segments()
            .into_iter()
            .find(|s| s.b.is_glissile_111() && !s.b.slip_planes_110().contains(&s.plane))
        {
            panic!("nonconservative mobile arm at t={} {:?}", net.time, s);
        }
        obs.peak_volume_error = obs
            .peak_volume_error
            .max((prismatic_volume(net) - omega).abs());
        let s = state(net);
        if initial.j100 > 0. && s.j100 == 0. && obs.lost_post.is_none() {
            obs.lost_post = Some(net.time);
        }
        obs.peak_four = obs.peak_four.max(s.four);
        obs.peak_sym = obs.peak_sym.max(s.symmetric);
        obs.peak_j = obs.peak_j.max(s.j100);
        obs.min_components = obs.min_components.min(s.components);
        if s.symmetric > 0 && obs.first_symmetric.is_none() {
            obs.first_symmetric = Some(net.clone());
        }
        if joined && s.components > s.simple && s.simple > 0 {
            obs.emitted = obs.emitted.max(s.simple);
        }
        joined |= s.components == 1 && s.simple == 0;
        if stop(net, &s) {
            break;
        }
    }
    obs
}

fn pair(collinear: bool, sign: i32, offset: f64, travel: f64) -> DislocationNet {
    let u = A.to_cartesian();
    let v = B.to_cartesian();
    let (p, q, b) = if collinear {
        (
            -u * (0.5 * travel * R),
            u * (0.5 * travel * R) + normal() * (offset * R),
            A,
        )
    } else {
        let d = travel * R / (u - v).norm();
        (
            -u * d,
            -v * d + u.cross(v).normalized().unwrap() * (offset * R),
            B,
        )
    };
    let mut net = build_prismatic_hexagon(p, A, R, 1);
    net.append_network(&build_prismatic_hexagon(q, b, R, sign));
    net
}

fn report(class: &str, off: f64, tau: f64, net: &DislocationNet, o: &Observation) {
    let s = state(net);
    let sep = s
        .sep
        .map_or_else(|| "–".to_owned(), |d| format!("{:.3}", d / R));
    println!("| {class} | {off:.1} | {tau:.3} | {:.1} | {} | {}/{} | {} | {} | {sep} | {:.3}/{:.3} | {}/{} | {}/{} | {} | {:.3} | {:.2e} |",
        net.time, net.collision_merges,o.min_components,s.components,s.simple,s.segs,o.peak_j,s.j100,
        o.peak_four,s.four,o.peak_sym,s.symmetric,o.emitted,prismatic_volume(net),o.peak_volume_error);
}

fn header() {
    println!("| Run | h/R | τ/μ | t | contacts | C min/end | loops | segs | d/R | J max/end | 4 max/end | S max/end | detached | Ω | max ΔΩ |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
}

fn pairs(class: &str, collinear: bool, sign: i32) {
    for off in OFFSETS {
        for tau in BIASES {
            let mut net = pair(collinear, sign, off, 4.);
            let obs = advance(&mut net, tau, 24000.);
            report(class, off, tau, &net, &obs);
        }
    }
}

// Closed return circuit carrying a long straight edge in the primary plane.
// The front arm runs along m, and positive resolved shear loads it outward.
fn carrier(front: Vec3) -> DislocationNet {
    rectangular_carrier(front, 4., 4.)
}

fn rectangular_carrier(front: Vec3, half_width_r: f64, depth_r: f64) -> DislocationNet {
    let u = A.to_cartesian();
    let m = normal().cross(u);
    let half = m * (half_width_r * R);
    let depth = u * (depth_r * R);
    let mut net = DislocationNet::new();
    net.add_closed_loop(
        &[
            front - half,
            front + half,
            front + half + depth,
            front - half + depth,
        ],
        A,
        Some(SlipPlane([1, -1, 0])),
    );
    net
}

fn gap(a: &DislocationNet, b: &DislocationNet) -> f64 {
    let right = b.segments();
    a.segments()
        .iter()
        .flat_map(|s| {
            right.iter().map(move |q| {
                segment_closest_points(
                    a.node(s.u).pos,
                    a.node(s.v).pos,
                    b.node(q.u).pos,
                    b.node(q.v).pos,
                )
                .2
            })
        })
        .fold(f64::INFINITY, f64::min)
}

fn longest_post(net: &DislocationNet) -> (Vec3, Vec3) {
    net.segments()
        .into_iter()
        .filter(|s| is_post(s.b))
        .map(|s| (net.node(s.u).pos, net.node(s.v).pos))
        .max_by(|(p, q), (r, s)| (*q - *p).norm_sq().total_cmp(&(*s - *r).norm_sq()))
        .unwrap()
}

// Aim the midpoint of the leading facet down the launch axis at the target line.
// The initial placement is checked for core overlap before either object moves.
fn shot(
    target: Vec3,
    line: Vec3,
    b: Burgers,
    sign: i32,
    h: f64,
    launch: f64,
    facet: usize,
) -> DislocationNet {
    let template = build_prismatic_hexagon(Vec3::ZERO, b, R, sign);
    let mid = (template.node(facet).pos + template.node((facet + 1) % 6).pos) * 0.5;
    let u = b.to_cartesian();
    let offset = u.cross(line).normalized().unwrap_or(normal());
    build_prismatic_hexagon(
        target - mid + u * (launch * R) + offset * (h * R),
        b,
        R,
        sign,
    )
}

fn launch(
    base: &DislocationNet,
    target: Vec3,
    line: Vec3,
    b: Burgers,
    sign: i32,
    h: f64,
    mut travel: f64,
    facet: usize,
) -> DislocationNet {
    loop {
        let projectile = shot(target, line, b, sign, h, travel, facet);
        if gap(base, &projectile) > 1.05 * params().r_ann {
            return projectile;
        }
        travel += 0.125 * travel.signum();
        assert!(travel.abs() <= 8.);
    }
}

fn binary() -> DislocationNet {
    let mut net = pair(false, -1, 0.4, 4.);
    advance(&mut net, 0.010, 24000.);
    assert!(state(&net).j100 > 0.);
    net
}

/// Fraction of the original sessile interval still occupied by [200], including
/// remeshed or partially unzipped branches. Merge overlapping intervals once.
fn site_fraction(net: &DislocationNet, p: Vec3, q: Vec3) -> f64 {
    let len = (q - p).norm();
    let axis = (q - p) / len;
    let mut intervals = Vec::new();
    for s in net.segments() {
        if !is_post(s.b) {
            continue;
        }
        let a = net.node(s.u).pos - p;
        let b = net.node(s.v).pos - p;
        if a.cross(axis).norm() > 1e-6 || b.cross(axis).norm() > 1e-6 {
            continue;
        }
        let (x, y) = (a.dot(axis), b.dot(axis));
        intervals.push((x.min(y).clamp(0., len), x.max(y).clamp(0., len)));
    }
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut end, mut covered) = (0.0_f64, 0.);
    for (a, b) in intervals {
        covered += (b - a.max(end)).max(0.);
        end = end.max(b);
    }
    covered / len
}

fn loading(post: &DislocationNet, label: &str) {
    for tau in [
        0., 0.004, -0.004, 0.010, -0.010, 0.020, -0.020, 0.040, -0.040, 0.080, -0.080,
    ] {
        let mut net = post.clone();
        let (p, q) = longest_post(post);
        let mut minimum = 1.0_f64;
        let mut min_s = state(post).symmetric;
        let obs = evolve(&mut net, tau, 1200., &params(), 16., |n, s| {
            minimum = minimum.min(site_fraction(n, p, q));
            min_s = min_s.min(s.symmetric);
            false
        });
        println!(
            "<!-- site_min={minimum:.6} site_end={:.6} min_S={min_s} -->",
            site_fraction(&net, p, q)
        );
        report(label, 0., tau, &net, &obs);
        if let Some(t) = obs.lost_post {
            println!("<!-- first loss at t={t:.3} -->");
        }
    }
}

fn ternary(post: &DislocationNet, b: Burgers, label: &str) {
    let (p, q) = longest_post(post);
    let target = (p + q) * 0.5;
    let line = (q - p).normalized().unwrap();
    let mut product = None;
    for h in OFFSETS {
        for tau in BIASES {
            let mut net = post.clone();
            let third = launch(&net, target, line, b, 1, h, 1.25, 2);
            net.append_network(&third);
            let obs = advance(&mut net, tau, 4000.);
            report(label, h, tau, &net, &obs);
            if product.is_none() {
                product = obs.first_symmetric;
            }
        }
    }
    if let Some(multi) = product {
        loading(&multi, "III load");
    }
}

fn line_collision(b: Burgers, label: &str) {
    let m = normal().cross(A.to_cartesian());
    for h in OFFSETS {
        for tau in BIASES {
            let mut net = carrier(Vec3::ZERO);
            let facet = if b == A { 2 } else { 3 };
            let glider = launch(&net, Vec3::ZERO, m, b, -1, h, 0.5, facet);
            net.append_network(&glider);
            let mut jog_arc = 0.0_f64;
            let mut jog_sag = 0.0_f64;
            let obs = evolve(&mut net, tau, 2400., &params(), 16., |n, s| {
                if b == A && s.components == 1 {
                    let carrier = carrier_state(n, s, 0.);
                    jog_arc = jog_arc.max(carrier.jog_arc);
                    jog_sag = jog_sag.max(carrier.jog_sag);
                }
                false
            });
            if jog_arc > 0. {
                println!("<!-- jog arc={jog_arc:.3} sag={jog_sag:.3} -->");
            }
            report(label, h, tau, &net, &obs);
        }
    }
}

// The carrier is the only input with a full planar circuit at this plane offset.
// Inspect surviving circuits and any bowed primary arm with two distinct post tips.
fn primary(net: &DislocationNet, id: usize, a: dislocation::network::Arm, height: f64) -> bool {
    (a.b == A || a.b == A.neg())
        && a.plane == SlipPlane([1, -1, 0])
        && (net.node(id).pos.dot(normal()) - height).abs() < 1e-6
}

#[derive(Default)]
struct CarrierState {
    attached: bool,
    planar: usize,
    post_sag: f64,
    jog_arc: f64,
    jog_sag: f64,
}

fn carrier_state(net: &DislocationNet, s: &State, height: f64) -> CarrierState {
    let mut result = CarrierState::default();
    for ids in &s.pieces {
        let on_sheet = |id: usize| {
            net.node(id)
                .arms
                .iter()
                .any(|&a| primary(net, id, a, height))
        };
        let post_tip = |id: usize| net.node(id).arms.iter().any(|a| a.b.is_junction_100());
        result.attached |= ids.iter().any(|&id| on_sheet(id) && post_tip(id));
        if ids.iter().all(|&id| {
            net.node(id).arms.len() == 2
                && net
                    .node(id)
                    .arms
                    .iter()
                    .all(|&a| primary(net, id, a, height))
        }) {
            result.planar += 1;
        }
        for &start in ids {
            if !net.is_physical_or_corner_node(start) {
                continue;
            }
            for arm in &net.node(start).arms {
                if !primary(net, start, *arm, height) {
                    continue;
                }
                let (mut prev, mut id) = (start, arm.to);
                let mut points = Vec::new();
                while !net.is_physical_or_corner_node(id) {
                    points.push(net.node(id).pos);
                    let next = net.node(id).arms.iter().find(|a| a.to != prev).unwrap().to;
                    prev = id;
                    id = next;
                }
                if id <= start {
                    continue;
                }
                let post_bound = post_tip(start) && post_tip(id);
                let jog_corner =
                    |i| net.node(i).arms.len() == 2 && net.is_physical_or_corner_node(i);
                let jog_bound = jog_corner(start) && jog_corner(id);
                let (p, q) = (net.node(start).pos, net.node(id).pos);
                let mut sag = 0.0_f64;
                let mut arc = 0.;
                let mut last = p;
                for x in points {
                    sag = sag.max(segment_closest_points(x, x, p, q).2);
                    arc += (x - last).norm();
                    last = x;
                }
                arc += (q - last).norm();
                if post_bound {
                    result.post_sag = result.post_sag.max(sag);
                }
                if jog_bound && arc > 2. * R {
                    result.jog_arc = result.jog_arc.max(arc);
                    result.jog_sag = result.jog_sag.max(sag);
                }
            }
        }
    }
    result
}

fn synthesis(mut net: DislocationNet, height: f64, label: &str) {
    assert_eq!(state(&net).j100, 0.);
    let setup = evolve(&mut net, 0.010, 1800., &params(), 16., |n, s| {
        carrier_state(n, s, height).attached
    });
    let at_capture = carrier_state(&net, &state(&net), height);
    report(&format!("{label} capture"), 0., 0.010, &net, &setup);
    let (mut max_sag, mut emitted, mut last_attached) = (at_capture.post_sag, 0, net.time);
    let mut planar_absorbed = at_capture.planar == 0;
    let mut joined = state(&net).components == 1 && at_capture.attached;
    for (phase, duration) in [("drive", 1800.), ("extended", 3200.)] {
        if phase == "extended" && !carrier_state(&net, &state(&net), height).attached {
            break;
        }
        let drive = evolve(&mut net, 0.020, duration, &params(), 16., |n, s| {
            let observation = carrier_state(n, s, height);
            joined |= observation.attached && s.components == 1;
            if joined && planar_absorbed && observation.attached {
                emitted = emitted.max(observation.planar);
            }
            planar_absorbed |= observation.planar == 0;
            if observation.attached {
                last_attached = n.time;
            }
            max_sag = max_sag.max(observation.post_sag);
            false
        });
        report(&format!("{label} {phase}"), 0., 0.020, &net, &drive);
        println!("<!-- {label} {phase}: captured={}, last attached t={last_attached:.3}, largest two-tip bow={max_sag:.3}, detached primary loops coexisting with attached post={emitted} -->",at_capture.attached);
    }
}

fn composition() {
    let mut direct = carrier(Vec3::ZERO);
    let g = launch(
        &direct,
        Vec3::ZERO,
        normal().cross(A.to_cartesian()),
        B,
        -1,
        0.,
        0.5,
        3,
    );
    direct.append_network(&g);
    synthesis(direct, 0., "IV composition");

    let mut net = pair(false, -1, 0., 2.);
    let front = -normal() * (0.35 * R) - A.to_cartesian() * (2.5 * R);
    let line = carrier(front);
    assert!(gap(&net, &line) > params().r_ann);
    net.append_network(&line);
    assert_eq!(state(&net).components, 3);
    synthesis(net, front.dot(normal()), "three-body");
}

fn sensitivity() {
    for off in [0., 0.4] {
        for (name, dt, l_max) in [("half step", 8., 20.), ("fine mesh", 8., 4.)] {
            let mut net = pair(false, -1, off, 4.);
            let p = SimParams {
                l_max,
                l_min: 0.3 * l_max,
                ..params()
            };
            net.remesh(&p);
            let obs = evolve(&mut net, 0.010, 24000., &p, dt, |_, _| false);
            report(name, off, 0.010, &net, &obs);
        }
    }
}

fn main() {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    if args.is_empty() {
        args.push("all".to_string());
    }
    if args
        .iter()
        .any(|s| !matches!(s.as_str(), "railgun" | "load100"))
    {
        header();
    }
    for cmd in args {
        match cmd.as_str() {
            "all" => {
                pairs("I−", true, -1);
                pairs("I+", true, 1);
                pairs("II", false, -1);
                let post = binary();
                loading(&post, "II load");
                ternary(&post, B.neg(), "III antiparallel");
                ternary(&post, Burgers::new(-1, 1, -1), "III third axis");
                line_collision(A, "IV same");
                line_collision(B, "IV partner");
                composition();
                sensitivity();
                railgun::threshold_load(&post);
                railgun::railgun();
            }
            "I-" => pairs("I−", true, -1),
            "I+" => pairs("I+", true, 1),
            "II" => pairs("II", false, -1),
            "load" => loading(&binary(), "II load"),
            "III" => ternary(&binary(), B.neg(), "III antiparallel"),
            "IIIc" => ternary(&binary(), Burgers::new(-1, 1, -1), "III third axis"),
            "IVa" => line_collision(A, "IV same"),
            "IVb" => line_collision(B, "IV partner"),
            "build" => composition(),
            "railgun" => railgun::railgun(),
            "load100" => railgun::threshold_load(&binary()),
            "sensitivity" => sensitivity(),
            _ => {
                eprintln!(
                    "Expected all, I-, I+, II, load, III, IIIc, IVa, IVb, build, sensitivity, railgun or load100"
                );
                std::process::exit(2);
            }
        }
    }
}
