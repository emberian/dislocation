//! Direct trajectories of dislocations at an advancing crystallization front.
use dislocation::crystal::{Burgers, SlipPlane};
use dislocation::front::{Front, FrontParams, GrowthAxis};
use dislocation::vec3::Vec3;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

type Tips = BTreeMap<u64, (Vec3, Burgers)>;
const B: Burgers = Burgers::B111_PPP;

fn link(f: &mut Front, u: usize, v: usize, b: Burgers) {
    let n = b
        .slip_planes_110()
        .first()
        .copied()
        .unwrap_or(SlipPlane::UNCONSTRAINED);
    f.net.connect(u, v, b, n);
}
fn dipole(f: &mut Front, d: f64) {
    let e = (Vec3::X - Vec3::Y) / 2f64.sqrt();
    let positions = [
        e * (-d / 2.),
        e * (-d / 2.) - Vec3::Z * 65.,
        e * (d / 2.) - Vec3::Z * 65.,
        e * (d / 2.),
    ];
    let ids = positions.map(|p| f.net.alloc_node(p));
    for w in ids.windows(2) {
        link(f, w[0], w[1], B);
    }
}
fn tripod(f: &mut Front, spacing: f64) {
    let joint = f.net.alloc_node(Vec3::Z * (-70.));
    let bs = [B, Burgers::new(1, -1, -1), Burgers::new(-2, 0, 0)];
    for (i, b) in bs.into_iter().enumerate() {
        let angle = TAU * i as f64 / 3.;
        let p = Vec3::new(angle.cos(), angle.sin(), 0.) * (spacing / 3f64.sqrt());
        let foot = f.net.alloc_node(p - Vec3::Z * 60.);
        let tip = f.net.alloc_node(p);
        link(f, joint, foot, b);
        link(f, foot, tip, b);
    }
}

fn advance(f: &mut Front, to_z: f64, mut watch: impl FnMut(&Front)) {
    let mut zero_steps = 0;
    while to_z - f.z > 1e-9 {
        let dt = (to_z - f.z) / f.params.speed;
        if f.step(dt) == 0. {
            zero_steps += 1;
        } else {
            zero_steps = 0;
        }
        assert!(
            zero_steps < 300,
            "contacts failed to settle at {}, {:?}",
            f.z,
            f.events
        );
        watch(f);
    }
}

fn rms(a: &Tips, b: &Tips) -> f64 {
    let mut sum = 0.;
    let mut n = 0;
    for (label, (x, _)) in a {
        if let Some((y, _)) = b.get(label) {
            sum += (x.x() - y.x()).powi(2) + (x.y() - y.y()).powi(2);
            n += 1;
        }
    }
    (sum / n as f64).sqrt()
}
fn spacing(t: &Tips) -> f64 {
    if t.len() < 2 {
        return f64::NAN;
    }
    let ps: Vec<_> = t.values().map(|(p, _)| *p).collect();
    let mut sum = 0.;
    let mut n = 0;
    for (i, p) in ps.iter().enumerate() {
        for q in &ps[i + 1..] {
            sum += (*q - *p).norm();
            n += 1;
        }
    }
    sum / n as f64
}
fn fidelity(base: FrontParams) {
    println!("eta,speed,climb,seed,spacing,z,original_tips,live_original,all_tips,interval_rms,cumulative_rms,mean_separation,closures,piercings");
    for eta in [0.005, 0.035] {
        for speed in [0.12, 0.6] {
            for climb in [0., 2.] {
                for (name, d) in [
                    ("dipole", 15.),
                    ("dipole", 30.),
                    ("dipole", 60.),
                    ("dipole", 120.),
                    ("tripod", 35.),
                    ("tripod", 70.),
                ] {
                    let mut f = Front::new(FrontParams {
                        eta,
                        speed,
                        climb,
                        ..base
                    });
                    if name == "dipole" {
                        dipole(&mut f, d);
                    } else {
                        tripod(&mut f, d);
                    }
                    f.finish_seed().unwrap();
                    let start = f.outcrops();
                    let mut previous = start.clone();
                    for z in [100., 200., 300., 400.] {
                        advance(&mut f, z, |_| {});
                        let now = f.outcrops();
                        println!(
                            "{eta},{speed},{climb},{name},{d},{z},{},{},{},{:.5},{:.5},{:.5},{},{}",
                            start.len(),
                            start.keys().filter(|k| now.contains_key(k)).count(),
                            now.len(),
                            rms(&previous, &now),
                            rms(&start, &now),
                            spacing(&now),
                            f.events.closures,
                            f.events.piercings
                        );
                        previous = now;
                    }
                }
            }
        }
    }
}

// Resolve the transition suggested by the coarse dipole series to one b.
fn dipole_survives(p: FrontParams, d: u32) -> bool {
    let mut f = Front::new(p);
    dipole(&mut f, f64::from(d));
    f.finish_seed().unwrap();
    let seed = f.outcrops();
    for z in [100., 200., 300., 400.] {
        advance(&mut f, z, |_| {});
        let now = f.outcrops();
        if seed.keys().any(|k| !now.contains_key(k)) {
            return false;
        }
    }
    true
}
fn survival_spacing(base: FrontParams) {
    println!("eta,speed,climb,largest_tested_loss_b,smallest_tested_survivor_b");
    for eta in [0.005, 0.035] {
        for speed in [0.12, 0.6] {
            for climb in [0., 2.] {
                let p = FrontParams {
                    eta,
                    speed,
                    climb,
                    ..base
                };
                // Begin inside the capture core and walk the sampled spacings before
                // bisecting. The result brackets the first sampled loss/survival change.
                let mut lost = 1;
                assert!(!dipole_survives(p, lost));
                let mut survived = None;
                for trial in [2, 3, 15, 30, 60, 120] {
                    if dipole_survives(p, trial) {
                        survived = Some(trial);
                        break;
                    }
                    lost = trial;
                }
                if let Some(mut hi) = survived {
                    while hi - lost > 1 {
                        let m = (lost + hi) / 2;
                        if dipole_survives(p, m) {
                            hi = m;
                        } else {
                            lost = m;
                        }
                    }
                    println!("{eta},{speed},{climb},{lost},{hi}");
                } else {
                    println!("{eta},{speed},{climb},{lost},NaN");
                }
            }
        }
    }
}

// A prismatic loop with straight upper edge parallel to the front. Positive
// osmotic force expands this winding when b is normal to its plane.
fn prism(f: &mut Front, center: Vec3, b: Burgers, r: f64, top_depth: f64) {
    let bh = f.params.axis.lab(b.to_cartesian()).normalized().unwrap();
    let h = Vec3::Z.cross(bh).normalized().unwrap();
    let up = bh.cross(h);
    let origin = center - Vec3::Z * (top_depth + up.z() * r);
    // h x up = b. Clockwise as viewed along b means b x t is outward.
    let corners = [(-1., 1.), (1., 1.), (1., -1.), (-1., -1.)];
    let mut ps = Vec::new();
    for i in 0..4 {
        let (a, c) = corners[i];
        let (d, e) = corners[(i + 1) % 4];
        let n = ((2. * r / f.params.mesh).ceil() as usize).max(2);
        for j in 0..n {
            let u = j as f64 / n as f64;
            ps.push(origin + h * (r * (a + (d - a) * u)) + up * (r * (c + (e - c) * u)));
        }
    }
    f.net
        .add_closed_loop(&ps, b, Some(SlipPlane::UNCONSTRAINED));
}

// Two prismatic lamellae on parallel habit sheets. Facing long sides
// carry opposite oriented line senses. The initial sheet offset is finite.
fn sheets(f: &mut Front) {
    let bh = f.params.axis.lab(B.to_cartesian()).normalized().unwrap();
    let h = Vec3::Z.cross(bh).normalized().unwrap();
    prism(f, -h * 9., B, 7., 5.);
    prism(f, h * 9. + bh * 1.5, B, 7., 5.);
}

// One connected surface arch with a submerged flat crest between its two
// troughs. Clipping this crest can split one active component into two.
fn hairpin(f: &mut Front) {
    let bh = f.params.axis.lab(B.to_cartesian()).normalized().unwrap();
    let h = Vec3::Z.cross(bh).normalized().unwrap();
    let up = bh.cross(h);
    let corners = [
        (-40., 0.),
        (-28., -16.),
        (-12., -1.5),
        (12., -1.5),
        (28., -16.),
        (40., 0.),
    ]
    .map(|(s, z)| h * s + up * (z / up.z()));
    let mut prev = f.net.alloc_node(corners[0]);
    for ab in corners.windows(2) {
        let d = ab[1] - ab[0];
        let count = (d.norm() / f.params.mesh).ceil() as usize;
        for k in 1..=count {
            let next = f.net.alloc_node(ab[0] + d * (k as f64 / count as f64));
            link(f, prev, next, B);
            prev = next;
        }
    }
}

// Number of independent connected pieces with at least one active outcrop.
fn components(f: &Front) -> (usize, usize, f64) {
    let mut previous_tips: Vec<Vec3> = Vec::new();
    let mut gap = f64::INFINITY;
    let mut seen = BTreeSet::new();
    let mut active = 0;
    let mut total = 0;
    for i in f.net.active_node_ids() {
        if !seen.insert(i) {
            continue;
        }
        total += 1;
        let mut stack = vec![i];
        let mut tips = Vec::new();
        while let Some(j) = stack.pop() {
            let n = f.net.node(j);
            if n.arms.len() == 1 {
                tips.push(n.pos);
            }
            for a in &n.arms {
                if seen.insert(a.to) {
                    stack.push(a.to);
                }
            }
        }
        for &p in &tips {
            for &q in &previous_tips {
                gap = gap.min((p - q).norm());
            }
        }
        if !tips.is_empty() {
            previous_tips.extend(tips);
            active += 1;
        }
    }
    (active, total, gap)
}
fn crest_depth(f: &Front) -> f64 {
    f.net
        .nodes
        .iter()
        .flatten()
        .map(|n| f.z - n.pos.z())
        .fold(f64::INFINITY, f64::min)
}
fn climb_runs(base: FrontParams) {
    println!("geometry,osmotic,climb,z,tips,active_components,components,crest_depth,line_length,bulk_reconnections,piercings,closures,junctions,first_event_z");
    for (name, osmotic) in [
        ("sheets", 0.),
        ("sheets", 0.08),
        ("prism", 0.),
        ("prism", 0.08),
        ("dipole", 0.),
        ("hairpin", 0.),
        ("hairpin", 0.08),
    ] {
        for climb in [0., 2.] {
            let mut f = Front::new(FrontParams {
                climb,
                eta: 0.035,
                speed: 0.04,
                osmotic,
                ..base
            });
            match name {
                "sheets" => sheets(&mut f),
                "hairpin" => hairpin(&mut f),
                "prism" => prism(&mut f, Vec3::ZERO, B, 14., 1.5),
                _ => dipole(&mut f, 15.),
            }
            f.finish_seed().unwrap();
            let mut first = f64::NAN;
            for z in [0., 2., 8., 30., 100.] {
                advance(&mut f, z, |s| {
                    let e = &s.events;
                    if first.is_nan()
                        && e.reconnections + e.closures + e.piercings + e.junctions > 0
                    {
                        first = s.z;
                    }
                });
                let (active, total, _) = components(&f);
                println!(
                    "{name},{osmotic},{climb},{z},{},{active},{total},{:.5},{:.5},{},{},{},{},{first:.6}",
                    f.outcrops().len(), crest_depth(&f), f.net.total_line_length(),
                    f.events.reconnections, f.events.piercings, f.events.closures, f.events.junctions
                );
            }
        }
    }
}

fn budding(base: FrontParams) {
    println!("axis,load,variant,osmotic,z,A_tips,B_tips,active_components,total_components,peak_active,peak_tips,piercings,closures,reconnections,junctions,energy_ratio,work_A,work_B,first_piercing_z,dissolved_tips,growth_with_two_active,last_two_active_z,max_min_gap");
    let b2 = Burgers::B111_MPP;
    for axis in [GrowthAxis::Z001, GrowthAxis::Z110] {
        for (case, osmotic, area) in [
            ("finite", 0., 10000.),
            ("finite", 0.08, 10000.),
            ("dilute", 0.08, 1e12),
        ] {
            for variant in ["hairpin", "A", "B", "AB"] {
                let mut f = Front::new(FrontParams {
                    axis,
                    climb: 2.,
                    speed: 0.04,
                    eta: 0.035,
                    osmotic,
                    patch_area: area,
                    ..base
                });
                if variant == "hairpin" {
                    hairpin(&mut f);
                }
                if variant.contains('A') {
                    prism(&mut f, Vec3::X * (-24.), B, 14., 1.5);
                }
                if variant.contains('B') {
                    prism(&mut f, Vec3::X * 24., b2, 14., 1.5);
                }
                f.finish_seed().unwrap();
                let e0 = f.stored_energy();
                let mut peak = 0;
                let mut peak_tips = 0;
                let mut growth_two = 0.;
                let mut previous_z = f.z;
                let mut previous_two = false;
                let mut last_two = f64::NAN;
                let mut max_gap = 0.0_f64;
                let mut first = f64::NAN;
                for z in [2., 8., 30., 100.] {
                    advance(&mut f, z, |s| {
                        let count = s.outcrops().len();
                        if previous_two {
                            growth_two += s.z - previous_z;
                            last_two = s.z;
                        }
                        previous_z = s.z;
                        previous_two = false;
                        if count > 0 {
                            let (active, _, gap) = components(s);
                            previous_two = active >= 2;
                            if previous_two {
                                max_gap = max_gap.max(gap);
                            }
                            peak = peak.max(active);
                            peak_tips = peak_tips.max(count);
                        }
                        if first.is_nan() && s.events.piercings > 0 {
                            first = s.z;
                        }
                    });
                    let (active, total, _) = components(&f);
                    let tips = f.outcrops();
                    let count = |b| {
                        tips.values()
                            .filter(|(_, label)| *label == b || label.neg() == b)
                            .count()
                    };
                    let work = |b: Burgers| f.work.get(&b.min(b.neg())).copied().unwrap_or(0.);
                    println!(
                        "{axis:?},{case},{variant},{osmotic},{z},{},{},{active},{total},{peak},{peak_tips},\
                         {},{},{},{},{:.8},{:.6},{:.6},{first:.6},{},{growth_two:.5},{last_two:.5},{max_gap:.5}",
                        count(B), count(b2), f.events.piercings, f.events.closures,
                        f.events.reconnections, f.events.junctions, f.stored_energy()/e0,
                        work(B), work(b2), f.events.dissolved_tips
                    );
                }
            }
        }
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let mode = args.next().unwrap_or_default();
    let mut p = FrontParams::default();
    // Refine integration and line deposition independently.
    while let Some(opt) = args.next() {
        let v: f64 = args
            .next()
            .expect("missing numerical option")
            .parse()
            .expect("invalid number");
        match opt.as_str() {
            "--dt" => p.max_dt = v,
            "--mesh" => p.mesh = v,
            "--max-motion" => p.max_motion = v,
            _ => panic!("unknown option {opt}"),
        }
    }
    match mode.as_str() {
        "fidelity" => fidelity(p),
        "spacing" => survival_spacing(p),
        "climb" => climb_runs(p),
        "budding" => budding(p),
        _ => {
            eprintln!(
                "usage: front fidelity|spacing|climb|budding [--dt T] [--mesh L] [--max-motion D]"
            );
            std::process::exit(2);
        }
    }
}
