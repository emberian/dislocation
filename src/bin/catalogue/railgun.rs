//! Two-site capture on a mobile carrier and load holds with finite junction friction.
use super::*;

fn measured(x: Option<f64>) -> String {
    x.map_or_else(|| "–".into(), |x| format!("{x:.3}"))
}

fn sheet(net: &DislocationNet, id: usize, arm: dislocation::network::Arm) -> bool {
    primary(net, id, arm, 0.) && net.node(arm.to).pos.dot(normal()).abs() < 1e-6
}

struct Post {
    center: Vec3,
    length: f64,
    tips: Vec<usize>,
}

// Flood only [200] edges. Bisection of a post leaves its count and centroid unchanged.
fn attached_posts(net: &DislocationNet) -> Vec<Post> {
    let mut seen = vec![false; net.nodes.len()];
    let mut posts = Vec::new();
    for root in net.active_node_ids() {
        if seen[root] || !net.node(root).arms.iter().any(|a| is_post(a.b)) {
            continue;
        }
        let mut stack = vec![root];
        seen[root] = true;
        let mut tips = Vec::new();
        let (mut moment, mut length) = (Vec3::ZERO, 0.);
        while let Some(id) = stack.pop() {
            let node = net.node(id);
            if node.arms.iter().any(|&a| sheet(net, id, a)) {
                tips.push(id);
            }
            for arm in node.arms.iter().filter(|a| is_post(a.b)) {
                if !seen[arm.to] {
                    seen[arm.to] = true;
                    stack.push(arm.to);
                }
                if id < arm.to {
                    let end = net.node(arm.to).pos;
                    let len = (end - node.pos).norm();
                    moment += (node.pos + end) * (0.5 * len);
                    length += len;
                }
            }
        }
        if !tips.is_empty() && length > 0. {
            posts.push(Post {
                center: moment / length,
                length,
                tips,
            });
        }
    }
    posts
}

impl Post {
    fn at_site(&self, side: f64, target: Option<f64>) -> bool {
        let u = A.to_cartesian();
        let m = normal().cross(u);
        let x = side * self.center.dot(m);
        // Bound the projected diameter of the incoming cylinder on the primary
        // plane. At all three spacings the two target windows are disjoint.
        let footprint = 2. * R / B.to_cartesian().dot(normal()).abs();
        x > 0.
            && target
                .is_none_or(|s| (x - s).abs() <= footprint && self.center.dot(u).abs() < 3. * R)
    }
}

struct Span {
    left: usize,
    right: usize,
    sag: f64,
    arc: f64,
    nodes: Vec<usize>,
}

// Only the front carries +A from left to right. The outer return carries +A
// from right to left. Stop at the first physical node on each directed branch.
fn between(net: &DislocationNet, posts: &[Post], target: Option<f64>) -> Option<Span> {
    for (left, post) in posts
        .iter()
        .enumerate()
        .filter(|(_, p)| p.at_site(-1., target))
    {
        for &start in &post.tips {
            for a in &net.node(start).arms {
                if a.b != A || !sheet(net, start, *a) {
                    continue;
                }
                let mut end = a.to;
                let mut nodes = vec![start];
                while net.node(end).arms.len() == 2 {
                    let Some(next) = net
                        .node(end)
                        .arms
                        .iter()
                        .find(|a| a.b == A && sheet(net, end, **a))
                    else {
                        break;
                    };
                    nodes.push(end);
                    end = next.to;
                }
                let Some(right) = posts
                    .iter()
                    .position(|p| p.at_site(1., target) && p.tips.contains(&end))
                else {
                    continue;
                };
                let q = net.node(end).pos;
                nodes.push(end);
                let points: Vec<_> = nodes.iter().map(|&id| net.node(id).pos).collect();
                let sag = points
                    .iter()
                    .map(|&x| segment_closest_points(x, x, points[0], q).2)
                    .fold(0., f64::max);
                let arc = points.windows(2).map(|w| (w[1] - w[0]).norm()).sum();
                return Some(Span {
                    left,
                    right,
                    sag,
                    arc,
                    nodes,
                });
            }
        }
    }
    None
}

// Closest approach between the central arm and other primary strands of the
// same complex just before a change of connectivity. Tangents follow +A.
fn outer_gap(net: &DislocationNet, span: &Span) -> Option<(f64, f64)> {
    let mut nearest = None;
    let pieces = state(net).pieces;
    let source = pieces.iter().find(|ids| ids.contains(&span.nodes[0]))?;
    for &i in source {
        for a in net
            .node(i)
            .arms
            .iter()
            .filter(|a| a.b == A && sheet(net, i, **a))
        {
            if span.nodes.windows(2).any(|w| w == [i, a.to]) {
                continue;
            }
            let q = net.node(i).pos;
            let dq = net.node(a.to).pos - q;
            for edge in span.nodes.windows(2) {
                if edge.contains(&i) || edge.contains(&a.to) {
                    continue;
                }
                let x = net.node(edge[0]).pos;
                let dx = net.node(edge[1]).pos - x;
                let gap = segment_closest_points(x, x + dx, q, q + dq).2;
                if nearest.is_none_or(|(d, _)| gap < d) {
                    nearest = Some((gap, dx.dot(dq) / (dx.norm() * dq.norm())));
                }
            }
        }
    }
    nearest
}

// The residual source must carry both sites in the same connected component.
fn residual_sites(s: &State, posts: &[Post]) -> usize {
    s.pieces
        .iter()
        .map(|ids| {
            [-1., 1.]
                .iter()
                .filter(|&&side| {
                    posts
                        .iter()
                        .any(|p| ids.contains(&p.tips[0]) && p.at_site(side, None))
                })
                .count()
        })
        .max()
        .unwrap_or(0)
}

fn free_loop_areas(net: &DislocationNet, s: &State) -> Vec<f64> {
    s.pieces
        .iter()
        .filter_map(|ids| {
            let origin = net.node(ids[0]).pos;
            let mut area = Vec3::ZERO;
            for &id in ids {
                let node = net.node(id);
                if node.arms.len() != 2 || !node.arms.iter().all(|&a| sheet(net, id, a)) {
                    return None;
                }
                let next = node.arms.iter().find(|a| a.b == A)?;
                area += (node.pos - origin).cross(net.node(next.to).pos - origin) * 0.5;
            }
            let a = area.dot(normal()).abs();
            (a > 1e-6).then_some(a)
        })
        .collect()
}

#[derive(Default)]
struct Mobility {
    pk: f64,
    transverse_speed: f64,
    min_plane_rank: Option<usize>,
}

impl Mobility {
    // Evaluate at the accepted geometry, including the initial loaded state.
    // The integrator's cached velocities belong to its predictor or to a topology trial.
    fn sample(&mut self, net: &DislocationNet, tau: f64, p: &SimParams) {
        let sigma = bias(tau);
        let mut velocities = None;
        for s in net.segments().into_iter().filter(|s| is_post(s.b)) {
            let (a, b) = (net.node(s.u).pos, net.node(s.v).pos);
            let Some(t) = (b - a).normalized() else {
                continue;
            };
            let bv = s.b.to_cartesian();
            let local = sigma + net.internal_stress_at((a + b) * 0.5, &p.elastic);
            let pk = local.mul_vec(bv).cross(t).norm() / bv.norm();
            self.pk = self.pk.max(pk);
            if pk < p.peierls_junction_100 {
                continue;
            }
            let v = velocities.get_or_insert_with(|| {
                let mut copy = net.clone();
                copy.compute_forces_and_velocities(sigma, p);
                copy
            });
            for id in [s.u, s.v] {
                let normals: Vec<_> = net
                    .node(id)
                    .arms
                    .iter()
                    .filter_map(|a| a.plane.unit_normal())
                    .collect();
                let rank = dislocation::vec3::nullspace_projector(&normals).0;
                self.min_plane_rank = Some(self.min_plane_rank.map_or(rank, |k| k.min(rank)));
                self.transverse_speed = self.transverse_speed.max(v.node(id).vel.cross(t).norm());
            }
        }
    }
}

pub(super) fn threshold_load(post: &DislocationNet) {
    let (a, b) = longest_post(post);
    for tau in [0.010, 0.020, 0.040, 0.080] {
        for threshold in [f64::INFINITY, 0.05] {
            let p = SimParams {
                peierls_junction_100: threshold,
                ..params()
            };
            let mut net = post.clone();
            let mut mobility = Mobility::default();
            mobility.sample(&net, tau, &p);
            let mut occupied = 1.0_f64;
            let obs = evolve(&mut net, tau, 1200., &p, 16., |n, _| {
                mobility.sample(n, tau, &p);
                occupied = occupied.min(site_fraction(n, a, b));
                false
            });
            println!(
                "load100 tau={tau:.3} threshold={threshold} site_min={occupied:.6} site_end={:.6} \
                      J_end={:.3} pk_max={:.6} v_perp={:.3e} rank_min={:?} dOmega={:.2e}",
                site_fraction(&net, a, b),
                state(&net).j100,
                mobility.pk,
                mobility.transverse_speed,
                mobility.min_plane_rank,
                obs.peak_volume_error
            );
        }
    }
}

fn capture(s_r: f64, sign: i32, tau: f64, p: &SimParams) -> Option<DislocationNet> {
    let mut net = rectangular_carrier(Vec3::ZERO, 10., 14.);
    net.remesh(p);
    let m = normal().cross(A.to_cartesian());
    for (side, volume) in [(-1., -1), (1., sign)] {
        // The two facet indices have the same directed tangent after circulation reversal.
        let f = if volume < 0 { 2 } else { 5 };
        let g = launch(&net, m * (side * s_r * R), m, B, volume, 0., 0.22, f);
        net.append_network(&g);
    }
    let initial = state(&net);
    assert_eq!((initial.components, initial.j100), (3, 0.));
    let mut peak_sites = 0;
    let target = Some(s_r * R);
    let obs = evolve(&mut net, tau, 1800., p, 16., |n, s| {
        let posts = attached_posts(n);
        let occupied = [-1., 1.]
            .iter()
            .filter(|&&side| posts.iter().any(|p| p.at_site(side, target)))
            .count();
        peak_sites = peak_sites.max(occupied);
        s.components == 1 && occupied == 2
    });
    let posts = attached_posts(&net);
    let ncomp = state(&net).components;
    print!(
        "capture s={s_r} sign={sign} tau={tau:.3} threshold={} t={:.3} \
            sites_max={peak_sites} C={ncomp} J_max={:.3} dOmega={:.2e}",
        p.peierls_junction_100, net.time, obs.peak_j, obs.peak_volume_error
    );
    let near = |side| {
        posts
            .iter()
            .filter(|p| p.at_site(side, target))
            .min_by(|a, b| {
                (side * a.center.dot(m) - s_r * R)
                    .abs()
                    .total_cmp(&(side * b.center.dot(m) - s_r * R).abs())
            })
    };
    if let (1, Some(l), Some(r)) = (ncomp, near(-1.), near(1.)) {
        let span = between(&net, &posts, target);
        let (l, r) = span
            .as_ref()
            .map_or((l, r), |s| (&posts[s.left], &posts[s.right]));
        println!(
            " spacing={:.3} lengths={:.3}/{:.3} sag={}",
            (r.center - l.center).dot(m),
            l.length,
            r.length,
            measured(span.map(|s| s.sag))
        );
        Some(net)
    } else {
        println!(" expired");
        None
    }
}

fn drive(captured: &DislocationNet, s_r: f64, sign: i32, tau: f64, p: &SimParams) -> (usize, f64) {
    let mut net = captured.clone();
    let mut mobility = Mobility::default();
    mobility.sample(&net, tau, p);
    let first = between(&net, &attached_posts(&net), Some(s_r * R));
    let (mut sag, mut arc) = first.as_ref().map_or((0., 0.), |s| (s.sag, s.arc));
    let mut had_span = first.is_some();
    let mut previous = net.clone();
    let mut emissions = 0;
    let mut max_free = 0;
    let mut loops_max = 0;
    let mut old_loops = 0;
    let mut first_emission = None;
    let mut sites_end = 2;
    let m = normal().cross(A.to_cartesian());
    let mut last_lengths = first.as_ref().map_or((0., 0.), |s| {
        let posts = attached_posts(&net);
        (posts[s.left].length, posts[s.right].length)
    });
    let mut last_span = first.as_ref().map(|_| net.time);
    let mut max_volume_error = 0.0_f64;
    for _ in 0..2 {
        let obs = evolve(&mut net, tau, 5500., p, 16., |n, s| {
            let posts = attached_posts(n);
            let span = between(n, &posts, None);
            mobility.sample(n, tau, p);
            sites_end = residual_sites(s, &posts);
            if let Some(span) = &span {
                sag = sag.max(span.sag);
                arc = arc.max(span.arc);
                last_lengths = (posts[span.left].length, posts[span.right].length);
                last_span = Some(n.time);
            }
            if had_span != span.is_some() {
                if let Some(before) = between(&previous, &attached_posts(&previous), None) {
                    if let Some((gap, cosine)) = outer_gap(&previous, &before) {
                        println!(
                            "  prior t={:.3} central_outer_gap={gap:.3} tangent_cos={cosine:.3}",
                            previous.time
                        );
                    }
                }
                let remaining: Vec<_> = posts
                    .iter()
                    .map(|p| format!("({:.3},{:.3})", p.center.dot(m), p.length))
                    .collect();
                println!(
                    "  span={} t={:.3} sites={sites_end} last_lengths={:.3}/{:.3} \
                          posts=[{}] C={} contacts={}",
                    span.is_some(),
                    n.time,
                    last_lengths.0,
                    last_lengths.1,
                    remaining.join(","),
                    s.components,
                    n.collision_merges
                );
            }
            had_span = span.is_some();
            previous.clone_from(n);
            let areas = free_loop_areas(n, s);
            max_free = max_free.max(areas.len());
            if sites_end == 2 {
                loops_max = loops_max.max(areas.len());
            }
            if sites_end == 2 && areas.len() > old_loops {
                emissions += areas.len() - old_loops;
                first_emission.get_or_insert(n.time);
                println!(
                    "  detached t={:.3} areas={areas:?} C={}",
                    n.time, s.components
                );
            }
            if areas.len() != old_loops && sites_end < 2 {
                println!(
                    "  free t={:.3} areas={areas:?} residual_sites={sites_end} C={}",
                    n.time, s.components
                );
            }
            old_loops = areas.len();
            // The original gate has disassembled when all three mobile circuits are free again.
            s.simple == 3 && s.components == 3 && s.j100 == 0. && !areas.is_empty()
        });
        max_volume_error = max_volume_error.max(obs.peak_volume_error);
        // Give a surviving source a second full hold after its first emission.
        if emissions != 1 || sites_end != 2 {
            break;
        }
    }
    let end = state(&net);
    println!(
        "drive s={s_r} sign={sign} tau={tau:.3} threshold={} t={:.3} sag={sag:.3} arc={arc:.3} \
              last_span={} sites_end={sites_end} C={} J_end={:.3} free_max={max_free} \
              coexisting_max={loops_max} emissions={emissions} first={} pk_max={:.6} \
              v_perp={:.3e} rank_min={:?} dOmega={max_volume_error:.2e}",
        p.peierls_junction_100,
        net.time,
        measured(last_span),
        end.components,
        end.j100,
        measured(first_emission),
        mobility.pk,
        mobility.transverse_speed,
        mobility.min_plane_rank
    );
    (emissions, sag)
}

pub(super) fn railgun() {
    let locked = params();
    let mut captures = Vec::new();
    for s in [2.5, 3.5, 4.5] {
        for sign in [-1, 1] {
            for capture_tau in [0.010, 0.006] {
                if let Some(net) = capture(s, sign, capture_tau, &locked) {
                    captures.push((s, sign, capture_tau, net));
                    break;
                }
            }
        }
    }
    // Rank completed drives by detached loops and then by central-span bow.
    let mut best: Option<((usize, f64), f64, i32, f64, f64, &DislocationNet)> = None;
    for (s, sign, capture_tau, net) in &captures {
        for tau in [0.018, 0.024, 0.030] {
            let score = drive(net, *s, *sign, tau, &locked);
            if best.as_ref().is_none_or(|(prior, ..)| score > *prior) {
                best = Some((score, *s, *sign, *capture_tau, tau, net));
            }
        }
    }
    if let Some((_, s, sign, capture_tau, tau, locked_net)) = best {
        let finite = SimParams {
            peierls_junction_100: 0.05,
            ..locked
        };
        println!("finite hold from common capture");
        drive(locked_net, s, sign, tau, &finite);
        println!("finite capture from mobile inputs");
        if let Some(net) = capture(s, sign, capture_tau, &finite) {
            drive(&net, s, sign, tau, &finite);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_post_measurements_exclude_return_arm_and_incoming_gliders() {
        let mut net = DislocationNet::new();
        let u = A.to_cartesian();
        let m = normal().cross(u);
        let (left, right) = (-m * 20., m * 20.);
        let j = Vec3::Z * 4.;
        let depth = u * 100.;
        let plane = SlipPlane([1, -1, 0]);
        let nodes = net.add_closed_loop(
            &[
                left,
                -u * 3.,
                right,
                right + j,
                right + j + depth,
                left + j + depth,
                left + j,
            ],
            A,
            Some(plane),
        );
        // Each partner contributes B along an existing A edge, making one [200] post.
        let lock = SlipPlane([1, 1, 0]);
        for (i, k) in [(2, 3), (6, 0)] {
            let (a, b) = (nodes[i], nodes[k]);
            let c = net.alloc_node(net.node(b).pos + B.to_cartesian() * 8.);
            let d = net.alloc_node(net.node(a).pos + B.to_cartesian() * 8.);
            net.connect(a, b, B, lock);
            net.connect(b, c, B, lock);
            net.connect(c, d, B, lock);
            net.connect(d, a, B, lock);
            net.bisect_segment(a, b, 0.5).unwrap();
        }
        net.check_invariants().unwrap();
        let posts = attached_posts(&net);
        assert_eq!(posts.len(), 2);
        assert_eq!(residual_sites(&state(&net), &posts), 2);
        assert!(posts.iter().all(|p| (p.length - 4.).abs() < 1e-10));
        let span = between(&net, &posts, Some(20.)).unwrap();
        assert!((span.sag - 3.).abs() < 1e-10);

        assert!(free_loop_areas(&net, &state(&net)).is_empty());
        net.append_network(&build_prismatic_hexagon(normal() * 20., B, R, -1));
        net.append_network(&rectangular_carrier(normal() * 10., 1., 2.));
        net.append_network(&rectangular_carrier(m * 80., 1., 2.));
        let areas = free_loop_areas(&net, &state(&net));
        assert_eq!(areas.len(), 1);
        assert!((areas[0] - 4. * R * R).abs() < 1e-9);
        // Separate one-sided complexes and free loops coexist without leaving a gate.
        let mut split = DislocationNet::new();
        for side in [-1., 1.] {
            let mut copy = net.clone();
            for node in copy.nodes.iter_mut().flatten() {
                node.pos += m * (side * 200.);
            }
            split.append_network(&copy);
        }
        let pieces = state(&split);
        assert_eq!(free_loop_areas(&split, &pieces).len(), 2);
        assert_eq!(residual_sites(&pieces, &attached_posts(&split)), 1);
    }
}
