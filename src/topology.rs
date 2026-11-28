//! Topological analysis of 3D dislocation networks:
//! - Exact piecewise-linear Gauss linking numbers on disjoint closed curves
//! - Binding graph `B_{r_bind}(G)` (preventing passive radiation from bridging active complexes)
//! - Canonical topological skeleton `Skel(P)` with gauge-invariant oriented loop moments and arc lengths
//! - Exact graph + linking + span + arc-length isomorphism `P_1 ~= P_2`

use std::collections::{HashMap, HashSet, VecDeque};

use crate::crystal::{Burgers, OhOp, SlipPlane};
use crate::network::{DislocationNet, SegmentRecord};
use crate::vec3::{Mat3, segment_closest_points, Vec3};

#[inline]
fn triangle_solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let la = a.norm();
    let lb = b.norm();
    let lc = c.norm();
    let denom = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
    let numer = a.dot(b.cross(c));
    2.0 * numer.atan2(denom)
}

/// Exact integer Gauss linking number `Lk(A, B)` of two strictly disjoint closed polygonal curves in R^3.
/// Returns `0` if the two curves intersect or share a segment closer than `1e-6`.
pub fn gauss_linking_number(cycle_a: &[Vec3], cycle_b: &[Vec3]) -> i32 {
    if cycle_a.len() < 3 || cycle_b.len() < 3 {
        return 0;
    }
    let m = cycle_a.len();
    let n = cycle_b.len();
    let mut total_omega = 0.0f64;
    for i in 0..m {
        let p0 = cycle_a[i];
        let p1 = cycle_a[(i + 1) % m];
        for j in 0..n {
            let q0 = cycle_b[j];
            let q1 = cycle_b[(j + 1) % n];
            let (_, _, d) = segment_closest_points(p0, p1, q0, q1);
            if d < 1e-6 {
                return 0;
            }
            let r00 = p0 - q0;
            let r10 = p1 - q0;
            let r11 = p1 - q1;
            let r01 = p0 - q1;
            total_omega +=
                triangle_solid_angle(r00, r10, r11) + triangle_solid_angle(r00, r11, r01);
        }
    }
    (-total_omega / (4.0 * std::f64::consts::PI)).round() as i32
}

/// Fundamental cycle basis of a connected component of `net`, represented as ordered vertex polygons.
pub fn fundamental_cycles(net: &DislocationNet, comp_nodes: &[usize]) -> Vec<Vec<Vec3>> {
    if comp_nodes.is_empty() {
        return Vec::new();
    }
    let node_set: HashSet<usize> = comp_nodes.iter().copied().collect();
    let mut parent: HashMap<usize, Option<usize>> = HashMap::new();
    let mut depth: HashMap<usize, usize> = HashMap::new();
    let mut tree_edges: HashSet<(usize, usize)> = HashSet::new();

    for &start in comp_nodes {
        if parent.contains_key(&start) {
            continue;
        }
        parent.insert(start, None);
        depth.insert(start, 0);
        let mut q = VecDeque::new();
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let du = depth[&u];
            for arm in &net.node(u).arms {
                if !node_set.contains(&arm.to) {
                    continue;
                }
                if !parent.contains_key(&arm.to) {
                    parent.insert(arm.to, Some(u));
                    depth.insert(arm.to, du + 1);
                    tree_edges.insert((u.min(arm.to), u.max(arm.to)));
                    q.push_back(arm.to);
                }
            }
        }
    }

    let mut cycles = Vec::new();
    for &u in comp_nodes {
        for arm in &net.node(u).arms {
            let v = arm.to;
            if u >= v || !node_set.contains(&v) || tree_edges.contains(&(u, v)) {
                continue;
            }
            let mut path_u = vec![u];
            let mut path_v = vec![v];
            let mut cu = u;
            let mut cv = v;
            while depth[&cu] > depth[&cv] {
                cu = parent[&cu].unwrap();
                path_u.push(cu);
            }
            while depth[&cv] > depth[&cu] {
                cv = parent[&cv].unwrap();
                path_v.push(cv);
            }
            while cu != cv {
                cu = parent[&cu].unwrap();
                cv = parent[&cv].unwrap();
                path_u.push(cu);
                path_v.push(cv);
            }
            path_v.pop();
            path_v.reverse();
            path_u.extend(path_v);
            if path_u.len() >= 3 {
                cycles.push(path_u.into_iter().map(|id| net.node(id).pos).collect());
            }
        }
    }
    cycles
}

#[derive(Clone, Debug)]
pub struct SkeletonBranch {
    pub from: usize,
    pub to: usize,
    pub b: Burgers,
    pub plane: SlipPlane,
    pub span: Vec3,
    pub arc_len: f64,
    pub is_closed_loop: bool,
    /// Gauge-invariant plastic slip-moment tensor `b_cart ⊗ A` (`A = 1/2 ∮ (x - x0) × dx`) for closed loops;
    /// invariant under cyclic vertex relabeling AND simultaneous `(traversal, b)` reversal!
    pub loop_moment: Mat3,
}

#[derive(Clone, Debug)]
pub struct PatternSkeleton {
    pub node_ids: Vec<usize>,
    pub centroid: Vec3,
    pub vertex_positions: Vec<Vec3>,
    pub vertex_degrees: Vec<usize>,
    pub branches: Vec<SkeletonBranch>,
    /// Number of pairwise-linked disjoint component pairs (`|Lk| >= 1`) inside this complex.
    pub linked_component_pairs: usize,
    pub cycle_link_signature: Vec<i32>,
    pub total_length: f64,
    pub is_passive_radiation: bool,
}

#[derive(Clone, Debug)]
pub struct PatternMatch {
    pub oh_op: OhOp,
    pub max_rel_span_err: f64,
}

fn is_raw_comp_passive_planar_loop(net: &DislocationNet, comp: &[usize]) -> bool {
    comp.iter().all(|&id| !net.is_physical_or_corner_node(id))
}

/// Partitions `net` into localized dislocation complexes via `B_{r_bind}(G)` (REPLICATION.md §3.1).
/// Passive unpinned single-plane loops bind to another component ONLY via topological catenation (`|Lk| >= 1`),
/// never by transient proximity `d <= r_bind`, preventing escaping radiation from bridging active sources.
pub fn extract_patterns(net: &DislocationNet, r_bind: f64) -> Vec<PatternSkeleton> {
    let all_ids = net.active_node_ids();
    if all_ids.is_empty() {
        return Vec::new();
    }

    let mut visited = HashSet::new();
    let mut raw_comps: Vec<Vec<usize>> = Vec::new();
    for id in all_ids {
        if visited.contains(&id) {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        visited.insert(id);
        q.push_back(id);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for a in &net.node(u).arms {
                if visited.insert(a.to) {
                    q.push_back(a.to);
                }
            }
        }
        raw_comps.push(comp);
    }

    let m = raw_comps.len();
    let comp_passive: Vec<bool> = raw_comps
        .iter()
        .map(|c| is_raw_comp_passive_planar_loop(net, c))
        .collect();
    let comp_cycles: Vec<Vec<Vec<Vec3>>> = raw_comps
        .iter()
        .map(|c| fundamental_cycles(net, c))
        .collect();
    let comp_segs: Vec<Vec<SegmentRecord>> = raw_comps
        .iter()
        .map(|c| {
            let set: HashSet<usize> = c.iter().copied().collect();
            net.segments()
                .into_iter()
                .filter(|s| set.contains(&s.u) && set.contains(&s.v))
                .collect()
        })
        .collect();

    let mut bind_adj: Vec<Vec<usize>> = vec![Vec::new(); m];
    let mut comp_pair_lk: HashMap<(usize, usize), i32> = HashMap::new();

    for a in 0..m {
        for b in (a + 1)..m {
            // Disjoint component Gauss linking check (exact topological invariant!)
            let mut max_lk = 0i32;
            for ca in &comp_cycles[a] {
                for cb in &comp_cycles[b] {
                    let lk = gauss_linking_number(ca, cb).abs();
                    if lk > max_lk {
                        max_lk = lk;
                    }
                }
            }
            if max_lk > 0 {
                comp_pair_lk.insert((a, b), max_lk);
            }

            let mut bound = max_lk > 0;
            // Elastic distance binding ONLY between two active (non-passive) components!
            if !bound && !comp_passive[a] && !comp_passive[b] {
                'dist_loop: for sa in &comp_segs[a] {
                    let pa = net.node(sa.u).pos;
                    let qa = net.node(sa.v).pos;
                    for sb in &comp_segs[b] {
                        let pb = net.node(sb.u).pos;
                        let qb = net.node(sb.v).pos;
                        let (_, _, d) = segment_closest_points(pa, qa, pb, qb);
                        if d <= r_bind {
                            bound = true;
                            break 'dist_loop;
                        }
                    }
                }
            }
            if bound {
                bind_adj[a].push(b);
                bind_adj[b].push(a);
            }
        }
    }

    let mut b_vis = vec![false; m];
    let mut patterns = Vec::new();
    for start in 0..m {
        if b_vis[start] {
            continue;
        }
        b_vis[start] = true;
        let mut group_comp_indices = Vec::new();
        let mut group_nodes = Vec::new();
        let mut q = VecDeque::new();
        q.push_back(start);
        while let Some(c_idx) = q.pop_front() {
            group_comp_indices.push(c_idx);
            group_nodes.extend_from_slice(&raw_comps[c_idx]);
            for &nbr in &bind_adj[c_idx] {
                if !b_vis[nbr] {
                    b_vis[nbr] = true;
                    q.push_back(nbr);
                }
            }
        }

        let mut link_sig = Vec::new();
        for i in 0..group_comp_indices.len() {
            for j in (i + 1)..group_comp_indices.len() {
                let ca = group_comp_indices[i].min(group_comp_indices[j]);
                let cb = group_comp_indices[i].max(group_comp_indices[j]);
                if let Some(&lk) = comp_pair_lk.get(&(ca, cb)) {
                    link_sig.push(lk);
                }
            }
        }
        link_sig.sort_unstable();
        patterns.push(build_skeleton(net, group_nodes, link_sig));
    }
    patterns
}

fn polygon_area_vector(pts: &[Vec3]) -> Vec3 {
    if pts.len() < 3 {
        return Vec3::ZERO;
    }
    let origin = pts[0];
    let mut area2 = Vec3::ZERO;
    for i in 1..(pts.len() - 1) {
        area2 += (pts[i] - origin).cross(pts[i + 1] - origin);
    }
    area2 * 0.5
}

fn build_skeleton(
    net: &DislocationNet,
    mut node_ids: Vec<usize>,
    cycle_link_signature: Vec<i32>,
) -> PatternSkeleton {
    node_ids.sort_unstable();
    let node_set: HashSet<usize> = node_ids.iter().copied().collect();

    let mut weighted_pos = Vec3::ZERO;
    let mut total_length = 0.0f64;
    for &u in &node_ids {
        for arm in &net.node(u).arms {
            if u < arm.to && node_set.contains(&arm.to) {
                let pu = net.node(u).pos;
                let pv = net.node(arm.to).pos;
                let l = (pv - pu).norm();
                weighted_pos += (pu + pv) * (0.5 * l);
                total_length += l;
            }
        }
    }
    let centroid = if total_length > 1e-12 {
        weighted_pos / total_length
    } else {
        net.node(node_ids[0]).pos
    };

    let mut phys_map: HashMap<usize, usize> = HashMap::new();
    let mut vertex_positions = Vec::new();
    let mut vertex_degrees = Vec::new();
    for &id in &node_ids {
        if net.is_physical_or_corner_node(id) {
            let v_idx = vertex_positions.len();
            phys_map.insert(id, v_idx);
            vertex_positions.push(net.node(id).pos);
            vertex_degrees.push(net.node(id).arms.len());
        }
    }

    let mut visited_half_edges: HashSet<(usize, usize)> = HashSet::new();
    let mut branches = Vec::new();

    for (&u_id, &u_vidx) in &phys_map {
        for arm in &net.node(u_id).arms {
            if visited_half_edges.contains(&(u_id, arm.to)) {
                continue;
            }
            let b_chain = arm.b;
            let plane_chain = arm.plane;
            let mut chain_pts = vec![net.node(u_id).pos, net.node(arm.to).pos];
            let mut arc_len = (net.node(arm.to).pos - net.node(u_id).pos).norm();
            visited_half_edges.insert((u_id, arm.to));
            visited_half_edges.insert((arm.to, u_id));

            let mut prev = u_id;
            let mut curr = arm.to;
            while !phys_map.contains_key(&curr) {
                let next_arm = net
                    .node(curr)
                    .arms
                    .iter()
                    .find(|a| a.to != prev)
                    .expect("degree-2 chain continues");
                chain_pts.push(net.node(next_arm.to).pos);
                arc_len += (net.node(next_arm.to).pos - net.node(curr).pos).norm();
                visited_half_edges.insert((curr, next_arm.to));
                visited_half_edges.insert((next_arm.to, curr));
                prev = curr;
                curr = next_arm.to;
            }
            let w_vidx = phys_map[&curr];
            let is_closed = u_vidx == w_vidx;
            let loop_moment = if is_closed {
                chain_pts.pop();
                let area = polygon_area_vector(&chain_pts);
                Mat3::outer(b_chain.to_cartesian(), area)
            } else {
                Mat3::ZERO
            };

            let (from, to, b_canon, span) = if u_vidx <= w_vidx {
                (
                    u_vidx,
                    w_vidx,
                    b_chain,
                    vertex_positions[w_vidx] - vertex_positions[u_vidx],
                )
            } else {
                (
                    w_vidx,
                    u_vidx,
                    b_chain.neg(),
                    vertex_positions[u_vidx] - vertex_positions[w_vidx],
                )
            };
            branches.push(SkeletonBranch {
                from,
                to,
                b: b_canon,
                plane: plane_chain,
                span,
                arc_len,
                is_closed_loop: is_closed,
                loop_moment,
            });
        }
    }

    // Vertex-free smooth planar loops
    for &start in &node_ids {
        for arm in &net.node(start).arms {
            if visited_half_edges.contains(&(start, arm.to)) {
                continue;
            }
            let mut loop_pts = vec![net.node(start).pos];
            let mut arc_len = (net.node(arm.to).pos - net.node(start).pos).norm();
            visited_half_edges.insert((start, arm.to));
            visited_half_edges.insert((arm.to, start));
            let mut prev = start;
            let mut curr = arm.to;
            while curr != start {
                loop_pts.push(net.node(curr).pos);
                let next_arm = net.node(curr).arms.iter().find(|a| a.to != prev).unwrap();
                arc_len += (net.node(next_arm.to).pos - net.node(curr).pos).norm();
                visited_half_edges.insert((curr, next_arm.to));
                visited_half_edges.insert((next_arm.to, curr));
                prev = curr;
                curr = next_arm.to;
            }
            // Gauge-invariant slip-moment tensor `b ⊗ A` (independent of starting vertex AND cycle reversal!)
            let area = polygon_area_vector(&loop_pts);
            let loop_moment = Mat3::outer(arm.b.to_cartesian(), area);
            let loop_centroid = loop_pts.iter().copied().fold(Vec3::ZERO, |a, b| a + b)
                / (loop_pts.len() as f64);

            let v_dummy = vertex_positions.len();
            vertex_positions.push(loop_centroid);
            vertex_degrees.push(2);
            branches.push(SkeletonBranch {
                from: v_dummy,
                to: v_dummy,
                b: if arm.b < arm.b.neg() {
                    arm.b.neg()
                } else {
                    arm.b
                },
                plane: arm.plane,
                span: area,
                arc_len,
                is_closed_loop: true,
                loop_moment,
            });
        }
    }

    let linked_component_pairs = cycle_link_signature.len();
    let is_passive_radiation = branches.len() == 1
        && branches[0].is_closed_loop
        && vertex_degrees == vec![2]
        && cycle_link_signature.is_empty();

    PatternSkeleton {
        node_ids,
        centroid,
        vertex_positions,
        vertex_degrees,
        branches,
        linked_component_pairs,
        cycle_link_signature,
        total_length,
        is_passive_radiation,
    }
}

/// Checks whether `p1 ~=_{eps} p2` under a single global rigid translation (plus optional `O_h` operation),
/// comparing physical vertex positions, branch `(b, plane)` labels, branch spans, branch arc lengths,
/// and gauge-invariant oriented loop slip-moments `b ⊗ A`.
pub fn match_patterns(
    p1: &PatternSkeleton,
    p2: &PatternSkeleton,
    eps: f64,
    allow_oh: bool,
) -> Option<PatternMatch> {
    if p1.vertex_positions.len() != p2.vertex_positions.len()
        || p1.branches.len() != p2.branches.len()
        || p1.cycle_link_signature != p2.cycle_link_signature
    {
        return None;
    }
    let mut d1 = p1.vertex_degrees.clone();
    let mut d2 = p2.vertex_degrees.clone();
    d1.sort_unstable();
    d2.sort_unstable();
    if d1 != d2 {
        return None;
    }

    let ops = if allow_oh {
        OhOp::all_48()
    } else {
        vec![OhOp::IDENTITY]
    };

    let nv = p1.vertex_positions.len();
    let mut best: Option<PatternMatch> = None;

    for g in ops {
        let mut map = vec![usize::MAX; nv];
        let mut used = vec![false; nv];
        if let Some(err) = backtrack_iso(0, p1, p2, &g, eps, &mut map, &mut used, 0.0) {
            if best.as_ref().map_or(true, |b| err < b.max_rel_span_err) {
                best = Some(PatternMatch {
                    oh_op: g,
                    max_rel_span_err: err,
                });
            }
        }
    }
    best
}

#[inline]
fn sym_rel_err(v1: Vec3, v2: Vec3) -> f64 {
    (v1 - v2).norm() / v1.norm().max(v2.norm()).max(1.0)
}

#[inline]
fn sym_scalar_err(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.max(b).max(1.0)
}

#[allow(clippy::too_many_arguments)]
fn backtrack_iso(
    v_idx: usize,
    p1: &PatternSkeleton,
    p2: &PatternSkeleton,
    g: &OhOp,
    eps: f64,
    map: &mut [usize],
    used: &mut [bool],
    cur_err: f64,
) -> Option<f64> {
    let nv = p1.vertex_positions.len();
    if v_idx == nv {
        // 1. Check global rigid-translation consistency across ALL vertices (including multi-component assemblies!)
        let mut max_err = cur_err;
        if nv >= 2 {
            let scale = p1
                .total_length
                .max(p2.total_length)
                .max(1.0)
                / (nv as f64).max(2.0);
            let ref_shift = p2.vertex_positions[map[0]] - g.apply_vec3(p1.vertex_positions[0]);
            for i in 1..nv {
                let shift_i = p2.vertex_positions[map[i]] - g.apply_vec3(p1.vertex_positions[i]);
                let pos_err = (shift_i - ref_shift).norm() / scale;
                if pos_err > eps {
                    return None;
                }
                max_err = max_err.max(pos_err);
            }
        }

        // 2. Match all branches (backtracking over parallel/closed branches sharing vertices)
        let mut b2_used = vec![false; p2.branches.len()];
        return match_branches_recursive(0, p1, p2, g, map, eps, &mut b2_used, max_err);
    }

    let deg1 = p1.vertex_degrees[v_idx];
    let mut best_sub: Option<f64> = None;

    for cand in 0..nv {
        if used[cand] || p2.vertex_degrees[cand] != deg1 {
            continue;
        }
        let mut ok = true;
        let mut step_err = cur_err;
        for br1 in &p1.branches {
            let (other1, dir_sign) = if br1.from == v_idx && br1.to < v_idx {
                (br1.to, 1.0)
            } else if br1.to == v_idx && br1.from < v_idx {
                (br1.from, -1.0)
            } else {
                continue;
            };
            let other2 = map[other1];
            // Under improper rotation `det(g) == -1`, axial/circuit convention multiplies `b` by `det(g)`
            let raw_b = if dir_sign > 0.0 { br1.b } else { br1.b.neg() };
            let g_b = if g.det > 0 {
                raw_b.apply_oh(g)
            } else {
                raw_b.apply_oh(g).neg()
            };
            let g_plane = br1.plane.apply_oh(g);
            let g_span = g.apply_vec3(br1.span * dir_sign);

            let has_edge = p2.branches.iter().any(|br2| {
                if br2.plane != g_plane || br2.is_closed_loop {
                    return false;
                }
                let e_len = sym_scalar_err(br1.arc_len, br2.arc_len);
                let e_span = if br2.from == cand && br2.to == other2 && br2.b == g_b {
                    sym_rel_err(g_span, br2.span)
                } else if br2.from == other2 && br2.to == cand && br2.b == g_b.neg() {
                    sym_rel_err(g_span, -br2.span)
                } else {
                    return false;
                };
                let rel = e_span.max(e_len);
                if rel <= eps {
                    step_err = step_err.max(rel);
                    true
                } else {
                    false
                }
            });
            if !has_edge {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }

        map[v_idx] = cand;
        used[cand] = true;
        if let Some(res_err) = backtrack_iso(v_idx + 1, p1, p2, g, eps, map, used, step_err) {
            if best_sub.map_or(true, |b| res_err < b) {
                best_sub = Some(res_err);
                if res_err < 1e-3 {
                    used[cand] = false;
                    map[v_idx] = usize::MAX;
                    return best_sub;
                }
            }
        }
        used[cand] = false;
        map[v_idx] = usize::MAX;
    }
    best_sub
}

#[allow(clippy::too_many_arguments)]
fn match_branches_recursive(
    b_idx: usize,
    p1: &PatternSkeleton,
    p2: &PatternSkeleton,
    g: &OhOp,
    map: &[usize],
    eps: f64,
    b2_used: &mut [bool],
    cur_err: f64,
) -> Option<f64> {
    if b_idx == p1.branches.len() {
        return Some(cur_err);
    }
    let br1 = &p1.branches[b_idx];
    let u2 = map[br1.from];
    let w2 = map[br1.to];
    let g_b = if g.det > 0 {
        br1.b.apply_oh(g)
    } else {
        br1.b.apply_oh(g).neg()
    };
    let g_plane = br1.plane.apply_oh(g);
    let g_span = g.apply_vec3(br1.span);
    // Notice `b` (pseudo/circuit-transformed by det(g)) and `A = 1/2 ∮ x × dx` (axial vector, also * det(g))
    // have `det(g)^2 = +1`, so `b ⊗ A` transforms simply as `R M R^T`!
    let g_moment = g.apply_mat3(br1.loop_moment);

    let mut best: Option<f64> = None;
    for j in 0..p2.branches.len() {
        if b2_used[j] {
            continue;
        }
        let br2 = &p2.branches[j];
        if br2.is_closed_loop != br1.is_closed_loop || br2.plane != g_plane {
            continue;
        }
        let e_len = sym_scalar_err(br1.arc_len, br2.arc_len);
        let err = if br1.is_closed_loop {
            if br2.from != u2 {
                continue;
            }
            if br2.b != g_b && br2.b != g_b.neg() {
                continue;
            }
            let m_denom = g_moment
                .frobenius_norm()
                .max(br2.loop_moment.frobenius_norm())
                .max(1.0);
            let e_mom = (g_moment - br2.loop_moment).frobenius_norm() / m_denom;
            e_len.max(e_mom)
        } else if br2.from == u2 && br2.to == w2 && br2.b == g_b {
            e_len.max(sym_rel_err(g_span, br2.span))
        } else if br2.from == w2 && br2.to == u2 && br2.b == g_b.neg() {
            e_len.max(sym_rel_err(g_span, -br2.span))
        } else {
            continue;
        };

        if err <= eps {
            b2_used[j] = true;
            if let Some(sub) =
                match_branches_recursive(b_idx + 1, p1, p2, g, map, eps, b2_used, cur_err.max(err))
            {
                if best.map_or(true, |b| sub < b) {
                    best = Some(sub);
                }
            }
            b2_used[j] = false;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gauss_linking_hopf_and_unlinked() {
        let n = 16;
        let mut c1 = Vec::new();
        let mut c2_linked = Vec::new();
        let mut c2_unlinked = Vec::new();
        for k in 0..n {
            let th = 2.0 * std::f64::consts::PI * (k as f64) / (n as f64);
            c1.push(Vec3::new(10.0 * th.cos(), 10.0 * th.sin(), 0.0));
            c2_linked.push(Vec3::new(10.0 + 10.0 * th.cos(), 0.0, 10.0 * th.sin()));
            c2_unlinked.push(Vec3::new(25.0 + 10.0 * th.cos(), 0.0, 10.0 * th.sin()));
        }
        assert_eq!(gauss_linking_number(&c1, &c2_linked).abs(), 1);
        assert_eq!(gauss_linking_number(&c1, &c2_unlinked), 0);

        let mut c2_rev = c2_linked.clone();
        c2_rev.reverse();
        assert_eq!(
            gauss_linking_number(&c1, &c2_linked),
            -gauss_linking_number(&c1, &c2_rev)
        );
    }

    #[test]
    fn opposite_burgers_loops_do_not_falsely_match() {
        let pts = vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(40.0, 0.0, 0.0),
            Vec3::new(40.0, 40.0, 0.0),
            Vec3::new(0.0, 40.0, 0.0),
        ];
        let mut n1 = DislocationNet::new();
        n1.add_closed_loop(&pts, Burgers::B111_PPP, Some(SlipPlane::canonical([0, 0, 0])));
        let mut n2 = DislocationNet::new();
        // Same vertex order, opposite Burgers vector => opposite slip-moment tensor `b ⊗ A`!
        n2.add_closed_loop(
            &pts,
            Burgers::B111_PPP.neg(),
            Some(SlipPlane::canonical([0, 0, 0])),
        );
        let p1 = &extract_patterns(&n1, 50.0)[0];
        let p2 = &extract_patterns(&n2, 50.0)[0];
        assert!(match_patterns(p1, p2, 0.25, false).is_none());

        // Cyclic shift of vertices with SAME `(traversal, b)` MUST match with ~0 error!
        let pts_rot = vec![pts[1], pts[2], pts[3], pts[0]];
        let mut n3 = DislocationNet::new();
        n3.add_closed_loop(
            &pts_rot,
            Burgers::B111_PPP,
            Some(SlipPlane::canonical([0, 0, 0])),
        );
        let p3 = &extract_patterns(&n3, 50.0)[0];
        let m = match_patterns(p1, p3, 0.05, false).expect("cyclically shifted loop matches");
        assert!(m.max_rel_span_err < 1e-12);
    }
}
