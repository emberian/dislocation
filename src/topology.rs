//! Topological analysis of 3D dislocation networks:
//! - Exact piecewise-linear Gauss linking numbers (Van Oosterom & Strackee solid-angle theorem)
//! - Binding graph `B_{r_bind}(G)` combining topological catenation and elastic capture distance
//! - Canonical topological skeleton `Skel(P)` modulo degree-2 discretization nodes
//! - Exact graph + linking + span isomorphism `P_1 ~= P_2` (translational and `O_h` crystallographic)

use std::collections::{HashMap, HashSet, VecDeque};

use crate::crystal::{Burgers, OhOp, SlipPlane};
use crate::network::{DislocationNet, SegmentRecord};
use crate::vec3::{segment_closest_points, Vec3};

/// Exact signed solid angle `omega(a, b, c) in (-2 pi, 2 pi)` of spherical triangle `(a/||a||, b/||b||, c/||c||)`
/// using Van Oosterom & Strackee (1983).
#[inline]
fn triangle_solid_angle(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let la = a.norm();
    let lb = b.norm();
    let lc = c.norm();
    let denom = la * lb * lc + a.dot(b) * lc + b.dot(c) * la + c.dot(a) * lb;
    let numer = a.dot(b.cross(c));
    2.0 * numer.atan2(denom)
}

/// Exact integer Gauss linking number `Lk(A, B)` of two non-intersecting closed polygonal curves in R^3.
pub fn gauss_linking_number(cycle_a: &[Vec3], cycle_b: &[Vec3]) -> i32 {
    if cycle_a.len() < 3 || cycle_b.len() < 3 {
        return 0;
    }
    let mut total_omega = 0.0f64;
    let m = cycle_a.len();
    let n = cycle_b.len();
    for i in 0..m {
        let p0 = cycle_a[i];
        let p1 = cycle_a[(i + 1) % m];
        for j in 0..n {
            let q0 = cycle_b[j];
            let q1 = cycle_b[(j + 1) % n];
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
            if u >= v || !node_set.contains(&v) {
                continue;
            }
            if tree_edges.contains(&(u, v)) {
                continue;
            }
            // Non-tree chord (u, v): trace paths back to lowest common ancestor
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
            // Combine `u -> ... -> lca` and `lca -> ... -> v`
            path_v.pop(); // drop duplicate lca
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
    /// Endpoint indices in `Skeleton.vertices` (`None` if vertex-free smooth closed loop).
    pub from: usize,
    pub to: usize,
    pub b: Burgers,
    pub plane: SlipPlane,
    /// End-to-end span `pos[to] - pos[from]` (or principal diameter vector for closed loops).
    pub span: Vec3,
    pub arc_len: f64,
    pub is_closed_loop: bool,
}

#[derive(Clone, Debug)]
pub struct PatternSkeleton {
    pub node_ids: Vec<usize>,
    pub centroid: Vec3,
    /// Physical vertices: junction nodes (`deg >= 3`) and plane-change corner nodes (`deg == 2`, `plane1 != plane2`).
    pub vertex_positions: Vec<Vec3>,
    pub vertex_degrees: Vec<usize>,
    pub branches: Vec<SkeletonBranch>,
    /// Sorted non-zero absolute linking numbers among fundamental cycles in this pattern.
    pub cycle_link_signature: Vec<i32>,
    pub total_length: f64,
    pub is_passive_radiation: bool,
}

#[derive(Clone, Debug)]
pub struct PatternMatch {
    pub oh_op: OhOp,
    pub max_rel_span_err: f64,
}

/// Partitions `net` into localized dislocation complexes via the binding graph `B_{r_bind}(G)`
/// (REPLICATION.md §3.1) and extracts each complex's canonical skeleton `Skel(P)`.
pub fn extract_patterns(net: &DislocationNet, r_bind: f64) -> Vec<PatternSkeleton> {
    let all_ids = net.active_node_ids();
    if all_ids.is_empty() {
        return Vec::new();
    }

    // 1. Connected components of the raw dislocation graph G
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

    // 2. Build binding graph B_{r_bind}(G): link C_a and C_b iff |Lk| >= 1 OR dist(C_a, C_b) <= r_bind
    let mut bind_adj: Vec<Vec<usize>> = vec![Vec::new(); m];
    for a in 0..m {
        for b in (a + 1)..m {
            let mut bound = false;
            // Distance check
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
            // Gauss linking check (catenated loops remain bound at arbitrary diameter > r_bind!)
            if !bound {
                'lk_loop: for ca in &comp_cycles[a] {
                    for cb in &comp_cycles[b] {
                        if gauss_linking_number(ca, cb) != 0 {
                            bound = true;
                            break 'lk_loop;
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

    // 3. Connected components of B_{r_bind}(G) -> candidate complexes
    let mut b_vis = vec![false; m];
    let mut patterns = Vec::new();
    for start in 0..m {
        if b_vis[start] {
            continue;
        }
        b_vis[start] = true;
        let mut group_nodes = Vec::new();
        let mut group_cycles = Vec::new();
        let mut q = VecDeque::new();
        q.push_back(start);
        while let Some(c_idx) = q.pop_front() {
            group_nodes.extend_from_slice(&raw_comps[c_idx]);
            group_cycles.extend(comp_cycles[c_idx].clone());
            for &nbr in &bind_adj[c_idx] {
                if !b_vis[nbr] {
                    b_vis[nbr] = true;
                    q.push_back(nbr);
                }
            }
        }
        patterns.push(build_skeleton(net, group_nodes, &group_cycles));
    }
    patterns
}

fn is_physical_vertex(net: &DislocationNet, id: usize) -> bool {
    let arms = &net.node(id).arms;
    if arms.len() != 2 {
        return true;
    }
    // Plane-change corner (superjog corner!) or Burgers change
    arms[0].plane != arms[1].plane || !arms[0].b.add(arms[1].b).is_zero()
}

fn build_skeleton(
    net: &DislocationNet,
    mut node_ids: Vec<usize>,
    cycles: &[Vec<Vec3>],
) -> PatternSkeleton {
    node_ids.sort_unstable();
    let node_set: HashSet<usize> = node_ids.iter().copied().collect();

    // Length-weighted centroid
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

    // Identify physical vertices V*
    let mut phys_map: HashMap<usize, usize> = HashMap::new();
    let mut vertex_positions = Vec::new();
    let mut vertex_degrees = Vec::new();
    for &id in &node_ids {
        if is_physical_vertex(net, id) {
            let v_idx = vertex_positions.len();
            phys_map.insert(id, v_idx);
            vertex_positions.push(net.node(id).pos);
            vertex_degrees.push(net.node(id).arms.len());
        }
    }

    // Trace maximal branches between V* vertices (plus any vertex-free pure planar loops)
    let mut visited_half_edges: HashSet<(usize, usize)> = HashSet::new();
    let mut branches = Vec::new();

    for (&u_id, &u_vidx) in &phys_map {
        for arm in &net.node(u_id).arms {
            if visited_half_edges.contains(&(u_id, arm.to)) {
                continue;
            }
            let b_chain = arm.b;
            let plane_chain = arm.plane;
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
                arc_len += (net.node(next_arm.to).pos - net.node(curr).pos).norm();
                visited_half_edges.insert((curr, next_arm.to));
                visited_half_edges.insert((next_arm.to, curr));
                prev = curr;
                curr = next_arm.to;
            }
            let w_vidx = phys_map[&curr];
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
                is_closed_loop: from == to,
            });
        }
    }

    // Any remaining unvisited edges belong to vertex-free smooth planar loops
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
            // Diameter vector of loop
            let mut max_d2 = 0.0f64;
            let mut diam = Vec3::ZERO;
            for i in 0..loop_pts.len() {
                for j in (i + 1)..loop_pts.len() {
                    let d = loop_pts[j] - loop_pts[i];
                    if d.norm_sq() > max_d2 {
                        max_d2 = d.norm_sq();
                        diam = if d.x() > 0.0 || (d.x() == 0.0 && d.y() >= 0.0) {
                            d
                        } else {
                            -d
                        };
                    }
                }
            }
            let v_dummy = vertex_positions.len();
            vertex_positions.push(loop_pts[0]);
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
                span: diam,
                arc_len,
                is_closed_loop: true,
            });
        }
    }

    // Pairwise Gauss linking signature across fundamental cycles
    let mut cycle_link_signature = Vec::new();
    for i in 0..cycles.len() {
        for j in (i + 1)..cycles.len() {
            let lk = gauss_linking_number(&cycles[i], &cycles[j]).abs();
            if lk > 0 {
                cycle_link_signature.push(lk);
            }
        }
    }
    cycle_link_signature.sort_unstable();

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
        cycle_link_signature,
        total_length,
        is_passive_radiation,
    }
}

/// Checks whether two active pattern skeletons satisfy `P_1 ~=_{eps} P_2` (translational if `allow_oh = false`,
/// or modulo the cubic point group `O_h` if `allow_oh = true`), returning the best-matching `PatternMatch`.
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
        // Verify full multiset of branches under vertex bijection `map` and symmetry `g`
        let mut b2_used = vec![false; p2.branches.len()];
        let mut max_err = cur_err;
        for br1 in &p1.branches {
            let u2 = map[br1.from];
            let w2 = map[br1.to];
            let g_b = br1.b.apply_oh(g);
            let g_plane = br1.plane.apply_oh(g);
            let g_span = g.apply_vec3(br1.span);

            let mut best_j: Option<(usize, f64)> = None;
            for (j, br2) in p2.branches.iter().enumerate() {
                if b2_used[j] || br2.is_closed_loop != br1.is_closed_loop || br2.plane != g_plane {
                    continue;
                }
                let err = if br1.is_closed_loop {
                    if br2.from != u2 {
                        continue;
                    }
                    if br2.b != g_b && br2.b != g_b.neg() {
                        continue;
                    }
                    let e_len = (br2.arc_len - br1.arc_len).abs() / br1.arc_len.max(1.0);
                    let e_span = (br2.span - g_span)
                        .norm()
                        .min((br2.span + g_span).norm())
                        / br1.span.norm().max(1.0);
                    e_len.max(e_span)
                } else if br2.from == u2 && br2.to == w2 && br2.b == g_b {
                    (br2.span - g_span).norm() / br1.span.norm().max(1.0)
                } else if br2.from == w2 && br2.to == u2 && br2.b == g_b.neg() {
                    (-br2.span - g_span).norm() / br1.span.norm().max(1.0)
                } else {
                    continue;
                };

                if err <= eps && best_j.map_or(true, |bj| err < bj.1) {
                    best_j = Some((j, err));
                }
            }
            let (j_match, e_match) = best_j?;
            b2_used[j_match] = true;
            max_err = max_err.max(e_match);
        }
        return Some(max_err);
    }

    let deg1 = p1.vertex_degrees[v_idx];
    let mut best_sub: Option<f64> = None;

    for cand in 0..nv {
        if used[cand] || p2.vertex_degrees[cand] != deg1 {
            continue;
        }
        // Prune early using already-mapped neighbors of `v_idx`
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
            let g_b = if dir_sign > 0.0 {
                br1.b.apply_oh(g)
            } else {
                br1.b.neg().apply_oh(g)
            };
            let g_plane = br1.plane.apply_oh(g);
            let g_span = g.apply_vec3(br1.span * dir_sign);

            let has_edge = p2.branches.iter().any(|br2| {
                if br2.plane != g_plane || br2.is_closed_loop {
                    return false;
                }
                let rel = if br2.from == cand && br2.to == other2 && br2.b == g_b {
                    (br2.span - g_span).norm() / br1.span.norm().max(1.0)
                } else if br2.from == other2 && br2.to == cand && br2.b == g_b.neg() {
                    (-br2.span - g_span).norm() / br1.span.norm().max(1.0)
                } else {
                    return false;
                };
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

        // Reversing orientation flips sign of Lk
        let mut c2_rev = c2_linked.clone();
        c2_rev.reverse();
        assert_eq!(
            gauss_linking_number(&c1, &c2_linked),
            -gauss_linking_number(&c1, &c2_rev)
        );
    }
}
