//! 3D Nodal Discrete Dislocation Dynamics network, topological operators,
//! crystallographic subspace mobility, and discrete cross-slip.

use std::collections::HashMap;

use crate::crystal::{Burgers, SlipPlane};
use crate::elasticity::{
    segment_core_force_node_i, segment_elastic_self_force_node4, segment_pair_pk_forces,
    segment_stress_nonsingular, ElasticParams,
};
use crate::vec3::{
    nullspace_projector, project_point_onto_planes, segment_closest_points, Mat3, Vec3,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Arm {
    pub to: usize,
    /// Burgers vector `b_{self -> to}` in half-lattice integer units.
    pub b: Burgers,
    /// Crystallographic glide plane normal (or `UNCONSTRAINED`).
    pub plane: SlipPlane,
}

#[derive(Clone, Debug)]
pub struct Node {
    pub pos: Vec3,
    pub vel: Vec3,
    pub force: Vec3,
    pub arms: Vec<Arm>,
}

#[derive(Clone, Copy, Debug)]
pub struct SimParams {
    pub elastic: ElasticParams,
    /// Drag coefficient `B_g` for glissile `1/2<111>` edge/screw glide (`1.0` in dimensionless units).
    pub drag_glide: f64,
    /// Line-tangent redistribution drag `B_l << B_g`.
    pub drag_line: f64,
    /// Drag coefficient for `<100>` junction motion when unlocked.
    pub drag_junction_100: f64,
    /// Peierls lattice friction stress `tau_P` (units of `mu`) on screw-dominated `1/2<111>` segments.
    pub peierls_screw: f64,
    /// Peierls lattice friction stress `tau_P` (units of `mu`) on edge-dominated `1/2<111>` segments.
    pub peierls_edge: f64,
    /// Peierls / sessile locking threshold `tau_P` (units of `mu`) on `<100>` binary junctions.
    pub peierls_junction_100: f64,
    /// Core-energy prefactor for `<100>` junctions relative to `||b||^2` scaling (`1.0` => `4/3` of `1/2<111>`).
    pub core_factor_100: f64,
    /// Minimum segment length for discretization coarsening (units of `b`).
    pub l_min: f64,
    /// Maximum segment length for discretization bisection (units of `b`).
    pub l_max: f64,
    /// Core collision / annihilation capture radius `r_ann` (units of `b`).
    pub r_ann: f64,
    /// Enable discrete stress-resolved `{110}` screw cross-slip.
    pub enable_cross_slip: bool,
    /// Maximum angle (radians) from pure screw `t || b` eligible for cross-slip.
    pub cross_slip_angle_rad: f64,
    /// Minimum segment length eligible to nucleate a cross-slip superjog pair.
    pub cross_slip_min_len: f64,
    /// Minimum resolved shear stress `tau_cs` (units of `mu`) on target `{110}` plane to cross-slip.
    pub tau_cross_slip: f64,
    /// Fractional advantage required on target `{110}` plane over current plane (`> 0` prevents chatter).
    pub cross_slip_hysteresis: f64,
    /// Maximum nodal displacement per integration substep (`<= 0.25 * r_ann` prevents core pass-through).
    pub max_step_disp: f64,
}

impl Default for SimParams {
    fn default() -> Self {
        Self {
            elastic: ElasticParams::default(),
            drag_glide: 1.0,
            drag_line: 0.05,
            drag_junction_100: 50.0,
            peierls_screw: 2.0e-4,
            peierls_edge: 2.0e-4,
            peierls_junction_100: 2.5e-2,
            core_factor_100: 1.0,
            l_min: 12.0,
            l_max: 36.0,
            r_ann: 3.0,
            enable_cross_slip: true,
            cross_slip_angle_rad: 0.24, // ~13.8 deg
            cross_slip_min_len: 16.0,
            tau_cross_slip: 3.5e-3,
            cross_slip_hysteresis: 0.15,
            max_step_disp: 0.75,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct DislocationNet {
    pub nodes: Vec<Option<Node>>,
    free_ids: Vec<usize>,
    pub time: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct SegmentRecord {
    pub u: usize,
    pub v: usize,
    pub b: Burgers,
    pub plane: SlipPlane,
}

impl DislocationNet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn active_node_count(&self) -> usize {
        self.nodes.iter().filter(|n| n.is_some()).count()
    }

    pub fn active_node_ids(&self) -> Vec<usize> {
        self.nodes
            .iter()
            .enumerate()
            .filter_map(|(i, n)| n.as_ref().map(|_| i))
            .collect()
    }

    /// Returns each undirected segment once (`u < v`, with `b = b_{u -> v}`).
    pub fn segments(&self) -> Vec<SegmentRecord> {
        let mut out = Vec::new();
        for (u, slot) in self.nodes.iter().enumerate() {
            if let Some(node) = slot {
                for arm in &node.arms {
                    if u < arm.to {
                        out.push(SegmentRecord {
                            u,
                            v: arm.to,
                            b: arm.b,
                            plane: arm.plane,
                        });
                    }
                }
            }
        }
        out
    }

    pub fn total_line_length(&self) -> f64 {
        self.segments()
            .iter()
            .map(|s| (self.node(s.v).pos - self.node(s.u).pos).norm())
            .sum()
    }

    #[inline]
    pub fn node(&self, id: usize) -> &Node {
        self.nodes[id].as_ref().expect("inactive node id")
    }

    #[inline]
    pub fn node_mut(&mut self, id: usize) -> &mut Node {
        self.nodes[id].as_mut().expect("inactive node id")
    }

    pub fn alloc_node(&mut self, pos: Vec3) -> usize {
        let node = Node {
            pos,
            vel: Vec3::ZERO,
            force: Vec3::ZERO,
            arms: Vec::new(),
        };
        if let Some(id) = self.free_ids.pop() {
            self.nodes[id] = Some(node);
            id
        } else {
            let id = self.nodes.len();
            self.nodes.push(Some(node));
            id
        }
    }

    fn free_node(&mut self, id: usize) {
        if self.nodes[id].take().is_some() {
            self.free_ids.push(id);
        }
    }

    /// Adds or merges a directed dislocation connection `u -> v` with Burgers vector `b_uv` and `plane`.
    pub fn connect(&mut self, u: usize, v: usize, b_uv: Burgers, plane: SlipPlane) {
        if u == v || b_uv.is_zero() {
            return;
        }
        if let Some(existing_idx) = self.node(u).arms.iter().position(|a| a.to == v) {
            let sum_b = self.node(u).arms[existing_idx].b.add(b_uv);
            if sum_b.is_zero() {
                self.node_mut(u).arms.retain(|a| a.to != v);
                self.node_mut(v).arms.retain(|a| a.to != u);
            } else {
                let old_plane = self.node(u).arms[existing_idx].plane;
                let new_plane = if sum_b.can_glide_on(old_plane) && !old_plane.is_unconstrained() {
                    old_plane
                } else if sum_b.can_glide_on(plane) && !plane.is_unconstrained() {
                    plane
                } else {
                    let chord = self.node(v).pos - self.node(u).pos;
                    let inferred = SlipPlane::from_burgers_and_chord(sum_b, chord);
                    if sum_b.can_glide_on(inferred) {
                        inferred
                    } else {
                        SlipPlane::UNCONSTRAINED
                    }
                };
                for a in &mut self.node_mut(u).arms {
                    if a.to == v {
                        a.b = sum_b;
                        a.plane = new_plane;
                    }
                }
                for a in &mut self.node_mut(v).arms {
                    if a.to == u {
                        a.b = sum_b.neg();
                        a.plane = new_plane;
                    }
                }
            }
        } else {
            self.node_mut(u).arms.push(Arm {
                to: v,
                b: b_uv,
                plane,
            });
            self.node_mut(v).arms.push(Arm {
                to: u,
                b: b_uv.neg(),
                plane,
            });
        }
    }

    /// Adds a closed polygonal dislocation loop with constant Burgers vector `b` along `verts[0] -> verts[1] -> ... -> verts[0]`.
    pub fn add_closed_loop(
        &mut self,
        verts: &[Vec3],
        b: Burgers,
        plane_override: Option<SlipPlane>,
    ) -> Vec<usize> {
        assert!(verts.len() >= 3, "closed loop requires >= 3 vertices");
        let ids: Vec<usize> = verts.iter().map(|&p| self.alloc_node(p)).collect();
        for i in 0..ids.len() {
            let u = ids[i];
            let v = ids[(i + 1) % ids.len()];
            let chord = verts[(i + 1) % ids.len()] - verts[i];
            let plane = plane_override.unwrap_or_else(|| SlipPlane::from_burgers_and_chord(b, chord));
            self.connect(u, v, b, plane);
        }
        ids
    }

    /// Verifies all structural and crystallographic invariants of the network.
    pub fn check_invariants(&self) -> Result<(), String> {
        for (i, slot) in self.nodes.iter().enumerate() {
            let Some(node) = slot else { continue };
            if !node.pos.is_finite() {
                return Err(format!("node {} has non-finite position {:?}", i, node.pos));
            }
            if node.arms.len() < 2 {
                return Err(format!(
                    "node {} has degree {} (< 2: dangling dislocation forbidden)",
                    i,
                    node.arms.len()
                ));
            }
            let mut b_sum = Burgers::ZERO;
            for (idx, arm) in node.arms.iter().enumerate() {
                if arm.to == i {
                    return Err(format!("node {} has self-loop", i));
                }
                if arm.b.is_zero() {
                    return Err(format!("node {} -> {} has zero Burgers vector", i, arm.to));
                }
                if node.arms[idx + 1..].iter().any(|other| other.to == arm.to) {
                    return Err(format!("duplicate arm between {} and {}", i, arm.to));
                }
                let Some(nbr) = self.nodes.get(arm.to).and_then(|s| s.as_ref()) else {
                    return Err(format!("node {} points to inactive node {}", i, arm.to));
                };
                let Some(rev) = nbr.arms.iter().find(|a| a.to == i) else {
                    return Err(format!("missing reverse arm {} -> {}", arm.to, i));
                };
                if rev.b != arm.b.neg() {
                    return Err(format!(
                        "Burgers skew-symmetry violated on {} <-> {}: {:?} vs {:?}",
                        i, arm.to, arm.b, rev.b
                    ));
                }
                if rev.plane != arm.plane {
                    return Err(format!(
                        "plane mismatch on {} <-> {}: {:?} vs {:?}",
                        i, arm.to, arm.plane, rev.plane
                    ));
                }
                if !arm.b.can_glide_on(arm.plane) {
                    return Err(format!(
                        "arm {} -> {} Burgers {:?} not orthogonal to glide plane {:?}",
                        i, arm.to, arm.b, arm.plane
                    ));
                }
                b_sum = b_sum.add(arm.b);
            }
            if !b_sum.is_zero() {
                return Err(format!(
                    "Kirchhoff-Burgers conservation violated at node {}: sum = {:?}",
                    i, b_sum
                ));
            }
        }
        Ok(())
    }

    ///Bisects segment `u -> v` at `frac in (0, 1)`, returning the new degree-2 midpoint node id.
    pub fn bisect_segment(&mut self, u: usize, v: usize, frac: f64) -> Option<usize> {
        let arm = *self.node(u).arms.iter().find(|a| a.to == v)?;
        let pu = self.node(u).pos;
        let pv = self.node(v).pos;
        let pm = pu + (pv - pu) * frac;
        self.node_mut(u).arms.retain(|a| a.to != v);
        self.node_mut(v).arms.retain(|a| a.to != u);
        let m = self.alloc_node(pm);
        self.connect(u, m, arm.b, arm.plane);
        self.connect(m, v, arm.b, arm.plane);
        Some(m)
    }

    /// Merges node `remove` into `keep` at `new_pos` (`Mergenode` of Arsenlis et al. 2007, Fig. 7),
    /// automatically collapsing double connections and pruning any annihilated 0-arm nodes.
    pub fn merge_nodes(&mut self, keep: usize, remove: usize, new_pos: Vec3) -> Option<usize> {
        if keep == remove {
            if self.nodes.get(keep).and_then(|s| s.as_ref()).is_some() {
                self.node_mut(keep).pos = new_pos;
                return Some(keep);
            }
            return None;
        }
        if self.nodes.get(keep).and_then(|s| s.as_ref()).is_none()
            || self.nodes.get(remove).and_then(|s| s.as_ref()).is_none()
        {
            return None;
        }

        // 1. Delete any direct edge between `keep` and `remove`
        self.node_mut(keep).arms.retain(|a| a.to != remove);
        let rem_arms: Vec<Arm> = self
            .node(remove)
            .arms
            .iter()
            .copied()
            .filter(|a| a.to != keep)
            .collect();

        // 2. Detach `remove` from all its neighbors and reconnect them to `keep`
        for arm in &rem_arms {
            self.node_mut(arm.to).arms.retain(|a| a.to != remove);
        }
        self.free_node(remove);
        self.node_mut(keep).pos = new_pos;

        let mut check_empty = vec![keep];
        for arm in rem_arms {
            check_empty.push(arm.to);
            self.connect(keep, arm.to, arm.b, arm.plane);
        }

        for id in check_empty {
            if let Some(n) = self.nodes[id].as_ref() {
                if n.arms.is_empty() {
                    self.free_node(id);
                }
            }
        }

        if self.nodes[keep].is_some() {
            Some(keep)
        } else {
            None
        }
    }

    /// Computes internal elasticstress tensor at arbitrary spatial point `x` from the entire network.
    pub fn internal_stress_at(&self, x: Vec3, p: &ElasticParams) -> Mat3 {
        let mut s = Mat3::ZERO;
        for seg in self.segments() {
            let x1 = self.node(seg.u).pos;
            let x2 = self.node(seg.v).pos;
            s += segment_stress_nonsingular(x1, x2, seg.b.to_cartesian(), x, p);
        }
        s
    }

    /// Populates `node.force` and constrained `node.vel` for all active nodes under `sigma_ext`.
    pub fn compute_forces_and_velocities(&mut self, sigma_ext: Mat3, params: &SimParams) {
        for slot in &mut self.nodes {
            if let Some(n) = slot {
                n.force = Vec3::ZERO;
                n.vel = Vec3::ZERO;
            }
        }

        let segs = self.segments();
        let n_segs = segs.len();

        // 1. External Peach-Koehler, elastic self-force, and core line-tension forces per segment
        for s in &segs {
            let xu = self.node(s.u).pos;
            let xv = self.node(s.v).pos;
            let l_vec = xv - xu;
            let b_cart = s.b.to_cartesian();

            // Uniform external traction force: 1/2 [(sigma_ext · b) x (xv - xu)] on both endpoints
            let f_ext = sigma_ext.mul_vec(b_cart).cross(l_vec) * 0.5;

            // Non-singular elastic self-force (Appendix A.3)
            let f_self_v = segment_elastic_self_force_node4(xu, xv, b_cart, &params.elastic);
            let f_self_u = -f_self_v;

            // Core line-tension + orientation torque force (Eqs. 5-7)
            let cf = if s.b.is_junction_100() {
                params.core_factor_100
            } else {
                1.0
            };
            let f_core_u = segment_core_force_node_i(xu, xv, b_cart, cf, &params.elastic);
            let f_core_v = -f_core_u;

            self.node_mut(s.u).force += f_ext + f_self_u + f_core_u;
            self.node_mut(s.v).force += f_ext + f_self_v + f_core_v;
        }

        // 2. Pairwise segment-segment Peach-Koehler forces
        for a in 0..n_segs {
            let sa = segs[a];
            let xa1 = self.node(sa.u).pos;
            let xa2 = self.node(sa.v).pos;
            let ba = sa.b.to_cartesian();

            for b_idx in (a + 1)..n_segs {
                let sb = segs[b_idx];
                let xb1 = self.node(sb.u).pos;
                let xb2 = self.node(sb.v).pos;
                let bb = sb.b.to_cartesian();

                let (fa1, fa2) =
                    segment_pair_pk_forces(xa1, xa2, ba, xb1, xb2, bb, &params.elastic);
                let (fb1, fb2) =
                    segment_pair_pk_forces(xb1, xb2, bb, xa1, xa2, ba, &params.elastic);

                self.node_mut(sa.u).force += fa1;
                self.node_mut(sa.v).force += fa2;
                self.node_mut(sb.u).force += fb1;
                self.node_mut(sb.v).force += fb2;
            }
        }

        // 3. Constrained crystallographic glide projection + Peierls threshold mobility
        let ids = self.active_node_ids();
        for id in ids {
            let pos_i = self.node(id).pos;
            let raw_f = self.node(id).force;
            let arms = self.node(id).arms.clone();

            let mut normals: Vec<Vec3> = Vec::with_capacity(arms.len() + 2);
            let mut drag_sum = 0.0f64;
            let mut f_thresh = 0.0f64;

            for arm in &arms {
                let pos_j = self.node(arm.to).pos;
                let seg = pos_j - pos_i;
                let len = seg.norm().max(1e-6);
                let t = seg / len;
                let b_cart = arm.b.to_cartesian();
                let b_mag = b_cart.norm();

                if let Some(n) = arm.plane.unit_normal() {
                    normals.push(n);
                }

                if arm.b.is_junction_100() {
                    // Sessile <100> binary junction: transverse motion requires overcoming sessile core barrier;
                    // below `peierls_junction_100`, lock directions perpendicular to junction line `t`.
                    let f_perp_est = (raw_f - t * raw_f.dot(t)).norm() / len.max(params.elastic.a);
                    if f_perp_est < params.peierls_junction_100 * b_mag {
                        // Add two orthogonal normals perpendicular to `t` so motion is restricted along `t` (zipping/unzipping)
                        let ref_axis = if t.x().abs() < 0.8 { Vec3::X } else { Vec3::Y };
                        if let Some(n1) = t.cross(ref_axis).normalized() {
                            let n2 = t.cross(n1);
                            normals.push(n1);
                            normals.push(n2);
                        }
                        drag_sum += 0.5 * len * params.drag_glide;
                        f_thresh += 0.5 * len * b_mag * params.peierls_edge;
                    } else {
                        drag_sum += 0.5 * len * params.drag_junction_100;
                        f_thresh += 0.5 * len * b_mag * params.peierls_junction_100;
                    }
                } else {
                    let b_hat = b_cart / b_mag.max(1e-12);
                    let sin_char = t.cross(b_hat).norm().clamp(0.0, 1.0);
                    let cos_char = t.dot(b_hat).abs().clamp(0.0, 1.0);
                    let tau_p =
                        params.peierls_screw * cos_char * cos_char + params.peierls_edge * sin_char * sin_char;
                    drag_sum += 0.5 * len * params.drag_glide;
                    f_thresh += 0.5 * len * b_mag * tau_p;
                }
            }

            let (_rank, proj) = nullspace_projector(&normals);
            let f_proj = proj.mul_vec(raw_f);
            let f_mag = f_proj.norm();

            if f_mag > f_thresh && drag_sum > 1e-15 {
                // Separate purely tangential node redistribution on collinear degree-2 chains
                let v = f_proj * ((f_mag - f_thresh) / (f_mag * drag_sum));
                self.node_mut(id).vel = v;
            } else {
                self.node_mut(id).vel = Vec3::ZERO;
            }
        }
    }

    /// Adaptive mesh refinement and coarsening preserving exact crystallographic slip planes.
    pub fn remesh(&mut self, params: &SimParams) {
        // 1. Refine segments longer than `l_max`
        for _pass in 0..3 {
            let mut split_any = false;
            for seg in self.segments() {
                let len = (self.node(seg.v).pos - self.node(seg.u).pos).norm();
                if len > params.l_max {
                    self.bisect_segment(seg.u, seg.v, 0.5);
                    split_any = true;
                }
            }
            if !split_any {
                break;
            }
        }

        // 2. Coarsen short interior degree-2 nodes ONLY when both incident arms share the same `(b, plane)`
        let candidates = self.active_node_ids();
        for id in candidates {
            let Some(node) = self.nodes[id].as_ref() else {
                continue;
            };
            if node.arms.len() != 2 {
                continue;
            }
            let a0 = node.arms[0];
            let a1 = node.arms[1];
            // Same glide plane and collinear Burgers conservation (`a0.b + a1.b == 0`)
            if a0.plane != a1.plane || !a0.b.add(a1.b).is_zero() {
                continue;
            }
            let p_i = node.pos;
            let p_0 = self.node(a0.to).pos;
            let p_1 = self.node(a1.to).pos;
            let l0 = (p_0 - p_i).norm();
            let l1 = (p_1 - p_i).norm();
            let chord = (p_1 - p_0).norm();
            if l0.min(l1) < params.l_min && chord < 0.85 * params.l_max {
                // Check triangle altitude (chord deviation) < 0.35 * r_ann so curved bows aren't flattened
                let area2 = (p_0 - p_i).cross(p_1 - p_i).norm();
                let alt = area2 / chord.max(1e-6);
                if alt < 0.35 * params.r_ann {
                    let target = if l0 <= l1 { a0.to } else { a1.to };
                    let keep_pos = self.node(target).pos;
                    self.merge_nodes(target, id, keep_pos);
                }
            }
        }
    }

    /// Spatial-hash collision detection (`d_min <= r_ann`) and 4-node maximum-power-dissipation dissociation
    /// (Arsenlis et al. 2007, §§5.1-5.2), handling loop pinch-off, dipole annihilation, and `<100>` junction zipping.
    pub fn handle_collisions_and_dissociations(&mut self, sigma_ext: Mat3, params: &SimParams) {
        let cell_size = (2.0 * params.r_ann).max(4.0);

        for _iter in 0..6 {
            let segs = self.segments();
            if segs.len() < 2 {
                break;
            }

            // Build spatial hash of segment AABBs inflated by `r_ann`
            let mut grid: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
            for (idx, s) in segs.iter().enumerate() {
                let p = self.node(s.u).pos;
                let q = self.node(s.v).pos;
                let pad = params.r_ann;
                let min_c = [
                    ((p.x().min(q.x()) - pad) / cell_size).floor() as i32,
                    ((p.y().min(q.y()) - pad) / cell_size).floor() as i32,
                    ((p.z().min(q.z()) - pad) / cell_size).floor() as i32,
                ];
                let max_c = [
                    ((p.x().max(q.x()) + pad) / cell_size).floor() as i32,
                    ((p.y().max(q.y()) + pad) / cell_size).floor() as i32,
                    ((p.z().max(q.z()) + pad) / cell_size).floor() as i32,
                ];
                for cx in min_c[0]..=max_c[0] {
                    for cy in min_c[1]..=max_c[1] {
                        for cz in min_c[2]..=max_c[2] {
                            grid.entry((cx, cy, cz)).or_default().push(idx);
                        }
                    }
                }
            }

            // Find closest non-incident segment pair within `r_ann`
            let mut best_hit: Option<(usize, usize, f64, f64, f64)> = None;
            for bucket in grid.values() {
                for ii in 0..bucket.len() {
                    for jj in (ii + 1)..bucket.len() {
                        let a = bucket[ii].min(bucket[jj]);
                        let b = bucket[ii].max(bucket[jj]);
                        let sa = segs[a];
                        let sb = segs[b];
                        if sa.u == sb.u || sa.u == sb.v || sa.v == sb.u || sa.v == sb.v {
                            continue;
                        }
                        let pa = self.node(sa.u).pos;
                        let qa = self.node(sa.v).pos;
                        let pb = self.node(sb.u).pos;
                        let qb = self.node(sb.v).pos;
                        let (ua, ub, dist) = segment_closest_points(pa, qa, pb, qb);
                        if dist <= params.r_ann {
                            if best_hit.map_or(true, |h| dist < h.4) {
                                best_hit = Some((a, b, ua, ub, dist));
                            }
                        }
                    }
                }
            }

            let Some((a_idx, b_idx, ua, ub, _dist)) = best_hit else {
                // Also collapse hinged adjacent segments that folded within `r_ann` (zipping along junctions!)
                let mut zipped = false;
                let ids = self.active_node_ids();
                'hinge: for center in ids {
                    let Some(cn) = self.nodes[center].as_ref() else {
                        continue;
                    };
                    if cn.arms.len() < 3 {
                        continue;
                    }
                    let p0 = cn.pos;
                    let arms = cn.arms.clone();
                    for i in 0..arms.len() {
                        for j in (i + 1)..arms.len() {
                            let n1 = arms[i].to;
                            let n2 = arms[j].to;
                            if self.nodes[n1].is_none() || self.nodes[n2].is_none() {
                                continue;
                            }
                            let p1 = self.node(n1).pos;
                            let p2 = self.node(n2).pos;
                            let l1 = (p1 - p0).norm();
                            let l2 = (p2 - p0).norm();
                            if l1.min(l2) <= params.r_ann && (p1 - p2).norm() <= params.r_ann {
                                let mid = (p1 + p2) * 0.5;
                                let mut planes = Vec::new();
                                for &nid in &[n1, n2] {
                                    for a in &self.node(nid).arms {
                                        if let Some(nu) = a.plane.unit_normal() {
                                            planes.push((nu, self.node(nid).pos));
                                        }
                                    }
                                }
                                let x_coll = project_point_onto_planes(mid, &planes);
                                self.merge_nodes(n1, n2, x_coll);
                                zipped = true;
                                break 'hinge;
                            }
                        }
                    }
                }
                if !zipped {
                    break;
                } else {
                    continue;
                }
            };

            let sa = segs[a_idx];
            let sb = segs[b_idx];
            let pa = self.node(sa.u).pos;
            let qa = self.node(sa.v).pos;
            let pb = self.node(sb.u).pos;
            let qb = self.node(sb.v).pos;
            let la = (qa - pa).norm();
            let lb = (qb - pb).norm();

            let node_p = if ua * la <= 0.6 * params.r_ann {
                sa.u
            } else if (1.0 - ua) * la <= 0.6 * params.r_ann {
                sa.v
            } else {
                self.bisect_segment(sa.u, sa.v, ua).unwrap_or(sa.u)
            };

            let node_q = if ub * lb <= 0.6 * params.r_ann {
                sb.u
            } else if (1.0 - ub) * lb <= 0.6 * params.r_ann {
                sb.v
            } else {
                self.bisect_segment(sb.u, sb.v, ub).unwrap_or(sb.u)
            };

            if node_p == node_q
                || self.nodes[node_p].is_none()
                || self.nodes[node_q].is_none()
            {
                continue;
            }

            // Constrained merge position lying on the glide planes of all incident segments (Eq. in §5.1)
            let xp = self.node(node_p).pos;
            let xq = self.node(node_q).pos;
            let mut constraints = Vec::new();
            for a in &self.node(node_p).arms {
                if let Some(nu) = a.plane.unit_normal() {
                    constraints.push((nu, xp));
                }
            }
            for a in &self.node(node_q).arms {
                if let Some(nu) = a.plane.unit_normal() {
                    constraints.push((nu, xq));
                }
            }
            let x_coll = project_point_onto_planes((xp + xq) * 0.5, &constraints);
            self.merge_nodes(node_p, node_q, x_coll);
        }

        // Collapse any tiny residual segments (< 0.5 * r_ann) between physical nodes
        let short_segs: Vec<SegmentRecord> = self
            .segments()
            .into_iter()
            .filter(|s| (self.node(s.v).pos - self.node(s.u).pos).norm() < 0.5 * params.r_ann)
            .collect();
        for s in short_segs {
            if self.nodes[s.u].is_some() && self.nodes[s.v].is_some() {
                let xu = self.node(s.u).pos;
                let xv = self.node(s.v).pos;
                let mut constraints = Vec::new();
                for a in &self.node(s.u).arms {
                    if let Some(nu) = a.plane.unit_normal() {
                        constraints.push((nu, xu));
                    }
                }
                for a in &self.node(s.v).arms {
                    if let Some(nu) = a.plane.unit_normal() {
                        constraints.push((nu, xv));
                    }
                }
                let x_coll = project_point_onto_planes((xu + xv) * 0.5, &constraints);
                self.merge_nodes(s.u, s.v, x_coll);
            }
        }

        // 4-node dissociation by maximum power dissipation (Arsenlis et al. 2007, §5.2, Eqs. 30-35)
        self.dissociate_4nodes(sigma_ext, params);
    }

    fn dissociate_4nodes(&mut self, sigma_ext: Mat3, params: &SimParams) {
        self.compute_forces_and_velocities(sigma_ext, params);
        let four_nodes: Vec<usize> = self
            .active_node_ids()
            .into_iter()
            .filter(|&id| self.node(id).arms.len() == 4)
            .collect();

        let r_dis = 1.6 * params.r_ann;

        for nid in four_nodes {
            if self.nodes[nid].is_none() || self.node(nid).arms.len() != 4 {
                continue;
            }
            let base_snapshot = self.clone();
            let p_orig = self.node(nid).force.dot(self.node(nid).vel);
            let arms = self.node(nid).arms.clone();
            let x_i = self.node(nid).pos;

            // Three ways to partition 4 arms {0,1,2,3} into pairs: (0,1)|(2,3), (0,2)|(1,3), (0,3)|(1,2)
            let partitions = [([0usize, 1], [2usize, 3]), ([0, 2], [1, 3]), ([0, 3], [1, 2])];
            let mut best_gain = 0.0f64;
            let mut best_net: Option<DislocationNet> = None;

            for &(pair_p, pair_q) in &partitions {
                let b_p = arms[pair_p[0]].b.add(arms[pair_p[1]].b);
                // Reject unphysical super-Burgers junctions (`||b||^2 > 4/3 b^2`, i.e. norm_sq_thirds > 4)
                if b_p.norm_sq_thirds() > 4 {
                    continue;
                }

                // Stage 1: split at tiny trial separation along unconstrained pair forces to get V_P, V_Q
                let mut trial = base_snapshot.clone();
                let Some((id_p, id_q)) =
                    trial.split_4node_into_pair(nid, &arms, pair_p, pair_q, x_i, x_i)
                else {
                    continue;
                };
                // Displace slightly along allowed directions of P and Q so zero-length junction is well-defined
                trial.compute_forces_and_velocities(sigma_ext, params);
                let vp0 = trial.node(id_p).vel;
                let vq0 = trial.node(id_q).vel;
                let sp = vp0.norm();
                let sq = vq0.norm();
                if sp <= 1e-12 && sq <= 1e-12 {
                    continue;
                }

                let (xp, xq) = if b_p.is_zero() {
                    // Clean zero-Burgers reconnection (e.g., Frank-Read pinch-off!): separate both nodes by `r_dis / 2`
                    let dp = vp0.normalized().unwrap_or(Vec3::ZERO) * (0.65 * r_dis);
                    let dq = vq0.normalized().unwrap_or(Vec3::ZERO) * (0.65 * r_dis);
                    let mut xp_c = x_i + dp;
                    let mut xq_c = x_i + dq;
                    if (xp_c - xq_c).norm() < 1.15 * params.r_ann {
                        if let Some(rel) = (vp0 - vq0).normalized() {
                            xp_c = x_i + rel * (0.65 * r_dis);
                            xq_c = x_i - rel * (0.65 * r_dis);
                        }
                    }
                    // Project each node back onto its own pair of glide planes!
                    let cp: Vec<(Vec3, Vec3)> = [pair_p[0], pair_p[1]]
                        .iter()
                        .filter_map(|&k| arms[k].plane.unit_normal().map(|nu| (nu, x_i)))
                        .collect();
                    let cq: Vec<(Vec3, Vec3)> = [pair_q[0], pair_q[1]]
                        .iter()
                        .filter_map(|&k| arms[k].plane.unit_normal().map(|nu| (nu, x_i)))
                        .collect();
                    (
                        project_point_onto_planes(xp_c, &cp),
                        project_point_onto_planes(xq_c, &cq),
                    )
                } else {
                    // Junction segment `P -> Q` must lie along intersection of the glide planes if constrained
                    let (xp_c, xq_c) = if sp >= sq {
                        (x_i + vp0 * (r_dis / sp), x_i)
                    } else {
                        (x_i, x_i + vq0 * (r_dis / sq))
                    };
                    let cp: Vec<(Vec3, Vec3)> = [pair_p[0], pair_p[1]]
                        .iter()
                        .filter_map(|&k| arms[k].plane.unit_normal().map(|nu| (nu, x_i)))
                        .collect();
                    let cq: Vec<(Vec3, Vec3)> = [pair_q[0], pair_q[1]]
                        .iter()
                        .filter_map(|&k| arms[k].plane.unit_normal().map(|nu| (nu, x_i)))
                        .collect();
                    (
                        project_point_onto_planes(xp_c, &cp),
                        project_point_onto_planes(xq_c, &cq),
                    )
                };

                if (xp - xq).norm() <= params.r_ann {
                    continue;
                }

                let mut cand = base_snapshot.clone();
                let Some((cp_id, cq_id)) =
                    cand.split_4node_into_pair(nid, &arms, pair_p, pair_q, xp, xq)
                else {
                    continue;
                };
                if cand.check_invariants().is_err() {
                    continue;
                }
                cand.compute_forces_and_velocities(sigma_ext, params);
                let vp = cand.node(cp_id).vel;
                let vq = cand.node(cq_id).vel;
                let fp = cand.node(cp_id).force;
                let fq = cand.node(cq_id).force;
                let dv = vp - vq;
                let dx = xp - xq;
                let denom = dv.norm() * dx.norm();
                if denom <= 1e-15 {
                    continue;
                }
                let confidence = dv.dot(dx) / denom;
                if confidence <= 0.05 {
                    continue;
                }
                let gain = confidence * (fp.dot(vp) + fq.dot(vq)) - p_orig;
                if gain > best_gain {
                    best_gain = gain;
                    best_net = Some(cand);
                }
            }

            if let Some(updated) = best_net {
                *self = updated;
            }
        }
    }

    fn split_4node_into_pair(
        &mut self,
        nid: usize,
        arms: &[Arm],
        pair_p: [usize; 2],
        pair_q: [usize; 2],
        xp: Vec3,
        xq: Vec3,
    ) -> Option<(usize, usize)> {
        if self.nodes[nid].is_none() {
            return None;
        }
        // Detach all 4 arms of `nid`
        for a in arms {
            self.node_mut(a.to).arms.retain(|r| r.to != nid);
        }
        self.node_mut(nid).arms.clear();
        self.node_mut(nid).pos = xp;
        let id_p = nid;
        let id_q = self.alloc_node(xq);

        for &idx in &pair_p {
            self.connect(id_p, arms[idx].to, arms[idx].b, arms[idx].plane);
        }
        for &idx in &pair_q {
            self.connect(id_q, arms[idx].to, arms[idx].b, arms[idx].plane);
        }

        // Burgers conservation on P: sum_{pair_p} b_{P -> nbr} + b_{P -> Q} = 0  ==>  b_{P -> Q} = -sum_{pair_p} b
        let b_sum_p = arms[pair_p[0]].b.add(arms[pair_p[1]].b);
        let b_pq = b_sum_p.neg();
        if !b_pq.is_zero() {
            let chord = xq - xp;
            let junc_plane = if b_pq.is_junction_100() {
                SlipPlane::UNCONSTRAINED
            } else {
                SlipPlane::from_burgers_and_chord(b_pq, chord)
            };
            self.connect(id_p, id_q, b_pq, junc_plane);
        }

        Some((id_p, id_q))
    }

    /// Discrete crystallographic `{110}` screw cross-slip operator:
    /// When a glissile `1/2<111>` segment is aligned within `cross_slip_angle_rad` of its Burgers vector `b`
    /// and experiences a resolved Peach-Koehler glide force on a conjugate `{110}` plane `n'` exceeding both
    /// `tau_cross_slip * b` and `(1 + hysteresis)` times the current plane's glide force, extracts an exact
    /// pure-screw central subsegment `a -> c` (`pos[c] - pos[a] || b`) and switches its glide plane to `n'`,
    /// leaving exact in-plane bridge segments on the original plane so zero out-of-plane drift is introduced.
    pub fn apply_cross_slip(&mut self, sigma_ext: Mat3, params: &SimParams) -> usize {
        if !params.enable_cross_slip {
            return 0;
        }
        let sin_max = params.cross_slip_angle_rad.sin();
        let segs = self.segments();
        let mut events = 0usize;

        for s in segs {
            if !s.b.is_glissile_111() || s.plane.is_unconstrained() {
                continue;
            }
            if self.nodes[s.u].is_none() || self.nodes[s.v].is_none() {
                continue;
            }
            let xu = self.node(s.u).pos;
            let xv = self.node(s.v).pos;
            let seg = xv - xu;
            let len = seg.norm();
            if len < params.cross_slip_min_len {
                continue;
            }
            let t = seg / len;
            let b_cart = s.b.to_cartesian(); // unit length (1.0 b) for 1/2<111>
            let b_hat = b_cart.normalized().unwrap();
            let sin_angle = t.cross(b_hat).norm();
            if sin_angle > sin_max {
                continue;
            }

            // Evaluate total local stress (external + internal) at segment midpoint
            let mid = (xu + xv) * 0.5;
            let sig_tot = sigma_ext + self.internal_stress_at(mid, &params.elastic);
            let f_pk = sig_tot.mul_vec(b_cart).cross(t);

            let Some(n_cur) = s.plane.unit_normal() else {
                continue;
            };
            let m_cur = n_cur.cross(t).normalized().unwrap_or(Vec3::ZERO);
            let f_cur = f_pk.dot(m_cur).abs();

            let mut best_plane: Option<(SlipPlane, f64)> = None;
            for cand in s.b.slip_planes_110() {
                if cand == s.plane {
                    continue;
                }
                let Some(n_cand) = cand.unit_normal() else {
                    continue;
                };
                let m_cand = n_cand.cross(b_hat).normalized().unwrap_or(Vec3::ZERO);
                let f_cand = sig_tot.mul_vec(b_cart).cross(b_hat).dot(m_cand).abs();
                if f_cand > params.tau_cross_slip
                    && f_cand > (1.0 + params.cross_slip_hysteresis) * f_cur
                {
                    if best_plane.map_or(true, |bp| f_cand > bp.1) {
                        best_plane = Some((cand, f_cand));
                    }
                }
            }

            let Some((target_plane, _)) = best_plane else {
                continue;
            };

            // Decompose `seg = d_par * b_hat + d_perp` (both lie strictly in `s.plane` because `seg` and `b_hat` do!)
            let d_par = seg.dot(b_hat);
            let d_perp = seg - b_hat * d_par;
            if d_par.abs() < 0.75 * params.cross_slip_min_len {
                continue;
            }

            // Detach `u -> v` and insert exact pure-screw core `a -> c` on `target_plane`
            self.node_mut(s.u).arms.retain(|a| a.to != s.v);
            self.node_mut(s.v).arms.retain(|a| a.to != s.u);

            if d_perp.norm() < 1e-9 {
                // Already exact screw: switch plane directly and bisect so midpoint can bow on `target_plane`!
                self.connect(s.u, s.v, s.b, target_plane);
                self.bisect_segment(s.u, s.v, 0.5);
            } else {
                // Keep minimal in-plane jogs `u -> a` and `c -> v` on `s.plane`, pure-screw `a -> c` on `target_plane`
                let trim = 0.85;
                let screw_vec = b_hat * (d_par * trim);
                let bridge = (seg - screw_vec) * 0.5;
                let xa = xu + bridge;
                let xc = xv - bridge;
                let na = self.alloc_node(xa);
                let nc = self.alloc_node(xc);
                self.connect(s.u, na, s.b, s.plane);
                self.connect(na, nc, s.b, target_plane);
                self.connect(nc, s.v, s.b, s.plane);
                self.bisect_segment(na, nc, 0.5);
            }
            events += 1;
        }
        events
    }

    /// Advances the network by up to `dt_req` using a 2nd-order predictor-corrector (Heun/trapezoidal) step
    /// with displacement bounding (`max_i ||V_i|| dt <= max_step_disp`), followed by cross-slip, collisions,
    /// 4-node dissociations, and adaptive remeshing. Returns actual `dt` taken.
    pub fn step(&mut self, sigma_ext: Mat3, params: &SimParams, dt_req: f64) -> f64 {
        self.compute_forces_and_velocities(sigma_ext, params);
        let max_v = self
            .nodes
            .iter()
            .filter_map(|s| s.as_ref().map(|n| n.vel.norm()))
            .fold(0.0f64, f64::max);

        let dt = if max_v * dt_req > params.max_step_disp && max_v > 1e-15 {
            params.max_step_disp / max_v
        } else {
            dt_req
        };

        let ids = self.active_node_ids();
        let orig_pos: Vec<(usize, Vec3, Vec3)> = ids
            .iter()
            .map(|&id| (id, self.node(id).pos, self.node(id).vel))
            .collect();

        // Predictor
        for &(id, p0, v0) in &orig_pos {
            self.node_mut(id).pos = p0 + v0 * dt;
        }

        // Corrector (trapezoidal / Heun)
        self.compute_forces_and_velocities(sigma_ext, params);
        for &(id, p0, v0) in &orig_pos {
            let v1 = self.node(id).vel;
            self.node_mut(id).pos = p0 + (v0 + v1) * (0.5 * dt);
        }

        self.time += dt;
        self.apply_cross_slip(sigma_ext, params);
        self.handle_collisions_and_dissociations(sigma_ext, params);
        self.remesh(params);
        dt
    }
}
