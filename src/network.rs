//! 3D Nodal Discrete Dislocation Dynamics network, topological operators,
//! crystallographic subspace mobility, and coherent-chain screw cross-slip.

use std::collections::{HashMap, HashSet};

use crate::crystal::{Burgers, SlipPlane};
use crate::elasticity::{
    segment_core_force_node_i, segment_elastic_self_force_node4, segment_pair_pk_forces,
    segment_stress_nonsingular, ElasticParams,
};
use crate::vec3::{
    nullspace_projector, project_point_onto_planes_checked, segment_closest_points,
    swept_intersection, Mat3, Vec3,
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
    /// Transverse glide drag coefficient `B_g` for glissile `1/2<111>` motion (`1.0` in dimensionless units).
    pub drag_glide: f64,
    /// Tangential node-redistribution drag `B_l << B_g` along collinear degree-2 chains.
    pub drag_line: f64,
    /// Drag coefficient for `<100>` junction motion when unlocked above `peierls_junction_100`.
    pub drag_junction_100: f64,
    /// Peierls lattice friction stress `tau_P` (units of `mu`) on screw-dominated `1/2<111>` segments.
    pub peierls_screw: f64,
    /// Peierls lattice friction stress `tau_P` (units of `mu`) on edge-dominated `1/2<111>` segments.
    pub peierls_edge: f64,
    /// Sessile core unlocking threshold `tau_P` (units of `mu`) for transverse motion of `<100>` junctions.
    pub peierls_junction_100: f64,
    /// Core-energy prefactor for `<100>` junctions relative to `||b||^2` scaling (`1.0` => `4/3` of `1/2<111>`).
    pub core_factor_100: f64,
    /// Minimum segment length for discretization coarsening (units of `b`).
    pub l_min: f64,
    /// Maximum segment length for discretization bisection (units of `b`).
    pub l_max: f64,
    /// Core collision / annihilation capture radius `r_ann` (units of `b`).
    pub r_ann: f64,
    /// Enable discrete stress-resolved `{110}` screw cross-slip on coherent screw chains.
    pub enable_cross_slip: bool,
    /// Maximum angle (radians) from pure screw `t || b` eligible for cross-slip.
    pub cross_slip_angle_rad: f64,
    /// Minimum coherent screw projection length `|(x_end - x_start) · b_hat|` eligible to cross-slip.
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
            drag_line: 0.08,
            drag_junction_100: 50.0,
            peierls_screw: 2.0e-4,
            peierls_edge: 2.0e-4,
            peierls_junction_100: 2.5e-2,
            core_factor_100: 1.0,
            l_min: 12.0,
            l_max: 36.0,
            r_ann: 3.0,
            enable_cross_slip: true,
            cross_slip_angle_rad: 0.28, // ~16 deg
            cross_slip_min_len: 55.0,
            tau_cross_slip: 4.0e-3,
            cross_slip_hysteresis: 0.15,
            max_step_disp: 0.70,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct DislocationNet {
    pub nodes: Vec<Option<Node>>,
    free_ids: Vec<usize>,
    pub time: f64,
    /// Accepted non-incident strand contacts, including junctions that immediately dissociate.
    pub collision_merges: u64,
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

    #[inline]
    pub fn is_physical_or_corner_node(&self, id: usize) -> bool {
        let arms = &self.node(id).arms;
        if arms.len() != 2 {
            return true;
        }
        arms[0].plane != arms[1].plane || !arms[0].b.add(arms[1].b).is_zero()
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
                let chord = self.node(v).pos - self.node(u).pos;
                let plane_fits = |pl: SlipPlane| -> bool {
                    if pl.is_unconstrained() {
                        return false;
                    }
                    if !sum_b.can_glide_on(pl) {
                        return false;
                    }
                    pl.unit_normal()
                        .map_or(false, |nu| chord.dot(nu).abs() <= 1e-4 * chord.norm().max(1.0))
                };
                let new_plane = if plane_fits(old_plane) {
                    old_plane
                } else if plane_fits(plane) {
                    plane
                } else {
                    let inferred = SlipPlane::from_burgers_and_chord(sum_b, chord);
                    if plane_fits(inferred) {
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
            let plane =
                plane_override.unwrap_or_else(|| SlipPlane::from_burgers_and_chord(b, chord));
            self.connect(u, v, b, plane);
        }
        ids
    }

    /// Appends an independent copy of `other` into `self`, preserving all internal connectivity.
    pub fn append_network(&mut self, other: &DislocationNet) {
        let mut remap = HashMap::new();
        for id in other.active_node_ids() {
            let new_id = self.alloc_node(other.node(id).pos);
            remap.insert(id, new_id);
        }
        for s in other.segments() {
            self.connect(remap[&s.u], remap[&s.v], s.b, s.plane);
        }
    }

    /// Verifies all structural, Kirchhoff-Burgers, and geometric in-plane invariants of the network.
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
                if let Some(nu) = arm.plane.unit_normal() {
                    let chord = nbr.pos - node.pos;
                    let out_of_plane = chord.dot(nu).abs();
                    let tol = 1e-3 * chord.norm().max(1.0);
                    if out_of_plane > tol {
                        return Err(format!(
                            "segment {} -> {} drifted out of glide plane {:?}: |chord·n| = {:.4e} > {:.4e}",
                            i, arm.to, arm.plane, out_of_plane, tol
                        ));
                    }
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

    /// Check both the Frank bound and the prospective mobile product's glide plane.
    fn merge_has_forbidden_product(&self, keep: usize, remove: usize, at: Vec3) -> bool {
        for a_rem in &self.node(remove).arms {
            if a_rem.to == keep {
                continue;
            }
            if let Some(a_keep) = self.node(keep).arms.iter().find(|a| a.to == a_rem.to) {
                let sum = a_keep.b.add(a_rem.b);
                if Self::forbidden_product(sum, self.node(a_rem.to).pos - at) {
                    return true;
                }
            }
        }
        false
    }

    fn forbidden_product(b: Burgers, chord: Vec3) -> bool {
        b.norm_sq_thirds() > 4
            || (b.is_glissile_111()
                && !b.slip_planes_110().iter().any(|p| {
                    chord.dot(p.unit_normal().unwrap()).abs() <= 1e-8 * chord.norm().max(1.)
                }))
    }

    /// Bisects segment `u -> v` at `frac in (0, 1)`, returning the new degree-2 midpoint node id.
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

    /// Merges node `remove` into `keep` at `new_pos` (`Mergenode` of Arsenlis et al. 2007, Fig. 7).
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

        self.node_mut(keep).arms.retain(|a| a.to != remove);
        let rem_arms: Vec<Arm> = self
            .node(remove)
            .arms
            .iter()
            .copied()
            .filter(|a| a.to != keep)
            .collect();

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

    /// Computes internal elastic stress tensor at arbitrary spatial point `x` from the entire network.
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

        // 1. External Peach-Koehler, elastic self-force, and core line-tension/torque per segment
        for s in &segs {
            let xu = self.node(s.u).pos;
            let xv = self.node(s.v).pos;
            let l_vec = xv - xu;
            let b_cart = s.b.to_cartesian();

            let f_ext = sigma_ext.mul_vec(b_cart).cross(l_vec) * 0.5;
            let f_self_v = segment_elastic_self_force_node4(xu, xv, b_cart, &params.elastic);
            let f_self_u = -f_self_v;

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

        // 3. Constrained crystallographic glide projection + anisotropic line/glide drag + Peierls threshold
        let ids = self.active_node_ids();
        for id in ids {
            let pos_i = self.node(id).pos;
            let raw_f = self.node(id).force;
            let arms = self.node(id).arms.clone();

            let mut normals: Vec<Vec3> = Vec::with_capacity(arms.len() + 2);
            let mut drag_trans = 0.0f64;
            let mut drag_tang = 0.0f64;
            let mut f_thresh = 0.0f64;
            let mut avg_t = Vec3::ZERO;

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
                    // Evaluate sessile unlocking from segment's own local Peach-Koehler stress (invariant under bisection!)
                    let mid = (pos_i + pos_j) * 0.5;
                    let sig_loc = sigma_ext + self.internal_stress_at(mid, &params.elastic);
                    let f_pk_per_len = sig_loc.mul_vec(b_cart).cross(t).norm();
                    if f_pk_per_len < params.peierls_junction_100 * b_mag {
                        let ref_axis = if t.x().abs() < 0.8 { Vec3::X } else { Vec3::Y };
                        if let Some(n1) = t.cross(ref_axis).normalized() {
                            let n2 = t.cross(n1);
                            normals.push(n1);
                            normals.push(n2);
                        }
                        drag_trans += 0.5 * len * params.drag_glide;
                        drag_tang += 0.5 * len * params.drag_glide;
                        f_thresh += 0.5 * len * b_mag * params.peierls_edge;
                    } else {
                        drag_trans += 0.5 * len * params.drag_junction_100;
                        drag_tang += 0.5 * len * params.drag_glide;
                        f_thresh += 0.5 * len * b_mag * params.peierls_junction_100;
                    }
                } else {
                    let b_hat = b_cart / b_mag.max(1e-12);
                    let sin_char = t.cross(b_hat).norm().clamp(0.0, 1.0);
                    let cos_char = t.dot(b_hat).abs().clamp(0.0, 1.0);
                    let tau_p = params.peierls_screw * cos_char * cos_char
                        + params.peierls_edge * sin_char * sin_char;
                    drag_trans += 0.5 * len * params.drag_glide;
                    drag_tang += 0.5 * len * params.drag_line;
                    f_thresh += 0.5 * len * b_mag * tau_p;
                }
            }

            if arms.len() == 2 && arms[0].plane == arms[1].plane && arms[0].b.add(arms[1].b).is_zero() {
                let t0 = (self.node(arms[0].to).pos - pos_i).normalized().unwrap_or(Vec3::ZERO);
                let t1 = (pos_i - self.node(arms[1].to).pos).normalized().unwrap_or(Vec3::ZERO);
                avg_t = (t0 + t1).normalized().unwrap_or(Vec3::ZERO);
            }

            let (_rank, proj) = nullspace_projector(&normals);
            let f_proj = proj.mul_vec(raw_f);

            // Split projected force on smooth degree-2 nodes into tangential redistribution (`drag_line`, zero Peierls)
            // and transverse physical glide (`drag_glide`, subject to Peierls lattice friction `f_thresh`)!
            let f_tang_vec = avg_t * f_proj.dot(avg_t);
            let f_glide_vec = f_proj - f_tang_vec;
            let f_glide_mag = f_glide_vec.norm();

            let v_tang = if drag_tang > 1e-15 && avg_t.norm_sq() > 0.5 {
                proj.mul_vec(f_tang_vec / drag_tang)
            } else {
                Vec3::ZERO
            };

            let v_glide = if f_glide_mag > f_thresh && drag_trans > 1e-15 {
                f_glide_vec * ((f_glide_mag - f_thresh) / (f_glide_mag * drag_trans))
            } else {
                Vec3::ZERO
            };

            self.node_mut(id).vel = v_glide + v_tang;
        }
    }

    /// Adaptive mesh refinement and coarsening preserving exact crystallographic slip planes
    /// and guaranteeing every physical branch retains at least one mobile interior node.
    pub fn remesh(&mut self, params: &SimParams) {
        // 1. Refine segments longer than `l_max` (or physical-to-physical branches longer than `2.2 * r_ann`
        //    that have zero interior discretization nodes so they can bow!)
        for _pass in 0..3 {
            let mut split_any = false;
            for seg in self.segments() {
                let len = (self.node(seg.v).pos - self.node(seg.u).pos).norm();
                let both_phys = self.is_physical_or_corner_node(seg.u)
                    && self.is_physical_or_corner_node(seg.v);
                if len > params.l_max
                    || (both_phys
                        && seg.b.is_glissile_111()
                        && !seg.plane.is_unconstrained()
                        && len > (2.5 * params.r_ann).max(1.5 * params.l_min))
                {
                    self.bisect_segment(seg.u, seg.v, 0.5);
                    split_any = true;
                }
            }
            if !split_any {
                break;
            }
        }

        // 2. Coarsen short interior degree-2 nodes ONLY when at least one neighbor is also a smooth degree-2 node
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
            if a0.plane != a1.plane || !a0.b.add(a1.b).is_zero() {
                continue;
            }
            // Protect the last mobile interior node on any physical/corner-bounded branch!
            if self.is_physical_or_corner_node(a0.to) && self.is_physical_or_corner_node(a1.to) {
                continue;
            }
            let p_i = node.pos;
            let p_0 = self.node(a0.to).pos;
            let p_1 = self.node(a1.to).pos;
            let l0 = (p_0 - p_i).norm();
            let l1 = (p_1 - p_i).norm();
            let chord = (p_1 - p_0).norm();
            if l0.min(l1) < params.l_min && chord < 0.85 * params.l_max {
                let area2 = (p_0 - p_i).cross(p_1 - p_i).norm();
                let alt = area2 / chord.max(1e-6);
                if alt < 0.30 * params.r_ann {
                    let target = if !self.is_physical_or_corner_node(a0.to) && l0 <= l1 {
                        a0.to
                    } else if !self.is_physical_or_corner_node(a1.to) {
                        a1.to
                    } else {
                        a0.to
                    };
                    let keep_pos = self.node(target).pos;
                    let blocked = params.peierls_junction_100.is_infinite()
                        && a0.b.is_junction_100()
                        && (p_0 - p_i).cross(p_1 - p_i).norm() > 1e-9 * l0 * l1;
                    if !blocked && !self.merge_has_forbidden_product(target, id, keep_pos) {
                        self.merge_nodes(target, id, keep_pos);
                    }
                }
            }
        }
    }

    // A permanently sessile edge can grow or shrink at either tip. Topology
    // edits must respect the same fixed line as its continuous mobility.
    fn contact_constraints(
        &self,
        b: Burgers,
        plane: SlipPlane,
        p: Vec3,
        chord: Vec3,
        params: &SimParams,
    ) -> Vec<(Vec3, Vec3)> {
        if b.is_junction_100() && params.peierls_junction_100.is_infinite() {
            if let Some(t) = chord.normalized() {
                let axis = if t.x().abs() < 0.8 { Vec3::X } else { Vec3::Y };
                let n = t.cross(axis).normalized().unwrap();
                return vec![(n, p), (t.cross(n), p)];
            }
        }
        plane.unit_normal().map(|n| (n, p)).into_iter().collect()
    }

    fn arm_constraints(&self, id: usize, a: Arm, params: &SimParams) -> Vec<(Vec3, Vec3)> {
        let p = self.node(id).pos;
        self.contact_constraints(a.b, a.plane, p, self.node(a.to).pos - p, params)
    }

    fn collect_node_plane_constraints(&self, nid: usize, params: &SimParams) -> Vec<(Vec3, Vec3)> {
        self.node(nid)
            .arms
            .iter()
            .flat_map(|a| self.arm_constraints(nid, *a, params))
            .collect()
    }

    /// Spatial-hash collision detection (`d_min <= r_ann`) with strict glide-plane intersection verification
    /// and 4-node maximum-power-dissipation dissociation.
    pub fn handle_collisions_and_dissociations(&mut self, sigma_ext: Mat3, params: &SimParams) {
        let cell_size = (2.0 * params.r_ann).max(4.0);
        let mut merges = 0;
        loop {
            let segs = self.segments();
            if segs.len() < 2 {
                break;
            }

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

            let mut seen = HashSet::new();
            let mut hits = Vec::new();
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
                        if !seen.insert((a, b)) {
                            continue;
                        }
                        // Reject collisions that would only add into super-Burgers (`norm_sq_thirds > 4` for both signs)
                        if sa.b.add(sb.b).norm_sq_thirds() > 4
                            && sa.b.add(sb.b.neg()).norm_sq_thirds() > 4
                        {
                            continue;
                        }
                        let pa = self.node(sa.u).pos;
                        let qa = self.node(sa.v).pos;
                        let pb = self.node(sb.u).pos;
                        let qb = self.node(sb.v).pos;
                        let (ua, ub, dist) = segment_closest_points(pa, qa, pb, qb);
                        if dist <= params.r_ann && (merges < 8 || dist < 1e-8 * params.r_ann) {
                            hits.push((a, b, ua, ub, dist));
                        }
                    }
                }
            }

            hits.sort_unstable_by(|a, b| {
                a.4.total_cmp(&b.4).then(a.0.cmp(&b.0)).then(a.1.cmp(&b.1))
            });
            let merged = hits.into_iter().any(|(a, b, ua, ub, dist)| {
                self.merge_strand_contact(segs[a], segs[b], ua, ub, dist, params)
            });
            if merged {
                merges += 1;
                self.collision_merges += 1;
                continue;
            }
            if merges >= 8 {
                break;
            }
            {
                // Check hinged zipping at >=3-nodes
                let mut zipped = false;
                let ids = self.active_node_ids();
                'hinge: for center in ids {
                    let Some(cn) = self.nodes[center].as_ref() else {
                        continue;
                    };
                    if cn.arms.len() < 3 {
                        continue;
                    };
                    let p0 = cn.pos;
                    let arms = cn.arms.clone();
                    for i in 0..arms.len() {
                        for j in (i + 1)..arms.len() {
                            if arms[i].b.add(arms[j].b).norm_sq_thirds() > 4 {
                                continue;
                            }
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
                                let mut constraints =
                                    self.collect_node_plane_constraints(n1, params);
                                constraints.extend(self.collect_node_plane_constraints(n2, params));
                                if let Some(x_coll) = project_point_onto_planes_checked(
                                    (p1 + p2) * 0.5,
                                    &constraints,
                                    1.5 * params.r_ann,
                                ) {
                                    if (x_coll - p1).norm() <= 1.6 * params.r_ann
                                        && (x_coll - p2).norm() <= 1.6 * params.r_ann
                                        && !self.merge_has_forbidden_product(n1, n2, x_coll)
                                    {
                                        self.merge_nodes(n1, n2, x_coll);
                                        zipped = true;
                                        break 'hinge;
                                    }
                                }
                            }
                        }
                    }
                }
                if !zipped {
                    break;
                } else {
                    merges += 1;
                }
            }
        }

        // Live re-checked collapse of residual ultra-short segments (`< 0.45 * r_ann`)
        for _pass in 0..4 {
            let mut merged_short = false;
            for s in self.segments() {
                if self.nodes[s.u].is_none() || self.nodes[s.v].is_none() {
                    continue;
                }
                let xu = self.node(s.u).pos;
                let xv = self.node(s.v).pos;
                if (xv - xu).norm() < 0.45 * params.r_ann {
                    let mut constraints = self.collect_node_plane_constraints(s.u, params);
                    constraints.extend(self.collect_node_plane_constraints(s.v, params));
                    if let Some(x_coll) = project_point_onto_planes_checked(
                        (xu + xv) * 0.5,
                        &constraints,
                        1.5 * params.r_ann,
                    ) {
                        if !self.merge_has_forbidden_product(s.u, s.v, x_coll) {
                            self.merge_nodes(s.u, s.v, x_coll);
                            merged_short = true;
                            break;
                        }
                    }
                }
            }
            if !merged_short {
                break;
            }
        }

        self.dissociate_4nodes(sigma_ext, params);
    }

    fn merge_strand_contact(
        &mut self,
        sa: SegmentRecord,
        sb: SegmentRecord,
        ua: f64,
        ub: f64,
        dist: f64,
        params: &SimParams,
    ) -> bool {
        let r = params.r_ann;
        let hit = |s: SegmentRecord, t: f64| {
            let p = self.node(s.u).pos;
            let d = self.node(s.v).pos - p;
            let snap = if t * d.norm() <= 0.6 * r {
                Some(s.u)
            } else if (1. - t) * d.norm() <= 0.6 * r {
                Some(s.v)
            } else {
                None
            };
            (p + d * t, snap)
        };
        let (pa, end_a) = hit(sa, ua);
        let (pb, end_b) = hit(sb, ub);
        // An actual crossing may lie just inside a corner whose other plane
        // cannot contain the contact. Keep that corner and bisect its facet.
        let interior = |t: f64| t > 1e-10 && t < 1. - 1e-10;
        for (split_a, split_b) in [(false, false), (true, false), (false, true), (true, true)] {
            if (split_a || split_b) && dist > 1e-8 * r {
                break;
            }
            if split_a && (end_a.is_none() || !interior(ua))
                || split_b && (end_b.is_none() || !interior(ub))
            {
                continue;
            }
            let a = end_a.filter(|_| !split_a);
            let b = end_b.filter(|_| !split_b);
            let mut constraints = Vec::new();
            for (end, seg, p) in [(a, sa, pa), (b, sb, pb)] {
                if let Some(id) = end {
                    constraints.extend(self.collect_node_plane_constraints(id, params));
                } else {
                    constraints.extend(self.contact_constraints(
                        seg.b,
                        seg.plane,
                        p,
                        self.node(seg.v).pos - self.node(seg.u).pos,
                        params,
                    ));
                }
            }
            let Some(x) = project_point_onto_planes_checked((pa + pb) * 0.5, &constraints, 1.5 * r)
            else {
                continue;
            };
            if (x - a.map_or(pa, |i| self.node(i).pos)).norm() > 1.6 * r
                || (x - b.map_or(pb, |i| self.node(i).pos)).norm() > 1.6 * r
            {
                continue;
            }

            // Preflight a bisection's two prospective arms before mutating either strand.
            let arms = |end: Option<usize>, seg: SegmentRecord| -> Vec<(usize, Burgers)> {
                match end {
                    Some(i) => self.node(i).arms.iter().map(|a| (a.to, a.b)).collect(),
                    None => vec![(seg.u, seg.b.neg()), (seg.v, seg.b)],
                }
            };
            let at = x;
            let arms_a = arms(a, sa);
            let arms_b = arms(b, sb);
            if arms_a.iter().any(|(i, x)| {
                arms_b.iter().any(|(j, y)| {
                    i == j && Self::forbidden_product(x.add(*y), self.node(*i).pos - at)
                })
            }) {
                continue;
            }
            let p = a.unwrap_or_else(|| self.bisect_segment(sa.u, sa.v, ua).unwrap());
            let q = b.unwrap_or_else(|| self.bisect_segment(sb.u, sb.v, ub).unwrap());
            self.merge_nodes(p, q, x);
            return true;
        }
        false
    }

    /// Computes exact nodal `force` and constrained `vel` for a small subset `targets` of nodes in `O(|targets| * N_s)`.
    fn compute_subset_forces_and_velocities(
        &mut self,
        targets: &[usize],
        sigma_ext: Mat3,
        params: &SimParams,
    ) {
        let segs = self.segments();
        for &id in targets {
            if self.nodes.get(id).and_then(|s| s.as_ref()).is_none() {
                continue;
            }
            self.node_mut(id).force = Vec3::ZERO;
            self.node_mut(id).vel = Vec3::ZERO;
        }

        for s in &segs {
            let touch_u = targets.contains(&s.u);
            let touch_v = targets.contains(&s.v);
            if !touch_u && !touch_v {
                continue;
            }
            let xu = self.node(s.u).pos;
            let xv = self.node(s.v).pos;
            let l_vec = xv - xu;
            let b_cart = s.b.to_cartesian();

            let f_ext = sigma_ext.mul_vec(b_cart).cross(l_vec) * 0.5;
            let f_self_v = segment_elastic_self_force_node4(xu, xv, b_cart, &params.elastic);
            let f_self_u = -f_self_v;
            let cf = if s.b.is_junction_100() {
                params.core_factor_100
            } else {
                1.0
            };
            let f_core_u = segment_core_force_node_i(xu, xv, b_cart, cf, &params.elastic);
            let f_core_v = -f_core_u;

            if touch_u {
                self.node_mut(s.u).force += f_ext + f_self_u + f_core_u;
            }
            if touch_v {
                self.node_mut(s.v).force += f_ext + f_self_v + f_core_v;
            }

            for sb in &segs {
                if sb.u == s.u && sb.v == s.v {
                    continue;
                }
                let xb1 = self.node(sb.u).pos;
                let xb2 = self.node(sb.v).pos;
                let bb = sb.b.to_cartesian();
                let (fa1, fa2) = segment_pair_pk_forces(xu, xv, b_cart, xb1, xb2, bb, &params.elastic);
                if touch_u {
                    self.node_mut(s.u).force += fa1;
                }
                if touch_v {
                    self.node_mut(s.v).force += fa2;
                }
            }
        }

        for &id in targets {
            if self.nodes.get(id).and_then(|s| s.as_ref()).is_none() {
                continue;
            }
            self.apply_node_mobility(id, sigma_ext, params);
        }
    }

    fn apply_node_mobility(&mut self, id: usize, sigma_ext: Mat3, params: &SimParams) {
        let pos_i = self.node(id).pos;
        let raw_f = self.node(id).force;
        let arms = self.node(id).arms.clone();

        let mut normals: Vec<Vec3> = Vec::with_capacity(arms.len() + 2);
        let mut drag_trans = 0.0f64;
        let mut drag_tang = 0.0f64;
        let mut f_thresh = 0.0f64;
        let mut avg_t = Vec3::ZERO;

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
                let mid = (pos_i + pos_j) * 0.5;
                let sig_loc = sigma_ext + self.internal_stress_at(mid, &params.elastic);
                let f_pk_per_len = sig_loc.mul_vec(b_cart).cross(t).norm();
                if f_pk_per_len < params.peierls_junction_100 * b_mag {
                    let ref_axis = if t.x().abs() < 0.8 { Vec3::X } else { Vec3::Y };
                    if let Some(n1) = t.cross(ref_axis).normalized() {
                        let n2 = t.cross(n1);
                        normals.push(n1);
                        normals.push(n2);
                    }
                    drag_trans += 0.5 * len * params.drag_glide;
                    drag_tang += 0.5 * len * params.drag_glide;
                    f_thresh += 0.5 * len * b_mag * params.peierls_edge;
                } else {
                    drag_trans += 0.5 * len * params.drag_junction_100;
                    drag_tang += 0.5 * len * params.drag_glide;
                    f_thresh += 0.5 * len * b_mag * params.peierls_junction_100;
                }
            } else {
                let b_hat = b_cart / b_mag.max(1e-12);
                let sin_char = t.cross(b_hat).norm().clamp(0.0, 1.0);
                let cos_char = t.dot(b_hat).abs().clamp(0.0, 1.0);
                let tau_p = params.peierls_screw * cos_char * cos_char
                    + params.peierls_edge * sin_char * sin_char;
                drag_trans += 0.5 * len * params.drag_glide;
                drag_tang += 0.5 * len * params.drag_line;
                f_thresh += 0.5 * len * b_mag * tau_p;
            }
        }

        if arms.len() == 2 && arms[0].plane == arms[1].plane && arms[0].b.add(arms[1].b).is_zero()
        {
            let t0 = (self.node(arms[0].to).pos - pos_i)
                .normalized()
                .unwrap_or(Vec3::ZERO);
            let t1 = (pos_i - self.node(arms[1].to).pos)
                .normalized()
                .unwrap_or(Vec3::ZERO);
            avg_t = (t0 + t1).normalized().unwrap_or(Vec3::ZERO);
        }

        let (_rank, proj) = nullspace_projector(&normals);
        let f_proj = proj.mul_vec(raw_f);

        let f_tang_vec = avg_t * f_proj.dot(avg_t);
        let f_glide_vec = f_proj - f_tang_vec;
        let f_glide_mag = f_glide_vec.norm();

        let v_tang = if drag_tang > 1e-15 && avg_t.norm_sq() > 0.5 {
            proj.mul_vec(f_tang_vec / drag_tang)
        } else {
            Vec3::ZERO
        };

        let v_glide = if f_glide_mag > f_thresh && drag_trans > 1e-15 {
            f_glide_vec * ((f_glide_mag - f_thresh) / (f_glide_mag * drag_trans))
        } else {
            Vec3::ZERO
        };

        self.node_mut(id).vel = v_glide + v_tang;
    }

    fn dissociate_4nodes(&mut self, sigma_ext: Mat3, params: &SimParams) {
        let four_nodes: Vec<usize> = self
            .active_node_ids()
            .into_iter()
            .filter(|&id| self.node(id).arms.len() == 4)
            .collect();
        if four_nodes.is_empty() {
            return;
        }
        self.compute_subset_forces_and_velocities(&four_nodes, sigma_ext, params);

        let r_dis = 1.8 * params.r_ann;

        for nid in four_nodes {
            if self.nodes[nid].is_none() || self.node(nid).arms.len() != 4 {
                continue;
            }
            self.compute_subset_forces_and_velocities(&[nid], sigma_ext, params);
            let base_snapshot = self.clone();
            let p_orig = self.node(nid).force.dot(self.node(nid).vel);
            let arms = self.node(nid).arms.clone();
            let x_i = self.node(nid).pos;

            let partitions = [
                ([0usize, 1], [2usize, 3]),
                ([0, 2], [1, 3]),
                ([0, 3], [1, 2]),
            ];
            let mut best_gain = 0.0f64;
            let mut best_net: Option<DislocationNet> = None;

            for &(pair_p, pair_q) in &partitions {
                let b_p = arms[pair_p[0]].b.add(arms[pair_p[1]].b);
                if b_p.norm_sq_thirds() > 4 {
                    continue;
                }

                // Compute outward bisecting directions of each arm pair as geometric seed before force evaluation
                let dir_pair = |pair: [usize; 2]| -> Vec3 {
                    let u0 = (self.node(arms[pair[0]].to).pos - x_i)
                        .normalized()
                        .unwrap_or(Vec3::ZERO);
                    let u1 = (self.node(arms[pair[1]].to).pos - x_i)
                        .normalized()
                        .unwrap_or(Vec3::ZERO);
                    (u0 + u1).normalized().unwrap_or(Vec3::ZERO)
                };
                let seed_p = dir_pair(pair_p);
                let seed_q = dir_pair(pair_q);
                let sep_axis = (seed_p - seed_q)
                    .normalized()
                    .or_else(|| seed_p.normalized())
                    .unwrap_or(Vec3::X);

                let cp: Vec<(Vec3, Vec3)> = [pair_p[0], pair_p[1]]
                    .iter()
                    .flat_map(|&k| self.arm_constraints(nid, arms[k], params))
                    .collect();
                let cq: Vec<(Vec3, Vec3)> = [pair_q[0], pair_q[1]]
                    .iter()
                    .flat_map(|&k| self.arm_constraints(nid, arms[k], params))
                    .collect();

                let (xp, xq) = if b_p.is_zero() {
                    let Some(xp_c) = project_point_onto_planes_checked(
                        x_i + sep_axis * (0.75 * r_dis),
                        &cp,
                        2.0 * r_dis,
                    ) else {
                        continue;
                    };
                    let Some(xq_c) = project_point_onto_planes_checked(
                        x_i - sep_axis * (0.75 * r_dis),
                        &cq,
                        2.0 * r_dis,
                    ) else {
                        continue;
                    };
                    (xp_c, xq_c)
                } else {
                    // Separate both tips along the common glide-plane intersection.
                    let mut c_both = cp.clone();
                    c_both.extend_from_slice(&cq);
                    let normals_both: Vec<Vec3> = c_both.iter().map(|c| c.0).collect();
                    let (_rk, proj_both) = nullspace_projector(&normals_both);
                    let Some(j_dir) = proj_both.mul_vec(sep_axis).normalized() else {
                        continue;
                    };
                    (x_i + j_dir * (0.65 * r_dis), x_i - j_dir * (0.65 * r_dis))
                };

                if (xp - xq).norm() <= 1.05 * params.r_ann || Self::forbidden_product(b_p, xq - xp)
                {
                    continue;
                }

                // The finite split is a topology trial, so check its *path* against
                // third strands as well as checking the final pair clearance below.
                let obstacles = base_snapshot.segments();
                let crosses_other = |end: Vec3, tip: Option<usize>| {
                    let other = tip.map_or(x_i, |k| self.node(k).pos);
                    let d_other = if tip.is_none() { xq - x_i } else { Vec3::ZERO };
                    obstacles.iter().any(|s| {
                        s.u != nid
                            && s.v != nid
                            && Some(s.u) != tip
                            && Some(s.v) != tip
                            && swept_intersection(
                                [x_i, other],
                                [end - x_i, d_other],
                                [self.node(s.u).pos, self.node(s.v).pos],
                                [Vec3::ZERO; 2],
                            )
                            .is_some()
                    })
                };
                if pair_p.iter().any(|&k| crosses_other(xp, Some(arms[k].to)))
                    || pair_q.iter().any(|&k| crosses_other(xq, Some(arms[k].to)))
                    || (!b_p.is_zero() && crosses_other(xp, None))
                {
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
                };

                // Ensure newly reconnected non-incident segments around P and Q have clearance > 1.02 * r_ann
                if b_p.is_zero() {
                    let mut too_close = false;
                    for ap in &cand.node(cp_id).arms {
                        for aq in &cand.node(cq_id).arms {
                            if ap.to == aq.to || ap.to == cq_id || aq.to == cp_id {
                                continue;
                            }
                            let (_, _, d) = segment_closest_points(
                                cand.node(cp_id).pos,
                                cand.node(ap.to).pos,
                                cand.node(cq_id).pos,
                                cand.node(aq.to).pos,
                            );
                            if d <= 1.02 * params.r_ann {
                                too_close = true;
                            }
                        }
                    }
                    if too_close {
                        continue;
                    }
                }

                cand.compute_subset_forces_and_velocities(&[cp_id, cq_id], sigma_ext, params);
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
                if confidence <= 0.02 {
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

    /// Coherent-chain discrete `{110}` screw cross-slip operator:
    /// Identifies maximal contiguous near-screw chains of glissile `1/2<111>` segments on a common `{110}` plane
    /// whose end-to-end screw span exceeds `cross_slip_min_len` (independent of discretization `l_max`!)
    /// and switches an exact pure-screw central span onto the highest-stressed conjugate `{110}` plane
    /// with interior degree-2 discretization nodes so it can bow immediately.
    pub fn apply_cross_slip(&mut self, sigma_ext: Mat3, params: &SimParams) -> usize {
        if !params.enable_cross_slip {
            return 0;
        }
        let sin_max = params.cross_slip_angle_rad.sin();
        let mut visited_segs: HashSet<(usize, usize)> = HashSet::new();
        let mut chains: Vec<(Vec<usize>, Burgers, SlipPlane)> = Vec::new();

        for s in self.segments() {
            if !s.b.is_glissile_111() || s.plane.is_unconstrained() {
                continue;
            }
            if visited_segs.contains(&(s.u, s.v)) {
                continue;
            }
            let b_hat = s.b.to_cartesian().normalized().unwrap();
            let is_near_screw = |u: usize, v: usize| -> bool {
                let seg = self.node(v).pos - self.node(u).pos;
                if let Some(t) = seg.normalized() {
                    t.cross(b_hat).norm() <= sin_max
                } else {
                    false
                }
            };
            if !is_near_screw(s.u, s.v) {
                continue;
            }

            visited_segs.insert((s.u, s.v));
            let mut chain = vec![s.u, s.v];

            // Extend backward from `chain[0]` along smooth degree-2 nodes on `(s.b, s.plane)`
            loop {
                let head = chain[0];
                let next_prev = chain[1];
                if self.is_physical_or_corner_node(head) {
                    break;
                }
                let Some(arm) = self.node(head).arms.iter().find(|a| a.to != next_prev).copied()
                else {
                    break;
                };
                let key = (head.min(arm.to), head.max(arm.to));
                if visited_segs.contains(&key) || arm.plane != s.plane || !is_near_screw(arm.to, head)
                {
                    break;
                }
                visited_segs.insert(key);
                chain.insert(0, arm.to);
            }

            // Extend forward from `*chain.last()`
            loop {
                let tail = *chain.last().unwrap();
                let prev = chain[chain.len() - 2];
                if self.is_physical_or_corner_node(tail) {
                    break;
                }
                let Some(arm) = self.node(tail).arms.iter().find(|a| a.to != prev).copied() else {
                    break;
                };
                let key = (tail.min(arm.to), tail.max(arm.to));
                if visited_segs.contains(&key) || arm.plane != s.plane || !is_near_screw(tail, arm.to)
                {
                    break;
                }
                visited_segs.insert(key);
                chain.push(arm.to);
            }

            // Canonicalize chain direction so `b` from `chain[0] -> chain[1]` is retrieved directly
            let b_dir = self
                .node(chain[0])
                .arms
                .iter()
                .find(|a| a.to == chain[1])
                .unwrap()
                .b;
            chains.push((chain, b_dir, s.plane));
        }

        let mut events = 0usize;
        for (chain, b_dir, cur_plane) in chains {
            if chain.iter().any(|&id| self.nodes[id].is_none()) {
                continue;
            }
            let x_start = self.node(chain[0]).pos;
            let x_end = self.node(*chain.last().unwrap()).pos;
            let chord = x_end - x_start;
            let len = chord.norm();
            if len < params.cross_slip_min_len {
                continue;
            }
            let b_cart = b_dir.to_cartesian();
            let b_hat = b_cart.normalized().unwrap();
            let d_par = chord.dot(b_hat);
            if d_par.abs() < params.cross_slip_min_len {
                continue;
            }
            let t_chord = chord / len;
            if t_chord.cross(b_hat).norm() > sin_max {
                continue;
            }

            let mid = (x_start + x_end) * 0.5;
            let sig_tot = sigma_ext + self.internal_stress_at(mid, &params.elastic);
            let Some(n_cur) = cur_plane.unit_normal() else {
                continue;
            };
            let m_cur = n_cur.cross(t_chord).normalized().unwrap_or(Vec3::ZERO);
            let f_cur = sig_tot.mul_vec(b_cart).cross(t_chord).dot(m_cur).abs();

            let mut best_plane: Option<(SlipPlane, f64)> = None;
            for cand in b_dir.slip_planes_110() {
                if cand == cur_plane {
                    continue;
                }
                let Some(n_cand) = cand.unit_normal() else {
                    continue;
                };
                let m_cand = n_cand.cross(b_hat).normalized().unwrap_or(Vec3::ZERO);
                let f_cand = sig_tot.mul_vec(b_cart).cross(b_hat).dot(m_cand).abs();
                if f_cand > params.tau_cross_slip
                    && f_cand > (1.0 + params.cross_slip_hysteresis) * f_cur
                    && best_plane.map_or(true, |bp| f_cand > bp.1)
                {
                    best_plane = Some((cand, f_cand));
                }
            }

            let Some((target_plane, _)) = best_plane else {
                continue;
            };

            // Remove interior edges & interior degree-2 nodes of `chain`
            let u_start = chain[0];
            let v_end = *chain.last().unwrap();
            for w in chain.windows(2) {
                self.node_mut(w[0]).arms.retain(|a| a.to != w[1]);
                self.node_mut(w[1]).arms.retain(|a| a.to != w[0]);
            }
            for &interior in &chain[1..chain.len() - 1] {
                if self.node(interior).arms.is_empty() {
                    self.free_node(interior);
                }
            }

            let d_perp = chord - b_hat * d_par;
            let n_sub = ((d_par.abs() / (0.65 * params.l_max)).ceil() as usize).max(3);

            if d_perp.norm() < 1e-8 {
                let mut prev = u_start;
                for k in 1..n_sub {
                    let p = x_start + chord * (k as f64 / n_sub as f64);
                    let nid = self.alloc_node(p);
                    self.connect(prev, nid, b_dir, target_plane);
                    prev = nid;
                }
                self.connect(prev, v_end, b_dir, target_plane);
            } else {
                // Keep exact in-plane bridge jogs on `cur_plane`, pure-screw `na -> ... -> nc` on `target_plane`
                let trim = 0.88;
                let screw_vec = b_hat * (d_par * trim);
                let bridge = (chord - screw_vec) * 0.5;
                let xa = x_start + bridge;
                let xc = x_end - bridge;
                let na = self.alloc_node(xa);
                let nc = self.alloc_node(xc);
                self.connect(u_start, na, b_dir, cur_plane);
                let mut prev = na;
                for k in 1..n_sub {
                    let p = xa + screw_vec * (k as f64 / n_sub as f64);
                    let nid = self.alloc_node(p);
                    self.connect(prev, nid, b_dir, target_plane);
                    prev = nid;
                }
                self.connect(prev, nc, b_dir, target_plane);
                self.connect(nc, v_end, b_dir, cur_plane);
            }
            events += 1;
        }
        events
    }

    /// Advances the network by up to `dt_req` using a 2nd-order predictor-corrector step
    /// bounding both predictor and corrector nodal displacements by `max_step_disp`.
    pub fn step(&mut self, sigma_ext: Mat3, params: &SimParams, dt_req: f64) -> f64 {
        self.step_with_contacts(sigma_ext, params, dt_req, true)
    }

    fn step_with_contacts(
        &mut self,
        sigma_ext: Mat3,
        params: &SimParams,
        dt_req: f64,
        check_start: bool,
    ) -> f64 {
        self.compute_forces_and_velocities(sigma_ext, params);
        let max_v0 = self
            .nodes
            .iter()
            .filter_map(|s| s.as_ref().map(|n| n.vel.norm()))
            .fold(0.0f64, f64::max);

        let mut dt = if max_v0 * dt_req > params.max_step_disp && max_v0 > 1e-15 {
            params.max_step_disp / max_v0
        } else {
            dt_req
        };

        let ids = self.active_node_ids();
        let orig_pos: Vec<(usize, Vec3, Vec3)> = ids
            .iter()
            .map(|&id| (id, self.node(id).pos, self.node(id).vel))
            .collect();

        for &(id, p0, v0) in &orig_pos {
            self.node_mut(id).pos = p0 + v0 * dt;
        }

        self.compute_forces_and_velocities(sigma_ext, params);
        let max_v_avg = orig_pos
            .iter()
            .map(|&(id, _, v0)| ((v0 + self.node(id).vel) * 0.5).norm())
            .fold(0.0f64, f64::max);
        if max_v_avg * dt > params.max_step_disp && max_v_avg > 1e-15 {
            dt = params.max_step_disp / max_v_avg;
        }

        // The accepted Heun increment traces straight chords from the original
        // positions. Truncate it at the first geometric crossing, before topology
        // changes can invalidate the swept segment identities.
        let mut displacement = vec![Vec3::ZERO; self.nodes.len()];
        for &(id, p0, v0) in &orig_pos {
            displacement[id] = (v0 + self.node(id).vel) * (0.5 * dt);
            self.node_mut(id).pos = p0;
        }
        let segs = self.segments();
        let mut first: Option<f64> = None;
        for (i, a) in segs.iter().enumerate() {
            for b in &segs[i + 1..] {
                if a.u == b.u || a.u == b.v || a.v == b.u || a.v == b.v {
                    continue;
                }
                if let Some(t) = swept_intersection(
                    [self.node(a.u).pos, self.node(a.v).pos],
                    [displacement[a.u], displacement[a.v]],
                    [self.node(b.u).pos, self.node(b.v).pos],
                    [displacement[b.u], displacement[b.v]],
                ) {
                    if t == 0. {
                        if check_start {
                            // The accepted path starts on a contact. Recompute forces on
                            // the reacted graph. A crystallographically forbidden merge
                            // must not cause a zero-duration retry loop.
                            self.handle_collisions_and_dissociations(sigma_ext, params);
                            return self.step_with_contacts(sigma_ext, params, dt_req, false);
                        }
                    } else {
                        first = Some(first.unwrap_or(1.).min(t));
                    }
                }
            }
        }
        let fraction = first.unwrap_or(1.);
        for &(id, p0, _) in &orig_pos {
            self.node_mut(id).pos = p0 + displacement[id] * fraction;
        }
        dt *= fraction;
        self.time += dt;
        if first.is_some() {
            self.handle_collisions_and_dissociations(sigma_ext, params);
            self.apply_cross_slip(sigma_ext, params);
        } else {
            self.apply_cross_slip(sigma_ext, params);
            self.handle_collisions_and_dissociations(sigma_ext, params);
        }
        self.remesh(params);
        dt
    }
}

#[cfg(test)]
mod contact_geometry_tests {
    use super::*;
    use crate::catalogue::{build_prismatic_hexagon, prismatic_volume};

    #[test]
    fn exact_intersection_just_inside_an_incompatible_corner() {
        let mut net = build_prismatic_hexagon(Vec3::ZERO, Burgers::B111_PPP, 8., 1);
        let mut second = build_prismatic_hexagon(Vec3::ZERO, Burgers::new(1, -1, -1), 8., 1);
        let hit = net.node(0).pos + (net.node(1).pos - net.node(0).pos) * 0.03;
        let mid = (second.node(1).pos + second.node(2).pos) * 0.5;
        for node in second.nodes.iter_mut().flatten() {
            node.pos += hit - mid;
        }
        net.append_network(&second);
        let omega = prismatic_volume(&net);
        let segs = net.segments();
        let a = *segs.iter().find(|s| s.u == 0 && s.v == 1).unwrap();
        let b = *segs.iter().find(|s| s.u == 7 && s.v == 8).unwrap();
        let params = SimParams {
            r_ann: 0.6,
            ..SimParams::default()
        };
        assert!(net.merge_strand_contact(a, b, 0.03, 0.5, 0., &params));
        assert_eq!(net.node(0).arms.len(), 2);
        assert!(net
            .nodes
            .iter()
            .flatten()
            .any(|n| n.arms.len() == 4 && (n.pos - hit).norm() < 1e-10));
        assert!((prismatic_volume(&net) - omega).abs() < 1e-10);
        net.check_invariants().unwrap();
    }

    #[test]
    fn locked_post_cannot_jump_transversely_in_a_reaction() {
        let net = DislocationNet::new();
        let p = SimParams {
            peierls_junction_100: f64::INFINITY,
            ..SimParams::default()
        };
        let constraints = net.contact_constraints(
            Burgers::new(2, 0, 0),
            SlipPlane::UNCONSTRAINED,
            Vec3::ZERO,
            Vec3::Y,
            &p,
        );
        let x =
            project_point_onto_planes_checked(Vec3::new(0.1, 1., 0.2), &constraints, 1.).unwrap();
        assert!((x - Vec3::Y).norm() < 1e-10);
        assert!(DislocationNet::forbidden_product(
            Burgers::B111_PPP,
            Vec3::new(0., 1., 2.)
        ));
    }
}
