//! Discrete lines in a growing, shear-relieved half-space. Positions are in the
//! laboratory frame (front normal +z). Burgers and Miller indices are in the crystal frame.
use std::collections::{BTreeMap, BTreeSet};

use crate::crystal::{Burgers, SlipPlane};
use crate::elasticity::{
    segment_core_force_node_i, segment_elastic_self_force_node4, segment_stress_nonsingular,
    ElasticParams,
};
use crate::network::{DislocationNet, SegmentRecord};
use crate::vec3::{nullspace_projector, segment_closest_points, Mat3, Vec3};

const EPS: f64 = 1e-8;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GrowthAxis {
    Z001,
    Z110,
}

impl GrowthAxis {
    /// Right-handed lab basis, expressed in cubic axes.
    fn basis(self) -> [Vec3; 3] {
        match self {
            Self::Z001 => [Vec3::X, Vec3::Y, Vec3::Z],
            Self::Z110 => [
                Vec3::Z,
                (Vec3::X - Vec3::Y) / 2f64.sqrt(),
                (Vec3::X + Vec3::Y) / 2f64.sqrt(),
            ],
        }
    }
    pub fn lab(self, v: Vec3) -> Vec3 {
        let [x, y, z] = self.basis();
        Vec3::new(v.dot(x), v.dot(y), v.dot(z))
    }
}

/// Near-melting and cold (C', c44, mu_eff) in Coulomb energy density units.
#[derive(Clone, Copy, Debug)]
pub enum Moduli {
    Melting,
    Cold,
}
impl Moduli {
    fn shear(self) -> (f64, f64) {
        let (cp, c44, mu) = match self {
            Self::Melting => (0.0158, 0.1152, 0.0755),
            Self::Cold => (0.0212, 0.1700, 0.1105),
        };
        (cp / mu, c44 / mu)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FrontParams {
    pub axis: GrowthAxis,
    pub moduli: Moduli,
    pub eta: f64,
    pub speed: f64,
    pub climb: f64,
    pub ell_gamma: f64,
    /// Chemical force per unit edge length, signed for normal b x t.
    pub osmotic: f64,
    pub patch_area: f64,
    /// Lagrangian arrest depth; separate from the diffusion law.
    pub archive_depth: f64,
    pub capture: f64,
    pub mesh: f64,
    pub max_dt: f64,
    pub max_motion: f64,
}
impl Default for FrontParams {
    fn default() -> Self {
        Self {
            axis: GrowthAxis::Z001,
            moduli: Moduli::Melting,
            eta: 0.02,
            speed: 0.15,
            climb: 1.,
            ell_gamma: 100.,
            osmotic: 0.,
            patch_area: 160. * 160.,
            archive_depth: 50.,
            capture: 2.,
            mesh: 10.,
            max_dt: 5.,
            max_motion: 0.6,
        }
    }
}
pub fn climb_mobility(m0: f64, depth: f64, ell_gamma: f64) -> f64 {
    let excess = depth.max(0.) / ell_gamma;
    m0 * (-20. * excess).exp() / (1. + excess)
}

fn inner(a: Mat3, b: Mat3) -> f64 {
    a.0.iter()
        .flatten()
        .zip(b.0.iter().flatten())
        .map(|(x, y)| x * y)
        .sum()
}
fn imposed(eta: f64) -> Mat3 {
    (Mat3::outer(Vec3::Z, Vec3::Z) - Mat3::IDENTITY * (1. / 3.)) * eta
}

/// Deviatoric cubic constitutive law. Relax both interface shear strains in
/// the homogeneous patch. For these two symmetry cuts they decouple from the
/// other four strain components. The hydrostatic liquid pressure is subtracted.
fn patch_stress(mut strain: Mat3, p: &FrontParams) -> Mat3 {
    for j in 0..2 {
        strain.0[2][j] = 0.;
        strain.0[j][2] = 0.;
    }
    let trace = strain.0[0][0] + strain.0[1][1] + strain.0[2][2];
    let dev = strain - Mat3::IDENTITY * (trace / 3.);
    let (cp, c44) = p.moduli.shear();
    let mut sig = dev * (2. * c44);
    for e in [Vec3::X, Vec3::Y, Vec3::Z].map(|u| p.axis.lab(u)) {
        sig += Mat3::outer(e, e) * (2. * (cp - c44) * e.dot(dev.mul_vec(e)));
    }
    sig
}

fn mirror(v: Vec3) -> Vec3 {
    Vec3::new(v.x(), v.y(), -v.z())
}
fn reflect_point(v: Vec3, z: f64) -> Vec3 {
    mirror(v) + Vec3::Z * (2. * z)
}

#[derive(Debug, Default, Clone)]
pub struct FrontEvents {
    pub piercings: usize,      // individual new terminations
    pub dissolved_tips: usize, // pre-existing outcrops lost with a melting crest
    pub closures: usize,       // opposite-sign surface pairs
    pub reconnections: usize,
    pub junctions: usize, // resolved binary segments nucleated
    pub unzips: usize,    // collapsed binary segments released
}
#[derive(Debug, Clone, Copy)]
struct Tip {
    label: u64,
    // Last recorded growth knot (separate from the moving endpoint).
    deposit: Vec3,
}
#[derive(Debug, Clone)]
pub struct Front {
    pub net: DislocationNet,
    pub z: f64,
    pub params: FrontParams,
    pub events: FrontEvents,
    pub plastic: Mat3,
    /// Integrated work by the homogeneous misfit on each unsigned Burgers family.
    pub work: BTreeMap<Burgers, f64>,
    tips: BTreeMap<usize, Tip>,
    next_label: u64,
}

impl Front {
    pub fn new(params: FrontParams) -> Self {
        assert!(
            params.ell_gamma > 0.
                && params.patch_area > 0.
                && params.archive_depth > 0.
                && params.speed >= 0.
                && params.capture > 0.
                && params.mesh > params.capture
                && params.max_dt > 0.
                && params.max_motion > 0.
                && params.climb >= 0.
        );
        Self {
            net: DislocationNet::new(),
            z: 0.,
            params,
            events: FrontEvents::default(),
            plastic: Mat3::ZERO,
            work: BTreeMap::new(),
            tips: BTreeMap::new(),
            next_label: 0,
        }
    }
    fn register_tip(&mut self, id: usize) {
        self.tips.insert(
            id,
            Tip {
                label: self.next_label,
                deposit: self.net.node(id).pos,
            },
        );
        self.next_label += 1;
    }
    /// Call once after constructing a seed with the ordinary network builders.
    pub fn finish_seed(&mut self) -> Result<(), String> {
        for id in self.net.active_node_ids() {
            if self.net.node(id).arms.len() == 1 && !self.tips.contains_key(&id) {
                self.register_tip(id);
            }
        }
        self.check_front_invariants()
    }
    pub fn outcrops(&self) -> BTreeMap<u64, (Vec3, Burgers)> {
        self.tips
            .iter()
            .map(|(&id, t)| {
                let n = self.net.node(id);
                (t.label, (n.pos, n.arms[0].b))
            })
            .collect()
    }
    pub fn stress(&self) -> Mat3 {
        patch_stress(imposed(self.params.eta) - self.plastic, &self.params)
    }
    pub fn stored_energy(&self) -> f64 {
        0.5 * inner(self.stress(), imposed(self.params.eta) - self.plastic)
            * self.params.patch_area
            * self.params.archive_depth
    }
    pub fn check_front_invariants(&self) -> Result<(), String> {
        if !self.z.is_finite() {
            return Err("nonfinite front height".into());
        }
        let mut flux = Burgers::ZERO;
        for &id in self.tips.keys() {
            if self.net.nodes.get(id).and_then(Option::as_ref).is_none() {
                return Err(format!("absent tip {id}"));
            }
        }
        for id in self.net.active_node_ids() {
            let n = self.net.node(id);
            let depth = self.z - n.pos.z();
            if !depth.is_finite() || !n.pos.0.iter().all(|v| v.is_finite()) || depth < -EPS {
                return Err(format!("node {id} outside solid at depth {depth}"));
            }
            let surface = depth <= EPS;
            if surface != self.tips.contains_key(&id)
                || (surface && n.arms.len() != 1)
                || (!surface && n.arms.len() < 2)
            {
                return Err(format!(
                    "node {id} degree {} at depth {depth}, tip={}",
                    n.arms.len(),
                    self.tips.contains_key(&id)
                ));
            }
            let mut sum = Burgers::ZERO;
            let mut seen = BTreeSet::new();
            for a in &n.arms {
                let reverse = self
                    .net
                    .nodes
                    .get(a.to)
                    .and_then(Option::as_ref)
                    .and_then(|m| m.arms.iter().find(|r| r.to == id));
                if a.to == id
                    || a.b.is_zero()
                    || !seen.insert(a.to)
                    || !reverse.is_some_and(|r| r.b == a.b.neg() && r.plane == a.plane)
                {
                    return Err(format!("invalid edge {id}-{}", a.to));
                }
                sum = sum.add(a.b);
            }
            if surface {
                flux = flux.add(sum);
            } else if !sum.is_zero() {
                return Err(format!("unbalanced node {id}: {sum:?}"));
            }
        }
        if !flux.is_zero() {
            return Err(format!("unbalanced front flux {flux:?}"));
        }
        Ok(())
    }

    fn cut(&mut self, u: usize, v: usize) {
        self.net.node_mut(u).arms.retain(|a| a.to != v);
        self.net.node_mut(v).arms.retain(|a| a.to != u);
    }
    fn delete_isolated(&mut self, id: usize) {
        assert!(self.net.node(id).arms.is_empty());
        self.net.nodes[id] = None;
        self.tips.remove(&id);
    }
    /// Clip all edges against one plane together, including multi-edge crests.
    fn clip_melt(&mut self) {
        let melted: BTreeSet<_> = self
            .net
            .active_node_ids()
            .into_iter()
            .filter(|i| !self.tips.contains_key(i) && self.net.node(*i).pos.z() >= self.z - EPS)
            .collect();
        if melted.is_empty() {
            return;
        }
        for s in self.net.segments() {
            let (u, v, b) = if melted.contains(&s.u) {
                (s.v, s.u, s.b.neg())
            } else if melted.contains(&s.v) {
                (s.u, s.v, s.b)
            } else {
                continue;
            };
            self.cut(u, v);
            if melted.contains(&u) || self.tips.contains_key(&u) {
                continue;
            }
            let a = self.net.node(u).pos;
            let d = self.net.node(v).pos - a;
            let mut cross = a + d * ((self.z - a.z()) / d.z()).clamp(0., 1.);
            cross.0[2] = self.z;
            let tip = self.net.alloc_node(cross);
            self.net.connect(u, tip, b, s.plane);
            self.register_tip(tip);
            self.events.piercings += 1;
        }
        for id in melted {
            self.delete_isolated(id);
        }
        let isolated: Vec<_> = self
            .tips
            .keys()
            .copied()
            .filter(|i| self.net.node(*i).arms.is_empty())
            .collect();
        self.events.dissolved_tips += isolated.len();
        for id in isolated {
            self.delete_isolated(id);
        }
    }
    fn close_tips(&mut self, u: usize, v: usize) {
        self.tips.remove(&u);
        self.tips.remove(&v);
        let mut p = (self.net.node(u).pos + self.net.node(v).pos) * 0.5;
        p.0[2] = self.z - self.params.capture;
        self.net.merge_nodes(u, v, p);
        self.events.closures += 1;
    }
    fn velocities(&self, edges: &[SegmentRecord]) -> (Vec<Vec3>, Vec<Mat3>) {
        let count = self.net.nodes.len();
        let mut force = vec![Vec3::ZERO; count];
        let mut drag = vec![Mat3::ZERO; count];
        let mut constraints = vec![Vec::new(); count];
        let mut weight = vec![0.; count];
        let p = &self.params;
        let elastic = ElasticParams::default();
        let ext = self.stress();
        let lines: Vec<_> = edges
            .iter()
            .map(|s| {
                let a = self.net.node(s.u).pos;
                let d = self.net.node(s.v).pos;
                let b = p.axis.lab(s.b.to_cartesian());
                (
                    a,
                    d,
                    b,
                    reflect_point(a, self.z),
                    reflect_point(d, self.z),
                    -mirror(b),
                )
            })
            .collect();
        for (i, s) in edges.iter().enumerate() {
            let (a, d, b, ..) = lines[i];
            if self.z - a.z() >= p.archive_depth && self.z - d.z() >= p.archive_depth {
                continue;
            }
            let dl = d - a;
            let len = dl.norm();
            let Some(t) = dl.normalized() else { continue };
            // Two Gauss points, with linear shape functions for endpoint loads.
            let mut end_force = [Vec3::ZERO; 2];
            for q in [0.21132486540518713, 0.7886751345948129] {
                let x = a + dl * q;
                let mut sigma = ext;
                for (j, &(x1, x2, bj, m1, m2, bm)) in lines.iter().enumerate() {
                    if i != j {
                        sigma += segment_stress_nonsingular(x1, x2, bj, x, &elastic);
                    }
                    sigma += segment_stress_nonsingular(m1, m2, bm, x, &elastic);
                }
                let load = sigma.mul_vec(b).cross(dl) * 0.5;
                end_force[0] += load * (1. - q);
                end_force[1] += load * q;
            }
            let core = segment_core_force_node_i(a, d, b, 1., &elastic)
                - segment_elastic_self_force_node4(a, d, b, &elastic);
            let edge_normal = b.cross(t);
            let edge_fraction = edge_normal.norm() / b.norm();
            // Pure screws use their marked slip plane. For mixed lines b x t
            // is the normal of the local glide plane even after climb.
            let c = edge_normal
                .normalized()
                .filter(|_| edge_fraction > 1e-6)
                .unwrap_or_else(|| {
                    let n = s
                        .plane
                        .unit_normal()
                        .or_else(|| s.b.slip_planes_110().first().and_then(|p| p.unit_normal()));
                    let n = p.axis.lab(n.unwrap_or(Vec3::Z));
                    (n - t * t.dot(n))
                        .normalized()
                        .unwrap_or_else(|| t.cross(Vec3::X).normalized().unwrap_or(Vec3::Y))
                });
            let g = c.cross(t);
            let mg = if s.b.is_junction_100() {
                0.02
            } else {
                0.25 + 0.75 * edge_fraction.powi(2)
            };
            for (k, id) in [s.u, s.v].into_iter().enumerate() {
                let w = len * 0.5;
                let climb = if s.b.is_junction_100() {
                    0.02 * p.climb
                } else {
                    p.climb
                };
                let mc = climb_mobility(climb, self.z - self.net.node(id).pos.z(), p.ell_gamma);
                let mut local = Mat3::outer(g, g) * (1. / mg) + Mat3::outer(t, t);
                if mc > 1e-10 {
                    local += Mat3::outer(c, c) * (1. / mc);
                } else {
                    constraints[id].push(c);
                }
                drag[id] += local * w;
                weight[id] += w;
                force[id] += end_force[k]
                    + core * (if k == 0 { 1. } else { -1. })
                    + edge_normal * (w * p.osmotic);
            }
        }
        self.net
            .nodes
            .iter()
            .enumerate()
            .map(|(id, slot)| {
                let Some(n) = slot else {
                    return (Vec3::ZERO, Mat3::ZERO);
                };
                if self.z - n.pos.z() >= p.archive_depth || weight[id] <= EPS {
                    return (Vec3::ZERO, Mat3::ZERO);
                }
                if self.tips.contains_key(&id) {
                    constraints[id].push(Vec3::Z);
                }
                let (_, proj) = nullspace_projector(&constraints[id]);
                // Solve the drag law only in the admissible subspace. At zero
                // climb every incident glide-plane constraint holds simultaneously.
                let drag = drag[id] * (weight[id].max(elastic.a * 0.5) / weight[id]);
                let axes = [Vec3::X, Vec3::Y, Vec3::Z];
                let [x, y, z] = axes
                    .map(|e| proj.mul_vec(drag.mul_vec(proj.mul_vec(e))) + (e - proj.mul_vec(e)));
                let det = x.dot(y.cross(z));
                if det <= 0. {
                    return (Vec3::ZERO, Mat3::ZERO);
                }
                let solve = |f| {
                    let rhs = proj.mul_vec(f);
                    proj.mul_vec(
                        Vec3::new(
                            rhs.dot(y.cross(z)),
                            x.dot(rhs.cross(z)),
                            x.dot(y.cross(rhs)),
                        ) / det,
                    )
                };
                let response = Mat3(axes.map(|axis| solve(axis).0)).transpose();
                (solve(force[id]), response)
            })
            .unzip()
    }

    fn contact(
        &self,
        edges: &[SegmentRecord],
        motion: &[Vec3],
        growth: f64,
    ) -> Option<(f64, Contact)> {
        let mut first = None;
        let mut limit = 1.;
        let r = self.params.capture;
        let tip_ids: Vec<_> = self.tips.keys().copied().collect();
        for (k, &i) in tip_ids.iter().enumerate() {
            for &j in &tip_ids[k + 1..] {
                if self.net.node(i).arms[0].b != self.net.node(j).arms[0].b.neg() {
                    continue;
                }
                let a = self.net.node(i).pos;
                let b = self.net.node(j).pos;
                if let Some((time, ..)) = swept(
                    [a, a, b, b],
                    [motion[i], motion[i], motion[j], motion[j]],
                    r,
                    limit,
                ) {
                    first = Some((time, Contact::Tips(i, j)));
                    limit = time;
                }
            }
        }
        for (k, &s) in edges.iter().enumerate() {
            for &q in &edges[k + 1..] {
                let ids = [s.u, s.v, q.u, q.v];
                if [s.u, s.v].iter().any(|i| *i == q.u || *i == q.v) {
                    continue;
                }
                let points = ids.map(|i| self.net.node(i).pos);
                if points
                    .iter()
                    .all(|x| self.z - x.z() >= self.params.archive_depth)
                {
                    continue;
                }
                let delta = ids.map(|i| motion[i]);
                if let Some((time, a, b)) = swept(points, delta, r, limit) {
                    let line_hit = |offset: usize, f: f64| {
                        points[offset]
                            + delta[offset] * time
                            + ((points[offset + 1] - points[offset])
                                + (delta[offset + 1] - delta[offset]) * time)
                                * f
                    };
                    let pa = line_hit(0, a);
                    let pb = line_hit(2, b);
                    if self.z + growth * time - pa.z().min(pb.z()) >= self.params.archive_depth {
                        continue;
                    }
                    // A short mesh edge or an existing junction can place
                    // neighbors inside one core. Exclude only local contacts.
                    let near = |id: usize, hit: Vec3| {
                        (self.net.node(id).pos + motion[id] * time - hit).norm() <= 2.1 * r
                    };
                    let local = [s.u, s.v].iter().any(|&i| {
                        near(i, pa)
                            && [q.u, q.v].iter().any(|&j| {
                                near(j, pb) && self.net.node(i).arms.iter().any(|arm| arm.to == j)
                            })
                    });
                    if local {
                        continue;
                    }
                    // When both closest points are actual opposite tips,
                    // the surface reaction takes priority over a bulk splice.
                    if let (Some(i), Some(j)) = (
                        [s.u, s.v]
                            .into_iter()
                            .find(|&i| self.tips.contains_key(&i) && near(i, pa)),
                        [q.u, q.v]
                            .into_iter()
                            .find(|&i| self.tips.contains_key(&i) && near(i, pb)),
                    ) {
                        if self.net.node(i).arms[0].b == self.net.node(j).arms[0].b.neg()
                            && (self.net.node(i).pos + motion[i] * time
                                - self.net.node(j).pos
                                - motion[j] * time)
                                .norm()
                                <= r + 1e-6
                        {
                            continue;
                        }
                    }
                    if limit == time && first.is_some() {
                        continue;
                    }
                    let at = std::array::from_fn(|i| points[i] + delta[i] * time);
                    let mut center = (pa + pb) * 0.5;
                    center.0[2] = center.z().min(self.z + growth * time - r * 0.25);
                    let contact = if let Some(reaction) = self.strand_reaction(s, q, at, center) {
                        reaction
                    } else if let Some(block) = core_constraint(ids, points, delta, r) {
                        block
                    } else {
                        continue;
                    };
                    limit = time;
                    first = Some((time, contact));
                }
            }
        }
        first
    }

    fn strand_reaction(
        &self,
        s: SegmentRecord,
        mut q: SegmentRecord,
        points: [Vec3; 4],
        center: Vec3,
    ) -> Option<Contact> {
        let [p0, p1, p2, p3] = points;
        let ds = p1 - p0;
        let dq = p3 - p2;
        // Orient both chords in the same local line sense. Reversing a
        // segment reverses both its tangent and its signed Burgers vector.
        let alignment = ds.dot(dq);
        // At a right angle either pairing has the same chord projection.
        // Prefer a Frank-favorable binary product in this degenerate case.
        if alignment == 0.
            && (!s.b.is_glissile_111() || !q.b.is_glissile_111() || s.b == q.b || s.b == q.b.neg())
        {
            return None;
        }
        let reverse = alignment < 0. || (alignment == 0. && s.b.add(q.b.neg()).is_junction_100());
        let tangent = if reverse {
            std::mem::swap(&mut q.u, &mut q.v);
            q.b = q.b.neg();
            -dq
        } else {
            dq
        };
        let product = s.b.add(q.b);
        if product.is_zero() {
            let length = |u, v, x: Vec3, y: Vec3| {
                if self.tips.contains_key(&u) && self.tips.contains_key(&v) {
                    (x - center).norm() + (y - center).norm()
                } else {
                    (x - y).norm()
                }
            };
            let (start, end) = if reverse { (p3, p2) } else { (p2, p3) };
            let new_len = length(s.u, q.u, p0, start) + length(q.v, s.v, end, p1);
            if new_len + self.params.capture * 0.25 < ds.norm() + dq.norm() {
                return Some(Contact::Splice(s, q, center));
            }
        } else if product.is_junction_100() && s.b.is_glissile_111() && q.b.is_glissile_111() {
            let axis = (ds.normalized()? + tangent.normalized()?).normalized()?;
            return Some(Contact::Zip(s, q, center, axis));
        }
        None
    }

    fn react(&mut self, contact: Contact) {
        match contact {
            Contact::Tips(i, j) => self.close_tips(i, j),
            Contact::Splice(s, q, center) => {
                self.cut(s.u, s.v);
                self.cut(q.u, q.v);
                for (u, v, plane) in [(s.u, q.u, s.plane), (q.v, s.v, q.plane)] {
                    if self.tips.contains_key(&u) && self.tips.contains_key(&v) {
                        let id = self.net.alloc_node(center);
                        self.net.connect(u, id, s.b, plane);
                        self.net.connect(id, v, s.b, plane);
                    } else {
                        self.net.connect(u, v, s.b, plane);
                    }
                }
                for id in [s.u, s.v, q.u, q.v] {
                    if self.net.node(id).arms.is_empty() {
                        self.delete_isolated(id);
                    }
                }
                self.events.reconnections += 1;
            }
            Contact::Zip(s, q, mut center, axis) => {
                let half = axis * (0.5 * self.params.capture);
                center.0[2] = center
                    .z()
                    .min(self.z - half.z().abs() - self.params.capture * 0.25);
                let j0 = self.net.alloc_node(center - half);
                let j1 = self.net.alloc_node(center + half);
                for edge in [s, q] {
                    self.cut(edge.u, edge.v);
                    self.net.connect(edge.u, j0, edge.b, edge.plane);
                    self.net.connect(j1, edge.v, edge.b, edge.plane);
                }
                self.net
                    .connect(j0, j1, s.b.add(q.b), SlipPlane::UNCONSTRAINED);
                self.events.junctions += 1;
            }
            Contact::Block { .. } => {
                unreachable!("unilateral constraints precede topology changes")
            }
        }
    }

    // At a contracted binary core the two parent chords can detach once
    // straightening their arms gives two independent, core-clear strands.
    fn unzip(&mut self) {
        let r = self.params.capture;
        for s in self
            .net
            .segments()
            .into_iter()
            .filter(|s| s.b.is_junction_100())
        {
            let (u, v) = (self.net.node(s.u), self.net.node(s.v));
            if u.arms.len() != 3
                || v.arms.len() != 3
                || (u.pos - v.pos).norm() >= r * 0.5
                || self.z - u.pos.z().min(v.pos.z()) >= self.params.archive_depth
            {
                continue;
            }
            let center = (u.pos + v.pos) * 0.5;
            let mut parents = Vec::new();
            for a in u.arms.iter().filter(|a| a.b.is_glissile_111()) {
                if let Some(b) = v.arms.iter().find(|b| a.b == b.b.neg() && b.to != a.to) {
                    let p = self.net.node(a.to).pos;
                    let q = self.net.node(b.to).pos;
                    let (t, _, _) = segment_closest_points(p, q, center, center);
                    let mut bend = p + (q - p) * t;
                    bend.0[2] = bend.z().min(self.z - r * 0.25);
                    parents.push((*a, *b, [p, bend, q]));
                }
            }
            let [first, second] = parents.as_slice() else {
                continue;
            };
            if first.2.windows(2).any(|a| {
                second
                    .2
                    .windows(2)
                    .any(|b| segment_closest_points(a[0], a[1], b[0], b[1]).2 <= r)
            }) {
                continue;
            }
            self.cut(s.u, s.v);
            for (a, b, _) in &parents {
                self.cut(s.u, a.to);
                self.cut(s.v, b.to);
            }
            for (k, (a, b, pts)) in parents.into_iter().enumerate() {
                let id = if k == 0 { s.u } else { s.v };
                self.net.node_mut(id).pos = pts[1];
                self.net.connect(id, a.to, a.b, a.plane);
                self.net.connect(id, b.to, b.b, b.plane);
            }
            self.events.unzips += 1;
        }
    }

    fn resolve_contacts(
        &self,
        edges: &[SegmentRecord],
        motion: &mut [Vec3],
        response: &[Mat3],
        growth: f64,
    ) -> Option<(f64, Contact)> {
        let mut iterations = 0;
        loop {
            let event = self.contact(edges, motion, growth);
            let Some((
                _,
                Contact::Block {
                    i,
                    j,
                    normal,
                    missing,
                },
            )) = event
            else {
                return event;
            };
            let a = response[i].mul_vec(normal);
            let b = response[j].mul_vec(normal);
            let compliance = normal.dot(a + b);
            assert!(
                compliance > 1e-16,
                "incompatible prescribed motions at core contact"
            );
            let impulse = missing / compliance;
            motion[i] += a * impulse;
            motion[j] -= b * impulse;
            iterations += 1;
            assert!(iterations < 500, "unresolved core contact at {}", self.z);
        }
    }

    /// Grow and relax over at most dt. Land on the first swept capture,
    /// including contacts between two clear endpoint configurations. An existing
    /// core overlap is resolved at zero elapsed time before the next advance.
    pub fn step(&mut self, dt: f64) -> f64 {
        assert!(dt > 0. && dt.is_finite());
        let p = self.params;
        let edges = self.net.segments();
        let (vel, response) = self.velocities(&edges);
        let vmax = vel.iter().map(|v| v.norm()).fold(0., f64::max);
        let dt = dt
            .min(p.max_dt)
            .min(p.max_motion / vmax.max(1e-30))
            .min(0.25 * p.mesh / p.speed.max(1e-30));
        let mut motion: Vec<_> = vel.iter().map(|v| *v * dt).collect();
        for &i in self.tips.keys() {
            motion[i].0[2] = p.speed * dt;
        }
        let hit = self.resolve_contacts(&edges, &mut motion, &response, p.speed * dt);
        // A contact impulse can be oblique in anisotropic drag. Limit the
        // actual mechanical motion, including that impulse, before deposition.
        let corrected_max = motion
            .iter()
            .enumerate()
            .map(|(i, &d)| {
                if self.tips.contains_key(&i) {
                    Vec3::new(d.x(), d.y(), 0.).norm()
                } else {
                    d.norm()
                }
            })
            .fold(0., f64::max);
        let safe = (p.max_motion / corrected_max.max(EPS)).min(1.);
        let hit = hit.filter(|(time, _)| *time <= safe);
        let fraction = hit.as_ref().map_or(safe, |(f, _)| *f);
        let elapsed = dt * fraction;
        let dz = p.speed * elapsed;
        let stress = self.stress();
        let mut increment = Mat3::ZERO;
        for s in &edges {
            let a = self.net.node(s.u).pos;
            let d = self.net.node(s.v).pos;
            let mechanical = |id| {
                let mut d: Vec3 = motion[id] * fraction;
                if self.tips.contains_key(&id) {
                    d.0[2] = 0.;
                }
                d
            };
            let da = mechanical(s.u);
            let dd = mechanical(s.v);
            // Trapezoidal swept area of mechanical motion. Kinematic
            // addition of fresh line at the liquid does no plastic work.
            let area = (d - a + (dd - da) * 0.5).cross((da + dd) * 0.5);
            let b = p.axis.lab(s.b.to_cartesian());
            increment += Mat3::sym_outer(b, area) * (0.5 / (p.patch_area * p.archive_depth));
            *self.work.entry(s.b.min(s.b.neg())).or_default() += stress.mul_vec(b).dot(area);
        }
        self.plastic = self.plastic * (-dz / p.archive_depth).exp() + increment;

        self.z += dz;
        self.net.time += elapsed;
        let mut deposits = Vec::new();
        for (id, n) in self.net.nodes.iter_mut().enumerate() {
            if let Some(n) = n {
                let old = n.pos;
                n.pos += motion[id] * fraction;
                if let Some(t) = self.tips.get_mut(&id) {
                    n.pos.0[2] = self.z;
                    if dz > 2. * EPS && (old - t.deposit).norm() >= p.mesh {
                        deposits.push((id, old));
                        t.deposit = old;
                    }
                }
            }
        }
        // Contacts refer to the pre-deposition edge list.
        if let Some((_, c)) = hit {
            self.react(c);
        }
        for (id, old) in deposits {
            if self.tips.contains_key(&id) {
                let arm = self.net.node(id).arms[0];
                self.cut(id, arm.to);
                let knot = self.net.alloc_node(old);
                self.net.connect(id, knot, arm.b, arm.plane);
                self.net.connect(knot, arm.to, arm.b, arm.plane);
            }
        }
        self.clip_melt();
        self.remesh();
        self.unzip();
        self.check_front_invariants()
            .unwrap_or_else(|e| panic!("front at {}: {e}", self.z));
        elapsed
    }

    fn remesh(&mut self) {
        // Collapse a sub-core edge by removing a degree-two interior node.
        // Preserve archive geometry and surface identities.
        for i in self.net.active_node_ids() {
            let Some(n) = self.net.nodes[i].as_ref() else {
                continue;
            };
            if n.arms.len() != 2 || self.z - n.pos.z() >= self.params.archive_depth {
                continue;
            }
            let (a, b) = (n.arms[0], n.arms[1]);
            let da = (self.net.node(a.to).pos - n.pos).norm();
            let db = (self.net.node(b.to).pos - n.pos).norm();
            if da.min(db) >= self.params.capture * 0.5 {
                continue;
            }
            if (self.tips.contains_key(&a.to) && da < db)
                || (self.tips.contains_key(&b.to) && db <= da)
            {
                continue; // freshly deposited knot
            }
            // A triangular core loop can disappear. Avoid constructing a
            // surface-to-surface chord with its full length on the interface.
            if self.tips.contains_key(&a.to) && self.tips.contains_key(&b.to) {
                continue;
            }
            self.cut(i, a.to);
            self.cut(i, b.to);
            self.delete_isolated(i);
            self.net.connect(a.to, b.to, b.b, b.plane);
            for id in [a.to, b.to] {
                if self.net.node(id).arms.is_empty() {
                    self.delete_isolated(id);
                }
            }
        }
        for s in self.net.segments() {
            let a = self.net.node(s.u).pos;
            let b = self.net.node(s.v).pos;
            if self.z - a.z().max(b.z()) < self.params.archive_depth
                && (a - b).norm() > 2. * self.params.mesh
            {
                self.net.bisect_segment(s.u, s.v, 0.5);
            }
        }
    }
}

#[derive(Debug, Copy, Clone)]
enum Contact {
    Tips(usize, usize),
    Splice(SegmentRecord, SegmentRecord, Vec3),
    Zip(SegmentRecord, SegmentRecord, Vec3, Vec3),
    Block {
        i: usize,
        j: usize,
        normal: Vec3,
        missing: f64,
    },
}

// A separating plane through the initial closest points bounds both whole
// chords. Keep its signed gap throughout the linear substep. A pre-existing
// overlap can slide or open; only further penetration needs an impulse.
fn core_constraint(ids: [usize; 4], p: [Vec3; 4], d: [Vec3; 4], radius: f64) -> Option<Contact> {
    let (a, b, dist) = segment_closest_points(p[0], p[1], p[2], p[3]);
    let t = p[1] - p[0];
    let q = p[3] - p[2];
    let normal = (p[0] + t * a - p[2] - q * b)
        .normalized()
        .or_else(|| t.cross(q).normalized())
        .or_else(|| t.cross(Vec3::Z).normalized())
        .unwrap_or(Vec3::X);
    let mut largest = 1e-7 * radius;
    let mut block = None;
    for i in [0, 1] {
        for j in [2, 3] {
            let gap = normal.dot(p[i] - p[j]);
            let missing = dist.min(radius).min(gap) - gap - normal.dot(d[i] - d[j]);
            if missing > largest {
                largest = missing;
                block = Some(Contact::Block {
                    i: ids[i],
                    j: ids[j],
                    normal,
                    missing,
                });
            }
        }
    }
    block
}

/// Leftmost core contact of two segments moving linearly during a step.
/// Distance is Lipschitz with bound max_ij |delta_i - delta_j|. Interval
/// pruning uses that bound, including for rotating and degenerate segments.
fn swept(p: [Vec3; 4], d: [Vec3; 4], r: f64, limit: f64) -> Option<(f64, f64, f64)> {
    for k in 0..3 {
        let bounds = |i: usize| {
            let v = p[i].0[k];
            let w = p[i + 1].0[k];
            (
                v.min(w)
                    .min(v + d[i].0[k] * limit)
                    .min(w + d[i + 1].0[k] * limit),
                v.max(w)
                    .max(v + d[i].0[k] * limit)
                    .max(w + d[i + 1].0[k] * limit),
            )
        };
        let (a, b) = bounds(0);
        let (c, e) = bounds(2);
        if a - e > r || c - b > r {
            return None;
        }
    }
    let speed = (d[0] - d[2])
        .norm()
        .max((d[0] - d[3]).norm())
        .max((d[1] - d[2]).norm())
        .max((d[1] - d[3]).norm());
    let distance = |t: f64| {
        segment_closest_points(
            p[0] + d[0] * t,
            p[1] + d[1] * t,
            p[2] + d[2] * t,
            p[3] + d[3] * t,
        )
    };
    let (a, b, dist) = distance(0.);
    if dist <= r {
        return Some((0., a, b));
    }
    if dist - r > speed * limit {
        return None;
    }
    let mut intervals = vec![(0., limit)];
    while let Some((lo, hi)) = intervals.pop() {
        let mid = (lo + hi) * 0.5;
        let (a, b, dist) = distance(mid);
        let reach = speed * (hi - lo) * 0.5;
        if dist - reach > r {
            continue;
        }
        if reach <= 1e-8 {
            return Some((mid, a, b));
        }
        if dist > r {
            intervals.push((mid, hi));
        }
        intervals.push((lo, mid));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crystal::SlipPlane;
    fn arch() -> Front {
        let mut f = Front::new(FrontParams::default());
        let nodes = [(-6., 0.), (-6., -6.), (0., -10.), (6., -6.), (6., 0.)]
            .map(|(x, z)| f.net.alloc_node(Vec3::new(x, 0., z)));
        for w in nodes.windows(2) {
            f.net
                .connect(w[0], w[1], Burgers::B111_PPP, SlipPlane::UNCONSTRAINED);
        }
        f.finish_seed().unwrap();
        f
    }
    #[test]
    fn constraints_after_growth_and_deposition() {
        let mut f = arch();
        let tips = f.outcrops();
        while f.z < 25. {
            f.step(1.);
        }
        assert_eq!(
            f.outcrops().keys().collect::<Vec<_>>(),
            tips.keys().collect::<Vec<_>>()
        );
        assert!(f.net.active_node_count() > 5);
        f.check_front_invariants().unwrap();
        f.net.node_mut(0).pos.0[2] -= 1.;
        assert!(f.check_front_invariants().is_err());
    }
    #[test]
    fn arch_intersections_and_inverse_closure() {
        let mut f = Front::new(FrontParams::default());
        let ring = [(-8., -6.), (8., -6.), (5., 2.), (-5., 2.)].map(|(x, z)| Vec3::new(x, 0., z));
        f.net.add_closed_loop(&ring, Burgers::B111_PPP, None);
        f.clip_melt();
        f.check_front_invariants().unwrap();
        assert_eq!(f.events.piercings, 2);
        let ids: Vec<_> = f.tips.keys().copied().collect();
        for id in &ids {
            assert!((f.net.node(*id).pos.x().abs() - 5.75).abs() < 1e-12);
        }
        f.close_tips(ids[0], ids[1]);
        assert!(f.tips.is_empty() && f.net.active_node_count() == 3);
        f.check_front_invariants().unwrap();
    }
    #[test]
    fn depth_quenches_climb_and_archive_is_stationary() {
        assert!(climb_mobility(1., 0.01, 100.) > 0.997);
        assert!(climb_mobility(1., 41., 100.) < 1e-3);
        let mut f = arch();
        f.params.archive_depth = 5.;
        let p = f.net.node(2).pos;
        for _ in 0..10 {
            f.step(0.1);
        }
        assert_eq!(f.net.node(2).pos, p);
    }
    #[test]
    fn cubic_moduli_and_image_shear() {
        let p = FrontParams::default();
        let sig = patch_stress(imposed(0.03), &p);
        assert!((sig.0[2][2] - sig.0[0][0] - 2. * 0.0158 / 0.0755 * 0.03).abs() < 1e-14);
        let (a, d, b, x) = (
            Vec3::new(2., 3., -4.),
            Vec3::new(5., -1., -6.),
            Burgers::B111_PPP.to_cartesian(),
            Vec3::new(1., 2., 0.),
        );
        let el = ElasticParams::default();
        let real = segment_stress_nonsingular(a, d, b, x, &el);
        let img = segment_stress_nonsingular(mirror(a), mirror(d), -mirror(b), x, &el);
        assert!(real.0[0][2].abs() > 1e-5);
        assert!((real + img).0[0][2].abs().max((real + img).0[1][2].abs()) < 1e-14);
    }
    #[test]
    fn mirrored_parallel_screw_pulls_toward_liquid() {
        let (a, b) = (Vec3::new(-80., 0., -4.), Vec3::new(80., 0., -4.));
        let image = segment_stress_nonsingular(
            mirror(a),
            mirror(b),
            -Vec3::X,
            (a + b) * 0.5,
            &ElasticParams::default(),
        );
        assert!(image.mul_vec(Vec3::X).cross(Vec3::X).z() > 0.);
    }
    #[test]
    fn cubic_patch_work_is_conjugate_to_swept_slip() {
        let mut f = Front::new(FrontParams {
            axis: GrowthAxis::Z110,
            ..FrontParams::default()
        });
        let e0 = f.stored_energy();
        let b = f.params.axis.lab(Burgers::B111_PPP.to_cartesian());
        let area = Vec3::new(-0.4, 0.2, 0.8);
        let volume = f.params.patch_area * f.params.archive_depth;
        let de = Mat3::sym_outer(b, area) * (0.5 / volume);
        let s0 = f.stress();
        f.plastic += de;
        let s1 = f.stress();
        let work = ((s0 + s1) * 0.5).mul_vec(b).dot(area);
        assert!((e0 - f.stored_energy() - work).abs() < 1e-10);
        assert!(work > 0.);
    }
    #[test]
    fn zero_climb_blocks_osmotic_expansion() {
        let mut f = Front::new(FrontParams {
            climb: 0.,
            ..FrontParams::default()
        });
        let b = Burgers::B111_PPP;
        let h = Vec3::Z.cross(b.to_cartesian()).normalized().unwrap();
        let up = b.to_cartesian().cross(h);
        let ring = [(-1., 1.), (1., 1.), (1., -1.), (-1., -1.)]
            .map(|(x, y)| h * x * 3. + up * y * 3. - Vec3::Z * 4.);
        f.net.add_closed_loop(&ring, b, None);
        f.finish_seed().unwrap();
        let segs = f.net.segments();
        let no_osm = f.velocities(&segs).0;
        f.params.osmotic = 0.1;
        let no_climb = f.velocities(&segs).0;
        assert!((no_osm[0] - no_climb[0]).norm() < 1e-12);
        f.params.climb = 2.;
        let on = f.velocities(&segs).0;
        f.params.osmotic = 0.;
        let mechanical = f.velocities(&segs).0;
        assert!((on[0] - mechanical[0]).norm() > 0.01);
    }
    // Two surface arches whose long, buried chords meet within one core.
    fn encounter(second: Burgers, parallel: bool, reversed: bool) -> Front {
        let mut f = Front::new(FrontParams {
            osmotic: 0.08,
            ..FrontParams::default()
        });
        for (k, b) in [Burgers::B111_PPP, second].into_iter().enumerate() {
            let (yl, yr) = if parallel {
                (1.9 * k as f64, 1.9 * k as f64)
            } else if k == 0 {
                (-4., 4.)
            } else {
                (4., -4.)
            };
            let z = -7. + if parallel { 0. } else { k as f64 };
            let mut pts = [
                Vec3::new(-12., yl, 0.),
                Vec3::new(-12., yl, z),
                Vec3::new(12., yr, z),
                Vec3::new(12., yr, 0.),
            ];
            let reverse = k == 1 && reversed;
            if reverse {
                pts.reverse();
            }
            let ids = pts.map(|p| f.net.alloc_node(p));
            for pair in ids.windows(2) {
                f.net.connect(
                    pair[0],
                    pair[1],
                    if reverse { b.neg() } else { b },
                    SlipPlane::UNCONSTRAINED,
                );
            }
        }
        f.finish_seed().unwrap();
        f
    }
    #[test]
    fn binary_junction_zips_moves_and_releases_its_parents() {
        let other = Burgers::new(1, -1, -1);
        for reversed in [false, true] {
            let mut f = encounter(other, false, reversed);
            assert_eq!(f.step(0.1), 0.);
            let segs = f.net.segments();
            let j = segs.iter().find(|s| s.b.is_junction_100()).unwrap();
            assert_eq!(j.b, Burgers::new(2, 0, 0));
            let (u, v) = (j.u, j.v);
            let chord = f.net.node(v).pos - f.net.node(u).pos;
            assert!((chord.norm() - f.params.capture).abs() < 1e-8);
            assert_eq!(f.net.node(u).arms.len(), 3);
            assert_eq!(f.net.node(v).arms.len(), 3);
            let vel = f.velocities(&segs).0;
            assert!((vel[v] - vel[u]).dot(chord).abs() > 1e-6);
            assert!(f.step(0.1) > 0.);
            assert!(((f.net.node(v).pos - f.net.node(u).pos).norm() - chord.norm()).abs() > 1e-8);
            // Bring the mobile ends within the release radius and separate
            // the two parent chords to exercise the inverse core reaction.
            f.net.node_mut(v).pos -= chord * 0.8;
            for i in 4..8 {
                f.net.node_mut(i).pos += Vec3::Y * 16.;
            }
            f.unzip();
            assert_eq!((f.events.junctions, f.events.unzips), (1, 1));
            assert!(f.net.nodes.iter().flatten().all(|n| n.arms.len() <= 2));
            f.check_front_invariants().unwrap();
        }
    }
    #[test]
    fn parallel_and_super_burgers_contacts_slide_without_sticking() {
        for other in [Burgers::B111_PPP, Burgers::B111_PPM] {
            let mut f = encounter(other, true, false);
            let initial = f.net.node(1).pos;
            for _ in 0..10 {
                assert!(f.step(0.1) > 0.);
            }
            assert_eq!(f.events.junctions, 0);
            assert!(f.net.nodes.iter().flatten().all(|n| n.arms.len() <= 2));
            assert!((f.net.node(1).pos - initial).norm() > 1e-5);
            assert!(f.net.node(5).pos.y() > f.net.node(1).pos.y());
            f.check_front_invariants().unwrap();
        }
    }
    #[test]
    fn unilateral_core_stops_crossing_and_preserves_sliding() {
        let f = encounter(Burgers::B111_PPP, true, false);
        let edges = f.net.segments();
        let (_, response) = f.velocities(&edges);
        let mut d: Vec<_> = (0..8)
            .map(|i| Vec3::X + Vec3::Y * if i < 4 { 2. } else { -2. })
            .collect();
        assert!(f.resolve_contacts(&edges, &mut d, &response, 0.).is_none());
        let points: Vec<_> = (0..8).map(|i| f.net.node(i).pos + d[i]).collect();
        for s in &edges[..3] {
            for q in &edges[3..] {
                let (_, _, gap) =
                    segment_closest_points(points[s.u], points[s.v], points[q.u], points[q.v]);
                assert!(gap >= 1.9 - 1e-6);
            }
        }
        assert!(d.iter().map(|v| v.x()).sum::<f64>() > 1.);
    }
    #[test]
    fn detects_crossing_between_clear_endpoints() {
        let p = [
            Vec3::new(-5., 0., 0.),
            Vec3::new(5., 0., 0.),
            Vec3::new(0., -5., 8.),
            Vec3::new(0., 5., 8.),
        ];
        let d = [Vec3::ZERO, Vec3::ZERO, Vec3::Z * (-16.), Vec3::Z * (-16.)];
        let (t, a, b) = swept(p, d, 1., 1.).unwrap();
        assert!((t - 7. / 16.).abs() < 1e-7 && (a - 0.5).abs() + (b - 0.5).abs() < 1e-10);
    }
}
