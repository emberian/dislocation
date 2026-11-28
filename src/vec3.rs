use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec3(pub [f64; 3]);

impl Vec3 {
    pub const ZERO: Self = Self([0.0, 0.0, 0.0]);
    pub const X: Self = Self([1.0, 0.0, 0.0]);
    pub const Y: Self = Self([0.0, 1.0, 0.0]);
    pub const Z: Self = Self([0.0, 0.0, 1.0]);

    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self([x, y, z])
    }

    #[inline]
    pub fn x(self) -> f64 {
        self.0[0]
    }
    #[inline]
    pub fn y(self) -> f64 {
        self.0[1]
    }
    #[inline]
    pub fn z(self) -> f64 {
        self.0[2]
    }

    #[inline]
    pub fn dot(self, rhs: Self) -> f64 {
        self.0[0] * rhs.0[0] + self.0[1] * rhs.0[1] + self.0[2] * rhs.0[2]
    }

    #[inline]
    pub fn cross(self, rhs: Self) -> Self {
        Self([
            self.0[1] * rhs.0[2] - self.0[2] * rhs.0[1],
            self.0[2] * rhs.0[0] - self.0[0] * rhs.0[2],
            self.0[0] * rhs.0[1] - self.0[1] * rhs.0[0],
        ])
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn normalized(self) -> Option<Self> {
        let n = self.norm();
        if n > 1e-15 {
            Some(self / n)
        } else {
            None
        }
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.0[0].is_finite() && self.0[1].is_finite() && self.0[2].is_finite()
    }
}

impl Add for Vec3 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ])
    }
}

impl AddAssign for Vec3 {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.0[0] += rhs.0[0];
        self.0[1] += rhs.0[1];
        self.0[2] += rhs.0[2];
    }
}

impl Sub for Vec3 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self([
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ])
    }
}

impl SubAssign for Vec3 {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        self.0[0] -= rhs.0[0];
        self.0[1] -= rhs.0[1];
        self.0[2] -= rhs.0[2];
    }
}

impl Neg for Vec3 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self([-self.0[0], -self.0[1], -self.0[2]])
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self([self.0[0] * s, self.0[1] * s, self.0[2] * s])
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    #[inline]
    fn mul(self, v: Vec3) -> Vec3 {
        v * self
    }
}

impl Div<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn div(self, s: f64) -> Self {
        let inv = 1.0 / s;
        self * inv
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Mat3(pub [[f64; 3]; 3]);

impl Mat3 {
    pub const ZERO: Self = Self([[0.0; 3]; 3]);
    pub const IDENTITY: Self = Self([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);

    #[inline]
    pub fn outer(a: Vec3, b: Vec3) -> Self {
        Self([
            [a.0[0] * b.0[0], a.0[0] * b.0[1], a.0[0] * b.0[2]],
            [a.0[1] * b.0[0], a.0[1] * b.0[1], a.0[1] * b.0[2]],
            [a.0[2] * b.0[0], a.0[2] * b.0[1], a.0[2] * b.0[2]],
        ])
    }

    /// Returns `a ⊗ b + b ⊗ a`.
    #[inline]
    pub fn sym_outer(a: Vec3, b: Vec3) -> Self {
        Self([
            [
                2.0 * a.0[0] * b.0[0],
                a.0[0] * b.0[1] + a.0[1] * b.0[0],
                a.0[0] * b.0[2] + a.0[2] * b.0[0],
            ],
            [
                a.0[1] * b.0[0] + a.0[0] * b.0[1],
                2.0 * a.0[1] * b.0[1],
                a.0[1] * b.0[2] + a.0[2] * b.0[1],
            ],
            [
                a.0[2] * b.0[0] + a.0[0] * b.0[2],
                a.0[2] * b.0[1] + a.0[1] * b.0[2],
                2.0 * a.0[2] * b.0[2],
            ],
        ])
    }

    /// Pure resolved shear stress tensor `tau * (n ⊗ m + m ⊗ n)` for unit normal `n` and slip direction `m` (`n · m = 0`).
    #[inline]
    pub fn resolved_shear(n: Vec3, m: Vec3, tau: f64) -> Self {
        Self::sym_outer(n, m) * tau
    }

    /// Independent resolved shear control `(tau1, tau2)` on two conjugate planes `(n1, n2)` sharing zone axis `b_hat`
    /// (`n1 · b_hat = n2 · b_hat = 0`, `|n1 · n2| < 1`): satisfies `n1 · sigma · b_hat = tau1` and `n2 · sigma · b_hat = tau2`!
    #[inline]
    pub fn dual_plane_shear(n1: Vec3, n2: Vec3, b_hat: Vec3, tau1: f64, tau2: f64) -> Self {
        let c = n1.dot(n2);
        let denom = (1.0 - c * c).max(1e-12);
        let q = (n1 * (tau1 - c * tau2) + n2 * (tau2 - c * tau1)) / denom;
        Self::sym_outer(q, b_hat)
    }

    #[inline]
    pub fn mul_vec(self, v: Vec3) -> Vec3 {
        Vec3([
            self.0[0][0] * v.0[0] + self.0[0][1] * v.0[1] + self.0[0][2] * v.0[2],
            self.0[1][0] * v.0[0] + self.0[1][1] * v.0[1] + self.0[1][2] * v.0[2],
            self.0[2][0] * v.0[0] + self.0[2][1] * v.0[1] + self.0[2][2] * v.0[2],
        ])
    }

    #[inline]
    pub fn transpose(self) -> Self {
        Self([
            [self.0[0][0], self.0[1][0], self.0[2][0]],
            [self.0[0][1], self.0[1][1], self.0[2][1]],
            [self.0[0][2], self.0[1][2], self.0[2][2]],
        ])
    }

    #[inline]
    pub fn frobenius_norm(self) -> f64 {
        let mut s = 0.0;
        for r in 0..3 {
            for c in 0..3 {
                s += self.0[r][c] * self.0[r][c];
            }
        }
        s.sqrt()
    }
}

impl Add for Mat3 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        let mut out = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                out[r][c] = self.0[r][c] + rhs.0[r][c];
            }
        }
        Self(out)
    }
}

impl AddAssign for Mat3 {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        for r in 0..3 {
            for c in 0..3 {
                self.0[r][c] += rhs.0[r][c];
            }
        }
    }
}

impl Sub for Mat3 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        let mut out = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                out[r][c] = self.0[r][c] - rhs.0[r][c];
            }
        }
        Self(out)
    }
}

impl Mul<f64> for Mat3 {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        let mut out = [[0.0; 3]; 3];
        for r in 0..3 {
            for c in 0..3 {
                out[r][c] = self.0[r][c] * s;
            }
        }
        Self(out)
    }
}

/// Computes the orthogonal projection matrix onto the intersection of planes `{ v : n_k · v = 0 }`.
/// - 0 independent normals -> 3D identity
/// - 1 normal n1           -> 2D planar projector `I - n1 ⊗ n1`
/// - 2 normals n1, n2      -> 1D line projector `e ⊗ e`, `e = unit(n1 × n2)`
/// - >=3 independent       -> 0D zero projector (physically pinned node!)
pub fn nullspace_projector(normals: &[Vec3]) -> (usize, Mat3) {
    let mut basis: [Vec3; 3] = [Vec3::ZERO; 3];
    let mut rank = 0usize;
    for &n in normals {
        let mut v = n;
        for b in basis.iter().take(rank) {
            v -= *b * v.dot(*b);
        }
        let len = v.norm();
        if len > 1e-8 {
            basis[rank] = v / len;
            rank += 1;
            if rank == 3 {
                return (3, Mat3::ZERO);
            }
        }
    }
    match rank {
        0 => (0, Mat3::IDENTITY),
        1 => (1, Mat3::IDENTITY - Mat3::outer(basis[0], basis[0])),
        2 => {
            let dir = basis[0].cross(basis[1]);
            if let Some(e) = dir.normalized() {
                (2, Mat3::outer(e, e))
            } else {
                (3, Mat3::ZERO)
            }
        }
        _ => (3, Mat3::ZERO),
    }
}

/// Closest points between segment `p1 + s*(q1 - p1)` and `p2 + t*(q2 - p2)` for `s, t in [0, 1]`.
/// Returns `(s, t, distance)`.
pub fn segment_closest_points(p1: Vec3, q1: Vec3, p2: Vec3, q2: Vec3) -> (f64, f64, f64) {
    let d1 = q1 - p1;
    let d2 = q2 - p2;
    let r = p1 - p2;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);

    let (s, t);
    if a <= 1e-24 && e <= 1e-24 {
        return (0.0, 0.0, r.norm());
    }
    if a <= 1e-24 {
        s = 0.0;
        t = (f / e).clamp(0.0, 1.0);
    } else {
        let c = d1.dot(r);
        if e <= 1e-24 {
            t = 0.0;
            s = (-c / a).clamp(0.0, 1.0);
        } else {
            let b = d1.dot(d2);
            let denom = a * e - b * b;
            let mut s_val = if denom > 1e-20 * a * e {
                ((b * f - c * e) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t_val = (b * s_val + f) / e;
            if t_val < 0.0 {
                t_val = 0.0;
                s_val = (-c / a).clamp(0.0, 1.0);
            } else if t_val > 1.0 {
                t_val = 1.0;
                s_val = ((b - c) / a).clamp(0.0, 1.0);
            }
            // Refine when nearly parallel so endpoint-interior minima are not missed
            if denom <= 1e-12 * a * e {
                let mut best = (
                    s_val,
                    t_val,
                    (p1 + d1 * s_val - (p2 + d2 * t_val)).norm_sq(),
                );
                // a*e-b*b can round to zero for distinct directions. The
                // cross product still resolves an interior/interior crossing.
                let n = d1.cross(d2);
                let n2 = n.norm_sq();
                if n2 > 0. {
                    let cs = d2.cross(r).dot(n) / n2;
                    let ct = d1.cross(r).dot(n) / n2;
                    if (0.0..=1.0).contains(&cs) && (0.0..=1.0).contains(&ct) {
                        let d = (p1 + d1 * cs - (p2 + d2 * ct)).norm_sq();
                        if d < best.2 {
                            best = (cs, ct, d);
                        }
                    }
                }
                for cand_s in [0.0, 1.0] {
                    let ct = ((b * cand_s + f) / e).clamp(0.0, 1.0);
                    let dist2 = (p1 + d1 * cand_s - (p2 + d2 * ct)).norm_sq();
                    if dist2 < best.2 {
                        best = (cand_s, ct, dist2);
                    }
                }
                for cand_t in [0.0, 1.0] {
                    let cs = ((b * cand_t - c) / a).clamp(0.0, 1.0);
                    let dist2 = (p1 + d1 * cs - (p2 + d2 * cand_t)).norm_sq();
                    if dist2 < best.2 {
                        best = (cs, cand_t, dist2);
                    }
                }
                s_val = best.0;
                t_val = best.1;
            }
            s = s_val;
            t = t_val;
        }
    }
    let diff = (p1 + d1 * s) - (p2 + d2 * t);
    (s, t, diff.norm())
}

/// Projects `x0` onto the closest point satisfying `n_k · (x - p_k) = 0` for all constraints,
/// returning `None` if the planes are inconsistent (e.g. distinct parallel planes) or require moving
/// farther than `max_disp` from `x0`.
pub fn project_point_onto_planes_checked(
    x0: Vec3,
    constraints: &[(Vec3, Vec3)],
    max_disp: f64,
) -> Option<Vec3> {
    let mut x = x0;
    for _ in 0..32 {
        let mut max_err = 0.0f64;
        for &(n_raw, p) in constraints {
            if let Some(n) = n_raw.normalized() {
                let err = (x - p).dot(n);
                max_err = max_err.max(err.abs());
                x -= n * err;
            }
        }
        if max_err < 1e-10 {
            break;
        }
    }
    for &(n_raw, p) in constraints {
        if let Some(n) = n_raw.normalized() {
            if (x - p).dot(n).abs() > 1e-6 {
                return None;
            }
        }
    }
    if (x - x0).norm() > max_disp {
        return None;
    }
    Some(x)
}

/// Times at which a quadratic can vanish on the sweep. Candidate times are
/// checked geometrically by the caller, so extra roots at roundoff are harmless.
fn quadratic_roots(a: f64, b: f64, c: f64, times: &mut Vec<f64>) {
    let disc = b * b - 4. * a * c;
    if disc < -1e-14 * (b * b + (4. * a * c).abs()) {
        return;
    }
    let q = -0.5 * (b + disc.max(0.).sqrt().copysign(b));
    if a != 0. {
        times.push(q / a);
    }
    if q != 0. {
        times.push(c / q);
    }
}

/// First geometric intersection of two chords with linearly moving endpoints,
/// in fractional step time [0, 1]. Handles planar and collinear sweeps as well.
/// A zero time signals a contact already present at the start.
pub(crate) fn swept_intersection(
    a: [Vec3; 2],
    da: [Vec3; 2],
    b: [Vec3; 2],
    db: [Vec3; 2],
) -> Option<f64> {
    for k in 0..3 {
        let bounds = |p: [Vec3; 2], d: [Vec3; 2]| {
            let ends = [p[0].0[k], p[1].0[k], (p[0] + d[0]).0[k], (p[1] + d[1]).0[k]];
            (
                ends.iter().copied().fold(f64::INFINITY, f64::min),
                ends.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let (al, ah) = bounds(a, da);
        let (bl, bh) = bounds(b, db);
        if ah < bl || bh < al {
            return None;
        }
    }
    let (u, du) = (a[1] - a[0], da[1] - da[0]);
    let (v, dv) = (b[1] - b[0], db[1] - db[0]);
    let (w, dw) = (b[0] - a[0], db[0] - da[0]);
    let scale = u
        .norm()
        .max(v.norm())
        .max(w.norm())
        .max(du.norm())
        .max(dv.norm())
        .max(dw.norm())
        .max(1.);
    let tol = 1e-10 * scale;
    let distance = |t: f64| {
        segment_closest_points(
            a[0] + da[0] * t,
            a[1] + da[1] * t,
            b[0] + db[0] * t,
            b[1] + db[1] * t,
        )
        .2
    };
    if distance(0.) <= tol {
        return Some(0.);
    }
    let n = u.cross(v);
    let dn = du.cross(v) + u.cross(dv);
    let ddn = du.cross(dv);
    let c = [
        w.dot(n),
        dw.dot(n) + w.dot(dn),
        dw.dot(dn) + w.dot(ddn),
        dw.dot(ddn),
    ];
    let mut times = vec![1.];
    if c.iter().all(|x| x.abs() < 1e-13 * scale.powi(3)) {
        // In a coplanar sweep, first contact involves an endpoint. In the
        // collinear limit the two 1D intervals first touch at two endpoints.
        for (p, dp, q, dq) in [(a, da, b, db), (b, db, a, da)] {
            let edge = q[1] - q[0];
            let de = dq[1] - dq[0];
            for i in 0..2 {
                let r = p[i] - q[0];
                let dr = dp[i] - dq[0];
                let coeff = [r.cross(edge), dr.cross(edge) + r.cross(de), dr.cross(de)];
                for k in 0..3 {
                    quadratic_roots(coeff[2].0[k], coeff[1].0[k], coeff[0].0[k], &mut times);
                    for j in 0..2 {
                        let speed = dp[i].0[k] - dq[j].0[k];
                        if speed != 0. {
                            times.push((q[j].0[k] - p[i].0[k]) / speed);
                        }
                    }
                }
            }
        }
    }
    if c.iter().any(|&x| x != 0.) {
        // The four endpoints are coplanar at intersection. Bracket every root
        // of the cubic scalar triple product between consecutive extrema.
        let f = |t: f64| ((c[3] * t + c[2]) * t + c[1]) * t + c[0];
        let mut knots = vec![0., 1.];
        quadratic_roots(3. * c[3], 2. * c[2], c[1], &mut knots);
        knots.retain(|t| (0.0..=1.0).contains(t));
        knots.sort_by(f64::total_cmp);
        times.extend_from_slice(&knots);
        for pair in knots.windows(2) {
            let (mut l, mut h) = (pair[0], pair[1]);
            let sign = f(l).is_sign_positive();
            if sign == f(h).is_sign_positive() {
                continue;
            }
            for _ in 0..52 {
                let m = (l + h) * 0.5;
                if f(m).is_sign_positive() == sign {
                    l = m;
                } else {
                    h = m;
                }
            }
            times.push((l + h) * 0.5);
        }
    }
    times
        .into_iter()
        .filter(|&t| t > 0. && t <= 1. && distance(t) <= tol)
        .min_by(f64::total_cmp)
}

#[cfg(test)]
mod sweep_tests {
    use super::*;
    #[test]
    fn shallow_angle_crossing_with_a_nearly_zero_triple_product() {
        let z = Vec3::Z * 2e-6;
        let tilt = Vec3::Y * 1e-9;
        let b = [-Vec3::X - tilt + z, Vec3::X + tilt + z];
        let hit = swept_intersection([-Vec3::X, Vec3::X], [Vec3::ZERO; 2], b, [-z * 2.; 2]);
        assert!((hit.unwrap() - 0.5).abs() < 1e-9);
    }

    #[test]
    fn skew_planar_and_collinear_first_contacts() {
        let a = [-Vec3::X, Vec3::X];
        let zeros = [Vec3::ZERO; 2];
        for (b, db) in [
            ([Vec3::Z - Vec3::Y, Vec3::Z + Vec3::Y], [-2. * Vec3::Z; 2]),
            (
                [3. * Vec3::X - Vec3::Y, 3. * Vec3::X + Vec3::Y],
                [-4. * Vec3::X; 2],
            ),
            ([3. * Vec3::X, 5. * Vec3::X], [-4. * Vec3::X; 2]),
        ] {
            assert!((swept_intersection(a, zeros, b, db).unwrap() - 0.5).abs() < 1e-10);
        }
        assert!(
            swept_intersection(a, zeros, [Vec3::Z - Vec3::Y, Vec3::Z + Vec3::Y], zeros).is_none()
        );
    }
}
