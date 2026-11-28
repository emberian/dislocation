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
                let mut best = (s_val, t_val, (p1 + d1 * s_val - (p2 + d2 * t_val)).norm_sq());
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

/// Does a line pierce the closed triangle swept out when one end of a
/// straight arm moves and the other stays fixed?
pub fn segment_pierces_triangle(p: Vec3, q: Vec3, a: Vec3, b: Vec3, c: Vec3) -> bool {
    let Some(n) = (b - a).cross(c - a).normalized() else {
        return false;
    };
    let h0 = (p - a).dot(n);
    let h1 = (q - a).dot(n);
    let tol = 1e-10;
    if h0.min(h1) > tol || h0.max(h1) < -tol {
        return false;
    }
    let edges = [(a, b), (b, c), (c, a)];
    let inside = |x: Vec3| {
        edges
            .iter()
            .all(|&(u, v)| (v - u).cross(x - u).dot(n) >= -tol * (v - u).norm())
    };
    if (h0 - h1).abs() <= tol {
        return inside(p)
            || inside(q)
            || edges
                .iter()
                .any(|&(u, v)| segment_closest_points(p, q, u, v).2 <= tol);
    }
    inside(p + (q - p) * (h0 / (h0 - h1)).clamp(0.0, 1.0))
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
