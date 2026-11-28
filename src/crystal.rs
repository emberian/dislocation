use crate::vec3::{Mat3, Vec3};

fn gcd(mut a: i32, mut b: i32) -> i32 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn gcd3(a: i32, b: i32, c: i32) -> i32 {
    gcd(gcd(a, b), c)
}

/// Exact Burgers vector in BCC half-lattice units (`a0 / 2`).
/// Primitive `1/2<111>` dislocations have components `[±1, ±1, ±1]` (`||b|| = 1.0` in units of `b = sqrt(3)/2 a0`).
/// Binary `<100>` sessile junctions have components `[±2, 0, 0]` (`||b|| = 2/sqrt(3) b`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Burgers(pub [i32; 3]);

impl Burgers {
    pub const ZERO: Self = Self([0, 0, 0]);

    pub const B111_PPP: Self = Self([1, 1, 1]);
    pub const B111_MPP: Self = Self([-1, 1, 1]);
    pub const B111_PMP: Self = Self([1, -1, 1]);
    pub const B111_PPM: Self = Self([1, 1, -1]);

    pub const FOUR_111: [Self; 4] = [
        Self::B111_PPP,
        Self::B111_MPP,
        Self::B111_PMP,
        Self::B111_PPM,
    ];

    #[inline]
    pub const fn new(x: i32, y: i32, z: i32) -> Self {
        Self([x, y, z])
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0]
    }

    #[inline]
    pub fn neg(self) -> Self {
        Self([-self.0[0], -self.0[1], -self.0[2]])
    }

    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ])
    }

    /// Physical Cartesian Burgers vector in units of `b = (sqrt(3)/2) a0`.
    #[inline]
    pub fn to_cartesian(self) -> Vec3 {
        let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
        Vec3::new(
            self.0[0] as f64 * inv_sqrt3,
            self.0[1] as f64 * inv_sqrt3,
            self.0[2] as f64 * inv_sqrt3,
        )
    }

    #[inline]
    pub fn norm_sq_thirds(self) -> i32 {
        self.0[0] * self.0[0] + self.0[1] * self.0[1] + self.0[2] * self.0[2]
    }

    #[inline]
    pub fn is_glissile_111(self) -> bool {
        self.0[0].abs() == 1 && self.0[1].abs() == 1 && self.0[2].abs() == 1
    }

    #[inline]
    pub fn is_junction_100(self) -> bool {
        let mut twos = 0;
        let mut zeros = 0;
        for c in self.0 {
            if c.abs() == 2 {
                twos += 1;
            } else if c == 0 {
                zeros += 1;
            }
        }
        twos == 1 && zeros == 2
    }

    #[inline]
    pub fn can_glide_on(self, plane: SlipPlane) -> bool {
        if plane.is_unconstrained() {
            return true;
        }
        self.0[0] * plane.0[0] + self.0[1] * plane.0[1] + self.0[2] * plane.0[2] == 0
    }

    /// Returns the three `{110}` slip planes containing a `1/2<111>` Burgers vector.
    pub fn slip_planes_110(self) -> Vec<SlipPlane> {
        const ALL_110: [SlipPlane; 6] = [
            SlipPlane([1, -1, 0]),
            SlipPlane([1, 1, 0]),
            SlipPlane([1, 0, -1]),
            SlipPlane([1, 0, 1]),
            SlipPlane([0, 1, -1]),
            SlipPlane([0, 1, 1]),
        ];
        ALL_110
            .into_iter()
            .filter(|&p| self.can_glide_on(p))
            .collect()
    }

    pub fn apply_oh(self, g: &OhOp) -> Self {
        Self(g.apply_i32(self.0))
    }
}

/// Canonicalized integer Miller plane normal (first non-zero entry > 0, reduced by gcd).
/// `[0, 0, 0]` denotes an unconstrained segment (e.g. pure screw pencil-glide or climb-enabled).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SlipPlane(pub [i32; 3]);

impl SlipPlane {
    pub const UNCONSTRAINED: Self = Self([0, 0, 0]);

    pub fn canonical(raw: [i32; 3]) -> Self {
        let g = gcd3(raw[0], raw[1], raw[2]);
        if g == 0 {
            return Self::UNCONSTRAINED;
        }
        let mut v = [raw[0] / g, raw[1] / g, raw[2] / g];
        for &c in &v {
            if c != 0 {
                if c < 0 {
                    v = [-v[0], -v[1], -v[2]];
                }
                break;
            }
        }
        Self(v)
    }

    #[inline]
    pub fn is_unconstrained(self) -> bool {
        self.0 == [0, 0, 0]
    }

    #[inline]
    pub fn unit_normal(self) -> Option<Vec3> {
        if self.is_unconstrained() {
            None
        } else {
            Vec3::new(self.0[0] as f64, self.0[1] as f64, self.0[2] as f64).normalized()
        }
    }

    /// Infers the unique crystallographic slip plane for a segment with Burgers vector `b` and chord `chord`,
    /// snapped to `{110}` or `{100}` if aligned within `~0.014` rad (`cos > 0.9999`), or `UNCONSTRAINED` if non-crystallographic.
    /// Pure-screw segments (`b × chord ≈ 0`) default to the first `{110}` plane containing `b`.
    pub fn from_burgers_and_chord(b: Burgers, chord: Vec3) -> Self {
        let b_vec = b.to_cartesian();
        let b_len = b_vec.norm();
        let c_len = chord.norm();
        if b_len <= 1e-15 || c_len <= 1e-15 {
            return b
                .slip_planes_110()
                .first()
                .copied()
                .unwrap_or(Self::UNCONSTRAINED);
        }
        let n = b_vec.cross(chord);
        if n.norm() <= 1e-4 * b_len * c_len {
            // Pure screw chord: any `{110}` containing `b` contains `chord` identically
            return b
                .slip_planes_110()
                .first()
                .copied()
                .unwrap_or(Self::UNCONSTRAINED);
        }
        let nu = n / n.norm();
        for cand in b.slip_planes_110() {
            if let Some(cu) = cand.unit_normal() {
                if nu.dot(cu).abs() > 0.9999 {
                    return cand;
                }
            }
        }
        for raw in [
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 1, 0],
            [1, -1, 0],
            [1, 0, 1],
            [1, 0, -1],
            [0, 1, 1],
            [0, 1, -1],
        ] {
            let cand = Self::canonical(raw);
            if b.can_glide_on(cand) {
                if let Some(cu) = cand.unit_normal() {
                    if nu.dot(cu).abs() > 0.9999 {
                        return cand;
                    }
                }
            }
        }
        // Non-screw chord not lying in a `{110}` or `{100}` plane must remain UNCONSTRAINED
        Self::UNCONSTRAINED
    }

    pub fn apply_oh(self, g: &OhOp) -> Self {
        Self::canonical(g.apply_i32(self.0))
    }
}

/// Element of the 48-element cubic point group `O_h` (signed 3x3 permutation matrix).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OhOp {
    pub perm: [usize; 3],
    pub signs: [i32; 3],
    pub det: i32,
}

impl OhOp {
    pub const IDENTITY: Self = Self {
        perm: [0, 1, 2],
        signs: [1, 1, 1],
        det: 1,
    };

    pub fn all_48() -> Vec<Self> {
        let perms = [
            ([0, 1, 2], 1),
            ([1, 2, 0], 1),
            ([2, 0, 1], 1),
            ([0, 2, 1], -1),
            ([2, 1, 0], -1),
            ([1, 0, 2], -1),
        ];
        let mut out = Vec::with_capacity(48);
        for &(perm, p_sign) in &perms {
            for sx in [-1, 1] {
                for sy in [-1, 1] {
                    for sz in [-1, 1] {
                        out.push(Self {
                            perm,
                            signs: [sx, sy, sz],
                            det: p_sign * sx * sy * sz,
                        });
                    }
                }
            }
        }
        out
    }

    #[inline]
    pub fn apply_i32(&self, v: [i32; 3]) -> [i32; 3] {
        [
            self.signs[0] * v[self.perm[0]],
            self.signs[1] * v[self.perm[1]],
            self.signs[2] * v[self.perm[2]],
        ]
    }

    #[inline]
    pub fn apply_vec3(&self, v: Vec3) -> Vec3 {
        Vec3([
            self.signs[0] as f64 * v.0[self.perm[0]],
            self.signs[1] as f64 * v.0[self.perm[1]],
            self.signs[2] as f64 * v.0[self.perm[2]],
        ])
    }

    #[inline]
    pub fn apply_mat3(&self, m: Mat3) -> Mat3 {
        // R * M * R^T
        let mut r = [[0.0; 3]; 3];
        for i in 0..3 {
            r[i][self.perm[i]] = self.signs[i] as f64;
        }
        let mut tmp = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    tmp[i][j] += r[i][k] * m.0[k][j];
                }
            }
        }
        let mut out = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    out[i][j] += tmp[i][k] * r[j][k];
                }
            }
        }
        Mat3(out)
    }
}
