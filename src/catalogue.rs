//! Faceted BCC prismatic loops and their signed relaxation volume.

use crate::crystal::Burgers;
use crate::network::DislocationNet;
use crate::vec3::Vec3;

/// Regular, pure-edge hexagon with circumradius `radius` and the indicated sign of b·A.
/// Reflecting the [111] construction rotates its glide cylinder onto any signed <111> axis.
/// The circulation, rather than the Burgers vector, is reversed to switch the volume sign.
pub fn build_prismatic_hexagon(
    center: Vec3,
    b: Burgers,
    radius: f64,
    interstitial_sign: i32,
) -> DislocationNet {
    assert!(b.is_glissile_111() && matches!(interstitial_sign, -1 | 1));
    assert!(radius.is_finite() && radius > 0.0 && center.is_finite());
    let [x, y, z] = b.0;
    let mut vertices = [
        [2, -1, -1],
        [1, 1, -2],
        [-1, 2, -1],
        [-2, 1, 1],
        [-1, -1, 2],
        [1, -2, 1],
    ]
    .map(|[i, j, k]| {
        center
            + Vec3::new((i * x) as f64, (j * y) as f64, (k * z) as f64) * (radius / 6.0_f64.sqrt())
    });
    if x * y * z != interstitial_sign {
        vertices.reverse();
    }
    let mut net = DislocationNet::new();
    net.add_closed_loop(&vertices, b, None);
    net
}

/// Sum ½ b_uv·(x_u × x_v) over oriented edges. Kirchhoff conservation cancels
/// any dependence on the choice of origin, including on a junction network.
pub fn prismatic_volume(net: &DislocationNet) -> f64 {
    let origin = net
        .nodes
        .iter()
        .flatten()
        .next()
        .map_or(Vec3::ZERO, |n| n.pos);
    net.segments()
        .iter()
        .map(|s| {
            let a = net.node(s.u).pos - origin;
            let b = net.node(s.v).pos - origin;
            0.5 * s.b.to_cartesian().dot(a.cross(b))
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::network::SimParams;
    use crate::vec3::Mat3;

    const R: f64 = 8.0;
    const B: Burgers = Burgers::B111_PPP;

    fn params() -> SimParams {
        SimParams {
            peierls_edge: 0.0,
            peierls_screw: 0.0,
            enable_cross_slip: false,
            ..SimParams::default()
        }
    }

    #[test]
    fn signed_hexagons_on_all_eight_axes() {
        for base in Burgers::FOUR_111 {
            for b in [base, base.neg()] {
                for sign in [-1, 1] {
                    let net = build_prismatic_hexagon(Vec3::new(-5., 3., 21.), b, R, sign);
                    net.check_invariants().unwrap();
                    let planes = b.slip_planes_110();
                    let mut facets = Vec::new();
                    for i in 0..6 {
                        let j = (i + 1) % 6;
                        let line = net.node(i).pos - net.node(j).pos;
                        assert!((line.norm() - R).abs() < 1e-12);
                        assert!(b.to_cartesian().dot(line).abs() < 1e-12);
                        let plane = net.node(i).arms.iter().find(|a| a.to == j).unwrap().plane;
                        assert!(planes.contains(&plane));
                        facets.push(plane);
                    }
                    assert_eq!(facets[..3], facets[3..]);
                    assert!(planes.iter().all(|p| facets[..3].contains(p)));
                    let exact = sign as f64 * 1.5 * 3.0_f64.sqrt() * R * R;
                    assert!((prismatic_volume(&net) - exact).abs() < 1e-12);
                }
            }
        }
    }

    fn mean_corner(net: &DislocationNet) -> Vec3 {
        (0..6).fold(Vec3::ZERO, |sum, id| sum + net.node(id).pos) / 6.
    }

    #[test]
    fn perturbed_glider_relaxes_without_loss_of_volume() {
        let mut net = build_prismatic_hexagon(Vec3::ZERO, B, R, 1);
        let initial = prismatic_volume(&net);
        net.node_mut(0).pos += B.to_cartesian() * 2.;
        let perturbed_length = net.total_line_length();
        for _ in 0..10000 {
            net.step(Mat3::ZERO, &params(), 8.);
            net.check_invariants().unwrap();
            assert!((prismatic_volume(&net) - initial).abs() < 1e-9);
            assert!(net.total_line_length() >= 6. * R - 1e-9);
        }
        assert!(net.total_line_length() < perturbed_length - 0.1);
        net.compute_forces_and_velocities(Mat3::ZERO, &params());
        let speed = net
            .nodes
            .iter()
            .flatten()
            .map(|n| n.vel.norm())
            .fold(0., f64::max);
        assert!(
            speed < 1e-8,
            "length {}, speed {speed}",
            net.total_line_length()
        );
    }

    #[test]
    fn integrated_pk_matches_axial_energy_gradient() {
        let axis = B.to_cartesian();
        let g = 0.002;
        // In a frame with z parallel to b: sigma_xz=g*x/2, sigma_yz=g*y/2,
        // sigma_zz=-g*z. The symmetric stress has zero divergence.
        let stress = |x: Vec3| {
            let z = x.dot(axis);
            Mat3::sym_outer(x - axis * z, axis) * (0.5 * g) - Mat3::outer(axis, axis) * (g * z)
        };
        for sign in [-1, 1] {
            let net = build_prismatic_hexagon(axis * 3., B, R, sign);
            let force = net.segments().iter().fold(Vec3::ZERO, |sum, s| {
                let (p, q) = (net.node(s.u).pos, net.node(s.v).pos);
                sum + stress((p + q) * 0.5)
                    .mul_vec(s.b.to_cartesian())
                    .cross(q - p)
            });
            assert!((force - axis * (g * prismatic_volume(&net))).norm() < 1e-12);
        }
    }

    #[test]
    fn uniform_shear_tilts_but_dipole_field_transports_the_loop() {
        let axis = B.to_cartesian();
        let mut net = build_prismatic_hexagon(Vec3::ZERO, B, R, 1);
        let initial = net.clone();
        let n = B.slip_planes_110()[0].unit_normal().unwrap();
        let shear = Mat3::resolved_shear(n, axis, 0.004);
        net.compute_forces_and_velocities(shear, &params());
        let sum = net
            .nodes
            .iter()
            .flatten()
            .fold(Vec3::ZERO, |s, n| s + n.force);
        assert!(sum.norm() < 1e-10);
        for _ in 0..120 {
            net.step(shear, &params(), 8.);
        }
        assert!(mean_corner(&net).norm() < 1e-9);
        assert!(
            (net.node(0).pos - initial.node(0).pos).norm() > 1e-3
                || (net.node(1).pos - initial.node(1).pos).norm() > 1e-3
        );

        // A second closed prismatic loop supplies a self-consistent, spatially varying
        // stress. Both loops move. No externally prescribed velocities or pinned sources.
        for sign in [-1, 1] {
            let mut pair = initial.clone();
            pair.append_network(&build_prismatic_hexagon(axis * (4. * R), B, R, sign));
            let omega = prismatic_volume(&pair);
            for _ in 0..60 {
                pair.step(Mat3::ZERO, &params(), 8.);
            }
            pair.check_invariants().unwrap();
            let shift = mean_corner(&pair) - mean_corner(&initial);
            assert!(-(sign as f64) * shift.dot(axis) > 0.005);
            for id in 0..6 {
                assert!((pair.node(id).pos - initial.node(id).pos - shift).norm() < 1e-9);
            }
            assert!((prismatic_volume(&pair) - omega).abs() < 1e-9);
        }
    }
}

#[cfg(test)]
mod contact_tests {
    use super::*;
    use crate::network::SimParams;
    use crate::vec3::{segment_closest_points, Mat3};

    #[test]
    fn noncollinear_gliders_react_inside_a_fast_step() {
        let b1 = Burgers::B111_PPP;
        let b2 = Burgers::new(1, -1, -1);
        let mut a = build_prismatic_hexagon(Vec3::ZERO, b1, 8., 1);
        let mut b = build_prismatic_hexagon(Vec3::ZERO, b2, 8., 1);
        let mid = |net: &DislocationNet| (net.node(0).pos + net.node(1).pos) * 0.5;
        let translate = mid(&a) - mid(&b) + Vec3::new(0., 0.1, 0.2);
        for n in b.nodes.iter_mut().flatten() {
            n.pos += translate;
        }
        a.append_network(&b);
        let params = SimParams {
            r_ann: 0.015,
            max_step_disp: 20.,
            enable_cross_slip: false,
            ..SimParams::default()
        };
        let sig = Mat3::resolved_shear(
            b1.slip_planes_110()[1].unit_normal().unwrap(),
            b1.to_cartesian(),
            1.,
        );
        let dt_req = 4.;
        // Reconstruct the old full Heun endpoint to verify the two sampled
        // configurations really would both miss the moving contact.
        let gap = |n: &DislocationNet| {
            segment_closest_points(n.node(0).pos, n.node(1).pos, n.node(6).pos, n.node(7).pos).2
        };
        assert!(gap(&a) > params.r_ann);
        let mut old = a.clone();
        old.compute_forces_and_velocities(sig, &params);
        let v: Vec<_> = old.nodes.iter().flatten().map(|n| n.vel).collect();
        for n in old.nodes.iter_mut().flatten() {
            n.pos += n.vel * dt_req;
        }
        old.compute_forces_and_velocities(sig, &params);
        for (i, n) in old.nodes.iter_mut().flatten().enumerate() {
            n.pos = a.node(i).pos + (v[i] + n.vel) * (0.5 * dt_req);
        }
        assert!(gap(&old) > params.r_ann);
        let starts = |i, j| [a.node(i).pos, a.node(j).pos];
        let moves = |i, j| {
            [
                old.node(i).pos - a.node(i).pos,
                old.node(j).pos - a.node(j).pos,
            ]
        };
        let crossing =
            crate::vec3::swept_intersection(starts(0, 1), moves(0, 1), starts(6, 7), moves(6, 7))
                .unwrap();
        let dt = a.step(sig, &params, dt_req);
        assert!((dt - dt_req * crossing).abs() < 1e-9);
        assert!(
            dt < dt_req && a.collision_merges > 0,
            "dt={dt}, contacts={}",
            a.collision_merges
        );
        a.check_invariants().unwrap();
    }
}
