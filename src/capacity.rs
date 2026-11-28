//! Finite BCC Burgers-labelled graph alphabet and zero-drive DDD witnesses.
use crate::crystal::{Burgers, OhOp};
use std::collections::{BTreeMap, BTreeSet, HashMap};

type Poly = BTreeMap<(usize, usize), u64>;
type Cell = (usize, usize, usize); // endpoints and multiplicity
type Shape = Vec<Cell>;

fn alphabet() -> Vec<Burgers> {
    let mut a = Vec::new();
    for b in Burgers::FOUR_111.into_iter().chain([
        Burgers([2, 0, 0]),
        Burgers([0, 2, 0]),
        Burgers([0, 0, 2]),
    ]) {
        a.extend([b, b.neg()]);
    }
    a
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    fn visit(i: usize, p: &mut [usize], out: &mut Vec<Vec<usize>>) {
        if i == p.len() {
            out.push(p.to_vec());
            return;
        }
        for j in i..p.len() {
            p.swap(i, j);
            visit(i + 1, p, out);
            p.swap(i, j);
        }
    }
    let mut out = Vec::new();
    visit(0, &mut (0..n).collect::<Vec<_>>(), &mut out);
    out
}

fn perm_shape(s: &[Cell], p: &[usize]) -> Shape {
    let mut result: Shape = s
        .iter()
        .map(|&(a, b, m)| (p[a].min(p[b]), p[a].max(p[b]), m))
        .collect();
    result.sort_unstable();
    result
}

// Grow connected supports by adding an edge, including a loop or a new vertex.
// Degree partitioning limits vertex permutations during canonical augmentation.
fn shape_key(s: &[Cell], n: usize, perms: &[Vec<usize>]) -> Shape {
    let mut deg = vec![0; n];
    for &(u, v, m) in s {
        deg[u] += m;
        deg[v] += m;
    }
    let mut sorted = deg.clone();
    sorted.sort_unstable();
    perms
        .iter()
        .filter(|p| (0..n).all(|i| deg[i] == sorted[p[i]]))
        .map(|p| perm_shape(s, p))
        .min()
        .unwrap()
}

fn small_shapes(vmax: usize, emax: usize) -> Vec<(usize, Shape)> {
    let perms: Vec<_> = (0..=vmax).map(permutations).collect();
    let mut current = BTreeSet::from([(1, Shape::new())]);
    let mut result = Vec::new();
    for _ in 0..emax {
        let mut next = BTreeSet::new();
        for (n, s) in current {
            for u in 0..n {
                for v in u..=(n.min(vmax - 1)) {
                    let nv = n.max(v + 1);
                    let mut t = s.clone();
                    if let Some(c) = t.iter_mut().find(|c| c.0 == u && c.1 == v) {
                        c.2 += 1;
                    } else {
                        t.push((u, v, 1));
                    }
                    next.insert((nv, shape_key(&t, nv, &perms[nv])));
                }
            }
        }
        for (n, s) in &next {
            let mut nonloop = vec![0; *n];
            for &(u, v, m) in s {
                if u != v {
                    nonloop[u] += m;
                    nonloop[v] += m;
                }
            }
            if (*n == 1 && s[0].2 >= 2) || (*n > 1 && nonloop.iter().all(|&d| d >= 2)) {
                result.push((*n, s.clone()));
            }
        }
        current = next;
    }
    result
}

// Above six vertices, 2E <= 18 guarantees a degree-two vertex. Suppress it
// (the two neighbors may coincide), then reverse that operation here. Keep
// shapes with cancelling parallel flows during augmentation: subdividing one
// of those edges removes the parallel-edge prohibition.
fn shapes(vmax: usize, emax: usize) -> Vec<(usize, Shape)> {
    let mut out = small_shapes(vmax.min(6), emax);
    for n in 7..=vmax.min(emax) {
        let perms = permutations(n);
        let mut next = BTreeSet::new();
        for (_, s) in out
            .iter()
            .filter(|(v, s)| *v == n - 1 && s.iter().map(|c| c.2).sum::<usize>() < emax)
        {
            for (i, &(u, v, _)) in s.iter().enumerate() {
                let mut t = s.clone();
                t[i].2 -= 1;
                if t[i].2 == 0 {
                    t.remove(i);
                }
                if u == v {
                    t.push((u, n - 1, 2));
                } else {
                    t.extend([(u, n - 1, 1), (v, n - 1, 1)]);
                }
                next.insert(shape_key(&t, n, &perms));
            }
        }
        out.extend(next.into_iter().map(|s| (n, s)));
    }
    out
}

// A multiset of parallel labels fixed after carrying it once around a cell
// orbit. Opposite flux on parallel non-loop edges is excluded. Self-loop
// directions are independent gauges. Group the surviving bags by net flux.
#[derive(Default)]
struct Bags {
    cache: HashMap<(usize, bool, [usize; 14]), Vec<(Burgers, u64)>>,
}

impl Bags {
    fn get(&mut self, m: usize, is_loop: bool, map: [usize; 14]) -> &[(Burgers, u64)] {
        self.cache.entry((m, is_loop, map)).or_insert_with(|| {
            let a = alphabet();
            let mut counts = BTreeMap::new();
            fn visit(
                start: usize,
                left: usize,
                is_loop: bool,
                bag: &mut [u8; 14],
                sum: Burgers,
                a: &[Burgers],
                map: &[usize; 14],
                out: &mut BTreeMap<Burgers, u64>,
            ) {
                if left == 0 {
                    if (0..14).all(|i| bag[i] == bag[map[i]]) {
                        *out.entry(sum).or_default() += 1;
                    }
                    return;
                }
                for i in start..14 {
                    if (is_loop && i % 2 != 0) || bag[i ^ 1] != 0 {
                        continue;
                    }
                    bag[i] += 1;
                    visit(
                        i,
                        left - 1,
                        is_loop,
                        bag,
                        if is_loop { sum } else { sum.add(a[i]) },
                        a,
                        map,
                        out,
                    );
                    bag[i] -= 1;
                }
            }
            visit(
                0,
                m,
                is_loop,
                &mut [0; 14],
                Burgers::ZERO,
                &a,
                &map,
                &mut counts,
            );
            counts.into_iter().collect()
        })
    }
}

struct FlowOrbit {
    // For each choice, the full contribution to Kirchhoff residuals.
    choices: Vec<([Burgers; 9], u64)>,
    vertices: u16,
}

fn fixed_labellings(n: usize, s: &[Cell], p: &[usize], op: &OhOp, bags: &mut Bags) -> u64 {
    let mut seen = vec![false; s.len()];
    let mut orbits = Vec::new();
    let mut loop_factor = 1;
    let a = alphabet();
    for (i, &(u, v, m)) in s.iter().enumerate() {
        if seen[i] {
            continue;
        }
        let mut path = Vec::new();
        let (mut x, mut y) = (u, v);
        loop {
            let index = s
                .iter()
                .position(|c| (c.0, c.1) == (x.min(y), x.max(y)))
                .unwrap();
            if seen[index] {
                break;
            }
            seen[index] = true;
            path.push((x, y));
            x = p[x];
            y = p[y];
        }
        let map = std::array::from_fn(|j| {
            let mut b = a[j];
            for _ in &path {
                b = b.apply_oh(op);
            }
            if x > y {
                b = b.neg();
            }
            let k = a.iter().position(|&v| v == b).unwrap();
            if u == v {
                (k & !1) + j % 2
            } else {
                k
            }
        });
        let opts = bags.get(m, u == v, map);
        if opts.is_empty() {
            return 0;
        }
        if u == v {
            loop_factor *= opts[0].1;
            continue;
        }
        let mut vertices = 0;
        let choices = opts
            .iter()
            .map(|&(mut b, count)| {
                let mut residual = [Burgers::ZERO; 9];
                for &(x, y) in &path {
                    vertices |= (1 << x) | (1 << y);
                    residual[x] = residual[x].add(b);
                    residual[y] = residual[y].add(b.neg());
                    b = b.apply_oh(op);
                }
                (residual, count)
            })
            .collect();
        orbits.push(FlowOrbit { choices, vertices });
    }
    let mut remaining = vec![0u16; orbits.len() + 1];
    for i in (0..orbits.len()).rev() {
        remaining[i] = remaining[i + 1] | orbits[i].vertices;
    }
    fn sum(i: usize, n: usize, orbits: &[FlowOrbit], remain: &[u16], res: [Burgers; 9]) -> u64 {
        if i == orbits.len() {
            return 1;
        }
        let mut total = 0;
        for &(d, count) in &orbits[i].choices {
            let mut next = res;
            let valid = (0..n).all(|v| {
                next[v] = res[v].add(d[v]);
                (remain[i + 1] & (1 << v)) != 0 || next[v].is_zero()
            });
            if valid {
                total += count * sum(i + 1, n, orbits, remain, next);
            }
        }
        total
    }
    loop_factor * sum(0, n, &orbits, &remaining, [Burgers::ZERO; 9])
}

fn compose(a: &OhOp, b: &OhOp) -> OhOp {
    OhOp {
        perm: std::array::from_fn(|i| b.perm[a.perm[i]]),
        signs: std::array::from_fn(|i| a.signs[i] * b.signs[a.perm[i]]),
        det: a.det * b.det,
    }
}

// Signed cycle type indexes conjugacy classes of signed permutations.
fn class(g: &OhOp) -> Vec<(usize, i32)> {
    let mut seen = [false; 3];
    let mut key = Vec::new();
    for i in 0..3 {
        if seen[i] {
            continue;
        }
        let (mut v, mut len, mut sign) = (i, 0, 1);
        while !seen[v] {
            seen[v] = true;
            len += 1;
            sign *= g.signs[v];
            v = g.perm[v];
        }
        key.push((len, sign));
    }
    key.sort();
    key
}

#[derive(Debug, Default, PartialEq)]
pub struct Count {
    pub connected_frame: u64,
    pub connected_cubic: u64,
    pub pair_frame: u64,
    pub pair_cubic: u64,
}

/// Two-component columns count unordered pairs of *abstract* components;
/// linking requires embedding data. A vertex-free smooth loop costs one branch.
pub fn census(vmax: usize, emax: usize) -> BTreeMap<(usize, usize), Count> {
    assert!((1..=9).contains(&vmax) && (1..=9).contains(&emax));
    let group = OhOp::all_48();
    let mut classes = BTreeMap::new();
    for g in &group {
        classes.entry(class(g)).or_insert(*g);
    }
    let perms: Vec<_> = (0..=vmax).map(permutations).collect();
    let mut fixed = BTreeMap::new();
    let mut bags = Bags::default();
    let universe: Vec<_> = shapes(vmax, emax)
        .into_iter()
        .map(|(v, s)| {
            let automorphisms = perms[v]
                .iter()
                .filter(|p| perm_shape(&s, p) == s)
                .collect::<Vec<_>>();
            (v, s, automorphisms)
        })
        .collect();
    for (key, g) in classes {
        let mut f = Poly::new();
        let axes = (0..14).step_by(2).map(|j| alphabet()[j]);
        f.insert(
            (0, 1),
            axes.filter(|b| {
                let c = b.apply_oh(&g);
                c == *b || c == b.neg()
            })
            .count() as u64,
        );
        for (v, s, automorphisms) in &universe {
            let order = automorphisms.len() as u64;
            let mut total = 0;
            for p in automorphisms {
                total += fixed_labellings(*v, s, p, &g, &mut bags);
            }
            assert_eq!(total % order, 0);
            *f.entry((*v, s.iter().map(|c| c.2).sum())).or_default() += total / order;
        }
        fixed.insert(key, f);
    }
    let mut out = BTreeMap::<_, Count>::new();
    for g in &group {
        let f = &fixed[&class(g)];
        let mut pairs = Poly::new();
        for (&(v, e), &a) in f {
            for (&(w, d), &b) in f {
                if v + w <= vmax && e + d <= emax {
                    *pairs.entry((v + w, e + d)).or_default() += a * b;
                }
            }
        }
        for (&(v, e), &a) in &fixed[&class(&compose(g, g))] {
            if 2 * v <= vmax && 2 * e <= emax {
                *pairs.entry((2 * v, 2 * e)).or_default() += a;
            }
        }
        for (&k, &val) in f {
            let c = out.entry(k).or_default();
            c.connected_cubic += val;
            if *g == OhOp::IDENTITY {
                c.connected_frame = val;
            }
        }
        for (k, val) in pairs {
            assert_eq!(val % 2, 0);
            let c = out.entry(k).or_default();
            c.pair_cubic += val / 2;
            if *g == OhOp::IDENTITY {
                c.pair_frame = val / 2;
            }
        }
    }
    out.retain(|_, c| c.connected_cubic + c.pair_cubic > 0);
    for c in out.values_mut() {
        assert_eq!(c.connected_cubic % 48, 0);
        assert_eq!(c.pair_cubic % 48, 0);
        c.connected_cubic /= 48;
        c.pair_cubic /= 48;
    }
    out
}

/// Endpoint-word upper bound for abstract states at most two components with
/// minimum physical branch arc length ell, including the empty state.
pub fn upper_bits(energy: f64, ell: f64) -> f64 {
    assert!(energy.is_finite() && energy >= 0. && ell.is_finite() && ell > 0.);
    let m = (energy / ell).floor();
    if m == 0. {
        return 0.;
    }
    // At most m vertices of degree >=2 after giving each smooth loop a dummy.
    // An unordered multiset of at most m endpoint/label triples is padded
    // by a blank symbol. C(14 m^2 + m,m) <= [e (14 m + 1)]^m.
    m * (std::f64::consts::E * (14. * m + 1.)).log2()
}

#[cfg(test)]
mod census_tests {
    use super::*;
    #[test]
    fn small_shell_hand_counts() {
        let c = census(2, 4);
        assert_eq!(c[&(0, 1)].connected_frame, 7);
        assert_eq!(c[&(0, 2)].pair_frame, 28);
        // Two parallel non-loop edges would cancel. An unrooted circle has V=0.
        assert!(!c.contains_key(&(2, 2)));
        let theta = &c[&(2, 3)];
        assert_eq!((theta.connected_frame, theta.connected_cubic), (6, 1));
        // Independent reversals of two petals at a common junction.
        assert_eq!(c[&(1, 2)].connected_frame, 28);
        assert_eq!(c[&(1, 2)].connected_cubic, c[&(0, 2)].pair_cubic);
        for e in 1..=4 {
            let n: u64 = c
                .iter()
                .filter(|((_, d), _)| *d <= e)
                .map(|(_, x)| x.connected_frame + x.pair_frame)
                .sum();
            assert!(((n + 1) as f64).log2() <= upper_bits(e as f64, 1.));
        }
    }
}

use crate::crystal::SlipPlane;
use crate::network::{DislocationNet, SimParams};
use crate::topology::extract_patterns;
use crate::vec3::{nullspace_projector, segment_closest_points, Mat3, Vec3};

type Edge = (usize, usize, Burgers);
type Edges = Vec<Edge>;

fn directed_edge(u: usize, v: usize, b: Burgers) -> Edge {
    if u < v {
        (u, v, b)
    } else if v < u {
        (v, u, b.neg())
    } else {
        (u, u, b.min(b.neg()))
    }
}

fn perm_edges(edges: &[Edge], p: &[usize], g: &OhOp) -> Edges {
    let mut key: Edges = edges
        .iter()
        .map(|&(u, v, b)| directed_edge(p[u], p[v], b.apply_oh(g)))
        .collect();
    key.sort_unstable();
    key
}

// Refine vertex partitions by outgoing signed flux and neighboring color.
// Individualize a vertex only in an unresolved color class. This also handles
// new pulse products without allocating n! vertex permutations.
fn canonical_edges(n: usize, edges: &[Edge]) -> Edges {
    fn visit(mut color: Vec<usize>, edges: &[Edge]) -> Edges {
        loop {
            let mut profiles: Vec<_> = color.iter().map(|&c| (c, Vec::new())).collect();
            for &(u, v, b) in edges {
                profiles[u].1.push((color[v], b));
                profiles[v].1.push((color[u], b.neg()));
            }
            for (_, arms) in &mut profiles {
                arms.sort_unstable();
            }
            let mut types = profiles.clone();
            types.sort_unstable();
            types.dedup();
            let next: Vec<_> = profiles
                .iter()
                .map(|s| types.binary_search(s).unwrap())
                .collect();
            if types.len() == color.len() {
                return perm_edges(edges, &next, &OhOp::IDENTITY);
            }
            if color != next {
                color = next;
                continue;
            }
            let mut cells = vec![Vec::new(); types.len()];
            for (i, &c) in color.iter().enumerate() {
                cells[c].push(i);
            }
            let cell = cells
                .iter()
                .filter(|c| c.len() > 1)
                .min_by_key(|c| c.len())
                .unwrap();
            return cell
                .iter()
                .map(|&u| {
                    let mut split = color.clone();
                    split[u] = cells.len();
                    visit(split, edges)
                })
                .min()
                .unwrap();
        }
    }
    visit(vec![0; n], edges)
}

fn frame_orbit(n: usize, edges: &[Edge]) -> BTreeSet<Edges> {
    OhOp::all_48()
        .iter()
        .map(|g| {
            let rotated: Edges = edges
                .iter()
                .map(|&(u, v, b)| (u, v, b.apply_oh(g)))
                .collect();
            canonical_edges(n, &rotated)
        })
        .collect()
}

// Independent explicit enumeration for the junction motifs used in DDD.
// Use a forced last arm wherever possible and reject opposite parallel arms.
fn motif_flows(ends: &[(usize, usize)], limit: usize) -> Vec<Edges> {
    fn visit(
        i: usize,
        ends: &[(usize, usize)],
        a: &[Burgers],
        res: &mut [Burgers],
        edges: &mut Edges,
        keys: &mut BTreeSet<Edges>,
        out: &mut Vec<Edges>,
        limit: usize,
    ) {
        if out.len() >= limit {
            return;
        }
        if i == ends.len() {
            let orbit = frame_orbit(res.len(), edges);
            let key = orbit.first().unwrap().clone();
            if keys.insert(key) {
                out.push(edges.clone());
            }
            return;
        }
        let (u, v) = ends[i];
        let last = |w| !ends[i + 1..].iter().any(|&(x, y)| x == w || y == w);
        let (lu, lv) = (last(u), last(v));
        for &b in a {
            if (lu && b != res[u].neg())
                || (lv && b != res[v])
                || edges
                    .iter()
                    .any(|&(x, y, c)| x == u && y == v && (c > b || c == b.neg()))
            {
                continue;
            }
            res[u] = res[u].add(b);
            res[v] = res[v].add(b.neg());
            edges.push((u, v, b));
            visit(i + 1, ends, a, res, edges, keys, out, limit);
            edges.pop();
            res[u] = res[u].add(b.neg());
            res[v] = res[v].add(b);
            if out.len() >= limit {
                return;
            }
        }
    }
    let n = 1 + ends.iter().map(|e| e.1).max().unwrap();
    let mut out = Vec::new();
    visit(
        0,
        ends,
        &alphabet(),
        &mut vec![Burgers::ZERO; n],
        &mut vec![],
        &mut BTreeSet::new(),
        &mut out,
        limit,
    );
    out
}

fn planes(b: Burgers) -> Vec<SlipPlane> {
    let mut p = b.slip_planes_110();
    p.extend(
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
            .map(SlipPlane)
            .into_iter()
            .filter(|&p| b.can_glide_on(p)),
    );
    p
}

// Rows are n_e dot (x_v - x_u) = 0. Shared vertex coordinates enforce
// every cycle closure. Gauge fixing sets the three coordinates of x_0 to 0.
fn closure_basis(n: usize, edges: &[Edge], pl: &[SlipPlane]) -> Vec<Vec<f64>> {
    let cols = 3 * (n - 1);
    let mut rows: Vec<Vec<f64>> = edges
        .iter()
        .zip(pl)
        .map(|(&(u, v, _), p)| {
            let mut r = vec![0.; cols];
            for (w, s) in [(u, -1.), (v, 1.)] {
                if w > 0 {
                    for j in 0..3 {
                        r[3 * (w - 1) + j] += s * p.0[j] as f64;
                    }
                }
            }
            r
        })
        .collect();
    let mut pivots = Vec::new();
    for col in 0..cols {
        let rank = pivots.len();
        let Some(j) = (rank..rows.len()).find(|&j| rows[j][col].abs() > 1e-9) else {
            continue;
        };
        rows.swap(rank, j);
        let scale = rows[rank][col];
        for x in &mut rows[rank] {
            *x /= scale;
        }
        for i in 0..rows.len() {
            if i == rank {
                continue;
            }
            let scale = rows[i][col];
            for k in col..cols {
                rows[i][k] -= scale * rows[rank][k];
            }
        }
        pivots.push(col);
    }
    (0..cols)
        .filter(|j| !pivots.contains(j))
        .map(|j| {
            let mut x = vec![0.; cols];
            x[j] = 1.;
            for (i, &k) in pivots.iter().enumerate() {
                x[k] = -rows[i][j];
            }
            x
        })
        .collect()
}

struct Sample(u64);
impl Sample {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn unit(&mut self) -> f64 {
        ((self.next() >> 11) as f64) / (1u64 << 53) as f64
    }
}

fn separation(net: &DislocationNet) -> f64 {
    let seg = net.segments();
    let mut min = f64::INFINITY;
    for (i, s) in seg.iter().enumerate() {
        let a = net.node(s.u).pos;
        let b = net.node(s.v).pos;
        min = min.min((a - b).norm());
        for t in &seg[i + 1..] {
            if s.u != t.u && s.u != t.v && s.v != t.u && s.v != t.v {
                min = min.min(segment_closest_points(a, b, net.node(t.u).pos, net.node(t.v).pos).2);
            } else {
                let (u, v, w) = if s.u == t.u {
                    (s.u, s.v, t.v)
                } else if s.u == t.v {
                    (s.u, s.v, t.u)
                } else if s.v == t.u {
                    (s.v, s.u, t.v)
                } else {
                    (s.v, s.u, t.u)
                };
                let p = net.node(v).pos - net.node(u).pos;
                let q = net.node(w).pos - net.node(u).pos;
                let l = p.norm().min(q.norm());
                if l > 0. {
                    min = min.min((p / p.norm() - q / q.norm()).norm() * l);
                }
            }
        }
    }
    min
}

fn chord_witness(edges: &[Edge], variant: u64) -> Option<DislocationNet> {
    let n = edges.iter().map(|e| e.1 + 1).max().unwrap();
    chord_certificate(n, edges).expect("integer chord certificate");
    let possible: Vec<_> = edges.iter().map(|e| planes(e.2)).collect();
    let mut rand = Sample(0x15e5_d8ca_7b3f_911d ^ variant);
    let mut best = 0.;
    let mut winner = None;
    for _ in 0..1200 {
        let pl: Vec<_> = possible
            .iter()
            .map(|p| p[(rand.next() as usize) % p.len()])
            .collect();
        let mut coords = vec![0.; (n - 1) * 3];
        for vec in closure_basis(n, edges, &pl) {
            let a = 2. * rand.unit() - 1.;
            for (x, v) in coords.iter_mut().zip(vec) {
                *x += a * v;
            }
        }
        let mut pos = vec![Vec3::ZERO];
        pos.extend(coords.chunks_exact(3).map(|p| Vec3::new(p[0], p[1], p[2])));
        if (0..n).any(|i| pos[..i].iter().any(|&p| (p - pos[i]).norm() < 1e-6)) {
            continue;
        }
        let mut net = DislocationNet::new();
        for &p in &pos {
            net.alloc_node(p);
        }
        for (i, &(u, v, b)) in edges.iter().enumerate() {
            if edges.iter().filter(|e| e.0 == u && e.1 == v).count() == 1 {
                net.connect(u, v, b, pl[i]);
            } else {
                let chord = pos[v] - pos[u];
                let offset = pl[i].unit_normal().unwrap().cross(chord) * (rand.unit() * 1.8 - 0.9);
                let w = net.alloc_node((pos[u] + pos[v]) * 0.5 + offset);
                net.connect(u, w, b, pl[i]);
                net.connect(w, v, b, pl[i]);
            }
        }
        let mean = net.total_line_length() / edges.len() as f64;
        let locked = (0..n)
            .filter(|&i| {
                let normals: Vec<_> = net
                    .node(i)
                    .arms
                    .iter()
                    .filter_map(|a| a.plane.unit_normal())
                    .collect();
                nullspace_projector(&normals).0 == 3
            })
            .count();
        let gap = separation(&net) / mean;
        if gap <= 1e-5 {
            continue;
        }
        let score = if variant == 0 {
            gap * (1. + 2. * locked as f64 / n as f64)
        } else {
            // Prefer a non-flat cage with as many independently constrained
            // junctions as possible, then use clearance to break ties.
            let volume = (pos[1] - pos[0])
                .dot((pos[2] - pos[0]).cross(pos[3] - pos[0]))
                .abs();
            if volume < 0.01 * mean.powi(3) {
                continue;
            }
            locked as f64 + gap
        };
        if score > best && net.check_invariants().is_ok() {
            best = score;
            for id in net.active_node_ids() {
                net.node_mut(id).pos = net.node(id).pos / mean;
            }
            winner = Some(net);
        }
    }
    winner
}

fn prismatic(b: Burgers, sides: usize) -> DislocationNet {
    let axis = b.to_cartesian().normalized().unwrap();
    let normals = planes(b);
    let p0 = normals[0].unit_normal().unwrap();
    let p1 = normals
        .iter()
        .filter_map(|p| p.unit_normal())
        .find(|p| p.dot(p0).abs() < 0.9)
        .unwrap();
    let u = p0.cross(axis);
    let v = p1.cross(axis);
    let pts = if sides == 3 && b.is_junction_100() {
        vec![Vec3::ZERO, Vec3::Y, Vec3::Y + Vec3::Z]
    } else if sides == 3 {
        // For <111>, choose signed edge directions 120 degrees apart.
        let v = if u.dot(v) > 0. { -v } else { v };
        vec![Vec3::ZERO, u, u + v]
    } else {
        vec![Vec3::ZERO, u, u + v, v]
    };
    let mut net = DislocationNet::new();
    net.add_closed_loop(&pts, b, None);
    net
}

#[derive(Clone)]
pub struct Seed {
    pub name: String,
    pub net: DislocationNet,
}

/// Deterministic representatives and solved branch-plane embeddings.
pub fn seeds() -> Vec<Seed> {
    let mut out = Vec::new();
    for (name, ends, limit) in [
        ("theta", vec![(0, 1); 3], usize::MAX),
        ("four-arm", vec![(0, 1); 4], usize::MAX),
        (
            "K4",
            vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
            usize::MAX,
        ),
        (
            "four-cage",
            vec![
                (0, 1),
                (0, 1),
                (0, 3),
                (0, 3),
                (1, 2),
                (1, 2),
                (2, 3),
                (2, 3),
            ],
            2,
        ),
        (
            "prism",
            vec![
                (0, 1),
                (0, 2),
                (0, 3),
                (1, 2),
                (1, 4),
                (2, 5),
                (3, 4),
                (3, 5),
                (4, 5),
            ],
            1,
        ),
    ] {
        for (i, edges) in motif_flows(&ends, limit).iter().enumerate() {
            let key = format!("{name}-{}", i + 1);
            if let Some(net) = chord_witness(edges, 0) {
                out.push(Seed {
                    name: key.clone(),
                    net,
                });
            }
            if name == "K4" {
                if let Some(net) = chord_witness(edges, 1) {
                    out.push(Seed {
                        name: format!("{key}.B"),
                        net,
                    });
                }
            }
        }
    }
    for (name, b, sides) in [
        ("triangle-111", Burgers::B111_PPP, 3),
        ("rhombus-111", Burgers::B111_PPP, 4),
        ("square-100", Burgers([2, 0, 0]), 4),
        ("triangle-100", Burgers([2, 0, 0]), 3),
    ] {
        out.push(Seed {
            name: name.into(),
            net: prismatic(b, sides),
        });
    }
    let mut smooth = DislocationNet::new();
    let b = Burgers::B111_PPP;
    let pl = b.slip_planes_110()[0];
    let u = b.to_cartesian();
    let v = pl.unit_normal().unwrap().cross(u);
    smooth.add_closed_loop(&[u, v, -u, -v], b, Some(pl));
    out.push(Seed {
        name: "glide-loop".into(),
        net: smooth,
    });
    let mut axial = DislocationNet::new();
    axial.add_closed_loop(
        &[Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y],
        Burgers([2, 0, 0]),
        Some(SlipPlane([0, 0, 1])),
    );
    out.push(Seed {
        name: "glide-100".into(),
        net: axial,
    });
    out.push(Seed {
        name: "Hopf-glide".into(),
        net: crate::search::build_hopf_linked_loops(1.),
    });
    // Two square prismatic loops in transverse planes, threaded once.
    let mut linked = DislocationNet::new();
    for (x, y, b, c) in [
        (Vec3::X, Vec3::Y, Burgers([0, 0, 2]), Vec3::ZERO),
        (Vec3::Z, Vec3::Y, Burgers([2, 0, 0]), Vec3::Y * 0.5),
    ] {
        linked.add_closed_loop(
            &[
                c - x * 0.5 - y * 0.5,
                c + x * 0.5 - y * 0.5,
                c + x * 0.5 + y * 0.5,
                c - x * 0.5 + y * 0.5,
            ],
            b,
            None,
        );
    }
    out.push(Seed {
        name: "Hopf-prismatic".into(),
        net: linked,
    });
    // Keep one geometry per small-shell orbit, including the pre-existing
    // glissile Hopf witness. K4 explicitly exercises a second realization.
    let mut known = BTreeSet::new();
    let key = |s: &Seed| {
        let sig = signature(&s.net).0;
        (
            frame_orbit(sig.n, &sig.edges).first().unwrap().clone(),
            sig.links,
        )
    };
    for seed in out.iter().filter(|s| signature(&s.net).0.edges.len() <= 3) {
        known.insert(key(seed));
    }
    out.extend(petal_seeds().into_iter().filter(|s| known.insert(key(s))));
    for s in &mut out {
        assert!(s.net.check_invariants().is_ok());
        assert!(s.net.segments().iter().all(|e| !e.plane.is_unconstrained()));
        let branches = extract_patterns(&s.net, 0.)
            .iter()
            .map(|p| p.branches.len())
            .sum::<usize>();
        let mean = s.net.total_line_length() / branches as f64;
        for id in s.net.active_node_ids() {
            s.net.node_mut(id).pos = s.net.node(id).pos / mean;
        }
    }
    out
}

#[derive(Clone, Default, PartialEq, Eq)]
struct Signature {
    n: usize,
    edges: Edges,
    links: Vec<i32>,
}

fn signature(net: &DislocationNet) -> (Signature, f64) {
    let mut s = Signature::default();
    let mut min = f64::INFINITY;
    for p in extract_patterns(net, 0.) {
        for arm in p.branches {
            s.edges
                .push(directed_edge(s.n + arm.from, s.n + arm.to, arm.b));
            min = min.min(arm.arc_len);
            if !arm.is_closed_loop {
                min = min.min(arm.span.norm());
            }
        }
        s.n += p.vertex_positions.len();
        s.links.extend(p.cycle_link_signature);
    }
    s.edges.sort_unstable();
    s.links.sort_unstable();
    (s, min)
}

impl Signature {
    fn same(&self, other: &Self) -> bool {
        if self == other {
            return true;
        }
        if self.n != other.n || self.edges.len() != other.edges.len() || self.links != other.links {
            return false;
        }
        canonical_edges(self.n, &self.edges) == canonical_edges(other.n, &other.edges)
    }
}

pub fn frank(net: &DislocationNet) -> f64 {
    net.segments()
        .iter()
        .map(|s| {
            (net.node(s.v).pos - net.node(s.u).pos).norm() * (s.b.norm_sq_thirds() as f64 / 3.)
        })
        .sum()
}

pub const REGIMES: [(f64, f64); 5] = [
    (0., 0.),
    (2e-4, 0.005),
    (2e-4, 0.025),
    (2e-3, 0.005),
    (2e-3, 0.025),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    Arrest,
    Reaction,
    Core,
    Unresolved,
    Invalid,
    OutsideAlphabet,
}

fn dt(net: &DislocationNet) -> f64 {
    let shortest = net
        .segments()
        .iter()
        .map(|s| (net.node(s.v).pos - net.node(s.u).pos).norm_sq())
        .fold(f64::INFINITY, f64::min);
    (shortest * 0.14).clamp(0.5, 100.)
}

fn check_state(net: &DislocationNet) -> Result<(), Outcome> {
    net.check_invariants().map_err(|_| Outcome::Invalid)?;
    if net
        .segments()
        .iter()
        .any(|s| s.plane.is_unconstrained() || !(s.b.is_glissile_111() || s.b.is_junction_100()))
    {
        return Err(Outcome::OutsideAlphabet);
    }
    Ok(())
}

fn relax(
    net: &mut DislocationNet,
    p: &SimParams,
    initial: Option<&Signature>,
    max_steps: usize,
) -> (Outcome, f64) {
    let mut quiet = 0;
    let mut quiet_graph: Option<Signature> = None;
    let mut residual = f64::INFINITY;
    for _ in 0..max_steps {
        net.step(Mat3::ZERO, p, dt(net));
        if let Err(outcome) = check_state(net) {
            return (outcome, f64::NAN);
        }
        let (s, min_len) = signature(net);
        if initial.is_some()
            && s.edges.iter().enumerate().any(|(idx, &(u, v, b))| {
                u != v
                    && s.edges[idx + 1..]
                        .iter()
                        .any(|&(x, y, c)| x == u && y == v && c == b.neg())
            })
        {
            return (Outcome::OutsideAlphabet, f64::NAN);
        }
        if initial.is_some_and(|init| !init.same(&s)) {
            return (Outcome::Reaction, f64::NAN);
        }
        if initial.is_some() && min_len <= p.r_ann {
            return (Outcome::Core, f64::NAN);
        }
        // Evaluate at the corrected, post-reaction, remeshed coordinates.
        // step() leaves predictor velocities on old nodes and zeros on new ones.
        net.compute_forces_and_velocities(Mat3::ZERO, p);
        if net.nodes.iter().flatten().any(|n| !n.vel.is_finite()) {
            return (Outcome::Invalid, f64::NAN);
        }
        residual = net
            .nodes
            .iter()
            .flatten()
            .map(|n| n.vel.norm())
            .fold(0., f64::max);
        if residual <= 1e-6 {
            if quiet_graph
                .as_ref()
                .is_some_and(|previous| !previous.same(&s))
            {
                quiet = 0;
            }
            quiet_graph = Some(s);
            quiet += 1;
        } else {
            quiet = 0;
            quiet_graph = None;
        }
        if quiet >= 3 {
            let outcome = if min_len > p.r_ann {
                Outcome::Arrest
            } else {
                Outcome::Core
            };
            return (outcome, residual);
        }
    }
    (Outcome::Unresolved, residual)
}

#[derive(Clone)]
pub struct Trial {
    pub name: String,
    pub regime: usize,
    pub status: Outcome,
    pub energy: f64,
    pub initial_energy: f64,
    pub speed: f64,
    pub elapsed: f64,
    pub net: DislocationNet,
}

fn parameters(regime: usize) -> SimParams {
    let (t, j) = REGIMES[regime];
    SimParams {
        peierls_screw: t,
        peierls_edge: t,
        peierls_junction_100: j,
        ..SimParams::default()
    }
}

pub fn trial(seed: &Seed, scale: usize, regime: usize, steps: usize) -> Trial {
    let mut net = seed.net.clone();
    for id in net.active_node_ids() {
        net.node_mut(id).pos = net.node(id).pos * scale as f64;
    }
    relax_realization(&seed.name, net, regime, steps)
}

/// Test an existing, dimensioned realization under a new mobility law.
pub fn relax_realization(
    name: &str,
    mut net: DislocationNet,
    regime: usize,
    steps: usize,
) -> Trial {
    let start = net.time;
    let p = parameters(regime);
    let initial = signature(&net).0;
    let initial_energy = frank(&net);
    net.remesh(&p);
    let (status, speed) = relax(&mut net, &p, Some(&initial), steps);
    Trial {
        name: name.to_string(),
        regime,
        status,
        energy: frank(&net),
        initial_energy,
        speed,
        elapsed: net.time - start,
        net,
    }
}

/// Map geometry variants onto their first cubic class representative. The
/// second component is its exact multiplicity in a fixed crystal frame.
pub fn seed_classes(seeds: &[Seed]) -> Vec<(usize, usize)> {
    let mut classes = BTreeMap::new();
    seeds
        .iter()
        .enumerate()
        .map(|(i, seed)| {
            let s = signature(&seed.net).0;
            let orbit = frame_orbit(s.n, &s.edges);
            let key = (orbit.first().unwrap().clone(), s.links);
            (*classes.entry(key).or_insert(i), orbit.len())
        })
        .collect()
}

impl Seed {
    /// Signed relaxation-volume proxy in Burgers-length units cubed.
    pub fn prismatic_volume(&self) -> f64 {
        self.net
            .segments()
            .into_iter()
            .map(|s| {
                s.b.to_cartesian()
                    .dot(self.net.node(s.u).pos.cross(self.net.node(s.v).pos))
                    * 0.5
            })
            .sum()
    }

    pub fn metadata(&self) -> (usize, usize, Vec<i32>) {
        let s = signature(&self.net).0;
        let locked = self
            .net
            .nodes
            .iter()
            .flatten()
            .filter(|n| {
                let normals: Vec<_> = n
                    .arms
                    .iter()
                    .filter_map(|a| a.plane.unit_normal())
                    .collect();
                nullspace_projector(&normals).0 == 3
            })
            .count();
        (s.edges.len(), locked, s.links)
    }

    pub fn physical_vertices(&self) -> usize {
        self.net
            .active_node_ids()
            .into_iter()
            .filter(|&i| self.net.is_physical_or_corner_node(i))
            .count()
    }
}

/// Frobenius-normalized traceless stress paths. The three diagonal differences
/// sum to zero while the three off-diagonal tensors are independent.
fn stresses() -> [Mat3; 6] {
    let mut all = [Mat3::ZERO; 6];
    for i in 0..3 {
        let j = (i + 1) % 3;
        all[i].0[i][j] = 1.;
        all[i].0[j][i] = 1.;
        all[3 + i].0[i][i] = 1.;
        all[3 + i].0[j][j] = -1.;
    }
    all.map(|s| s * (1. / 2f64.sqrt()))
}

pub fn pulse(
    t: &Trial,
    axis: usize,
    amplitude: f64,
    duration: f64,
    seeds: &[Seed],
    steps: usize,
) -> (Outcome, String) {
    assert_eq!(t.status, Outcome::Arrest);
    let p = parameters(t.regime);
    let mut net = t.net.clone();
    let target = net.time + duration;
    let stress = stresses()[axis] * amplitude;
    let mut complete = false;
    for _ in 0..steps {
        let left = target - net.time;
        if left <= 1e-7 {
            complete = true;
            break;
        }
        net.step(stress, &p, dt(&net).min(left));
        if let Err(outcome) = check_state(&net) {
            return (outcome, "-".into());
        }
    }
    if !complete && net.time + 1e-7 < target {
        return (Outcome::Unresolved, "-".into());
    }
    let status = relax(&mut net, &p, None, steps).0;
    if status != Outcome::Arrest {
        return (status, "-".into());
    }
    (status, product_name(&net, seeds))
}

fn product_name(net: &DislocationNet, seeds: &[Seed]) -> String {
    let s = signature(net).0;
    if s.edges.is_empty() {
        return "empty".into();
    }
    for seed in seeds {
        if s.same(&signature(&seed.net).0) {
            return seed.name.split('.').next().unwrap().into();
        }
    }
    let key = canonical_edges(s.n, &s.edges);
    format!("graph{:?}-lk{:?}", key, s.links)
        .replace(' ', "")
        .replace(',', "/")
}

/// Follow a rejected seed past its first topology change to a quiescent product.
pub fn quench_product(t: &Trial, seeds: &[Seed], steps: usize) -> (String, Outcome, String) {
    if matches!(t.status, Outcome::Invalid | Outcome::OutsideAlphabet) {
        return ("-".into(), t.status, "-".into());
    }
    let first = product_name(&t.net, seeds);
    let mut net = t.net.clone();
    let outcome = relax(&mut net, &parameters(t.regime), None, steps).0;
    let dest = if outcome == Outcome::Arrest {
        product_name(&net, seeds)
    } else {
        "-".into()
    };
    (first, outcome, dest)
}

/// An integer solution of the branch chord/plane equations. Within each
/// support plane, branches can be drawn as disjoint polygonal arcs (see the
/// nine-edge planarity argument in CAPACITY.md). The coordinates describe
/// physical endpoints, not the mobile DDD mesh between them.
pub struct ChordCertificate {
    pub positions: Vec<[i32; 3]>,
    pub normals: Vec<SlipPlane>,
}

pub fn chord_certificate(
    n: usize,
    edges: &[(usize, usize, Burgers)],
) -> Result<ChordCertificate, &'static str> {
    if n == 0 || n > 9 || edges.is_empty() || edges.len() > 9 {
        return Err("outside nine-branch shell");
    }
    let mut arms = vec![Vec::new(); n];
    let mut flux = vec![Burgers::ZERO; n];
    let mut normalized = Vec::new();
    for (i, &(u, v, b)) in edges.iter().enumerate() {
        if u >= n || v >= n || !(b.is_glissile_111() || b.is_junction_100()) {
            return Err("invalid arm");
        }
        let (x, y, c) = directed_edge(u, v, b);
        if u != v && normalized.contains(&(x, y, c.neg())) {
            return Err("opposite parallel arms");
        }
        normalized.push((x, y, c));
        arms[u].push(i);
        arms[v].push(i);
        flux[u] = flux[u].add(b);
        flux[v] = flux[v].add(b.neg());
    }
    if flux.iter().any(|b| !b.is_zero()) || arms.iter().any(|a| a.len() < 2) {
        return Err("open flux");
    }
    let mut positions: Vec<_> = (0..n).map(|i| [1000 * i as i32, 0, 0]).collect();
    let mut normals = vec![SlipPlane::UNCONSTRAINED; edges.len()];
    let mut used = vec![false; edges.len()];
    // Trace from a junction first. What remains consists of corner cycles
    // or the one-dummy-vertex representation of a smooth loop.
    let order: Vec<_> = (0..n)
        .filter(|&v| arms[v].len() > 2)
        .chain((0..n).filter(|&v| arms[v].len() == 2))
        .collect();
    for start in order {
        for &first in &arms[start] {
            if used[first] {
                continue;
            }
            let pure = arms[start].len() == 2;
            let mut path = Vec::new();
            let mut v = start;
            let mut i = first;
            loop {
                used[i] = true;
                let (u, w, _) = edges[i];
                v = if u == v { w } else { u };
                path.push((i, v));
                if arms[v].len() != 2 || v == start {
                    break;
                }
                i = *arms[v].iter().find(|&&e| e != i).ok_or("broken chain")?;
            }
            let b = edges[first].2;
            let mut allowed = planes(b);
            // Disjoint plane families for axial and diagonal chains. A pure odd
            // <100> polygon may also need a third normal.
            if b.is_junction_100() {
                allowed.sort_by_key(|p| p.0.iter().filter(|&&x| x != 0).count());
            }
            let main = allowed
                .iter()
                .position(|p| {
                    p.0[0] == 0
                        && (!b.is_junction_100() || p.0.iter().filter(|&&x| x != 0).count() == 1)
                })
                .unwrap();
            allowed.swap(0, main);
            let base = positions[v];
            for (j, &(e, w)) in path.iter().enumerate() {
                let last = j + 1 == path.len();
                let color = if pure && last && j > 0 && j % 2 == 0 {
                    2
                } else {
                    j % 2
                };
                normals[e] = allowed[color];
                if !last {
                    positions[w] = std::array::from_fn(|d| base[d] + (w as i32 + 1) * b.0[d]);
                }
            }
        }
    }
    if positions.iter().collect::<BTreeSet<_>>().len() != n {
        return Err("coincident vertices");
    }
    for (i, &(u, v, b)) in edges.iter().enumerate() {
        if !b.can_glide_on(normals[i])
            || (0..3)
                .map(|d| (positions[u][d] - positions[v][d]) * normals[i].0[d])
                .sum::<i32>()
                != 0
        {
            return Err("chord constraint failed");
        }
    }
    if arms
        .iter()
        .any(|a| a.len() == 2 && a[0] != a[1] && normals[a[0]] == normals[a[1]])
    {
        return Err("smooth subdivision");
    }
    Ok(ChordCertificate { positions, normals })
}

// All orbit representatives with <=3 branches that involve smooth unrooted
// loops or bouquets. Each loop is a single planar branch, sampled by a polygon.
fn petal_seeds() -> Vec<Seed> {
    use crate::topology::gauss_linking_number;
    let axes: Vec<_> = alphabet().into_iter().step_by(2).collect();
    let mut out = Vec::new();
    for (attached, linked) in [(2, false), (3, false), (1, true), (2, true)] {
        let count = attached + usize::from(linked);
        let mut keys = BTreeSet::new();
        for code in 0..7usize.pow(count as u32) {
            let mut digits = code;
            let labels: Vec<_> = (0..count)
                .map(|_| {
                    let b = axes[digits % 7];
                    digits /= 7;
                    b
                })
                .collect();
            let edges: Edges = labels
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let v = usize::from(i >= attached);
                    (v, v, b)
                })
                .collect();
            let n = 1 + usize::from(linked);
            if !keys.insert(frame_orbit(n, &edges).first().unwrap().clone()) {
                continue;
            }
            let mut rng = Sample(0x3756_a08f_189c_5317);
            let mut best = 0.;
            let mut winner = None;
            for _ in 0..160 {
                let mut net = DislocationNet::new();
                let origin = net.alloc_node(Vec3::ZERO);
                let mut loops = Vec::new();
                for (i, &b) in labels.iter().enumerate() {
                    let allowed = planes(b);
                    let p = allowed[(rng.next() as usize) % allowed.len()];
                    let normal = p.unit_normal().unwrap();
                    let x = b.to_cartesian().normalized().unwrap();
                    let y = normal.cross(x);
                    let angle = rng.unit() * std::f64::consts::TAU;
                    let u = x * angle.cos() + y * angle.sin();
                    let v = normal.cross(u);
                    let pts = if i < attached {
                        [Vec3::ZERO, u * 0.5 + v * 0.4, u, u * 0.5 - v * 0.4]
                    } else {
                        let first: &[Vec3; 4] = &loops[0];
                        let mid = (first[1] + first[2]) * 0.5;
                        [
                            mid + u * 0.32,
                            mid + v * 0.32,
                            mid - u * 0.32,
                            mid - v * 0.32,
                        ]
                    };
                    if i < attached {
                        let mut ids = vec![origin];
                        ids.extend(pts[1..].iter().map(|&v| net.alloc_node(v)));
                        for k in 0..4 {
                            net.connect(ids[k], ids[(k + 1) % 4], b, p);
                        }
                    } else {
                        net.add_closed_loop(&pts, b, Some(p));
                    }
                    loops.push(pts);
                }
                if linked && gauss_linking_number(&loops[0], &loops[attached]).abs() != 1 {
                    continue;
                }
                let score = separation(&net);
                if score > best {
                    best = score;
                    winner = Some(net);
                }
            }
            assert!(best > 1e-6, "no separated petal witness");
            let name = format!(
                "{}{}-{}",
                if linked { "link" } else { "bouquet" },
                count,
                keys.len()
            );
            out.push(Seed {
                name,
                net: winner.unwrap(),
            });
        }
    }
    out
}

#[cfg(test)]
mod witness_tests {
    use super::*;
    #[test]
    fn certificates_preserve_flux_corners_and_parallel_edges() {
        let b = Burgers::B111_PPP;
        let t = Burgers([1, -1, -1]);
        let z = b.add(t).neg();
        let edges = [(0, 1, b), (0, 1, t), (0, 2, z), (2, 3, z), (3, 1, z)];
        let c = chord_certificate(4, &edges).unwrap();
        assert!(c.normals[2] != c.normals[3] && c.normals[3] != c.normals[4]);
        let bad = [
            (0, 1, b),
            (0, 1, Burgers([-1, 1, 1])),
            (0, 1, Burgers([1, -1, 1])),
            (0, 1, b.neg()),
        ];
        assert!(chord_certificate(2, &bad).is_err());
        assert!(chord_certificate(2, &[(0, 1, b), (0, 1, b.neg())]).is_err());
    }

    #[test]
    fn small_shell_has_a_geometric_witness_for_each_orbit() {
        let mut keys = BTreeMap::new();
        for seed in seeds() {
            let (s, min) = signature(&seed.net);
            assert!(min > 0. && separation(&seed.net) > 1e-7);
            if s.edges.len() > 3 {
                continue;
            }
            let orbit = frame_orbit(s.n, &s.edges);
            keys.insert((orbit.first().unwrap().clone(), s.links), orbit.len());
        }
        let c = census(3, 3);
        assert_eq!(
            keys.len() as u64,
            c.values()
                .map(|c| c.connected_cubic + c.pair_cubic)
                .sum::<u64>()
        );
        assert_eq!(
            keys.values().sum::<usize>() as u64,
            c.values()
                .map(|c| c.connected_frame + c.pair_frame)
                .sum::<u64>()
        );
    }

    #[test]
    fn prismatic_triangle_preserves_volume_under_zero_drive() {
        let net = prismatic(Burgers::B111_PPP, 3);
        let p = net.node(1).pos - net.node(0).pos;
        let q = net.node(2).pos - net.node(0).pos;
        assert!((p.cross(q).dot(Burgers::B111_PPP.to_cartesian())).abs() > 0.8);
        let seed = Seed {
            name: "triangle".into(),
            net,
        };
        let t = trial(&seed, 30, 0, 10);
        assert_eq!(t.status, Outcome::Arrest);
        assert!((t.energy - 90.).abs() < 1e-6);
    }
}
