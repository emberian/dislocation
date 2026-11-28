//! Finite BCC Burgers-labelled graph alphabet and zero-drive DDD witnesses.
use crate::crystal::{Burgers, OhOp};
use std::collections::{BTreeMap, BTreeSet, HashMap};

type Poly = BTreeMap<(usize, usize), u64>;
type Cell = (usize, usize, usize); // endpoints and multiplicity
type Shape = Vec<Cell>;

fn alphabet() -> Vec<Burgers> {
    let mut a = Vec::new();
    for b in Burgers::FOUR_111.into_iter().chain([
        Burgers([2, 0, 0]), Burgers([0, 2, 0]), Burgers([0, 0, 2])
    ]) { a.extend([b, b.neg()]); }
    a
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    fn visit(i: usize, p: &mut [usize], out: &mut Vec<Vec<usize>>) {
        if i == p.len() { out.push(p.to_vec()); return; }
        for j in i..p.len() {
            p.swap(i, j); visit(i+1, p, out); p.swap(i,j);
        }
    }
    let mut out = Vec::new();
    visit(0, &mut (0..n).collect::<Vec<_>>(), &mut out);
    out
}

fn perm_shape(s: &[Cell], p: &[usize]) -> Shape {
    let mut result: Shape = s.iter().map(|&(a,b,m)| {
        (p[a].min(p[b]),p[a].max(p[b]),m)
    }).collect();
    result.sort_unstable();
    result
}

// Grow connected supports by adding an edge, including a loop or a new vertex.
// Degree partitioning limits vertex permutations during canonical augmentation.
fn shape_key(s: &[Cell], n: usize, perms: &[Vec<usize>]) -> Shape {
    let mut deg = vec![0;n];
    for &(u,v,m) in s {deg[u]+=m; deg[v]+=m;}
    let mut sorted=deg.clone(); sorted.sort_unstable();
    perms.iter().filter(|p| (0..n).all(|i| deg[i]==sorted[p[i]]))
        .map(|p| perm_shape(s,p)).min().unwrap()
}

fn shapes(vmax: usize, emax:usize) -> Vec<(usize,Shape)> {
    let perms:Vec<_>=(0..=vmax).map(permutations).collect();
    let mut current=BTreeSet::from([(1,Shape::new())]);
    let mut result=Vec::new();
    for _ in 0..emax {
        let mut next=BTreeSet::new();
        for (n,s) in current {
            for u in 0..n {for v in u..=(n.min(vmax-1)) {
                let nv=n.max(v+1);
                let mut t=s.clone();
                if let Some(c)=t.iter_mut().find(|c| c.0==u && c.1==v) {c.2+=1;}
                else {t.push((u,v,1));}
                next.insert((nv,shape_key(&t,nv,&perms[nv])));
            }}
        }
        for (n,s) in &next {
            let mut nonloop=vec![0;*n];
            for &(u,v,m) in s {if u!=v {nonloop[u]+=m; nonloop[v]+=m;}}
            if (*n==1 && s[0].2>=2) || (*n>1 && nonloop.iter().all(|&d| d>=2)) {
                result.push((*n,s.clone()));
            }
        }
        current=next;
    }
    result
}

// A multiset of parallel labels fixed after carrying it once around a cell
// orbit. Opposite flux on parallel non-loop edges is excluded. Self-loop
// directions are independent gauges. Group the surviving bags by net flux.
#[derive(Default)]
struct Bags {
    cache: HashMap<(usize, bool, [usize;14]), Vec<(Burgers,u64)>>,
}

impl Bags {
    fn get(&mut self,m:usize,is_loop:bool,map:[usize;14]) -> &[(Burgers,u64)] {
        self.cache.entry((m,is_loop,map)).or_insert_with(|| {
            let a=alphabet();
            let mut counts=BTreeMap::new();
            fn visit(start:usize,left:usize,is_loop:bool, bag:&mut [u8;14],
                     sum:Burgers,a:&[Burgers],map:&[usize;14],out:&mut BTreeMap<Burgers,u64>) {
                if left==0 {
                    if (0..14).all(|i| bag[i]==bag[map[i]]) {
                        *out.entry(sum).or_default()+=1;
                    }
                    return;
                }
                for i in start..14 {
                    if (is_loop && i%2!=0) || bag[i^1]!=0 {continue;}
                    bag[i]+=1;
                    visit(i,left-1,is_loop,bag,if is_loop {sum} else {sum.add(a[i])},a,map,out);
                    bag[i]-=1;
                }
            }
            visit(0,m,is_loop,&mut [0;14],Burgers::ZERO,&a,&map,&mut counts);
            counts.into_iter().collect()
        })
    }
}

struct FlowOrbit {
    // For each choice, the full contribution to Kirchhoff residuals.
    choices: Vec<([Burgers;6],u64)>,
    vertices: u8,
}

fn fixed_labellings(n:usize,s:&[Cell],p:&[usize],op:&OhOp,bags:&mut Bags)->u64 {
    let mut seen=vec![false;s.len()];
    let mut orbits=Vec::new();
    let mut loop_factor=1;
    let a=alphabet();
    for (i,&(u,v,m)) in s.iter().enumerate() {
        if seen[i] {continue;}
        let mut path=Vec::new();
        let (mut x,mut y)=(u,v);
        loop {
            let index=s.iter().position(|c| (c.0,c.1)==(x.min(y),x.max(y))).unwrap();
            if seen[index] {break;}
            seen[index]=true; path.push((x,y)); x=p[x]; y=p[y];
        }
        let map=std::array::from_fn(|j| {
            let mut b=a[j];
            for _ in &path { b=b.apply_oh(op); }
            if x>y { b=b.neg(); }
            let k=a.iter().position(|&v| v==b).unwrap();
            if u==v {(k & !1) + j%2} else {k}
        });
        let opts=bags.get(m,u==v,map);
        if opts.is_empty(){return 0;}
        if u==v {loop_factor*=opts[0].1;continue;}
        let mut vertices=0;
        let choices=opts.iter().map(|&(mut b,count)| {
            let mut residual=[Burgers::ZERO;6];
            for &(x,y) in &path {
                vertices|=(1<<x)|(1<<y);
                residual[x]=residual[x].add(b);
                residual[y]=residual[y].add(b.neg());
                b=b.apply_oh(op);
            }
            (residual,count)
        }).collect();
        orbits.push(FlowOrbit{choices,vertices});
    }
    let mut remaining=vec![0u8;orbits.len()+1];
    for i in (0..orbits.len()).rev(){remaining[i]=remaining[i+1]|orbits[i].vertices;}
    fn sum(i:usize,n:usize,orbits:&[FlowOrbit],remain:&[u8],res:[Burgers;6])->u64 {
        if i==orbits.len(){return 1;}
        let mut total=0;
        for &(d,count) in &orbits[i].choices {
            let mut next=res;
            let valid=(0..n).all(|v| {
                next[v]=res[v].add(d[v]);
                (remain[i+1] & (1<<v))!=0 || next[v].is_zero()
            });
            if valid {total+=count*sum(i+1,n,orbits,remain,next);}
        }
        total
    }
    loop_factor*sum(0,n,&orbits,&remaining,[Burgers::ZERO;6])
}

fn compose(a:&OhOp,b:&OhOp)->OhOp {
    OhOp { perm:std::array::from_fn(|i| b.perm[a.perm[i]]),
           signs:std::array::from_fn(|i| a.signs[i]*b.signs[a.perm[i]]),det:a.det*b.det }
}

// Signed cycle type indexes conjugacy classes of signed permutations.
fn class(g:&OhOp)->Vec<(usize,i32)> {
    let mut seen=[false;3]; let mut key=Vec::new();
    for i in 0..3 {
        if seen[i]{continue;}
        let (mut v,mut len,mut sign)=(i,0,1);
        while !seen[v]{seen[v]=true;len+=1;sign*=g.signs[v];v=g.perm[v];}
        key.push((len,sign));
    }
    key.sort();key
}

#[derive(Debug, Default, PartialEq)]
pub struct Count {
    pub connected_frame:u64,
    pub connected_cubic:u64,
    pub pair_frame:u64,
    pub pair_cubic:u64,
}

/// Two-component columns count unordered pairs of *abstract* components;
/// linking requires embedding data. A vertex-free smooth loop costs one branch.
pub fn census(vmax:usize,emax:usize)->BTreeMap<(usize,usize),Count> {
    assert!((1..=6).contains(&vmax) && (1..=9).contains(&emax));
    let group=OhOp::all_48();
    let mut classes=BTreeMap::new();
    for g in &group {classes.entry(class(g)).or_insert(*g);}
    let perms:Vec<_>=(0..=vmax).map(permutations).collect();
    let mut fixed=BTreeMap::new();
    let mut bags=Bags::default();
    let universe=shapes(vmax,emax);
    for (key,g) in classes {
        let mut f=Poly::new();
        let axes=(0..14).step_by(2).map(|j|alphabet()[j]);
        f.insert((0,1),axes.filter(|b| {let c=b.apply_oh(&g); c==*b || c==b.neg()}).count() as u64);
        for (v,s) in &universe {
            let mut order=0;
            let mut total=0;
            for p in &perms[*v] {
                if perm_shape(s,p)==*s {
                    order+=1;
                    total+=fixed_labellings(*v,s,p,&g,&mut bags);
                }
            }
            assert_eq!(total%order,0);
            *f.entry((*v,s.iter().map(|c| c.2).sum())).or_default()+=total/order;
        }
        fixed.insert(key,f);
    }
    let mut out=BTreeMap::<_,Count>::new();
    for g in &group {
        let f=&fixed[&class(g)];
        let mut pairs=Poly::new();
        for (&(v,e),&a) in f {for (&(w,d),&b) in f {
            if v+w<=vmax && e+d<=emax {*pairs.entry((v+w,e+d)).or_default()+=a*b;}
        }}
        for (&(v,e),&a) in &fixed[&class(&compose(g,g))] {
            if 2*v<=vmax && 2*e<=emax {*pairs.entry((2*v,2*e)).or_default()+=a;}
        }
        for (&k,&val) in f {let c=out.entry(k).or_default();c.connected_cubic+=val;
            if *g==OhOp::IDENTITY {c.connected_frame=val;}}
        for (k,val) in pairs {assert_eq!(val%2,0);let c=out.entry(k).or_default();
            c.pair_cubic+=val/2;if *g==OhOp::IDENTITY{c.pair_frame=val/2;}}
    }
    out.retain(|_,c| c.connected_cubic+c.pair_cubic>0);
    for c in out.values_mut(){assert_eq!(c.connected_cubic%48,0);assert_eq!(c.pair_cubic%48,0);
        c.connected_cubic/=48;c.pair_cubic/=48;}
    out
}

/// Endpoint-word upper bound for abstract states at most two components with
/// minimum physical branch arc length ell, including the empty state.
pub fn upper_bits(energy:f64,ell:f64)->f64 {
    assert!(energy.is_finite() && energy>=0. && ell.is_finite() && ell>0.);
    let m=(energy/ell).floor();
    if m==0. {return 0.;}
    // At most m vertices of degree >=2 after giving each smooth loop a dummy.
    (m+1.).log2()+m*(14f64.log2()+2.*m.log2())
}

#[cfg(test)]
mod census_tests {
    use super::*;
    #[test]
    fn small_shell_hand_counts() {
        let c=census(2,4);
        assert_eq!(c[&(0,1)].connected_frame,7);
        assert_eq!(c[&(0,2)].pair_frame,28);
        // Two parallel non-loop edges would cancel. An unrooted circle has V=0.
        assert!(!c.contains_key(&(2,2)));
        let theta=&c[&(2,3)];
        assert_eq!((theta.connected_frame,theta.connected_cubic),(6,1));
        // Independent reversals of two petals at a common junction.
        assert_eq!(c[&(1,2)].connected_frame,28);
        assert_eq!(c[&(1,2)].connected_cubic,c[&(0,2)].pair_cubic);
        for e in 1..=4 {
            let n:u64=c.iter().filter(|((_,d),_)| *d<=e)
                .map(|(_,x)|x.connected_frame+x.pair_frame).sum();
            assert!(((n+1) as f64).log2()<=upper_bits(e as f64,1.));
        }
    }
}
