use dislocation::capacity::{census, pulse, seed_classes, seeds, trial, Outcome, REGIMES};
use std::collections::BTreeMap;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Mutex,
};

fn usage() -> ! {
    eprintln!("usage: capacity census [vertex-cap] [branch-cap] | curve survey.csv ... | bound energy min-length | embed from,to,bx,by,bz ... | seeds | transfer seed scale source-regime steps | product seed scale regime steps | relax [steps] [seed] [scale] [regime] | pulses [steps] [scale] [regime] [norm] [duration] [seed]");
    std::process::exit(2)
}

type Witnesses = BTreeMap<(usize, String), (usize, f64)>;

fn record(w: &mut Witnesses, regime: usize, state: &str, weight: usize, energy: f64) {
    let entry = w
        .entry((regime, state.to_string()))
        .or_insert((weight, energy));
    assert_eq!(entry.0, weight);
    entry.1 = entry.1.min(energy);
}

fn print_curve(witnesses: &Witnesses) {
    println!("budget,regime,frame,cubic,frame_bits,cubic_bits");
    for e in [0, 100, 200, 400, 800, 1600, 3200] {
        for r in 0..5 {
            let mut f = 0;
            let mut c = 0;
            for (&(regime, _), &(weight, energy)) in witnesses.iter() {
                if regime == r && energy <= e as f64 {
                    c += 1;
                    f += weight;
                }
            }
            println!(
                "{e},{r},{f},{c},{:.4},{:.4}",
                if f == 0 { 0.0 } else { (f as f64).log2() },
                if c == 0 { 0.0 } else { (c as f64).log2() }
            );
        }
    }
}

const TRIAL_HEADER: &str =
    "name,L0,regime,frame_weight,outcome,initial_frank,final_frank,max_v,time";
fn print_trial(t: &dislocation::capacity::Trial, scale: usize, weight: usize) {
    println!(
        "{},{scale},{},{weight},{:?},{:.8},{:.8},{:.3e},{:.4}",
        t.name, t.regime, t.status, t.initial_energy, t.energy, t.speed, t.elapsed
    );
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("census") => {
            let vmax = args
                .get(2)
                .map_or(9, |x| x.parse().expect("integer vertex cap"));
            let emax = args
                .get(3)
                .map_or(9, |x| x.parse().expect("integer branch cap"));
            println!("v,e,connected_frame,connected_cubic,pair_frame,pair_cubic");
            for ((v, e), c) in census(vmax, emax) {
                println!(
                    "{v},{e},{},{},{},{}",
                    c.connected_frame, c.connected_cubic, c.pair_frame, c.pair_cubic
                );
            }
        }
        Some("curve") => {
            if args.len() < 3 {
                usage();
            }
            let all = seeds();
            let classes: BTreeMap<_, _> = all
                .iter()
                .zip(seed_classes(&all))
                .map(|(s, (i, w))| (s.name.as_str(), (all[i].name.as_str(), w)))
                .collect();
            let mut states = Witnesses::new();
            for path in &args[2..] {
                let csv = std::fs::read_to_string(path).expect("relax CSV");
                let mut lines = csv.lines();
                assert_eq!(
                    lines.next(),
                    Some(
                        "name,L0,regime,frame_weight,outcome,initial_frank,final_frank,max_v,time"
                    )
                );
                for row in lines.take_while(|r| !r.starts_with("budget,")) {
                    let f: Vec<_> = row.split(',').collect();
                    assert_eq!(f.len(), 9);
                    if f[4] == "Arrest" {
                        let &(name, weight) = classes.get(f[0]).expect("seed class");
                        assert_eq!(weight, f[3].parse().unwrap());
                        record(
                            &mut states,
                            f[2].parse().unwrap(),
                            name,
                            weight,
                            f[6].parse().unwrap(),
                        );
                    }
                }
            }
            println!("regime,class,frame_weight,min_frank");
            for ((r, id), (w, e)) in &states {
                println!("{r},{id},{w},{e:.8}");
            }
            print_curve(&states);
        }
        Some("bound") => {
            if args.len() != 4 {
                usage();
            }
            let energy = args[2].parse().expect("Frank budget");
            let ell = args[3].parse().expect("positive minimum branch length");
            let envelope = dislocation::capacity::upper_bits(energy, ell);
            let e = ((energy / ell).floor() as usize).min(9);
            let (mut frame, mut cubic) = (0, 0);
            if e > 0 {
                for c in census(e, e).values() {
                    frame += c.connected_frame + c.pair_frame;
                    cubic += c.connected_cubic + c.pair_cubic;
                }
            }
            println!("max_branches_in_shell,frame_upper,cubic_upper,untruncated_upper_bits");
            println!("{e},{frame},{cubic},{envelope:.6}");
        }
        Some("embed") => {
            let edges: Vec<_> = args[2..]
                .iter()
                .map(|s| {
                    let v: Vec<i32> = s
                        .split(',')
                        .map(|x| x.parse().expect("integer edge field"))
                        .collect();
                    assert_eq!(v.len(), 5, "edge format is from,to,bx,by,bz");
                    (
                        usize::try_from(v[0]).expect("vertex"),
                        usize::try_from(v[1]).expect("vertex"),
                        dislocation::crystal::Burgers([v[2], v[3], v[4]]),
                    )
                })
                .collect();
            let n = edges.iter().map(|e| e.0.max(e.1)).max().unwrap_or(0) + 1;
            let cert =
                dislocation::capacity::chord_certificate(n, &edges).expect("valid BCC graph");
            println!(
                "coordinates {:?}\nplane normals {:?}",
                cert.positions, cert.normals
            );
        }
        Some(cmd @ ("product" | "transfer")) => {
            if args.len() != 6 {
                usage();
            }
            let all = seeds();
            let seed = all
                .iter()
                .find(|s| s.name == args[2])
                .expect("unknown seed");
            let scale = args[3].parse().expect("scale");
            let regime = args[4].parse().expect("regime");
            let steps = args[5].parse().expect("step budget");
            let t = trial(seed, scale, regime, steps);
            if cmd == "transfer" {
                assert_eq!(
                    t.status,
                    Outcome::Arrest,
                    "source realization must be arrested"
                );
                let index = all.iter().position(|s| s.name == seed.name).unwrap();
                let weight = seed_classes(&all)[index].1;
                println!("{TRIAL_HEADER}");
                print_trial(&t, scale, weight);
                for r in 0..REGIMES.len() {
                    if r == regime {
                        continue;
                    }
                    let confirmed = dislocation::capacity::relax_realization(
                        &seed.name,
                        t.net.clone(),
                        r,
                        steps,
                    );
                    print_trial(&confirmed, scale, weight);
                }
                return;
            }
            let (first, status, dest) = dislocation::capacity::quench_product(&t, &all, steps);
            println!("seed,initial_outcome,first_product,quench_outcome,final_product,first_frank,max_v,time");
            println!(
                "{},{:?},{first},{status:?},{dest},{:.8},{:.3e},{:.6}",
                t.name, t.status, t.energy, t.speed, t.elapsed
            );
        }
        Some("seeds") => {
            println!("seed,class,frame_weight,V,E,rank3,link,volume_at_unit_scale");
            let all = seeds();
            for (s, (c, w)) in all.iter().zip(seed_classes(&all)) {
                let (e, rank, links) = s.metadata();
                println!(
                    "{},{},{},{},{e},{rank},{links:?},{:.9}",
                    s.name,
                    all[c].name,
                    w,
                    s.physical_vertices(),
                    s.prismatic_volume()
                );
            }
        }
        Some(cmd @ ("relax" | "pulses")) => {
            let steps = args
                .get(2)
                .map_or(1200, |x| x.parse().expect("integer step budget"));
            let seeds = seeds();
            let classes = seed_classes(&seeds);
            let get = |i: usize, default: &str| {
                args.get(i)
                    .map(String::as_str)
                    .unwrap_or(default)
                    .to_owned()
            };
            let (scale_p, regime_p, amplitude, duration, filter) = if cmd == "pulses" {
                (
                    get(3, "30").parse::<usize>().unwrap(),
                    get(4, "4").parse::<usize>().unwrap(),
                    get(5, "0.035").parse::<f64>().unwrap(),
                    get(6, "300").parse::<f64>().unwrap(),
                    args.get(7),
                )
            } else {
                (30, 4, 0.035, 300., args.get(3))
            };
            assert!(
                [30, 60, 120].contains(&scale_p)
                    && regime_p < REGIMES.len()
                    && amplitude.is_finite()
                    && duration.is_finite()
                    && duration > 0.
            );
            if let Some(name) = filter {
                assert!(seeds.iter().any(|s| &s.name == name), "unknown seed");
            }
            let relax_scale = if cmd == "relax" {
                args.get(4).map(|s| s.parse::<usize>().expect("scale"))
            } else {
                None
            };
            let relax_regime = if cmd == "relax" {
                args.get(5).map(|s| s.parse::<usize>().expect("regime"))
            } else {
                None
            };
            assert!(
                relax_scale.is_none_or(|s| [30, 60, 120].contains(&s))
                    && relax_regime.is_none_or(|r| r < REGIMES.len())
            );
            let mut tasks = Vec::new();
            for (i, s) in seeds.iter().enumerate() {
                if filter.is_some_and(|f| f != &s.name) {
                    continue;
                }
                for scale in [30, 60, 120] {
                    for regime in 0..REGIMES.len() {
                        if (cmd == "relax"
                            && relax_scale.is_none_or(|s| s == scale)
                            && relax_regime.is_none_or(|r| r == regime))
                            || (cmd == "pulses"
                                && scale == scale_p
                                && regime == regime_p
                                && s.physical_vertices() <= 4)
                        {
                            tasks.push((i, scale, regime));
                        }
                    }
                }
            }
            if cmd == "relax" {
                println!("{TRIAL_HEADER}");
            } else {
                println!("source,axis,sign,outcome,target");
            }
            let cursor = AtomicUsize::new(0);
            let witnesses = Mutex::new(BTreeMap::<(usize, String), (usize, f64)>::new());
            std::thread::scope(|scope| {
                for _ in 0..4 {
                    scope.spawn(|| loop {
                        let k = cursor.fetch_add(1, Ordering::Relaxed);
                        let Some(&(i, scale, regime)) = tasks.get(k) else {
                            break;
                        };
                        let (class, weight) = classes[i];
                        let t = trial(&seeds[i], scale, regime, steps);
                        if cmd == "relax" {
                            print_trial(&t, scale, weight);
                            if t.status == Outcome::Arrest {
                                let mut w = witnesses.lock().unwrap();
                                record(&mut w, regime, &seeds[class].name, weight, t.energy);
                            }
                        } else if t.status == Outcome::Arrest {
                            for axis in 0..6 {
                                for sign in [-1., 1.] {
                                    let (status, dest) =
                                        pulse(&t, axis, amplitude * sign, duration, &seeds, steps);
                                    println!("{},{axis},{sign},{status:?},{dest}", t.name);
                                }
                            }
                        }
                    });
                }
            });
            if cmd == "relax" {
                print_curve(&witnesses.into_inner().unwrap());
            }
        }
        _ => usage(),
    }
}
