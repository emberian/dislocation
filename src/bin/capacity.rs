use dislocation::capacity::{census, pulse, seed_classes, seeds, trial, Outcome, REGIMES};
use std::collections::BTreeMap;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Mutex,
};

fn usage() -> ! {
    eprintln!("usage: capacity census [vertex-cap] [branch-cap] | embed from,to,bx,by,bz ... | relax [steps] | pulses [steps]");
    std::process::exit(2)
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
        Some(cmd @ ("relax" | "pulses")) => {
            let steps = args
                .get(2)
                .map_or(1200, |x| x.parse().expect("integer step budget"));
            let seeds = seeds();
            let classes = seed_classes(&seeds);
            let mut tasks = Vec::new();
            for (i, s) in seeds.iter().enumerate() {
                for scale in [30, 60, 120] {
                    for regime in 0..REGIMES.len() {
                        if cmd == "relax"
                            || (scale == 30 && regime == 4 && s.physical_vertices() <= 4)
                        {
                            tasks.push((i, scale, regime));
                        }
                    }
                }
            }
            if cmd == "relax" {
                println!(
                    "name,L0,regime,frame_weight,outcome,initial_frank,final_frank,max_v,time"
                );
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
                            println!(
                                "{},{scale},{regime},{weight},{:?},{:.8},{:.8},{:.3e},{:.4}",
                                t.name, t.status, t.initial_energy, t.energy, t.speed, t.elapsed
                            );
                            if t.status == Outcome::Arrest {
                                let mut w = witnesses.lock().unwrap();
                                let state = seeds[class].name.clone();
                                let entry = w.entry((regime, state)).or_insert((weight, t.energy));
                                entry.1 = entry.1.min(t.energy);
                            }
                        } else if t.status == Outcome::Arrest {
                            for axis in 0..6 {
                                for sign in [-1., 1.] {
                                    let (status, dest) = pulse(&t, axis, sign, &seeds, steps);
                                    println!("{},{axis},{sign},{status:?},{dest}", t.name);
                                }
                            }
                        }
                    });
                }
            });
            if cmd == "relax" {
                println!("budget,regime,frame,cubic,frame_bits,cubic_bits");
                for e in [0, 100, 200, 400, 800, 1600, 3200] {
                    for r in 0..5 {
                        let mut f = 0;
                        let mut c = 0;
                        for (&(regime, _), &(weight, energy)) in witnesses.lock().unwrap().iter() {
                            if regime == r && energy <= e as f64 {
                                c += 1;
                                f += weight;
                            }
                        }
                        println!(
                            "{e},{r},{f},{c},{:.4},{:.4}",
                            (f as f64).log2(),
                            (c as f64).log2()
                        );
                    }
                }
            }
        }
        _ => usage(),
    }
}
