use dislocation::capacity::census;

fn main() {
    let args:Vec<_>=std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("census")=>{
            let vmax=args.get(2).map_or(6,|x|x.parse().expect("integer vertex cap"));
            let emax=args.get(3).map_or(9,|x|x.parse().expect("integer branch cap"));
            println!("v,e,connected_frame,connected_cubic,pair_frame,pair_cubic");
            for ((v,e),c) in census(vmax,emax) {
                println!("{v},{e},{},{},{},{}",c.connected_frame,c.connected_cubic,c.pair_frame,c.pair_cubic);
            }
        }
        _=>{eprintln!("usage: capacity census [vertices<=6] [branches<=9]");std::process::exit(2);}
    }
}
