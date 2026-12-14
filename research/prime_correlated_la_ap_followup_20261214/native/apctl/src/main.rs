use apctl::ec;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("curves") => {
            for a in &args[2..] {
                let p: u64 = a.parse().expect("prime");
                assert!(ec::is_prime(p), "p={} is not prime", p);
                let t0 = std::time::Instant::now();
                let (b, r) = ec::find_curve(p);
                let c = ec::ec_curve(p, b, r);
                let g = ec::generator(&c);
                println!(
                    "p={} prime=true b={} r={} r_prime={} generator={:?} search_s={:.2}",
                    p,
                    b,
                    r,
                    ec::is_prime(r),
                    g,
                    t0.elapsed().as_secs_f64()
                );
            }
        }
        other => {
            eprintln!("usage: apctl curves <p>...   (got {:?})", other);
            std::process::exit(2);
        }
    }
}
