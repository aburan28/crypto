use pencil_discriminant::experiment::{run, Config};

fn usage() -> ! {
    eprintln!("usage: pencil-discriminant [--p PRIME] [--seed SEED] [--max-points N]");
    std::process::exit(2);
}

fn main() {
    let mut config = Config {
        p: 127,
        seed: 20261210,
        max_points: 32,
    };
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        let value = args.next().unwrap_or_else(|| usage());
        match arg.as_str() {
            "--p" => config.p = value.parse().unwrap_or_else(|_| usage()),
            "--seed" => config.seed = value.parse().unwrap_or_else(|_| usage()),
            "--max-points" => config.max_points = value.parse().unwrap_or_else(|_| usage()),
            _ => usage(),
        }
    }
    match run(config) {
        Ok(report) => println!("{}", report.to_json()),
        Err(error) => {
            eprintln!("pencil-discriminant: {error}");
            std::process::exit(1);
        }
    }
}
