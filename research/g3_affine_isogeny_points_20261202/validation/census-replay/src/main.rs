//! census-replay: independent checks of the g3 census derived from native/PROTOCOL_CHI18_CENSUS.md only.
//! No dependencies. Does not read or use native/chi18/src.
//!   census-replay check <study_dir> <out_dir>   label arithmetic, gates, tallies (S_L is NOT recomputed)
//!   census-replay null  <study_dir> <out_dir>   fair-coin null and power control (R4)
mod data;
mod gates;
mod json;
mod nullrun;
mod stats;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 4 {
        eprintln!("usage: census-replay (check|null) <study_dir> <out_dir>");
        std::process::exit(2);
    }
    match a[1].as_str() {
        "check" => gates::run(&a[2], &a[3]),
        "null" => nullrun::run(&a[2], &a[3]),
        _ => {
            eprintln!("unknown subcommand");
            std::process::exit(2);
        }
    }
}
