//! Direct affine arithmetic on fully validated compact points. No transport per add.
#[allow(dead_code)]
#[path = "recorded-miller-core.rs"]
mod recorded;
fn main() {
    if let Err(e) = recorded::direct_main() {
        eprintln!("ERROR: {e}");
        std::process::exit(2);
    }
}
