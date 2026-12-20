//! Full finite groups on the F11 carrier of PR #7936.
mod audit;
mod dual;
mod elliptic;
mod field;
mod jacobian;
mod model;
mod poly;
mod pullback;
use elliptic::*;
use model::*;
fn main() {
    let m = Model::new();
    m.count_check();
    let all = roots();
    let source = points(&m.e, &all);
    let reverse = dual::enumerate(&m, &all);
    pullback::compare_prior(&m);
    let forward = pullback::evaluate(&m, &source);
    audit::check(&m, &forward, &reverse);
    if let Some(path) = std::env::args_os().nth(1) {
        audit::tables(&forward, &reverse, std::fs::File::create_new(path).unwrap()).unwrap();
    }
}
