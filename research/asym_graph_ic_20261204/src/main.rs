//! CLI that verifies the salvaged components and prints a committable report.
//!
//!   shortcycle all            -- adversarial battery + random dense battery + ledger
//!   shortcycle verify-random  -- random dense bipartite graphs across seeds
//!   shortcycle verify-adversarial
//!   shortcycle ledger         -- secp256k1 integer certificate
//!
//! Exit code is non-zero if any invariant fails.

use shortcycle::graph::{self, check, MultiGraph};
use shortcycle::ledger;

fn report_graph(label: &str, g: &MultiGraph) -> bool {
    let d = g.decompose();
    let inv = check(&d);
    println!(
        "  {label:<28} E={:<6} V={:<5} dense={:<5} cut={:<6}(<=E/4:{}) cycles={:<6}(>=E/2:{}) \
         tree={:<6} cons={} maxcyc={:<3} rad={}(<= {}) => {}",
        d.n_edges,
        d.n_vertices_nonisolated,
        inv.dense_regime,
        d.cut,
        inv.cut_le_quarter,
        d.kept_nontree,
        inv.cycles_ge_half,
        d.tree,
        inv.conservation,
        d.max_cycle_len,
        d.max_radius,
        inv.radius_bound,
        if inv.ok { "OK" } else { "FAIL" },
    );
    inv.ok
}

fn run_adversarial() -> bool {
    println!("[adversarial shapes] cut<=E/4 and conservation must always hold:");
    let mut ok = true;
    ok &= report_graph("path(1000)", &graph::path(1000));
    ok &= report_graph("cycle(1000)", &graph::cycle(1000));
    ok &= report_graph("star(1000)", &graph::star(1000));
    ok &= report_graph("sparse bip 500x500 E=600", &graph::random_bipartite(500, 500, 600, 11));
    ok
}

fn run_random() -> bool {
    println!("[random dense bipartite] E>=4V forces >=E/2 short cycles:");
    let mut ok = true;
    let configs = [(64usize, 64usize, 512usize), (128, 128, 2048), (256, 256, 8192)];
    for &(na, nb, m) in &configs {
        let mut all = true;
        let mut worst_cut = 0usize;
        let mut min_cycles = usize::MAX;
        let mut worst_rad = 0usize;
        for seed in 0..64u64 {
            let g = graph::random_bipartite(na, nb, m, seed);
            let d = g.decompose();
            let inv = check(&d);
            all &= inv.ok;
            worst_cut = worst_cut.max(d.cut);
            min_cycles = min_cycles.min(d.kept_nontree);
            worst_rad = worst_rad.max(d.max_radius);
        }
        println!(
            "  V={:<5} E={:<6} seeds=0..63  worst_cut={:<6}(E/4={}) min_cycles={:<6}(E/2={}) \
             worst_radius={:<3} => {}",
            na + nb,
            m,
            worst_cut,
            m / 4,
            min_cycles,
            m / 2,
            worst_rad,
            if all { "OK" } else { "FAIL" },
        );
        ok &= all;
    }
    ok
}

fn run_ledger() -> bool {
    let led = ledger::build();
    let ok = led.verify();
    println!("[secp256k1 sampling ledger] exact big-integer certificate:");
    println!("  q           bits={:>4}  (secp256k1 order, SEC 2 s2.4.1)", led.q.bit_len());
    println!("  L0=floor((q/64)^1/5)         bits={:>4}", led.l0.bit_len());
    println!("  B0=L0^2                      bits={:>4}", led.b0.bit_len());
    println!("  N =16*B0  (accepted rows)    bits={:>4}  (note ~2^104)", led.n_rows.bit_len());
    println!("  n =2*L0+1 (cycle rows)       bits={:>4}  (note ~2^51)", led.n_cycles.bit_len());
    println!(
        "  attempts=ceil(8N/mu_lo)      bits={:>4}  (note ~2^113)",
        led.attempts.bit_len()
    );
    println!(
        "  1/mu_lo = floor(q/mu_num)    = {}  (note ~64)",
        led.inv_mu_floor.to_decimal()
    );
    println!("  collision 32(B0+1)^2(L0+1) <= q : {}", led.collision_ok);
    println!("  ledger.verify() => {}", if ok { "OK" } else { "FAIL" });
    ok
}

fn main() {
    let arg = std::env::args().nth(1).unwrap_or_else(|| "all".to_string());
    let ok = match arg.as_str() {
        "verify-adversarial" => run_adversarial(),
        "verify-random" => run_random(),
        "ledger" => run_ledger(),
        "all" => {
            let a = run_adversarial();
            println!();
            let b = run_random();
            println!();
            let c = run_ledger();
            a && b && c
        }
        other => {
            eprintln!("unknown subcommand: {other}");
            false
        }
    };
    println!("\n==> {}", if ok { "ALL CHECKS PASSED" } else { "FAILURES PRESENT" });
    if !ok {
        std::process::exit(1);
    }
}
