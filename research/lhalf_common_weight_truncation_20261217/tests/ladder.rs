//! The least truncation degree of the common-weight tables, against the
//! valence bound `H_d`; and the concrete bound. Run with `--nocapture`.
#![allow(clippy::needless_range_loop)]

use lhalf_common_weight_truncation::{cost, least_degree, Outcome};

fn row(o: &Outcome) {
    println!(
        "| {} | {} | {} | {} | {:.3} | {} | {} | {} |",
        o.b,
        o.d,
        o.h_d,
        o.h_min,
        o.h_min as f64 / o.h_d as f64,
        o.rank,
        o.width,
        o.first_nonzero
    );
}

fn head() {
    println!("| B | d | H_d | H_min | H_min / H_d | rank | B^d | first nonzero j |");
    println!("|--:|--:|--:|--:|--:|--:|--:|--:|");
}

#[test]
fn ladder_in_b_at_d_equals_one() {
    head();
    for a_rad in [2i64, 4, 6, 8, 10, 12, 14, 16] {
        row(&least_degree(a_rad, (a_rad * a_rad + 1) as u64, 1, &[]));
    }
}

#[test]
fn ladder_in_d_at_small_b() {
    head();
    for d in 1..=5u64 {
        row(&least_degree(2, 5, d, &[]));
    }
    for d in 1..=2u64 {
        row(&least_degree(4, 17, d, &[]));
    }
}

#[test]
#[ignore = "about a minute: B = 17, d = 3"]
fn b17_d3() {
    let t = std::time::Instant::now();
    head();
    row(&least_degree(4, 17, 3, &[]));
    println!("({} s)", t.elapsed().as_secs());
}

#[test]
#[ignore = "prints the concrete bound"]
fn concrete_bound() {
    println!("| hidden constants | n | paper (2.1): d, g, log2 B, total | best split, paper frequencies: d, g, log2 B, total | best split, H ~ dB/2: d, g, log2 B, total | rho |");
    println!("|:--|--:|:--|:--|:--|--:|");
    for hidden in [
        cost::Hidden {
            kappa: 0.0,
            c0: 1.0,
            extra_tables: 0.0,
        },
        cost::Hidden {
            kappa: 1.0,
            c0: 1.0,
            extra_tables: 2.0,
        },
        cost::Hidden {
            kappa: 2.0,
            c0: 4.0,
            extra_tables: 4.0,
        },
        cost::Hidden {
            kappa: 4.0,
            c0: 16.0,
            extra_tables: 8.0,
        },
    ] {
        for n in [128u64, 256, 512, 1024, 2048] {
            let paper = cost::bound(n, hidden);
            let pp = paper.parameters;
            let (s1, b1) = cost::best_split(n, hidden, cost::Frequencies::Valence);
            let (s2, b2) = cost::best_split(n, hidden, cost::Frequencies::Minimal);
            println!(
                "| k={}, C0={} | {n} | {}, {}, {:.1}, **{:.0}** | {}, {}, {:.1}, {:.0} | {}, {}, {:.1}, {:.0} | {:.0} |",
                hidden.kappa, hidden.c0, pp.d, pp.g, pp.log2_b, paper.total,
                s1.d, s1.g, s1.log2_b, b1.total, s2.d, s2.g, s2.log2_b, b2.total, paper.rho
            );
        }
        let cross = |f: cost::Frequencies| {
            (64..8192u64)
                .step_by(16)
                .find(|&n| cost::best_split(n, hidden, f).1.below_rho())
        };
        println!(
            "| k={}, C0={} | least n below rho | paper split {:?} | best split {:?} | best split, H ~ dB/2 {:?} | |",
            hidden.kappa,
            hidden.c0,
            (64..8192u64).step_by(16).find(|&n| cost::bound(n, hidden).below_rho()),
            cross(cost::Frequencies::Valence),
            cross(cost::Frequencies::Minimal)
        );
    }
}

#[test]
fn best_split_is_never_worse_than_the_paper_split() {
    for hidden in [
        cost::Hidden {
            kappa: 0.0,
            c0: 1.0,
            extra_tables: 0.0,
        },
        cost::Hidden {
            kappa: 2.0,
            c0: 4.0,
            extra_tables: 4.0,
        },
    ] {
        for n in [128u64, 256, 512, 1024] {
            let paper = cost::bound(n, hidden);
            let (s, b) = cost::best_split(n, hidden, cost::Frequencies::Valence);
            assert!(
                b.total <= paper.total + 1e-9,
                "n={n}: {} vs {}",
                b.total,
                paper.total
            );
            assert!(s.d * s.g >= 1);
            assert!(
                (s.d * s.g) as f64 * s.log2_b >= n as f64 - 1e-9,
                "the digits cover [0, 2^n)"
            );
        }
    }
}
