use std::env;

#[derive(Clone, Copy, Debug)]
struct Row {
    n: u128,
    inner_nodes: u128,
    prs_coeff_visits: u128,
    optimistic_lift_work: u128,
    streamed_state: u128,
    witness_state: u128,
}

fn row(n: u128) -> Row {
    // The innermost D_n mod S5 circuit uses one Dickson squaring per depth.
    let inner_nodes = n.trailing_zeros() as u128;

    // Frozen separated-PRS architecture: one complete degree-n coefficient
    // pass, with each coefficient living in the degree-n outer quotient.
    let prs_coeff_visits = n;
    let optimistic_lift_work = prs_coeff_visits * n;

    // The streaming control retains only a constant number of quotient
    // elements. Witness descent retains the full cofactor row.
    let streamed_state = 3 * n + inner_nodes + 1;
    let witness_state = n * n + streamed_state;
    Row {
        n,
        inner_nodes,
        prs_coeff_visits,
        optimistic_lift_work,
        streamed_state,
        witness_state,
    }
}

fn main() -> Result<(), String> {
    let max_depth: u32 = env::args()
        .nth(1)
        .unwrap_or_else(|| "12".to_owned())
        .parse()
        .map_err(|_| "max depth must be an integer".to_owned())?;
    if max_depth > 40 {
        return Err("max depth exceeds the exact u128 ledger cap".to_owned());
    }

    println!("META schema=pplus-s5-transfer-preflight-v1 role=candidate seed_manifest=null cross_target_cache=0 pair_coordinates=0 root_grid=0 s3_oracle=0 zkp=0");
    let mut previous: Option<Row> = None;
    for depth in 0..=max_depth {
        let current = row(1u128 << depth);
        let (work_num, work_den, stream_num, stream_den, witness_num, witness_den) =
            if let Some(old) = previous {
                (
                    current.optimistic_lift_work,
                    old.optimistic_lift_work,
                    current.streamed_state,
                    old.streamed_state,
                    current.witness_state,
                    old.witness_state,
                )
            } else {
                (0, 0, 0, 0, 0, 0)
            };
        println!(
            "ROW depth={depth} n={} inner_nodes={} prs_coeff_visits={} optimistic_lift_work={} streamed_state={} witness_state={} work_ratio={work_num}/{work_den} stream_ratio={stream_num}/{stream_den} witness_ratio={witness_num}/{witness_den}",
            current.n,
            current.inner_nodes,
            current.prs_coeff_visits,
            current.optimistic_lift_work,
            current.streamed_state,
            current.witness_state,
        );
        previous = Some(current);
    }
    println!("VERDICT label=IMPLICIT_PRS_BASE4_STOP exactness_scope=algebraic_nested_resultant_semantics implementation_scope=separated_coefficient_lift algorithm_pass=0 work_recurrence=W(2n)=4W(n) state_recurrence_streamed_lt4=1 witness_state_ratio_tends4=1 m7_admitted=0");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::row;

    #[test]
    fn optimistic_work_is_exactly_quadratic() {
        for depth in 0..20 {
            let n = 1u128 << depth;
            assert_eq!(row(n).optimistic_lift_work, n * n);
        }
    }

    #[test]
    fn doubling_work_is_exactly_four() {
        for depth in 0..19 {
            let n = 1u128 << depth;
            assert_eq!(
                row(2 * n).optimistic_lift_work,
                4 * row(n).optimistic_lift_work
            );
        }
    }
}
