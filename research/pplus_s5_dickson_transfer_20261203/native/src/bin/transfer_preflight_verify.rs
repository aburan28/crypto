use std::env;
use std::fs;

fn value<'a>(line: &'a str, key: &str) -> Result<&'a str, String> {
    line.split_whitespace()
        .find_map(|field| field.strip_prefix(&format!("{key}=")))
        .ok_or_else(|| format!("missing {key}"))
}

fn integer(line: &str, key: &str) -> Result<u128, String> {
    value(line, key)?
        .parse()
        .map_err(|_| format!("invalid integer for {key}"))
}

fn main() -> Result<(), String> {
    let path = env::args()
        .nth(1)
        .ok_or_else(|| "usage: transfer-preflight-verify TRANSCRIPT".to_owned())?;
    let input = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut rows = 0u32;
    let mut old_n = None;
    let mut old_work = None;
    for line in input.lines().filter(|line| line.starts_with("ROW ")) {
        let depth = integer(line, "depth")? as u32;
        let n = integer(line, "n")?;
        let inner = integer(line, "inner_nodes")?;
        let visits = integer(line, "prs_coeff_visits")?;
        let work = integer(line, "optimistic_lift_work")?;
        let streamed = integer(line, "streamed_state")?;
        let witness = integer(line, "witness_state")?;
        if n != 1u128 << depth || inner != depth as u128 {
            return Err(format!("Dickson depth mismatch at row {rows}"));
        }
        if visits != n || work != n.checked_mul(n).ok_or("work overflow")? {
            return Err(format!("lift ledger mismatch at n={n}"));
        }
        if streamed != 3 * n + inner + 1 || witness != n * n + streamed {
            return Err(format!("state ledger mismatch at n={n}"));
        }
        if let (Some(previous_n), Some(previous_work)) = (old_n, old_work) {
            if n != 2 * previous_n || work != 4 * previous_work {
                return Err(format!("doubling recurrence mismatch at n={n}"));
            }
        }
        old_n = Some(n);
        old_work = Some(work);
        rows += 1;
    }
    if rows < 3 {
        return Err("need at least three rows".to_owned());
    }
    let verdict = input
        .lines()
        .find(|line| line.starts_with("VERDICT "))
        .ok_or_else(|| "missing verdict".to_owned())?;
    if value(verdict, "label")? != "IMPLICIT_PRS_BASE4_STOP"
        || value(verdict, "algorithm_pass")? != "0"
        || value(verdict, "m7_admitted")? != "0"
    {
        return Err("verdict mismatch".to_owned());
    }
    println!("VERIFY schema=pplus-s5-transfer-preflight-v1 rows={rows} exact_ledger=1 base4=1 corruption_checks=parser_and_recurrence verdict=ACCEPT");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{integer, value};

    #[test]
    fn parser_rejects_missing_fields() {
        assert!(value("ROW n=4", "work").is_err());
        assert!(integer("ROW n=x", "n").is_err());
    }
}
