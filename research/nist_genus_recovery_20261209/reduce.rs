//! Native reduction of the fixed published-source certificate replay.
//! No curve arithmetic, random inputs, threshold search or historical inference.
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

type Result<T> = std::result::Result<T, String>;

fn need(ok: bool, message: &str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(message.to_owned())
    }
}

fn text(path: &Path) -> Result<String> {
    fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

fn number(s: &str) -> Result<u32> {
    need(
        !s.is_empty() && s.bytes().all(|x| x.is_ascii_digit()),
        "noninteger",
    )?;
    s.parse::<u32>().map_err(|e| e.to_string())
}

fn csv(line: &str) -> Result<Vec<String>> {
    let mut result = Vec::new();
    let mut field = String::new();
    let mut chars = line.trim_end_matches('\r').chars().peekable();
    let mut quoted = false;
    let mut closed = false;
    while let Some(c) = chars.next() {
        if quoted {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    field.push('"');
                } else {
                    quoted = false;
                    closed = true;
                }
            } else {
                field.push(c);
            }
        } else if c == ',' {
            result.push(std::mem::take(&mut field));
            closed = false;
        } else if c == '"' && field.is_empty() && !closed {
            quoted = true;
        } else {
            need(!closed && c != '"', "malformed CSV quoting")?;
            field.push(c);
        }
    }
    need(!quoted, "unterminated CSV quoting")?;
    result.push(field);
    Ok(result)
}

fn degree(output: &str, key: &str) -> Result<u32> {
    let prefix = format!("{key}=");
    let values: Vec<_> = output
        .lines()
        .filter_map(|s| s.strip_prefix(&prefix))
        .collect();
    need(values.len() == 1, "missing or duplicated degree")?;
    let value = number(values[0])?;
    need(value > 0, "zero degree")?;
    Ok(value)
}

fn gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn lcm(a: u32, b: u32) -> Result<u32> {
    need(a > 0 && b > 0, "zero lcm operand")?;
    (a / gcd(a, b))
        .checked_mul(b)
        .ok_or_else(|| "lcm overflow".to_owned())
}

fn verify_row<F>(expected: &[u32; 8], sum: u32, mut get: F) -> Result<(u32, Vec<(u32, u32, u32)>)>
where
    F: FnMut(usize) -> Result<(u32, u32, u32)>,
{
    let mut rows = Vec::new();
    let mut total = 0_u32;
    let mut elliptic = 0;
    for (d, &target) in expected.iter().enumerate() {
        let (ed, md, cover) = get(d)?;
        need(
            ed > 0 && ed <= 48 && md > 0 && md <= 103680,
            "degree outside group bounds",
        )?;
        need(cover == lcm(ed, md)?, "wrong full-cover lcm")?;
        if d == 0 {
            elliptic = ed;
        }
        need(ed == elliptic, "elliptic degree changed with d")?;
        need(cover == target, "original cover term mismatch")?;
        total = total.checked_add(cover).ok_or("sum overflow")?;
        rows.push((ed, md, cover));
    }
    need(total == sum, "original score sum mismatch")?;
    Ok((elliptic, rows))
}

fn run(args: &[String]) -> Result<()> {
    need(
        args.len() == 5,
        "usage: reducer scores.csv metrics.csv cohort-directory NEW-output-directory",
    )?;
    let score_text = text(Path::new(&args[1]))?;
    let mut scores = score_text.lines();
    let header = csv(scores.next().ok_or("missing score header")?)?;
    let column = |name: &str| {
        header
            .iter()
            .position(|x| x == name)
            .ok_or_else(|| format!("missing {name}"))
    };
    let family_col = column("family")?;
    let candidate_col = column("candidate")?;
    let status_col = column("status")?;
    let sum_col = column("S")?;
    let mut dcols = [0; 8];
    for (d, c) in dcols.iter_mut().enumerate() {
        *c = column(&format!("d{d}"))?;
    }
    let mut metrics = BTreeMap::new();
    for line in text(Path::new(&args[2]))?
        .lines()
        .skip(1)
        .filter(|s| !s.is_empty())
    {
        let r = csv(line)?;
        need(r.len() >= 6, "short metric row")?;
        let d = number(&r[3])?;
        if d < 8 {
            need(
                metrics
                    .insert(
                        (r[0].clone(), r[1].clone(), d),
                        (number(&r[4])?, number(&r[5])?),
                    )
                    .is_none(),
                "duplicate metric",
            )?;
        }
    }
    let cohort = Path::new(&args[3]);
    need(
        text(&cohort.join("COMPLETE.json"))?.contains("\"168\""),
        "cohort completion marker absent",
    )?;
    let mut seen = BTreeSet::new();
    let mut rows_out = String::from("family,candidate,status,elliptic_degree,d0,d1,d2,d3,d4,d5,d6,d7,S,exact_original_score_match\n");
    let mut terms_out = String::from(
        "family,candidate,d,elliptic_degree,genus2_degree,cover_degree,prior_genus2_degree\n",
    );
    let mut ranges: BTreeMap<String, (u32, Option<u32>)> = BTreeMap::new();
    let mut compared = 0;
    let mut published = 0;
    let mut omitted = 0;
    for line in scores.filter(|s| !s.is_empty()) {
        let r = csv(line)?;
        need(r.len() == header.len(), "score row width")?;
        let family = &r[family_col];
        let candidate = &r[candidate_col];
        let status = &r[status_col];
        need(
            seen.insert((family.clone(), candidate.clone())),
            "duplicate model",
        )?;
        let target_sum = number(&r[sum_col])?;
        let mut targets = [0; 8];
        for d in 0..8 {
            targets[d] = number(&r[dcols[d]])?;
        }
        let (ed, native) = verify_row(&targets, target_sum, |d| {
            let dir = cohort.join(format!("{family}-{candidate}-d{d}"));
            for worker in ["reconstruct", "check"] {
                need(
                    text(&dir.join(format!("{worker}.status")))?.trim() == "0",
                    "native worker failed",
                )?;
            }
            let output = text(&dir.join("check.stdout"))?;
            Ok((
                degree(&output, "derived_full_elliptic_three_torsion_field_degree")?,
                degree(&output, "derived_full_genus2_three_torsion_field_degree")?,
                degree(&output, "derived_full_cover_three_torsion_field_degree")?,
            ))
        })?;
        rows_out.push_str(&format!("{family},{candidate},{status},{ed}"));
        for (d, &(elliptic, md, cover)) in native.iter().enumerate() {
            let prior = if let Some(&(old_md, old_cover)) =
                metrics.get(&(family.clone(), candidate.clone(), d as u32))
            {
                need(
                    old_md == md && old_cover == cover,
                    "prior detailed metric mismatch",
                )?;
                compared += 1;
                old_md.to_string()
            } else {
                need(
                    family == "384" || family == "521",
                    "unexpected missing prior metric",
                )?;
                String::new()
            };
            rows_out.push_str(&format!(",{cover}"));
            terms_out.push_str(&format!(
                "{family},{candidate},{d},{elliptic},{md},{cover},{prior}\n"
            ));
        }
        rows_out.push_str(&format!(",{target_sum},true\n"));
        let range = ranges.entry(family.clone()).or_insert((0, None));
        if status == "published" {
            range.0 = range.0.max(target_sum);
            published += 1;
        } else {
            need(status == "eligible_skip", "unknown label")?;
            range.1 = Some(range.1.map_or(target_sum, |x| x.min(target_sum)));
            omitted += 1;
        }
    }
    need(
        seen.len() == 21 && published == 10 && omitted == 11 && compared == 152,
        "incomplete original cohort",
    )?;
    let out = Path::new(&args[4]);
    fs::create_dir(out).map_err(|e| format!("refuse output replacement: {e}"))?;
    fs::write(out.join("scores.csv"), rows_out).map_err(|e| e.to_string())?;
    fs::write(out.join("terms.csv"), terms_out).map_err(|e| e.to_string())?;
    let fields: Vec<_> = ranges
        .iter()
        .map(|(f, (hi, lo))| {
            format!(
                "{{\"field\":\"{f}\",\"max_published\":{hi},\"min_omitted\":{}}}",
                lo.map_or("null".to_owned(), |x| x.to_string())
            )
        })
        .collect();
    let summary = format!("{{\"curves\":21,\"terms\":168,\"prior_genus2_metrics_compared\":152,\"ranges\":[{}],\"standing\":\"unsigned-producer-replay\"}}\n", fields.join(","));
    fs::write(out.join("summary.json"), &summary).map_err(|e| e.to_string())?;
    print!("{summary}");
    Ok(())
}

fn main() {
    if let Err(e) = run(&std::env::args().collect::<Vec<_>>()) {
        eprintln!("ERROR: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn csv_preserves_quotes_and_refuses_broken_fields() {
        assert_eq!(csv("a,\"b,c\",\"d\"\"e\"\r").unwrap(), ["a", "b,c", "d\"e"]);
        assert!(csv("a,\"unterminated").is_err());
        assert!(csv("\"a\"b,c").is_err());
    }
    #[test]
    fn exact_degree_rejects_duplicate_missing_zero_and_float() {
        assert_eq!(degree("m=8\n", "m").unwrap(), 8);
        for s in ["", "m=8\nm=8", "m=0", "m=8.0"] {
            assert!(degree(s, "m").is_err());
        }
    }
    #[test]
    fn row_matches_terms_and_sum() {
        assert!(verify_row(&[8; 8], 64, |_| Ok((8, 8, 8))).is_ok());
        assert!(verify_row(&[8; 8], 63, |_| Ok((8, 8, 8))).is_err());
        assert!(verify_row(&[8; 8], 64, |d| Ok(if d == 6 {
            (8, 24, 24)
        } else {
            (8, 8, 8)
        }))
        .is_err());
    }
    #[test]
    fn signs_and_elliptic_consistency_are_not_discarded() {
        assert_eq!(lcm(8, 24).unwrap(), 24);
        assert_eq!(lcm(4, 36).unwrap(), 36);
        assert!(verify_row(&[8; 8], 64, |_| Ok((8, 24, 8))).is_err());
        assert!(verify_row(&[8; 8], 64, |d| Ok(if d == 1 {
            (4, 8, 8)
        } else {
            (8, 8, 8)
        }))
        .is_err());
    }
}
