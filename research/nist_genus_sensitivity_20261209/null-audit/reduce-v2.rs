use std::collections::{BTreeMap, BTreeSet};
use std::{env, fs};

#[derive(Clone)]
struct Curve {
    family: u32,
    candidate: u32,
    published: bool,
    rows: BTreeMap<usize, Vec<i64>>,
}

fn parse(text: &str) -> Result<Vec<Curve>, String> {
    let mut lines = text.lines();
    let header: Vec<_> = lines.next().ok_or("missing header")?.split(',').collect();
    if header.len() != 37 || header[..4] != ["family", "candidate", "published", "d"] {
        return Err("wrong header".into());
    }
    let col = |name: &str| {
        header
            .iter()
            .position(|v| *v == name)
            .ok_or_else(|| format!("missing {name}"))
    };
    let rank_cols: Vec<_> = ["Prym", "whole_genus3_Jacobian"]
        .iter()
        .map(|s| {
            Ok((
                col(&format!("{s}_rational_three_rank_extension_1"))?,
                col(&format!("{s}_rational_three_rank_extension_2"))?,
            ))
        })
        .collect::<Result<_, String>>()?;
    let mut curves: BTreeMap<(u32, u32), Curve> = BTreeMap::new();
    let mut count = 0;
    for (line, raw) in lines.enumerate() {
        let r: Vec<i64> = raw
            .split(',')
            .map(|v| {
                v.parse::<i64>()
                    .map_err(|_| format!("noninteger row {}", line + 2))
            })
            .collect::<Result<_, _>>()?;
        if r.len() != 37
            || ![0, 1].contains(&r[2])
            || !(0..16).contains(&r[3])
            || r.iter().any(|v| *v < 0)
            || r[4..].iter().any(|v| *v > 1_000_000)
        {
            return Err(format!("invalid row {}", line + 2));
        }
        let family = u32::try_from(r[0]).map_err(|_| "family overflow")?;
        let candidate = u32::try_from(r[1]).map_err(|_| "candidate overflow")?;
        let published = r[2] == 1;
        let c = curves.entry((family, candidate)).or_insert(Curve {
            family,
            candidate,
            published,
            rows: BTreeMap::new(),
        });
        if c.published != published {
            return Err("inconsistent labels".into());
        }
        let mut metrics = r[4..].to_vec();
        for &(a, b) in &rank_cols {
            if !(0..=6).contains(&r[a]) || r[b] < r[a] || r[b] > 6 {
                return Err("bad ranks".into());
            }
            metrics.push((3_i64.pow(r[a] as u32) + 3_i64.pow((r[b] - r[a]) as u32) - 2) / 2);
        }
        if c.rows.insert(r[3] as usize, metrics).is_some() {
            return Err("duplicate row".into());
        }
        count += 1;
    }
    if count != 304 || curves.len() != 19 || curves.values().any(|c| c.rows.len() != 16) {
        return Err("incomplete population".into());
    }
    Ok(curves.into_values().collect())
}

fn ranking_mask(
    values: &[i64],
    groups: &[Vec<usize>],
    counts: &[usize],
    higher: bool,
) -> Option<u32> {
    let mut mask = 0;
    for (group, &k) in groups.iter().zip(counts) {
        if k == 0 || k >= group.len() {
            return None;
        }
        let mut order = group.clone();
        order.sort_by_key(|&i| values[i]);
        if higher {
            order.reverse();
        }
        if values[order[k - 1]] == values[order[k]] {
            return None;
        }
        for &i in &order[..k] {
            mask |= 1 << i;
        }
    }
    Some(mask)
}

fn separates_by_extrema(values: &[i64], groups: &[Vec<usize>], mask: u32) -> bool {
    let mut lower = true;
    let mut higher = true;
    for group in groups {
        let selected: Vec<_> = group
            .iter()
            .filter(|&&i| mask & (1 << i) != 0)
            .map(|&i| values[i])
            .collect();
        let omitted: Vec<_> = group
            .iter()
            .filter(|&&i| mask & (1 << i) == 0)
            .map(|&i| values[i])
            .collect();
        if selected.is_empty() || omitted.is_empty() {
            return false;
        }
        lower &= selected.iter().max().unwrap() < omitted.iter().min().unwrap();
        higher &= selected.iter().min().unwrap() > omitted.iter().max().unwrap();
        if !lower && !higher {
            return false;
        }
    }
    lower || higher
}

fn analyze(curves: &[Curve]) -> Result<(), String> {
    let mut groups = BTreeMap::<u32, Vec<usize>>::new();
    let mut actual = 0_u32;
    for (i, c) in curves.iter().enumerate() {
        groups.entry(c.family).or_default().push(i);
        if c.published {
            actual |= 1 << i;
        }
    }
    if groups.keys().copied().collect::<Vec<_>>() != [192, 224, 239, 256]
        || groups.values().map(Vec::len).collect::<Vec<_>>() != [5, 4, 8, 2]
    {
        return Err("wrong stream population".into());
    }
    let groups: Vec<_> = groups.into_values().collect();
    let counts: Vec<_> = groups
        .iter()
        .map(|g| g.iter().filter(|&&i| curves[i].published).count())
        .collect();
    if counts != [3, 1, 3, 1] {
        return Err("wrong stream counts".into());
    }
    let endpoint_indices: Vec<_> = groups
        .iter()
        .map(|g| *g.iter().max_by_key(|&&i| curves[i].candidate).unwrap())
        .collect();
    let endpoint_mask = endpoint_indices.iter().fold(0_u32, |m, &i| m | (1 << i));
    if actual & endpoint_mask != endpoint_mask {
        return Err("endpoint is not published".into());
    }
    let group_masks: Vec<u32> = groups
        .iter()
        .map(|g| g.iter().fold(0, |m, &i| m | (1 << i)))
        .collect();
    let mut count_null = BTreeSet::new();
    let mut endpoint_null = BTreeSet::new();
    for mask in 0..(1_u32 << curves.len()) {
        if group_masks
            .iter()
            .zip(&counts)
            .all(|(&g, &k)| (mask & g).count_ones() as usize == k)
        {
            count_null.insert(mask);
            if mask & endpoint_mask == endpoint_mask {
                endpoint_null.insert(mask);
            }
        }
    }
    if count_null.len() != 4480 || endpoint_null.len() != 126 {
        return Err("null population mismatch".into());
    }
    let mut attainable = BTreeSet::new();
    let mut tests = 0;
    let mut observed = 0;
    let mut rule_values = Vec::new();
    for feature in 0..35 {
        for lo in 0..16 {
            for hi in lo..16 {
                for aggregation in 0..3 {
                    let values: Vec<i64> = curves
                        .iter()
                        .map(|c| {
                            let v: Vec<_> = (lo..=hi).map(|d| c.rows[&d][feature]).collect();
                            match aggregation {
                                0 => v.iter().sum(),
                                1 => *v.iter().min().unwrap(),
                                _ => *v.iter().max().unwrap(),
                            }
                        })
                        .collect();
                    rule_values.push(values.clone());
                    for higher in [false, true] {
                        tests += 1;
                        if let Some(mask) = ranking_mask(&values, &groups, &counts, higher) {
                            attainable.insert(mask);
                            if mask == actual {
                                observed += 1;
                                println!("observed feature={feature} lo={lo} hi={hi} aggregation={aggregation} higher={higher}");
                            }
                        }
                    }
                }
            }
        }
    }
    if tests != 28560
        || attainable.len() != 684
        || observed != 1
        || !attainable.is_subset(&count_null)
    {
        return Err("original audit not reproduced".into());
    }
    let conditional: Vec<_> = attainable.intersection(&endpoint_null).copied().collect();
    let direct: Vec<_> = endpoint_null
        .iter()
        .copied()
        .filter(|&mask| {
            rule_values
                .iter()
                .any(|values| separates_by_extrema(values, &groups, mask))
        })
        .collect();
    if direct != conditional {
        return Err("label-first and rule-first conditional sets disagree".into());
    }
    println!(
        "label_first_crosscheck=exact_mask_set_match; undirected_rules={}",
        rule_values.len()
    );
    println!(
        "rules={tests} attainable={} count_null={} endpoint_null={} endpoint_attainable={}",
        attainable.len(),
        count_null.len(),
        endpoint_null.len(),
        conditional.len()
    );
    println!(
        "endpoint_candidates={:?}",
        endpoint_indices
            .iter()
            .map(|&i| (curves[i].family, curves[i].candidate))
            .collect::<Vec<_>>()
    );
    println!("actual_mask={actual}");
    println!("endpoint_attainable_masks={conditional:?}");
    println!("standing=unsigned-recorded-table-audit; new_curve_arithmetic=false; earlier_searches_adjusted=false");
    Ok(())
}

fn main() {
    let result = (|| {
        let args: Vec<_> = env::args().collect();
        if args.len() != 2 {
            return Err("usage: reduce cover-metrics.csv".into());
        }
        let text = fs::read_to_string(&args[1]).map_err(|e| e.to_string())?;
        analyze(&parse(&text)?)
    })();
    if let Err(e) = result {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn extrema_requires_one_direction_across_streams() {
        let groups = vec![vec![0, 1], vec![2, 3]];
        assert!(separates_by_extrema(&[1, 2, 3, 4], &groups, 5));
        assert!(separates_by_extrema(&[1, 2, 3, 4], &groups, 10));
        assert!(!separates_by_extrema(&[1, 2, 3, 4], &groups, 9));
        assert!(!separates_by_extrema(&[1, 1, 3, 4], &groups, 5));
        assert!(!separates_by_extrema(&[1, 2, 3, 4], &groups, 0));
    }
    #[test]
    fn strict_cut_and_directions() {
        let g = vec![vec![0, 1, 2]];
        assert_eq!(ranking_mask(&[2, 2, 3], &g, &[1], false), None);
        assert_eq!(ranking_mask(&[1, 2, 3], &g, &[1], false), Some(1));
        assert_eq!(ranking_mask(&[1, 2, 3], &g, &[1], true), Some(4));
        assert_eq!(ranking_mask(&[101, 102, 103], &g, &[1], false), Some(1));
        assert_eq!(ranking_mask(&[1, 2, 2], &g, &[1], true), None);
    }
    #[test]
    fn malformed_population_is_refused() {
        assert!(parse("").is_err());
        assert!(parse("family,candidate,published,d\n192,1,1,0").is_err());
    }
    #[test]
    fn recorded_input_and_row_corruption() {
        let original = include_str!("cover-metrics.csv");
        assert_eq!(parse(original).unwrap().len(), 19);
        let rows: Vec<_> = original.lines().collect();
        let duplicated = format!("{}\n{}\n", original.trim_end(), rows[1]);
        assert!(parse(&duplicated).err().unwrap().contains("duplicate"));
        let missing = rows[..rows.len() - 1].join("\n");
        assert!(parse(&missing).err().unwrap().contains("incomplete"));
        let noninteger = original.replacen("192,139,1,0,", "192,wrong,1,0,", 1);
        assert!(parse(&noninteger).err().unwrap().contains("noninteger"));
        let inconsistent = original.replacen("192,139,1,1,", "192,139,0,1,", 1);
        assert!(parse(&inconsistent).err().unwrap().contains("inconsistent"));
    }
}
