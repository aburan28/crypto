//! Ordered output from bounded batches. Results do not depend on worker count.
use super::*;
use scan::Row;

fn code(n: usize) -> char {
    char::from_digit(n.try_into().unwrap(), 36).unwrap()
}
fn compact(row: &Row) -> String {
    if row.order == 0 {
        return "-------".to_string();
    }
    let n = row.order;
    let max = |a: &[usize]| a.iter().rposition(|&v| v != 0).unwrap();
    let mut text = String::new();
    for v in [
        n / 1296,
        n / 36 % 36,
        n % 36,
        n / row.subgroup + 10 * usize::from(row.branch),
        max(&row.heights) + 10 * usize::from(row.heights.iter().sum::<usize>() < row.subgroup),
        max(&row.lengths),
        max(&row.pure),
    ] {
        text.push(code(v))
    }
    text
}

pub(super) fn census(
    id: usize,
    g: &Geometry,
    e: Option<&Extra>,
    atoms: &[Label],
    entries: &[Entry],
    folder: &str,
) {
    use std::io::Write as _;
    let p = g.short.f.p;
    let plan = evaluate::Plan::new(g, e, atoms, entries);
    let mut file = std::io::BufWriter::new(
        std::fs::File::create(format!("{folder}/points-{id}.bin")).unwrap(),
    );
    let mut rows =
        String::from("s\tkind\torder\timage\tabove\toutside\theights\tlengths\tpure\timage_adds\n");
    let mut codes = String::new();
    let mut cases = BTreeMap::new();
    let mut hard = vec![];
    let mut total = [0usize; 10];
    let mut counts = [0usize; 6];
    let mut pure = [0usize; 7];
    let mut costs = [0usize; 4];
    let (mut smooth, mut branch, mut index, mut high, mut outside, mut bad, mut thirds) =
        (0, 0, 0, 0, 0, 0, 0);
    let mut zeros = String::new();
    let workers = 4;
    for start in (0..=p).step_by(64) {
        let mut batch = std::thread::scope(|scope| {
            let run = |s| scan::scan(g, e, &plan, entries, s);
            (0..workers)
                .map(|j| {
                    scope.spawn(move || {
                        (start + j..=p.min(start + 63))
                            .step_by(workers as usize)
                            .map(run)
                            .collect::<Vec<_>>()
                    })
                })
                .collect::<Vec<_>>()
                .into_iter()
                .flat_map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        batch.sort_by_key(|row| row.s);
        for row in batch {
            let s = row.s;
            codes += &compact(&row);
            if s % 32 == 31 || s == p {
                codes.push('\n')
            }
            if row.order == 0 {
                writeln!(rows, "{s}\tsingular\t-\t-\t-\t-\t-\t-\t-\t-").unwrap();
                continue;
            }
            let kind = if row.branch { "branch" } else { "smooth" };
            if s == 0 {
                zeros = row.zero
            }
            let covered = row.heights.iter().sum::<usize>();
            let above = row.subgroup - covered;
            let absent = row.order - row.subgroup;
            smooth += 1;
            branch += usize::from(row.branch);
            thirds += usize::from(row.order % 3 == 0);
            index += usize::from(absent > 0);
            bad += usize::from(row.lengths[4..].iter().sum::<usize>() > 0);
            high += above;
            outside += absent;
            for (a, b) in total.iter_mut().zip(row.heights) {
                *a += b
            }
            for (a, b) in counts.iter_mut().zip(row.lengths) {
                *a += b
            }
            for (a, b) in pure.iter_mut().zip(row.pure) {
                *a += b
            }
            costs[0] += plan.sums.len() + entries.len();
            costs[1] += row.adds;
            costs[2] += row.order;
            costs[3] += row.bytes.len();
            hard.extend(row.hard);
            for (k, v) in row.examples {
                cases.entry(k).or_insert(v);
            }
            writeln!(
                rows,
                "{s}\t{kind}\t{}\t{}\t{above}\t{absent}\t{}\t{}\t{}\t{}",
                row.order,
                row.subgroup,
                list(&row.heights),
                list(&row.lengths),
                list(&row.pure),
                row.adds
            )
            .unwrap();
            file.write_all(&row.bytes).unwrap();
        }
    }
    file.flush().unwrap();
    assert!(matches!(branch, 0 | 2));
    assert_eq!(rows.lines().count(), p as usize + 2);
    assert_eq!(total.iter().sum::<usize>() + high + outside, costs[2]);
    assert_eq!(total.iter().sum::<usize>(), counts.iter().sum::<usize>());
    assert_eq!(total.iter().sum::<usize>(), pure.iter().sum::<usize>());
    std::fs::write(format!("{folder}/zero-{id}.tsv"), zeros).unwrap();
    std::fs::write(format!("{folder}/codes-{id}.txt"), codes).unwrap();
    std::fs::write(format!("{folder}/fibres-{id}.tsv"), rows).unwrap();
    println!("BASE {id} smooth={smooth} branch={branch} three_divides={thirds} proper_image={index} above={high} outside={outside} fails={bad}");
    println!(
        "POINTS {id} heights={} lengths={} pure={}",
        list(&total),
        list(&counts),
        list(&pure)
    );
    let verify = entries.iter().map(|v| v.word.len()).sum::<usize>() * smooth;
    println!("COST {id} partials={} orbits={} setup_add={} image_add={} queries={} bytes={} verify_add={verify}",plan.sums.len(),entries.len(),costs[0],costs[1],costs[2],costs[3]);
    println!("CASES {id} {cases:?}");
    verify::witnesses(id, g, e, entries, folder, cases, hard);
}
