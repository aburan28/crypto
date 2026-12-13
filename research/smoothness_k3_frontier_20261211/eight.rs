//! Construction only. The lower bound comes from #7852.
use super::*;
fn search(
    rows: &[Vec<usize>],
    d: &mut Vec<usize>,
    ban: &mut [bool],
    test: &mut impl FnMut(&[usize]) -> bool,
) -> bool {
    if d.len() == 5 {
        return test(d);
    }
    let missing = |r: &&Vec<usize>| !d.iter().any(|j| r.binary_search(j).is_ok());
    let mut todo = rows.iter().filter(missing);
    let Some(first) = todo.next() else {
        panic!("unexpected early cover")
    };
    if d.len() == 4 {
        let mut c = first
            .iter()
            .copied()
            .filter(|&i| !ban[i])
            .collect::<Vec<_>>();
        for r in todo {
            c.retain(|i| r.binary_search(i).is_ok());
            if c.is_empty() {
                return false;
            }
        }
        for i in c {
            d.push(i);
            if test(d) {
                return true;
            }
            d.pop();
        }
        return false;
    }
    let choices = first
        .iter()
        .copied()
        .filter(|&i| !ban[i])
        .collect::<Vec<_>>();
    for &i in &choices {
        d.push(i);
        ban[i] = true;
        if search(rows, d, ban, test) {
            return true;
        }
        d.pop();
    }
    for i in choices {
        ban[i] = false
    }
    false
}
pub fn construct(a: &[V], p: &[V], l: &[Vec<V>]) -> Vec<V> {
    let mut frequency = vec![0; p.len()];
    let mut rows = projection::requirements(a, p, l);
    for row in &rows {
        for &i in row {
            frequency[i] += 1
        }
    }
    let mut order = (0..p.len()).collect::<Vec<_>>();
    order.sort_by_key(|&i| std::cmp::Reverse(frequency[i]));
    let mut priority = vec![0; p.len()];
    for (i, &x) in order.iter().enumerate() {
        priority[x] = i
    }
    for row in &mut rows {
        for x in row.iter_mut() {
            *x = priority[*x]
        }
        row.sort_unstable()
    }
    rows.sort_by_key(Vec::len);
    let b = words::Old::new(a);
    let mut attempts = 0;
    let mut probes = 0;
    let mut witness = vec![];
    let ok = search(&rows, &mut witness, &mut vec![false; p.len()], &mut |ids| {
        attempts += 1;
        let dict = ids.iter().map(|&i| p[order[i]]).collect::<Vec<_>>();
        let t = words::terms(&dict);
        l.iter().all(|row| {
            probes += 1;
            b.find(&t, row).is_some()
        })
    });
    assert!(ok);
    let mut ids = witness.iter().map(|&i| order[i]).collect::<Vec<_>>();
    ids.sort_unstable();
    println!("EIGHT candidates={} filters={} exact_trials={attempts} orbit_checks={probes} chosen={ids:?}",p.len(),rows.len());
    ids.iter().map(|&i| p[i]).collect()
}
