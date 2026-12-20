//! Exhaustive Boolean truth tables on 1 through 4 bits only.
//! A mask stores a set of strings. A hash permutes those strings, not the bits.

fn bucket(y: usize) -> usize {
    (usize::BITS - y.leading_zeros()) as usize
}

fn start(j: usize) -> usize {
    if j == 0 { 0 } else { 1 << (j - 1) }
}

fn offset(j: usize) -> usize {
    if j == 0 { 0 } else { 1 + j * (j - 1) / 2 }
}

fn decode(wide: usize, s: usize) -> Option<usize> {
    if wide == 0 {
        return None;
    }
    let v = wide.trailing_zeros() as usize;
    let j = (0..=s).find(|&i| offset(i) == v)?;
    let payload = (wide >> v) & ((1 << j.max(1)) - 1);
    assert_eq!(payload % 2, 1);
    Some(start(j) + payload / 2)
}

#[derive(Clone, Copy)]
struct Answer {
    narrow_y: Option<usize>,
    wide: usize,
    wide_y: Option<usize>,
    first_singleton: Option<usize>,
}

// Cache results by image mask. Each affine permutation of all the input
// masks runs through exactly this same table in a different order.
fn answer(image: usize, s: usize, u: usize, width: usize) -> Answer {
    let n = image.count_ones() as usize;
    let mut q = 1;
    while n != 0 && q < u && 3 * n * (2 * q) <= 2 * u {
        q *= 2;
    }
    let mut narrow = 0;
    let mut selected = Vec::new();
    let mut wide = 0;
    let mut first = Vec::new();
    for y in 0..u {
        if image & (1 << y) == 0 {
            continue;
        }
        if y < q {
            narrow += q + y;
            selected.push(y);
        }
        let j = bucket(y);
        if first.is_empty() || bucket(first[0]) == j {
            first.push(y);
        }
        wide += (1 + 2 * (y - start(j))) << offset(j);
    }
    assert!(narrow < 2 * u);
    let narrow_y = if (q..2 * q).contains(&narrow) {
        Some(narrow - q)
    } else {
        None
    };
    assert_eq!(narrow_y.is_some(), selected.len() == 1);
    if let Some(y) = narrow_y {
        assert_eq!(selected, [y]);
    }
    assert!(wide < 1 << width);
    assert_eq!(wide == 0, image == 0);
    let wide_y = decode(wide, s);
    let first_singleton = if first.len() == 1 { Some(first[0]) } else { None };
    if let Some(y) = first_singleton {
        assert_eq!(wide_y, Some(y));
    }
    Answer { narrow_y, wide, wide_y, first_singleton }
}

// Independently enumerate the paths of a one-choice chain on tiny inputs.
// A selection token applies to a forced constant or to one enabled lower bit.
fn path_sum(y: usize, digits: usize, unit: usize, shift: usize) -> usize {
    let mut sum=0;
    for mask in 0..(1usize << (digits+1)) {
        let mut used=false;
        let mut weight=1;
        for i in 0..=digits {
            if mask & (1 << i) == 0 { continue; }
            if used || (i<digits && y & (1 << i) == 0) {
                weight=0;
                break;
            }
            used=true;
            weight *= if i==digits { unit } else { 1 << (i+shift) };
        }
        if used { sum+=weight; }
    }
    sum
}

fn run(s: usize) {
    assert!((1..=4).contains(&s));
    let u = 1usize << s;
    for y in 0..u {
        for i in 0..=s {
            let q=1usize << i;
            if y<q { assert_eq!(path_sum(y,i,q,0),q+y); }
        }
        let j=(0..s).rev().find(|i| y & (1 << i) != 0).map_or(0,|i| i+1);
        assert_eq!(j,bucket(y));
        assert_eq!(path_sum(y,j.saturating_sub(1),1,1),1+2*(y-start(j)));
    }
    let masks = 1usize << u;
    let hashes = u * u / 2;
    let width = s + s * (s + 1) / 2;
    let tables: Vec<_> = (0..masks).map(|m| answer(m, s, u, width)).collect();
    let full = tables[masks - 1].wide;
    assert!(full >= 1 << (width - 1) && full < 1 << width);

    let mut narrow = vec![0usize; masks];
    let mut singletons = vec![0usize; masks];
    let mut verified = vec![0usize; masks];
    let mut outside = 0;
    let mut example = None;
    let mut packed_trials = 0;
    let mut images = vec![0usize; masks];
    for a in (1..u).step_by(2) {
        let inv = (1..u).find(|&v| v * a % u == 1).unwrap();
        for b in 0..u {
            let unhash = |y: usize| (y + u - b) * inv % u;
            let mut perm = [0usize; 16];
            for (x, bit) in perm.iter_mut().enumerate().take(u) {
                let y = (a * x + b) % u;
                assert_eq!(unhash(y), x);
                *bit = 1 << y;
            }
            for m in 0..masks {
                if m != 0 {
                    let x = m.trailing_zeros() as usize;
                    images[m] = images[m & (m - 1)] | perm[x];
                }
                let image = images[m];
                assert_eq!(image.count_ones(), m.count_ones());
                let result = tables[image];
                if let Some(y) = result.narrow_y {
                    let x = unhash(y);
                    assert_ne!(m & (1 << x), 0);
                    narrow[m] += 1;
                }
                if let Some(y) = result.first_singleton {
                    let x = unhash(y);
                    assert_eq!(result.wide_y.map(unhash), Some(x));
                    assert_ne!(m & (1 << x), 0);
                    singletons[m] += 1;
                }
                if let Some(y) = result.wide_y {
                    let x = unhash(y);
                    if m & (1 << x) != 0 {
                        verified[m] += 1;
                    } else {
                        outside += 1;
                        if example.is_none() {
                            example = Some(format!("{m},{a},{b},{},{x}", result.wide));
                        }
                    }
                }
                // The second offset is b+1 mod U. Rotating the image by one
                // position gives exactly that hash, without an independence claim.
                let shifted = ((image << 1) & (masks - 1)) | (image >> (u - 1));
                let other = tables[shifted].wide;
                let packed = result.wide + (other << width);
                assert!(packed < 1 << (2 * width));
                assert_eq!(packed & ((1 << width) - 1), result.wide);
                assert_eq!(packed >> width, other);
                packed_trials += 1;
            }
        }
    }
    assert_eq!((narrow[0], singletons[0], verified[0]), (0, 0, 0));
    assert_eq!(packed_trials, masks * hashes);
    for m in 1..masks {
        assert!(9 * narrow[m] >= 2 * hashes);
        assert!(3 * singletons[m] >= hashes);
        assert!(singletons[m] <= verified[m] && verified[m] <= hashes);
    }
    if s >= 3 {
        assert!(outside > 0);
    }
    let total = |xs: &[usize]| xs.iter().sum::<usize>();
    let min = |xs: &[usize]| *xs[1..].iter().min().unwrap();
    let bad = example.unwrap_or_else(|| ",,,,".to_string());
    println!(
        "{s},{u},{masks},{hashes},{},{},{width},{full},{},{},{},{},{outside},{bad},{packed_trials}",
        total(&narrow), min(&narrow), total(&singletons), min(&singletons),
        total(&verified), min(&verified)
    );
}

fn main() {
    println!("s,U,masks,hashes_per_mask,narrow_successes,narrow_min,wide_bits,wide_full_set,first_singletons,first_singleton_min,verified_decodes,verified_min,outside_decodes,first_bad_mask,first_bad_a,first_bad_b,first_bad_answer,first_bad_candidate,packed_trials");
    for s in 1..=4 {
        run(s);
    }
}
