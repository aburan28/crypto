// Translation of either set does not change whether convolution is zero.
// Enumerate both sets containing zero, including supports of size one.
fn convolution(a: u32, b: u32, r: u32) -> u32 {
    let mut mask = 0;
    for i in 0..r {
        if a & (1 << i) != 0 {
            mask ^= ((b << i) | (b >> (r - i))) & ((1 << r) - 1);
        }
    }
    mask
}

fn main() {
    // Outside the size hypothesis (1+x+x^3)(1+x+x^2+x^4) = 1+x^7.
    assert_eq!(convolution(0b1011, 0b10111, 7), 0);
    println!("order,normalized_pairs,nontrivial_pairs,largest_shift_count");
    for r in [3u32, 5, 7, 11, 13, 17] {
        let mut sets = vec![Vec::new(); r as usize + 1];
        for mask in (1u32..(1 << r)).step_by(2) {
            sets[mask.count_ones() as usize].push(mask);
        }
        let (mut pairs, mut nontrivial, mut max_size) = (0u64, 0u64, 0);
        for b in 1..=r {
            let mut scale = 1;
            for s in 1..=r {
                if scale >= r {
                    break;
                }
                for &x in &sets[s as usize] {
                    for &y in &sets[b as usize] {
                        assert_ne!(convolution(x, y, r), 0);
                        pairs += 1;
                        nontrivial += u64::from(s > 1 && b > 1);
                    }
                }
                max_size = max_size.max(s);
                scale *= 2 * b;
            }
        }
        println!("{r},{pairs},{nontrivial},{max_size}");
    }
}
