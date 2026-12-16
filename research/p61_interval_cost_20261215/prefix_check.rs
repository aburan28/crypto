// Fixed F_257 fixture only. Compile with the two unmodified mirror sources.
mod lookup {
    #![allow(non_snake_case, dead_code, unused_variables)]
    include!(env!("LOOK_SOURCE"));

    // Build the specified FrameIn directly. The source st_of shifts u64 by
    // indices up to 4094, which are outside its width in a checked build.
    pub fn test(prefix: &[bool]) -> (u64, u64) {
        let mut st = St::zero();
        let fields = [(0,257_u64), (1,3), (2,7), (4,76), (5,68)];
        let mut len = prefix.len() + 1;
        for (a,v) in fields {
            let width = (u64::BITS - v.leading_zeros()) as usize;
            len += width;
            for j in 0..width { st.ar[a][1+j] = (v >> j) & 1; }
        }
        st.sc[0] = len as u64;
        for (j,bit) in prefix.iter().enumerate() { st.ar[6][1+j] = u64::from(*bit); }
        for j in 0..4 { st.ar[9][1+j] = ((prefix.len() >> j) & 1) as u64; }
        let threshold = len + 50; // same toy convention as the mirror
        let (value, charge, decoded) = lookcnt_exec(2, threshold, &mut st);
        assert_eq!(decoded, (257,3,7,76,68,prefix.to_vec()));
        assert_eq!(charge, (3*threshold + 32*len + 1) as u64);
        (value, charge)
    }
}

mod guarded {
    #![allow(non_snake_case, dead_code, unused_variables)]
    include!(env!("CC_SOURCE"));
    pub fn test(prefix: &[bool]) -> u64 {
        let (bits, answer, good, _) = cccmd(257, 3, 7, 2, 76, 68, prefix);
        assert!(good);
        let value = answer.unwrap();
        assert_eq!(bits, encode_nat(value));
        value
    }
}

// Incidence reference: P + Q = (76,68) iff the line through P,Q
// contains (76,-68). The three x values are distinct in this fixture.
fn first_letters() -> Vec<u32> {
    let mut points = Vec::new();
    for x in 0_i32..17 {
        for y in 0_i32..257 {
            if (y*y - x*x*x - 3*x - 7).rem_euclid(257) == 0 { points.push((x,y)); }
        }
    }
    let mut words = Vec::new();
    for &(x,y) in &points {
        for &(u,v) in &points {
            if x != u && ((v-y)*(76-x) - (189-y)*(u-x)).rem_euclid(257) == 0 {
                words.push(2*x as u32 + u32::from(y > 128));
            }
        }
    }
    assert_eq!(words.len(), 2);
    assert_ne!(words[0], words[1]);
    words
}

fn main() {
    let first = first_letters();
    println!("prefix_bits,patterns,reference_nonzero,lookup_mismatch,guarded_mismatch,lookup_path_charge");
    for len in 0..=6 {
        let (mut hits, mut mismatch, mut charge) = (0, 0, 0);
        for key in 0..1_u32 << len {
            let prefix: Vec<bool> = (0..len).rev().map(|j| (key >> j) & 1 != 0).collect();
            let count = first.iter().filter(|&&k| k >> (6-len) == key).count() as u64;
            let (raw, cost) = lookup::test(&prefix);
            assert_eq!(guarded::test(&prefix), count);
            assert_eq!(raw, 2, "the pinned lookup callback changed");
            if key > 0 { assert_eq!(cost, charge); }
            charge = cost;
            hits += u32::from(count > 0);
            mismatch += u32::from(count != raw);
        }
        if len == 6 { assert_eq!((hits,mismatch), (2,64)); }
        println!("{len},{},{hits},{mismatch},0,{charge}", 1 << len);
    }
}
