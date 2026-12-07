//! Self-tests (DESIGN.md section 8). Independent of the data files.

use crate::field::*;
use crate::json;
use crate::rng::SplitMix64;
use crate::sha256::sha256_hex;
use crate::spec::*;

pub struct T {
    pub name: String,
    pub ok: bool,
    pub detail: String,
}

fn t(name: &str, ok: bool, detail: String) -> T {
    T { name: name.to_string(), ok, detail }
}

fn rand_k(kb: &Kb, rng: &mut SplitMix64) -> KE {
    let mut a = [0u64; D];
    for i in 0..D {
        a[i] = rng.below(kb.p);
    }
    a
}

fn frob_iter(k4: &K4, a: &K4E, p: u64, times: u32) -> K4E {
    let mut x = a.clone();
    for _ in 0..times {
        x = pow(k4, &x, p as u128);
    }
    x
}

pub fn run_all() -> Vec<T> {
    let mut out = Vec::new();

    // SHA-256 known answers
    out.push(t(
        "sha256 empty",
        sha256_hex(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        String::new(),
    ));
    out.push(t(
        "sha256 abc",
        sha256_hex(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        String::new(),
    ));
    out.push(t(
        "sha256 448-bit",
        sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")
            == "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        String::new(),
    ));
    let mil = vec![b'a'; 1_000_000];
    out.push(t(
        "sha256 million-a",
        sha256_hex(&mil) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0",
        String::new(),
    ));

    // SplitMix64 known answers (seed 0)
    let mut r0 = SplitMix64(0);
    let a = r0.next_u64();
    let b = r0.next_u64();
    out.push(t(
        "splitmix64 seed 0",
        a == 0xE220A8397B1DCDAF && b == 0x6E789E6AA1B965F4,
        format!("{:016x} {:016x}", a, b),
    ));

    // JSON
    let j = json::parse("{\"a\": [1, -2, 3.5e+10, true, null], \"b\": {\"c\": \"x\\\"y\"}}").unwrap();
    out.push(t(
        "json parse",
        j.get("a").arr().len() == 5 && j.get("a").arr()[1].i64() == -2 && j.get("b").get("c").str() == "x\"y" && j.get("a").arr()[4].is_null(),
        String::new(),
    ));
    let missing = std::panic::catch_unwind(|| {
        let j = json::parse("{\"a\":1}").unwrap();
        j.get("nope").i64()
    });
    out.push(t("json missing key panics", missing.is_err(), String::new()));

    // normset
    let ms = |v: &[u8]| -> u8 { v.iter().fold(0u8, |m, &e| m | (1 << e)) };
    out.push(t(
        "normset cases",
        normset(ms(&[0, 1, 2, 3, 4])) == ms(&[5, 6, 7])
            && normset(ms(&[1, 2, 3, 4])) == ms(&[0, 5, 6, 7])
            && normset(ms(&[0, 1, 2, 3])) == ms(&[0, 1, 2, 3])
            && normset(ms(&[4, 5, 6, 7])) == ms(&[0, 1, 2, 3])
            && normset(0) == 0
            && normset(ms(&[3])) == ms(&[3])
            && normset(ms(&[0, 1, 2, 3, 4, 5, 6, 7])) == 0,
        String::new(),
    ));

    // permutations
    let mut sig = [0u8, 1, 2, 3, 4, 5, 6, 7];
    let mut n = 1;
    let first = sig;
    while next_permutation(&mut sig) {
        n += 1;
    }
    out.push(t(
        "next_permutation 8!",
        n == 40320 && first == [0, 1, 2, 3, 4, 5, 6, 7] && sig == [7, 6, 5, 4, 3, 2, 1, 0],
        format!("count {}", n),
    ));

    // Legendre against brute force
    let mut ok = true;
    for &p in &[5u64, 13, 53, 97] {
        let sq: Vec<bool> = {
            let mut v = vec![false; p as usize];
            for x in 1..p {
                v[((x * x) % p) as usize] = true;
            }
            v
        };
        for x in 0..p {
            let want = if x == 0 { 0 } else if sq[x as usize] { 1 } else { -1 };
            if legendre(x, p) != want {
                ok = false;
            }
        }
    }
    out.push(t("legendre vs brute force (p=5,13,53,97)", ok, String::new()));

    // irreducible-septic test against the exact count (3^7-3)/7 = 312 and (5^7-5)/7 = 11160
    for &(p, want) in &[(3u64, 312usize), (5u64, 11160usize)] {
        let total = (p as usize).pow(7);
        let mut cnt = 0;
        for idx in 0..total {
            let mut f = [0u64; 8];
            let mut x = idx;
            for i in 0..7 {
                f[i] = (x % p as usize) as u64;
                x /= p as usize;
            }
            f[7] = 1;
            if is_irreducible_septic(p, &f) {
                cnt += 1;
            }
        }
        out.push(t(
            &format!("irreducible septics over F_{} (exact count)", p),
            cnt == want,
            format!("counted {} expected {}", cnt, want),
        ));
    }

    // tower at p = 53 with a locally found irreducible septic
    let p = 53u64;
    let mut rng = SplitMix64(424242);
    let f = loop {
        let mut f = [0u64; 8];
        for i in 0..7 {
            f[i] = rng.below(p);
        }
        f[7] = 1;
        if is_irreducible_septic(p, &f) {
            break f;
        }
    };
    let tw = Tower::new(p, &f, &mut rng, &NMode::Random);
    let kb = tw.kb();
    let k2 = tw.k2();
    let k4 = &tw.k4;
    // Kb
    let mut ok = true;
    for _ in 0..20 {
        let (a, b, c) = (rand_k(kb, &mut rng), rand_k(kb, &mut rng), rand_k(kb, &mut rng));
        ok &= kb.mul(&kb.mul(&a, &b), &c) == kb.mul(&a, &kb.mul(&b, &c));
        ok &= kb.mul(&a, &kb.add(&b, &c)) == kb.add(&kb.mul(&a, &b), &kb.mul(&a, &c));
        ok &= kb.mul(&a, &b) == kb.mul(&b, &a);
        if !is_zero(kb, &a) {
            ok &= kb.mul(&a, &inv(kb, &a)) == kb.one();
        }
    }
    out.push(t("Kb associativity, distributivity, commutativity, inverse", ok, String::new()));
    // Kb a^(p^7) = a, and a^(p^k) != a for a generic a
    let a = rand_k(kb, &mut rng);
    let mut x = a;
    for _ in 0..7 {
        x = pow(kb, &x, p as u128);
    }
    out.push(t("Kb Frobenius order 7 (a^(p^7)=a, a^p != a)", x == a && pow(kb, &a, p as u128) != a, String::new()));
    // K2
    let mut ok = true;
    for _ in 0..10 {
        let mk = |rng: &mut SplitMix64| (rand_k(kb, rng), rand_k(kb, rng));
        let (a, b, c) = (mk(&mut rng), mk(&mut rng), mk(&mut rng));
        ok &= k2.mul(&k2.mul(&a, &b), &c) == k2.mul(&a, &k2.mul(&b, &c));
        ok &= k2.mul(&a, &k2.add(&b, &c)) == k2.add(&k2.mul(&a, &b), &k2.mul(&a, &c));
        if !is_zero(k2, &a) {
            ok &= k2.mul(&a, &inv(k2, &a)) == k2.one();
        }
    }
    out.push(t("K2 associativity, distributivity, inverse", ok, String::new()));
    // K4
    let mut ok = true;
    let rk4 = |rng: &mut SplitMix64| -> K4E {
        let mk = |rng: &mut SplitMix64| (rand_k(kb, rng), rand_k(kb, rng));
        (mk(rng), mk(rng))
    };
    for _ in 0..6 {
        let (a, b, c) = (rk4(&mut rng), rk4(&mut rng), rk4(&mut rng));
        ok &= k4.mul(&k4.mul(&a, &b), &c) == k4.mul(&a, &k4.mul(&b, &c));
        ok &= k4.mul(&a, &k4.add(&b, &c)) == k4.add(&k4.mul(&a, &b), &k4.mul(&a, &c));
        ok &= k4.mul(&a, &b) == k4.mul(&b, &a);
    }
    out.push(t("K4 associativity, distributivity, commutativity", ok, String::new()));
    let a = rk4(&mut rng);
    let full = frob_iter(k4, &a, p, 28) == a;
    let mut sub = false;
    for &k in &[1u32, 2, 4, 7, 14] {
        if frob_iter(k4, &a, p, k) == a {
            sub = true;
        }
    }
    out.push(t(
        "K4 has degree 28 (a^(p^28)=a, a^(p^k)!=a for k=1,2,4,7,14)",
        full && !sub,
        String::new(),
    ));
    // i4, z8
    let minus1 = k4.neg(&k4.one());
    let i2 = k4.mul(&tw.i4, &tw.i4);
    let z2 = k4.mul(&tw.z8, &tw.z8);
    let z4 = k4.mul(&z2, &z2);
    let z8_8 = k4.mul(&z4, &z4);
    out.push(t(
        "i4^2=-1, z8^4=-1, z8^8=1, z8^2=i4",
        i2 == minus1 && z4 == minus1 && z8_8 == k4.one() && z2 == tw.i4,
        String::new(),
    ));
    // Tonelli in Kb and K2
    let mut ok = true;
    let nk = kb.from_u64(tw.n);
    for _ in 0..10 {
        let a = rand_k(kb, &mut rng);
        let s = kb.mul(&a, &a);
        let r = tonelli(kb, &s, &nk);
        ok &= kb.mul(&r, &r) == s;
        let a2 = (rand_k(kb, &mut rng), rand_k(kb, &mut rng));
        let s2 = k2.mul(&a2, &a2);
        let r2 = tonelli(k2, &s2, &tw.m);
        ok &= k2.mul(&r2, &r2) == s2;
    }
    out.push(t("tonelli on known squares (Kb, K2)", ok, String::new()));
    // fourth roots of random elements, verified inside fourth_root (asserts)
    let mut ok = true;
    for _ in 0..10 {
        let d = rand_k(kb, &mut rng);
        if is_zero(kb, &d) {
            continue;
        }
        let r = tw.fourth_root(&d);
        let r2 = k4.mul(&r, &r);
        ok &= k4.mul(&r2, &r2) == k4.emb(&k2.emb(&d));
    }
    out.push(t("fourth roots r^4=d on random d in Kb", ok, String::new()));
    // multiplying a fourth root by i^a gives another fourth root
    let d = rand_k(kb, &mut rng);
    let r = tw.fourth_root(&d);
    let r_i = k4.mul(&r, &tw.i4);
    let r_i2 = k4.mul(&r_i, &r_i);
    let ok = k4.mul(&r_i2, &r_i2) == k4.emb(&k2.emb(&d));
    out.push(t("i4 * fourth root is a fourth root", ok, String::new()));
    out
}
