// Exhaust one batched gate check on repeated uses of a two-bit table.
// The parent is the pointwise product, then extended multilinearly.
const P: i32 = 11;
type Table = [i32; 4];
fn f(x: i32) -> i32 {
    x.rem_euclid(P)
}
fn eq(s: [i32; 2], x: [i32; 2]) -> i32 {
    f((0..2)
        .map(|j| f(s[j] * x[j] + (1 - s[j]) * (1 - x[j])))
        .product())
}
fn extend(a: &Table, x: [i32; 2]) -> i32 {
    let u = f(a[0] + x[0] * (a[1] - a[0]));
    let v = f(a[2] + x[0] * (a[3] - a[2]));
    f(u + x[1] * (v - u))
}
// Interpolate the degree-three message from four values.
fn cubic(y: [i32; 4], t: i32) -> i32 {
    let mut sum = 0;
    for i in 0..4 {
        let mut term = y[i];
        for j in 0..4 {
            if j == i {
                continue;
            }
            let diff = i as i32 - j as i32;
            let inv = (1..P).find(|v| f(diff * v) == 1).unwrap();
            term = f(term * (t - j as i32) * inv);
        }
        sum += term;
    }
    f(sum)
}
// Changes the sum at 0 and 1 by delta before seeing the challenge.
fn alter(mut y: [i32; 4], delta: i32) -> [i32; 4] {
    y[1] = f(y[1] + delta);
    y
}
fn run(name: &str, a: Table, b: Table, points: [[i32; 2]; 2]) {
    let parent: Table = std::array::from_fn(|i| f(a[i] * b[i]));
    let sum = f(parent.iter().sum());
    assert_eq!(sum, f(4 * extend(&parent, [6, 6])));
    let v = points.map(|s| extend(&parent, s));
    let mut honest = 0;
    let mut collisions = 0;
    let mut accepted = 0;
    for l in 0..P {
        for r in 0..P {
            let actual = f(l * v[0] + r * v[1]);
            // Two stale openings with opposite unit errors.
            let delta = f(l - r);
            collisions += i32::from(delta == 0);
            let poly = |x, y| {
                let z = [x, y];
                let weight = f(l * eq(points[0], z) + r * eq(points[1], z));
                f(weight * extend(&a, z) * extend(&b, z))
            };
            let first = std::array::from_fn(|i| f(poly(i as i32, 0) + poly(i as i32, 1)));
            assert_eq!(f(first[0] + first[1]), actual);
            let fake = alter(first, delta);
            assert_eq!(f(fake[0] + fake[1]), f(actual + delta));
            for x in 0..P {
                let real = cubic(first, x);
                let shift = f(cubic(fake, x) - real);
                let second = std::array::from_fn(|j| poly(x, j as i32));
                assert_eq!(f(second[0] + second[1]), real);
                let forged = alter(second, shift);
                assert_eq!(f(forged[0] + forged[1]), f(real + shift));
                for y in 0..P {
                    let expected = poly(x, y);
                    assert_eq!(cubic(second, y), expected);
                    honest += 1;
                    let ok = cubic(forged, y) == expected;
                    assert_eq!(
                        ok,
                        delta == 0 || [0, 2, 3].contains(&x) || [0, 2, 3].contains(&y)
                    );
                    accepted += i32::from(ok);
                }
            }
        }
    }
    assert_eq!(collisions, P);
    assert_eq!(honest, P.pow(4));
    assert_eq!(accepted, honest - (P * P - P) * (P - 3).pow(2));
    println!("{name},{P},{sum},{collisions},{honest},{accepted}");
}
fn main() {
    println!("case,p,sum,weight_collisions,honest_accepts,false_accepts");
    run("disjoint", [1, 0, 0, 2], [0, 3, 4, 0], [[6, 6], [4, 8]]);
    run("repeat", [3, 7, 5, 2], [1, 3, 8, 6], [[2, 7], [2, 7]]);
    run("distinct", [8, 5, 6, 9], [4, 3, 6, 3], [[0, 1], [3, 2]]);
}
