//! Native local timing of the qualified evaluator and explicit addition backends.
use num_bigint::BigUint;
use num_traits::Zero;
use p192_fp5_velu::*;
use serde_json::{json, Value};
use std::ffi::{c_int, c_long, c_void, CStr};
use std::hint::black_box;
use std::io::Write;
use std::time::Instant;

const FIXTURE: &str = include_str!("../../../runs/local-20261129T1954Z/result.json");
const ARMS: [&str; 8] = [
    "original",
    "paired",
    "trace_a",
    "trace_b",
    "rust_affine",
    "openssl_projective_a",
    "openssl_projective_b",
    "openssl_affine",
];
type BP = Option<(BigUint, BigUint)>;

fn integer(v: &Value) -> BigUint {
    v.as_str().unwrap().parse().unwrap()
}
fn fp5(v: &Value) -> F {
    std::array::from_fn(|i| integer(&v[i]))
}
fn point(v: &Value) -> Point {
    if v.is_null() {
        None
    } else {
        Some((fp5(&v[0]), fp5(&v[1])))
    }
}
fn base(p: &Point) -> BP {
    p.as_ref().map(|(x, y)| {
        assert!(Field::is_base(x) && Field::is_base(y));
        (x[0].clone(), y[0].clone())
    })
}
fn oct(p: &BP) -> Vec<u8> {
    let Some((x, y)) = p else { return vec![0] };
    let mut out = vec![4];
    for a in [x, y] {
        let b = a.to_bytes_be();
        assert!(b.len() <= 24);
        out.extend(vec![0; 24 - b.len()]);
        out.extend(b);
    }
    out
}
fn add(p: &BP, q: &BP, modulus: &BigUint, a: &BigUint) -> BP {
    let (Some((x, y)), Some((u, v))) = (p, q) else {
        return if p.is_none() { q.clone() } else { p.clone() };
    };
    if x == u && (y + v) % modulus == BigUint::zero() {
        return None;
    }
    let sub = |x: &BigUint, y: &BigUint| (x + modulus - y) % modulus;
    let (num, den) = if p == q {
        ((x * x * 3u32 + a) % modulus, (y * 2u32) % modulus)
    } else {
        (sub(v, y), sub(u, x))
    };
    let slope = num * den.modpow(&(modulus - 2u32), modulus) % modulus;
    let xx = sub(&sub(&(&slope * &slope % modulus), x), u);
    let yy = sub(&(&slope * sub(x, &xx) % modulus), y);
    Some((xx, yy))
}

#[link(name = "crypto")]
extern "C" {
    fn OBJ_txt2nid(s: *const i8) -> c_int;
    fn EC_GROUP_new_by_curve_name(n: c_int) -> *mut c_void;
    fn EC_GROUP_free(g: *mut c_void);
    fn BN_CTX_new() -> *mut c_void;
    fn BN_CTX_free(c: *mut c_void);
    fn EC_POINT_new(g: *const c_void) -> *mut c_void;
    fn EC_POINT_free(p: *mut c_void);
    fn EC_POINT_oct2point(
        g: *const c_void,
        p: *mut c_void,
        b: *const u8,
        n: usize,
        c: *mut c_void,
    ) -> c_int;
    fn EC_POINT_point2oct(
        g: *const c_void,
        p: *const c_void,
        form: c_int,
        b: *mut u8,
        n: usize,
        c: *mut c_void,
    ) -> usize;
    fn EC_POINT_add(
        g: *const c_void,
        r: *mut c_void,
        p: *const c_void,
        q: *const c_void,
        c: *mut c_void,
    ) -> c_int;
    fn OpenSSL_version(t: c_int) -> *const i8;
}
#[repr(C)]
struct Timespec {
    sec: c_long,
    nsec: c_long,
}
extern "C" {
    fn clock_gettime(clock: c_int, out: *mut Timespec) -> c_int;
}
fn cpu_ns() -> u64 {
    let mut t = Timespec { sec: 0, nsec: 0 };
    assert_eq!(unsafe { clock_gettime(3, &mut t) }, 0); // Linux CLOCK_THREAD_CPUTIME_ID
    (t.sec as u64) * 1_000_000_000 + t.nsec as u64
}
struct Ssl {
    group: *mut c_void,
    ctx: *mut c_void,
    inputs: Vec<*mut c_void>,
    q: *mut c_void,
    outputs: Vec<*mut c_void>,
}
impl Ssl {
    fn new(inputs: &[BP], q: &BP) -> Self {
        unsafe {
            let group = EC_GROUP_new_by_curve_name(OBJ_txt2nid(c"prime192v1".as_ptr()));
            let ctx = BN_CTX_new();
            assert!(!group.is_null() && !ctx.is_null());
            let import = |p: &BP| {
                let ptr = EC_POINT_new(group);
                assert!(!ptr.is_null());
                let b = oct(p);
                assert_eq!(EC_POINT_oct2point(group, ptr, b.as_ptr(), b.len(), ctx), 1);
                ptr
            };
            let imported = inputs.iter().map(import).collect();
            let outputs = inputs
                .iter()
                .map(|_| {
                    let p = EC_POINT_new(group);
                    assert!(!p.is_null());
                    p
                })
                .collect();
            Self {
                group,
                ctx,
                inputs: imported,
                q: import(q),
                outputs,
            }
        }
    }
    fn addition(&self, i: usize) {
        assert_eq!(
            unsafe {
                EC_POINT_add(
                    self.group,
                    self.outputs[i],
                    self.inputs[i],
                    self.q,
                    self.ctx,
                )
            },
            1
        );
    }
    fn encoded(&self, i: usize, out: &mut [u8; 49]) {
        assert_eq!(
            unsafe {
                EC_POINT_point2oct(
                    self.group,
                    self.outputs[i],
                    4,
                    out.as_mut_ptr(),
                    49,
                    self.ctx,
                )
            },
            49
        );
    }
}
impl Drop for Ssl {
    fn drop(&mut self) {
        unsafe {
            for p in self.inputs.iter().chain(self.outputs.iter()) {
                EC_POINT_free(*p)
            }
            EC_POINT_free(self.q);
            BN_CTX_free(self.ctx);
            EC_GROUP_free(self.group);
        }
    }
}
fn memory() -> Value {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    json!({"VmRSS_kib":s.lines().find(|x|x.starts_with("VmRSS:")).unwrap().split_whitespace().nth(1).unwrap().parse::<u64>().unwrap(),
        "VmHWM_kib":s.lines().find(|x|x.starts_with("VmHWM:")).unwrap().split_whitespace().nth(1).unwrap().parse::<u64>().unwrap()})
}
fn stage<T>(name: &str, stages: &mut Vec<Value>, f: impl FnOnce() -> T) -> T {
    let c = cpu_ns();
    let t = Instant::now();
    let out = f();
    let wall = t.elapsed().as_nanos() as u64;
    let cpu = cpu_ns() - c;
    stages.push(json!({"stage":name,"wall_ns":wall,"thread_cpu_ns":cpu,"memory":memory()}));
    out
}
fn stats(v: &[f64]) -> Value {
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    json!({"n":s.len(),"min":s[0],"median":s[s.len()/2],"max":s[s.len()-1]})
}
fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    s[s.len() / 2]
}

struct Inputs {
    points: Vec<Point>,
    images: Vec<Point>,
    base: Vec<BP>,
    add_expected: Vec<BP>,
    q: BP,
}
fn batch(
    arm: usize,
    map: &Velu<'_>,
    inputs: &Inputs,
    ssl: &Ssl,
    round: usize,
    warm: bool,
) -> Value {
    let sweeps = if arm < 4 {
        4
    } else if arm == 5 || arm == 6 {
        4096
    } else {
        1024
    };
    let count = inputs.points.len();
    let mut last = vec![None; count];
    let mut last_base = vec![None; count];
    let mut encoded = vec![[0u8; 49]; count];
    let c = cpu_ns();
    let t = Instant::now();
    for _ in 0..sweeps {
        for i in 0..count {
            match arm {
                0 => last[i] = black_box(map.direct(black_box(&inputs.points[i]))),
                1 => last[i] = black_box(map.paired(black_box(&inputs.points[i]))),
                2 | 3 => last[i] = black_box(map.traced(black_box(&inputs.points[i])).unwrap()),
                4 => {
                    last_base[i] = black_box(add(
                        black_box(&inputs.base[i]),
                        black_box(&inputs.q),
                        &map.curve.f.p,
                        &map.curve.a[0],
                    ))
                }
                5 | 6 => {
                    ssl.addition(black_box(i));
                    black_box(ssl.outputs[i]);
                }
                7 => {
                    ssl.addition(black_box(i));
                    ssl.encoded(i, &mut encoded[i]);
                    black_box(&encoded[i]);
                }
                _ => unreachable!(),
            }
        }
    }
    let wall = t.elapsed().as_nanos() as u64;
    let cpu = cpu_ns() - c;
    for i in 0..count {
        match arm {
            0..=3 => assert_eq!(last[i], inputs.images[i]),
            4 => assert_eq!(last_base[i], inputs.add_expected[i]),
            5 | 6 => {
                ssl.encoded(i, &mut encoded[i]);
                assert_eq!(encoded[i].as_slice(), oct(&inputs.add_expected[i]));
            }
            7 => assert_eq!(encoded[i].as_slice(), oct(&inputs.add_expected[i])),
            _ => unreachable!(),
        }
    }
    json!({"arm":ARMS[arm],"round":round,"warmup":warm,"calls":sweeps*count,"wall_ns":wall,"thread_cpu_ns":cpu,
        "wall_ns_per_call":wall as f64/(sweeps*count) as f64,"thread_cpu_ns_per_call":cpu as f64/(sweeps*count) as f64,
        "all_last_fixture_outputs_checked":true})
}
fn run(mut file: std::fs::File) {
    let start = Instant::now();
    let start_cpu = cpu_ns();
    let mut stages = Vec::new();
    let fixture: Value = stage("reference_json_loading", &mut stages, || {
        serde_json::from_str(FIXTURE).unwrap()
    });
    let p = integer(&fixture["p"]);
    let r = integer(&fixture["r"]);
    let mut field_attempts = Vec::new();
    let f = stage("field_candidates_and_frobenius_matrix", &mut stages, || {
        for c in 1..=32 {
            match Field::new_counted(p.clone(), c) {
                Ok(f) => {
                    field_attempts
                        .push(json!({"c":c,"status":"accepted","counts":f.counts().json()}));
                    return f;
                }
                Err((error, counts)) => {
                    field_attempts.push(json!({"c":c,"status":error,"counts":counts.json()}))
                }
            }
        }
        panic!("field budget exhausted")
    });
    let curve = Curve {
        f: &f,
        a: fp5(&fixture["source"]["a"]),
        b: fp5(&fixture["source"]["b"]),
    };
    let g = point(&fixture["evaluations"][1]["input"]);
    let order = stage("source_guards_and_extension_order", &mut stages, || {
        assert!(curve.on(&g));
        assert!(curve.mul(&g, &r).is_none());
        extension_order(&p, &r)
    });
    f.reset_counts();
    let (k, kernel_attempts) = stage("kernel_construction", &mut stages, || {
        kernel_generator(&curve, &order, 311, 6).unwrap()
    });
    let kernel_counts = f.counts().json();
    let map = stage(
        "kernel_enumeration_and_map_preparation",
        &mut stages,
        || Velu::new(curve, k.clone(), 311, 6).unwrap(),
    );
    assert_eq!(k, point(&fixture["kernel"]["generator"]));
    assert_eq!(map.target_a, fp5(&fixture["codomain"]["a"]));
    assert_eq!(map.target_b, fp5(&fixture["codomain"]["b"]));
    let inputs = stage(
        "fixture_and_addition_reference_generation",
        &mut stages,
        || {
            let rows = fixture["evaluations"].as_array().unwrap();
            let points: Vec<_> = rows.iter().skip(1).map(|x| point(&x["input"])).collect();
            let images: Vec<_> = rows.iter().skip(1).map(|x| point(&x["output"])).collect();
            let q = map.curve.mul(&g, &BigUint::from(17u32));
            let add_expected = points.iter().map(|x| base(&map.curve.add(x, &q))).collect();
            for (x, y) in points.iter().zip(images.iter()) {
                assert_eq!(map.direct(x), *y);
                assert_eq!(map.paired(x), *y);
                assert_eq!(map.traced(x).unwrap(), *y);
            }
            Inputs {
                base: points.iter().map(base).collect(),
                points,
                images,
                add_expected,
                q: base(&q),
            }
        },
    );
    let ssl = stage("openssl_context_and_inputs", &mut stages, || {
        Ssl::new(&inputs.base, &inputs.q)
    });
    let setup_wall = start.elapsed().as_nanos() as u64;
    let setup_cpu = cpu_ns() - start_cpu;
    let mut warmups = Vec::new();
    for arm in 0..8 {
        warmups.push(batch(arm, &map, &inputs, &ssl, 0, true));
    }
    let mut rows = Vec::new();
    for round in 0..9 {
        let mut arms: Vec<_> = (0..8).map(|i| (i + round) % 8).collect();
        if round % 2 == 1 {
            arms.reverse();
        }
        for arm in arms {
            rows.push(batch(arm, &map, &inputs, &ssl, round, false));
        }
    }
    let mut summaries = serde_json::Map::new();
    let mut controls = Vec::new();
    let mut ratios = Vec::new();
    for clock in ["wall_ns_per_call", "thread_cpu_ns_per_call"] {
        let values = |arm: &str| -> Vec<f64> {
            rows.iter()
                .filter(|x| x["arm"] == arm)
                .map(|x| x[clock].as_f64().unwrap())
                .collect()
        };
        let mut arms = serde_json::Map::new();
        for arm in ARMS {
            arms.insert(arm.into(), stats(&values(arm)));
        }
        summaries.insert(clock.into(), Value::Object(arms));
        for (a, b) in [
            ("trace_a", "trace_b"),
            ("openssl_projective_a", "openssl_projective_b"),
        ] {
            let v: Vec<_> = values(a)
                .iter()
                .zip(values(b))
                .map(|(a, b)| a / b)
                .collect();
            let accepted =
                (0.90..=1.10).contains(&median(&v)) && v.iter().all(|r| (0.75..=1.25).contains(r));
            controls.push(json!({"clock":clock,"a":a,"b":b,"paired_ratios":v,"summary":stats(&v),"accepted":accepted}));
        }
        for baseline in [
            "original",
            "paired",
            "rust_affine",
            "openssl_projective_a",
            "openssl_affine",
        ] {
            let v: Vec<_> = values(baseline)
                .iter()
                .zip(values("trace_a"))
                .map(|(b, t)| b / t)
                .collect();
            let k = 1.0 / median(&v);
            let trigger_model = if baseline == "original" || baseline == "paired" {
                None
            } else {
                Some(
                    json!({"trace_to_addition":k,"m_for_at_most_10_percent_extra":(k/0.10).ceil(),"m_for_at_most_1_percent_extra":(k/0.01).ceil()}),
                )
            };
            ratios.push(json!({"clock":clock,"baseline":baseline,"ratio_definition":"baseline/trace_a","paired_ratios":v,"summary":stats(&v),
                "conditional_trigger_model":trigger_model}));
        }
    }
    let result = json!({"schema":"p192-degree311-local-timing/v1","status":"completed_output_checks_passed","rounds":rows,"warmups":warmups,
        "summary":summaries,"aa_controls":controls,"paired_comparisons":ratios,"setup":{"wall_ns":setup_wall,"thread_cpu_ns":setup_cpu,"stages":stages},
        "field_attempts":field_attempts,"kernel_attempts":kernel_attempts,"kernel_counts":kernel_counts,
        "map_counts":{"guards":map.setup_counts[0].json(),"enumeration":map.setup_counts[1].json(),"preparation":map.setup_counts[2].json()},
        "openssl_version":unsafe {CStr::from_ptr(OpenSSL_version(0))}.to_str().unwrap(),"memory_after":memory(),
        "scope":"instrumented Rust evaluator, Rust BigUint affine and OpenSSL additions; host admission recorded externally; no walk or ECDLP timing",
        "conditional_model":"one baseline addition per ordinary step; one trace call per m steps; excludes carrier, return map, routing, storage and mixing"});
    writeln!(file, "{}", serde_json::to_string_pretty(&result).unwrap()).unwrap();
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(
        args.len() == 3 && args[1] == "--out",
        "usage: timing --out NEW_JSON"
    );
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])
        .unwrap();
    run(file);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn base_addition_matches_independent_openssl_on_fixtures() {
        let v: Value = serde_json::from_str(FIXTURE).unwrap();
        let p = integer(&v["p"]);
        let a = integer(&v["source"]["a"][0]);
        let points: Vec<_> = v["evaluations"]
            .as_array()
            .unwrap()
            .iter()
            .skip(1)
            .map(|r| base(&point(&r["input"])))
            .collect();
        let q = points[0].clone();
        let ssl = Ssl::new(&points, &q);
        for (i, x) in points.iter().enumerate() {
            ssl.addition(i);
            let mut b = [0; 49];
            ssl.encoded(i, &mut b);
            assert_eq!(b.as_slice(), oct(&add(x, &q, &p, &a)));
        }
        let x = points[0].clone();
        let (xx, yy) = x.as_ref().unwrap();
        assert!(add(&x, &Some((xx.clone(), &p - yy)), &p, &a).is_none());
    }
}
