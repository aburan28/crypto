"""fqkara: Karatsuba products in F_{p^2} and F_{p^6} (and a dedicated F_{p^2} square), active only with FQKARA=1.
Every result is the same field element as the schoolbook formula; only the F_p calls (mm/am/sm), which the
bitop tally counts, change. The legacy model counters (`count`) are left unchanged, so reported fields that
read them (transfer_muls, weil_muls, lin_muls) do not change.
Usage: python3 -I patch_fqkara.py <mini23 dir>"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_cover.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub("#[derive(Clone)]\npub struct Fq {\n", """fn fqkara() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("FQKARA").is_ok_and(|v| v == "1"))
}

#[derive(Clone)]
pub struct Fq {
""")
sub("""    pub fn sq(&self, a: &E2) -> E2 {
        self.mul(a, a)
    }
    pub fn conj(&self, a: &E2) -> E2 {""", """    pub fn sq(&self, a: &E2) -> E2 {
        if !fqkara() {
            return self.mul(a, a);
        }
        // (a0 + a1 s)^2 = a0^2 + w a1^2 + 2 a0 a1 s: four products, two additions.
        let p = self.p;
        self.count(5);
        let m00 = mm(a.0[0], a.0[0], p);
        let m11 = mm(a.0[1], a.0[1], p);
        let t = mm(a.0[0], a.0[1], p);
        E2([am(m00, mm(self.w, m11, p), p), am(t, t, p)])
    }
    pub fn conj(&self, a: &E2) -> E2 {""")
sub("""    fn mul(&self, a: &E2, b: &E2) -> E2 {
        let p = self.p;
        self.count(5);
        let m00 = mm(a.0[0], b.0[0], p);
        let m11 = mm(a.0[1], b.0[1], p);
        E2([""", """    fn mul(&self, a: &E2, b: &E2) -> E2 {
        let p = self.p;
        self.count(5);
        let m00 = mm(a.0[0], b.0[0], p);
        let m11 = mm(a.0[1], b.0[1], p);
        if fqkara() {
            // Karatsuba: a0 b1 + a1 b0 = (a0 + a1)(b0 + b1) - a0 b0 - a1 b1.
            let mid = mm(am(a.0[0], a.0[1], p), am(b.0[0], b.0[1], p), p);
            return E2([am(m00, mm(self.w, m11, p), p), sm(sm(mid, m00, p), m11, p)]);
        }
        E2([""")
sub("""    fn mul(&self, a: &E6, b: &E6) -> E6 {
        let f = &self.f;
        let mut d = [E2::ZERO; 5];""", """    fn mul(&self, a: &E6, b: &E6) -> E6 {
        let f = &self.f;
        if fqkara() {
            // Three-term Karatsuba over F_q: six products instead of nine.
            let (a0, a1, a2) = (&a.0[0], &a.0[1], &a.0[2]);
            let (b0, b1, b2) = (&b.0[0], &b.0[1], &b.0[2]);
            let v0 = f.mul(a0, b0);
            let v1 = f.mul(a1, b1);
            let v2 = f.mul(a2, b2);
            let v01 = f.mul(&f.add(a0, a1), &f.add(b0, b1));
            let v02 = f.mul(&f.add(a0, a2), &f.add(b0, b2));
            let v12 = f.mul(&f.add(a1, a2), &f.add(b1, b2));
            let d1 = f.sub(&f.sub(&v01, &v0), &v1);
            let d2 = f.add(&f.sub(&f.sub(&v02, &v0), &v2), &v1);
            let d3 = f.sub(&f.sub(&v12, &v1), &v2);
            return E6([f.add(&v0, &f.mul(&self.s, &d3)), f.add(&d1, &f.mul(&self.s, &v2)), d2]);
        }
        let mut d = [E2::ZERO; 5];""")
open(path, "w").write(s)
print("fqkara patch applied")
