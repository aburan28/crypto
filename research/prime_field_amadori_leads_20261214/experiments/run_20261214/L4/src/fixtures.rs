use crate::curve::{Curve, Pt};

#[derive(Clone, Debug)]
pub struct Fixture {
    pub id: &'static str,
    pub slug: &'static str,
    pub toy: bool,
    pub p: u64,
    pub a: i64,
    pub b: i64,
    pub r: u64,
    pub g: (u64, u64),
    pub q_pub: Option<(u64, u64)>,
    pub public_log: Option<u64>,
}

impl Fixture {
    pub fn curve(&self) -> Curve {
        Curve::new(self.p, self.a, self.b)
    }

    pub fn gen_pt(&self) -> Pt {
        Pt::A(self.g.0, self.g.1)
    }
}

pub fn all() -> Vec<Fixture> {
    vec![
        Fixture { id: "T101", slug: "toy101", toy: true, p: 101, a: 59, b: 6, r: 107, g: (78, 4), q_pub: Some((28, 28)), public_log: Some(37) },
        Fixture { id: "T211", slug: "toy211", toy: true, p: 211, a: 166, b: 158, r: 227, g: (155, 121), q_pub: Some((79, 79)), public_log: Some(73) },
        Fixture { id: "T1009", slug: "E/F_1009", toy: true, p: 1009, a: 1, b: 14, r: 1013, g: (0, 425), q_pub: Some((779, 357)), public_log: None },
        Fixture { id: "T16", slug: "icv1-fp16-t351-d433f24e", toy: false, p: 65353, a: 1, b: 16, r: 65003, g: (1, 15165), q_pub: None, public_log: None },
        Fixture { id: "T20", slug: "icv1-fp20-t157-e39da206", toy: false, p: 550813, a: 310059, b: 228047, r: 550657, g: (470175, 462863), q_pub: None, public_log: None },
        Fixture { id: "P24a", slug: "icv1-fp24-tm5099-a6f137c6", toy: false, p: 16777199, a: -3, b: 31, r: 16782299, g: (2, 5412647), q_pub: None, public_log: None },
    ]
}
