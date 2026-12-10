pub mod a { #[inline(never)] pub fn run(x: u64) -> u64 { x.wrapping_mul(3) } }
pub mod b { #[inline(never)] pub fn run(x: u64) -> u64 { x ^ 19 } }
pub mod c { #[inline(never)] pub fn run(x: u64) -> u64 { x.rotate_left(5) } }
#[inline(never)]
pub fn evaluate(x: u64) -> u64 { a::run(x).wrapping_add(b::run(x)).wrapping_sub(c::run(x)) }
pub fn generic<T: Into<u64>>(x: T) -> u64 { evaluate(x.into()) }

thread_local! { static STATE: std::cell::Cell<u64> = const { std::cell::Cell::new(9) }; }
pub fn tls() -> u64 { STATE.with(|s| { let x = s.get(); s.set(x + 1); x }) }
#[inline(never)]
pub fn invoke(f: fn()) { f(); }
