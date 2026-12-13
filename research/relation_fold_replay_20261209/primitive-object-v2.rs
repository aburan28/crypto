#[path = "candidate/src/fixed_prime.rs"]
mod fixed_prime;
#[no_mangle]
pub extern "C" fn fold_m31(hi: u64, lo: u64) -> u64 {
    fixed_prime::reduce::<2147483647>((u128::from(hi) << 64) | u128::from(lo))
}
#[no_mangle]
pub extern "C" fn fold_p53(hi: u64, lo: u64) -> u64 {
    fixed_prime::reduce::<9007199254740881>((u128::from(hi) << 64) | u128::from(lo))
}
#[no_mangle]
pub extern "C" fn reference_m31(hi: u64, lo: u64) -> u64 {
    (((u128::from(hi) << 64) | u128::from(lo)) % 2147483647u128) as u64
}
#[no_mangle]
pub extern "C" fn reference_p53(hi: u64, lo: u64) -> u64 {
    (((u128::from(hi) << 64) | u128::from(lo)) % 9007199254740881u128) as u64
}

#[no_mangle]
pub extern "C" fn reference_dynamic(hi: u64, lo: u64, p: u64) -> u64 {
    (((u128::from(hi) << 64) | u128::from(lo)) % u128::from(p)) as u64
}
#[no_mangle]
pub extern "C" fn dispatch_dynamic(hi: u64, lo: u64, p: u64) -> u64 {
    let x = (u128::from(hi) << 64) | u128::from(lo);
    match p {
        2147483647 => fixed_prime::reduce::<2147483647>(x),
        9007199254740881 => fixed_prime::reduce::<9007199254740881>(x),
        _ => (x % u128::from(p)) as u64,
    }
}
