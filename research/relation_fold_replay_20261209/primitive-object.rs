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
