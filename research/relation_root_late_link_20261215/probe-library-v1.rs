// Complete compiler-only fixture. This contains no production mathematics.
#[unsafe(no_mangle)]
#[inline(never)]
pub extern "C" fn late_link_identity(mut value: u64) -> u64 {
    for _ in 0..64 {
        value = value.wrapping_add(1);
    }
    value.wrapping_sub(64)
}

pub mod unused {
    #[unsafe(no_mangle)]
    #[inline(never)]
    pub extern "C" fn late_link_unreachable(value: u64) -> u64 {
        value.rotate_left(13).wrapping_mul(19)
    }
}
