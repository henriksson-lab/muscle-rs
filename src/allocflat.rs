// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

#[inline(always)]
fn zeroed_vec<T: Default + Clone>(len: usize) -> Vec<T> {
    vec![T::default(); len]
}

/// Element count for the forward/backward matrix: `(LX+1)*(LY+1)*HMMSTATE_COUNT`.
#[track_caller]
pub fn get_fb_size(lx: uint, ly: uint) -> uint64 {
    (uint64::from(lx) + 1) * (uint64::from(ly) + 1) * HMMSTATE_COUNT
}

/// Dies unless `size64` fits in 32 bits, which the flat matrices are indexed
/// with.
#[track_caller]
fn check_size(size64: uint64, lx: uint, ly: uint) -> uint64 {
    if size64 > uint64::from(uint::MAX) {
        die(&format!(
            "Sequences or profiles too long ({lx} x {ly} columns)"
        ));
    }
    size64
}

/// Element count for a posterior matrix: `LX*LY`.
#[track_caller]
pub fn get_post_size(lx: uint, ly: uint) -> uint64 {
    check_size(uint64::from(lx) * uint64::from(ly), lx, ly)
}

/// Element count for the rolling DP rows: `2*(LY+1)`.
#[track_caller]
pub fn get_dp_rows_size(lx: uint, ly: uint) -> uint64 {
    check_size(2 * (uint64::from(ly) + 1), lx, ly)
}

/// Element count for the traceback matrix: `(LX+1)*(LY+1)`.
#[track_caller]
pub fn get_tb_size(lx: uint, ly: uint) -> uint64 {
    check_size((uint64::from(lx) + 1) * (uint64::from(ly) + 1), lx, ly)
}

/// Allocates a zeroed forward/backward matrix; dies if `LX*LY` would overflow HMM buffers.
#[track_caller]
pub fn alloc_fb(lx: uint, ly: uint) -> Vec<f32> {
    if f64::from(lx) * f64::from(ly) * 5.0 + 100.0 > f64::from(i32::MAX) {
        die(&format!("Sequences length {lx}, {ly} overflow HMM buffers"));
    }
    zeroed_vec(get_fb_size(lx, ly) as usize)
}

/// Allocates a posterior matrix of size `LX*LY`.
#[track_caller]
pub fn alloc_post(lx: uint, ly: uint) -> Vec<f32> {
    zeroed_vec(get_post_size(lx, ly) as usize)
}

/// Allocates the two rolling DP rows used by the Viterbi traceback.
#[track_caller]
pub fn alloc_dp_rows(lx: uint, ly: uint) -> Vec<f32> {
    zeroed_vec(get_dp_rows_size(lx, ly) as usize)
}

/// Allocates the traceback matrix used by the pair-HMM Viterbi.
#[track_caller]
pub fn alloc_tb(lx: uint, ly: uint) -> Vec<i8> {
    zeroed_vec(get_tb_size(lx, ly) as usize)
}
