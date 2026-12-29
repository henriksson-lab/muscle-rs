// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Backward HMM pass: `Bwd[s][i][j]` is the probability of starting in state `s`
/// and aligning the last `LX-i` letters of `X` to the last `LY-j` letters of `Y`.
#[track_caller]
pub fn calc_bwd_flat_l10(x: &[byte], lx: uint, y: &[byte], ly: uint, flat: &mut [f32]) {
    if f64::from(lx) * f64::from(ly) * 5.0 + 100.0 > f64::from(i32::MAX) {
        die(&format!(
            "HMM overflow, sequence lengths {lx}, {ly} (max ~21k)"
        ));
    }
    assert!(x.len() >= lx as usize);
    assert!(y.len() >= ly as usize);
    assert!(flat.len() >= get_fb_size(lx, ly) as usize);

    let start_score = *PAIR_HMM_START_SCORE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let trans_score = *PAIR_HMM_TRANS_SCORE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let ins_score = *PAIR_HMM_INS_SCORE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let match_score = PAIR_HMM_MATCH_SCORE
        .read()
        .unwrap_or_else(std::sync::PoisonError::into_inner);

    let t_sm = start_score[HMMSTATE_M as usize];
    let t_si = start_score[HMMSTATE_IX as usize];
    let t_sj = start_score[HMMSTATE_JX as usize];
    let t_mm = trans_score[HMMSTATE_M as usize][HMMSTATE_M as usize];
    let t_mi = trans_score[HMMSTATE_M as usize][HMMSTATE_IX as usize];
    let t_mj = trans_score[HMMSTATE_M as usize][HMMSTATE_JX as usize];
    let t_ii = trans_score[HMMSTATE_IX as usize][HMMSTATE_IX as usize];
    let t_im = trans_score[HMMSTATE_IX as usize][HMMSTATE_M as usize];
    let t_jj = trans_score[HMMSTATE_JX as usize][HMMSTATE_JX as usize];
    let t_jm = trans_score[HMMSTATE_JX as usize][HMMSTATE_M as usize];

    let i_lx = lx as isize;
    let i_ly = ly as isize;
    let ly1 = ly as isize + 1;
    let base_inc_i = HMMSTATE_COUNT as isize * ly1;
    let base_inc_j = HMMSTATE_COUNT as isize;

    let mut base = HMMSTATE_COUNT as usize * ly as usize;
    for _i in 0..i_lx {
        flat[base + HMMSTATE_IY as usize] = LOG_ZERO;
        flat[base + HMMSTATE_JY as usize] = LOG_ZERO;
        base = (base as isize + base_inc_i) as usize;
    }

    base = HMMSTATE_COUNT as usize * (lx as usize * (ly as usize + 1));
    for _j in 0..i_ly {
        flat[base + HMMSTATE_IX as usize] = LOG_ZERO;
        flat[base + HMMSTATE_JX as usize] = LOG_ZERO;
        base = (base as isize + base_inc_j) as usize;
    }

    for i in (0..=i_lx).rev() {
        let x_char = if i == i_lx { 0 } else { x[i as usize] };
        let emit_x = ins_score[x_char as usize];
        let match_row = &match_score[x_char as usize];
        // Below the last row only the last column; the rest is in `bwd_rows`.
        let j_min = if i == i_lx { 0 } else { i_ly };
        for j in (j_min..=i_ly).rev() {
            let base_i_j = base_inc_i * i + base_inc_j * j;
            let base_i1_j = base_i_j + base_inc_i;
            let base_i_j1 = base_i_j + base_inc_j;
            if i == i_lx && j == i_ly {
                let b = base_i_j as usize;
                flat[b + HMMSTATE_M as usize] = t_sm;
                flat[b + HMMSTATE_IX as usize] = t_si;
                flat[b + HMMSTATE_IY as usize] = t_si;
                flat[b + HMMSTATE_JX as usize] = t_sj;
                flat[b + HMMSTATE_JY as usize] = t_sj;
                continue;
            }

            let y_char = if j == i_ly { 0 } else { y[j as usize] };
            let emit_y = ins_score[y_char as usize];
            let emit_xy = match_row[y_char as usize];
            let b = base_i_j as usize;

            if i < i_lx {
                assert_eq!(j, i_ly);
                if i > 0 {
                    let next_ix = flat[base_i1_j as usize + HMMSTATE_IX as usize] + emit_x;
                    let next_jx = flat[base_i1_j as usize + HMMSTATE_JX as usize] + emit_x;
                    flat[b + HMMSTATE_M as usize] = log_add_hack(t_mi + next_ix, t_mj + next_jx);
                    flat[b + HMMSTATE_IX as usize] = t_ii + next_ix;
                    flat[b + HMMSTATE_JX as usize] = t_jj + next_jx;
                } else {
                    flat[b + HMMSTATE_M as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_IX as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_JX as usize] = LOG_ZERO;
                }
            }

            if j < i_ly {
                assert_eq!(i, i_lx);
                let next_iy = flat[base_i_j1 as usize + HMMSTATE_IY as usize] + emit_y;
                let next_jy = flat[base_i_j1 as usize + HMMSTATE_JY as usize] + emit_y;
                if j > 0 {
                    flat[b + HMMSTATE_M as usize] = log_add_hack(t_mi + next_iy, t_mj + next_jy);
                    flat[b + HMMSTATE_IY as usize] = t_ii + next_iy;
                    flat[b + HMMSTATE_JY as usize] = t_jj + next_jy;
                } else {
                    flat[b + HMMSTATE_M as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_IY as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_JY as usize] = LOG_ZERO;
                }
            }
        }
    }

    let trans = pairhmm_simd::Trans {
        mm: t_mm,
        mi: t_mi,
        mj: t_mj,
        ii: t_ii,
        im: t_im,
        jj: t_jj,
        jm: t_jm,
    };
    pairhmm_simd::bwd_rows(
        fearless_simd::Level::new(),
        trans,
        &ins_score,
        &match_score,
        &x[..lx as usize],
        &y[..ly as usize],
        &mut flat[..HMMSTATE_COUNT as usize * (lx as usize + 1) * ly1 as usize],
    );
}
