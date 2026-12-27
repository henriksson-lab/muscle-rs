// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Backward HMM pass over Mega profiles: same recurrence as `calc_bwd_flat_l10`
/// but with emission scores looked up from the profile rather than raw bytes.
#[track_caller]
pub fn mega_calc_bwd_flat_mega(profile_x: &[Vec<byte>], profile_y: &[Vec<byte>], flat: &mut [f32]) {
    let lx = profile_x.len() as uint;
    let ly = profile_y.len() as uint;
    if f64::from(lx) * f64::from(ly) * 5.0 + 100.0 > f64::from(i32::MAX) {
        die(&format!(
            "HMM overflow, sequence lengths {lx}, {ly} (max ~21k)"
        ));
    }
    assert!(flat.len() >= get_fb_size(lx, ly) as usize);

    let start_score = *PAIR_HMM_START_SCORE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let trans_score = *PAIR_HMM_TRANS_SCORE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    // Set where C++ LOG_ADD aborts in LOGEXP1 (NaN scores from a bad Mega
    // file, U170); checked once after the pass.
    let mut bad = false;
    // Zero transitions give -inf scores; LOG_ADD(-inf, -inf) is -inf then (D60).
    let allow_ninf = start_score
        .iter()
        .chain(trans_score.iter().flatten())
        .any(|&t| t == f32::NEG_INFINITY);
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
    let scoring = mega_get_scoring_snapshot();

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

    let mut base_i_j = HMMSTATE_COUNT as isize * (lx as isize * ly1 + ly as isize);
    let mut base_i1_j = base_i_j + base_inc_i;
    let mut base_i_j1 = base_i_j + base_inc_j;
    let mut base_i1_j1 = base_i_j + base_inc_i + base_inc_j;

    for i in (0..=i_lx).rev() {
        let emit_x = if i == i_lx {
            0.0
        } else {
            mega_scoring_get_ins_score(&scoring, profile_x, i as uint)
        };
        for j in (0..=i_ly).rev() {
            if i == i_lx && j == i_ly {
                let b = base_i_j as usize;
                flat[b + HMMSTATE_M as usize] = t_sm;
                flat[b + HMMSTATE_IX as usize] = t_si;
                flat[b + HMMSTATE_IY as usize] = t_si;
                flat[b + HMMSTATE_JX as usize] = t_sj;
                flat[b + HMMSTATE_JY as usize] = t_sj;
                base_i_j -= base_inc_j;
                base_i1_j -= base_inc_j;
                base_i_j1 -= base_inc_j;
                base_i1_j1 -= base_inc_j;
                continue;
            }

            let emit_y = if j == i_ly {
                0.0
            } else {
                mega_scoring_get_ins_score(&scoring, profile_y, j as uint)
            };
            let emit_xy = if i == i_lx || j == i_ly {
                0.0
            } else {
                mega_scoring_get_match_score(&scoring, profile_x, i as uint, profile_y, j as uint)
            };
            let b = base_i_j as usize;

            if i < i_lx && j < i_ly {
                let next_m = flat[base_i1_j1 as usize + HMMSTATE_M as usize] + emit_xy;
                let next_ix = flat[base_i1_j as usize + HMMSTATE_IX as usize] + emit_x;
                let next_jx = flat[base_i1_j as usize + HMMSTATE_JX as usize] + emit_x;
                let next_iy = flat[base_i_j1 as usize + HMMSTATE_IY as usize] + emit_y;
                let next_jy = flat[base_i_j1 as usize + HMMSTATE_JY as usize] + emit_y;

                if i > 0 && j > 0 {
                    // Right-associative LOG_ADD grouping (scoretype.h:138).
                    let m_m = t_mm + next_m;
                    let m_ix = t_mi + next_ix;
                    let m_jx = t_mj + next_jx;
                    let m_iy = t_mi + next_iy;
                    let m_jy = t_mj + next_jy;
                    flat[b + HMMSTATE_M as usize] = log_add_hack_chk(
                        m_m,
                        log_add_hack_chk(
                            m_ix,
                            log_add_hack_chk(
                                m_jx,
                                log_add_hack_chk(m_iy, m_jy, allow_ninf, &mut bad),
                                allow_ninf,
                                &mut bad,
                            ),
                            allow_ninf,
                            &mut bad,
                        ),
                        allow_ninf,
                        &mut bad,
                    );
                } else {
                    flat[b + HMMSTATE_M as usize] = LOG_ZERO;
                }

                if i > 0 {
                    flat[b + HMMSTATE_IX as usize] =
                        log_add_hack_chk(t_ii + next_ix, t_im + next_m, allow_ninf, &mut bad);
                    flat[b + HMMSTATE_JX as usize] =
                        log_add_hack_chk(t_jj + next_jx, t_jm + next_m, allow_ninf, &mut bad);
                } else {
                    flat[b + HMMSTATE_IX as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_JX as usize] = LOG_ZERO;
                }

                if j > 0 {
                    flat[b + HMMSTATE_IY as usize] =
                        log_add_hack_chk(t_ii + next_iy, t_im + next_m, allow_ninf, &mut bad);
                    flat[b + HMMSTATE_JY as usize] =
                        log_add_hack_chk(t_jj + next_jy, t_jm + next_m, allow_ninf, &mut bad);
                } else {
                    flat[b + HMMSTATE_IY as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_JY as usize] = LOG_ZERO;
                }

                base_i_j -= base_inc_j;
                base_i1_j -= base_inc_j;
                base_i_j1 -= base_inc_j;
                base_i1_j1 -= base_inc_j;
                continue;
            }

            if i < i_lx {
                assert_eq!(j, i_ly);
                if i > 0 {
                    let next_ix = flat[base_i1_j as usize + HMMSTATE_IX as usize] + emit_x;
                    let next_jx = flat[base_i1_j as usize + HMMSTATE_JX as usize] + emit_x;
                    flat[b + HMMSTATE_M as usize] =
                        log_add_hack_chk(t_mi + next_ix, t_mj + next_jx, allow_ninf, &mut bad);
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
                    flat[b + HMMSTATE_M as usize] =
                        log_add_hack_chk(t_mi + next_iy, t_mj + next_jy, allow_ninf, &mut bad);
                    flat[b + HMMSTATE_IY as usize] = t_ii + next_iy;
                    flat[b + HMMSTATE_JY as usize] = t_jj + next_jy;
                } else {
                    flat[b + HMMSTATE_M as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_IY as usize] = LOG_ZERO;
                    flat[b + HMMSTATE_JY as usize] = LOG_ZERO;
                }
            }

            base_i_j -= base_inc_j;
            base_i1_j -= base_inc_j;
            base_i_j1 -= base_inc_j;
            base_i1_j1 -= base_inc_j;
        }
    }
    if bad {
        mega_die_pair_hmm_nan();
    }
}
