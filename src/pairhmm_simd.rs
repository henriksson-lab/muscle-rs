//! SIMD inner loops of the pair-HMM forward and backward passes, used by
//! `calc_fwd_flat_l12` and `calc_bwd_flat_l10`.
//!
//! The instruction set is chosen at run time (`fearless_simd`), so one binary
//! runs on every CPU of its architecture. The module is private: callers do
//! not see that SIMD is used, and the results are bit-identical at every level,
//! because each cell takes the same float operations in the same order.
//!
//! In a row, M, IX and JX depend only on the neighbouring row and are computed
//! for several columns at once. IY and JY depend on the previous column and are
//! computed one by one.

use crate::testlog::log_add_hack;
use crate::*;
use fearless_simd::{Level, dispatch, prelude::*};

const STATES: usize = HMMSTATE_COUNT as usize;
/// Lanes of the widest vector; rows are padded to a multiple of it.
const MAX_LANES: usize = 16;

/// Transition scores, named as in upstream's `fwdflat3.cpp`.
#[derive(Clone, Copy)]
pub(crate) struct Trans {
    pub mm: f32,
    pub mi: f32,
    pub mj: f32,
    pub ii: f32,
    pub im: f32,
    pub jj: f32,
    pub jm: f32,
}

/// One row of the matrix, one array per state, columns 0..=LY and padding.
struct Row {
    m: Vec<f32>,
    ix: Vec<f32>,
    jx: Vec<f32>,
    iy: Vec<f32>,
    jy: Vec<f32>,
}

impl Row {
    fn new(padded: usize) -> Self {
        let v = || vec![LOG_ZERO; padded + 1];
        Row {
            m: v(),
            ix: v(),
            jx: v(),
            iy: v(),
            jy: v(),
        }
    }

    #[inline(always)]
    fn load(&mut self, flat_row: &[f32]) {
        for (j, cell) in flat_row.chunks_exact(STATES).enumerate() {
            self.set(j, cell);
        }
    }

    #[inline(always)]
    fn set(&mut self, j: usize, cell: &[f32]) {
        self.m[j] = cell[HMMSTATE_M as usize];
        self.ix[j] = cell[HMMSTATE_IX as usize];
        self.jx[j] = cell[HMMSTATE_JX as usize];
        self.iy[j] = cell[HMMSTATE_IY as usize];
        self.jy[j] = cell[HMMSTATE_JY as usize];
    }

    #[inline(always)]
    fn store(&self, flat_row: &mut [f32]) {
        let n = flat_row.len() / STATES;
        let (m, ix, jx) = (&self.m[..n], &self.ix[..n], &self.jx[..n]);
        let (iy, jy) = (&self.iy[..n], &self.jy[..n]);
        for (j, cell) in flat_row.chunks_exact_mut(STATES).enumerate() {
            cell[HMMSTATE_M as usize] = m[j];
            cell[HMMSTATE_IX as usize] = ix[j];
            cell[HMMSTATE_JX as usize] = jx[j];
            cell[HMMSTATE_IY as usize] = iy[j];
            cell[HMMSTATE_JY as usize] = jy[j];
        }
    }
}

/// Emission scores of the letters of Y: `ins`, and for each letter of X that
/// occurs a row of match scores.
struct Emit {
    ins: Vec<f32>,
    row_of_letter: [usize; 256],
    match_rows: Vec<f32>,
    padded: usize,
}

impl Emit {
    fn new(
        x: &[byte],
        y: &[byte],
        ins_score: &[f32; 256],
        match_score: &[[f32; 256]; 256],
        padded: usize,
    ) -> Self {
        let mut ins = vec![0.0; padded];
        for (e, &c) in ins.iter_mut().zip(y) {
            *e = ins_score[c as usize];
        }
        let mut row_of_letter = [usize::MAX; 256];
        let mut match_rows = Vec::new();
        for &c in x {
            if row_of_letter[c as usize] == usize::MAX {
                row_of_letter[c as usize] = match_rows.len();
                let scores = &match_score[c as usize];
                match_rows.extend(y.iter().map(|&d| scores[d as usize]));
                match_rows.resize(row_of_letter[c as usize] + padded, 0.0);
            }
        }
        Emit {
            ins,
            row_of_letter,
            match_rows,
            padded,
        }
    }

    #[inline(always)]
    fn match_row(&self, x_char: byte) -> &[f32] {
        &self.match_rows[self.row_of_letter[x_char as usize]..][..self.padded]
    }
}

/// `testlog::log_add_hack` for each lane.
#[inline(always)]
fn log_add<S: Simd>(simd: S, x: S::f32s, y: S::f32s) -> S::f32s {
    let v = |c: f32| S::f32s::splat(simd, c);
    let lt = x.simd_lt(y);
    let hi = lt.select(y, x);
    let lo = lt.select(x, y);
    let d = hi - lo;
    // The four polynomials of `hack`.
    let (r1, r2, r3) = (d.simd_le(v(1.0)), d.simd_le(v(2.5)), d.simd_le(v(4.5)));
    let pick =
        |a: f32, b: f32, c: f32, e: f32| r1.select(v(a), r2.select(v(b), r3.select(v(c), v(e))));
    let c3 = pick(
        -0.009350833524763,
        -0.014532321752540,
        -0.004605031767994,
        -0.000458661602210,
    );
    let c2 = pick(
        0.130659527668286,
        0.139942324101744,
        0.063427417320019,
        0.009695946122598,
    );
    let c1 = pick(
        0.498799810682272,
        0.495635523139337,
        0.695956496475118,
        0.930734667215156,
    );
    let c0 = pick(
        0.693203116424741,
        0.692140569840976,
        0.514272634594009,
        0.168037164329057,
    );
    let sum = ((c3 * d + c2) * d + c1) * d + c0 + lo;
    // `hi` if `lo` is zero (as a probability), or too small, or for NaN.
    let small = d.simd_lt(v(LOG_UNDERFLOW_THRESHOLD));
    let r = small.select(sum, hi);
    lo.simd_eq(v(LOG_ZERO)).select(hi, r)
}

/// Rows 1..=LX of the forward matrix, columns 1..=LY. Row 0 and column 0 of
/// `flat` are set. `start_m` is the score of starting in M.
pub(crate) fn fwd_rows(
    level: Level,
    t: Trans,
    start_m: f32,
    ins_score: &[f32; 256],
    match_score: &[[f32; 256]; 256],
    x: &[byte],
    y: &[byte],
    flat: &mut [f32],
) {
    let padded = y.len().next_multiple_of(MAX_LANES);
    let emit = Emit::new(x, y, ins_score, match_score, padded);
    dispatch!(level, simd => fwd_rows_simd(simd, t, start_m, ins_score, &emit, x, y.len(), flat));
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn fwd_rows_simd<S: Simd>(
    simd: S,
    t: Trans,
    start_m: f32,
    ins_score: &[f32; 256],
    emit: &Emit,
    x: &[byte],
    ly: usize,
    flat: &mut [f32],
) {
    let n = S::f32s::LEN;
    let v = |c: f32| S::f32s::splat(simd, c);
    let row_len = STATES * (ly + 1);
    let mut prev = Row::new(emit.padded);
    let mut cur = Row::new(emit.padded);
    let mut flat_rows = flat.chunks_exact_mut(row_len);
    prev.load(flat_rows.next().unwrap());
    for (i, (&x_char, flat_row)) in x.iter().zip(flat_rows).enumerate() {
        cur.set(0, &flat_row[..STATES]);
        let emit_x = ins_score[x_char as usize];
        let match_row = emit.match_row(x_char);
        for k in (0..emit.padded).step_by(n) {
            // Columns k+1..k+1+n; `diag` is column k.., `up` column k+1.. .
            let get = |a: &[f32], at: usize| S::f32s::from_slice(simd, &a[at..at + n]);
            let diag = |a: &[f32]| get(a, k);
            let up = |a: &[f32]| get(a, k + 1);
            let m_m = diag(&prev.m) + v(t.mm);
            let ix_m = diag(&prev.ix) + v(t.im);
            let jx_m = diag(&prev.jx) + v(t.jm);
            let iy_m = diag(&prev.iy) + v(t.im);
            let jy_m = diag(&prev.jy) + v(t.jm);
            let sum = log_add(simd, iy_m, jy_m);
            let sum = log_add(simd, jx_m, sum);
            let sum = log_add(simd, ix_m, sum);
            let sum = log_add(simd, m_m, sum);
            let m = sum + get(match_row, k);
            m.store_slice(&mut cur.m[k + 1..k + 1 + n]);

            let m_up = up(&prev.m);
            let ix = log_add(simd, up(&prev.ix) + v(t.ii), m_up + v(t.mi)) + v(emit_x);
            ix.store_slice(&mut cur.ix[k + 1..k + 1 + n]);
            let jx = log_add(simd, up(&prev.jx) + v(t.jj), m_up + v(t.mj)) + v(emit_x);
            jx.store_slice(&mut cur.jx[k + 1..k + 1 + n]);
        }
        if i == 0 {
            cur.m[1] = start_m + match_row[0];
        }
        let (mut iy, mut jy) = (cur.iy[0], cur.jy[0]);
        let cols = cur.m[..ly].iter().zip(&emit.ins[..ly]);
        let out = cur.iy[1..=ly].iter_mut().zip(&mut cur.jy[1..=ly]);
        for ((&m_left, &emit_y), (iy_out, jy_out)) in cols.zip(out) {
            iy = log_add_hack(iy + t.ii, m_left + t.mi) + emit_y;
            jy = log_add_hack(jy + t.jj, m_left + t.mj) + emit_y;
            *iy_out = iy;
            *jy_out = jy;
        }
        cur.store(flat_row);
        std::mem::swap(&mut prev, &mut cur);
    }
}

/// Rows LX-1..=0 of the backward matrix, columns 0..LY. Row LX and column LY
/// of `flat` are set.
pub(crate) fn bwd_rows(
    level: Level,
    t: Trans,
    ins_score: &[f32; 256],
    match_score: &[[f32; 256]; 256],
    x: &[byte],
    y: &[byte],
    flat: &mut [f32],
) {
    let padded = y.len().next_multiple_of(MAX_LANES);
    let emit = Emit::new(x, y, ins_score, match_score, padded);
    dispatch!(level, simd => bwd_rows_simd(simd, t, ins_score, &emit, x, y.len(), flat));
}

#[inline(always)]
fn bwd_rows_simd<S: Simd>(
    simd: S,
    t: Trans,
    ins_score: &[f32; 256],
    emit: &Emit,
    x: &[byte],
    ly: usize,
    flat: &mut [f32],
) {
    let n = S::f32s::LEN;
    let v = |c: f32| S::f32s::splat(simd, c);
    let row_len = STATES * (ly + 1);
    let mut next = Row::new(emit.padded);
    let mut cur = Row::new(emit.padded);
    next.load(&flat[x.len() * row_len..][..row_len]);
    let flat_rows = flat.chunks_exact_mut(row_len).take(x.len());
    for (i, (&x_char, flat_row)) in x.iter().zip(flat_rows).enumerate().rev() {
        let emit_x = ins_score[x_char as usize];
        let match_row = emit.match_row(x_char);
        let get = |a: &[f32], at: usize| S::f32s::from_slice(simd, &a[at..at + n]);
        // IX and JX, which are zero (as a probability) in row 0.
        for k in (0..emit.padded).step_by(n) {
            if i == 0 {
                break;
            }
            let next_m = get(&next.m, k + 1) + get(match_row, k);
            let next_ix = get(&next.ix, k) + v(emit_x);
            let next_jx = get(&next.jx, k) + v(emit_x);
            let ix = log_add(simd, v(t.ii) + next_ix, v(t.im) + next_m);
            ix.store_slice(&mut cur.ix[k..k + n]);
            let jx = log_add(simd, v(t.jj) + next_jx, v(t.jm) + next_m);
            jx.store_slice(&mut cur.jx[k..k + n]);
        }
        if i == 0 {
            cur.m.fill(LOG_ZERO);
            cur.ix.fill(LOG_ZERO);
            cur.jx.fill(LOG_ZERO);
        }
        cur.set(ly, &flat_row[STATES * ly..]);
        let border_m = cur.m[ly];

        let (mut iy, mut jy) = (cur.iy[ly], cur.jy[ly]);
        for j in (1..ly).rev() {
            let next_m = next.m[j + 1] + match_row[j];
            let emit_y = emit.ins[j];
            iy = log_add_hack(t.ii + (iy + emit_y), t.im + next_m);
            jy = log_add_hack(t.jj + (jy + emit_y), t.jm + next_m);
            cur.iy[j] = iy;
            cur.jy[j] = jy;
        }
        cur.iy[0] = LOG_ZERO;
        cur.jy[0] = LOG_ZERO;

        for k in (0..emit.padded).step_by(n) {
            if i == 0 {
                break;
            }
            let emit_y = get(&emit.ins, k);
            let m_m = v(t.mm) + (get(&next.m, k + 1) + get(match_row, k));
            let m_ix = v(t.mi) + (get(&next.ix, k) + v(emit_x));
            let m_jx = v(t.mj) + (get(&next.jx, k) + v(emit_x));
            let m_iy = v(t.mi) + (get(&cur.iy, k + 1) + emit_y);
            let m_jy = v(t.mj) + (get(&cur.jy, k + 1) + emit_y);
            let sum = log_add(simd, m_iy, m_jy);
            let sum = log_add(simd, m_jx, sum);
            let sum = log_add(simd, m_ix, sum);
            let sum = log_add(simd, m_m, sum);
            sum.store_slice(&mut cur.m[k..k + n]);
        }
        cur.m[0] = LOG_ZERO;
        cur.m[ly] = border_m;
        cur.store(flat_row);
        std::mem::swap(&mut next, &mut cur);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn levels() -> Vec<Level> {
        let best = Level::new();
        #[allow(unused_mut)]
        let mut levels = vec![best, Level::fallback()];
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            levels.extend(best.as_sse2().map(Level::Sse2));
            levels.extend(best.as_sse4_2().map(Level::Sse4_2));
            levels.extend(best.as_avx2().map(Level::Avx2));
            levels.extend(best.as_avx512().map(Level::Avx512));
        }
        levels
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u32 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 33) as u32
        }
        fn score(&mut self) -> f32 {
            (self.next() % 90_000) as f32 / -10_000.0
        }
    }

    const M: usize = HMMSTATE_M as usize;
    const IX: usize = HMMSTATE_IX as usize;
    const JX: usize = HMMSTATE_JX as usize;
    const IY: usize = HMMSTATE_IY as usize;
    const JY: usize = HMMSTATE_JY as usize;

    fn add5(v: [f32; 5]) -> f32 {
        let tail = log_add_hack(v[2], log_add_hack(v[3], v[4]));
        log_add_hack(v[0], log_add_hack(v[1], tail))
    }

    /// The recurrences of upstream's `fwdflat3.cpp`, cell by cell.
    fn fwd_ref(
        t: Trans,
        start_m: f32,
        ins: &[f32; 256],
        mx: &[[f32; 256]; 256],
        x: &[u8],
        y: &[u8],
        f: &mut [f32],
    ) {
        let w = STATES * (y.len() + 1);
        for i in 1..=x.len() {
            for j in 1..=y.len() {
                let (b, up, left) = (
                    i * w + j * STATES,
                    (i - 1) * w + j * STATES,
                    i * w + (j - 1) * STATES,
                );
                let diag = up - STATES;
                let (ex, ey) = (ins[x[i - 1] as usize], ins[y[j - 1] as usize]);
                let sum = add5([
                    f[diag + M] + t.mm,
                    f[diag + IX] + t.im,
                    f[diag + JX] + t.jm,
                    f[diag + IY] + t.im,
                    f[diag + JY] + t.jm,
                ]);
                let from = if i == 1 && j == 1 { start_m } else { sum };
                f[b + M] = from + mx[x[i - 1] as usize][y[j - 1] as usize];
                f[b + IX] = log_add_hack(f[up + IX] + t.ii, f[up + M] + t.mi) + ex;
                f[b + JX] = log_add_hack(f[up + JX] + t.jj, f[up + M] + t.mj) + ex;
                f[b + IY] = log_add_hack(f[left + IY] + t.ii, f[left + M] + t.mi) + ey;
                f[b + JY] = log_add_hack(f[left + JY] + t.jj, f[left + M] + t.mj) + ey;
            }
        }
    }

    /// The recurrences of upstream's `bwdflat3.cpp`, cell by cell.
    fn bwd_ref(
        t: Trans,
        ins: &[f32; 256],
        mx: &[[f32; 256]; 256],
        x: &[u8],
        y: &[u8],
        f: &mut [f32],
    ) {
        let w = STATES * (y.len() + 1);
        for i in (0..x.len()).rev() {
            for j in (0..y.len()).rev() {
                let (b, down, right) = (
                    i * w + j * STATES,
                    (i + 1) * w + j * STATES,
                    i * w + (j + 1) * STATES,
                );
                let (ex, ey) = (ins[x[i] as usize], ins[y[j] as usize]);
                let m = f[down + STATES + M] + mx[x[i] as usize][y[j] as usize];
                let (ix, jx) = (f[down + IX] + ex, f[down + JX] + ex);
                let (iy, jy) = (f[right + IY] + ey, f[right + JY] + ey);
                f[b..b + STATES].fill(LOG_ZERO);
                if i > 0 && j > 0 {
                    f[b + M] = add5([t.mm + m, t.mi + ix, t.mj + jx, t.mi + iy, t.mj + jy]);
                }
                if i > 0 {
                    f[b + IX] = log_add_hack(t.ii + ix, t.im + m);
                    f[b + JX] = log_add_hack(t.jj + jx, t.jm + m);
                }
                if j > 0 {
                    f[b + IY] = log_add_hack(t.ii + iy, t.im + m);
                    f[b + JY] = log_add_hack(t.jj + jy, t.jm + m);
                }
            }
        }
    }

    #[test]
    fn every_level_equals_the_scalar_recurrence() {
        let mut rng = Rng(1);
        for case in 0..400 {
            let max = if case % 10 == 0 { 120 } else { 36 };
            let (lx, ly) = (1 + rng.next() as usize % max, 1 + rng.next() as usize % max);
            let seq = |n: usize, rng: &mut Rng| {
                (0..n)
                    .map(|_| b"ACDEFGHIKLMNPQRSTVWYX"[rng.next() as usize % 21])
                    .collect::<Vec<u8>>()
            };
            let (x, y) = (seq(lx, &mut rng), seq(ly, &mut rng));
            let mut s = [0.0; 8];
            s.fill_with(|| rng.score());
            // Transitions with probability zero.
            if case % 7 == 0 {
                s[case % 8] = f32::NEG_INFINITY;
                s[case % 5] = f32::NEG_INFINITY;
            }
            let t = Trans {
                mm: s[0],
                mi: s[1],
                mj: s[2],
                ii: s[3],
                im: s[4],
                jj: s[5],
                jm: s[6],
            };
            let mut ins = [0.0; 256];
            ins.fill_with(|| rng.score());
            let mut mx = Box::new([[0.0; 256]; 256]);
            mx.iter_mut().flatten().for_each(|v| *v = rng.score());
            // Any borders: scores, zero (as a probability) and close to it.
            let start: Vec<f32> = (0..STATES * (lx + 1) * (ly + 1))
                .map(|_| match rng.next() % 4 {
                    0 => LOG_ZERO,
                    1 => LOG_ZERO + 3e13,
                    _ => 5.0 * rng.score(),
                })
                .collect();
            let bits = |f: &[f32]| f.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            let (mut fwd, mut bwd) = (start.clone(), start.clone());
            fwd_ref(t, s[7], &ins, &mx, &x, &y, &mut fwd);
            bwd_ref(t, &ins, &mx, &x, &y, &mut bwd);
            for level in levels() {
                let mut f = start.clone();
                fwd_rows(level, t, s[7], &ins, &mx, &x, &y, &mut f);
                assert!(
                    bits(&f) == bits(&fwd),
                    "fwd {level:?} case {case} {lx}x{ly}"
                );
                let mut b = start.clone();
                bwd_rows(level, t, &ins, &mx, &x, &y, &mut b);
                assert!(
                    bits(&b) == bits(&bwd),
                    "bwd {level:?} case {case} {lx}x{ly}"
                );
            }
        }
        eprintln!("levels: {:?}", levels());
    }
}
