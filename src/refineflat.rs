// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// The C library `rand()` stream, held privately.
///
/// `refineflat.cpp:14` is the one place MUSCLE uses `<cstdlib>` `rand()`
/// instead of its own `RandInt32`, and it never calls `srand`, so it sees the
/// platform's stream for the default seed 1. Calling the real `rand()` would
/// share its process-wide state with a host program using this library (whose
/// own calls would change our alignments, and ours its numbers) and is a data
/// race on platforms where `rand()` is not thread-safe. These generators
/// return the same numbers as the platform's own `rand()`.
#[derive(Clone, Debug)]
pub enum CRand {
    /// macOS: Park-Miller "minimal standard" generator.
    Apple(u32),
    /// glibc `TYPE_3` additive feedback generator: last 31 words, position.
    Glibc(Box<[u32; 31]>, usize),
    /// musl 64-bit LCG.
    Musl(u64),
    /// Microsoft C runtime.
    Msvc(u32),
}

impl CRand {
    pub fn apple(seed: u32) -> Self {
        CRand::Apple(seed)
    }

    pub fn glibc(seed: u32) -> Self {
        let mut r = [0u32; 31];
        let mut word = seed.max(1) as i32;
        r[0] = word as u32;
        for slot in r.iter_mut().skip(1) {
            let hi = word / 127_773;
            let lo = word % 127_773;
            word = 16_807 * lo - 2_836 * hi;
            if word < 0 {
                word += 0x7fff_ffff;
            }
            *slot = word as u32;
        }
        let mut rng = CRand::Glibc(Box::new(r), 3);
        for _ in 0..310 {
            rng.next();
        }
        rng
    }

    pub fn musl(seed: u32) -> Self {
        CRand::Musl(u64::from(seed.wrapping_sub(1)))
    }

    pub fn msvc(seed: u32) -> Self {
        CRand::Msvc(seed)
    }

    /// The generator of the platform this was compiled for; the glibc one
    /// where the platform's own is not implemented here.
    pub fn platform(seed: u32) -> Self {
        if cfg!(target_vendor = "apple") {
            Self::apple(seed)
        } else if cfg!(windows) {
            Self::msvc(seed)
        } else if cfg!(target_env = "musl") {
            Self::musl(seed)
        } else {
            Self::glibc(seed)
        }
    }

    /// Next value, as `rand()` returns it.
    pub fn next(&mut self) -> uint {
        match self {
            CRand::Apple(state) => {
                let x = if *state == 0 { 123_459_876 } else { *state };
                // Schrage's method on a signed 64-bit long, as in Apple's libc.
                let x = i64::from(x);
                let mut x = 16_807 * (x % 127_773) - 2_836 * (x / 127_773);
                if x < 0 {
                    x += 0x7fff_ffff;
                }
                *state = x as u32;
                *state & 0x7fff_ffff
            }
            CRand::Glibc(r, pos) => {
                // r[i] = r[i-31] + r[i-3]
                let value = r[*pos].wrapping_add(r[(*pos + 28) % 31]);
                r[*pos] = value;
                *pos = (*pos + 1) % 31;
                value >> 1
            }
            CRand::Musl(state) => {
                *state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                (*state >> 33) as uint
            }
            CRand::Msvc(state) => {
                *state = state.wrapping_mul(214_013).wrapping_add(2_531_011);
                (*state >> 16) & 0x7fff
            }
        }
    }
}

static C_RAND: std::sync::Mutex<Option<CRand>> = std::sync::Mutex::new(None);

/// Next number of the private C `rand()` stream (see [`CRand`]).
pub fn libc_rand() -> uint {
    C_RAND
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .get_or_insert_with(|| CRand::platform(1))
        .next()
}

/// Reseeds the private `rand()` stream. C++ never calls `srand`, so a fresh
/// process starts from the default seed 1; library entry points call
/// `libc_srand(1)` so each run sees the same stream as a fresh C++ process.
pub fn libc_srand(seed: uint) {
    *C_RAND
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(CRand::platform(seed));
}

/// One MPCFlat refinement iteration: randomly bipartition seqs, project, and re-align the two MSAs.
#[track_caller]
pub fn mpc_flat_refine_iter<FRand, FAlignAlns>(
    mpc: &mut MPCFlat,
    mut rand_value: FRand,
    mut align_alns: FAlignAlns,
) where
    FRand: FnMut() -> uint,
    FAlignAlns: FnMut(&mut MPCFlat, &MultiSequence, &MultiSequence) -> MultiSequence,
{
    let mut seq_indexes1 = std::collections::BTreeSet::new();
    let mut seq_indexes2 = std::collections::BTreeSet::new();

    let seq_count = mpc_flat_get_seq_count(mpc);
    let msa = mpc.msa.as_ref().expect("MPCFlat::RefineIter, no MSA");
    assert_eq!(msa.seqs.len() as uint, seq_count);

    for seq_index in 0..seq_count {
        if rand_value() % 2 == 0 {
            seq_indexes1.insert(seq_index as i32);
        } else {
            seq_indexes2.insert(seq_index as i32);
        }
    }

    if seq_indexes1.is_empty() || seq_indexes2.is_empty() {
        return;
    }

    let msa1 = multi_sequence_project_l16(msa, &seq_indexes1);
    let msa2 = multi_sequence_project_l16(msa, &seq_indexes2);
    let msa12 = align_alns(mpc, &msa1, &msa2);
    mpc.msa = Some(msa12);
}
