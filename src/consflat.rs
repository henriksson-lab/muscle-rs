// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// One consistency-transformation pass: run `cons_pair` on every pair, then swap in the updated posteriors.
#[track_caller]
pub fn mpc_flat_cons_iter<FConsPair>(mpc: &mut MPCFlat, _iter: uint, mut cons_pair: FConsPair)
where
    FConsPair: FnMut(&mut MPCFlat, uint),
{
    let pair_count = mpc.pairs.len() as uint;
    assert!(pair_count > 0);
    for pair_index in 0..pair_count {
        let _ = progress_step(
            pair_index,
            pair_count,
            &format!("Consistency ({}/{})", _iter + 1, mpc.consistency_iter_count),
        );
        cons_pair(mpc, pair_index);
    }
    std::mem::swap(&mut mpc.sparse_posts1, &mut mpc.sparse_posts2);
}

/// C++-style parallel consistency pass for the standard `mpc_flat_cons_pair`
/// implementation.
///
/// Mirrors the OpenMP static schedule: each worker owns a contiguous range of
/// pair indexes, reads only the shared current-posterior/input state and
/// writes its own disjoint chunk of `sparse_posts2`. As in C++
/// (consflat.cpp Lock/Unlock), the progress counter and progress_step call
/// are serialized under one lock.
#[track_caller]
pub fn mpc_flat_cons_iter_parallel_pairs(mpc: &mut MPCFlat, _iter: uint) {
    let pair_count = mpc.pairs.len() as uint;
    assert!(pair_count > 0);
    let thread_count = get_requested_thread_count().min(pair_count).max(1);

    if thread_count == 1 || pair_count == 1 {
        let progress_msg = format!("Consistency ({}/{})", _iter + 1, mpc.consistency_iter_count);
        for pair_index in 0..pair_count {
            let _ = progress_step(pair_index, pair_count, &progress_msg);
            mpc_flat_cons_pair(mpc, pair_index);
        }
    } else {
        let progress_counter = std::sync::Mutex::new(0u32);
        let progress_msg = format!("Consistency ({}/{})", _iter + 1, mpc.consistency_iter_count);
        let mut posts2 = std::mem::take(&mut mpc.sparse_posts2);
        if posts2.len() < pair_count as usize {
            posts2.resize(pair_count as usize, None);
        }
        let mpc_ref: &MPCFlat = mpc;
        // Workers report panics like the calling thread (library API).
        let panics_quiet = crate::api::panics_quiet();
        std::thread::scope(|scope| {
            let progress_counter = &progress_counter;
            let progress_msg = &progress_msg;
            let mut rest: &mut [Option<MySparseMx>] = &mut posts2[..pair_count as usize];
            let mut handles = Vec::new();
            for thread_index in 0..thread_count {
                let (start, end) = chunk_bounds(pair_count, thread_index, thread_count);
                let (chunk, tail) = std::mem::take(&mut rest).split_at_mut((end - start) as usize);
                rest = tail;
                handles.push(scope.spawn(move || {
                    crate::api::set_panics_quiet(panics_quiet);
                    let mut scratch = ConsPairScratch::default();
                    for (offset, slot) in chunk.iter_mut().enumerate() {
                        let pair_index = start + offset as uint;
                        {
                            let mut counter = progress_counter
                                .lock()
                                .unwrap_or_else(std::sync::PoisonError::into_inner);
                            let _ = progress_step(*counter, pair_count, progress_msg);
                            *counter += 1;
                        }
                        *slot = Some(mpc_flat_cons_pair_result_with_scratch(
                            mpc_ref,
                            pair_index,
                            &mut scratch,
                        ));
                    }
                }));
            }
            for handle in handles {
                // Re-raise a worker's die() with its original message.
                handle
                    .join()
                    .unwrap_or_else(|payload| std::panic::resume_unwind(payload));
            }
        });
        mpc.sparse_posts2 = posts2;
    }

    std::mem::swap(&mut mpc.sparse_posts1, &mut mpc.sparse_posts2);
}

#[track_caller]
pub fn mpc_flat_consistency_parallel_pairs(mpc: &mut MPCFlat) {
    let seq_count = mpc_flat_get_seq_count(mpc);
    if seq_count < 3 {
        return;
    }
    for iter in 0..mpc.consistency_iter_count {
        mpc_flat_cons_iter_parallel_pairs(mpc, iter);
    }
}
