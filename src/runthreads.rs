// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Run `body` in parallel on each worker thread, using the globally requested thread count.
#[track_caller]
pub fn run_threads<F>(body: F)
where
    F: Fn(uint) + Sync,
{
    let thread_count = get_requested_thread_count();
    // Workers report panics like the calling thread (library API).
    let panics_quiet = crate::api::panics_quiet();
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for thread_index in 0..thread_count {
            let body = &body;
            handles.push(scope.spawn(move || {
                crate::api::set_panics_quiet(panics_quiet);
                body(thread_index)
            }));
        }
        for handle in handles {
            // Re-raise a worker's die() with its original message.
            handle
                .join()
                .unwrap_or_else(|payload| std::panic::resume_unwind(payload));
        }
    });
}

/// Bounds `(start, end)` of the contiguous chunk of `0..count` that worker
/// `thread_index` of `thread_count` processes: `start = count * t / n`,
/// `end = count * (t + 1) / n`. Rust-only (upstream hands out work items
/// one by one under a lock); the products are formed in `u64` so they
/// cannot overflow `uint` when `count * thread_count >= 2^32`. The chunks
/// of `0..thread_count` partition `0..count` in order.
#[must_use]
pub fn chunk_bounds(count: uint, thread_index: uint, thread_count: uint) -> (uint, uint) {
    assert!(thread_count > 0 && thread_index < thread_count);
    let bound = |t: uint| -> uint {
        let b = (u64::from(count) * u64::from(t)) / u64::from(thread_count);
        // b <= count because t <= thread_count.
        b as uint
    };
    (bound(thread_index), bound(thread_index + 1))
}

/// `f(0)`, `f(1)`, ... `f(count - 1)`, computed by up to `threads` threads.
///
/// The results do not depend on the number of threads as long as `f` depends
/// only on its argument. `on_done(k)` runs on the calling thread when the
/// `k`-th result (in any order) is there, for progress messages. If `f` panics
/// or dies, the panic with the lowest index is raised again, as in a loop.
pub fn par_map<T, F>(count: usize, threads: usize, mut on_done: impl FnMut(usize), f: F) -> Vec<T>
where
    T: Send,
    F: Fn(usize) -> T + Sync,
{
    use std::sync::atomic::{AtomicUsize, Ordering};
    let threads = threads.min(count);
    if threads < 2 {
        let step = |i| {
            on_done(i);
            f(i)
        };
        return (0..count).map(step).collect();
    }

    let next = AtomicUsize::new(0);
    // Workers report panics like the calling thread (library API).
    let panics_quiet = crate::api::panics_quiet();
    let mut results: Vec<Option<T>> = (0..count).map(|_| None).collect();
    let mut first_panic: Option<(usize, Box<dyn std::any::Any + Send>)> = None;
    std::thread::scope(|scope| {
        // Both channel ends live in this closure: if it unwinds, the workers'
        // `send` fails and they stop, instead of blocking forever.
        let (tx, rx) = std::sync::mpsc::sync_channel(threads * 4);
        let rx = rx;
        for _ in 0..threads {
            let (tx, f, next) = (tx.clone(), &f, &next);
            scope.spawn(move || {
                crate::api::set_panics_quiet(panics_quiet);
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= count {
                        return;
                    }
                    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(i)));
                    if result.is_err() {
                        // All lower indexes are taken already and will finish.
                        next.store(count, Ordering::Relaxed);
                    }
                    if tx.send((i, result)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(tx);
        for (k, (i, result)) in rx.iter().enumerate() {
            on_done(k);
            match result {
                Ok(value) => results[i] = Some(value),
                Err(payload) => {
                    if first_panic.as_ref().is_none_or(|(first, _)| i < *first) {
                        first_panic = Some((i, payload));
                    }
                }
            }
        }
    });
    if let Some((_, payload)) = first_panic {
        std::panic::resume_unwind(payload);
    }
    results
        .into_iter()
        .map(|r| r.expect("par_map result"))
        .collect()
}

/// The number of threads worth using for alignments with `cells` cells of the
/// dynamic programming matrix in total, at most the requested number. Starting
/// a thread takes some 20 us, a cell about 30 ns; each thread should get at
/// least several times its cost.
#[track_caller]
pub fn threads_for_cells(cells: usize) -> usize {
    const MIN_CELLS_PER_THREAD: usize = 5_000;
    (get_requested_thread_count() as usize)
        .min(cells / MIN_CELLS_PER_THREAD)
        .max(1)
}

/// Extends `results`, which holds `f(0)`, `f(1)`, ..., by the next result, or
/// by the next few computed in parallel if they are long enough (`cells`). For
/// loops over candidates that usually stop early.
#[track_caller]
pub fn par_map_ahead<T, F>(results: &mut Vec<T>, count: usize, cells: impl Fn(usize) -> usize, f: F)
where
    T: Send,
    F: Fn(usize) -> T + Sync,
{
    let start = results.len();
    let batch = (get_requested_thread_count() as usize).min(count - start);
    let threads = threads_for_cells((start..start + batch).map(cells).sum()).min(batch);
    results.extend(par_map(threads, threads, |_| {}, |k| f(start + k)));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_partition(count: uint, thread_count: uint) {
        let mut next = 0;
        for t in 0..thread_count {
            let (start, end) = chunk_bounds(count, t, thread_count);
            assert_eq!(start, next, "count={count} threads={thread_count} t={t}");
            assert!(start <= end && end <= count);
            // Chunk sizes differ by at most one.
            let size = end - start;
            assert!(size == count / thread_count || size == count / thread_count + 1);
            next = end;
        }
        assert_eq!(next, count);
    }

    #[test]
    fn chunk_bounds_small_matches_u32_formula() {
        for count in 0..200u32 {
            for thread_count in 1..40u32 {
                for t in 0..thread_count {
                    let expected = ((count * t) / thread_count, (count * (t + 1)) / thread_count);
                    assert_eq!(chunk_bounds(count, t, thread_count), expected);
                }
                check_partition(count, thread_count);
            }
        }
    }

    #[test]
    fn chunk_bounds_large_counts() {
        // 10_000 sequences -> 49_995_000 pairs; 256 threads: count * threads
        // exceeds 2^32 (the u32 formula overflowed here).
        check_partition(49_995_000, 256);
        check_partition(uint::MAX, 1);
        check_partition(uint::MAX, 2);
        check_partition(uint::MAX, 255);
        check_partition(uint::MAX - 1, 4096);
        assert_eq!(chunk_bounds(uint::MAX, 0, 1), (0, uint::MAX));
        assert_eq!(chunk_bounds(uint::MAX, 1, 2), (uint::MAX / 2, uint::MAX));
        assert_eq!(chunk_bounds(49_995_000, 255, 256).1, 49_995_000);
    }

    #[test]
    fn par_map_keeps_order_and_raises_the_first_panic() {
        for threads in [1, 2, 7, 100] {
            let mut done = 0;
            let squares = par_map(50, threads, |_| done += 1, |i| i * i);
            assert_eq!(squares, (0..50).map(|i| i * i).collect::<Vec<_>>());
            assert_eq!(done, 50);
            assert!(par_map(0, threads, |_| {}, |i| i).is_empty());

            let payload = std::panic::catch_unwind(|| {
                par_map(
                    50,
                    threads,
                    |_| {},
                    |i| {
                        if i >= 20 {
                            std::panic::resume_unwind(Box::new(i));
                        }
                        if i == 19 {
                            std::thread::sleep(std::time::Duration::from_millis(5));
                            std::panic::resume_unwind(Box::new(i));
                        }
                    },
                )
            })
            .unwrap_err();
            assert_eq!(payload.downcast_ref::<usize>(), Some(&19));
        }
    }
}
