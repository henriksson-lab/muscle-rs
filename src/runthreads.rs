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
}
