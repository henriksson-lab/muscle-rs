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
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for thread_index in 0..thread_count {
            let body = &body;
            handles.push(scope.spawn(move || body(thread_index)));
        }
        for handle in handles {
            // Re-raise a worker's die() with its original message.
            handle
                .join()
                .unwrap_or_else(|payload| std::panic::resume_unwind(payload));
        }
    });
}
