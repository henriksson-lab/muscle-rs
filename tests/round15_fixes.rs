//! Round-15 regression tests.

use muscle_rs::*;
use std::sync::mpsc::channel;
use std::time::Duration;

/// Runs `f` on its own thread; fails if it neither returns nor unwinds.
fn finishes(what: &str, f: impl FnOnce() + Send + 'static) {
    let (tx, rx) = channel();
    std::thread::spawn(move || {
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
        let _ = tx.send(());
    });
    rx.recv_timeout(Duration::from_secs(60))
        .unwrap_or_else(|_| panic!("{what}: deadlock"));
}

#[test]
fn posterior_workers_stop_when_the_caller_unwinds() {
    finishes("calc_posteriors", || {
        let mut fasta = String::new();
        for i in 0..12 {
            fasta += &format!(">s{i}\nMKVLAADTRWQGHEEYFPNKC\n");
        }
        let mut ms = MultiSequence::default();
        multi_sequence_load_mfa_bytes(&mut ms, fasta.as_bytes(), "x", true);
        set_alpha_l209(ALPHA::ALPHA_Amino);
        init_probcons();
        set_requested_threads(Some(4));
        let mut mpc = MPCFlat::default();
        mpc_flat_init_seqs(&mut mpc, &ms);
        mpc_flat_init_pairs(&mut mpc);
        mpc_flat_alloc_pair_count(&mut mpc, 66);
        // dist_mx is not initialised: indexing it panics on this thread.
        mpc_flat_calc_posteriors(&mut mpc);
    });
}

#[test]
fn progress_callback_may_report_progress_itself() {
    fn pcb() -> &'static str {
        progress("inner");
        "text"
    }
    finishes("progress_callback", || {
        set_pcb(pcb);
        progress_callback(0, 3);
        progress_callback(2, 3);
    });
}

#[test]
fn private_rand_matches_known_c_library_streams() {
    let first = |mut r: CRand| [r.next(), r.next(), r.next()];
    assert_eq!(first(CRand::apple(1)), [16807, 282475249, 1622650073]);
    assert_eq!(first(CRand::glibc(1)), [1804289383, 846930886, 1681692777]);
    assert_eq!(first(CRand::msvc(1)), [41, 18467, 6334]);
}

#[cfg(any(target_vendor = "apple", target_os = "linux", windows))]
#[test]
fn private_rand_matches_this_platforms_rand() {
    unsafe extern "C" {
        fn rand() -> std::ffi::c_int;
        fn srand(seed: std::ffi::c_uint);
    }
    for seed in [1u32, 0, 2, 12345, 0x7fff_ffff, 0x8000_0000, u32::MAX] {
        unsafe { srand(seed) };
        let mut ours = CRand::platform(seed);
        for i in 0..20_000 {
            assert_eq!(ours.next(), unsafe { rand() } as u32, "seed {seed} #{i}");
        }
    }
}

#[test]
fn impossible_malloc_is_reported_as_failed() {
    assert!(test_l3(1 << 62).ends_with("failed\n"));
}
