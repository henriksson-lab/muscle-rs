//! Round-10 regression tests: overflow-free thread work split and pair
//! counts (D150, D151), `-swmasm` builds its alignment text only for the
//! log (D150), `-newbench_*` input checks and the `-efa_bestcols` progress
//! line, `-masm_train` gap asserts.

use muscle_rs::{chunk_bounds, pair_count_of};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r10_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn repo_path(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
}

fn assert_rejected(d: &Path, args: &[&str], msg: &str) {
    let o = run(d, args);
    let e = stderr(&o);
    assert_eq!(o.status.code(), Some(1), "{args:?}: {e}");
    assert!(e.contains("---Fatal error---"), "{args:?}: {e}");
    assert!(e.contains(msg), "{args:?}: {e}");
    assert!(!e.contains("Internal error"), "{args:?}: {e}");
}

#[test]
fn chunk_bounds_partition_large_counts() {
    // 10000 sequences give 49_995_000 pairs; with 256 threads the old u32
    // product count * thread_index overflowed.
    for (count, threads) in [
        (49_995_000u32, 256u32),
        (u32::MAX, 18),
        (u32::MAX - 7, 4096),
        (5, 18),
        (0, 4),
    ] {
        let mut next = 0;
        for t in 0..threads {
            let (start, end) = chunk_bounds(count, t, threads);
            assert_eq!(start, next);
            assert!(end >= start && end <= count);
            next = end;
        }
        assert_eq!(next, count);
    }
    // Small inputs: the same chunks as before.
    for count in [1u32, 7, 45, 1000] {
        for threads in [1u32, 4, 18] {
            for t in 0..threads {
                assert_eq!(
                    chunk_bounds(count, t, threads),
                    ((count * t) / threads, (count * (t + 1)) / threads)
                );
            }
        }
    }
}

#[test]
fn pair_count_of_is_exact_past_65536() {
    assert_eq!(pair_count_of(0), 0);
    assert_eq!(pair_count_of(1), 0);
    assert_eq!(pair_count_of(2), 1);
    assert_eq!(pair_count_of(1000), 499_500);
    // u32 n * (n - 1) wraps here.
    assert_eq!(pair_count_of(65_537), 2_147_516_416);
    assert_eq!(pair_count_of(92_682), 4_294_930_221);
}

fn swmasm_inputs(d: &Path) {
    // A MASM with an AA feature, and the BB11001 mega with feature 0
    // renamed so it has none.
    let masm = std::fs::read_to_string(repo_path("tests/data/masm_no_aa.masm")).unwrap();
    let masm = masm.replacen("feature\t0\tXX\t20\n", "feature\t0\tAA\t20\n", 1);
    std::fs::write(d.join("aa.masm"), masm).unwrap();
    let mega = std::fs::read_to_string(repo_path("muscle/test_data/mega/BB11001.mega")).unwrap();
    let mega = mega.replacen("\n0\tAA\t20\t", "\n0\tXX\t20\t", 1);
    std::fs::write(d.join("noaa.mega"), mega).unwrap();
}

#[test]
fn swmasm_alignment_text_only_with_log() {
    let d = tmp_dir("swmasm");
    swmasm_inputs(&d);
    // Without -log upstream never builds the consensus strings: exit 0 and
    // the same TSV as the U16-patched upstream binary.
    let o = run(
        &d,
        &[
            "-swmasm",
            "aa.masm",
            "-query",
            "noaa.mega",
            "-output",
            "o.tsv",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        std::fs::read_to_string(d.join("o.tsv")).unwrap(),
        "BB11001.afa\t1aab__A\t1.01\nBB11001.afa\t1j46_A_A\t1.39\n\
         BB11001.afa\t1k99_A_A\t1.64\nBB11001.afa\t2lef_A_A\t0.903\n"
    );
    // With -log: upstream's assert in GetMegaProfileAASeq.
    assert_rejected(
        &d,
        &[
            "-swmasm",
            "aa.masm",
            "-query",
            "noaa.mega",
            "-output",
            "o2.tsv",
            "-log",
            "l.txt",
        ],
        "logaln_masm.cpp(16) assert failed: PI != UINT_MAX",
    );

    // A MASM without a usable AA feature scores fine without -log
    // (the masmcol.cpp asserts are only reached for the log, D150).
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    for masm in ["tests/data/masm_no_aa.masm", "tests/data/masm_aa25.masm"] {
        let o = run(
            &d,
            &[
                "-swmasm",
                &repo_path(masm),
                "-query",
                &mega,
                "-output",
                "o3.tsv",
            ],
        );
        assert!(o.status.success(), "{masm}: {}", stderr(&o));
        assert_eq!(
            std::fs::read_to_string(d.join("o3.tsv"))
                .unwrap()
                .lines()
                .count(),
            4
        );
    }
}

#[test]
fn newbench_pfamgroups_field_count_asserts() {
    let d = tmp_dir("pfamgroups");
    std::fs::write(d.join("s.fa"), ">x\nAC\n").unwrap();
    std::fs::write(d.join("few.tsv"), "a\tb\n").unwrap();
    std::fs::write(d.join("mismatch.tsv"), "u\t1\t2\t5\tPF1\t1\t2\n").unwrap();
    assert_rejected(
        &d,
        &["-newbench_pfamgroups", "few.tsv", "-input", "s.fa"],
        "cmd_newbench_pfamgroups.cpp(184) assert failed: FieldCount >= 7",
    );
    assert_rejected(
        &d,
        &["-newbench_pfamgroups", "mismatch.tsv", "-input", "s.fa"],
        "cmd_newbench_pfamgroups.cpp(186) assert failed: FieldCount == 3*PFCount + 4",
    );
}

#[test]
fn newbench_selectpfams_requires_output() {
    let d = tmp_dir("selectpfams");
    std::fs::write(d.join("r.tsv"), "").unwrap();
    assert_rejected(&d, &["-newbench_selectpfams", "r.tsv"], "Must set -output");
}

#[test]
fn efa_bestcols_progress_line() {
    let d = tmp_dir("bestcols");
    std::fs::write(
        d.join("in.efa"),
        "<m0\n>a\nAC-D\n>b\nACGD\n<m1\n>a\nA-CD\n>b\nACGD\n",
    )
    .unwrap();
    let o = run(
        &d,
        &[
            "-efa_bestcols",
            "in.efa",
            "-output",
            "o.afa",
            "-minconf",
            "0.5",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    // Same text as upstream's efabestcols.cpp:33 ProgressStep.
    assert!(
        stderr(&o).contains("100.0% 5 cols (83.3%) conf >= 0.5, gaps <= 0.5"),
        "{}",
        stderr(&o)
    );
}

#[test]
fn masm_train_negative_or_nan_gap_dies() {
    let d = tmp_dir("masmtrain");
    let mega = std::fs::read_to_string(repo_path("muscle/test_data/mega/BB11001.mega")).unwrap();
    let aln = repo_path("muscle/test_data/ref_alns/BB11001");
    for (header, msg) in [
        (
            "mega\t8\t4\t-0.5\t0.05188",
            "masm.cpp(103) assert failed: GapOpen >= 0",
        ),
        (
            "mega\t8\t4\tnan\t0.05188",
            "masm.cpp(103) assert failed: GapOpen >= 0",
        ),
        (
            "mega\t8\t4\t0.6855\t-1",
            "masm.cpp(104) assert failed: GapExt >= 0",
        ),
    ] {
        let edited = mega.replacen("mega\t8\t4\t0.6855\t0.05188", header, 1);
        assert_ne!(edited, mega);
        std::fs::write(d.join("g.mega"), edited).unwrap();
        assert_rejected(
            &d,
            &["-masm_train", &aln, "-input", "g.mega", "-output", "o.masm"],
            msg,
        );
    }
}
