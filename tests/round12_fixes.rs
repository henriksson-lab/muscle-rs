//! Round-12 regression tests: `-align FILE.mega -minsuper N` handing over to
//! Super5 dies cleanly like `-align -mega -minsuper N` (D170), and the
//! library `build()` works from a thread that is already panicking (D171),
//! NaN/inf Mega frequencies die before the pair-HMM (D172), `-permute_tree`
//! on a two-leaf unrooted tree dies (D173) and `-addconfseq` on a one-row
//! MSA fails upstream's assert (D174), `-m3refine` on an all-gap row dies
//! (D175), `-super7` multi-shrub joins check sequences like upstream (D176)
//! and `-threads`/`-distmxin` unused warnings follow upstream (D177).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r12_{name}_{}", std::process::id()));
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

fn repo_path(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
}

fn assert_rejected(d: &Path, args: &[&str], msg: &str) {
    let o = run(d, args);
    let e = String::from_utf8_lossy(&o.stderr).into_owned();
    assert_eq!(o.status.code(), Some(1), "{args:?}: {e}");
    assert!(e.contains("---Fatal error---"), "{args:?}: {e}");
    assert!(e.contains(msg), "{args:?}: {e}");
    assert!(!e.contains("Internal error"), "{args:?}: {e}");
}

#[test]
fn align_mega_minsuper_dies_cleanly() {
    let d = tmp_dir("megaminsuper");
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    // Mega input under another name, loaded through -mega.
    std::fs::copy(&mega, d.join("m1.txt")).unwrap();
    let msg = "-super5 does not support -mega, use -super7";
    assert_rejected(
        &d,
        &["-align", &mega, "-minsuper", "2", "-output", "o.afa"],
        msg,
    );
    assert_rejected(
        &d,
        &[
            "-align",
            "m1.txt",
            "-mega",
            "-minsuper",
            "2",
            "-output",
            "o.afa",
        ],
        msg,
    );
    assert!(!d.join("o.afa").exists());
    // Below the -minsuper threshold the Mega input is aligned as before.
    let o = run(
        &d,
        &["-align", &mega, "-minsuper", "100000", "-output", "o.afa"],
    );
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(
        std::fs::read_to_string(d.join("o.afa"))
            .unwrap()
            .starts_with('>')
    );
}

#[test]
fn build_from_a_panicking_thread_does_not_abort() {
    struct AlignOnDrop(std::sync::mpsc::Sender<(bool, bool)>);
    impl Drop for AlignOnDrop {
        fn drop(&mut self) {
            assert!(std::thread::panicking());
            let ok = muscle_rs::Muscle::builder()
                .input_file(repo_path("muscle/test_data/fa/BB11005"))
                .threads(1)
                .build()
                .is_ok_and(|a| a.as_fasta().starts_with('>'));
            let err = muscle_rs::Muscle::builder()
                .input_file("/nonexistent/muscle_rs_r12_drop.fa")
                .build()
                .is_err_and(|e| e.to_string().contains("Cannot open"));
            self.0.send((ok, err)).unwrap();
        }
    }
    let (tx, rx) = std::sync::mpsc::channel();
    let joined = std::thread::spawn(move || {
        let _g = AlignOnDrop(tx);
        panic!("unwinding through build()");
    })
    .join();
    assert!(joined.is_err());
    assert_eq!(rx.recv().unwrap(), (true, true));
}

/// BB11001.mega with the first value of the first `freqs` line replaced.
fn mega_with_bad_freq(d: &Path, value: &str) -> String {
    let text = std::fs::read_to_string(repo_path("muscle/test_data/mega/BB11001.mega")).unwrap();
    let mut done = false;
    let lines: Vec<String> = text
        .split('\n')
        .map(|l| {
            if !done && l.starts_with("freqs\t") {
                done = true;
                let mut f: Vec<&str> = l.split('\t').collect();
                f[1] = value;
                f.join("\t")
            } else {
                l.to_string()
            }
        })
        .collect();
    let name = format!("fr_{value}.mega");
    std::fs::write(d.join(&name), lines.join("\n")).unwrap();
    name
}

#[test]
fn mega_nan_or_inf_frequency_dies_in_pair_hmm_commands() {
    let d = tmp_dir("meganan");
    for v in ["nan", "inf"] {
        let m = mega_with_bad_freq(&d, v);
        for cmd in ["-align", "-uclust", "-eacluster"] {
            assert_rejected(
                &d,
                &[cmd, &m, "-output", "o.txt", "-threads", "1"],
                &format!("Invalid mega file {m}, frequency '{v}'"),
            );
        }
    }
    // A negative frequency is clamped, as upstream does.
    let m = mega_with_bad_freq(&d, "-0.5");
    let o = run(&d, &["-align", &m, "-output", "o.afa", "-threads", "1"]);
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[test]
fn permute_tree_two_leaf_unrooted_dies() {
    let d = tmp_dir("permtree");
    std::fs::write(d.join("t.nwk"), "a:1,b:2;\n").unwrap();
    assert_rejected(
        &d,
        &["-permute_tree", "t.nwk", "-prefix", "x_"],
        "Cannot write unrooted tree with 2 nodes and no internal node",
    );
    assert!(!d.join("x_ABC.newick").exists());
}

#[test]
fn addconfseq_accepts_all_gap_columns() {
    // Two of them in one MSA: upstream dies, "Conf >= 0 && Conf <= 1" (U230).
    let d = tmp_dir("addconf");
    std::fs::write(d.join("s3.efa"), "<m\n>a\nMK--A\n").unwrap();
    let o = run(&d, &["-addconfseq", "s3.efa", "-output", "o.txt"]);
    assert!(o.status.success());
    let out = std::fs::read_to_string(d.join("o.txt")).unwrap();
    assert!(
        out.contains("\n++00+\n") && out.contains("\nMK--A\n"),
        "{out}"
    );
}

#[test]
fn m3refine_all_gap_row_dies_cleanly() {
    let d = tmp_dir("m3refine");
    let input = repo_path("upstream-bugs/inputs/m3refine_gaprow.afa");
    assert_rejected(
        &d,
        &["-m3refine", &input],
        "-m3refine: sub-alignment of all-gap rows has no columns (>2lef_A)",
    );
}

#[test]
fn super7_repeated_guide_tree_leaf_dies_on_multi_shrub_path() {
    let d = tmp_dir("super7dup");
    std::fs::write(
        d.join("dup.tre"),
        "((1aab_:1,1j46_A:1):1,((1k99_A:1,1aab_:1):1,2lef_A:1):1);\n",
    )
    .unwrap();
    let fa = repo_path("muscle/test_data/fa/BB11001");
    assert_rejected(
        &d,
        &[
            "-super7",
            &fa,
            "-guidetreein",
            "dup.tre",
            "-shrub_size",
            "3",
            "-output",
            "o.afa",
            "-threads",
            "1",
        ],
        "pprog2.cpp:32 AssertSameSeqs dupe GSI1=0",
    );
    // One shrub: upstream ignores the tree's leaves and aligns the input.
    let o = run(
        &d,
        &[
            "-super7",
            &fa,
            "-guidetreein",
            "dup.tre",
            "-output",
            "o.afa",
            "-threads",
            "1",
        ],
    );
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[test]
fn unused_option_warnings_match_upstream() {
    let d = tmp_dir("unusedopts");
    std::fs::write(d.join("one.fa"), ">a\nMKVLA\n").unwrap();
    std::fs::write(d.join("same.fa"), ">a\nMKVLA\n>b\nMKVLA\n").unwrap();
    let warn = |args: &[&str], opt: &str| {
        let o = run(&d, args);
        assert_eq!(o.status.code(), Some(0), "{args:?}");
        String::from_utf8_lossy(&o.stderr).contains(&format!("WARNING: Option -{opt} not used"))
    };
    // MPC reads -threads only for two or more unique sequences.
    assert!(warn(
        &["-align", "one.fa", "-output", "o.afa", "-threads", "2"],
        "threads"
    ));
    assert!(warn(
        &["-align", "same.fa", "-output", "o.afa", "-threads", "2"],
        "threads"
    ));
    let fa = repo_path("muscle/test_data/fa/BB11001");
    assert!(!warn(
        &["-align", &fa, "-output", "o.afa", "-threads", "1"],
        "threads"
    ));
    // -super7 reads -distmxin only without -guidetreein.
    std::fs::write(
        d.join("t.tre"),
        "((1aab_:1,1j46_A:1):1,(1k99_A:1,2lef_A:1):1);\n",
    )
    .unwrap();
    // Never read when -guidetreein is set.
    std::fs::write(d.join("d.tsv"), "not read\n").unwrap();
    let args = [
        "-super7",
        &fa,
        "-guidetreein",
        "t.tre",
        "-distmxin",
        "d.tsv",
        "-output",
        "o.afa",
        "-threads",
        "1",
    ];
    assert!(warn(&args, "distmxin"));
}
