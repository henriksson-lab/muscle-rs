//! Round-3 regression tests: `-gridspec` / `-spatterspec` parsing, `.masm`
//! parsing and `-swmasm` feature checks, empty sequences in the protein
//! distance commands, `-disperse` without aligned pairs, `-muscle3` on one
//! sequence and the `-sw` input line.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r3sm_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn data(rel: &str) -> String {
    format!("{}/muscle/test_data/{rel}", env!("CARGO_MANIFEST_DIR"))
}

fn bug_input(rel: &str) -> String {
    format!("{}/upstream-bugs/inputs/{rel}", env!("CARGO_MANIFEST_DIR"))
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

/// Dies cleanly (exit 1, fatal error with `msg`), not via the panic hook.
fn assert_dies_with(o: &Output, msg: &str) {
    let e = stderr(o);
    assert_eq!(o.status.code(), Some(1), "stderr: {e}");
    assert!(e.contains("---Fatal error---"), "stderr: {e}");
    assert!(e.contains(msg), "expected '{msg}' in stderr: {e}");
    assert!(!e.contains("Internal error"), "stderr: {e}");
}

#[test]
fn bad_grid_and_spatter_specs_die_cleanly() {
    let d = tmp_dir("grid");
    let accs = bug_input("accs2.txt");
    let refdir = data("ref_alns");
    let sweep = |spec: &str| {
        run(
            &d,
            &["-sweep", &accs, "-refdir", &refdir, "-gridspec", spec],
        )
    };
    assert_dies_with(&sweep(""), "Empty grid spec");
    assert_dies_with(
        &sweep("gapopen,-,nan,-1,2"),
        "Invalid value 'nan' in spec1='gapopen,-,nan,-1,2'",
    );
    assert_dies_with(&sweep("gapopen,-,-inf,-1,2"), "Invalid value '-inf'");
    assert_dies_with(&sweep("gapopen,-,-2,1e40,2"), "Invalid value '1e40'");
    assert_dies_with(
        &sweep("gapopen,-,-2,-1,65536/center,-,0,1,65536"),
        "Grid too large",
    );
    let o = run(
        &d,
        &[
            "-spatter",
            &accs,
            "-refdir",
            &refdir,
            "-warmup_pct",
            "50",
            "-maxiters",
            "1",
            "-maxfailiters",
            "1",
            "-triesperiter",
            "1",
            "-shrink",
            "0.5",
            "-gridspec",
            "gapopen,-,-2,-1,2",
            "-spatterspec",
            "gapopen,inf",
        ],
    );
    assert_dies_with(&o, "Invalid value 'inf' in spec1='gapopen,inf'");
}

const MASM_HDR: &str = "MASM\t1\t1\t1\t0.5\t0.1\tx\nfeature\t0\tAA\t2\n";

#[test]
fn malformed_masm_dies_with_upstream_messages() {
    let d = tmp_dir("masm");
    let cases: &[(&str, &str)] = &[
        ("", "masm.cpp(280) assert failed: Ok"),
        (
            "MASM\t1\t1\n",
            "masm.cpp(282) assert failed: SIZE(Fields) == 7",
        ),
        (
            "XASM\t1\t1\t1\t0.5\t0.1\tx\n",
            "masm.cpp(283) assert failed",
        ),
        (
            "MASM\t1\t1\t2\t0.5\t0.1\tx\nfeature\t0\tAA\t2\n",
            "masm.cpp(297) assert failed: Ok",
        ),
        (MASM_HDR, "Unxpected end-of-file in tabbed text"),
        ("col\t0\textra\n", "Expected 2 tabbed fields, got 3"),
        ("col\t0\ncolfeature\t1\n", "masmcol.cpp(152) assert failed"),
        (
            "col\t0\ncolfeature\t0\nfreqs\t0.5\n",
            "Expected 3 tabbed fields, got 2",
        ),
        (
            "col\t0\ncolfeature\t0\nfreqs\t0.9\t0.9\n",
            "masmcol.cpp(166) assert failed: SumFreqs < 1.001",
        ),
    ];
    for (i, (body, msg)) in cases.iter().enumerate() {
        let text = if body.starts_with("col") {
            format!("{MASM_HDR}{body}")
        } else {
            body.to_string()
        };
        let f = format!("m{i}.masm");
        std::fs::write(d.join(&f), text).unwrap();
        assert_dies_with(&run(&d, &["-masm_stats", &f]), msg);
    }

    // A last line without a newline is accepted, as upstream.
    let ok = format!("{MASM_HDR}col\t0\ncolfeature\t0\nfreqs\t0.5\t0.5\nscores\t1\t-1");
    std::fs::write(d.join("ok.masm"), ok).unwrap();
    let o = run(&d, &["-masm_stats", "ok.masm"]);
    assert!(o.status.success(), "{}", stderr(&o));
}

#[test]
fn swmasm_checks_masm_against_mega() {
    let d = tmp_dir("swmasm");
    let mega = data("mega/BB11001.mega");
    for f in ["swmasm_feat1.masm", "swmasm_alpha5.masm"] {
        let o = run(
            &d,
            &[
                "-swmasm",
                &bug_input(f),
                "-query",
                &mega,
                "-output",
                "o.tsv",
            ],
        );
        assert_dies_with(&o, "does not match the features of");
    }
}

#[test]
fn empty_sequences_die_in_protein_distance_commands() {
    let d = tmp_dir("emptyseq");
    std::fs::write(d.join("e.fa"), b">a\n\n>b\nMKV\n").unwrap();
    std::fs::write(d.join("g.fa"), b">a\n---\n>b\nMKV\n").unwrap();
    std::fs::write(d.join("p.fa"), b">a\nMKVLAW\n>b\nMKVLAW\n").unwrap();
    let msg = "Empty sequence >a";
    assert_dies_with(&run(&d, &["-protdists", "e.fa", "-output", "o.tsv"]), msg);
    for f in ["e.fa", "g.fa"] {
        let q = [
            "-searchpd",
            f,
            "-db",
            "p.fa",
            "-maxpd",
            "0.5",
            "-tsvout",
            "o",
        ];
        assert_dies_with(&run(&d, &q), msg);
        let db = [
            "-searchpd",
            "p.fa",
            "-db",
            f,
            "-maxpd",
            "0.5",
            "-tsvout",
            "o",
        ];
        assert_dies_with(&run(&d, &db), msg);
        let u = ["-uclustpd", f, "-maxpd", "0.5", "-tsvout", "o.tsv"];
        assert_dies_with(&run(&d, &u), msg);
        let u2 = ["-uclustpd2", f, "-maxpd", "0.5", "-output1", "o1.tsv"];
        assert_dies_with(&run(&d, &u2), msg);
    }
    // -protdists keeps gaps, so an all-gap record still works (as upstream).
    let o = run(&d, &["-protdists", "g.fa", "-output", "o.tsv"]);
    assert!(o.status.success(), "{}", stderr(&o));
}

#[test]
fn disperse_without_aligned_pairs_dies_with_assert_text() {
    let d = tmp_dir("disperse");
    std::fs::write(d.join("e.efa"), b"<a\n>s1\nMKV\n<b\n>s1\nMKV\n").unwrap();
    assert_dies_with(
        &run(&d, &["-disperse", "e.efa"]),
        "ensemble.cpp(779) assert failed: Q >= 0 && Q <= 1",
    );
}

#[test]
fn muscle3_one_sequence_without_tree_iters() {
    let d = tmp_dir("m3one");
    std::fs::write(d.join("one.fa"), b">a\nMKVLAAGIVALLLAAGCS\n").unwrap();
    let o = run(
        &d,
        &["-muscle3", "one.fa", "-output", "o.afa", "-treeiters", "0"],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    let out = std::fs::read_to_string(d.join("o.afa")).unwrap();
    assert_eq!(out, ">a\nMKVLAAGIVALLLAAGCS\n");
}

#[test]
fn sw_logs_input_line_and_uclust_uses_threads() {
    let d = tmp_dir("sw");
    std::fs::write(d.join("p.fa"), b">a\nMKVLAW\n>b\nMKVLAW\n").unwrap();
    let o = run(&d, &["-sw", "p.fa"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("Input: 2 seqs, avg length 6, max 6, min 6"),
        "{}",
        stderr(&o)
    );
    let o = run(&d, &["-uclust", "p.fa", "-output", "u.fa", "-threads", "2"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
}
