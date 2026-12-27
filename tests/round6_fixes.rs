//! Round-6 regression tests: non-ASCII text in line-list files and EFA
//! labels, byte-based C string truncation, `-transaln` with a substring
//! query, and empty sequences in `-profseq`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r6_{name}_{}", std::process::id()));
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

/// Dies cleanly (exit 1, fatal error with `msg`), not via the panic hook.
fn assert_dies_with(o: &Output, msg: &str) {
    let e = stderr(o);
    assert_eq!(o.status.code(), Some(1), "stderr: {e}");
    assert!(e.contains("---Fatal error---"), "stderr: {e}");
    assert!(e.contains(msg), "expected '{msg}' in stderr: {e}");
    assert!(!e.contains("Internal error"), "stderr: {e}");
}

#[test]
fn read_strings_from_file_keeps_utf8() {
    let d = tmp_dir("rsff");
    let f = d.join("list.txt");
    // CRLF, non-ASCII UTF-8, a blank line, and an invalid byte (U+FFFD).
    let mut b = "s\u{e9}q.afa\r\n\u{3b2}2\n\nab".as_bytes().to_vec();
    b.extend_from_slice(b"\xffc");
    std::fs::write(&f, b).unwrap();
    let lines = muscle_rs::read_strings_from_file(f.to_str().unwrap());
    assert_eq!(lines, vec!["s\u{e9}q.afa", "\u{3b2}2", "", "ab\u{fffd}c"]);
}

#[test]
fn c_string_truncation_counts_bytes() {
    // 19 ASCII bytes then a 2-byte character: byte 20 cuts it.
    let s = format!("{}\u{e9}x", "a".repeat(19));
    assert_eq!(
        muscle_rs::c_truncate_bytes(&s, 20),
        format!("{}\u{fffd}", "a".repeat(19))
    );
    assert_eq!(muscle_rs::c_truncate_bytes("ab", 20), "ab");
    // %8.8s pads by bytes: "\u{e9}" is two bytes, so six spaces.
    assert_eq!(muscle_rs::c_fmt_s("\u{e9}", 8, 8), "      \u{e9}");
    assert_eq!(muscle_rs::c_fmt_s("abcdefghij", 8, 8), "abcdefgh");
}

#[test]
fn efa_labels_keep_utf8() {
    let d = tmp_dir("efa");
    let efa = d.join("utf.efa");
    std::fs::write(
        &efa,
        "<r1\n>s\u{e9}q1\nACDE-FG\n>\u{3b2}2\nACDEKFG\n<r2\n>s\u{e9}q1\nACDEF-G\n>\u{3b2}2\nACDEKFG\n",
    )
    .unwrap();
    let o = run(
        &d,
        &[
            "-maxcc",
            efa.to_str().unwrap(),
            "-output",
            "o.afa",
            "-quiet",
        ],
    );
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    let out = std::fs::read_to_string(d.join("o.afa")).unwrap();
    assert!(out.contains(">s\u{e9}q1\n"), "{out}");
    assert!(out.contains(">\u{3b2}2\n"), "{out}");
}

#[test]
fn transaln_substring_query_is_contiguous() {
    let d = tmp_dir("transaln");
    std::fs::write(d.join("in.fa"), ">q\nKPRGKMSSYAFF\n").unwrap();
    std::fs::write(d.join("ref.afa"), ">a\nGKGDPKKPRGKMSSYAFFVQTSREEHK\n").unwrap();
    let o = run(
        &d,
        &[
            "-transaln",
            "in.fa",
            "-ref",
            "ref.afa",
            "-output",
            "o.afa",
            "-quiet",
        ],
    );
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    let out = std::fs::read_to_string(d.join("o.afa")).unwrap();
    assert_eq!(
        out,
        ">a\nGKGDPKKPRGKMSSYAFFVQTSREEHK\n>q\n------KPRGKMSSYAFF---------\n"
    );
}

#[test]
fn profseq_empty_sequences_die() {
    let d = tmp_dir("profseq");
    std::fs::write(d.join("p.fa"), ">a\nMKV-LA\n>b\n------\n").unwrap();
    std::fs::write(d.join("p_ok.fa"), ">a\nMKV-LA\n>b\nMKVVLA\n").unwrap();
    std::fs::write(d.join("q.fa"), ">q\nMKVLA\n").unwrap();
    std::fs::write(d.join("q_empty.fa"), ">q1\nMKVLAAGIVG\n>qempty\n\n").unwrap();
    assert_dies_with(
        &run(&d, &["-profseq", "p.fa", "-input2", "q.fa"]),
        "Empty sequence >b",
    );
    assert_dies_with(
        &run(&d, &["-profseq", "p_ok.fa", "-input2", "q_empty.fa"]),
        "Empty sequence >qempty",
    );
}
