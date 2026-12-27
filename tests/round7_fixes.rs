//! Round-7 regression tests: `.` gaps in `-transaln`, byte-based `%10.10s`
//! in the SW distance log and `LogAln`, and `-mega_msas` input loading.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r7_{name}_{}", std::process::id()));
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

fn transaln(d: &Path, input: &str, reference: &str, out: &str) -> String {
    let o = run(
        d,
        &[
            "-transaln",
            input,
            "-ref",
            reference,
            "-output",
            out,
            "-quiet",
        ],
    );
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    std::fs::read_to_string(d.join(out)).unwrap()
}

#[test]
fn transaln_dot_gaps_in_reference() {
    let d = tmp_dir("transaln_dot");
    std::fs::write(d.join("in.fa"), ">qa\nsqstts\n").unwrap();
    std::fs::write(d.join("dot.afa"), ">a\nssq....stts\n>b\nssqAAAAstts\n").unwrap();
    std::fs::write(d.join("dash.afa"), ">a\nssq----stts\n>b\nssqAAAAstts\n").unwrap();
    let dot = transaln(&d, "in.fa", "dot.afa", "dot_o.afa");
    let dash = transaln(&d, "in.fa", "dash.afa", "dash_o.afa");
    // The reference keeps its `.` characters; otherwise the result is the
    // one for `-` gaps.
    assert_eq!(dot, ">a\nssq....stts\n>b\nssqAAAAstts\n>qa\n-sq----stts\n");
    assert_eq!(dot.replace('.', "-"), dash.replace('.', "-"));

    // Same result as -transalnref for one sequence against row a.
    let o = run(
        &d,
        &[
            "-transalnref",
            "dot.afa",
            "-input2",
            "in.fa",
            "-label",
            "a",
            "-output",
            "ref_o.afa",
            "-quiet",
        ],
    );
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    assert_eq!(std::fs::read_to_string(d.join("ref_o.afa")).unwrap(), dot);
}

#[test]
fn transaln_dot_gaps_in_input() {
    let d = tmp_dir("transaln_dot_in");
    std::fs::write(d.join("in.fa"), ">qa\nAC..DEFGHIKLMNPQ\n").unwrap();
    std::fs::write(
        d.join("ref.afa"),
        ">a\nAC..DEFGHIK..LMNPQ\n>b\nACW.DEFGHIKLLLMNPQ\n",
    )
    .unwrap();
    let out = transaln(&d, "in.fa", "ref.afa", "o.afa");
    // No extra columns for the `.` in the input sequence.
    assert_eq!(
        out,
        ">a\nAC..DEFGHIK..LMNPQ\n>b\nACW.DEFGHIKLLLMNPQ\n>qa\nAC--DEFGHIK--LMNPQ\n"
    );
}

#[test]
fn transaln_all_dot_reference_row_dies() {
    let d = tmp_dir("transaln_dot_empty");
    std::fs::write(d.join("in.fa"), ">qa\nACDE\n").unwrap();
    std::fs::write(d.join("ref.afa"), ">a\nACDE\n>b\n....\n").unwrap();
    let o = run(
        &d,
        &["-transaln", "in.fa", "-ref", "ref.afa", "-output", "o.afa"],
    );
    let e = stderr(&o);
    assert_eq!(o.status.code(), Some(1), "stderr: {e}");
    assert!(e.contains("Empty sequence >b"), "stderr: {e}");
}

#[test]
fn log_aln_labels_right_aligned_bytes() {
    let mut x = muscle_rs::Sequence::default();
    let mut y = muscle_rs::Sequence::default();
    muscle_rs::sequence_from_string(&mut x, "\u{e9}", "AC");
    muscle_rs::sequence_from_string(&mut y, "abcdefghijkl", "AC");
    let out = muscle_rs::log_aln_l149(&x, &y, "BB");
    // %10.10s: right-aligned, padded and cut by bytes.
    assert_eq!(out, "\n        \u{e9}  AC\nabcdefghij  AC\n");
}

#[test]
fn mega_msas_fasta_argument_has_no_features() {
    let d = tmp_dir("mega_msas_fa");
    std::fs::write(d.join("seqs.fa"), ">a\nACDEFG\n>b\nACDEFG\n").unwrap();
    let o = run(
        &d,
        &[
            "-mega_msas",
            "seqs.fa",
            "-input",
            "seqs.fa",
            "-output",
            "out_",
        ],
    );
    let e = stderr(&o);
    assert_eq!(o.status.code(), Some(1), "stderr: {e}");
    assert!(e.contains("Input: 2 seqs"), "stderr: {e}");
    assert!(e.contains("No features in seqs.fa"), "stderr: {e}");
}
