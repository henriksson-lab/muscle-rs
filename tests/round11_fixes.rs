//! Round-11 regression tests: commands that align or score loaded FASTA die
//! on an empty (header-only) sequence like -align (D160), and
//! `-newbench_pfamgroups` reads its TSV like C++ `ReadLineStdioFile` (D161).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r11_{name}_{}", std::process::id()));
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

fn assert_rejected(d: &Path, args: &[&str], msg: &str) {
    let o = run(d, args);
    let e = stderr(&o);
    assert_eq!(o.status.code(), Some(1), "{args:?}: {e}");
    assert!(e.contains("---Fatal error---"), "{args:?}: {e}");
    assert!(e.contains(msg), "{args:?}: {e}");
    assert!(!e.contains("Internal error"), "{args:?}: {e}");
}

#[test]
fn empty_sequence_dies_in_muscle3_family() {
    let d = tmp_dir("emptyseq");
    std::fs::write(d.join("hdr.fa"), ">a\n").unwrap();
    // '\r' is not a line break (and is dropped): one label, no letters.
    std::fs::write(d.join("cr.fa"), ">a\rMKV\r>b\rMKI\r").unwrap();
    std::fs::write(d.join("mix.fa"), ">a\n\n>b\nACDEFGHIKL\n>c\nACDEFGHIKL\n").unwrap();
    for cmd in [
        "-muscle3",
        "-m3ensemble",
        "-m3select",
        "-build_prof3",
        "-msaselfscore3",
        "-upgma5_msa",
    ] {
        assert_rejected(
            &d,
            &[cmd, "hdr.fa", "-output", "o.txt"],
            "Empty sequence >a",
        );
        assert_rejected(
            &d,
            &[cmd, "cr.fa", "-output", "o.txt"],
            "Empty sequence >aMKV>bMKI",
        );
        assert_rejected(
            &d,
            &[cmd, "mix.fa", "-output", "o.txt"],
            "Empty sequence >a",
        );
        assert!(!d.join("o.txt").exists(), "{cmd} wrote output");
    }
}

#[test]
fn empty_sequence_dies_in_batch() {
    let d = tmp_dir("emptybatch");
    std::fs::create_dir_all(d.join("in")).unwrap();
    std::fs::create_dir_all(d.join("out")).unwrap();
    std::fs::write(d.join("in/x.fa"), ">a\n").unwrap();
    std::fs::write(d.join("names.txt"), "x.fa\n").unwrap();
    assert_rejected(
        &d,
        &[
            "-batch",
            "names.txt",
            "-indir",
            "in",
            "-outdir",
            "out",
            "-threads",
            "1",
        ],
        "Empty sequence >a",
    );
}

#[test]
fn all_gap_msa_row_is_still_accepted() {
    // A gapped row is not empty: upstream works and so does Rust.
    let d = tmp_dir("gaprow");
    std::fs::write(d.join("g.afa"), ">a\nAC--\n>b\n----\n").unwrap();
    let o = run(&d, &["-build_prof3", "g.afa", "-output", "p.txt"]);
    assert!(o.status.success(), "{}", stderr(&o));
}

#[test]
fn newbench_pfamgroups_blank_line_asserts() {
    let d = tmp_dir("pfblank");
    std::fs::write(d.join("s.fa"), ">x\nAC\n").unwrap();
    std::fs::write(
        d.join("blank.tsv"),
        "a\tb\tc\t1\tPF1\tx\ty\n\na\tb\tc\t1\tPF2\tx\ty\n",
    )
    .unwrap();
    assert_rejected(
        &d,
        &["-newbench_pfamgroups", "blank.tsv", "-input", "s.fa"],
        "cmd_newbench_pfamgroups.cpp(184) assert failed: FieldCount >= 7",
    );
    // A lone "\r" line is blank too once '\r' is dropped.
    std::fs::write(d.join("cr.tsv"), "a\tb\tc\t1\tPF1\tx\ty\n\r\n").unwrap();
    assert_rejected(
        &d,
        &["-newbench_pfamgroups", "cr.tsv", "-input", "s.fa"],
        "cmd_newbench_pfamgroups.cpp(184) assert failed: FieldCount >= 7",
    );
}

#[test]
fn newbench_pfamgroups_drops_every_cr() {
    // C++ ReadLineStdioFile drops every '\r', not only a trailing one, and
    // a final line without '\n' (or a final lone '\r') is fine.
    let d = tmp_dir("pfcr");
    std::fs::write(d.join("s.fa"), ">x\nAC\n").unwrap();
    std::fs::write(
        d.join("cr.tsv"),
        "a\tb\tc\t1\tP\rF1\tx\ty\r\r\na\tb\tc\t2\tPF1\tx\ty\tPF2\tx\ty\r\na\tb\tc\t1\tPF2\tx\ty\n\r",
    )
    .unwrap();
    let o = run(
        &d,
        &[
            "-newbench_pfamgroups",
            "cr.tsv",
            "-input",
            "s.fa",
            "-output",
            "out",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
}
