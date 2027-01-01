//! Round-11 regression tests: commands that align or score loaded FASTA die
//! on an empty (header-only) sequence like -align (D160), and
//! `-newbench_pfamgroups` reads its TSV like C++ `ReadLineStdioFile` (D161),
//! and every command that loads through C++ `LoadInput` reads Mega input
//! for a `.mega` name or the `-mega` flag (D163).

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

fn repo_path(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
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
    std::fs::write(d.join("g.afa"), ">a\nMK--\n>b\n----\n").unwrap();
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

/// The Mega input under a `.mega` name and under a name without the
/// extension (then `-mega` is needed).
fn mega_inputs(d: &Path) -> (String, String) {
    let mega = repo_path("muscle/test_data/mega/BB11005.mega");
    std::fs::copy(&mega, d.join("m.txt")).unwrap();
    (mega, "m.txt".to_string())
}

#[test]
fn super7_reads_mega_with_flag_or_extension() {
    // -super7 -mega used to go to the disabled super7_mega command and die
    // "_mega"; C++ runs cmd_super7, whose LoadInput reads the Mega file.
    let d = tmp_dir("s7mega");
    let (mega, plain) = mega_inputs(&d);
    let tree = repo_path("tests/data/BB11005_mega.tre");
    // Refinement draws from the C library's `rand()`, so upstream's alignment
    // depends on the platform (D200). Both files are upstream's output.
    let expected = std::fs::read(repo_path(if cfg!(target_os = "macos") {
        "tests/data/BB11005_mega_super7_cpp.afa"
    } else {
        "tests/data/BB11005_mega_super7_linux_cpp.afa"
    }))
    .unwrap();
    for (i, args) in [
        vec![mega.as_str()],
        vec![mega.as_str(), "-mega"],
        vec![plain.as_str(), "-mega"],
    ]
    .into_iter()
    .enumerate()
    {
        let out = format!("o{i}.afa");
        let mut all = vec!["-super7", args[0], "-guidetreein", &tree, "-output", &out];
        all.extend(&args[1..]);
        let o = run(&d, &all);
        let e = stderr(&o);
        assert!(o.status.success(), "{all:?}: {e}");
        assert!(!e.contains("not used"), "{all:?}: {e}");
        assert!(std::fs::read(d.join(&out)).unwrap() == expected, "{all:?}");
    }
    assert_rejected(
        &d,
        &["-super7", &plain, "-mega", "-output", "o.afa"],
        "Must specify -guidetreein or -distmxin with mega",
    );
}

#[test]
fn uclust_reads_mega_with_flag_or_extension() {
    let d = tmp_dir("ucmega");
    let (mega, plain) = mega_inputs(&d);
    let expected = std::fs::read(repo_path("tests/data/BB11005_mega_uclust_cpp.fa")).unwrap();
    for (i, args) in [
        vec![mega.as_str()],
        vec![mega.as_str(), "-mega"],
        vec![plain.as_str(), "-mega"],
    ]
    .into_iter()
    .enumerate()
    {
        let out = format!("o{i}.fa");
        let mut all = vec!["-uclust", args[0], "-output", &out, "-threads", "1"];
        all.extend(&args[1..]);
        let o = run(&d, &all);
        let e = stderr(&o);
        assert!(o.status.success(), "{all:?}: {e}");
        assert!(!e.contains("not used"), "{all:?}: {e}");
        assert!(std::fs::read(d.join(&out)).unwrap() == expected, "{all:?}");
    }
}

#[test]
fn load_input_commands_honour_mega_flag() {
    // -eacluster, -pprog_tree, -sw and -super6 read a Mega file without the
    // extension when -mega is given, and do not report -mega as unused.
    let d = tmp_dir("megaflag");
    let (_mega, plain) = mega_inputs(&d);
    let tree = repo_path("tests/data/BB11005_mega.tre");
    for args in [
        vec!["-eacluster", plain.as_str()],
        vec![
            "-pprog_tree",
            plain.as_str(),
            "-guidetreein",
            &tree,
            "-output",
            "p.afa",
        ],
        vec!["-sw", plain.as_str(), "-log", "sw.log"],
        vec![
            "-super6",
            plain.as_str(),
            "-output",
            "s6.afa",
            "-threads",
            "1",
        ],
    ] {
        let mut all = args.clone();
        all.push("-mega");
        let o = run(&d, &all);
        let e = stderr(&o);
        assert!(o.status.success(), "{all:?}: {e}");
        assert!(e.contains("Input: 9 seqs"), "{all:?}: {e}");
        assert!(!e.contains("not used"), "{all:?}: {e}");
        // Without -mega the file is read as FASTA, as upstream.
        assert_rejected(&d, &args, "Expected '>' in FASTA");
    }
}
