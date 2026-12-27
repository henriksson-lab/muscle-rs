//! Round-8 regression tests: non-ASCII residue bytes in EFA input are
//! rejected (D130), byte-based `%8.8s` in the `SimpleCluster` log, and
//! `UPGMA5` distance files drop every '\r'; `-mega_msas` checks row
//! lengths against the profiles and writes amino letters for AA (D132).

use muscle_rs::*;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r8_{name}_{}", std::process::id()));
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
fn efa_non_ascii_residues_rejected() {
    let d = tmp_dir("efa_na");
    // En dash (UTF-8 e2 80 93) in a residue row: same byte length in both
    // rows, different char counts. Used to panic in Ensemble.
    std::fs::write(
        d.join("endash.efa"),
        b"<m0\n>a\nMKV\xe2\x80\x93LA\n>b\nMK\xe2\x80\x93ALA\n<m1\n>a\nMKV\xe2\x80\x93LA\n>b\nMK\xe2\x80\x93ALA\n",
    )
    .unwrap();
    // Invalid UTF-8 byte in the second MSA only: the message names the raw
    // byte, not the U+FFFD it would decode to.
    std::fs::write(
        d.join("ff.efa"),
        b"<m0\n>a\nAC-D\n>b\nACGD\n<m1\n>a\nA-CD\n>b\nAC\xffD\n",
    )
    .unwrap();
    for cmd in ["-efastats", "-resample", "-efa_bestconf", "-maxcc"] {
        assert_rejected(
            &d,
            &[cmd, "endash.efa", "-output", "o"],
            "Invalid non-ASCII byte 0xe2 in sequence >a",
        );
        assert_rejected(
            &d,
            &[cmd, "ff.efa", "-output", "o"],
            "Invalid non-ASCII byte 0xff in sequence >b",
        );
    }
    assert_rejected(
        &d,
        &["-efa_explode", "ff.efa", "-prefix", "x"],
        "Invalid non-ASCII byte 0xff in sequence >b",
    );

    // Non-ASCII labels and MSA names are still fine.
    std::fs::write(
        d.join("label.efa"),
        "<m\u{e9}0\n>\u{e9}a\nAC-D\n>b\nACGD\n<m1\n>\u{e9}a\nA-CD\n>b\nACGD\n",
    )
    .unwrap();
    let o = run(&d, &["-efa_bestconf", "label.efa", "-output", "o.afa"]);
    assert!(o.status.success(), "{}", stderr(&o));
    let out = std::fs::read_to_string(d.join("o.afa")).unwrap();
    assert!(out.starts_with(">\u{e9}a\n"), "{out}");
}

#[test]
fn msa_from_strings2_rejects_non_ascii() {
    let r = std::panic::catch_unwind(|| {
        msa_from_strings2(
            &["a".to_string(), "b".to_string()],
            &["AC\u{e9}D".to_string(), "ACGDE".to_string()],
        )
    });
    let e = r.unwrap_err();
    let msg = e
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()))
        .unwrap_or_default();
    assert!(
        msg.contains("Invalid non-ASCII byte 0xc3 in sequence >a"),
        "{msg}"
    );

    let m = msa_from_strings(&[
        ">a".to_string(),
        "AC-D".to_string(),
        ">b".to_string(),
        "ACGD".to_string(),
    ]);
    assert_eq!(m.seqs.len(), 2);
    assert_eq!(m.seqs[1].char_vec, vec!['A', 'C', 'G', 'D']);
}

#[test]
fn simple_cluster_log_labels_by_bytes() {
    let labels = vec![
        "\u{e9}\u{e9}\u{e9}\u{e9}\u{e9}".to_string(),
        "B".to_string(),
    ];
    let sc = SimpleCluster {
        dist_mx: vec![vec![0.0, 1.0], vec![1.0, 0.0]],
        labels,
        linkage: "min".to_string(),
        dist_is_similarity: false,
        sizes: vec![1, 1],
        pending: vec![0, 1],
        parents: vec![uint::MAX; 2],
        lefts: vec![uint::MAX; 2],
        rights: vec![uint::MAX; 2],
        heights: vec![0.0; 2],
        lengths: vec![f32::MAX; 2],
        ..SimpleCluster::default()
    };
    let log = simple_cluster_log_me(&sc);
    // %8.8s counts bytes: the 10-byte label is cut to 8 bytes (4 chars).
    let first = log.lines().next().unwrap();
    assert_eq!(first, "  DistMx  \u{e9}\u{e9}\u{e9}\u{e9}         B");
    let row0 = log.lines().nth(1).unwrap();
    assert!(row0.starts_with("\u{e9}\u{e9}\u{e9}\u{e9}  "), "{row0}");
}

#[test]
fn upgma5_dist_mx_drops_every_cr() {
    let d = tmp_dir("upgma5_cr");
    let f = d.join("d.tsv");
    std::fs::write(&f, "b\t\ra\t1.25\r\na\tc\r\t2.5\nb\tc\t3.\r75\n").unwrap();
    let mut u = UPGMA5::default();
    upgma5_read_dist_mx(&mut u, f.to_str().unwrap());
    assert_eq!(u.labels, vec!["b", "a", "c"]);
    assert_eq!(u.dist_mx[0][1], 1.25);
    assert_eq!(u.dist_mx[1][2], 2.5);
    assert_eq!(u.dist_mx[0][2], 3.75);
}

fn repo_path(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn mega_msas_row_longer_than_profile_dies() {
    let d = tmp_dir("mega_msas_long");
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    let input = repo_path("upstream-bugs/inputs/mega_msas_long.afa");
    assert_rejected(
        &d,
        &["-mega_msas", &mega, "-input", &input, "-output", "x"],
        "Sequence >1aab__A has more residues than its Mega profile (83)",
    );
    assert!(!d.join("xAA").exists());
}

#[test]
fn mega_msas_aa_feature_has_amino_letters() {
    let d = tmp_dir("mega_msas_aa");
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    let input = repo_path("upstream-bugs/inputs/mega_msas_ok.afa");
    let o = run(
        &d,
        &[
            "-mega_msas",
            &mega,
            "-input",
            &input,
            "-output",
            "x",
            "-quiet",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    // The AA feature file is the input alignment itself (upstream: 0xFF).
    let rows = |t: &str| -> String {
        t.lines()
            .filter(|l| !l.starts_with('>'))
            .collect::<Vec<_>>()
            .concat()
    };
    let aa = std::fs::read_to_string(d.join("xAA")).unwrap();
    let inp = std::fs::read_to_string(&input).unwrap();
    assert_eq!(rows(&aa), rows(&inp));
    assert!(aa.starts_with(">1aab__A\nGKGD---PKKP"), "{aa}");
}

#[test]
fn feature_char_letters() {
    assert_eq!(get_feature_char(true, 0), b'A');
    assert_eq!(get_feature_char(true, 19), b'Y');
    assert_eq!(get_feature_char(false, 0), b'A');
    assert_eq!(get_feature_char(false, 25), b'Z');
    assert_eq!(get_feature_char(false, 26), b'a');
    assert_eq!(get_feature_char(false, 51), b'z');
}
