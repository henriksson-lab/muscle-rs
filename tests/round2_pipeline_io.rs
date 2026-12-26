//! Round-2 regression tests: one-sequence UPGMA5 trees, guide-tree and
//! distance-matrix error paths, `-` as a TextFile output name, `-hmmin`
//! validation, FASTA labels at end of file and related CLI behaviour.

use muscle_rs::*;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r2pio_{name}_{}", std::process::id()));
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
fn tree_create_one_leaf_wraps_root_like_cpp() {
    let mut t = Tree::default();
    tree_create(
        &mut t,
        1,
        uint::MAX,
        &[],
        &[],
        &[],
        &[],
        &[0],
        &["a".to_string()],
    );
    assert_eq!(t.node_count, 1);
    assert_eq!(t.root_node_index, 0);
}

#[test]
fn one_sequence_upgma5_tree() {
    let d = tmp_dir("one_seq");
    std::fs::write(d.join("one.fa"), b">a\nMKVLAAGIVALLA\n").unwrap();
    let o = run(&d, &["-upgma5_msa", "one.fa", "-output", "o.nwk"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        std::fs::read_to_string(d.join("o.nwk")).unwrap(),
        "(\na)\n;\n"
    );

    let o = run(&d, &["-swdistmx", "one.fa", "-guidetreeout", "g.nwk"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        std::fs::read_to_string(d.join("g.nwk")).unwrap(),
        "(\na)\n;\n"
    );

    let o = run(
        &d,
        &["-super7", "one.fa", "-output", "o.afa", "-threads", "1"],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        std::fs::read_to_string(d.join("o.afa")).unwrap(),
        ">a\nMKVLAAGIVALLA\n"
    );
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn guide_tree_errors_die_cleanly() {
    let d = tmp_dir("guide_tree");
    std::fs::write(
        d.join("s.fa"),
        b">a\nMKVLAAGIVALLA\n>b\nMKVLAGIVALLA\n>c\nMKVIAAGIVLLA\n>d\nMKVLAAGLVALLA\n",
    )
    .unwrap();
    std::fs::write(d.join("miss.nwk"), b"((a:1,b:1):1,(c:1,X:1):1);\n").unwrap();
    std::fs::write(d.join("unr.nwk"), b"(a:1,b:1,(c:1,d:1):1);\n").unwrap();
    std::fs::write(d.join("dup.nwk"), b"((a:1,b:1):1,(c:1,a:1):1);\n").unwrap();
    std::fs::write(d.join("few.nwk"), b"((a:1,b:1):1,c:1);\n").unwrap();
    let cases = [
        (
            "-super7",
            "miss.nwk",
            "Tree label not found in sequences >X",
        ),
        ("-pprog_tree", "miss.nwk", "Label not found >X"),
        (
            "-super7",
            "unr.nwk",
            "tree.cpp(1504) assert failed: IsRooted()",
        ),
        (
            "-pprog_tree",
            "unr.nwk",
            "guidetreejoinorder.cpp(107) assert failed: GuideTree.IsRooted()",
        ),
        (
            "-pprog_tree",
            "dup.nwk",
            "guidetreejoinorder.cpp(132) assert failed: !IndexUsed[Index]",
        ),
        (
            "-pprog_tree",
            "few.nwk",
            "pprog2.cpp(65) assert failed: SIZE(Indexes1) == m_JoinCount",
        ),
    ];
    for (cmd, tree, msg) in cases {
        let o = run(
            &d,
            &[
                cmd,
                "s.fa",
                "-guidetreein",
                tree,
                "-output",
                "o.afa",
                "-threads",
                "1",
            ],
        );
        assert_dies_with(&o, msg);
    }
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn upgma5_bad_distance_matrix_dies_cleanly() {
    let d = tmp_dir("upgma5_bad");
    // Pairs a-c and b-c missing: no join can be found.
    std::fs::write(d.join("miss.tsv"), b"a\tb\t0.5\nc\td\t0.5\n").unwrap();
    let o = run(&d, &["-upgma5", "miss.tsv", "-output", "o.nwk"]);
    assert_dies_with(&o, "upgma5.cpp(197) assert failed: Lmin != UINT_MAX");
    std::fs::write(d.join("big.tsv"), b"a\tb\t1.5\na\tc\t0.5\nb\tc\t0.5\n").unwrap();
    let o = run(&d, &["-upgma5", "big.tsv", "-eadist", "-output", "o.nwk"]);
    assert_dies_with(&o, "upgma5.cpp(512) assert failed: d >= 0 && d <= 1");
    std::fs::write(d.join("bad.tsv"), b"a\tb\n").unwrap();
    let o = run(&d, &["-upgma5", "bad.tsv", "-output", "o.nwk"]);
    assert_dies_with(&o, "upgma5.cpp(399) assert failed: SIZE(Fields) == 3");
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn dash_output_name_is_stdout_for_textfile_writers() {
    let d = tmp_dir("dash_out");
    std::fs::write(d.join("t.nwk"), b"((a:1,b:1):1,(c:1,d:1):1);\n").unwrap();
    let o = run(
        &d,
        &[
            "-divide_tree",
            "t.nwk",
            "-label1",
            "b",
            "-label2",
            "a",
            "-subtreeout",
            "-",
            "-supertreeout",
            "s.nwk",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!d.join("-").exists());
    assert!(String::from_utf8_lossy(&o.stdout).contains(';'));
    let o = run(
        &d,
        &[
            "-divide_tree",
            "t.nwk",
            "-label1",
            "a",
            "-label2",
            "c",
            "-subtreeout",
            "x.nwk",
            "-supertreeout",
            "y.nwk",
        ],
    );
    assert_dies_with(
        &o,
        "dividetree.cpp(16) assert failed: !InputTree.IsRoot(Node)",
    );

    std::fs::write(d.join("r.afa"), b">a\nMK-V\n>b\nMKAV\n").unwrap();
    let o = run(
        &d,
        &["-trimtoref", "r.afa", "-ref", "r.afa", "-output", "-"],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!d.join("-").exists());
    assert!(String::from_utf8_lossy(&o.stdout).contains(">a\n"));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn hmmin_invalid_values_die_cleanly() {
    let d = tmp_dir("hmmin");
    std::fs::write(d.join("s.fa"), b">a\nMKVLAAGIVALLA\n>b\nMKVLAGIVALLA\n").unwrap();
    let mut lines = hmm_params_get_default_hmm_params(false);
    let good = lines.join("\n") + "\n";
    std::fs::write(d.join("ok.hmm"), &good).unwrap();
    let o = run(
        &d,
        &[
            "-align", "s.fa", "-output", "o.afa", "-hmmin", "ok.hmm", "-threads", "1",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));

    let i = lines
        .iter()
        .position(|l| l.starts_with("T.START_IS\t"))
        .unwrap();
    for (bad, msg) in [
        ("-0.1", "Invalid HMM file, T.START_IS = '-0.1'"),
        ("nan", "Invalid HMM file, T.START_IS = 'nan'"),
    ] {
        lines[i] = format!("T.START_IS\t{bad}");
        std::fs::write(d.join("bad.hmm"), lines.join("\n") + "\n").unwrap();
        let o = run(
            &d,
            &[
                "-align", "s.fa", "-output", "o.afa", "-hmmin", "bad.hmm", "-threads", "1",
            ],
        );
        assert_dies_with(&o, msg);
    }
    // All start probabilities zero: normalizes to NaN.
    let mut zero = hmm_params_get_default_hmm_params(false);
    for l in zero.iter_mut() {
        if l.starts_with("T.START_") {
            let name = l.split('\t').next().unwrap().to_string();
            *l = format!("{name}\t0");
        }
    }
    std::fs::write(d.join("zero.hmm"), zero.join("\n") + "\n").unwrap();
    let o = run(
        &d,
        &[
            "-align", "s.fa", "-output", "o.afa", "-hmmin", "zero.hmm", "-threads", "1",
        ],
    );
    assert_dies_with(&o, "hmmparams.cpp(132) assert failed: feq(SumSTART, 1.0)");
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn align_ignores_hmmout_like_cpp() {
    let d = tmp_dir("hmmout");
    std::fs::write(d.join("s.fa"), b">a\nMKVLAAGIVALLA\n>b\nMKVLAGIVALLA\n").unwrap();
    let o = run(
        &d,
        &[
            "-align", "s.fa", "-output", "o.afa", "-hmmout", "h.hmm", "-threads", "1",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!d.join("h.hmm").exists());
    assert!(stderr(&o).contains("Option -hmmout not used"));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn randomchaintree_ignores_guidetreeout_like_cpp() {
    let d = tmp_dir("rct");
    std::fs::write(
        d.join("s.fa"),
        b">a\nMKVLAAGIVALLA\n>b\nMKVLAGIVALLA\n>c\nMKVIAAGIVLLA\n",
    )
    .unwrap();
    let o = run(
        &d,
        &[
            "-align",
            "s.fa",
            "-output",
            "o.afa",
            "-randomchaintree",
            "-guidetreeout",
            "t.nwk",
            "-threads",
            "1",
        ],
    );
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!d.join("t.nwk").exists());
    assert!(d.join("o.afa").exists());
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn misc_invalid_input_dies_cleanly() {
    let d = tmp_dir("misc");
    // FASTA ending in a label without a newline.
    std::fs::write(d.join("nonl.afa"), b">a\nMK-VL\n>b\nMKAV--\n>c").unwrap();
    let o = run(&d, &["-msastats", "nonl.afa"]);
    assert_dies_with(&o, "End-of-file or input error in FASTA label");

    // -profalign with an unaligned input.
    std::fs::write(d.join("un.afa"), b">a\nMKVLAAG\n>b\nMKV\n").unwrap();
    std::fs::write(d.join("al.afa"), b">c\nMKV-AAG\n>d\nMKVLAAG\n").unwrap();
    let o = run(
        &d,
        &[
            "-profalign",
            "un.afa",
            "-input2",
            "al.afa",
            "-output",
            "o.afa",
        ],
    );
    assert_dies_with(&o, "multisequence.cpp(144) assert failed: IsAligned()");

    // -make_substmx -minpctid without -maxpctid.
    let o = run(
        &d,
        &[
            "-make_substmx",
            "al.afa",
            "-minpctid",
            "30",
            "-output",
            "o.txt",
        ],
    );
    assert_dies_with(&o, "make_substmx.cpp(88) assert failed: optset_maxpctid");

    // -hmmdump -nt: the amino-only report fails like upstream.
    std::fs::create_dir_all(d.join("hd")).unwrap();
    let o = run(&d, &["-hmmdump", "hd/", "-nt"]);
    assert_dies_with(&o, "hmmdump.cpp(145) assert failed: feq(Sum, 1.0)");
    std::fs::remove_dir_all(&d).unwrap();
}
