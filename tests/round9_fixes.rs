//! Round-9 regression tests: option and input checks that used to panic
//! now die with upstream's assert text (D140, D141), log-only output stays
//! off stdout, C-style "nan" in logs, and EFA text before the first '>'
//! of an MSA is not checked for non-ASCII bytes.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r9_{name}_{}", std::process::id()));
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

const EFA: &str = "<m0\n>a\nAC-D\n>b\nACGD\n<m1\n>a\nA-CD\n>b\nACGD\n";

#[test]
fn efa_bestcols_max_gap_fract_range() {
    let d = tmp_dir("bestcols");
    std::fs::write(d.join("in.efa"), EFA).unwrap();
    for v in ["2", "-0.1", "nan", "inf", "-inf"] {
        assert_rejected(
            &d,
            &[
                "-efa_bestcols",
                "in.efa",
                "-output",
                "o.afa",
                "-max_gap_fract",
                v,
            ],
            "efabestcols.cpp(17) assert failed: MaxGapFract >= 0 && MaxGapFract <= 1.0",
        );
    }
    for v in ["0", "1"] {
        let o = run(
            &d,
            &[
                "-efa_bestcols",
                "in.efa",
                "-output",
                "o.afa",
                "-max_gap_fract",
                v,
            ],
        );
        assert!(o.status.success(), "{v}: {}", stderr(&o));
    }
}

#[test]
fn m3ensemble_replicates_and_n() {
    let d = tmp_dir("m3ens");
    let fa = repo_path("muscle/test_data/fa/BB11001");
    for r in ["0", "2147483648", "4294967295"] {
        assert_rejected(
            &d,
            &["-m3ensemble", &fa, "-output", "o.efa", "-replicates", r],
            "cmd_m3ensemble.cpp(40) assert failed: Replicates > 0",
        );
    }
    assert_rejected(
        &d,
        &["-m3ensemble", &fa, "-output", "o.efa", "-n", "3"],
        "cmd_m3ensemble.cpp(12) assert failed: !optset_n",
    );
}

#[test]
fn newbench_selectpfams_malformed_tsv() {
    let d = tmp_dir("pfams");
    let cases: [(&str, &str); 6] = [
        (
            "U1\tS1\tPF1\t1\t50\n",
            "(150) assert failed: SIZE(Fields) == 6",
        ),
        ("U1\tS1\tPF1\t60\t50\t100\n", "(158) assert failed: Lo < Hi"),
        ("U1\tS1\tPF1\t1\t150\t100\n", "(159) assert failed: Hi <= L"),
        (
            "U1\tS1\tPF1\t1\t50\t100\nU1\tS2\tPF2\t60\t90\t100\n",
            "(165) assert failed: iter->second == Sp",
        ),
        (
            "U1\tS1\tPF1\t1\t50\t100\nU1\tS1\tPF2\t60\t90\t110\n",
            "(934) assert failed: L2 == L",
        ),
        ("U1\tS1\tPF1\t0\t95\t100\n", "(942) assert failed: Lo > 0"),
    ];
    for (i, (tsv, msg)) in cases.iter().enumerate() {
        let f = format!("t{i}.tsv");
        std::fs::write(d.join(&f), tsv).unwrap();
        assert_rejected(
            &d,
            &["-newbench_selectpfams", &f, "-output", "o.tsv"],
            &format!("cmd_newbench_selectpfams.cpp{msg}"),
        );
    }
    std::fs::write(d.join("ok.tsv"), "U1\tS1\tPF1\t5\t95\t100\n").unwrap();
    let o = run(&d, &["-newbench_selectpfams", "ok.tsv", "-output", "o.tsv"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        std::fs::read_to_string(d.join("o.tsv")).unwrap(),
        "U1\tS1\t100\t1\tPF1\t5\t95\n"
    );
}

#[test]
fn swsimple2_score_goes_to_log_only() {
    let d = tmp_dir("swsimple2");
    let o = run(&d, &["-swsimple2", "x", "-log", "sw.log"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(o.stdout.is_empty());
    assert!(!stderr(&o).contains("Score"));
    let log = std::fs::read_to_string(d.join("sw.log")).unwrap();
    assert!(log.contains("Score 9.81 path=MMMM\n"), "{log}");
}

#[test]
fn nan_max_gap_fract_printed_as_c_nan() {
    let d = tmp_dir("nan");
    let aln = repo_path("muscle/test_data/ref_alns/BB11001");
    let o = run(
        &d,
        &[
            "-strip_gappy_rows",
            &aln,
            "-output",
            "o.afa",
            "-max_gap_fract",
            "nan",
        ],
    );
    let e = stderr(&o);
    assert!(o.status.success(), "{e}");
    assert!(e.contains("max gaps nan\n"), "{e}");
    assert!(!e.contains("NaN"), "{e}");
    assert_rejected(
        &d,
        &[
            "-make_a2m",
            &aln,
            "-output",
            "o.a2m",
            "-max_gap_fract",
            "nan",
        ],
        "make_a2m.cpp(38) assert failed: MatchCount > 0",
    );
    let e = stderr(&run(
        &d,
        &[
            "-make_a2m",
            &aln,
            "-output",
            "o.a2m",
            "-max_gap_fract",
            "nan",
        ],
    ));
    assert!(e.contains("0 match cols (0.0%), maxgapfract nan\n"), "{e}");
}

#[test]
fn efa_text_before_first_label_not_checked() {
    let d = tmp_dir("precomment");
    std::fs::write(
        d.join("pre.efa"),
        "<m1\ncomment caf\u{e9}\n>a\nMKV-LA\n>b\nMK-ALA\n<m2\n>a\nMKVL-A\n>b\nMK-ALA\n",
    )
    .unwrap();
    let o = run(&d, &["-efa_bestcols", "pre.efa", "-output", "o.afa"]);
    assert!(o.status.success(), "{}", stderr(&o));
    // Residue rows are still checked.
    std::fs::write(
        d.join("bad.efa"),
        "<m1\n>a\nMKV-L\u{e9}\n>b\nMK-ALA\n<m2\n>a\nMKVL-A\n>b\nMK-ALA\n",
    )
    .unwrap();
    assert_rejected(
        &d,
        &["-efa_bestcols", "bad.efa", "-output", "o.afa"],
        "Invalid non-ASCII byte 0xc3 in sequence >a",
    );
}

#[test]
fn newbench_pfamgroups_bad_input_dies() {
    let d = tmp_dir("pfamgroups");
    let fa = repo_path("muscle/test_data/fa/BB11001");
    assert_rejected(
        &d,
        &[
            "-newbench_pfamgroups",
            "nosuch.tsv",
            "-input",
            &fa,
            "-output",
            "pg",
        ],
        "Cannot open nosuch.tsv",
    );
    std::fs::write(d.join("xx.tsv"), "U1\tS1\t100\t1\tXX1\t5\t95\n").unwrap();
    assert_rejected(
        &d,
        &[
            "-newbench_pfamgroups",
            "xx.tsv",
            "-input",
            &fa,
            "-output",
            "pg",
        ],
        "cmd_newbench_pfamgroups.cpp(190) assert failed: StartsWith(PF, \"PF\")",
    );
    std::fs::write(d.join("ok.tsv"), "U1\tS1\t100\t1\tPF1\t5\t95\n").unwrap();
    std::fs::write(d.join("blocker"), "").unwrap();
    assert_rejected(
        &d,
        &[
            "-newbench_pfamgroups",
            "ok.tsv",
            "-input",
            &fa,
            "-output",
            "blocker",
        ],
        "Cannot create directory blocker/fa/",
    );
}

#[test]
fn swmasm_bad_aa_feature_dies() {
    let d = tmp_dir("masmaa");
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    // Feature 0 renamed from AA: no AA feature index.
    assert_rejected(
        &d,
        &[
            "-swmasm",
            &repo_path("tests/data/masm_no_aa.masm"),
            "-query",
            &mega,
            "-output",
            "o.txt",
            // The consensus (and its asserts) is only built for the log
            // (D150), as upstream's WriteLocalAln_MASM.
            "-log",
            "l.txt",
        ],
        "masmcol.cpp(10) assert failed: FI < SIZE(m_FreqsVec)",
    );
    // AA feature with 25 letters.
    assert_rejected(
        &d,
        &[
            "-swmasm",
            &repo_path("tests/data/masm_aa25.masm"),
            "-query",
            &mega,
            "-output",
            "o.txt",
            // The consensus (and its asserts) is only built for the log
            // (D150), as upstream's WriteLocalAln_MASM.
            "-log",
            "l.txt",
        ],
        "masmcol.cpp(12) assert failed: SIZE(Freqs) == 20",
    );
}

#[test]
fn efa_bestconf_zero_columns_dies() {
    let d = tmp_dir("bestconf0");
    std::fs::write(d.join("z.efa"), "<a\n>s1\n\n>s2\n\n<b\n>s1\n\n>s2\n\n").unwrap();
    for cmd in ["-efa_bestconf", "-efa_bestcols", "-maxcc"] {
        assert_rejected(
            &d,
            &[cmd, "z.efa", "-output", "o.afa"],
            "fasta.cpp(127) assert failed: uColCount > 0",
        );
    }
}

#[test]
fn upgma5_nan_distance_dies() {
    let d = tmp_dir("upgma5nan");
    std::fs::write(d.join("n.tsv"), "a\tb\tnan\na\tc\t0.2\nb\tc\t0.3\n").unwrap();
    for link in ["min", "max", "avg", "biased"] {
        assert_rejected(
            &d,
            &["-upgma5", "n.tsv", "-linkage", link, "-output", "t.nwk"],
            "UPGMA5::ReadDistMx, distance matrix contains NaN (line 1)",
        );
    }
    std::fs::write(
        d.join("n2.tsv"),
        "distmx\t3\n0\ta\n1\tb\n2\tc\n0\t1\tnan\n0\t2\t0.2\n1\t2\t0.3\n",
    )
    .unwrap();
    assert_rejected(
        &d,
        &["-upgma5", "n2.tsv", "-reseek", "-output", "t.nwk"],
        "UPGMA5::ReadDistMx2, distance matrix contains NaN",
    );
    // Infinite distances are still accepted.
    std::fs::write(d.join("i.tsv"), "a\tb\tinf\na\tc\t0.2\nb\tc\t0.3\n").unwrap();
    let o = run(
        &d,
        &["-upgma5", "i.tsv", "-linkage", "min", "-output", "t.nwk"],
    );
    assert!(o.status.success(), "{}", stderr(&o));
}
