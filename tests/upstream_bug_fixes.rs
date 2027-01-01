//! Regression tests for upstream bugs that were fixed after the audit rounds;
//! see the entries in UPSTREAM_BUGS.md.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn case(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_ubf_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    for (file, text) in files {
        std::fs::write(d.join(file), text).unwrap();
    }
    d
}

/// Runs a command that must succeed.
fn run(d: &Path, args: &str) -> Output {
    let o = Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
        .current_dir(d)
        .args(args.split_whitespace())
        .output()
        .unwrap();
    let e = String::from_utf8_lossy(&o.stderr);
    assert_eq!(o.status.code(), Some(0), "{args}: {e}");
    o
}

fn text(d: &Path, file: &str) -> String {
    std::fs::read_to_string(d.join(file)).unwrap()
}

/// (label, aligned sequence), in the order of the file.
fn rows(fasta: &str) -> Vec<(String, String)> {
    fasta
        .split('>')
        .skip(1)
        .map(|r| {
            let (label, seq) = r.split_once('\n').unwrap();
            (label.to_string(), seq.replace('\n', ""))
        })
        .collect()
}

/// The `name=...` paths in a log, without repeats.
fn paths(log: &str, name: &str) -> Vec<String> {
    let mut v: Vec<String> = log
        .lines()
        .filter_map(|l| l.strip_prefix(name)?.strip_prefix('='))
        .map(str::to_string)
        .collect();
    v.sort();
    v.dedup();
    v
}

/// MUSCLE-B036
#[test]
fn hmmdump_nt_writes_a_nucleotide_report() {
    let d = case("hmmdump", &[]);
    run(&d, "-hmmdump ./ -nt");
    let report = text(&d, "params_report2.txt");
    for s in [
        "const float InsProbs[4] =\n\t{\n\t0.25,\t// A\n\t0.25,\t// C\n\t0.25,\t// G\n\t0.25,\t// T\n\t};",
        "const float EmitProbs[4][4] =",
        "/* C */ {  0.043651 0.11905 0.043651 0.043651 } // C",
        "const float InsScores[4] =",
        "const float EmitScores[4][4] =",
    ] {
        assert!(report.contains(s), "{s}\n{report}");
    }
    for file in ["hmm.tsv", "hmm2.tsv", "hmm3.tsv", "sa.hmm"] {
        assert!(text(&d, file).starts_with("HMM\tnt\n"), "{file}");
    }
}

/// MUSCLE-B043
#[test]
fn sequences_shorter_than_a_word_are_aligned() {
    let seqs = [
        ("a", "MKKLKKHPDFPKKPLTPYFRFFMEKRAKYAKLHPEMSNLDLTKILSKKY"),
        ("b", "MKLKKHPDFPKRPLTPYIRFFMEKRAKYAKLHPEMSNLDLTKILSKRY"),
        ("four", "MKVL"),
        ("two", "MK"),
        ("one", "K"),
    ];
    let fasta: String = seqs.iter().map(|(l, s)| format!(">{l}\n{s}\n")).collect();
    let d = case("short", &[("in.fa", &fasta), ("two.fa", ">a\nMK\n>b\nK\n")]);
    for args in [
        "-muscle3 in.fa -kmerdist 66",
        "-muscle3 in.fa -kmerdist 33",
        "-muscle3 in.fa -treeiters 0",
        "-m3select in.fa -replicates 2",
    ] {
        run(&d, &format!("{args} -output o.afa"));
        let mut out = rows(&text(&d, "o.afa"));
        assert!(out.iter().all(|(_, s)| s.len() == out[0].1.len()), "{args}");
        for (_, s) in &mut out {
            s.retain(|c| c != '-');
        }
        out.sort();
        let mut expected = seqs.map(|(l, s)| (l.to_string(), s.to_string()));
        expected.sort();
        assert_eq!(out, expected, "{args}");
    }
    run(&d, "-muscle3 two.fa -output o.afa");
    assert_eq!(rows(&text(&d, "o.afa")).len(), 2);
}

/// MUSCLE-B043: a sequence without words gets the largest distance, 3.
#[test]
fn distance_of_sequences_shorter_than_a_word() {
    use muscle_rs::*;
    let labels = ["a", "b", "c", "d"].map(str::to_string);
    let seqs = ["MKVLAWMKVL", "MK", "MK", "MKVLAWMKVL"].map(str::to_string);
    let mut ms = MultiSequence::default();
    multi_sequence_from_strings(&mut ms, &labels, &seqs);
    for mx in [kmer_dist33_get_dist_mx(&ms), kmer_dist66_get_dist_mx(&ms)] {
        assert_eq!(
            mx,
            [
                [0.0, 3.0, 3.0, 0.0],
                [3.0, 0.0, 3.0, 3.0],
                [3.0, 3.0, 0.0, 3.0],
                [0.0, 3.0, 3.0, 0.0]
            ]
        );
    }
}

/// MUSCLE-B053
#[test]
fn replace_keeps_the_rest_of_the_string() {
    let mut s = "abcXYZdefXYZ".to_string();
    assert!(muscle_rs::replace(&mut s, "XYZ", "12"));
    assert_eq!(s, "abc12defXYZ");
    assert!(!muscle_rs::replace(&mut s, "xyz", "12"));
    assert_eq!(s, "abc12defXYZ");
}

/// MUSCLE-B059 and MUSCLE-B060: groups without sequences have no columns.
#[test]
fn m3refine_and_m3select_with_one_or_two_sequences() {
    let two = ">a\nMK-VW\n>b\nMKAVW\n";
    let d = case("m3two", &[("two.afa", two), ("one.afa", ">a\nMK-VW\n")]);
    run(&d, "-m3refine two.afa -log l");
    assert_eq!(paths(&text(&d, "l"), "Path01"), ["DDDD"]);
    assert_eq!(paths(&text(&d, "l"), "Path02"), ["MMIMM"]);
    assert_eq!(paths(&text(&d, "l"), "Path12"), ["IIIII"]);
    run(&d, "-m3refine one.afa -log l");
    assert_eq!(paths(&text(&d, "l"), "Path01"), ["DDDD"]);
    assert_eq!(paths(&text(&d, "l"), "Path12"), [""]);

    run(&d, "-m3select two.afa -replicates 2 -output o.afa");
    assert_eq!(rows(&text(&d, "o.afa")).len(), 2);
    run(&d, "-m3select one.afa -output o.afa");
    assert_eq!(text(&d, "o.afa"), ">a\nMKVW\n");
}

/// MUSCLE-B071: a group of all-gap rows is aligned to gaps only.
#[test]
fn m3refine_with_all_gap_rows() {
    let msa = ">a\nMK-VW\n>gaps\n-----\n>c\nMKAVW\n";
    let d = case(
        "m3gaps",
        &[("in.afa", msa), ("gaps.afa", ">a\n--\n>b\n--\n")],
    );
    run(&d, "-m3refine in.afa -log l");
    assert_eq!(paths(&text(&d, "l"), "Path01"), ["DDDD"]);
    assert_eq!(paths(&text(&d, "l"), "Path02"), ["MMIMM"]);
    assert_eq!(paths(&text(&d, "l"), "Path12"), ["IIIII"]);
    run(&d, "-m3refine gaps.afa -log l");
    let input = format!(
        "{}/upstream-bugs/inputs/m3refine_gaprow.afa",
        env!("CARGO_MANIFEST_DIR")
    );
    run(&d, &format!("-m3refine {input}"));
}

/// MUSCLE-B102
#[test]
fn addconfseq_does_not_repeat_a_label() {
    let msa = ">a\nMK--A\n>b\nMKV-A\n";
    let d = case("conf", &[("1.efa", &format!("<m\n{msa}<n\n{msa}"))]);
    let labels = |file: &str| -> Vec<String> {
        let t = text(&d, file);
        let first = &t[..t.find("\n<").unwrap()];
        rows(first).into_iter().map(|(label, _)| label).collect()
    };
    run(&d, "-addconfseq 1.efa -output 2.efa");
    assert_eq!(labels("2.efa"), ["_conf_", "_conf_2", "a", "b"]);
    let o = run(&d, "-addconfseq 2.efa -output 3.efa");
    assert!(String::from_utf8_lossy(&o.stderr).contains("already has a sequence >_conf_,"));
    let renamed = ["_conf_ dupelabel1", "_conf_2 dupelabel1"];
    assert_eq!(labels("3.efa")[..2], renamed);
    assert_eq!(labels("3.efa")[2..], labels("2.efa"));
    run(&d, "-efastats 3.efa");
    run(&d, "-addconfseq 2.efa -confseq1 -output 3.efa");
    assert_eq!(labels("3.efa")[..2], ["_conf_ dupelabel1", "_conf_"]);
    run(&d, "-addconfseq 2.efa -label c -output 3.efa");
    assert_eq!(labels("3.efa")[..3], ["c", "c2", "_conf_"]);
}

/// MUSCLE-B157: as in the other scoring commands, reference columns with more
/// gaps than `-max_gap_fract` do not count as aligned.
#[test]
fn cmp_ref_msas_honours_max_gap_fract() {
    // Gaps per column: 0, 1/4, 1/2, 0.
    let msa = ">a\nMK-W\n>b\nMKVW\n>c\nMKVW\n>d\nM--W\n";
    let d = case("cmpref", &[("t", msa), ("r", msa)]);
    let compared = |args: &str| -> String {
        let o = run(&d, &format!("-cmp_ref_msas t -ref r {args}"));
        let e = String::from_utf8_lossy(&o.stderr).into_owned();
        let i = e.find("cols=").unwrap();
        e[i..].lines().next().unwrap().to_string()
    };
    for (args, expected) in [
        ("", "cols=4 Q=1.0000"),
        ("-max_gap_fract 1", "cols=4 Q=1.0000"),
        ("-max_gap_fract 0.5", "cols=4 Q=1.0000"),
        ("-max_gap_fract 0.25", "cols=3 Q=1.0000"),
        ("-max_gap_fract 0", "cols=2 Q=1.0000"),
    ] {
        assert_eq!(compared(args), expected, "{args}");
    }
}

/// MUSCLE-B058: the only pair of sequences of two profiles with one sequence
/// each has equal indexes, and is a valid one.
#[test]
fn profiles_with_one_sequence_have_a_pair() {
    let d = case(
        "paircount",
        &[
            ("fa", ">a\nMKVLAWGHT\n>b\nMKVLAGHT\n>c\nMKLAWGHST\n>d\nMKLAWGHS\n"),
            ("t", "((a:0.1,b:0.2):0.3,(c:0.4,d:0.5):0.6);\n"),
        ],
    );
    run(&d, "-pprog_tree fa -guidetreein t -paircount 1 -output o");
    let mut aligned = rows(&text(&d, "o"));
    aligned.sort();
    let residues: Vec<String> = aligned.iter().map(|(_, s)| s.replace('-', "")).collect();
    assert_eq!(residues, ["MKVLAWGHT", "MKVLAGHT", "MKLAWGHST", "MKLAWGHS"]);
}
