//! Round-18 regression tests.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn case(name: &str, files: &[(&str, &[u8])]) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r18_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    for (file, text) in files {
        std::fs::write(d.join(file), text).unwrap();
    }
    d
}

fn run(d: &Path, args: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
        .current_dir(d)
        .args(args.split_whitespace())
        .output()
        .unwrap()
}

fn text(d: &Path, file: &str) -> String {
    std::fs::read_to_string(d.join(file)).unwrap()
}

#[test]
fn input_order_holds_for_identical_sequences() {
    let (a, b) = ("MKVLAAGIVWLLCGSTHDEF", "MKVLSAGIVWCLCGTTHDEF");
    let fa = format!(">A\n{a}\n>B\n{b}\n>C\nMKILAAGWLLCGSTHDEY\n>D\n{a}\n>E\n{b}\n");
    let d = case("order", &[("f", fa.as_bytes())]);
    for cmd in ["-align", "-super4", "-super5", "-super6"] {
        let o = run(&d, &format!("{cmd} f -input_order -output o"));
        assert!(o.status.success(), "{cmd}");
        let out = text(&d, "o");
        let labels: String = out.lines().filter_map(|l| l.strip_prefix('>')).collect();
        assert_eq!(labels, "ABCDE", "{cmd}");
        assert!(
            !String::from_utf8_lossy(&o.stderr).contains("not used"),
            "{cmd}"
        );
    }
}

#[test]
fn eacluster_early_stop_is_computed_in_double() {
    // At -minea 0.3 upstream's `BestEA < MinEA - 0.3` is `0 < 1.2e-8`; in f32
    // it was `0 < 0`. Upstream finds 25 clusters, 24 with U239 fixed.
    let d = case("minea", &[]);
    let fa = format!(
        "{}/tests/data/eacluster_minea03.fa",
        env!("CARGO_MANIFEST_DIR")
    );
    assert!(
        run(
            &d,
            &format!("-eacluster {fa} -minea 0.3 -output c@.afa -threads 1")
        )
        .status
        .success()
    );
    assert_eq!(std::fs::read_dir(&d).unwrap().count(), 24);
}

fn dots(s: &str) -> String {
    s.lines().map(|l| if l.starts_with('>') { l.to_string() } else { l.replace('-', ".") } + "\n").collect()
}

#[test]
fn dot_and_dash_gaps_align_alike() {
    let a = ">a\nMKVL--AGIVWL\n>b\nMKILSTAG--WL\n";
    let b = ">c\nMKV-LSTAGWL\n>d\nMRVQL--AGWL\n";
    let d = case(
        "dots",
        &[
            ("a", a.as_bytes()),
            ("b", b.as_bytes()),
            ("a.dot", dots(a).as_bytes()),
            ("b.dot", dots(b).as_bytes()),
            ("l", b"a\nb\n"),
            ("l.dot", b"a.dot\nb.dot\n"),
        ],
    );
    assert!(
        run(&d, "-profalign a -input2 b -output o1")
            .status
            .success()
    );
    assert!(
        run(&d, "-profalign a.dot -input2 b.dot -output o2")
            .status
            .success()
    );
    assert_eq!(dots(&text(&d, "o1")), dots(&text(&d, "o2")));
    assert!(run(&d, "-pprog l -output p1").status.success());
    assert!(run(&d, "-pprog l.dot -output p2").status.success());
    assert_eq!(dots(&text(&d, "p1")), dots(&text(&d, "p2")));
}

#[test]
fn jalview_features_have_defined_types_and_positions() {
    let d = case("jalview", &[
        ("e", b"<x.0\n>a\nMKLVW\n>b\nMKLVW\n<x.1\n>a\nM-KLVW\n>b\n-MKLVW\n<x.2\n>a\nM-KLVW\n>b\n-MKLVW\n"),
        ("r", b">a\nMKLVW\n>b\nMKLVW\n"),
    ]);
    assert!(
        run(&d, "-letterconf e -ref r -output o -jalview j -html h")
            .status
            .success()
    );
    let jv = text(&d, "j");
    let rows: Vec<&str> = jv.lines().filter(|l| l.starts_with('-')).collect();
    assert_eq!(
        rows[..2],
        ["-\ta\t0\t1\t1\tLC3", "-\ta\t0\t2\t5\tLC9"],
        "{jv}"
    );
}

#[test]
fn letterconf_html_shows_dot_gaps_as_gaps() {
    let d = case(
        "html",
        &[
            (
                "e",
                b"<x.0\n>a\nMK-LVW\n>b\nMKALVW\n<x.1\n>a\nM-KLVW\n>b\nMKALVW\n",
            ),
            ("r", b">a\nMK.LVW\n>b\nMKALVW\n"),
        ],
    );
    assert!(
        run(&d, "-letterconf e -ref r -output o -html h")
            .status
            .success()
    );
    assert!(text(&d, "h").contains("<span class=\"StyleG\">.</span>"));
}

#[test]
fn small_upstream_bugs_of_round_18() {
    let d = case(
        "small",
        &[
            ("s", b">a\nMK..\n>b\nMKVL\n>c\nMKVL\n"),
            ("q", b">a\nmkWWacWWkl\n>b\nmkWW--WWkl\n>c\nmkWW--WWkl\n"),
            ("t", b"((a:1,(b:1,c:1):1):1,d:1);\n"),
            ("n", b"0\ta\n1\tb\n2\tc\n3\td\n4\tn4\n5\tn5\n6\tn6\n"),
            (
                "g",
                b">a\nMKVL-----AGIVWL\n>b\nMK.......AGIVWL\n>c\nMKVL-----AG--WL\n",
            ),
            ("u", b">a\nMKVLAGIVWL\n>b\nMKAGIVWL\n>c\nMKVLAGWL\n"),
        ],
    );
    assert!(
        run(&d, "-strip_gappy s -max_gap_fract_row 0.3 -output o")
            .status
            .success()
    );
    assert!(!text(&d, "o").contains(">a"));
    assert!(
        run(&d, "-squeeze_inserts q -max_gap_fract 0.5 -output o")
            .status
            .success()
    );
    assert_eq!(text(&d, "o").lines().nth(1), Some("MKWWacWWKL"));
    assert!(
        run(&d, "-tree_subset_nodes t -nodes n -output o1")
            .status
            .success()
    );
    assert!(
        run(&d, "-tree_subset_nodes t -nodes n -right -output o2")
            .status
            .success()
    );
    assert_ne!(text(&d, "o1"), text(&d, "o2"));
    for cmd in ["-muscle3", "-protdists"] {
        assert!(run(&d, &format!("{cmd} g -output o1")).status.success());
        assert!(run(&d, &format!("{cmd} u -output o2")).status.success());
        assert_eq!(text(&d, "o1"), text(&d, "o2"), "{cmd}");
    }
}
