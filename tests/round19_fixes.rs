//! Round-19 regression tests.

use std::path::PathBuf;
use std::process::{Command, Output};

fn case(name: &str, files: &[(&str, &[u8])]) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r19_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    for (file, text) in files {
        std::fs::write(d.join(file), text).unwrap();
    }
    d
}

fn run(d: &PathBuf, args: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
        .current_dir(d)
        .args(args.split_whitespace())
        .output()
        .unwrap()
}

fn text(d: &PathBuf, file: &str) -> String {
    std::fs::read_to_string(d.join(file)).unwrap()
}

#[test]
fn all_gap_columns_have_no_confidence() {
    let good = ">a\nMKVLAG\n>b\nMKVLAG\n";
    let bad = ">a\nMKVLAG------...\n>b\n------MKVLAG...\n";
    let efa = format!("<good1\n{good}<good2\n{good}<good3\n{good}<bad\n{bad}");
    let more = format!("<bad\n>a\nMKVLAG------.....\n>b\n------MKVLAG.....\n<good\n{good}");
    let d = case("maxcc", &[("e", efa.as_bytes()), ("m", more.as_bytes())]);
    assert!(run(&d, "-maxcc e -output o").status.success());
    assert_eq!(text(&d, "o"), good);
    assert!(run(&d, "-addconfseq m -output o").status.success());
    // The columns themselves stay.
    assert!(text(&d, "o").contains("MKVLAG------....."));
}

#[test]
fn make_substmx_treats_dot_as_gap() {
    let d = case("substmx", &[
        ("a", b">a\nMKVLA-WQE\n>b\nMKV-AHWQE\n"),
        ("b", b">a\nMKVLA.WQE\n>b\nMKV.AHWQE\n"),
        ("c", b">a\nMKVLA.kiWQE\n>b\nMKV.AH.vWQE\n"),
        ("la", b"a\n"),
        ("lb", b"b\n"),
        ("lc", b"c\n"),
    ]);
    for l in ["la", "lb", "lc"] {
        assert!(run(&d, &format!("-make_substmx {l} -output o{l}")).status.success(), "{l}");
        assert_eq!(text(&d, &format!("o{l}")), text(&d, "ola"), "{l}");
    }
    assert!(text(&d, "ola").len() > 100);
}
