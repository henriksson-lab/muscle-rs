//! Round-17 regression tests.

use std::path::PathBuf;
use std::process::{Command, Output};

fn case(name: &str, files: &[(&str, &[u8])]) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r17_{name}_{}", std::process::id()));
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
fn transaln_prefers_a_full_length_row_to_a_matching_fragment() {
    let full = "MKVLAAGIVWLLCGSTHDEFRNPQYWMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ";
    // A row that matches 20 letters exactly, and the full row with changes.
    let frag = format!("{}{}{}", "-".repeat(20), &full[20..40], "-".repeat(19));
    let homolog = full.replace('K', "R").replace('I', "V");
    let r = format!(">frag\n{frag}\n>full\n{homolog}\n");
    let f = format!(">new\n{full}\n");
    let d = case("transaln", &[("r", r.as_bytes()), ("f", f.as_bytes())]);
    assert!(run(&d, "-transaln f -ref r -output o").status.success());
    assert!(text(&d, "o").ends_with(&f), "{}", text(&d, "o"));
}

#[cfg(all(unix, feature = "cli-bin"))]
#[test]
fn label_arguments_may_be_any_bytes() {
    use std::os::unix::ffi::OsStrExt;
    let afa = b">x\nMKV-L\n>caf\xe9\nMK-AL\n";
    let d = case("argv", &[("a", afa)]);
    let o = Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
        .current_dir(&d)
        .args(["-make_a2m_refseq", "a", "-output", "o", "-label"])
        .arg(std::ffi::OsStr::from_bytes(b"caf\xe9"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let out = std::fs::read(d.join("o")).unwrap();
    assert!(out.windows(5).any(|w| w == b">caf\xe9"));
}

#[test]
fn raw_bytes_count_once_in_padding() {
    let label = muscle_rs::bytes_to_text(b"caf\xe9").into_owned();
    assert_eq!(muscle_rs::c_fmt_s(&label, 6, 6), format!("  {label}"));
}

#[test]
fn transalnref_aligns_rna_as_dna() {
    let r = b">r\nTTGACTTACGGTTATCTGATTCA\n>s\nTTGACTTACGGTTATCTGATTCA\n";
    let a = b">n\nTTGATTACGGTCATCTTGATTCA\n";
    let u = |s: &[u8]| String::from_utf8_lossy(s).replace('T', "U").into_bytes();
    let d = case("taref", &[("r", r), ("a", a), ("ru", &u(r)), ("au", &u(a))]);
    assert!(run(&d, "-transalnref r -input2 a -label r -output o").status.success());
    assert!(run(&d, "-transalnref ru -input2 au -label r -output ou").status.success());
    assert_eq!(text(&d, "o"), text(&d, "ou").replace('U', "T"));
}

#[test]
fn reference_without_aligned_pairs_has_zero_q_and_tc() {
    let x = b">a\nMK---\n>b\n---VL\n";
    let d = case("tc", &[("x", x), ("l", b"x\n")]);
    assert!(run(&d, "-qscoredir l -testdir ./ -refdir ./ -output o").status.success());
    assert!(text(&d, "o").contains("avgq=0.0000\tavgtc=0.0000"), "{}", text(&d, "o"));
}

#[test]
fn muscle3_tools_refuse_nucleotides() {
    let nt = b">a\nACGTTGCAACGT\n>b\nACGTTGCTACGT\n>c\nACGATGCAACGT\n";
    let d = case("nt", &[("n", nt), ("l", b"n\n")]);
    for args in [
        "-m3refine n -output o",
        "-profprof3 n -input2 n -output o",
        "-bench l -refdir ./",
        "-batch l -indir ./ -outdir ./o",
    ] {
        let o = run(&d, args);
        let err = String::from_utf8_lossy(&o.stderr).into_owned();
        assert_eq!(o.status.code(), Some(1), "{args}: {err}");
        assert!(err.contains("assert failed: !IsNucleo"), "{args}: {err}");
    }
}
