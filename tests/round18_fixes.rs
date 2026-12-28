//! Round-18 regression tests.

use std::path::PathBuf;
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
        assert!(!String::from_utf8_lossy(&o.stderr).contains("not used"), "{cmd}");
    }
}
