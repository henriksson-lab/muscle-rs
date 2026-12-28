//! Round-13 regression tests: options upstream reads that were ignored
//! (`-mustang_core -max_gap_fract`, `-build_prof3`/`-profprof3`
//! `-blosumparamset`, ensemble `-basename`/`-intsuffix`), "not used"
//! warnings that depend on the path taken, Mega NaN/overflow checks that
//! mirror where upstream aborts in `LOGEXP1` (D172/U170), the
//! `tracebackbitmem.cpp` assert and upstream assert text for missing
//! required options. Expected outputs were produced by upstream MUSCLE.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn tmp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r13_{name}_{}", std::process::id()));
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

fn assert_ok(o: &Output, what: &str) {
    assert_eq!(o.status.code(), Some(0), "{what}: {}", stderr(o));
}

fn assert_rejected(d: &Path, args: &[&str], msg: &str) {
    let o = run(d, args);
    let e = stderr(&o);
    assert_eq!(o.status.code(), Some(1), "{args:?}: {e}");
    assert!(e.contains("---Fatal error---"), "{args:?}: {e}");
    assert!(e.contains(msg), "{args:?}: {e}");
    assert!(!e.contains("Internal error"), "{args:?}: {e}");
}

fn assert_same_file(got: &Path, expected_rel: &str) {
    let got = std::fs::read(got).unwrap();
    let expected = std::fs::read(repo_path(expected_rel)).unwrap();
    assert!(
        got == expected,
        "{expected_rel}: output differs from upstream"
    );
}

#[test]
fn mustang_core_uses_max_gap_fract() {
    let d = tmp_dir("mustang");
    let input = repo_path("muscle/test_data/ref_alns/BB11005");
    let o = run(
        &d,
        &[
            "-mustang_core",
            &input,
            "-output",
            "o.afa",
            "-max_gap_fract",
            "0.5",
        ],
    );
    assert_ok(&o, "mustang_core");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    assert_same_file(
        &d.join("o.afa"),
        "tests/data/BB11005_mustang_core_mgf05_cpp.afa",
    );

    // Without the option the case-based squeeze gives a different result.
    let o = run(&d, &["-mustang_core", &input, "-output", "o2.afa"]);
    assert_ok(&o, "mustang_core");
    assert_ne!(
        std::fs::read(d.join("o2.afa")).unwrap(),
        std::fs::read(d.join("o.afa")).unwrap()
    );

    // Fewer than 10 aligned columns: upstream returns before reading -output.
    std::fs::write(d.join("short.afa"), ">a\nMK-LAAG\n>b\nMKVLA-G\n").unwrap();
    let o = run(&d, &["-mustang_core", "short.afa", "-output", "o3.afa"]);
    assert_ok(&o, "mustang_core short");
    assert!(
        stderr(&o).contains("Option -output not used"),
        "{}",
        stderr(&o)
    );
}

#[test]
fn build_prof3_and_profprof3_use_blosumparamset() {
    let d = tmp_dir("prof3");
    let a = repo_path("muscle/test_data/ref_alns/BB11005");
    let b = repo_path("muscle/test_data/ref_alns/BB11001");
    let o = run(
        &d,
        &[
            "-build_prof3",
            &a,
            "-output",
            "o.prof",
            "-blosumparamset",
            "1",
        ],
    );
    assert_ok(&o, "build_prof3");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    assert_same_file(
        &d.join("o.prof"),
        "tests/data/BB11005_build_prof3_bps1_cpp.prof",
    );

    let o = run(
        &d,
        &[
            "-profprof3",
            &a,
            "-input2",
            &b,
            "-output",
            "o.afa",
            "-blosumparamset",
            "2",
            "-kmerdist",
            "33",
        ],
    );
    assert_ok(&o, "profprof3");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    assert_same_file(
        &d.join("o.afa"),
        "tests/data/BB11005_BB11001_profprof3_bps2_cpp.afa",
    );
}

#[test]
fn substmx_leaves_blosum_options_unused() {
    let d = tmp_dir("substmx");
    let letters = "ACDEFGHIKLMNPQRSTVWY";
    let mut mx = format!(
        "X\t{}\n",
        letters
            .chars()
            .map(String::from)
            .collect::<Vec<_>>()
            .join("\t")
    );
    for (i, a) in letters.chars().enumerate() {
        let row: Vec<String> = (0..20)
            .map(|j| {
                if i == j {
                    "3".to_string()
                } else {
                    "-1".to_string()
                }
            })
            .collect();
        mx.push_str(&format!("{a}\t{}\n", row.join("\t")));
    }
    std::fs::write(d.join("m.substmx"), mx).unwrap();
    let a = repo_path("muscle/test_data/ref_alns/BB11005");
    let o = run(
        &d,
        &[
            "-build_prof3",
            &a,
            "-output",
            "o.prof",
            "-substmx",
            "m.substmx",
            "-gapopen",
            "-3",
            "-center",
            "0.5",
            "-blosumpct",
            "62",
            "-blosumparamset",
            "1",
        ],
    );
    assert_ok(&o, "build_prof3 -substmx");
    let e = stderr(&o);
    assert!(e.contains("Option -blosumpct not used"), "{e}");
    assert!(e.contains("Option -blosumparamset not used"), "{e}");
}

#[test]
fn input_order_unused_for_one_unique_sequence() {
    let d = tmp_dir("inputorder");
    std::fs::write(d.join("one.fa"), ">a\nMKVLAAGIVG\n").unwrap();
    for cmd in ["-align", "-super4", "-super6", "-super7"] {
        let o = run(&d, &[cmd, "one.fa", "-output", "o.afa", "-input_order"]);
        assert_ok(&o, cmd);
        assert!(
            stderr(&o).contains("Option -input_order not used"),
            "{cmd}: {}",
            stderr(&o)
        );
    }
    // Super5 sorts its (one-row) result and so reads it.
    let o = run(
        &d,
        &["-super5", "one.fa", "-output", "o.afa", "-input_order"],
    );
    assert_ok(&o, "-super5");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    // -uclust on one sequence never asks for a thread count.
    let o = run(
        &d,
        &["-uclust", "one.fa", "-output", "o.fa", "-threads", "4"],
    );
    assert_ok(&o, "-uclust");
    assert!(
        stderr(&o).contains("Option -threads not used"),
        "{}",
        stderr(&o)
    );
}

#[test]
fn perturbhmm_reads_nt_only_when_iterating() {
    let d = tmp_dir("perturbhmm");
    let o = run(&d, &["-perturbhmm", "0", "-nt"]);
    assert_ok(&o, "perturbhmm 0");
    assert!(stderr(&o).contains("Option -nt not used"), "{}", stderr(&o));
    let o = run(&d, &["-perturbhmm", "2", "-nt"]);
    assert_ok(&o, "perturbhmm 2");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
}

#[test]
fn ensemble_msa_paths_use_basename_and_intsuffix() {
    let d = tmp_dir("enspaths");
    let src = repo_path("muscle/test_data/ref_alns/BB11001");
    let mut paths = String::new();
    for i in 1..=3 {
        let p = d.join(format!("m{i}.afa"));
        std::fs::copy(&src, &p).unwrap();
        paths.push_str(&format!("{}\n", p.display()));
    }
    std::fs::write(d.join("paths.txt"), paths).unwrap();
    let o = run(
        &d,
        &[
            "-addconfseq",
            "paths.txt",
            "-output",
            "o.efa",
            "-basename",
            "-intsuffix",
        ],
    );
    assert_ok(&o, "addconfseq");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    let efa = std::fs::read_to_string(d.join("o.efa")).unwrap();
    let names: Vec<&str> = efa.lines().filter(|l| l.starts_with('<')).collect();
    assert_eq!(names, ["<m1.afa.0", "<m2.afa.1", "<m3.afa.2"]);

    // An empty list warns and does not read the options (as upstream).
    std::fs::write(d.join("empty.txt"), "").unwrap();
    let o = run(
        &d,
        &["-fa2efa", "empty.txt", "-output", "e.efa", "-basename"],
    );
    assert_ok(&o, "fa2efa empty");
    let e = stderr(&o);
    assert!(e.contains("WARNING: Empty ensemble"), "{e}");
    assert!(e.contains("Option -basename not used"), "{e}");
}

fn bb11001_mega_lines() -> Vec<String> {
    std::fs::read_to_string(repo_path("muscle/test_data/mega/BB11001.mega"))
        .unwrap()
        .split('\n')
        .map(str::to_string)
        .collect()
}

fn set_field(line: &mut String, idx: usize, value: &str) {
    let mut f: Vec<&str> = line.split('\t').collect();
    f[idx] = value;
    *line = f.join("\t");
}

#[test]
fn mega_unused_nan_frequency_works_and_overflow_dies() {
    let d = tmp_dir("meganan13");
    let reference = d.join("ref.afa");
    let mega = repo_path("muscle/test_data/mega/BB11001.mega");
    let o = run(
        &d,
        &[
            "-align",
            &mega,
            "-output",
            reference.to_str().unwrap(),
            "-threads",
            "1",
        ],
    );
    assert_ok(&o, "valid mega");

    // Feature 1 (line 45) letter 0 (line 46, first freq) is never used by
    // BB11001's profiles: upstream runs normally, so must we.
    let mut lines = bb11001_mega_lines();
    assert!(lines[44].starts_with("1\t"), "{}", lines[44]);
    set_field(&mut lines[45], 1, "nan");
    std::fs::write(d.join("unused_nan.mega"), lines.join("\n")).unwrap();
    for cmd in ["-align", "-uclust"] {
        let o = run(
            &d,
            &[cmd, "unused_nan.mega", "-output", "o.txt", "-threads", "1"],
        );
        assert_ok(&o, cmd);
    }
    let o = run(
        &d,
        &[
            "-align",
            "unused_nan.mega",
            "-output",
            "o.afa",
            "-threads",
            "1",
        ],
    );
    assert_ok(&o, "align unused nan");
    assert_eq!(
        std::fs::read(d.join("o.afa")).unwrap(),
        std::fs::read(&reference).unwrap()
    );

    // A finite but huge weight overflows the scores; upstream aborts in
    // LOGEXP1.
    let mut lines = bb11001_mega_lines();
    set_field(&mut lines[44], 3, "1e38");
    std::fs::write(d.join("w1e38.mega"), lines.join("\n")).unwrap();
    for cmd in ["-align", "-uclust", "-eacluster"] {
        for threads in ["1", "4"] {
            assert_rejected(
                &d,
                &[cmd, "w1e38.mega", "-output", "o.txt", "-threads", threads],
                "Invalid mega file w1e38.mega, scores overflow",
            );
        }
    }
}

#[test]
fn mega2_traceback_assert_dies_with_upstream_text() {
    let d = tmp_dir("mega2tb");
    let mut lines = bb11001_mega_lines();
    set_field(&mut lines[0], 2, "2");
    let third_chain = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| l.starts_with("chain\t"))
        .nth(2)
        .unwrap()
        .0;
    lines.truncate(third_chain);
    // Huge amino-acid log-odds scores; the weights are already in them (U232).
    for line in &mut lines[24..44] {
        *line = line
            .split('\t')
            .enumerate()
            .map(|(i, f)| {
                if i < 2 {
                    f.to_string()
                } else {
                    format!("{f}e20")
                }
            })
            .collect::<Vec<_>>()
            .join("\t");
    }
    std::fs::write(d.join("two.mega"), lines.join("\n") + "\n").unwrap();
    assert_rejected(
        &d,
        &["-mega2", "two.mega", "-output", "o.afa"],
        "tracebackbitmem.cpp(37) assert failed: i > 0 && j > 0",
    );
}

#[test]
fn missing_required_options_use_upstream_assert_text() {
    let d = tmp_dir("required");
    let fa = repo_path("muscle/test_data/fa/BB11001");
    assert_rejected(
        &d,
        &["-uclustpd2", &fa],
        "uclustpd2.cpp(81) assert failed: optset_maxpd",
    );
    assert_rejected(
        &d,
        &["-searchpd", &fa, "-output", "o.tsv"],
        "searchpd.cpp(37) assert failed: optset_maxpd",
    );
    assert_rejected(
        &d,
        &["-m3ensemble", &fa],
        "cmd_m3ensemble.cpp(14) assert failed: optset_output",
    );
    assert_rejected(
        &d,
        &["-sweep", &fa],
        "sweep.cpp(123) assert failed: optset_gridspec",
    );
}

#[test]
fn savedir_writes_joins_in_super_commands() {
    let d = tmp_dir("savedir");
    let fa = repo_path("muscle/test_data/fa/BB11005");
    std::fs::create_dir_all(d.join("sd")).unwrap();
    let o = run(
        &d,
        &[
            "-super6", &fa, "-output", "o.afa", "-savedir", "sd", "-threads", "1",
        ],
    );
    assert_ok(&o, "super6 -savedir");
    assert!(!stderr(&o).contains("not used"), "{}", stderr(&o));
    for j in 0..3 {
        assert!(d.join(format!("sd/join{j}")).exists(), "join{j}");
    }
    assert!(!d.join("sd/join3").exists());
    assert_same_file(
        &d.join("sd/join2"),
        "tests/data/BB11005_super6_savedir_join2_cpp.afa",
    );

    // -align never joins through PProg: upstream reports -savedir unused.
    let o = run(
        &d,
        &[
            "-align", &fa, "-output", "a.afa", "-savedir", "sd2", "-threads", "1",
        ],
    );
    assert_ok(&o, "align -savedir");
    assert!(
        stderr(&o).contains("Option -savedir not used"),
        "{}",
        stderr(&o)
    );
}

#[test]
fn conditionally_read_options_warn_like_upstream() {
    let d = tmp_dir("condopts");
    std::fs::write(
        d.join("d4.tsv"),
        "a\tb\t0.1\na\tc\t0.4\na\td\t0.7\nb\tc\t0.3\nb\td\t0.6\nc\td\t0.5\n",
    )
    .unwrap();
    let o = run(
        &d,
        &[
            "-upgma5",
            "d4.tsv",
            "-output",
            "o.nwk",
            "-scaledist",
            "-eadist",
        ],
    );
    assert_ok(&o, "upgma5");
    let e = stderr(&o);
    assert!(e.contains("Option -eadist not used"), "{e}");
    assert!(!e.contains("Option -scaledist not used"), "{e}");

    let fa = repo_path("muscle/test_data/fa/BB11001");
    let o = run(&d, &["-eacluster", &fa, "-nt", "-amino", "-output", "e%"]);
    assert_ok(&o, "eacluster -nt -amino");
    assert!(
        stderr(&o).contains("Option -amino not used"),
        "{}",
        stderr(&o)
    );
}
