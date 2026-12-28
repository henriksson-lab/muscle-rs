//! Round-17 regression tests.

use std::path::{Path, PathBuf};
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
    assert!(
        run(&d, "-transalnref r -input2 a -label r -output o")
            .status
            .success()
    );
    assert!(
        run(&d, "-transalnref ru -input2 au -label r -output ou")
            .status
            .success()
    );
    assert_eq!(text(&d, "o"), text(&d, "ou").replace('U', "T"));
}

#[test]
fn reference_without_aligned_pairs_has_zero_q_and_tc() {
    let x = b">a\nMK---\n>b\n---VL\n";
    let d = case("tc", &[("x", x), ("l", b"x\n")]);
    assert!(
        run(&d, "-qscoredir l -testdir ./ -refdir ./ -output o")
            .status
            .success()
    );
    assert!(
        text(&d, "o").contains("avgq=0.0000\tavgtc=0.0000"),
        "{}",
        text(&d, "o")
    );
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

/// Three groups of similar proteins, interleaved.
fn three_families() -> String {
    let groups = [
        "MKVLAAGIVWLLCGSTHDEFRNPQYWMKTAYIAKQRQ",
        "GGHHWWPPSSTTNNQQDDEEKKRRMMLLIIVVFFYYC",
        "PQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIK",
    ];
    let mut fa = String::new();
    for i in 0..4 {
        for (g, s) in groups.iter().enumerate() {
            let mut s = s.to_string();
            s.replace_range(i * 3..=i * 3, "A");
            fa += &format!(">g{g}_{i}\n{s}\n");
        }
    }
    fa
}

fn labels(fa: &str) -> Vec<&str> {
    fa.lines().filter(|l| l.starts_with('>')).collect()
}

#[test]
fn super4_perm_all_writes_four_files() {
    let fa = three_families();
    let d = case("perm", &[("f", fa.as_bytes())]);
    let o = run(&d, "-super4 f -perm all -output o");
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("Must be '@' in output filename"));
    assert!(
        run(&d, "-super4 f -perm all -output @.afa")
            .status
            .success()
    );
    for perm in ["none", "abc", "acb", "bca"] {
        assert!(
            run(&d, &format!("-super4 f -perm {perm} -output one"))
                .status
                .success()
        );
        assert_eq!(
            text(&d, &format!("{perm}.0.afa")),
            text(&d, "one"),
            "{perm}"
        );
        assert_eq!(labels(&text(&d, "one")).len(), 12);
    }
}

#[test]
fn input_order_applies_to_the_whole_output() {
    let fa = three_families();
    let d = case("order", &[("f", fa.as_bytes())]);
    for cmd in ["-align", "-super4", "-super5", "-super6", "-super7"] {
        let extra = if cmd == "-super7" {
            "-shrub_size 4"
        } else {
            ""
        };
        let o = run(&d, &format!("{cmd} f {extra} -input_order -output o"));
        assert!(o.status.success(), "{cmd}");
        assert_eq!(labels(&text(&d, "o")), labels(&fa), "{cmd}");
    }
}

#[test]
fn hmmout_includes_command_line_transitions() {
    let fa = three_families();
    let d = case("hmmout", &[("f", fa.as_bytes())]);
    assert!(
        run(
            &d,
            "-super5 f -m_is .06 -m_il .03 -is_is .7 -hmmout h -output a"
        )
        .status
        .success()
    );
    assert!(run(&d, "-super5 f -hmmin h -output b").status.success());
    assert!(run(&d, "-super5 f -output c").status.success());
    // Normalised: 0.06 / 1.14.
    assert!(
        text(&d, "h").contains("T.M_IS\t0.052632"),
        "{}",
        text(&d, "h")
    );
    assert_eq!(text(&d, "a"), text(&d, "b"));
}

#[test]
fn sweep_uses_defaults_for_parameters_missing_from_the_grid() {
    let r = ">a\nMKVLAAGIVWLLCG\n>b\nMKV-AAGIVW-LCG\n>c\nMRVLAAG-VWLLCG\n";
    let d = case("sweep", &[("x", r.as_bytes()), ("l", b"x\n")]);
    let fev = |grid: &str, opts: &str| {
        let o = run(
            &d,
            &format!("-sweep l -refdir ./ -gridspec {grid} {opts} -fev o"),
        );
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let text = text(&d, "o");
        let q = |l: &str| {
            l.split('\t')
                .filter(|f| f.starts_with("score="))
                .collect::<String>()
        };
        text.lines().map(q).collect::<Vec<_>>()
    };
    let both = fev("gapopen,-6,-7,-6,2/center,0.5,0.5,0.6,2", "");
    let only_gap = fev("gapopen,-6,-7,-6,2", "-center 0.5");
    assert_eq!(only_gap[0], both[0]);
    let only_center = fev("center,0.5,0.5,0.6,2", "-gapopen -6");
    assert_eq!(only_center[0], both[0]);
}

#[test]
fn kmer_counts_do_not_wrap() {
    let seq = [b'A'; 261];
    assert_eq!(
        muscle_rs::kmer_dist66_count_kmers(&seq).iter().max(),
        Some(&256)
    );
    assert_eq!(
        muscle_rs::kmer_dist33_count_kmers(&seq).iter().max(),
        Some(&259)
    );
}

#[test]
fn kimura_distance_at_93_percent_uses_double_precision() {
    // C++: (float) 1 - 0.07f is just above 0.93 in double, so the cap applies.
    for (same, len) in [(7, 100), (14, 200), (21, 300)] {
        let fract_id = (f64::from(same) / f64::from(len)) as f32;
        assert_eq!(muscle_rs::get_kimura_dist(fract_id), 10.0, "{same}/{len}");
    }
    assert_eq!(muscle_rs::get_kimura_dist(0.08), 7.19);
}

#[test]
fn efastats_ref_ignores_lower_case_columns() {
    // The lower-case half of the reference disagrees with the alignment.
    let d = case(
        "efaref",
        &[
            (
                "e",
                b"<x\n>a\nMKVLAG--\n>b\nMKVL--AG\n<y\n>a\nMKVLAG--\n>b\nMKVL--AG\n",
            ),
            ("r", b">a\nMKVLag\n>b\nMKVLag\n"),
        ],
    );
    assert!(run(&d, "-qscore_efa e -ref r -output q").status.success());
    assert!(run(&d, "-efastats e -ref r -log l").status.success());
    let log = text(&d, "l");
    let row = log.lines().find(|l| l.trim_end().ends_with(" x")).unwrap();
    let f: Vec<&str> = row.split_whitespace().rev().collect();
    assert_eq!(
        (f[1].parse::<f64>().unwrap(), f[2].parse::<f64>().unwrap()),
        (1.0, 1.0),
        "{row}"
    );
}

#[test]
fn tc_ignores_columns_with_a_single_letter() {
    let d = case(
        "tc1",
        &[
            ("t", b">a\nMKVL--\n>b\n--VLAG\n"),
            ("r", b">a\nMKVL--\n>b\nAGVL--\n"),
            ("s", b">a\nMKVLA\n>b\nMK--A\n"),
            ("u", b">a\nMKVLA-\n>b\nMK---A\n"),
        ],
    );
    let o = run(&d, "-qscore2 u -ref s");
    let all = format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    // Pairs M, K right and A wrong; V and L have no partner.
    assert!(all.contains("Q=0.6667, TC=0.6667"), "{all}");
}

#[test]
fn stratified_with_one_replicate_is_an_ensemble() {
    let fa = three_families();
    let d = case("strat1", &[("f", fa.as_bytes())]);
    assert!(
        run(&d, "-align f -stratified -replicates 1 -output o")
            .status
            .success()
    );
    assert_eq!(
        text(&d, "o").lines().filter(|l| l.starts_with('<')).count(),
        4
    );
}

#[test]
fn uclustpd_threads_do_not_change_long_sequence_clusters() {
    // Long enough for the distances of one search to run on several threads;
    // two seeds at most, so the batches of seeds are the same.
    let long = "MKVLAAGIVWLLCGSTHDEFRNPQYWMKTAYIAKQRQ".repeat(20);
    let other = "GGHHWWPPSSTTNNQQDDEEKKRRMMLLIIVVFFYYC".repeat(20);
    let mut fa = String::new();
    for i in 0..4 {
        fa += &format!(">x{i}\n{}\n>y{i}\n{}\n", &long[i..], &other[i..]);
    }
    let d = case("uclustpd", &[("f", fa.as_bytes())]);
    for t in [1, 8] {
        let o = run(
            &d,
            &format!("-uclustpd f -maxpd 0.5 -threads {t} -tsvout o{t}"),
        );
        assert!(o.status.success());
    }
    let sorted = |f: &str| {
        let mut v: Vec<String> = text(&d, f).lines().map(String::from).collect();
        v.sort();
        v
    };
    assert_eq!(sorted("o1"), sorted("o8"));
    assert_eq!(
        sorted("o1").iter().filter(|l| l.starts_with("0\t")).count(),
        4
    );
}
