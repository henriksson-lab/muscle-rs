//! Round-16 regression tests.

use std::path::PathBuf;

struct Case(PathBuf);

impl Case {
    fn new(name: &str, files: &[(&str, &str)]) -> Case {
        let d = std::env::temp_dir().join(format!("muscle_rs_r16_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        for (file, text) in files {
            std::fs::write(d.join(file), text).unwrap();
        }
        Case(d)
    }

    fn run(&self, args: &str) -> (Option<i32>, String) {
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_muscle_rs"))
            .current_dir(&self.0)
            .args(args.split_whitespace())
            .output()
            .unwrap();
        (o.status.code(), String::from_utf8_lossy(&o.stderr).into_owned())
    }

    /// Runs `args` followed by `opt o` and returns the text of file `o`.
    fn output_to(&self, args: &str, opt: &str) -> String {
        let (code, err) = self.run(&format!("{args} {opt} o"));
        assert_eq!(code, Some(0), "{args}: {err}");
        std::fs::read_to_string(self.0.join("o")).unwrap()
    }

    fn output(&self, args: &str) -> String {
        self.output_to(args, "-output")
    }

    fn dies(&self, args: &str, msg: &str) {
        let (code, err) = self.run(args);
        assert_eq!(code, Some(1), "{args}: {err}");
        assert!(err.contains(msg) && !err.contains("Internal error"), "{args}: {err}");
    }
}

fn repo(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
}

/// Twelve related DNA sequences rich in T (small fixed generator).
fn dna_family() -> String {
    let mut x = 12345u32;
    let mut next = |n: u32| {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
        (x >> 16) % n
    };
    let base: Vec<u8> = (0..70).map(|_| b"ACGTTT"[next(6) as usize]).collect();
    let mut fa = String::new();
    for i in 0..12 {
        fa += &format!(">s{i}\n");
        for &c in &base {
            match next(12) {
                0 => {}
                1 => fa.push_str("TG"),
                2 | 3 => fa.push(b"ACGT"[next(4) as usize] as char),
                _ => fa.push(c as char),
            }
        }
        fa.push('\n');
    }
    fa
}

fn to_rna(fa: &str) -> String {
    let line = |l: &str| match l.starts_with('>') {
        true => format!("{l}\n"),
        false => format!("{}\n", l.replace('T', "U")),
    };
    fa.lines().map(line).collect()
}

#[test]
fn rna_and_dna_give_the_same_distances_and_alignments() {
    let dna = dna_family();
    let c = Case::new("rna", &[("d", &dna), ("r", &to_rna(&dna))]);
    for cmd in ["-super7 F -shrub_size 4", "-super6 F -super6_maxpd1 0.4 -threads 1", "-protdists F"] {
        let d = c.output(&cmd.replace('F', "d"));
        let r = c.output(&cmd.replace('F', "r"));
        assert_eq!(r, if cmd.contains("super") { to_rna(&d) } else { d }, "{cmd}");
    }
    let d = c.output_to("-swdistmx d", "-guidetreeout");
    assert_eq!(c.output_to("-swdistmx r", "-guidetreeout"), d);
    let d = c.output_to("-uclustpd d -maxpd 0.4", "-tsvout");
    assert_eq!(c.output_to("-uclustpd r -maxpd 0.4", "-tsvout"), d);
    let d = c.output_to("-searchpd d -db d -maxpd 1", "-tsvout");
    assert!(d.lines().count() >= 12);
    assert_eq!(c.output_to("-searchpd r -db r -maxpd 1", "-tsvout"), d);
}

#[test]
fn super4_refuses_mega_input_with_several_clusters() {
    let mega = std::fs::read_to_string(repo("muscle/test_data/mega/BB11001.mega")).unwrap();
    let c = Case::new("super4mega", &[("m.mega", &mega)]);
    c.dies(
        "-super4 m.mega -super4_minea1 0.95 -output o",
        "-super4 does not support -mega, use -super7",
    );
}

#[test]
fn make_substmx_does_not_depend_on_sequence_order() {
    let (a, b) = (">a\nMKVLAAGCDEFHI\n", ">b\nMKVLSAGCDEYHI\n");
    let files = [
        ("m1", format!("{a}{b}")),
        ("m2", format!("{b}{a}")),
        ("l1", "m1\nm1\n".to_string()),
        ("l2", "m1\nm2\n".to_string()),
    ];
    let files: Vec<(&str, &str)> = files.iter().map(|(n, t)| (*n, t.as_str())).collect();
    let c = Case::new("substmx", &files);
    let (code, _) = c.run("-make_substmx l1 -output o1 -log g1");
    assert_eq!(code, Some(0));
    assert_eq!(c.run("-make_substmx l2 -output o2 -log g2").0, Some(0));
    let counts = |f: &str| -> Vec<String> {
        let text = std::fs::read_to_string(c.0.join(f)).unwrap();
        text.lines().filter(|l| l.contains("A=")).map(String::from).collect()
    };
    assert_eq!(counts("g1").len(), 20);
    assert_eq!(counts("g1"), counts("g2"));
}

#[test]
fn pprog_input_may_be_called_join1() {
    let fa = |l: &str| format!(">{l}1\nMKVLAAGCDEFHI\n>{l}2\nMKVLSAGCDEYHI\n");
    let (a, b, d) = (fa("a"), fa("b"), fa("d"));
    let c = Case::new("join1", &[("Join1", &a), ("x", &b), ("y", &d), ("l", "Join1\nx\ny\n")]);
    assert_eq!(c.output("-pprog l").matches('>').count(), 6);
}

#[test]
fn colscore_efa_needs_an_upper_case_reference_column() {
    let c = Case::new("colscore", &[("e", "<x\n>a\nMV\n>b\nMV\n"), ("r", ">a\nmv\n>b\nmv\n")]);
    c.dies("-colscore_efa e -ref r -output o", "No upper case columns in ref");
}

#[test]
fn gapped_nucleotide_alignments_are_still_nucleotide() {
    // 60% gaps, ACGT only.
    let row = |l: &str| format!(">{l}\nACGT------GGTTAC---------ACGGT-------\n");
    let msa = format!("{}{}", row("a"), row("b"));
    let mut ms = muscle_rs::MultiSequence::default();
    muscle_rs::multi_sequence_load_mfa_bytes(&mut ms, msa.as_bytes(), "x", false);
    assert!((0..200).all(|_| muscle_rs::multi_sequence_guess_is_nucleo(&ms)));
    assert!(muscle_rs::multi_sequence_is_mostly_nucleo(&ms));
    // All gaps: no evidence, protein as before.
    let mut gaps = muscle_rs::MultiSequence::default();
    muscle_rs::multi_sequence_load_mfa_bytes(&mut gaps, b">a\n---\n", "x", false);
    assert!(!muscle_rs::multi_sequence_guess_is_nucleo(&gaps));
}

#[test]
fn transaln_uses_the_most_similar_reference_row() {
    let r = ">r1\nMKVLAAGIVWLLCGSTHDEFRNPQY---\n>r2\nWWHHPPGGKKDDEEFFYYRRNNQQSSTT\n";
    let c = Case::new("transaln", &[("r", r), ("f", ">f\nWWHHPPGGKKDDEEFFYYRRNNQQSSTT\n")]);
    let out = c.output("-transaln f -ref r");
    assert!(out.ends_with(">f\nWWHHPPGGKKDDEEFFYYRRNNQQSSTT\n"), "{out}");
}

#[test]
fn eesort_ranks_by_the_best_query() {
    let q1 = ">q1\nMKVLAAGIVWLLCGSTHDEFRNPQY\n";
    let q2 = ">q2\nWWHHPPGGKKDDEEFFYYRRNNQQSSTT\n";
    let db = ">d1\nWWHHPPGGKKDDEEFFYYRRNNQSSTT\n>d2\nMKVLAAGIVWLLCGSTHDEFRNPY\n";
    let (a, b) = (format!("{q1}{q2}"), format!("{q2}{q1}"));
    let c = Case::new("eesort", &[("a", &a), ("b", &b), ("db", db)]);
    let ab = c.output_to("-eesort a -db db", "-tsvout");
    assert_eq!(c.output_to("-eesort b -db db", "-tsvout"), ab);
    let ea = |l: &str| l.split('\t').next().unwrap().parse::<f64>().unwrap();
    assert!(ab.lines().all(|l| ea(l) > 0.8), "{ab}");
}

#[test]
fn muscle3_ensembles_refuse_nucleotides() {
    let c = Case::new("m3nt", &[("d", &dna_family())]);
    for cmd in ["-m3ensemble", "-m3select", "-muscle3"] {
        c.dies(&format!("{cmd} d -output o"), "assert failed: !IsNucleo");
    }
}

#[test]
fn blosum_tables_match_their_gap_parameters_scale() {
    // Diagonals grow slowly from BLOSUM62 to BLOSUM90; doubled tables do not.
    let mean = |pct| -> f32 {
        let m = muscle_rs::get_subst_mx_letter_blosum(pct);
        (0..20).map(|i| m[i][i]).sum::<f32>() / 20.0
    };
    assert!(mean(62) < mean(70) && mean(70) < mean(80) && mean(80) < mean(90));
    assert!(mean(90) < 1.25 * mean(62));
}

#[test]
fn bench_sample_can_take_any_set() {
    let mut all = muscle_rs::Bench::default();
    for i in 0..6 {
        all.ref_names.push(format!("r{i}"));
        all.refs.push(Default::default());
        all.inputs.push(Default::default());
    }
    let mut seen = std::collections::BTreeSet::new();
    for _ in 0..100 {
        let mut sample = muscle_rs::Bench::default();
        muscle_rs::bench_from_sample(&mut sample, &all, 34);
        assert_eq!(sample.ref_names.len(), 2);
        seen.extend(sample.ref_names);
    }
    assert_eq!(seen.len(), 6);
}
