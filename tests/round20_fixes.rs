//! Round-20 regression tests.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn case(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let d = std::env::temp_dir().join(format!("muscle_rs_r20_{name}_{}", std::process::id()));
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
fn upgma5_joins_the_closest_clusters() {
    let dist = "A\tB\t1\nA\tC\t10\nB\tC\t1.5\nC\tD\t2\nA\tD\t10\nB\tD\t10\n";
    let d = case("upgma5", &[("d", dist)]);
    for (linkage, tree) in [
        ("avg", "((A:0.5,B:0.5):3.4375,(C:1,D:1):2.9375);"),
        ("max", "((A:0.5,B:0.5):4.5,(C:1,D:1):4);"),
        ("min", "(((A:0.5,B:0.5):0.25,C:0.75):0.25,D:1);"),
    ] {
        assert!(
            run(&d, &format!("-upgma5 d -linkage {linkage} -output t"))
                .status
                .success()
        );
        assert_eq!(text(&d, "t").replace('\n', ""), tree, "{linkage}");
    }
}

#[test]
fn upgma5_with_missing_or_huge_distances() {
    let missing = "A\tB\t.1\nA\tC\t.2\nB\tC\t.4\nC\tD\t.5\n";
    let huge = "A\tB\t1\nA\tC\t3e38\nB\tC\t2\nA\tD\t3e38\nB\tD\t3e38\nC\tD\t3e38\n";
    let d = case("inf", &[("missing", missing), ("huge", huge)]);
    let o = run(&d, "-upgma5 missing -output t");
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("No distance between >A and >D"));
    for linkage in ["avg", "max", "min", "biased"] {
        let o = run(&d, &format!("-upgma5 huge -linkage {linkage} -output t"));
        assert!(!String::from_utf8_lossy(&o.stderr).contains("Internal error"));
    }
}

/// `-super7` keeps upstream's guide tree (D230): Q 0.798, not 0.701.
#[test]
fn super7_guide_tree_is_upstreams() {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/muscle/test_data");
    if !Path::new(root).exists() {
        eprintln!("skipping: upstream test data unavailable");
        return;
    }
    let d = case("super7", &[]);
    let o = run(
        &d,
        &format!("-super7 {root}/fa/BB11007 -shrub_size 3 -output o"),
    );
    assert!(o.status.success());
    let o = run(&d, &format!("-qscore o -ref {root}/ref_alns/BB11007"));
    let out = [o.stdout, o.stderr].concat();
    let out = String::from_utf8_lossy(&out);
    assert!(out.contains("Q=0.798"), "{out}");
}

#[test]
fn build_restores_the_quiet_flag() {
    use muscle_rs::*;
    set_quiet(true);
    let result = Muscle::builder()
        .input_fasta(">a\nMKV\n>b\nMKV\n")
        .quiet(false)
        .build();
    assert!(result.is_ok());
    assert!(get_quiet());
    set_quiet(false);
}

/// Every join of `upgma5_run_closest` must be of a closest pair.
#[test]
fn upgma5_heights_equal_a_plain_implementation() {
    use muscle_rs::*;
    let mut state = 1u32;
    let mut random = move || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
        ((state >> 16) % 50 + 1) as f32
    };
    for n in 2..14usize {
        for linkage in ["avg", "max", "min", "biased"] {
            let mut mx = vec![vec![0.0f32; n]; n];
            for i in 0..n {
                for j in 0..i {
                    mx[i][j] = random();
                    mx[j][i] = mx[i][j];
                }
            }
            let labels: Vec<String> = (0..n).map(|i| format!("s{i}")).collect();
            let mut u = UPGMA5::default();
            upgma5_init(&mut u, &labels, &mx);
            let mut tree = Tree::default();
            upgma5_run_closest(&mut u, linkage, &mut tree);

            // Ties can be joined in either order, so compare only the matrices
            // without any; check the others for negative branches below.
            let mut active: Vec<usize> = (0..n).collect();
            let (mut total, mut tie) = (0.0f32, false);
            let mut height = vec![0.0f32; n];
            while active.len() > 1 {
                let mut best = (f32::MAX, 0, 0);
                for (a, &i) in active.iter().enumerate() {
                    for &j in &active[..a] {
                        tie |= mx[i][j] == best.0;
                        if mx[i][j] < best.0 {
                            best = (mx[i][j], j, i);
                        }
                    }
                }
                let (d, l, r) = best;
                total += (d / 2.0 - height[l]) + (d / 2.0 - height[r]);
                height[l] = d / 2.0;
                active.retain(|&k| k != r);
                for &k in active.iter().filter(|&&k| k != l) {
                    let (x, y) = (mx[l][k], mx[r][k]);
                    let v = match linkage {
                        "avg" => (x + y) / 2.0,
                        "max" => x.max(y),
                        "min" => x.min(y),
                        _ => 0.1 * ((x + y) / 2.0) + 0.9 * x.min(y),
                    };
                    mx[l][k] = v;
                    mx[k][l] = v;
                }
            }
            let file =
                std::env::temp_dir().join(format!("muscle_rs_r20_nwk_{}", std::process::id()));
            tree_to_file_l13(&tree, file.to_str().unwrap());
            let lengths: Vec<f32> = std::fs::read_to_string(&file)
                .unwrap()
                .split(':')
                .skip(1)
                .map(|s| s.split(['\n', ',', ')']).next().unwrap().parse().unwrap())
                .collect();
            assert!(
                lengths.iter().all(|&l| l >= -1e-4),
                "n={n} {linkage} {lengths:?}"
            );
            if !tie {
                let sum: f32 = lengths.iter().sum();
                assert!((sum - total).abs() < 0.01, "n={n} {linkage} {sum} {total}");
            }
        }
    }
}

#[test]
fn one_shared_word_is_a_hit() {
    let d = case(
        "words",
        &[
            ("q", ">q\nMKWVACD\n"),
            ("db", ">d\nMKWQACF\n"),
            ("s", ">a\nMKWVACD\n>b\nMKWQACF\n>c\nACDW\n>d\nACDY\n"),
        ],
    );
    assert!(run(&d, "-usorter q -db db -log l").status.success());
    assert!(text(&d, "l").contains("1 hits"), "{}", text(&d, "l"));
    assert!(
        run(&d, "-eacluster s -minea 0.5 -output c@.afa")
            .status
            .success()
    );
    assert!(d.join("c1.afa").exists() && !d.join("c2.afa").exists());
}

#[test]
fn one_column_profile_is_aligned_without_extra_gap() {
    let d = case("nw", &[("a", ">a\nW\n"), ("b", ">b\nWFA\n>c\nVWV\n")]);
    assert!(run(&d, "-profprof3 a -input2 b -output o").status.success());
    assert_eq!(text(&d, "o"), ">a\nW--\n>b\nWFA\n>c\nVWV\n");
}

#[test]
fn a_failure_ahead_of_the_accepted_centroid_is_ignored() {
    // Only the pair of `Q` with the centroid that is not needed uses the
    // frequency `nan`.
    let mega = format!(
        "{}/tests/data/nan_one_pair.mega",
        env!("CARGO_MANIFEST_DIR")
    );
    let d = case("ahead", &[]);
    for threads in [1, 2, 8] {
        let o = run(
            &d,
            &format!("-uclust {mega} -minea 0.9 -output o{threads} -threads {threads}"),
        );
        assert!(
            o.status.success(),
            "{threads}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert!(!String::from_utf8_lossy(&o.stderr).contains("Invalid mega"));
        assert_eq!(text(&d, "o1"), text(&d, &format!("o{threads}")));
    }
}

#[test]
fn masm_train_ignores_case_on_both_sides() {
    let root = env!("CARGO_MANIFEST_DIR");
    let afa = std::fs::read_to_string(format!("{root}/upstream-bugs/inputs/masm_six_letters.afa"))
        .unwrap();
    let mega =
        std::fs::read_to_string(format!("{root}/upstream-bugs/inputs/masm_six_letters.mega"))
            .unwrap();
    let lower_afa: String = afa
        .lines()
        .map(|l| if l.starts_with('>') { l.to_string() } else { l.to_lowercase() } + "\n")
        .collect();
    let mut chains = false;
    let lower_mega: String = mega
        .lines()
        .map(|l| {
            let mut f: Vec<String> = l.split('\t').map(str::to_string).collect();
            if f[0] == "chain" {
                chains = true;
            } else if chains {
                f[2] = f[2].to_lowercase();
            }
            f.join("\t") + "\n"
        })
        .collect();
    assert_ne!(mega, lower_mega);
    let d = case(
        "masm",
        &[
            ("u.afa", &afa),
            ("l.afa", &lower_afa),
            ("u.mega", &mega),
            ("l.mega", &lower_mega),
        ],
    );
    for (a, m) in [("u", "u"), ("l", "u"), ("u", "l"), ("l", "l")] {
        let o = run(
            &d,
            &format!("-masm_train {a}.afa -input {m}.mega -output {a}{m}"),
        );
        assert!(
            o.status.success(),
            "{a}{m}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}

#[test]
fn words_with_wildcards_are_not_other_words() {
    use muscle_rs::*;
    for word in [b"XAA", b"AXA", b"AAX"] {
        assert!(kmer_dist33_seq_to_kmer(word) as usize >= DICT_SIZE_33);
    }
    assert!((kmer_dist33_seq_to_kmer(b"YYY") as usize) < DICT_SIZE_33);
}

#[test]
fn labels_are_escaped_in_html() {
    let d = case("html", &[("a", ">x<b>&y\nMKVLA\n>z\nMKVLA\n")]);
    assert!(run(&d, "-cmp_msa a -ref a -output o.html").status.success());
    let out = text(&d, "o.html");
    assert!(
        out.contains("x&lt;b&gt;&amp;y") && !out.contains("x<b>"),
        "{out}"
    );
}

#[test]
fn trimtoref_needs_a_reference() {
    let d = case("trim", &[("a", ">x\nMKV\n")]);
    for cmd in ["-trimtoref a", "-trimtoref_efa a"] {
        let o = run(&d, &format!("{cmd} -output o"));
        assert!(!o.status.success());
        assert!(String::from_utf8_lossy(&o.stderr).contains("Must set -ref"));
    }
}

#[test]
fn mega_profiles_are_found_by_label_first() {
    use muscle_rs::*;
    let mega = std::fs::read_to_string(format!(
        "{}/upstream-bugs/inputs/masm_six_letters.mega",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    // The first chain again under another label, with other letters in the
    // second feature if there is one (else the profiles are equal anyway).
    let d = case("label", &[("m.mega", &mega)]);
    mega_from_file(d.join("m.mega").to_str().unwrap());
    let (label, seq) = {
        let state = MEGA_STATE.lock().unwrap();
        (state.labels[0].clone(), state.seqs[0].clone())
    };
    {
        let mut state = MEGA_STATE.lock().unwrap();
        let mut other = state.profiles[0].clone();
        other[0][0] = 7;
        let index = state.profiles.len() as uint;
        state.profiles.push(other);
        state.seqs.push(seq.clone());
        state.labels.push("other".to_string());
        state.label_to_idx.insert("other".to_string(), index);
        state.seq_to_idx.insert(seq.clone(), index);
    }
    let first = mega_get_profile_of_row(&label, &seq.to_lowercase()).unwrap();
    let other = mega_get_profile_of_row("other", &seq).unwrap();
    assert_ne!(first, other);
    assert_eq!(mega_get_profile_of_row("unknown", &seq).unwrap(), other);
    assert!(mega_get_profile_of_row(&label, "MKV").is_none());
}

#[test]
fn sequences_of_masked_words_are_aligned() {
    let d = case(
        "masked",
        &[("a", ">a\nCNXXXNHXX\n>b\nCNAAANHWW\n>c\nCNAAKNHWW\n")],
    );
    let o = run(&d, "-muscle3 a -kmerdist 33 -output o");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn swdistmx_reports_the_scaling_once() {
    let d = case(
        "sw",
        &[("a", ">a\nMKVLAAGIW\n>b\nMKILAAGIW\n>c\nMRVLSAGLW\n")],
    );
    assert!(
        run(&d, "-swdistmx a -log l -guidetreeout t")
            .status
            .success()
    );
    assert_eq!(text(&d, "l").matches("Re-scaling").count(), 1);
}

/// Every command that joins profiles checks the result, as upstream's
/// `PProg::AlignAndJoin`; the lists are read as upstream does.
#[test]
fn pprog_lists_are_read_literally() {
    let d = case(
        "lists",
        &[
            ("a.fa", ">a\nMKVLAAGIW\n"),
            ("b.fa", ">b\nMKILAAGIW\n"),
            ("good", "a.fa\nb.fa\n"),
            ("space", " a.fa\nb.fa\n"),
        ],
    );
    assert!(run(&d, "-pprog good -output o").status.success());
    let o = run(&d, "-pprog space -output o");
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("Cannot open"));
}
