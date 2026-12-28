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
