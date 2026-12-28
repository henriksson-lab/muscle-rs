//! Round-19 regression tests.

use std::path::{Path, PathBuf};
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
    let d = case(
        "substmx",
        &[
            ("a", b">a\nMKVLA-WQE\n>b\nMKV-AHWQE\n"),
            ("b", b">a\nMKVLA.WQE\n>b\nMKV.AHWQE\n"),
            ("c", b">a\nMKVLA.kiWQE\n>b\nMKV.AH.vWQE\n"),
            ("la", b"a\n"),
            ("lb", b"b\n"),
            ("lc", b"c\n"),
        ],
    );
    for l in ["la", "lb", "lc"] {
        assert!(
            run(&d, &format!("-make_substmx {l} -output o{l}"))
                .status
                .success(),
            "{l}"
        );
        assert_eq!(text(&d, &format!("o{l}")), text(&d, "ola"), "{l}");
    }
    assert!(text(&d, "ola").len() > 100);
}

fn repo(rel: &str) -> String {
    format!("{}/{rel}", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn mega2_applies_the_weights_once() {
    // The first two chains of BB11001, with the weights of the file and with 1.
    let text_in = std::fs::read_to_string(repo("muscle/test_data/mega/BB11001.mega")).unwrap();
    let mut lines: Vec<Vec<String>> = text_in
        .lines()
        .map(|l| l.split('\t').map(String::from).collect())
        .collect();
    let third = (0..lines.len())
        .filter(|&i| lines[i][0] == "chain")
        .nth(2)
        .unwrap();
    lines.truncate(third);
    lines[0][2] = "2".to_string();
    let join = |lines: &[Vec<String>]| {
        lines
            .iter()
            .map(|l| l.join("\t") + "\n")
            .collect::<String>()
    };
    let weighted = join(&lines);
    let mut changed = 0;
    for i in 1..lines.len() {
        if i + 1 < lines.len() && lines[i + 1][0] == "freqs" {
            lines[i][3] = "1".to_string();
            changed += 1;
        }
    }
    assert_eq!(changed, 8);
    let d = case(
        "mega2",
        &[
            ("w.mega", weighted.as_bytes()),
            ("o.mega", join(&lines).as_bytes()),
        ],
    );
    assert!(run(&d, "-mega2 w.mega -output o1").status.success());
    assert!(run(&d, "-mega2 o.mega -output o2").status.success());
    assert_eq!(text(&d, "o1"), text(&d, "o2"));
}

#[test]
fn swmasm_reads_what_masm_train_writes() {
    let d = case("masm", &[]);
    let (afa, mega) = (
        repo("upstream-bugs/inputs/masm_six_letters.afa"),
        repo("upstream-bugs/inputs/masm_six_letters.mega"),
    );
    assert!(
        run(&d, &format!("-masm_train {afa} -input {mega} -output m"))
            .status
            .success()
    );
    assert!(
        run(&d, &format!("-swmasm m -query {mega} -output o"))
            .status
            .success()
    );
    // Reference alignments have lower-case letters.
    let (afa, mega) = (
        repo("muscle/test_data/ref_alns/BB11001"),
        repo("muscle/test_data/mega/BB11001.mega"),
    );
    assert!(
        run(&d, &format!("-masm_train {afa} -input {mega} -output m"))
            .status
            .success()
    );
    assert!(
        run(&d, &format!("-swmasm m -query {mega} -output o"))
            .status
            .success()
    );
}

#[test]
fn make_substmx_keeps_the_longest_alignment_of_a_pair() {
    let aa = "ACDEFGHIKLMNPQRSTVWY";
    let lower = aa.to_lowercase().repeat(3);
    let long = format!(">a\n{aa}{aa}\n>b\nMM{}{aa}\n", &aa[2..]);
    let short = format!(">a\nACDEF{lower}\n>b\nACDEF{lower}\n");
    let d = case(
        "longest",
        &[
            ("long", long.as_bytes()),
            ("short", short.as_bytes()),
            ("l", b"long\n"),
            ("ls", b"long\nshort\n"),
            ("sl", b"short\nlong\n"),
        ],
    );
    for l in ["l", "ls", "sl"] {
        assert!(
            run(&d, &format!("-make_substmx {l} -output o{l}"))
                .status
                .success()
        );
        assert_eq!(text(&d, &format!("o{l}")), text(&d, "ol"), "{l}");
    }
}

#[test]
fn permute_tree_leaves_two_leaves_on_each_side() {
    let d = case("permute", &[(
        "t",
        b"(((L4:0.1,L7:0.823):0.1,L6:0.399):0.179,(((L1:0.1,L3:0.657):0.551,(L5:2,L0:0.626):0.0907):0.1,L2:0.403):0.582);\n",
    )]);
    assert!(run(&d, "-permute_tree t -prefix p_").status.success());
    let abc = text(&d, "p_ABC.newick");
    for i in 0..8 {
        assert_eq!(abc.matches(&format!("L{i}:")).count(), 1, "{abc}");
    }
}

#[test]
fn m3select_accepts_one_sequence_and_low_scores() {
    let d = case(
        "m3select",
        &[
            ("one", b">a\nMKVLAAGIVG\n"),
            ("x", b">a\nXXXXXXXX\n>b\nXXXXXXX\n>c\nXXXXXXXX\n"),
        ],
    );
    assert!(run(&d, "-m3select one -output o").status.success());
    assert_eq!(text(&d, "o"), ">a\nMKVLAAGIVG\n");
    let o = run(&d, "-m3select x -output o");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn batch_perturb_equals_single_runs() {
    let d = case("batch", &[("l", b"BB11001\nBB11005\nBB11007\n")]);
    std::fs::create_dir(d.join("out")).unwrap();
    let fa = repo("muscle/test_data/fa");
    for t in [1, 3] {
        let o = run(
            &d,
            &format!("-batch l -indir {fa}/ -outdir out/ -perturb 3 -threads {t}"),
        );
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        for name in ["BB11001", "BB11005", "BB11007"] {
            assert!(
                run(&d, &format!("-muscle3 {fa}/{name} -perturb 3 -output one"))
                    .status
                    .success()
            );
            assert_eq!(
                text(&d, &format!("out/{name}")),
                text(&d, "one"),
                "{name} {t}"
            );
        }
    }
}

/// The parallel steps give the same output with any number of threads.
#[test]
fn threads_do_not_change_the_output() {
    let mut x = 7u32;
    let mut next = |n: u32| {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
        (x >> 16) % n
    };
    let aa = b"ACDEFGHIKLMNPQRSTVWY";
    let bases: Vec<Vec<u8>> = (0..5)
        .map(|_| (0..160).map(|_| aa[next(20) as usize]).collect())
        .collect();
    let mut fa = String::new();
    for i in 0..30 {
        fa += &format!(">s{i}\n");
        for &c in &bases[i % 5] {
            match next(10) {
                0 | 1 => fa.push(aa[next(20) as usize] as char),
                2 if next(3) == 0 => {}
                _ => fa.push(c as char),
            }
        }
        fa.push('\n');
    }
    let split = fa.find(">s12\n").unwrap();
    let d = case(
        "threads",
        &[
            ("f", fa.as_bytes()),
            ("f1", &fa.as_bytes()[..split]),
            ("f2", &fa.as_bytes()[split..]),
        ],
    );
    for (i, o) in [("f1", "a1"), ("f2", "a2"), ("f", "a")] {
        assert!(run(&d, &format!("-align {i} -output {o}")).status.success());
    }
    for cmd in [
        "-super4 f -output O",
        "-super5 f -output O",
        "-super7 f -output O",
        "-eacluster f -minea 0.8 -output O@",
        "-uclust f -minea 0.8 -output O",
        "-eadistmx f -output O",
        "-upgma5_msa a -output O",
        "-profalign a1 -input2 a2 -output O",
        "-profseq a1 -input2 f2 -log O",
        "-transaln f2 -ref a1 -output O",
        "-transaln f1 -ref a2 -output O",
        "-m3ensemble f -output O",
    ] {
        let mut outputs = Vec::new();
        for t in [1, 3, 8] {
            let o = run(&d, &format!("{} -threads {t}", cmd.replace('O', "o")));
            assert!(
                o.status.success(),
                "{cmd}: {}",
                String::from_utf8_lossy(&o.stderr)
            );
            let mut files: Vec<(String, String)> = std::fs::read_dir(&d)
                .unwrap()
                .map(|e| e.unwrap().file_name().into_string().unwrap())
                .filter(|f| f.starts_with('o'))
                .map(|f| {
                    let t = text(&d, &f);
                    std::fs::remove_file(d.join(&f)).unwrap();
                    (f, t)
                })
                .collect();
            files.sort();
            if cmd.contains("-log") {
                // Only the paths; the rest has times and thread counts.
                files[0].1 = files[0]
                    .1
                    .lines()
                    .filter(|l| l.len() > 50 && l.bytes().all(|c| b"BXY".contains(&c)))
                    .collect();
                assert!(files[0].1.len() > 1000, "{cmd}");
            }
            assert!(!files.is_empty(), "{cmd}");
            outputs.push(files);
        }
        assert!(
            outputs[0] == outputs[1] && outputs[0] == outputs[2],
            "{cmd}"
        );
    }
}
