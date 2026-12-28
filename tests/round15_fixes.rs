//! Round-15 regression tests.

use muscle_rs::*;
use std::sync::mpsc::channel;
use std::time::Duration;

/// Runs `f` on its own thread; fails if it neither returns nor unwinds.
fn finishes(what: &str, f: impl FnOnce() + Send + 'static) {
    let (tx, rx) = channel();
    std::thread::spawn(move || {
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
        let _ = tx.send(());
    });
    rx.recv_timeout(Duration::from_secs(60))
        .unwrap_or_else(|_| panic!("{what}: deadlock"));
}

#[test]
fn posterior_workers_stop_when_the_caller_unwinds() {
    finishes("calc_posteriors", || {
        let mut fasta = String::new();
        for i in 0..12 {
            fasta += &format!(">s{i}\nMKVLAADTRWQGHEEYFPNKC\n");
        }
        let mut ms = MultiSequence::default();
        multi_sequence_load_mfa_bytes(&mut ms, fasta.as_bytes(), "x", true);
        set_alpha_l209(ALPHA::ALPHA_Amino);
        init_probcons();
        set_requested_threads(Some(4));
        let mut mpc = MPCFlat::default();
        mpc_flat_init_seqs(&mut mpc, &ms);
        mpc_flat_init_pairs(&mut mpc);
        mpc_flat_alloc_pair_count(&mut mpc, 66);
        // dist_mx is not initialised: indexing it panics on this thread.
        mpc_flat_calc_posteriors(&mut mpc);
    });
}

#[test]
fn progress_callback_may_report_progress_itself() {
    fn pcb() -> &'static str {
        progress("inner");
        "text"
    }
    finishes("progress_callback", || {
        set_pcb(pcb);
        progress_callback(0, 3);
        progress_callback(2, 3);
    });
}

#[test]
fn private_rand_matches_known_c_library_streams() {
    let first = |mut r: CRand| [r.next(), r.next(), r.next()];
    assert_eq!(first(CRand::apple(1)), [16807, 282475249, 1622650073]);
    assert_eq!(first(CRand::glibc(1)), [1804289383, 846930886, 1681692777]);
    assert_eq!(first(CRand::msvc(1)), [41, 18467, 6334]);
}

#[cfg(any(target_vendor = "apple", target_os = "linux", windows))]
#[test]
fn private_rand_matches_this_platforms_rand() {
    unsafe extern "C" {
        fn rand() -> std::ffi::c_int;
        fn srand(seed: std::ffi::c_uint);
    }
    for seed in [1u32, 0, 2, 12345, 0x7fff_ffff, 0x8000_0000, u32::MAX] {
        unsafe { srand(seed) };
        let mut ours = CRand::platform(seed);
        for i in 0..20_000 {
            assert_eq!(ours.next(), unsafe { rand() } as u32, "seed {seed} #{i}");
        }
    }
}

#[test]
fn impossible_malloc_is_reported_as_failed() {
    assert!(test_l3(1 << 62).ends_with("failed\n"));
}

// ---- Command-line cases: upstream bugs that were copied (U180-U189) ----

struct Case(std::path::PathBuf);

impl Case {
    fn new(name: &str, files: &[(&str, &str)]) -> Case {
        let d = std::env::temp_dir().join(format!("muscle_rs_r15_{name}_{}", std::process::id()));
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

    fn output(&self, args: &str) -> String {
        let (code, err) = self.run(&format!("{args} -output o"));
        assert_eq!(code, Some(0), "{args}: {err}");
        std::fs::read_to_string(self.0.join("o")).unwrap()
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

#[test]
fn transaln_pads_other_sequences_inserts_before_the_column() {
    let r = ">r1\nMKVLAAGIVWLLCGSTHDEFRNPQY\n>r2\nMKVLSAGIVWLLCASTHDEFKNPQY\n";
    let f = ">f1\nMKVLAAGIVWLLWWWPPCGSTHDEFRNPQY\n>f2\nMKVLSAGIVWLLCASTHDEFKNPQY\n";
    let c = Case::new("transaln", &[("r", r), ("f", f)]);
    let out = c.output("-transaln f -ref r");
    assert!(out.contains(">r2\nMKVLSAGIVWLL-----CASTHDEFKNPQY\n"), "{out}");
    assert!(out.contains(">f2\nMKVLSAGIVWLL-----CASTHDEFKNPQY\n"), "{out}");
}

#[test]
fn unknown_protein_distance_is_not_a_hit() {
    let fa = ">x\nXXXXXXXXXXXXXXXXXXXXXXXXXXXXX\n>a\nMKVLAAGIVALLLAAGCSMKVLAAGIV\n\
              >b\nMKVLAGIVALLAAGCSWMKVLAGIVA\n>w\nWWWWWWWWWWWWPPPPPPPPPPPWWWW\n";
    let frag = ">a\nMKVLAAGIVA----------\n>b\nMKVLSAGIWA----------\n\
                >c\n----------LLLAAGCSMK\n>d\n----------LLWAAGCSNK\n";
    let c = Case::new("protdist", &[("x", fa), ("frag", frag)]);
    let read = |f: &str| std::fs::read_to_string(c.0.join(f)).unwrap();
    assert_eq!(c.run("-uclustpd x -maxpd 0.5 -tsvout u").0, Some(0));
    assert_eq!(read("u"), "0\tx\n1\ta\n1\tb\n2\tw\n");
    assert_eq!(c.run("-searchpd x -db x -maxpd 0.5 -tsvout s").0, Some(0));
    assert!(!read("s").contains('x') && read("s").contains("a\tb\t"));
    let tree: String = c.output("-upgma5_msa frag").split_whitespace().collect();
    assert!(!tree.contains(":-"), "{tree}");
    let pairs = |x: &str, y: &str| {
        let (i, j) = (tree.find(x).unwrap(), tree.find(y).unwrap());
        !tree[i.min(j)..i.max(j)].contains(')')
    };
    assert!(pairs("a:", "b:") && pairs("c:", "d:") && !pairs("b:", "c:"), "{tree}");
}

#[test]
fn super7_needs_every_sequence_in_the_guide_tree() {
    let fa: String = ["a", "b", "c", "d", "e", "f"]
        .iter()
        .map(|l| format!(">{l}\nMKVLAAGIVWLLCGSTHDEFRNPQY\n"))
        .collect();
    let tree = "(((a:1,b:1):1,c:2):1,(d:1,e:1):2);\n";
    let c = Case::new("super7", &[("fa", &fa), ("t", tree)]);
    c.dies(
        "-super7 fa -guidetreein t -shrub_size 3 -output o",
        "Sequence not found in guide tree >f",
    );
}

#[test]
fn super7_uses_the_nucleotide_alphabet() {
    let fa = ">a\nACGTTGCAAGGCTTACGATCGGATTACA\n>b\nACGTGCAAGGCTTACGTCGGATTACA\n\
              >c\nACGTTGCAGGCTTACGATCGATTACAGG\n>d\nTTGCAAGCTTACGATCCGGATTACA\n";
    let c = Case::new("super7nt", &[("fa", fa)]);
    let expected = c.output("-align fa");
    assert_eq!(c.output("-super7 fa"), expected);
}

#[test]
fn reference_and_ensemble_need_the_same_number_of_sequences() {
    let efa = "<m0\n>a\nMKV\n>b\nMKV\n>c\nMRV\n<m1\n>a\nMKV\n>b\nMKV\n>c\nMRV\n";
    let few = ">a\nMKV\n>b\nMKV\n";
    let many = ">a\nMKV\n>b\nMKV\n>c\nMRV\n>d\nMRV\n";
    let c = Case::new("refcount", &[("e", efa), ("few", few), ("many", many)]);
    for cmd in ["-colscore_efa", "-addconfseq"] {
        for r in ["few", "many"] {
            c.dies(&format!("{cmd} e -ref {r} -output o"), "SortMSA, different nr seqs");
        }
    }
}

#[test]
fn make_substmx_identity_filter_excludes_pairs() {
    let list = format!("{}\n", repo("muscle/test_data/ref_alns/BB11005"));
    let c = Case::new("substmx", &[("l", &list)]);
    let all = c.output("-make_substmx l");
    assert_eq!(c.output("-make_substmx l -minpctid 0 -maxpctid 100"), all);
    assert_ne!(c.output("-make_substmx l -minpctid 10 -maxpctid 15"), all);
    c.dies(
        "-make_substmx l -minpctid 100 -maxpctid 100 -output o2",
        "No sequence pairs with identity 100% to 100%",
    );
}

#[test]
fn letterconf_honours_max_gap_fract() {
    let efa = "<m0\n>a\nMKV\n>b\nM-V\n<m1\n>a\nMKV\n>b\nM-V\n";
    let c = Case::new("letterconf", &[("e", efa), ("r", ">a\nMKV\n>b\nM-V\n")]);
    let all = c.output("-letterconf e -ref r");
    assert_eq!(c.output("-letterconf e -ref r -max_gap_fract 1"), all);
    let strict = c.output("-letterconf e -ref r -max_gap_fract 0");
    assert_ne!(strict, all);
}

#[test]
fn consseq_keeps_wildcard_columns() {
    let c = Case::new("consseq", &[("m", ">a\nMKXVLW\n>b\nMKXVLW\n")]);
    assert_eq!(c.output("-consseq m"), ">CONSENSUS\nMKXVLW\n");
}

#[test]
fn input_labels_may_look_like_internal_cluster_names() {
    let seqs = [
        "QQCKTSPVSPWHTF", "LMEYKVYFLEDMGK", "MKVLAAGIVWLLCGSTHDEF", "MKVLSAGIWLLCASTHDEF",
        "GGHHPPWWYYNNQQRRSSTT", "GGHHPWWYYNQQRRSTT", "DEDEKRKRFFLLIIVVAAGG", "CCWWHHMMFFYYPPGGTTSS",
    ];
    let fasta = |prefix: &str| -> String {
        let rows = seqs.iter().enumerate();
        rows.map(|(i, s)| format!(">{prefix}{i}\n{s}\n")).collect()
    };
    let c = Case::new("cluster_labels", &[("cl", &fasta("Cluster")), ("sq", &fasta("Sq"))]);
    for cmd in ["-super4", "-super5"] {
        let expected = c.output(&format!("{cmd} sq"));
        let got = c.output(&format!("{cmd} cl"));
        assert_eq!(got.replace("Cluster", "Sq"), expected, "{cmd}");
    }
}

#[test]
fn dna_consensus_is_written_as_dna() {
    let c = Case::new("dna", &[("m", ">a\nTACGCGGCATTT\n>b\nTACGCGGCATTT\n")]);
    assert_eq!(c.output("-consseq m"), ">CONSENSUS\nTACGCGGCATTT\n");
}

#[test]
fn confidence_digits_are_not_rounded_down() {
    for i in 0..100u32 {
        let conf = f64::from(i) / 100.0;
        let digits = format!("{}{}", conf_to_char1(conf), conf_to_char2(conf));
        assert_eq!(digits, format!("{i:02}"));
    }
    assert_eq!((conf_to_char1(1.0), conf_to_char2(1.0)), ('+', '+'));
}
