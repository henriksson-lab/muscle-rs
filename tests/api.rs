// Library API: in-process runs must not leak state into later runs, and a
// library call must never end the host process.
use muscle_rs::*;

const BB11005: &str = "muscle/test_data/fa/BB11005";

/// The tests here swap the process panic hook (and build() swaps it too):
/// run them one at a time even under the parallel test runner, so one test's
/// build() cannot restore a hook over another test's.
static SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

fn serial() -> std::sync::MutexGuard<'static, ()> {
    SERIAL
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn builder_align() -> String {
    Muscle::builder()
        .input_file(BB11005)
        .threads(1)
        .build()
        .expect("builder alignment should succeed")
        .into_fasta()
}

fn tmp_path(name: &str) -> String {
    let dir = std::env::temp_dir().join(format!("muscle_rs_api_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name).to_string_lossy().into_owned()
}

#[test]
fn builder_after_main_with_args_is_independent() {
    let _serial = serial();
    let before = builder_align();
    // A CLI run that initialises the pair-HMM with a perturbed model.
    let out = tmp_path("perturbed.afa");
    main_with_args(
        [
            "muscle", "-align", BB11005, "-perturb", "7", "-output", &out, "-quiet",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect(),
    );
    assert!(std::path::Path::new(&out).exists());
    let after = builder_align();
    assert!(before == after, "builder output changed after a CLI run");
}

#[test]
fn builder_error_after_main_with_args_does_not_exit() {
    let _serial = serial();
    main_with_args(
        [
            "muscle",
            "-msastats",
            "muscle/test_data/ref_alns/BB11005",
            "-quiet",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect(),
    );
    // Before the fix, die() was still in process-exit mode here and the
    // missing file ended the test process.
    let err = Muscle::builder()
        .input_file("/nonexistent/muscle_rs_api_test.fa")
        .build()
        .expect_err("missing input must be an error");
    assert!(err.to_string().contains("Cannot open"), "{err}");
    // And the library keeps working.
    assert!(builder_align().starts_with('>'));
}

fn cli(args: &[&str]) {
    main_with_args(args.iter().map(|s| s.to_string()).collect());
}

fn cli_output(args: &[&str], name: &str) -> String {
    let out = tmp_path(name);
    let mut all = args.to_vec();
    all.extend(["-output", &out, "-quiet", "-threads", "1"]);
    cli(&all);
    std::fs::read_to_string(&out).unwrap()
}

#[test]
fn main_with_args_runs_do_not_share_hmm_or_mega_state() {
    let _serial = serial();
    let super5 = ["muscle", "-super5", BB11005];
    let plain1 = cli_output(&super5, "s5_plain1.afa");
    let mut perturbed_args = super5.to_vec();
    perturbed_args.extend(["-perturb", "7"]);
    let perturbed = cli_output(&perturbed_args, "s5_perturbed.afa");
    let plain2 = cli_output(&super5, "s5_plain2.afa");
    // A stale pair-HMM would ignore -perturb in the second run and keep it
    // in the third.
    assert!(plain1 != perturbed, "-perturb had no effect");
    assert!(plain1 == plain2, "-perturb leaked into the next run");

    let align = ["muscle", "-align", BB11005];
    let fasta1 = cli_output(&align, "align1.afa");
    let _mega = cli_output(
        &["muscle", "-align", "muscle/test_data/mega/BB11005.mega"],
        "mega.afa",
    );
    // Loaded Mega profiles must not switch a later FASTA run to the Mega
    // scoring path.
    let fasta2 = cli_output(&align, "align2.afa");
    assert!(fasta1 == fasta2, "Mega state leaked into a FASTA run");
}

#[test]
fn builder_tree_perm_all_is_an_error() {
    let _serial = serial();
    let err = Muscle::builder()
        .input_file(BB11005)
        .threads(1)
        .tree_perm(TREEPERM::TP_All)
        .quiet(true)
        .build()
        .expect_err("-perm all is not supported");
    assert!(
        err.to_string()
            .contains("-perm all not supported, use -stratified"),
        "{err}"
    );
}

#[test]
fn main_with_args_cmp_msa_runs_are_independent() {
    let _serial = serial();
    // -cmp_msa picks random colours from file-scope state that a fresh C++
    // process starts unset; a second in-process run must match the first.
    let cmp = [
        "muscle",
        "-cmp_msa",
        "muscle/test_data/ref_alns/BB11001",
        "-ref",
        "muscle/test_data/ref_alns/BB11001",
    ];
    let html1 = cli_output(&cmp, "cmp1.html");
    let html2 = cli_output(&cmp, "cmp2.html");
    assert!(html1.contains("background-color:#"));
    assert!(
        html1 == html2,
        "-cmp_msa colour state leaked into the next run"
    );
}

fn align_text(text: &str) -> Result<String, MuscleError> {
    Muscle::builder()
        .input_fasta(text)
        .threads(1)
        .build()
        .map(Alignment::into_fasta)
}

fn align_path(path: &str) -> Result<String, MuscleError> {
    Muscle::builder()
        .input_file(path)
        .threads(1)
        .build()
        .map(Alignment::into_fasta)
}

#[test]
fn input_fasta_parses_like_input_file() {
    let _serial = serial();
    let texts = [
        // Duplicate labels: renamed "<label> dupelabel<N>", not an error.
        ">x\nMKVLAAGIVALLA\n>x\nMKVIAAGIVLLA\n>y\nMKVLAGIVALA\n",
        // CRLF line ends.
        ">a\r\nMKVLAAGIVALLA\r\n>b\r\nMKVIAAGIVLLA\r\n>c\r\nMKVLAGIVALA\r\n",
        // Blank lines and no final newline.
        "\n>a\n\nMKVLAAG\nIVALLA\n\n>b\nMKVIAAGIVLLA\n\n>c\nMKVLAGIVALA",
        // Label spaces kept, leading spaces in sequence lines, gaps.
        ">a one \n  MKVLAA-GIVALLA\n> b\nMKVI..AAGIVLLA\n>c\t\nMKVLAGIVALA\n",
        // '>' in the middle of a sequence line.
        ">a\nMKVLAAGIV>ALLA\n>b\nMKVIAAGIVLLA\n>c\nMKVLAGIVALA\n",
        // Invalid inputs: the same error either way.
        "MKV\n>a\nMKV\n",
        ">a\nMKV\u{e9}\n>b\nMKV\n",
        ">a\n\n>b\nMKVLAAG\n",
        "",
    ];
    for (i, text) in texts.iter().enumerate() {
        let path = tmp_path(&format!("parse{i}.fa"));
        std::fs::write(&path, text).unwrap();
        let from_text = align_text(text);
        let from_file = align_path(&path);
        assert_eq!(from_text, from_file, "case {i}: {text:?}");
    }
    let dup = align_text(texts[0]).unwrap();
    assert!(dup.contains(">x dupelabel1\n"), "{dup}");
}

#[test]
fn input_file_loads_mega_like_cli_align() {
    let _serial = serial();
    let mega = "muscle/test_data/mega/BB11005.mega";
    let api = align_path(mega).expect("mega input should align");
    let cli = cli_output(&["muscle", "-align", mega], "mega_cli.afa");
    assert!(api == cli, "API and CLI -align differ on a .mega input");
    // Mega state does not leak into the next FASTA run.
    assert!(builder_align() == cli_output(&["muscle", "-align", BB11005], "after_mega.afa"));
}

#[test]
fn build_errors_do_not_reach_the_panic_hook() {
    let _serial = serial();
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};
    let calls = Arc::new(AtomicUsize::new(0));
    let counter = Arc::clone(&calls);
    let saved = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |_| {
        counter.fetch_add(1, Ordering::SeqCst);
    }));

    // die() while loading and while checking the input.
    let err = align_path("/nonexistent/muscle_rs_api_hook.fa").unwrap_err();
    assert!(err.to_string().contains("Cannot open"), "{err}");
    let err = Muscle::builder()
        .input_fasta(">a\nMKV\n>b\n\n")
        .threads(4)
        .build()
        .unwrap_err();
    assert!(err.to_string().contains("Empty sequence >b"), "{err}");
    assert_eq!(calls.load(Ordering::SeqCst), 0, "hook saw a build() panic");

    // The host's hook is back in place afterwards.
    let r = std::thread::spawn(|| panic!("host panic")).join();
    assert!(r.is_err());
    assert_eq!(calls.load(Ordering::SeqCst), 1, "host hook not restored");

    std::panic::set_hook(saved);
}
