// Library API: in-process runs must not leak state into later runs, and a
// library call must never end the host process.
use muscle_rs::*;

const BB11005: &str = "muscle/test_data/fa/BB11005";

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
