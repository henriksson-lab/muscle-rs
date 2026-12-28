// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

#[derive(clap::Parser, Debug, Clone, Default)]
#[command(
    name = "muscle",
    version,
    disable_help_flag = false,
    disable_version_flag = false,
    trailing_var_arg = false,
    allow_negative_numbers = true
)]
pub struct MuscleCli {
    #[arg(long)]
    pub align: Option<String>,
    #[arg(long)]
    pub upgma5: Option<String>,
    #[arg(long)]
    pub msastats: Option<String>,
    #[arg(long)]
    pub pprog: Option<String>,
    #[arg(long)]
    pub pprog2: Option<String>,
    #[arg(long)]
    pub pprogt: Option<String>,
    #[arg(long = "strip_gappy", alias = "strip-gappy")]
    pub strip_gappy: Option<String>,
    #[arg(long = "strip_gappy_cols", alias = "strip-gappy-cols")]
    pub strip_gappy_cols: Option<String>,
    #[arg(long = "strip_gappy_rows", alias = "strip-gappy-rows")]
    pub strip_gappy_rows: Option<String>,
    #[arg(long = "guide_tree_join_order", alias = "guide-tree-join-order")]
    pub guide_tree_join_order: Option<String>,
    #[arg(long)]
    pub eadistmx: Option<String>,
    #[arg(long = "eadistmx_msas", alias = "eadistmx-msas")]
    pub eadistmx_msas: Option<String>,
    #[arg(long = "tree_subset_nodes", alias = "tree-subset-nodes")]
    pub tree_subset_nodes: Option<String>,
    #[arg(long)]
    pub derep: Option<String>,
    #[arg(long)]
    pub consseq: Option<String>,
    #[arg(long)]
    pub super4: Option<String>,
    #[arg(long)]
    pub usorter: Option<String>,
    #[arg(long = "permute_tree", alias = "permute-tree")]
    pub permute_tree: Option<String>,
    #[arg(long = "divide_tree", alias = "divide-tree")]
    pub divide_tree: Option<String>,
    #[arg(long)]
    pub fa2efa: Option<String>,
    #[arg(long)]
    pub qscore: Option<String>,
    #[arg(long = "qscore_oldcode", alias = "qscore-oldcode")]
    pub qscore_oldcode: Option<String>,
    #[arg(long)]
    pub qscore2: Option<String>,
    #[arg(long)]
    pub qscoredir: Option<String>,
    #[arg(long)]
    pub eacluster: Option<String>,
    #[arg(long)]
    pub uclust: Option<String>,
    #[arg(long)]
    pub super5: Option<String>,
    #[arg(long)]
    pub super6: Option<String>,
    #[arg(long)]
    pub transaln: Option<String>,
    #[arg(long)]
    pub hmmdump: Option<String>,
    #[arg(long)]
    pub perturbhmm: Option<String>,
    #[arg(long)]
    pub resample: Option<String>,
    #[arg(long)]
    pub disperse: Option<String>,
    #[arg(long)]
    pub efastats: Option<String>,
    #[arg(long = "colscore_efa", alias = "colscore-efa")]
    pub colscore_efa: Option<String>,
    #[arg(long = "qscore_efa", alias = "qscore-efa")]
    pub qscore_efa: Option<String>,
    #[arg(long = "efa_bestconf", alias = "efa-bestconf")]
    pub efa_bestconf: Option<String>,
    #[arg(long = "efa_bestcols", alias = "efa-bestcols")]
    pub efa_bestcols: Option<String>,
    #[arg(long)]
    pub trimtoref: Option<String>,
    #[arg(long = "trimtoref_efa", alias = "trimtoref-efa")]
    pub trimtoref_efa: Option<String>,
    #[arg(long = "efa_explode", alias = "efa-explode")]
    pub efa_explode: Option<String>,
    #[arg(long)]
    pub relabel: Option<String>,
    #[arg(long)]
    pub addconfseq: Option<String>,
    #[arg(long)]
    pub labels2randomchaintree: Option<String>,
    #[arg(long)]
    pub maxcc: Option<String>,
    #[arg(long)]
    pub letterconf: Option<String>,
    #[arg(long = "letterconf_html", alias = "letterconf-html")]
    pub letterconf_html: Option<String>,
    #[arg(long = "masm_stats", alias = "masm-stats")]
    pub masm_stats: Option<String>,
    #[arg(long = "make_a2m", alias = "make-a2m")]
    pub make_a2m: Option<String>,
    #[arg(long = "make_a2m_refseq", alias = "make-a2m-refseq")]
    pub make_a2m_refseq: Option<String>,
    #[arg(long)]
    pub eesort: Option<String>,
    #[arg(long = "strip_anchors", alias = "strip-anchors")]
    pub strip_anchors: Option<String>,
    #[arg(long)]
    pub profalign: Option<String>,
    #[arg(long)]
    pub profseq: Option<String>,
    #[arg(long)]
    pub protdists: Option<String>,
    #[arg(long)]
    pub uclustpd: Option<String>,
    #[arg(long)]
    pub uclustpd2: Option<String>,
    #[arg(long)]
    pub searchpd: Option<String>,
    #[arg(long = "build_guide_tree", alias = "build-guide-tree")]
    pub build_guide_tree: Option<String>,
    #[arg(long = "test_malloc", alias = "test-malloc")]
    pub test_malloc: Option<String>,
    #[arg(long = "upgma5_msa", alias = "upgma5-msa")]
    pub upgma5_msa: Option<String>,
    #[arg(long = "pprog_tree", alias = "pprog-tree")]
    pub pprog_tree: Option<String>,
    #[arg(long)]
    pub test: Option<String>,
    #[arg(long = "build_prof3", alias = "build-prof3")]
    pub build_prof3: Option<String>,
    #[arg(long)]
    pub profprof3: Option<String>,
    #[arg(long)]
    pub muscle3: Option<String>,
    #[arg(long = "make_substmx", alias = "make-substmx")]
    pub make_substmx: Option<String>,
    #[arg(long)]
    pub bench: Option<String>,
    #[arg(long = "bench_blosums", alias = "bench-blosums")]
    pub bench_blosums: Option<String>,
    #[arg(long)]
    pub sweep: Option<String>,
    #[arg(long)]
    pub spatter: Option<String>,
    #[arg(long)]
    pub msaselfscore3: Option<String>,
    #[arg(long)]
    pub batch: Option<String>,
    #[arg(long)]
    pub m3ensemble: Option<String>,
    #[arg(long)]
    pub m3select: Option<String>,
    #[arg(long)]
    pub m3refine: Option<String>,
    #[arg(long)]
    pub addletterconfseq: Option<String>,
    #[arg(long = "core_blocks", alias = "core-blocks")]
    pub core_blocks: Option<String>,
    #[arg(long = "cmp_msa", alias = "cmp-msa")]
    pub cmp_msa: Option<String>,
    #[arg(long = "cmp_ref_msas", alias = "cmp-ref-msas")]
    pub cmp_ref_msas: Option<String>,
    #[arg(long = "squeeze_inserts", alias = "squeeze-inserts")]
    pub squeeze_inserts: Option<String>,
    #[arg(long = "newbench_selectpfams", alias = "newbench-selectpfams")]
    pub newbench_selectpfams: Option<String>,
    #[arg(long = "newbench_pfamgroups", alias = "newbench-pfamgroups")]
    pub newbench_pfamgroups: Option<String>,
    #[arg(long = "mustang_core", alias = "mustang-core")]
    pub mustang_core: Option<String>,
    #[arg(long = "test_mega", alias = "test-mega")]
    pub test_mega: Option<String>,
    #[arg(long)]
    pub shrub: Option<String>,
    #[arg(long)]
    pub super7: Option<String>,
    #[arg(long)]
    pub swdistmx: Option<String>,
    #[arg(long)]
    pub transalnref: Option<String>,
    #[arg(long = "mega_msas", alias = "mega-msas")]
    pub mega_msas: Option<String>,
    #[arg(long = "masm_train", alias = "masm-train")]
    pub masm_train: Option<String>,
    #[arg(long)]
    pub sw: Option<String>,
    #[arg(long)]
    pub swmasm: Option<String>,
    #[arg(long = "swmasm_seq", alias = "swmasm-seq")]
    pub swmasm_seq: Option<String>,
    #[arg(long)]
    pub mega2: Option<String>,
    #[arg(long = "test_sw_aa", alias = "test-sw-aa")]
    pub test_sw_aa: Option<String>,
    #[arg(long = "test_sw_mm", alias = "test-sw-mm")]
    pub test_sw_mm: Option<String>,
    #[arg(long)]
    pub swtest: Option<String>,
    #[arg(long)]
    pub swtestmm: Option<String>,
    #[arg(long)]
    pub swsimple2: Option<String>,

    #[arg(long)]
    pub output: Option<String>,
    #[arg(long)]
    pub input: Option<String>,
    #[arg(long)]
    pub input2: Option<String>,
    #[arg(long)]
    pub indir: Option<String>,
    #[arg(long)]
    pub outdir: Option<String>,
    #[arg(long)]
    pub db: Option<String>,
    #[arg(long)]
    pub query: Option<String>,
    #[arg(long = "ref")]
    pub ref_: Option<String>,
    #[arg(long = "max_gap_fract", alias = "max-gap-fract", value_parser = crate::myutils::parse_c_f64)]
    pub max_gap_fract: Option<f64>,
    #[arg(long = "max_gap_fract_row", alias = "max-gap-fract-row", value_parser = crate::myutils::parse_c_f64)]
    pub max_gap_fract_row: Option<f64>,
    #[arg(long, value_parser = crate::myutils::parse_c_f64)]
    pub minconf: Option<f64>,
    #[arg(long)]
    pub maxcols: Option<uint>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub minea: Option<f32>,
    #[arg(long, value_parser = crate::myutils::parse_c_f64)]
    pub maxpd: Option<f64>,
    #[arg(long)]
    pub paircount: Option<uint>,
    #[arg(long)]
    pub threads: Option<uint>,
    #[arg(long)]
    pub linkage: Option<String>,
    #[arg(long)]
    pub tsvout: Option<String>,
    #[arg(long)]
    pub centroids: Option<String>,
    #[arg(long)]
    pub joins: Option<String>,
    #[arg(long)]
    pub guidetreein: Option<String>,
    #[arg(long)]
    pub guidetreeout: Option<String>,
    #[arg(long)]
    pub label: Option<String>,
    #[arg(long)]
    pub label1: Option<String>,
    #[arg(long)]
    pub label2: Option<String>,
    #[arg(long)]
    pub labels2: Option<String>,
    #[arg(long)]
    pub savedir: Option<String>,
    #[arg(long)]
    pub prefix: Option<String>,
    #[arg(long)]
    pub suffix: Option<String>,
    #[arg(long)]
    pub nodes: Option<String>,
    #[arg(long)]
    pub html: Option<String>,
    #[arg(long)]
    pub jalview: Option<String>,
    #[arg(long)]
    pub subtreeout: Option<String>,
    #[arg(long)]
    pub supertreeout: Option<String>,
    #[arg(long = "min_core_block_cols", alias = "min-core-block-cols")]
    pub min_core_block_cols: Option<uint>,
    #[arg(long = "min_core_block_seqs", alias = "min-core-block-seqs")]
    pub min_core_block_seqs: Option<uint>,
    #[arg(long)]
    pub minpctid: Option<uint>,
    #[arg(long)]
    pub maxpctid: Option<uint>,
    #[arg(long)]
    pub replicates: Option<uint>,
    #[arg(long)]
    pub n: Option<uint>,
    #[arg(long)]
    pub gridspec: Option<String>,
    #[arg(long)]
    pub refdir: Option<String>,
    #[arg(long)]
    pub fev: Option<String>,
    #[arg(long)]
    pub blosumpct: Option<uint>,
    #[arg(long)]
    pub blosumparamset: Option<uint>,
    #[arg(long)]
    pub substmx: Option<String>,
    #[arg(long)]
    pub kmerdist: Option<String>,
    #[arg(long)]
    pub treeiters: Option<uint>,
    #[arg(long = "warmup_pct", alias = "warmup-pct")]
    pub warmup_pct: Option<uint>,
    #[arg(long)]
    pub maxiters: Option<uint>,
    #[arg(long)]
    pub maxfailiters: Option<uint>,
    #[arg(long)]
    pub triesperiter: Option<uint>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub shrink: Option<f32>,
    #[arg(long)]
    pub spatterspec: Option<String>,
    #[arg(long)]
    pub output1: Option<String>,
    #[arg(long)]
    pub output2: Option<String>,
    #[arg(long)]
    pub output3: Option<String>,
    #[arg(long)]
    pub output4: Option<String>,
    #[arg(long)]
    pub testdir: Option<String>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub gapopen: Option<f32>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub center: Option<f32>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub gapext: Option<f32>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub termgapopen: Option<f32>,
    #[arg(long, value_parser = crate::myutils::parse_c_f32)]
    pub termgapext: Option<f32>,
    #[arg(long = "s_is", alias = "s-is", value_parser = crate::myutils::parse_c_f32)]
    pub s_is: Option<f32>,
    #[arg(long = "s_il", alias = "s-il", value_parser = crate::myutils::parse_c_f32)]
    pub s_il: Option<f32>,
    #[arg(long = "m_is", alias = "m-is", value_parser = crate::myutils::parse_c_f32)]
    pub m_is: Option<f32>,
    #[arg(long = "m_il", alias = "m-il", value_parser = crate::myutils::parse_c_f32)]
    pub m_il: Option<f32>,
    #[arg(long = "is_is", alias = "is-is", value_parser = crate::myutils::parse_c_f32)]
    pub is_is: Option<f32>,
    #[arg(long = "il_il", alias = "il-il", value_parser = crate::myutils::parse_c_f32)]
    pub il_il: Option<f32>,
    #[arg(long)]
    pub perturb: Option<uint>,
    /// C++ `opt(randseed)`: seeds the MWC RNG used by `randu32` (uclustpd,
    /// get_pairs, etc.). Does not affect libc rand() used by MPC refinement.
    #[arg(long)]
    pub randseed: Option<uint>,
    /// C++ `opt(hmmin)`: path to a HMM params file written by `-hmmdump`,
    /// loaded in place of the built-in defaults (setprobconsparams.cpp:13-19).
    #[arg(long)]
    pub hmmin: Option<String>,
    /// C++ `opt(hmmout)`: write the (possibly perturbed) HMM params after
    /// `init_probcons` and before any alignment (setprobconsparams.cpp:37-38).
    #[arg(long)]
    pub hmmout: Option<String>,
    /// C++ `opt(log)`: path to a text file that captures `Log(...)` output
    /// (main.cpp:34 calls `SetLogFileName(opt(log))`).
    #[arg(long)]
    pub log: Option<String>,
    /// C++ `opt(tree_order)`: select MSA output ordering by guide-tree traversal
    /// (mpcflat.cpp:341). This is already the default; we just need to accept
    /// the flag without erroring, mirroring C++ option handling.
    #[arg(long = "tree_order", alias = "tree-order")]
    pub tree_order: bool,
    /// C++ `opt(randomchaintree)`: MPCFlat builds a random caterpillar guide
    /// tree (randomchaintree.cpp) instead of UPGMA on EA distances. Consulted
    /// at mpcflat.cpp:185.
    #[arg(long = "randomchaintree", alias = "randomchaintree")]
    pub randomchaintree: bool,
    #[arg(long)]
    pub consiters: Option<uint>,
    #[arg(long)]
    pub refineiters: Option<uint>,
    #[arg(long)]
    pub minsuper: Option<uint>,
    #[arg(long)]
    pub perm: Option<String>,
    #[arg(long)]
    pub distmxin: Option<String>,
    #[arg(long = "shrub_size", alias = "shrub-size")]
    pub shrub_size: Option<uint>,
    #[arg(long = "super5_minea1", alias = "super5-minea1", value_parser = crate::myutils::parse_c_f32)]
    pub super5_minea1: Option<f32>,
    #[arg(long = "super4_minea1", alias = "super4-minea1", value_parser = crate::myutils::parse_c_f32)]
    pub super4_minea1: Option<f32>,
    #[arg(long = "super4_minea2", alias = "super4-minea2", value_parser = crate::myutils::parse_c_f32)]
    pub super4_minea2: Option<f32>,
    #[arg(long = "super6_maxpd1", alias = "super6-maxpd1", value_parser = crate::myutils::parse_c_f64)]
    pub super6_maxpd1: Option<f64>,
    #[arg(long)]
    pub nt: bool,
    #[arg(long)]
    pub amino: bool,
    #[arg(long)]
    pub bysequence: bool,
    #[arg(long)]
    pub confseq1: bool,
    #[arg(long)]
    pub right: bool,
    #[arg(long)]
    pub stratified: bool,
    #[arg(long)]
    pub diversified: bool,
    #[arg(long = "input_order", alias = "input-order")]
    pub input_order: bool,
    #[arg(long = "muscle3_randomorder", alias = "muscle3-randomorder")]
    pub muscle3_randomorder: bool,
    #[arg(long)]
    pub mega: bool,
    #[arg(long)]
    pub scaledist: bool,
    #[arg(long)]
    pub eadist: bool,
    #[arg(long)]
    pub reseek: bool,
    #[arg(long)]
    pub quiet: bool,
    #[arg(long)]
    pub verbose: bool,
    /// `-fa2efa` option: replace each MSA name with its file's basename.
    #[arg(long)]
    pub basename: bool,
    /// `-fa2efa` option: append `.N` to each MSA name based on input order.
    #[arg(long)]
    pub intsuffix: bool,
    // Options C++ declares in myopts.h. `accs`, `calnout` and `anchor_letter`
    // are implemented; the rest are accepted (C++ reports them as not used).
    #[arg(long = "force_super4")]
    pub force_super4: bool,
    #[arg(long = "force_probcons")]
    pub force_probcons: bool,
    #[arg(long = "allpairs")]
    pub allpairs: bool,
    #[arg(long = "accs")]
    pub accs: bool,
    #[arg(long = "q2")]
    pub q2: bool,
    #[arg(long = "missingtestseqok")]
    pub missingtestseqok: bool,
    #[arg(long = "missingtestfileok")]
    pub missingtestfileok: bool,
    #[arg(long = "compilerinfo")]
    pub compilerinfo: bool,
    #[arg(long = "splitcount")]
    pub splitcount: Option<uint>,
    #[arg(long = "maxcoarse")]
    pub maxcoarse: Option<uint>,
    #[arg(long = "min_cons_pct", value_parser = crate::myutils::parse_c_f64)]
    pub min_cons_pct: Option<f64>,
    #[arg(long = "pctid", value_parser = crate::myutils::parse_c_f64)]
    pub pctid: Option<f64>,
    #[arg(long = "perturb_var", value_parser = crate::myutils::parse_c_f64)]
    pub perturb_var: Option<f64>,
    #[arg(long = "joinprefix")]
    pub joinprefix: Option<String>,
    #[arg(long = "joinpaths")]
    pub joinpaths: Option<String>,
    #[arg(long = "refmsa")]
    pub refmsa: Option<String>,
    #[arg(long = "testdir1")]
    pub testdir1: Option<String>,
    #[arg(long = "testdir2")]
    pub testdir2: Option<String>,
    #[arg(long = "report")]
    pub report: Option<String>,
    #[arg(long = "accalnout")]
    pub accalnout: Option<String>,
    #[arg(long = "calnout")]
    pub calnout: Option<String>,
    #[arg(long = "anchor_letter")]
    pub anchor_letter: Option<String>,
}

/// C `printf("%.3g")`, for `ProgressLog("%s Q=%.3g, TC=%.3g\n", ...)`.
fn format_percent_g3(v: f64) -> String {
    c_fmt_g(v, 3)
}

/// C++ `ProgressLog(text)`: stderr (unless `-quiet`) and the `-log` file.
fn progress_log_out(text: String) -> String {
    if !text.is_empty() {
        progress_log(&text);
    }
    String::new()
}

/// C++ `Log(text)`: the `-log` file only.
fn log_out(text: String) -> String {
    if !text.is_empty() {
        log(&text);
    }
    String::new()
}

fn is_cpp_option_name(name: &str) -> bool {
    name == "version"
        || FLAG_OPT_NAMES.contains(&name)
        || UNS_OPT_NAMES.contains(&name)
        || FLT_OPT_NAMES.contains(&name)
        || STR_OPT_NAMES.contains(&name)
}

/// `print!` with labels in their original bytes (`text_to_bytes`).
fn print_stdout(s: &str) {
    use std::io::Write;
    let mut out = std::io::stdout().lock();
    if out
        .write_all(&text_to_bytes(s.as_bytes()))
        .and_then(|()| out.flush())
        .is_err()
    {
        die("Write error on stdout");
    }
}

/// Rewrites Rust-only hyphenated option aliases (e.g. `--strip-gappy-cols`)
/// to the C++ underscore spelling, walking the arguments like C++
/// `MyCmdLine` (the argument after a value option is its value and is left
/// unchanged), so the aliases go through the same C++-style lifecycle.
fn normalize_rust_only_dashed_aliases(args: Vec<String>) -> Vec<String> {
    let mut out = Vec::with_capacity(args.len());
    let mut expect_value = false;
    for (i, arg) in args.into_iter().enumerate() {
        if i == 0 || expect_value {
            expect_value = false;
            out.push(arg);
            continue;
        }
        if arg.len() < 2 || !arg.starts_with('-') {
            out.push(arg);
            continue;
        }
        let prefix_len = if arg.len() > 2 && arg.starts_with("--") {
            2
        } else {
            1
        };
        let (prefix, name) = arg.split_at(prefix_len);
        let mut name = name.to_string();
        if name.contains('-') && !is_cpp_option_name(&name) {
            let underscored = name.replace('-', "_");
            if is_cpp_option_name(&underscored) {
                name = underscored;
            }
        }
        expect_value = name != "version" && !FLAG_OPT_NAMES.contains(&name.as_str());
        out.push(format!("{prefix}{name}"));
    }
    out
}

fn selected_command_opt(cli: &MuscleCli) -> Option<(&'static str, &str)> {
    macro_rules! command_opt {
        ($($field:ident),+ $(,)?) => {{
            let mut selected = None;
            $(
                if let Some(value) = cli.$field.as_deref() {
                    selected = Some((stringify!($field), value));
                }
            )+
            selected
        }};
    }

    command_opt!(
        align,
        upgma5,
        msastats,
        pprog,
        pprog2,
        pprogt,
        strip_gappy,
        strip_gappy_cols,
        strip_gappy_rows,
        guide_tree_join_order,
        eadistmx,
        eadistmx_msas,
        tree_subset_nodes,
        consseq,
        super4,
        usorter,
        permute_tree,
        divide_tree,
        qscore,
        qscore_oldcode,
        qscore2,
        qscoredir,
        eacluster,
        derep,
        uclust,
        super5,
        super6,
        transaln,
        hmmdump,
        perturbhmm,
        resample,
        disperse,
        efastats,
        fa2efa,
        colscore_efa,
        qscore_efa,
        efa_bestconf,
        efa_bestcols,
        trimtoref,
        trimtoref_efa,
        efa_explode,
        relabel,
        addconfseq,
        labels2randomchaintree,
        maxcc,
        letterconf,
        letterconf_html,
        make_a2m,
        make_a2m_refseq,
        eesort,
        strip_anchors,
        profalign,
        profseq,
        protdists,
        uclustpd,
        uclustpd2,
        searchpd,
        build_guide_tree,
        test_malloc,
        upgma5_msa,
        pprog_tree,
        test,
        build_prof3,
        profprof3,
        muscle3,
        make_substmx,
        bench,
        bench_blosums,
        sweep,
        spatter,
        msaselfscore3,
        batch,
        m3ensemble,
        m3select,
        m3refine,
        addletterconfseq,
        cmp_msa,
        cmp_ref_msas,
        squeeze_inserts,
        newbench_selectpfams,
        newbench_pfamgroups,
        mustang_core,
        test_mega,
        shrub,
        super7,
        swdistmx,
        transalnref,
        mega_msas,
        masm_train,
        sw,
        swmasm,
        swmasm_seq,
        masm_stats,
        mega2,
        test_sw_aa,
        test_sw_mm,
        swtest,
        swtestmm,
        swsimple2,
        core_blocks,
    )
}

/// Options consumed directly in the Rust app dispatch glue for each command.
///
/// This table intentionally excludes options consumed deeper in translated
/// helpers; those need helper-level marking so real unused-option warnings are
/// not hidden.
#[track_caller]
pub fn app_dispatch_used_opts_for_command(cmd_name: &str) -> &'static [&'static str] {
    match cmd_name {
        "msastats" => &["max_gap_fract"],
        "derep" => &["output"],
        "consseq" => &["output", "label"],
        "fa2efa" => &["output"],
        "qscore" => &["ref", "bysequence", "verbose"],
        "qscore_oldcode" => &["ref", "verbose"],
        "qscore2" => &["ref", "max_gap_fract"],
        "qscoredir" => &["testdir", "refdir", "output", "max_gap_fract"],
        "qscore_efa" => &["ref", "output", "max_gap_fract"],
        "efastats" => &["max_gap_fract", "ref"],
        "disperse" => &["max_gap_fract"],
        "efa_bestconf" => &["output"],
        "efa_bestcols" => &["output", "minconf", "max_gap_fract", "maxcols"],
        "efa_explode" => &["prefix", "suffix"],
        "addconfseq" => &["output", "ref", "label", "confseq1"],
        "addletterconfseq" => &["ref", "output", "max_gap_fract"],
        "letterconf" => &["ref", "output", "html", "jalview", "max_gap_fract"],
        "letterconf_html" => &["ref", "output"],
        "masm_train" => &["input", "output", "label"],
        "make_a2m" => &["output", "max_gap_fract"],
        "make_a2m_refseq" => &["output", "label"],
        "core_blocks" => &["output", "min_core_block_cols", "min_core_block_seqs"],
        "make_substmx" => &["output", "label", "minpctid"],
        "squeeze_inserts" => &["output", "max_gap_fract"],
        "colscore_efa" => &["ref", "output", "max_gap_fract"],
        "cmp_ref_msas" => &["ref", "max_gap_fract"],
        "cmp_msa" => &["ref", "output"],
        "eadistmx" => &["output"],
        "eadistmx_msas" => &["output", "paircount"],
        "align" => &[
            "output",
            "minsuper",
            "consiters",
            "refineiters",
            "stratified",
            "diversified",
            "replicates",
            "mega",
        ],
        "profalign" => &[
            "input2", "output", "perturb", "s_is", "s_il", "m_is", "m_il", "is_is", "il_il",
        ],
        "profseq" => &[
            "input2", "perturb", "s_is", "s_il", "m_is", "m_il", "is_is", "il_il",
        ],
        "build_prof3" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
            "output",
        ],
        "profprof3" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
            "input2",
            "output",
            "output1",
            "output2",
            "output3",
            "output4",
        ],
        "protdists" => &["output", "threads"],
        "searchpd" => &["output", "db", "maxpd", "tsvout", "threads"],
        "eacluster" => &["minea", "output", "nt", "amino", "mega"],
        "eesort" => &["db", "output", "tsvout"],
        "maxcc" => &["output"],
        "mustang_core" => &[],
        "labels2randomchaintree" => &["output"],
        "relabel" => &["labels2", "output"],
        "resample" => &["output", "max_gap_fract", "minconf", "replicates"],
        "perturbhmm" => &[],
        "sw" => &["mega"],
        "swmasm" => &["query", "output"],
        "swmasm_seq" => &["input", "input2", "output"],
        "newbench_pfamgroups" => &["input", "output"],
        "newbench_selectpfams" => &["output"],
        "msaselfscore3" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
        ],
        "masm_stats" => &[],
        "muscle3" => &[
            "output",
            "muscle3_randomorder",
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
        ],
        "batch" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
            "indir",
            "outdir",
        ],
        "bench" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
            "refdir",
            "tsvout",
        ],
        "bench_blosums" => &["refdir", "tsvout"],
        "m3ensemble" => &["output", "replicates", "threads"],
        "m3select" => &["output", "replicates", "threads"],
        "m3refine" => &[
            "substmx",
            "gapopen",
            "center",
            "blosumpct",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
        ],
        "swdistmx" => &["guidetreeout", "threads"],
        "uclustpd" => &["maxpd", "output", "tsvout", "threads"],
        "uclustpd2" => &[
            "maxpd",
            "output",
            "tsvout",
            "output1",
            "output2",
            "centroids",
            "threads",
        ],
        "uclust" => &["output", "minea", "mega"],
        "super4" => &[
            "output",
            "nt",
            "amino",
            "threads",
            "perm",
            "mega",
            "paircount",
            "super4_minea1",
            "super4_minea2",
            "consiters",
            "refineiters",
        ],
        "super5" => &[
            "output",
            "nt",
            "amino",
            "threads",
            "perm",
            "perturb",
            "super5_minea1",
            "mega",
            "diversified",
            "replicates",
            "stratified",
            "paircount",
            "super4_minea1",
            "super4_minea2",
            "consiters",
            "refineiters",
        ],
        "super6" => &["output", "nt", "amino", "super6_maxpd1", "threads", "mega"],
        "upgma5" => &["output", "reseek", "scaledist", "eadist", "linkage"],
        "upgma5_msa" => &["output", "linkage", "threads"],
        "guide_tree_join_order" => &["output"],
        "permute_tree" => &["prefix", "output"],
        "tree_subset_nodes" => &["nodes", "output", "right"],
        "divide_tree" => &["label1", "label2", "subtreeout", "supertreeout"],
        // C++ shrub.cpp reads opt_n directly, never marking -n used.
        "shrub" => &[],
        "super7" => &["mega", "output", "shrub_size", "guidetreein"],
        "sweep" => &[
            "gridspec",
            "refdir",
            "fev",
            "blosumpct",
            "substmx",
            "treeiters",
            "gapopen",
            "center",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "threads",
        ],
        "spatter" => &[
            "warmup_pct",
            "maxiters",
            "maxfailiters",
            "triesperiter",
            "shrink",
            "gridspec",
            "spatterspec",
            "refdir",
            "output1",
            "fev",
            "blosumpct",
            "substmx",
            "gapopen",
            "center",
            "blosumparamset",
            "perturb",
            "linkage",
            "kmerdist",
            "treeiters",
            "threads",
        ],
        "mega2" => &["output", "gapopen", "gapext", "termgapopen", "termgapext"],
        "mega_msas" => &["input", "output", "mega"],
        "pprog" => &["output", "guidetreeout", "paircount"],
        "pprog2" => &["joins", "output", "paircount"],
        "pprog_tree" => &["guidetreein", "output", "paircount", "mega"],
        "pprogt" => &["guidetreein", "output", "guidetreeout", "paircount"],
        "strip_anchors" => &["output"],
        "strip_gappy" => &["output", "max_gap_fract", "max_gap_fract_row"],
        "strip_gappy_cols" => &["output", "max_gap_fract"],
        "strip_gappy_rows" => &["output", "max_gap_fract"],
        "trimtoref" => &["ref", "output"],
        "trimtoref_efa" => &["ref", "output"],
        "usorter" => &["db"],
        "transaln" => &["ref", "output"],
        "transalnref" => &["input2", "label", "output"],
        "hmmdump" => &["nt", "s_is", "s_il", "m_is", "m_il", "is_is", "il_il"],
        "test_malloc" => &[],
        "swsimple2" => &[],
        "build_guide_tree" => &[],
        "test" => &[],
        "test_mega" => &[],
        "test_sw_aa" => &[],
        "test_sw_mm" => &[],
        "swtest" => &[],
        "swtestmm" => &[],
        _ => &[],
    }
}

#[track_caller]
fn mark_app_dispatch_used_opts(cmd_name: &str, cli: &MuscleCli) {
    let substmx_set = cli.substmx.is_some();
    // C++ M3AlnParams::SetFromCmdLine reads -blosumpct/-blosumparamset only
    // without -substmx; -sweep/-spatter also read -blosumpct directly.
    let reads_blosumpct_directly = matches!(cmd_name, "sweep" | "spatter");
    for &opt in app_dispatch_used_opts_for_command(cmd_name) {
        let skip = match opt {
            "blosumparamset" => substmx_set,
            "blosumpct" => substmx_set && !reads_blosumpct_directly,
            // `if (opt(nt)) ... else if (opt(amino))` (eacluster, super4/5/6).
            "amino" => cli.nt,
            // cmd_upgma5: -scaledist only without -reseek, -eadist only
            // without either.
            "scaledist" => cli.reseek,
            "eadist" => cli.reseek || cli.scaledist,
            _ => false,
        };
        if !skip {
            set_cmd_opt_used(opt);
        }
    }
}

/// Marks option uses performed by C++ `main.cpp` before command dispatch.
#[track_caller]
pub fn mark_main_cpp_entry_opts_used(cli: &MuscleCli) {
    let _ = cli;
    set_cmd_opt_used("quiet");
    set_cmd_opt_used("log");
}

/// CLI entry point: parses MUSCLE-style command-line arguments and dispatches to the chosen subcommand.
#[track_caller]
pub fn main() {
    crate::myutils::install_cli_panic_hook();
    // `std::env::args()` panics on non-UTF-8 arguments; C++ accepts any bytes.
    let raw_args: Vec<String> = std::env::args_os()
        .map(|a| os_str_to_text(&a))
        .collect();
    // Tree walks (e.g. Newick output) recurse once per nesting level, like
    // C++; run on a large stack so deep caterpillar trees do not overflow
    // the default 8 MB main-thread stack. Only touched pages are committed.
    const CLI_STACK_SIZE: usize = 1 << 30;
    let args = raw_args.clone();
    match std::thread::Builder::new()
        .stack_size(CLI_STACK_SIZE)
        .spawn(move || main_with_args(args))
    {
        Ok(handle) => {
            if handle.join().is_err() {
                std::process::exit(1);
            }
        }
        Err(_) => main_with_args(raw_args),
    }
}

/// Raw CLI entry point for library users that want MUSCLE command-line
/// semantics without spawning the optional binary.
///
/// `raw_args` must include argv[0], matching `std::env::args()`.
///
/// Like the C++ binary, a fatal error or a clap parse error terminates the
/// process (`std::process::exit`). Calls are serialized with the library
/// builder, and C++ process-start state (rand seeds, option globals) is
/// restored before each call.
///
/// Tree walks recurse once per nesting level: the command-line binary runs
/// this on a thread with a 1 GiB stack. Do the same if the input may hold
/// very deep trees (tens of thousands of levels); an overflowing stack aborts
/// the process.
#[track_caller]
pub fn main_with_args(raw_args: Vec<String>) {
    // Serialize with the library builder: both drive the same C++-style
    // process globals, and this entry point enables die()-exits.
    let _api_guard = crate::api::API_LOCK
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    crate::api::reset_process_globals();
    set_die_process_exit_enabled(true);
    // Back to library mode when this call returns, so a later builder call
    // never exits the host process.
    struct DieExitGuard;
    impl Drop for DieExitGuard {
        fn drop(&mut self) {
            set_die_process_exit_enabled(false);
        }
    }
    let _die_exit_guard = DieExitGuard;
    // C++ main.cpp checks for -h/-help/--help on the raw argv, before
    // MyCmdLine expands `file: NAME` (so `-h` inside the file is an option).
    if raw_args
        .iter()
        .skip(1)
        .any(|arg| arg == "-h" || arg == "-help" || arg == "--help")
    {
        print!("{}", usage());
        return;
    }
    let raw_args = if raw_args.iter().any(|a| a == "file:") {
        let expanded = expand_file_args(&raw_args);
        // C++ MyCmdLine prints the usage only when the raw argc is 1; a
        // `file:` naming an empty file leaves just the program name, so C++
        // prints the banner, finds no command and exits 0.
        if expanded.len() <= 1 {
            crate::myutils::eprint_ignore_errors(&print_banner());
            return;
        }
        expanded
    } else {
        raw_args
    };
    let raw_args = normalize_rust_only_dashed_aliases(raw_args);
    match my_cmd_line_cpp_literal_action(&raw_args) {
        CppLifecycleAction::Continue => {}
        CppLifecycleAction::Exit {
            status,
            stdout,
            stderr,
        } => {
            if !stdout.is_empty() {
                print_stdout(&stdout);
            }
            if !stderr.is_empty() {
                crate::myutils::eprint_ignore_errors(&stderr);
            }
            if status != 0 {
                std::process::exit(status);
            }
            return;
        }
    }

    // Like C++ MyCmdLine: the argument after a value option is always its
    // value (even if it starts with '-'), and a repeated option keeps the
    // last value.
    let command = <MuscleCli as clap::CommandFactory>::command()
        .args_override_self(true)
        .mut_args(|arg| {
            if arg.get_action().takes_values() {
                arg.allow_hyphen_values(true)
            } else {
                arg
            }
        });
    let mut value_opt_names = std::collections::HashSet::new();
    for arg in command.get_arguments() {
        if arg.get_action().takes_values() {
            value_opt_names.extend(arg.get_long().map(str::to_string));
            value_opt_names.extend(
                arg.get_all_aliases()
                    .into_iter()
                    .flatten()
                    .map(str::to_string),
            );
        }
    }
    let mut normalized_args = Vec::new();
    let mut expect_value = false;
    for (i, arg) in raw_args.into_iter().enumerate() {
        if i == 0 || expect_value {
            expect_value = false;
            normalized_args.push(arg);
            continue;
        }
        if let Some(name) = arg.strip_prefix("--").or_else(|| arg.strip_prefix('-')) {
            expect_value = value_opt_names.contains(name);
        }
        if arg.starts_with('-')
            && !arg.starts_with("--")
            && arg.len() >= 2
            && arg.as_bytes()[1].is_ascii_alphabetic()
        {
            normalized_args.push(format!("-{arg}"));
        } else {
            normalized_args.push(arg);
        }
    }
    let cli = match command
        .try_get_matches_from(normalized_args)
        .and_then(|matches| <MuscleCli as clap::FromArgMatches>::from_arg_matches(&matches))
    {
        Ok(cli) => cli,
        Err(err) => err.exit(),
    };
    if !cli.quiet {
        crate::myutils::eprint_ignore_errors(&print_banner());
    }
    set_quiet(cli.quiet);
    set_requested_threads(cli.threads);
    // C++ LoadInput reads opt(mega) for every command that loads through it.
    set_load_input_mega_opt(cli.mega);
    // C++ `optset_perturb && opt(perturb)` is a process-global flag consulted
    // by setprobconsparams.cpp:InitProbcons. Publish it once at startup so
    // every command path picks up the same perturbation as C++.
    set_perturb_seed(cli.perturb);
    set_guidetreeout_path(cli.guidetreeout.clone());
    set_hmmin_path(cli.hmmin.clone());
    set_hmmout_path(cli.hmmout.clone());
    set_hmm_cmd_line_update(cli.s_is, cli.s_il, cli.m_is, cli.m_il, cli.is_is, cli.il_il);
    set_randomchaintree_enabled(cli.randomchaintree);
    set_input_order_enabled(cli.input_order);
    set_qscorer_bysequence(cli.bysequence);
    set_sequence_accs(cli.accs);
    set_ensemble_path_opts(cli.basename, cli.intsuffix);
    set_pprog_savedir(cli.savedir.clone());
    set_hmm_params_anchor_letter(cli.anchor_letter.as_deref());
    set_super4_calnout(cli.calnout.clone());
    if let Some(path) = cli.log.as_deref() {
        // Mirror C++ main.cpp:34 `SetLogFileName(opt(log))`.
        set_log_file_name(path);
    }
    mark_main_cpp_entry_opts_used(&cli);
    log_program_info_and_cmd_line();
    main_cpp_short_cmd_progress();
    set_pending_rand_seed(cli.randseed);
    let cmd_count = [
        cli.align.is_some(),
        cli.upgma5.is_some(),
        cli.msastats.is_some(),
        cli.pprog.is_some(),
        cli.pprog2.is_some(),
        cli.pprogt.is_some(),
        cli.strip_gappy.is_some(),
        cli.strip_gappy_cols.is_some(),
        cli.strip_gappy_rows.is_some(),
        cli.guide_tree_join_order.is_some(),
        cli.eadistmx.is_some(),
        cli.eadistmx_msas.is_some(),
        cli.tree_subset_nodes.is_some(),
        cli.consseq.is_some(),
        cli.super4.is_some(),
        cli.usorter.is_some(),
        cli.permute_tree.is_some(),
        cli.divide_tree.is_some(),
        cli.qscore.is_some(),
        cli.qscore_oldcode.is_some(),
        cli.qscore2.is_some(),
        cli.qscoredir.is_some(),
        cli.eacluster.is_some(),
        cli.derep.is_some(),
        cli.uclust.is_some(),
        cli.super5.is_some(),
        cli.super6.is_some(),
        cli.transaln.is_some(),
        cli.hmmdump.is_some(),
        cli.perturbhmm.is_some(),
        cli.resample.is_some(),
        cli.disperse.is_some(),
        cli.efastats.is_some(),
        cli.fa2efa.is_some(),
        cli.colscore_efa.is_some(),
        cli.qscore_efa.is_some(),
        cli.efa_bestconf.is_some(),
        cli.efa_bestcols.is_some(),
        cli.trimtoref.is_some(),
        cli.trimtoref_efa.is_some(),
        cli.efa_explode.is_some(),
        cli.relabel.is_some(),
        cli.addconfseq.is_some(),
        cli.labels2randomchaintree.is_some(),
        cli.maxcc.is_some(),
        cli.letterconf.is_some(),
        cli.letterconf_html.is_some(),
        cli.make_a2m.is_some(),
        cli.make_a2m_refseq.is_some(),
        cli.eesort.is_some(),
        cli.strip_anchors.is_some(),
        cli.profalign.is_some(),
        cli.profseq.is_some(),
        cli.protdists.is_some(),
        cli.uclustpd.is_some(),
        cli.uclustpd2.is_some(),
        cli.searchpd.is_some(),
        cli.build_guide_tree.is_some(),
        cli.test_malloc.is_some(),
        cli.upgma5_msa.is_some(),
        cli.pprog_tree.is_some(),
        cli.test.is_some(),
        cli.build_prof3.is_some(),
        cli.profprof3.is_some(),
        cli.muscle3.is_some(),
        cli.make_substmx.is_some(),
        cli.bench.is_some(),
        cli.bench_blosums.is_some(),
        cli.sweep.is_some(),
        cli.spatter.is_some(),
        cli.msaselfscore3.is_some(),
        cli.batch.is_some(),
        cli.m3ensemble.is_some(),
        cli.m3select.is_some(),
        cli.m3refine.is_some(),
        cli.addletterconfseq.is_some(),
        cli.cmp_msa.is_some(),
        cli.cmp_ref_msas.is_some(),
        cli.squeeze_inserts.is_some(),
        cli.newbench_selectpfams.is_some(),
        cli.newbench_pfamgroups.is_some(),
        cli.mustang_core.is_some(),
        cli.test_mega.is_some(),
        cli.shrub.is_some(),
        cli.super7.is_some(),
        cli.swdistmx.is_some(),
        cli.transalnref.is_some(),
        cli.mega_msas.is_some(),
        cli.masm_train.is_some(),
        cli.sw.is_some(),
        cli.swmasm.is_some(),
        cli.swmasm_seq.is_some(),
        cli.masm_stats.is_some(),
        cli.mega2.is_some(),
        cli.test_sw_aa.is_some(),
        cli.test_sw_mm.is_some(),
        cli.swtest.is_some(),
        cli.swtestmm.is_some(),
        cli.swsimple2.is_some(),
        cli.core_blocks.is_some(),
    ]
    .iter()
    .filter(|set| **set)
    .count();
    if cmd_count > 1 {
        die("More than one command specified");
    }
    if let Some((cmd_name, arg1)) = selected_command_opt(&cli) {
        set_arg1(arg1);
        set_cmd_opt_used(cmd_name);
        mark_app_dispatch_used_opts(cmd_name, &cli);
    }
    let out = if let Some(input_file_name) = &cli.msastats {
        progress_log_out(cmd_msastats(input_file_name, cli.max_gap_fract))
    } else if let Some(input_file_name) = &cli.derep {
        cmd_derep(input_file_name, cli.output.as_deref().unwrap_or(""));
        String::new()
    } else if let Some(input_file_name) = &cli.consseq {
        cmd_consseq(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.label.as_deref(),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.fa2efa {
        cmd_fa2efa(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.basename,
            cli.intsuffix,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.qscore {
        let (q, tc) = cmd_qscore_with_options(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.bysequence,
            cli.verbose,
        );
        progress_log_out(format!(
            "{input_file_name} Q={}, TC={}\n",
            format_percent_g3(q),
            format_percent_g3(tc)
        ))
    } else if let Some(input_file_name) = &cli.qscore_oldcode {
        let _ = cmd_qscore_oldcode_with_options(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.verbose,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.qscore2 {
        progress_log_out(cmd_qscore2(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(1.0),
        ))
    } else if let Some(input_file_name) = &cli.qscoredir {
        let _ = cmd_qscoredir(
            input_file_name,
            cli.testdir.as_deref().unwrap_or(""),
            cli.refdir.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.qscore_efa {
        progress_log_out(cmd_qscore_efa(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(1.0),
        ))
    } else if let Some(input_file_name) = &cli.efastats {
        // Writes its own ProgressLog/Progress/Log output.
        let _ = cmd_efastats(
            input_file_name,
            cli.max_gap_fract.unwrap_or(0.5),
            cli.ref_.as_deref(),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.disperse {
        progress_log_out(cmd_disperse(
            input_file_name,
            cli.max_gap_fract.unwrap_or(0.5),
        ))
    } else if let Some(input_file_name) = &cli.efa_bestconf {
        let (out, _best_total, _best_median) =
            cmd_efa_bestconf(input_file_name, cli.output.as_deref().unwrap_or(""));
        progress_log_out(out)
    } else if let Some(input_file_name) = &cli.efa_bestcols {
        let _msa = cmd_efa_bestcols(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.minconf.unwrap_or(1.0),
            cli.max_gap_fract.unwrap_or(0.5),
            cli.maxcols.unwrap_or(uint::MAX),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.efa_explode {
        let _file_names = cmd_efa_explode(
            input_file_name,
            cli.prefix.as_deref(),
            cli.suffix.as_deref(),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.addconfseq {
        // The returned text is the -output file contents.
        let _ = cmd_addconfseq(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.ref_.as_deref(),
            cli.label.as_deref(),
            cli.confseq1,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.addletterconfseq {
        // The returned text is the -output file contents.
        let _ = cmd_addletterconfseq(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(1.0),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.letterconf {
        let _msa = cmd_letterconf(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.html.as_deref().unwrap_or(""),
            cli.jalview.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(1.0),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.letterconf_html {
        cmd_letterconf_html(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.masm_train {
        cmd_masm_train(
            input_file_name,
            cli.input.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.label.as_deref(),
            |mega_file_name| mega_from_file(mega_file_name),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.masm_stats {
        let _ = cmd_masm_stats(input_file_name);
        String::new()
    } else if let Some(input_file_name) = &cli.make_a2m {
        // The returned text is the -output file contents.
        let _ = cmd_make_a2m(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
            true,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.make_a2m_refseq {
        cmd_make_a2m_refseq(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.label.as_deref(),
            true,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.core_blocks {
        // C++ core_blocks.cpp defaults: 8 cols, 8 seqs. The returned text is
        // the -output file contents.
        let _ = cmd_core_blocks(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.min_core_block_cols.unwrap_or(8),
            cli.min_core_block_seqs.unwrap_or(8),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.make_substmx {
        let _ = cmd_make_substmx(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.label.as_deref(),
            cli.minpctid,
            cli.maxpctid,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.squeeze_inserts {
        let _out_msa = cmd_squeeze_inserts(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.colscore_efa {
        // Writes its own ProgressLog summary; the returned text is the
        // -output file contents.
        let _ = cmd_colscore_efa(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.cmp_ref_msas {
        let (_qs, log) = cmd_cmp_ref_msas(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(1.0),
        );
        // C++: ProgressLog for the @CMP_REF_MSAs line, Log for the rest.
        let (first, rest) = log.split_at(log.find('\n').map_or(log.len(), |i| i + 1));
        progress_log_out(first.to_string());
        log_out(rest.to_string())
    } else if let Some(input_file_name) = &cli.cmp_msa {
        cmd_cmp_msa(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.eadistmx {
        if cli.output.as_deref().unwrap_or("").is_empty() {
            die("Must set -output");
        }
        let _dist_mx = cmd_eadistmx(
            input_file_name,
            cli.output.as_deref().unwrap(),
            |label1, label2, path| {
                let (ea, aln_path) = align_pair_flat(label1, label2);
                *path = aln_path;
                (ea, None)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.eadistmx_msas {
        if cli.output.is_none() {
            // Upstream reads the list before asserta(optset_output).
            let _ = read_strings_from_file(input_file_name);
            myassertfail("optset_output", "eadistmxmsas.cpp", 10);
        }
        let _pp = cmd_eadistmx_msas(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.paircount,
            |label, msa1, msa2, pair_count, path| {
                p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.align {
        // C++ align.cpp reads opt(perturb) only when there is one replicate.
        let rep_count = cli.replicates.unwrap_or(if cli.stratified {
            4
        } else if cli.diversified {
            100
        } else {
            1
        });
        if rep_count == 1 {
            set_cmd_opt_used("perturb");
        }
        // Upstream reads these only while aligning; -replicates 0 aligns
        // nothing (the -minsuper path marks its own via Super5). -threads
        // is marked by get_requested_thread_count, which MPC calls only
        // for two or more unique sequences (as upstream); -input_order is
        // marked by MPCFlat/Super5 SortMSA, also only reached then.
        if rep_count > 0 {
            set_cmd_opts_used(&["perm", "s_is", "s_il", "m_is", "m_il", "is_is", "il_il"]);
        }
        let perm = cli.perm.as_deref().map(str_to_treeperm);
        let (_mpc, _files, log) = cmd_align(
            input_file_name,
            cli.mega,
            cli.output.as_deref().unwrap_or(""),
            cli.minsuper,
            cli.consiters,
            cli.refineiters,
            cli.stratified,
            cli.diversified,
            cli.replicates,
            cli.perturb,
            perm,
            |hp| {
                hmm_params_cmd_line_update(
                    hp, cli.s_is, cli.s_il, cli.m_is, cli.m_il, cli.is_is, cli.il_il,
                )
            },
            |mpc, input_seqs| {
                mpc_flat_run(
                    mpc,
                    input_seqs,
                    cli.input_order,
                    |mpc| mpc_flat_calc_posteriors(mpc),
                    |mpc| {
                        mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                            upgma5_run_l75(u, "biased", guide_tree)
                        })
                    },
                    |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                    |mpc| {
                        mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                            mpc_flat_align_alns(mpc, msa1, msa2).0
                        })
                    },
                    |mpc| {
                        mpc_flat_refine(
                            mpc,
                            || libc_rand(),
                            |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
                        )
                    },
                );
                mpc.msa
                    .as_ref()
                    .expect("cmd_align missing final MSA")
                    .clone()
            },
            |input_seq_count| {
                // C++ cmd_align calls cmd_super5, which reads its own options
                // (-super5_minea1, -paircount, ...) only on this path.
                mark_app_dispatch_used_opts("super5", &cli);
                let (_s5, files, log) = cmd_super5(
                    input_file_name,
                    cli.output.as_deref().unwrap_or(""),
                    // C++ super5.cpp: -nt / -amino override GuessIsNucleo.
                    if cli.nt {
                        Some(true)
                    } else if cli.amino {
                        Some(false)
                    } else {
                        None
                    },
                    perm,
                    cli.perturb,
                    cli.super5_minea1,
                    cli.input_order,
                    // cmd_align has already loaded the input; a `.mega` file
                    // (Mega loaded without -mega) would be loaded a second
                    // time, which upstream asserts on (U52). Treat it like
                    // -mega: Super5 does not support Mega input.
                    cli.mega || MEGA_LOADED.load(std::sync::atomic::Ordering::Relaxed),
                    cli.diversified,
                    cli.replicates.is_some(),
                    cli.stratified,
                    |s5, input_seqs, perm, input_order| {
                        super5_run(
                            s5,
                            input_seqs,
                            perm,
                            input_order,
                            |d, input_seqs| {
                                derep_run(d, input_seqs, true);
                                let mut unique = MultiSequence::default();
                                derep_get_unique_seqs(d, &mut unique);
                                unique
                            },
                            |u, unique_seqs, min_ea| {
                                let _log = u_clust_run(u, unique_seqs, min_ea, |label1, label2| {
                                    align_pair_flat(label1, label2)
                                });
                                let mut centroids = MultiSequence::default();
                                u_clust_get_centroid_seqs(u, &mut centroids);
                                centroids
                            },
                            |s4, input_seqs, perm| {
                                let _log = super4_run(
                                    s4,
                                    input_seqs,
                                    perm,
                                    |s4| {
                                        super4_set_opts(
                                            s4,
                                            cli.paircount,
                                            cli.super4_minea1,
                                            cli.super4_minea2,
                                            cli.consiters,
                                            cli.refineiters,
                                        )
                                    },
                                    |ec, big_mfa, min_ea| {
                                        ea_cluster_run(ec, big_mfa, min_ea, |label1, label2| {
                                            ea_cluster_align_seq_pair(label1, label2)
                                        });
                                        ec.cluster_mfas.clone()
                                    },
                                    |mpc, cluster_mfa| {
                                        mpc_flat_run(
                                            mpc,
                                            cluster_mfa,
                                            cli.input_order,
                                            |mpc| mpc_flat_calc_posteriors(mpc),
                                            |mpc| {
                                                mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                                                    upgma5_run_l75(u, "biased", guide_tree)
                                                })
                                            },
                                            |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                                            |mpc| {
                                                mpc_flat_progressive_align(
                                                    mpc,
                                                    |mpc, msa1, msa2| {
                                                        mpc_flat_align_alns(mpc, msa1, msa2).0
                                                    },
                                                )
                                            },
                                            |mpc| {
                                                mpc_flat_refine(
                                                    mpc,
                                                    || libc_rand(),
                                                    |mpc, msa1, msa2| {
                                                        mpc_flat_align_alns(mpc, msa1, msa2).0
                                                    },
                                                )
                                            },
                                        );
                                        mpc.msa
                                            .as_ref()
                                            .expect("super5 minsuper missing cluster MSA")
                                            .clone()
                                    },
                                    |consensus_seqs| {
                                        calc_ea_dist_mx(
                                            consensus_seqs,
                                            None,
                                            |label1, label2, path| {
                                                let (ea, aln_path) =
                                                    align_pair_flat(label1, label2);
                                                *path = aln_path;
                                                (ea, None)
                                            },
                                        )
                                        .0
                                    },
                                    |guide_tree, labels, dist_mx| {
                                        let mut u = UPGMA5::default();
                                        upgma5_init(&mut u, labels, dist_mx);
                                        upgma5_run_l75(&mut u, "biased", guide_tree);
                                    },
                                    |none, abc, acb, bca, labels_a, labels_b, labels_c| {
                                        permute_tree(
                                            none, abc, acb, bca, labels_a, labels_b, labels_c,
                                        )
                                    },
                                    |pp, tree| {
                                        p_prog_run_guide_tree(pp, tree, |pp, index1, index2| {
                                            p_prog_align_and_join(
                                                pp,
                                                index1,
                                                index2,
                                                |label, msa1, msa2, pair_count, path| {
                                                    p_prog_align_ms_as_flat(
                                                        label, msa1, msa2, pair_count, path,
                                                    )
                                                },
                                            )
                                        });
                                        p_prog_get_final_msa(pp).clone()
                                    },
                                );
                            },
                        );
                        String::new()
                    },
                );
                let _ = input_seq_count;
                (files, log)
            },
        );
        // Already emitted (Progress / ProgressLog / Warning) as it happened.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.profalign {
        let (_hp, _msa) = cmd_profalign(
            input_file_name,
            cli.input2.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.perturb,
            |hp| {
                hmm_params_cmd_line_update(
                    hp, cli.s_is, cli.s_il, cli.m_is, cli.m_il, cli.is_is, cli.il_il,
                )
            },
            |mpc, pair_index| mpc_flat_calc_posterior(mpc, pair_index),
            |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.profseq {
        let (_hp, _paths) = cmd_profseq(
            input_file_name,
            cli.input2.as_deref().unwrap_or(""),
            cli.perturb,
            |hp| {
                hmm_params_cmd_line_update(
                    hp, cli.s_is, cli.s_il, cli.m_is, cli.m_il, cli.is_is, cli.il_il,
                )
            },
            |mpc, pair_index| mpc_flat_calc_posterior(mpc, pair_index),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.build_prof3 {
        // C++ profile3.cpp:341-347 loads the MSA and sets the alphabet before
        // AP.SetFromCmdLine(IsNucleo), which asserts !IsNucleo.
        let (_prof, log, _tsv) = cmd_build_prof3_with(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            |is_nucleo| {
                let mut ap = M3AlnParams::default();
                let _ = m3_aln_params_set_from_cmd_line(
                    &mut ap,
                    is_nucleo,
                    true,
                    cli.substmx.as_deref(),
                    cli.gapopen,
                    cli.center,
                    cli.blosumpct,
                    cli.blosumparamset,
                    cli.perturb,
                    cli.linkage.as_deref(),
                    cli.kmerdist.as_deref(),
                    cli.treeiters,
                );
                (ap.subst_mx_letter, ap.gap_open)
            },
        );
        // C++ `Prof.LogMe(&MSA)` writes the profile table to the log only.
        crate::log(&log);
        String::new()
    } else if let Some(input_file_name) = &cli.profprof3 {
        let mut ap = M3AlnParams::default();
        let _ = m3_aln_params_set_from_cmd_line(
            &mut ap,
            false,
            true,
            cli.substmx.as_deref(),
            cli.gapopen,
            cli.center,
            cli.blosumpct,
            cli.blosumparamset,
            cli.perturb,
            cli.linkage.as_deref(),
            cli.kmerdist.as_deref(),
            cli.treeiters,
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let (_msa, _prof1, _prof2, _prof12_msa, _prof12_path, _diff_count, _log) = cmd_profprof3(
            input_file_name,
            cli.input2.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.output1.as_deref().unwrap_or(""),
            cli.output2.as_deref().unwrap_or(""),
            cli.output3.as_deref().unwrap_or(""),
            cli.output4.as_deref().unwrap_or(""),
            &ap,
            |cm, prof1, prof2| nw_small3(cm, prof1, prof2),
            |prof1, w1, prof2, w2, subst_mx_letter, gap_open, path| {
                align_two_profs_given_path(prof1, w1, prof2, w2, subst_mx_letter, gap_open, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.protdists {
        // The returned text is the -output file contents.
        let _ = cmd_protdists_threaded(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            // C++ GetRequestedThreadCount() inside the command.
            None,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.searchpd {
        // C++ searchpd.cpp:37-41 checks in this order.
        let max_pd = cli
            .maxpd
            .unwrap_or_else(|| myassertfail("optset_maxpd", "searchpd.cpp", 37));
        let db = cli
            .db
            .as_deref()
            .unwrap_or_else(|| myassertfail("optset_db", "searchpd.cpp", 38));
        if cli.output.is_some() {
            die("Use -tsvout not -output");
        }
        let _ = cmd_searchpd_threaded(
            input_file_name,
            db,
            max_pd,
            cli.tsvout.as_deref().unwrap_or(""),
            // C++ GetRequestedThreadCount() inside the command.
            None,
        );
        // The returned text is the -tsvout file contents.
        String::new()
    } else if let Some(input_file_name) = &cli.eacluster {
        let force_nucleo = if cli.nt {
            Some(true)
        } else if cli.amino {
            Some(false)
        } else {
            None
        };
        let (_ec, _files) = cmd_eacluster(
            input_file_name,
            cli.minea.unwrap_or(0.9),
            cli.output.as_deref().unwrap_or("cluster@.afa"),
            force_nucleo,
            |label1, label2| ea_cluster_align_seq_pair(label1, label2),
        );
        String::new()
    } else if let Some(query_file_name) = &cli.eesort {
        let (_eas, _order, _tsv, _fa) = cmd_eesort(
            query_file_name,
            cli.db.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.tsvout.as_deref().unwrap_or(""),
            |label1, label2, path| {
                let (ea, aln_path) = align_pair_flat(label1, label2);
                *path = aln_path;
                f64::from(ea)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.maxcc {
        if cli.output.as_deref().unwrap_or("").is_empty() {
            die("Must set -output");
        }
        let (_best_msa, _best_msa_index, _avg_conf) =
            cmd_maxcc(input_file_name, cli.output.as_deref().unwrap());
        String::new()
    } else if let Some(input_file_name) = &cli.mustang_core {
        let _ = cmd_mustang_core(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.labels2randomchaintree {
        let _tree =
            cmd_labels2randomchaintree(input_file_name, cli.output.as_deref().unwrap_or(""));
        String::new()
    } else if let Some(input_file_name) = &cli.relabel {
        // The returned text is the -output file contents.
        let _ = cmd_relabel(
            input_file_name,
            cli.labels2.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.resample {
        if cli.output.as_deref().unwrap_or("").is_empty() {
            die("Must set -output");
        }
        let _reps = cmd_resample(
            input_file_name,
            cli.output.as_deref().unwrap(),
            cli.max_gap_fract.unwrap_or(0.5),
            cli.minconf.unwrap_or(0.5),
            cli.replicates.unwrap_or(100),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.perturbhmm {
        // C++ reads only opt(nt) (-amino is reported as not used) and
        // ProgressLogs each iteration; nothing goes to stdout.
        let iters = str_to_uint_l1278(input_file_name, false);
        let _ = cmd_perturbhmm(iters, cli.nt);
        String::new()
    } else if let Some(input_file_name) = &cli.sw {
        // C++ sw.cpp writes this text with Log() only.
        log_out(cmd_sw(input_file_name))
    } else if let Some(input_file_name) = &cli.swmasm {
        // Logs internally; the TSV goes to -output.
        let _ = cmd_swmasm(
            input_file_name,
            cli.query.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            |mega_file_name| mega_from_file(mega_file_name),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.swmasm_seq {
        // Logs internally (C++ Log only).
        let _ = cmd_swmasm_seq(
            input_file_name,
            cli.input.as_deref().unwrap_or(""),
            cli.input2.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            |mega_file_name| mega_from_file(mega_file_name),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.newbench_pfamgroups {
        let out_base = cli.output.as_deref().unwrap_or(".");
        let out_fa = format!("{out_base}/fa");
        let out_tsv = format!("{out_base}/tsv");
        cmd_newbench_pfamgroups(
            input_file_name,
            cli.input.as_deref().unwrap_or(""),
            &out_fa,
            &out_tsv,
            10,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.newbench_selectpfams {
        // The returned rows are the -output file contents, not stdout, so
        // without -output the run would be wasted (D150).
        let output = cli.output.as_deref().unwrap_or("");
        if output.is_empty() {
            die("Must set -output");
        }
        let _ = cmd_newbench_selectpfams(input_file_name, output);
        String::new()
    } else if let Some(input_file_name) = &cli.msaselfscore3 {
        // C++ msaselfscore3.cpp:9-15 loads the MSA and sets the alphabet
        // before AP.SetFromCmdLine(IsNucleo), which asserts !IsNucleo.
        let (_prof, _self_score, log) = cmd_msaselfscore3_with(input_file_name, |is_nucleo| {
            let mut ap = M3AlnParams::default();
            let _ = m3_aln_params_set_from_cmd_line(
                &mut ap,
                is_nucleo,
                true,
                cli.substmx.as_deref(),
                cli.gapopen,
                cli.center,
                cli.blosumpct,
                cli.blosumparamset,
                cli.perturb,
                cli.linkage.as_deref(),
                cli.kmerdist.as_deref(),
                cli.treeiters,
            );
            (ap.subst_mx_letter, ap.gap_open)
        });
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.muscle3 {
        let (_msa, _tree) = cmd_muscle3(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.guidetreeout.as_deref(),
            cli.muscle3_randomorder,
            |ap, is_nucleo| {
                // C++ AP.SetFromCmdLine(IsNucleo): DoLog defaults to true.
                let _ = m3_aln_params_set_from_cmd_line(
                    ap,
                    is_nucleo,
                    true,
                    cli.substmx.as_deref(),
                    cli.gapopen,
                    cli.center,
                    cli.blosumpct,
                    cli.blosumparamset,
                    cli.perturb,
                    cli.linkage.as_deref(),
                    cli.kmerdist.as_deref(),
                    cli.treeiters,
                );
            },
            |m3, ap, input_seqs| {
                muscle3_run(
                    m3,
                    ap,
                    input_seqs,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input_seqs, input_seq_weights, guide_tree| {
                        p_prog3_run(
                            pp,
                            input_seqs,
                            input_seq_weights,
                            guide_tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                )
            },
            |m3, ap, input_seqs| {
                muscle3_run_ro(
                    m3,
                    ap,
                    input_seqs,
                    |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                    |prof_a,
                     weight_a,
                     prof_b,
                     weight_b,
                     subst_mx_letter,
                     gap_open,
                     path,
                     prof_out| {
                        *prof_out = align_two_profs_given_path(
                            prof_a,
                            weight_a,
                            prof_b,
                            weight_b,
                            subst_mx_letter,
                            gap_open,
                            path,
                        );
                    },
                )
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.batch {
        let mut ap = M3AlnParams::default();
        // C++ SetFromCmdLine(false): DoLog defaults to true.
        let _ = m3_aln_params_set_from_cmd_line(
            &mut ap,
            false,
            true,
            cli.substmx.as_deref(),
            cli.gapopen,
            cli.center,
            cli.blosumpct,
            cli.blosumparamset,
            cli.perturb,
            cli.linkage.as_deref(),
            cli.kmerdist.as_deref(),
            cli.treeiters,
        );
        let _files = cmd_batch(
            input_file_name,
            cli.indir.as_deref().unwrap_or(""),
            cli.outdir.as_deref().unwrap_or(""),
            &ap,
            |m3, ap, input_seqs| {
                static BATCH_GLOBAL_INPUT_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
                let _global_input_guard = BATCH_GLOBAL_INPUT_LOCK
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                set_global_input_ms(input_seqs);
                muscle3_run(
                    m3,
                    ap,
                    input_seqs,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input_seqs, input_seq_weights, guide_tree| {
                        p_prog3_run(
                            pp,
                            input_seqs,
                            input_seq_weights,
                            guide_tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                )
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.bench {
        let mut ap = M3AlnParams::default();
        // C++ SetFromCmdLine(false): DoLog defaults to true.
        let _ = m3_aln_params_set_from_cmd_line(
            &mut ap,
            false,
            true,
            cli.substmx.as_deref(),
            cli.gapopen,
            cli.center,
            cli.blosumpct,
            cli.blosumparamset,
            cli.perturb,
            cli.linkage.as_deref(),
            cli.kmerdist.as_deref(),
            cli.treeiters,
        );
        let (_bench, log) = cmd_bench(
            input_file_name,
            cli.refdir.as_deref().unwrap_or(""),
            cli.tsvout.as_deref().unwrap_or(""),
            &ap,
            |ap, ref_name, input, ref_msa, _q2| {
                set_global_input_ms(input);
                let mut m3 = Muscle3::default();
                let final_msa = muscle3_run(
                    &mut m3,
                    ap,
                    input,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input_seqs, input_seq_weights, guide_tree| {
                        p_prog3_run(
                            pp,
                            input_seqs,
                            input_seq_weights,
                            guide_tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                );
                let mut qs = QScorer::default();
                let _ =
                    q_scorer_run_l346(&mut qs, ref_name, &final_msa, ref_msa, qscorer_bysequence());
                (qs.q as f64, qs.tc as f64)
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.bench_blosums {
        let (_bench, log, _tsv) = cmd_bench_blosums(
            input_file_name,
            cli.refdir.as_deref().unwrap_or(""),
            cli.tsvout.as_deref().unwrap_or(""),
            |ap, ref_name, input, ref_msa, _q2| {
                set_global_input_ms(input);
                let mut m3 = Muscle3::default();
                let final_msa = muscle3_run(
                    &mut m3,
                    ap,
                    input,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input_seqs, input_seq_weights, guide_tree| {
                        p_prog3_run(
                            pp,
                            input_seqs,
                            input_seq_weights,
                            guide_tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                );
                let mut qs = QScorer::default();
                let _ =
                    q_scorer_run_l346(&mut qs, ref_name, &final_msa, ref_msa, qscorer_bysequence());
                (qs.q as f64, qs.tc as f64)
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.m3ensemble {
        if cli.n.is_some() {
            myassertfail("!optset_n", "cmd_m3ensemble.cpp", 12);
        }
        if cli.output.is_none() {
            myassertfail("optset_output", "cmd_m3ensemble.cpp", 14);
        }
        if cli.output.as_deref().unwrap_or("").is_empty() {
            die("Must set -output");
        }
        // The returned EFA is the -output file contents, not stdout.
        let _ = cmd_m3ensemble(
            input_file_name,
            cli.output.as_deref().unwrap(),
            cli.replicates,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.m3select {
        cmd_m3select(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.replicates,
            // C++ GetRequestedThreadCount() inside the command.
            None,
        )
    } else if let Some(input_file_name) = &cli.m3refine {
        let (_msa, _labels, _weights, _tree, _ap, _refined, log) = cmd_m3refine(
            input_file_name,
            cli.substmx.as_deref(),
            cli.gapopen,
            cli.center,
            cli.blosumpct,
            cli.blosumparamset,
            cli.perturb,
            cli.linkage.as_deref(),
            cli.kmerdist.as_deref(),
            cli.treeiters,
            |msa, ap, weights, refined_msa| {
                m3_refine(msa, ap, weights, refined_msa, |cm, prof_a, prof_b| {
                    nw_small3(cm, prof_a, prof_b).1
                })
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.swdistmx {
        // C++ uses `opt(guidetreeout)` (swdistmx.cpp:135), not `-output`.
        cmd_swdistmx(input_file_name, cli.guidetreeout.as_deref().unwrap_or(""));
        String::new()
    } else if let Some(input_file_name) = &cli.uclustpd {
        let max_pd = cli
            .maxpd
            .unwrap_or_else(|| myassertfail("optset_maxpd", "uclustpd.cpp", 376));
        if cli.output.is_some() {
            die("Use -tsvout not -output");
        }
        let (_ud, _run_log, stats) = cmd_uclustpd(
            input_file_name,
            cli.tsvout.as_deref().unwrap_or(""),
            max_pd,
            None,
            |uc, seq_indexi, seq_indexj| {
                u_clust_pd_get_prot_dist_pair(
                    uc,
                    seq_indexi,
                    seq_indexj,
                    None,
                    |seqi, li, seqj, lj| {
                        let mut pi = PathInfo::default();
                        with_dp_mem_l17(|mem| {
                            viterbi_fast_mem(mem, seqi, li, seqj, lj, &mut pi);
                        });
                        pi
                    },
                    |row_x, row_y, col_count| {
                        get_prot_dist_l42(row_x.as_bytes(), row_y.as_bytes(), col_count)
                    },
                )
            },
        );
        // Iteration lines were shown live by u_clust_pd_run.
        u_clust_pd_stats_out(&stats);
        String::new()
    } else if let Some(input_file_name) = &cli.uclustpd2 {
        let max_pd = cli
            .maxpd
            .unwrap_or_else(|| myassertfail("optset_maxpd", "uclustpd2.cpp", 81));
        if cli.output.is_some() || cli.tsvout.is_some() {
            die("Use -output1/2");
        }
        let (_ud, _selected, _reordered, _run_log1, _stats1, _run_log2, _stats2) = cmd_uclustpd2(
            input_file_name,
            cli.output1.as_deref().unwrap_or(""),
            cli.output2.as_deref().unwrap_or(""),
            cli.centroids.as_deref().unwrap_or(""),
            max_pd,
            None,
            |uc, seq_indexi, seq_indexj| {
                u_clust_pd_get_prot_dist_pair(
                    uc,
                    seq_indexi,
                    seq_indexj,
                    None,
                    |seqi, li, seqj, lj| {
                        let mut pi = PathInfo::default();
                        with_dp_mem_l17(|mem| {
                            viterbi_fast_mem(mem, seqi, li, seqj, lj, &mut pi);
                        });
                        pi
                    },
                    |row_x, row_y, col_count| {
                        get_prot_dist_l42(row_x.as_bytes(), row_y.as_bytes(), col_count)
                    },
                )
            },
            |uc, seq_index| {
                u_clust_pd_search_all(uc, seq_index, |seq_indexi, seq_indexj| {
                    u_clust_pd_get_prot_dist_pair(
                        uc,
                        seq_indexi,
                        seq_indexj,
                        None,
                        |seqi, li, seqj, lj| {
                            let mut pi = PathInfo::default();
                            with_dp_mem_l17(|mem| {
                                viterbi_fast_mem(mem, seqi, li, seqj, lj, &mut pi);
                            });
                            pi
                        },
                        |row_x, row_y, col_count| {
                            get_prot_dist_l42(row_x.as_bytes(), row_y.as_bytes(), col_count)
                        },
                    )
                })
            },
        );
        // Run and stats lines were shown live by cmd_uclustpd2.
        String::new()
    } else if let Some(input_file_name) = &cli.uclust {
        let (_u, _centroids) = cmd_uclust(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.minea.unwrap_or(0.9),
            |label1, label2| align_pair_flat(label1, label2),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.super4 {
        let perm = cli.perm.as_deref().map(str_to_treeperm);
        let (_s4, log) = cmd_super4(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            if cli.nt {
                Some(true)
            } else if cli.amino {
                Some(false)
            } else {
                None
            },
            perm,
            cli.mega,
            |s4, input_seqs, tree_perm| {
                super4_run(
                    s4,
                    input_seqs,
                    tree_perm,
                    |s4| {
                        super4_set_opts(
                            s4,
                            cli.paircount,
                            cli.super4_minea1,
                            cli.super4_minea2,
                            cli.consiters,
                            cli.refineiters,
                        )
                    },
                    |ec, big_mfa, min_ea| {
                        ea_cluster_run(ec, big_mfa, min_ea, |label1, label2| {
                            ea_cluster_align_seq_pair(label1, label2)
                        });
                        ec.cluster_mfas.clone()
                    },
                    |mpc, cluster_mfa| {
                        mpc_flat_run(
                            mpc,
                            cluster_mfa,
                            cli.input_order,
                            |mpc| mpc_flat_calc_posteriors(mpc),
                            |mpc| {
                                mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                                    upgma5_run_l75(u, "biased", guide_tree)
                                })
                            },
                            |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                            |mpc| {
                                mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                                    mpc_flat_align_alns(mpc, msa1, msa2).0
                                })
                            },
                            |mpc| {
                                mpc_flat_refine(
                                    mpc,
                                    || libc_rand(),
                                    |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
                                )
                            },
                        );
                        mpc.msa
                            .as_ref()
                            .expect("cmd_super4 missing cluster MSA")
                            .clone()
                    },
                    |consensus_seqs| {
                        calc_ea_dist_mx(consensus_seqs, None, |label1, label2, path| {
                            let (ea, aln_path) = align_pair_flat(label1, label2);
                            *path = aln_path;
                            (ea, None)
                        })
                        .0
                    },
                    |guide_tree, labels, dist_mx| {
                        let mut u = UPGMA5::default();
                        upgma5_init(&mut u, labels, dist_mx);
                        upgma5_run_l75(&mut u, "biased", guide_tree);
                    },
                    |none, abc, acb, bca, labels_a, labels_b, labels_c| {
                        permute_tree(none, abc, acb, bca, labels_a, labels_b, labels_c)
                    },
                    |pp, tree| {
                        p_prog_run_guide_tree(pp, tree, |pp, index1, index2| {
                            p_prog_align_and_join(
                                pp,
                                index1,
                                index2,
                                |label, msa1, msa2, pair_count, path| {
                                    p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
                                },
                            )
                        });
                        p_prog_get_final_msa(pp).clone()
                    },
                )
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.super5 {
        let perm = cli.perm.as_deref().map(str_to_treeperm);
        let (_s5, _files, log) = cmd_super5(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            if cli.nt {
                Some(true)
            } else if cli.amino {
                Some(false)
            } else {
                None
            },
            perm,
            cli.perturb,
            cli.super5_minea1,
            cli.input_order,
            cli.mega,
            cli.diversified,
            cli.replicates.is_some(),
            cli.stratified,
            |s5, input_seqs, tree_perm, input_order| {
                super5_run(
                    s5,
                    input_seqs,
                    tree_perm,
                    input_order,
                    |d, input_seqs| {
                        derep_run(d, input_seqs, true);
                        let mut unique = MultiSequence::default();
                        derep_get_unique_seqs(d, &mut unique);
                        unique
                    },
                    |u, unique_seqs, min_ea| {
                        let _log = u_clust_run(u, unique_seqs, min_ea, |label1, label2| {
                            align_pair_flat(label1, label2)
                        });
                        let mut centroids = MultiSequence::default();
                        u_clust_get_centroid_seqs(u, &mut centroids);
                        centroids
                    },
                    |s4, input_seqs, tree_perm| {
                        let _log = super4_run(
                            s4,
                            input_seqs,
                            tree_perm,
                            |s4| {
                                super4_set_opts(
                                    s4,
                                    cli.paircount,
                                    cli.super4_minea1,
                                    cli.super4_minea2,
                                    cli.consiters,
                                    cli.refineiters,
                                )
                            },
                            |ec, big_mfa, min_ea| {
                                ea_cluster_run(ec, big_mfa, min_ea, |label1, label2| {
                                    ea_cluster_align_seq_pair(label1, label2)
                                });
                                ec.cluster_mfas.clone()
                            },
                            |mpc, cluster_mfa| {
                                mpc_flat_run(
                                    mpc,
                                    cluster_mfa,
                                    input_order,
                                    |mpc| mpc_flat_calc_posteriors(mpc),
                                    |mpc| {
                                        mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                                            upgma5_run_l75(u, "biased", guide_tree)
                                        })
                                    },
                                    |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                                    |mpc| {
                                        mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                                            mpc_flat_align_alns(mpc, msa1, msa2).0
                                        })
                                    },
                                    |mpc| {
                                        mpc_flat_refine(
                                            mpc,
                                            || libc_rand(),
                                            |mpc, msa1, msa2| {
                                                mpc_flat_align_alns(mpc, msa1, msa2).0
                                            },
                                        )
                                    },
                                );
                                mpc.msa
                                    .as_ref()
                                    .expect("cmd_super5 missing Super4 cluster MSA")
                                    .clone()
                            },
                            |consensus_seqs| {
                                calc_ea_dist_mx(consensus_seqs, None, |label1, label2, path| {
                                    let (ea, aln_path) = align_pair_flat(label1, label2);
                                    *path = aln_path;
                                    (ea, None)
                                })
                                .0
                            },
                            |guide_tree, labels, dist_mx| {
                                let mut u = UPGMA5::default();
                                upgma5_init(&mut u, labels, dist_mx);
                                upgma5_run_l75(&mut u, "biased", guide_tree);
                            },
                            |none, abc, acb, bca, labels_a, labels_b, labels_c| {
                                permute_tree(none, abc, acb, bca, labels_a, labels_b, labels_c)
                            },
                            |pp, tree| {
                                p_prog_run_guide_tree(pp, tree, |pp, index1, index2| {
                                    p_prog_align_and_join(
                                        pp,
                                        index1,
                                        index2,
                                        |label, msa1, msa2, pair_count, path| {
                                            p_prog_align_ms_as_flat(
                                                label, msa1, msa2, pair_count, path,
                                            )
                                        },
                                    )
                                });
                                p_prog_get_final_msa(pp).clone()
                            },
                        );
                    },
                );
                String::new()
            },
        );
        log
    } else if let Some(input_file_name) = &cli.super6 {
        let force_nucleo = if cli.nt {
            Some(true)
        } else if cli.amino {
            Some(false)
        } else {
            None
        };
        let (_s6, log) = cmd_super6(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            force_nucleo,
            cli.super6_maxpd1,
            cli.mega,
            |s6, input_seqs| {
                super6_run(
                    s6,
                    input_seqs,
                    |uc, input_seqs, seq_indexes, max_pd| {
                        let _run_log = u_clust_pd_run(
                            uc,
                            input_seqs,
                            seq_indexes,
                            max_pd,
                            None,
                            |uc, seq_index, centroids| {
                                u_clust_pd_search_parallel(
                                    uc,
                                    seq_index,
                                    centroids,
                                    |seq_indexi, seq_indexj| {
                                        u_clust_pd_get_prot_dist_pair(
                                            uc,
                                            seq_indexi,
                                            seq_indexj,
                                            None,
                                            |seqi, li, seqj, lj| {
                                                let mut mem = XDPMem::default();
                                                let mut pi = PathInfo::default();
                                                viterbi_fast_mem(
                                                    &mut mem, seqi, li, seqj, lj, &mut pi,
                                                );
                                                pi
                                            },
                                            |row_x, row_y, col_count| {
                                                get_prot_dist_l42(
                                                    row_x.as_bytes(),
                                                    row_y.as_bytes(),
                                                    col_count,
                                                )
                                            },
                                        )
                                    },
                                )
                            },
                        );
                        u_clust_pd_get_cluster_mf_as(uc)
                    },
                    |mfa1, mfa2, target_pair_count| {
                        get_prot_dist_mfa_pair(
                            mfa1,
                            mfa2,
                            target_pair_count,
                            |seqi, li, seqj, lj| {
                                get_prot_dist_seq_pair(
                                    seqi,
                                    li,
                                    seqj,
                                    lj,
                                    None,
                                    |seqi, li, seqj, lj| {
                                        let mut mem = XDPMem::default();
                                        let mut pi = PathInfo::default();
                                        viterbi_fast_mem(&mut mem, seqi, li, seqj, lj, &mut pi);
                                        pi
                                    },
                                    |row_x, row_y, col_count| {
                                        get_prot_dist_l42(
                                            row_x.as_bytes(),
                                            row_y.as_bytes(),
                                            col_count,
                                        )
                                    },
                                )
                            },
                        ) as f32
                    },
                    |guide_tree, labels, dist_mx| {
                        let mut u = UPGMA5::default();
                        upgma5_init(&mut u, labels, dist_mx);
                        upgma5_run_l75(&mut u, "biased", guide_tree);
                    },
                    |pp, tree| {
                        p_prog_run_guide_tree(pp, tree, |pp, index1, index2| {
                            p_prog_align_and_join(
                                pp,
                                index1,
                                index2,
                                |label, msa1, msa2, pair_count, path| {
                                    p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
                                },
                            )
                        });
                    },
                    |mpc, cluster_mfa| {
                        mpc_flat_run(
                            mpc,
                            cluster_mfa,
                            cli.input_order,
                            |mpc| mpc_flat_calc_posteriors(mpc),
                            |mpc| {
                                mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                                    upgma5_run_l75(u, "biased", guide_tree)
                                })
                            },
                            |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                            |mpc| {
                                mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                                    mpc_flat_align_alns(mpc, msa1, msa2).0
                                })
                            },
                            |mpc| {
                                mpc_flat_refine(
                                    mpc,
                                    || libc_rand(),
                                    |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
                                )
                            },
                        );
                        mpc.msa
                            .as_ref()
                            .expect("cmd_super6 missing cluster MSA")
                            .clone()
                    },
                )
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.upgma5 {
        let (_u, _tree, log) = cmd_upgma5(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.reseek,
            cli.scaledist,
            cli.eadist,
            cli.linkage.as_deref(),
            |u, linkage| {
                let mut tree = Tree::default();
                upgma5_run_l75(u, linkage, &mut tree);
                tree
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.upgma5_msa {
        let (_u, _tree, log) = cmd_upgma5_msa(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.linkage.as_deref(),
            |seqi, seqj, col_count| get_prot_dist_l42(seqi.as_bytes(), seqj.as_bytes(), col_count),
            |u, linkage| {
                let mut tree = Tree::default();
                upgma5_run_l75(u, linkage, &mut tree);
                tree
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.guide_tree_join_order {
        // C++ LogGuideTreeJoinOrder(): Log() only.
        log_out(cmd_guide_tree_join_order(
            input_file_name,
            cli.output.as_deref(),
        ))
    } else if let Some(input_file_name) = &cli.permute_tree {
        let (_tree_abc, _tree_acb, _tree_bca, _labels_a, _labels_b, _labels_c) =
            cmd_permute_tree(input_file_name, cli.prefix.as_deref());
        String::new()
    } else if let Some(input_file_name) = &cli.tree_subset_nodes {
        cmd_tree_subset_nodes(
            input_file_name,
            cli.nodes.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.right,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.divide_tree {
        let (_subtree, _supertree) = cmd_divide_tree(
            input_file_name,
            cli.label1.as_deref().unwrap_or(""),
            cli.label2.as_deref().unwrap_or(""),
            cli.subtreeout.as_deref().unwrap_or(""),
            cli.supertreeout.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.shrub {
        // Logs internally (C++ Log only).
        let (_shrub_lcas, _pt, _log) = cmd_shrub(input_file_name, cli.n);
        String::new()
    } else if let Some(input_file_name) = &cli.super7 {
        // C++ runs cmd_super7 for -mega too (its super7_mega command is
        // commented out in cmds.h); LoadInput reads the Mega file.
        {
            // C++ reads opt(distmxin) only when -guidetreein is not set.
            if cli.guidetreein.is_none() {
                set_cmd_opt_used("distmxin");
            }
            let mega_loaded = cli.mega
                || MEGA_STATE
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .loaded;
            let (_s7, _guide_tree, log) = cmd_super7(
                input_file_name,
                cli.output.as_deref().unwrap_or(""),
                cli.shrub_size,
                cli.guidetreein.as_deref(),
                cli.distmxin.as_deref(),
                mega_loaded,
                |u, guide_tree| upgma5_run_l75(u, "avg", guide_tree),
                |input, guide_tree| {
                    let _ = calc_guide_tree_sw_blosum62(input, guide_tree);
                },
                |s7, input_seqs, guide_tree, shrub_size| {
                    super7_run(
                        s7,
                        input_seqs,
                        guide_tree,
                        shrub_size,
                        |mpc, shrub_input| {
                            mpc_flat_run(
                                mpc,
                                shrub_input,
                                cli.input_order,
                                |mpc| mpc_flat_calc_posteriors(mpc),
                                |mpc| {
                                    mpc_flat_calc_guide_tree(mpc, |u, guide_tree| {
                                        upgma5_run_l75(u, "biased", guide_tree)
                                    })
                                },
                                |mpc| mpc_flat_consistency_parallel_pairs(mpc),
                                |mpc| {
                                    mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                                        mpc_flat_align_alns(mpc, msa1, msa2).0
                                    })
                                },
                                |mpc| {
                                    mpc_flat_refine(
                                        mpc,
                                        || libc_rand(),
                                        |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
                                    )
                                },
                            );
                            mpc.msa
                                .as_ref()
                                .expect("cmd_super7 missing shrub MSA")
                                .clone()
                        },
                        |pp, shrub_tree| {
                            p_prog_run_guide_tree(pp, shrub_tree, |pp, index1, index2| {
                                // C++ PProg::AlignAndJoin checks each join
                                // (AssertSameSeqsJoin etc.): a -guidetreein
                                // leaf repeated in two shrubs dies there.
                                p_prog_align_and_join_strict_with_savedir(
                                    pp,
                                    index1,
                                    index2,
                                    None,
                                    |label, msa1, msa2, pair_count, path| {
                                        p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
                                    },
                                )
                            });
                            p_prog_get_final_msa(pp).clone()
                        },
                    )
                },
            );
            // Done. etc. were ProgressLog()ged already.
            let _ = log;
            String::new()
        }
    } else if let Some(input_file_name) = &cli.sweep {
        let grid_spec = cli
            .gridspec
            .as_deref()
            .unwrap_or_else(|| myassertfail("optset_gridspec", "sweep.cpp", 123));
        let (_s, _bench, log, _fev) = cmd_sweep(
            input_file_name,
            cli.refdir.as_deref().unwrap_or(""),
            grid_spec,
            cli.fev.as_deref().unwrap_or(""),
            cli.blosumpct,
            cli.substmx.as_deref(),
            cli.treeiters,
            |ap| {
                // C++ SetFromCmdLine(false): DoLog defaults to true.
                let _ = m3_aln_params_set_from_cmd_line(
                    ap,
                    false,
                    true,
                    cli.substmx.as_deref(),
                    cli.gapopen,
                    cli.center,
                    cli.blosumpct,
                    cli.blosumparamset,
                    cli.perturb,
                    cli.linkage.as_deref(),
                    cli.kmerdist.as_deref(),
                    cli.treeiters,
                );
            },
            |ap, ref_name, input, ref_msa, _q2| {
                set_global_input_ms(input);
                let mut m3 = Muscle3::default();
                let final_msa = muscle3_run(
                    &mut m3,
                    ap,
                    input,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input, weights, tree| {
                        p_prog3_run(
                            pp,
                            input,
                            weights,
                            tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                );
                let mut qs = QScorer::default();
                let _ =
                    q_scorer_run_l346(&mut qs, ref_name, &final_msa, ref_msa, qscorer_bysequence());
                (qs.q as f64, qs.tc as f64)
            },
        );
        log
    } else if let Some(input_file_name) = &cli.spatter {
        let warmup_pct = cli.warmup_pct.unwrap_or_else(|| {
            die("Must set -warmup_pct");
        });
        let maxiters = cli.maxiters.unwrap_or_else(|| {
            die("Must set -maxiters");
        });
        let maxfailiters = cli.maxfailiters.unwrap_or_else(|| {
            die("Must set -maxfailiters");
        });
        let triesperiter = cli.triesperiter.unwrap_or_else(|| {
            die("Must set -triesperiter");
        });
        let shrink = cli.shrink.unwrap_or_else(|| {
            die("Must set -shrink");
        });
        let grid_spec = cli.gridspec.as_deref().unwrap_or_else(|| {
            die("Must set -gridspec");
        });
        let spatter_spec = cli.spatterspec.as_deref().unwrap_or_else(|| {
            die("Must set -spatterspec");
        });
        let (_s1, _s2, _bench, _warmup_bench, log, _output1_fev, _fev) = cmd_spatter(
            input_file_name,
            cli.refdir.as_deref().unwrap_or(""),
            warmup_pct,
            grid_spec,
            spatter_spec,
            cli.output1.as_deref().unwrap_or(""),
            cli.fev.as_deref().unwrap_or(""),
            cli.blosumpct,
            cli.substmx.as_deref(),
            maxiters,
            maxfailiters,
            triesperiter,
            shrink,
            |ap| {
                // C++ SetFromCmdLine(false): DoLog defaults to true.
                let _ = m3_aln_params_set_from_cmd_line(
                    ap,
                    false,
                    true,
                    cli.substmx.as_deref(),
                    cli.gapopen,
                    cli.center,
                    cli.blosumpct,
                    cli.blosumparamset,
                    cli.perturb,
                    cli.linkage.as_deref(),
                    cli.kmerdist.as_deref(),
                    cli.treeiters,
                );
            },
            |ap, ref_name, input, ref_msa, _q2| {
                set_global_input_ms(input);
                let mut m3 = Muscle3::default();
                let final_msa = muscle3_run(
                    &mut m3,
                    ap,
                    input,
                    |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
                    |pp, input, weights, tree| {
                        p_prog3_run(
                            pp,
                            input,
                            weights,
                            tree,
                            |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                            |prof_a,
                             weight_a,
                             prof_b,
                             weight_b,
                             subst_mx_letter,
                             gap_open,
                             path| {
                                align_two_profs_given_path(
                                    prof_a,
                                    weight_a,
                                    prof_b,
                                    weight_b,
                                    subst_mx_letter,
                                    gap_open,
                                    path,
                                )
                            },
                        );
                        pp.msa.clone()
                    },
                );
                let mut qs = QScorer::default();
                let _ =
                    q_scorer_run_l346(&mut qs, ref_name, &final_msa, ref_msa, qscorer_bysequence());
                (qs.q as f64, qs.tc as f64)
            },
        );
        log
    } else if let Some(input_file_name) = &cli.mega2 {
        let (_score, _pi, _out) = cmd_mega2(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.gapopen,
            cli.gapext,
            cli.termgapopen,
            cli.termgapext,
        );
        String::new()
    } else if let Some(input_file_name) = &cli.mega_msas {
        // As cmd_mega_msas in mega_msas.cpp: read the -input MSA, then
        // the sequences through LoadInput (FASTA unless -mega or .mega,
        // so a FASTA argument dies with "No features in FILE").
        let fasta_file_name = cli
            .input
            .as_deref()
            .unwrap_or_else(|| myassertfail("optset_input", "mega_msas.cpp", 17));
        let aln = msa_from_fasta_file_preserve_case(fasta_file_name);
        let _input_seqs = load_input(input_file_name, cli.mega);
        let _outputs =
            mega_msas_from_aln(&aln, input_file_name, cli.output.as_deref().unwrap_or(""));
        String::new()
    } else if let Some(input_file_name) = &cli.pprog {
        let (_pp, _guide_tree) = cmd_pprog(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.guidetreeout.as_deref(),
            cli.savedir.as_deref(),
            cli.paircount,
            |label, msa1, msa2, pair_count, path| {
                p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.pprog2 {
        let _pp = cmd_pprog2(
            input_file_name,
            cli.joins.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.paircount,
            cli.savedir.as_deref(),
            |label, msa1, msa2, pair_count, path| {
                p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.pprog_tree {
        if cli.guidetreein.is_none() {
            myassertfail("optset_guidetreein", "pprog_tree.cpp", 11);
        }
        let _pp = cmd_pprog_tree(
            input_file_name,
            cli.guidetreein.as_deref().unwrap(),
            cli.output.as_deref().unwrap_or(""),
            cli.paircount,
            |label, msa1, msa2, pair_count, path| {
                p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.pprogt {
        let (_pp, _guide_tree) = cmd_pprogt(
            input_file_name,
            cli.guidetreein.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            cli.guidetreeout.as_deref(),
            cli.paircount,
            |label, msa1, msa2, pair_count, path| {
                p_prog_align_ms_as_flat(label, msa1, msa2, pair_count, path)
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.strip_anchors {
        let _anchor_count = cmd_strip_anchors(input_file_name, cli.output.as_deref().unwrap_or(""));
        String::new()
    } else if let Some(input_file_name) = &cli.strip_gappy {
        let (_discard_col_count, _discard_row_count) = cmd_strip_gappy(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
            cli.max_gap_fract_row.unwrap_or(0.5),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.strip_gappy_cols {
        let _gappy_count = cmd_strip_gappy_cols(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.strip_gappy_rows {
        let _discard_count = cmd_strip_gappy_rows(
            input_file_name,
            cli.output.as_deref().unwrap_or(""),
            cli.max_gap_fract.unwrap_or(0.5),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.trimtoref {
        let _trimmed = cmd_trimtoref(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(input_file_name) = &cli.trimtoref_efa {
        let _trimmed = cmd_trimtoref_efa(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
        );
        String::new()
    } else if let Some(query_file_name) = &cli.usorter {
        // C++ usorter.cpp: DB file is opt(db); the text goes to Log() only.
        log_out(cmd_usorter(
            query_file_name,
            cli.db.as_deref().unwrap_or(""),
        ))
    } else if let Some(input_file_name) = &cli.transaln {
        let (_ta, _extended) = cmd_transaln(
            input_file_name,
            cli.ref_.as_deref().unwrap_or(""),
            cli.output.as_deref().unwrap_or(""),
            |input_label, ref_label, path| {
                let (ea, aln_path) = align_pair_flat(input_label, ref_label);
                *path = aln_path;
                ea
            },
        );
        String::new()
    } else if let Some(input_file_name) = &cli.transalnref {
        if cli.input2.is_none() {
            myassertfail("optset_input2", "transalnref.cpp", 23);
        }
        if cli.output.is_none() {
            myassertfail("optset_output", "transalnref.cpp", 24);
        }
        if cli.label.is_none() {
            myassertfail("optset_label", "transalnref.cpp", 25);
        }
        let (_ta, _extended, log) = cmd_transalnref(
            input_file_name,
            cli.input2.as_deref().unwrap(),
            cli.label.as_deref().unwrap(),
            cli.output.as_deref().unwrap(),
            |seqr, lr, seqa, la| {
                let mut mem = XDPMem::default();
                let mut pi = PathInfo::default();
                viterbi_fast_mem(&mut mem, seqr, lr, seqa, la, &mut pi);
                pi
            },
        );
        // Logs / ProgressLogs internally; C++ writes nothing to stdout.
        let _ = log;
        String::new()
    } else if let Some(input_file_name) = &cli.hmmdump {
        let _files = cmd_hmmdump(input_file_name, cli.nt, |hp| {
            hmm_params_cmd_line_update(
                hp, cli.s_is, cli.s_il, cli.m_is, cli.m_il, cli.is_is, cli.il_il,
            )
        });
        String::new()
    } else if cli.test_malloc.is_some() {
        // C++ only ProgressLogs these lines; nothing goes to stdout.
        let _ = cmd_test_malloc();
        String::new()
    } else if cli.swsimple2.is_some() {
        // C++ Log()s the score line (log file only); nothing goes to stdout.
        let _ = cmd_swsimple2();
        String::new()
    } else if cli.build_guide_tree.is_some() {
        // The upstream command is `#if 0`: it does nothing and exits 0.
        die("-build_guide_tree is not implemented")
    } else if cli.test.is_some() {
        // C++ cmd_test is enumpaths.cpp (paths go to the log only).
        let _ = cmd_test_l117();
        String::new()
    } else if cli.test_mega.is_some() {
        cmd_test_mega()
    } else if cli.test_sw_aa.is_some() {
        // C++ test_sw_aa.cpp ignores the argument: ITERS = 10000.
        let iters = 10000;
        // C++ test_sw_aa.cpp writes its results with Log() only.
        log_out(cmd_test_sw_aa(
            iters,
            |a, b, pos_a, pos_b, path| {
                let ps = PathScorerAABLOSUM62 {
                    gap_open: -3.0,
                    gap_ext: -1.0,
                    seq_a: a.to_string(),
                    seq_b: b.to_string(),
                    base: PathScorer {
                        la: a.len() as uint,
                        lb: b.len() as uint,
                        ..PathScorer::default()
                    },
                };
                path_scorer_get_local_score(
                    ps.base.la,
                    ps.base.lb,
                    pos_a,
                    pos_b,
                    path,
                    |from_state, to_state, pa, pb| {
                        path_scorer_get_score(
                            from_state,
                            to_state,
                            pa,
                            pb,
                            |pa, pb| path_scorer_aa_blosum62_get_match_score(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_mm(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_md(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_mi(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_dm(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_dd(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_im(&ps, pa, pb),
                            |pa, pb| path_scorer_aa_blosum62_get_score_ii(&ps, pa, pb),
                        )
                    },
                )
            },
            |a, b, gap_open, gap_ext| {
                let mut mem = XDPMem::default();
                sw_fast_strings_blosum62(&mut mem, a, b, gap_open, gap_ext)
            },
            |ma, pb, gap_open, gap_ext| {
                let mut mem = XDPMem::default();
                sw_fast_masm_mega_prof(&mut mem, ma, pb, gap_open, gap_ext)
            },
        ))
    } else if cli.test_sw_mm.is_some() {
        // C++ test_sw_mm.cpp writes this text with Log() only.
        log_out(cmd_test_sw_mm(
            |pos_a, pos_b, path| {
                let rows_a = split("WAQHEAW", '|');
                let ma = make_masm_a_as(&rows_a);
                let pb = make_mega_profile_aa("CTFWH");
                let mut ps = PathScorerMASMMega::default();
                path_scorer_masm_mega_init(&mut ps, &ma, &pb);
                path_scorer_get_local_score(
                    ps.base.la,
                    ps.base.lb,
                    pos_a,
                    pos_b,
                    path,
                    |from_state, to_state, pa, pb| {
                        path_scorer_get_score(
                            from_state,
                            to_state,
                            pa,
                            pb,
                            |pa, pb| path_scorer_masm_mega_get_match_score(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_mm(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_md(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_mi(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_dm(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_dd(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_im(&ps, pa, pb),
                            |pa, pb| path_scorer_masm_mega_get_score_ii(&ps, pa, pb),
                        )
                    },
                )
            },
            |ma, pb, gap_open, gap_ext| {
                let mut mem = XDPMem::default();
                sw_fast_masm_mega_prof(&mut mem, ma, pb, gap_open, gap_ext)
            },
            |ma, pb, la, lb, mut pos_a, mut pos_b, path| {
                let mut ps = PathScorerMASMMega::default();
                path_scorer_masm_mega_init(&mut ps, ma, pb);
                ps.base.la = la;
                ps.base.lb = lb;
                let mut out = String::new();
                let col_count = path.len() as uint;
                assert!(col_count > 0);
                assert_eq!(path.as_bytes()[0], b'M');
                assert_eq!(path.as_bytes()[col_count as usize - 1], b'M');
                let mut total = 0.0f32;
                let mut last_state = 'M';
                for (col, state_byte) in path.bytes().enumerate() {
                    let state = char::from(state_byte);
                    let score = path_scorer_get_score(
                        last_state,
                        state,
                        pos_a,
                        pos_b,
                        |pa, pb| path_scorer_masm_mega_get_match_score(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_mm(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_md(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_mi(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_dm(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_dd(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_im(&ps, pa, pb),
                        |pa, pb| path_scorer_masm_mega_get_score_ii(&ps, pa, pb),
                    );
                    total += score;
                    // C++ %10.3g
                    let score_s = c_fmt_g(f64::from(score), 3);
                    let total_s = c_fmt_g(f64::from(total), 3);
                    out.push_str(&format!(
                        "Col {col:3}  PosA {pos_a:3}  PosB {pos_b:3}  {last_state}{state}  {score_s:>10}  {total_s:>10}\n"
                    ));
                    match state {
                        'M' => {
                            pos_a += 1;
                            pos_b += 1;
                        }
                        'D' => pos_a += 1,
                        'I' => pos_b += 1,
                        _ => panic!("invalid path state"),
                    }
                    last_state = state;
                }
                assert!(pos_a <= ps.base.la && pos_b <= ps.base.lb);
                out
            },
        ))
    } else if cli.swtest.is_some() {
        // Logs / ProgressLogs internally.
        let _ = cmd_swtest();
        String::new()
    } else if cli.swtestmm.is_some() {
        // Logs / ProgressLogs internally.
        let _ = cmd_swtestmm();
        String::new()
    } else if cmd_count == 1 {
        die("CLI dispatch for this command is not implemented");
    } else {
        String::new()
    };
    if !out.is_empty() {
        print_stdout(&out);
    }
    if cmd_count == 1 {
        check_used_opts(false);
        log_elapsed_time_and_ram();
    }
}
