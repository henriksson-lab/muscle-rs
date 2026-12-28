// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Run the benchmark with the given parameter values and update top-score state, returning (Q, TC, log).
#[track_caller]
pub fn sweeper_get_score_l20<FRunBench>(
    s: &Sweeper,
    param_values: &[f32],
    subst_mx_letter: &[[f32; 20]; 20],
    ap: &mut M3AlnParams,
    top_score: &mut f64,
    top_q: &mut f64,
    top_tc: &mut f64,
    mut run_bench: FRunBench,
) -> (f64, f64, String)
where
    FRunBench: FnMut(&M3AlnParams) -> (f64, f64),
{
    assert_eq!(param_values.len() as uint, s.param_count);
    let mut gap_open = f32::MAX;
    let mut center = f32::MAX;
    let mut out = format!("{}  ", get_progress_prefix_c_str());
    let format_g4 = |d: f32| -> String { c_fmt_g(f64::from(d), 4) };
    for param_index in 0..s.param_count {
        let name = &s.param_names[param_index as usize];
        let value = param_values[param_index as usize];
        if name == "gapopen" {
            gap_open = value;
            out.push_str(&format!("gapopen={:>8}", format_g4(value)));
        } else if name == "center" {
            center = value;
            out.push_str(&format!(" center={:>8}", format_g4(value)));
        } else {
            die(&format!("SweeperGetScore bad param '{name}'"));
        }
    }

    // As in sweeper_get_score_l12.
    if gap_open == f32::MAX {
        gap_open = ap.gap_open;
    }
    if center == f32::MAX {
        center = ap.center;
    }
    m3_aln_params_update_mx(ap, subst_mx_letter, gap_open, center);
    let (q, tc) = run_bench(ap);
    out.push_str(&format!(
        "  Q={:+6.4}({:6.4}) TC={:+6.4}({:6.4})",
        q - *top_q,
        *top_q,
        tc - *top_tc,
        *top_tc
    ));
    if s.grid_counter != uint::MAX {
        let pct = 100.0 * (f64::from(s.grid_counter) / f64::from(s.grid_count));
        out.push_str(&format!(" ({pct:.2}%)"));
    }
    if s.spatter_iter != uint::MAX {
        out.push_str(&format!(
            " {}[{}/{}]",
            s.spatter_iter,
            s.spatter_try + 1,
            s.spatter_tries_per_iter
        ));
    }
    let score = tc;
    if score > *top_score {
        *top_score = score;
        *top_q = q;
        *top_tc = tc;
        out.push_str(&format!(" TC={tc:.5} <<\n"));
    } else {
        out.push_str("      \r");
    }
    (q, tc, out)
}

/// Parse a "name,delta/name,delta/..." spatter spec into parallel name and delta vectors.
pub fn parse_spatter_spec(spec: &str) -> (Vec<String>, Vec<f32>) {
    let mut names = Vec::new();
    let mut deltas = Vec::new();

    let fields = split(spec, '/');
    for spec1 in fields {
        let fields2 = split(&spec1, ',');
        if fields2.len() != 2 {
            die(&format!("Bad spec1='{spec1}'"));
        }

        let name = fields2[0].clone();
        let delta = spec_value(&fields2[1], &spec1);
        names.push(name);
        deltas.push(delta);
    }

    (names, deltas)
}

/// `spatter` command: warm up on a sample bench via grid search, then optimize parameters with spatter search.
///
/// `set_from_cmd_line` applies the command-line alignment options to the
/// parameter block (C++ `g_AP.SetFromCmdLine(false)`).
#[allow(clippy::too_many_arguments)]
#[track_caller]
pub fn cmd_spatter<FSetAp, FRunCase>(
    input_file_name: &str,
    ref_dir: &str,
    warmup_pct: uint,
    grid_spec: &str,
    spatter_spec: &str,
    output1_file_name: &str,
    fev_file_name: &str,
    blosum_pct: Option<uint>,
    subst_mx_file_name: Option<&str>,
    max_iters: uint,
    max_fail_iters: uint,
    tries_per_iter: uint,
    shrink: f32,
    set_from_cmd_line: FSetAp,
    mut run_case: FRunCase,
) -> (Sweeper, Sweeper, Bench, Bench, String, String, String)
where
    FSetAp: FnOnce(&mut M3AlnParams),
    FRunCase: FnMut(&M3AlnParams, &str, &MultiSequence, &MultiSequence, bool) -> (f64, f64),
{
    let mut ref_dir = ref_dir.to_string();
    dirize(&mut ref_dir);
    let mut bench = Bench::default();
    bench_load(&mut bench, input_file_name, &ref_dir);

    if !(warmup_pct > 0 && warmup_pct <= 100) {
        myassertfail("WarmupPct > 0 && WarmupPct <= 100", "spatter.cpp", 109);
    }
    let subst_mx_letter = if let Some(pct) = blosum_pct {
        get_subst_mx_letter_blosum(pct)
    } else if let Some(file_name) = subst_mx_file_name {
        read_subst_mx_letter_from_file(file_name)
    } else {
        get_subst_mx_letter_blosum(62)
    };

    let mut warmup_bench = Bench::default();
    bench_from_sample(&mut warmup_bench, &bench, warmup_pct);

    // C++ sets opt_quiet only here (spatter.cpp:120), after loading.
    with_quiet(true, || {
        let mut ap = M3AlnParams::default();
        set_from_cmd_line(&mut ap);
        cmd_spatter_quiet(
            bench,
            warmup_bench,
            ap,
            &subst_mx_letter,
            grid_spec,
            spatter_spec,
            output1_file_name,
            fev_file_name,
            max_iters,
            max_fail_iters,
            tries_per_iter,
            shrink,
            &mut run_case,
        )
    })
}

#[allow(clippy::too_many_arguments)]
#[track_caller]
fn cmd_spatter_quiet<FRunCase>(
    mut bench: Bench,
    mut warmup_bench: Bench,
    mut ap: M3AlnParams,
    subst_mx_letter: &[[f32; 20]; 20],
    grid_spec: &str,
    spatter_spec: &str,
    output1_file_name: &str,
    fev_file_name: &str,
    max_iters: uint,
    max_fail_iters: uint,
    tries_per_iter: uint,
    shrink: f32,
    mut run_case: FRunCase,
) -> (Sweeper, Sweeper, Bench, Bench, String, String, String)
where
    FRunCase: FnMut(&M3AlnParams, &str, &MultiSequence, &MultiSequence, bool) -> (f64, f64),
{
    // C++ only checks that -maxiters/-maxfailiters/-triesperiter/-shrink are
    // set; zero values are handled by ExploreSpatter, and Shrink is checked
    // there (after the warmup grid).
    let (names, goods, los, his, sizes) = parse_grid_spec(grid_spec);
    let (names2, start_max_deltas) = parse_spatter_spec(spatter_spec);
    if names2.len() != names.len() {
        myassertfail("SIZE(Names2) == SIZE(Names)", "spatter.cpp", 146);
    }
    for i in 0..names2.len() {
        if names2[i] != names[i] {
            myassertfail("Names2[i] == Names[i]", "spatter.cpp", 148);
        }
    }

    let mut top_score = 0.0_f64;
    let mut top_q = 0.0_f64;
    let mut top_tc = 0.0_f64;
    // Text C++ printf()s to stdout, in order. A RefCell because both the
    // score callback and ExploreSpatter's own printf lines append to it.
    let log = std::cell::RefCell::new(String::new());
    let mut output1_fev = String::new();

    let mut s1 = Sweeper {
        grid_counter: uint::MAX,
        grid_count: uint::MAX,
        spatter_iter: uint::MAX,
        ..Sweeper::default()
    };
    sweeper_set_param_names(&mut s1, &names);
    if !output1_file_name.is_empty() {
        sweeper_set_fev(&mut s1, output1_file_name);
    }
    if !goods.is_empty() {
        let (q, tc, score_log) = sweeper_get_score_l20(
            &s1,
            &goods,
            subst_mx_letter,
            &mut ap,
            &mut top_score,
            &mut top_q,
            &mut top_tc,
            |ap| {
                bench_run(&mut warmup_bench, ap, false, &mut run_case);
                (warmup_bench.mean_q, warmup_bench.mean_tc)
            },
        );
        log.borrow_mut().push_str(&score_log);
        output1_fev.push_str(&sweeper_run1(&mut s1, &goods, q, tc));
    }
    s1.grid_noise_fract = 0.1;
    let grid_fev = {
        let warmup_bench_ptr = &mut warmup_bench;
        let run_case_ref = &mut run_case;
        sweeper_explore_grid(&mut s1, &los, &his, &sizes, |s, values| {
            let (q, tc, score_log) = sweeper_get_score_l20(
                s,
                values,
                subst_mx_letter,
                &mut ap,
                &mut top_score,
                &mut top_q,
                &mut top_tc,
                |ap| {
                    bench_run(warmup_bench_ptr, ap, false, &mut *run_case_ref);
                    (warmup_bench_ptr.mean_q, warmup_bench_ptr.mean_tc)
                },
            );
            log.borrow_mut().push_str(&score_log);
            (q, tc)
        })
    };
    output1_fev.push_str(&grid_fev);

    let warmup_indexes = sweeper_get_distinct_top_indexes(&s1, 8, 0.05, 1.0);
    if warmup_indexes.is_empty() {
        myassertfail("WarmupIndexCount > 0", "spatter.cpp", 163);
    }
    let mut start_value_vec = Vec::<Vec<f32>>::new();
    for index in &warmup_indexes {
        start_value_vec.push(s1.param_values_vec[*index as usize].clone());
    }

    // C++ ProgressLog: log file, plus stderr unless quiet (it is quiet here).
    let _ = progress_log("\nWarmup done\n");
    top_score = 0.0;
    let mut s2 = Sweeper {
        grid_counter: uint::MAX,
        grid_count: uint::MAX,
        spatter_iter: uint::MAX,
        ..Sweeper::default()
    };
    sweeper_set_param_names(&mut s2, &names);
    if !fev_file_name.is_empty() {
        sweeper_set_fev(&mut s2, fev_file_name);
    }
    let fev = {
        let bench_ptr = &mut bench;
        let run_case_ref = &mut run_case;
        sweeper_explore_spatter(
            &mut s2,
            &start_value_vec,
            &start_max_deltas,
            tries_per_iter,
            max_iters,
            max_fail_iters,
            shrink,
            |s, values| {
                let (q, tc, score_log) = sweeper_get_score_l20(
                    s,
                    values,
                    subst_mx_letter,
                    &mut ap,
                    &mut top_score,
                    &mut top_q,
                    &mut top_tc,
                    |ap| {
                        bench_run(bench_ptr, ap, false, &mut *run_case_ref);
                        (bench_ptr.mean_q, bench_ptr.mean_tc)
                    },
                );
                log.borrow_mut().push_str(&score_log);
                (q, tc)
            },
            |text| log.borrow_mut().push_str(text),
        )
    };
    // C++ S2.LogTop() writes to the log file only.
    let _ = sweeper_log_top(&s2, 10);

    (
        s1,
        s2,
        bench,
        warmup_bench,
        log.into_inner(),
        output1_fev,
        fev,
    )
}
