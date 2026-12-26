// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Formats a distance matrix as a human-readable log table.
#[track_caller]
pub fn log_dist_mx(msg: &str, mx: &[Vec<f32>]) -> String {
    let mut out = String::new();
    let format_g3 = |d: f32| -> String {
        c_fmt_g(f64::from(d), 3)
    };
    out.push('\n');
    out.push_str(&format!("LogDistMx({msg})\n"));
    let row_count = mx.len();
    assert!(row_count > 0);
    for row in 0..row_count {
        out.push_str(&format!("[{row:5}]  "));
        let col_count = mx[row].len();
        for col in 0..col_count {
            let x = mx[row][col];
            if x == f32::MAX {
                out.push_str(&format!("  {:>7.7}", "*"));
            } else if x == LOG_ZERO {
                out.push_str(&format!("  {:>7.7}", "."));
            } else {
                out.push_str(&format!("  {:>7}", format_g3(x)));
            }
        }
        out.push('\n');
    }
    out
}
