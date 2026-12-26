// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Parse a tab-delimited 20x20 amino-acid substitution matrix file in
/// canonical `ACDEFGHIKLMNPQRSTVWY` column/row order.
#[track_caller]
pub fn read_subst_mx_letter_from_file(file_name: &str) -> [[f32; 20]; 20] {
    let _ = progress_log(&format!("Loading {}\n", base_name(file_name)));
    let mut f = open_stdio_file(file_name);
    let mut bytes = Vec::new();
    std::io::Read::read_to_end(&mut f, &mut bytes)
        .unwrap_or_else(|e| die(&format!("Cannot read {file_name}, {}", errno_msg(&e))));
    // C++ ReadLineStdioFile drops every '\r'.
    let text = String::from_utf8_lossy(&bytes).replace('\r', "");
    let lines: Vec<&str> = text.lines().collect();
    if lines.is_empty() {
        myassertfail("Ok", "substmxfromfile.cpp", 13);
    }

    let amino_letters = *b"ACDEFGHIKLMNPQRSTVWY";
    let fields = split(lines[0], '\t');
    if fields.len() != 21 {
        myassertfail("SIZE(Fields) == 21", "substmxfromfile.cpp", 15);
    }
    for i in 0..20 {
        let s = &fields[i + 1];
        if !(s.len() == 1 && s.as_bytes()[0] == amino_letters[i]) {
            myassertfail("s.size() == 1 && s[0] == c", "substmxfromfile.cpp", 20);
        }
    }

    let mut mx = [[0.0_f32; 20]; 20];
    for i in 0..20 {
        let Some(line) = lines.get(i + 1).copied() else {
            myassertfail("Ok", "substmxfromfile.cpp", 26);
        };
        let fields = split(line, '\t');
        if fields.len() != 21 {
            myassertfail("SIZE(Fields) == 21", "substmxfromfile.cpp", 28);
        }
        let s = &fields[0];
        if !(s.len() == 1 && s.as_bytes()[0] == amino_letters[i]) {
            myassertfail("s.size() == 1 && s[0] == c", "substmxfromfile.cpp", 31);
        }
        for j in 0..20 {
            let score = str_to_float_l1209(&fields[j + 1], false) as f32;
            // Upstream accepts nan/inf and later aborts in NWSmall3.
            if !score.is_finite() {
                die(&format!(
                    "Invalid score '{}' in substitution matrix {file_name}",
                    fields[j + 1]
                ));
            }
            mx[i][j] = score;
        }
    }
    mx
}
