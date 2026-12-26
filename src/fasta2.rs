// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

pub static FASTA_UPPER: std::sync::Mutex<bool> = std::sync::Mutex::new(true);

pub static FASTA_ALLOW_DIGITS: std::sync::Mutex<bool> = std::sync::Mutex::new(true);

/// Reads the next FASTA record from `file`, returning `(label, sequence)` or `None` at EOF.
#[track_caller]
pub fn get_fasta_seq(file: &mut TextFile, delete_gaps: bool) -> Option<(String, String)> {
    loop {
        let c = text_file_get_char(file)?;
        if c != b'>' {
            die("Invalid file format, expected '>' to start FASTA label");
        }

        let mut label = Vec::new();
        loop {
            // Test for real end of data: `text_file_get_char` synthesizes a
            // final '\n', but C++ fgetc() returns EOF for a label that is
            // not newline-terminated.
            if file.pushed_back.is_none() && file.pos >= file.data.len() {
                die("End-of-file or input error in FASTA label");
            }
            let Some(c) = text_file_get_char(file) else {
                die("End-of-file or input error in FASTA label");
            };
            if c == b'\n' || c == b'\r' {
                break;
            }
            label.push(c);
        }

        let mut seq = Vec::new();
        let mut previous_char = b'\n';
        loop {
            let Some(mut c) = text_file_get_char(file) else {
                break;
            };
            if c == b'>' {
                if previous_char == b'\n' || previous_char == b'\r' {
                    file.pushed_back = Some(c);
                    break;
                }
                die("Unexpected '>' in FASTA sequence data");
            } else if is_c_space(c) {
            } else if c == b'-' || c == b'.' {
                if !delete_gaps {
                    seq.push(c);
                }
            } else if (c as char).is_ascii_alphabetic() {
                if *FASTA_UPPER
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                {
                    c = c.to_ascii_uppercase();
                }
                seq.push(c);
            } else if *FASTA_ALLOW_DIGITS
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                && (c as char).is_ascii_digit()
            {
                seq.push(c);
            } else if (c as char).is_ascii_graphic() || c == b' ' {
                warning(&format!(
                    "Invalid character '{}' in FASTA sequence data, ignored",
                    c as char
                ));
                continue;
            } else {
                warning(&format!(
                    "Invalid byte hex {c:02x} in FASTA sequence data, ignored"
                ));
                continue;
            }
            previous_char = c;
        }

        if seq.is_empty() {
            continue;
        }
        return Some((
            String::from_utf8_lossy(&label).into_owned(),
            String::from_utf8_lossy(&seq).into_owned(),
        ));
    }
}
