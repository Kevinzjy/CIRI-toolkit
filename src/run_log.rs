//! First-class run-log writers shared by the pipeline entry points.
//!
//! `ciri` and `ciri-assemble` both write the same
//! `timestamp [INFO] label : message` protocol into `<prefix>.log` so a long
//! run leaves a durable record without re-capturing terminal output. The line
//! format lives here so the two entry points cannot drift apart, and the
//! cohort logger is an owned per-run object instead of a process-wide static:
//! library callers and tests may run several assemblies in one process, and
//! two runs must never share (or race on) one log file handle.

use anyhow::Result;
use chrono::Local;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::Mutex;

/// Formats one INFO line in the shared run-log protocol.
#[inline]
pub(crate) fn format_info_line(label: &str, msg: &str) -> String {
    let now = Local::now().format("%Y-%m-%d %H:%M:%S");
    format!("{} [INFO] {:<18}: {}", now, label, msg)
}

/// Per-run INFO logger for `ciri-assemble`.
///
/// Lines go to stderr for the live terminal (progress bars are stderr-only,
/// so the terminal stream stays coherent) and are mirrored to
/// `<prefix>.log`. The file is wrapped in a `Mutex` because phase 3 emits
/// opt-in per-bin profile lines from rayon workers; the lock is uncontended
/// in normal runs (a handful of lines per stage).
pub(crate) struct CohortLogger {
    /// `<prefix>.log` mirror; `None` for the stderr-only logger used by tests.
    file: Mutex<Option<BufWriter<File>>>,
}

impl CohortLogger {
    /// Opens `<prefix>.log` for the current cohort run.
    ///
    /// Truncated per run, matching the overwrite semantics of every other
    /// `<prefix>.*` output. Creation is a hard error - like any other output
    /// file, an unwritable log path means the run must not start - while
    /// later mirror writes fail soft: losing the log file mid-run must not
    /// abort a multi-hour cohort job. This replaces the former
    /// `OnceLock::set` global, whose `let _ = set(...)` swallowed the
    /// already-initialized case silently.
    pub(crate) fn create(prefix: &str) -> Result<Self> {
        let writer = BufWriter::new(File::create(format!("{}.log", prefix))?);
        Ok(Self {
            file: Mutex::new(Some(writer)),
        })
    }

    /// Builds a logger without a file mirror (unit tests, library callers).
    ///
    /// Test-only in practice: every binary entry point opens a real
    /// `<prefix>.log`, so the non-test build does not need this constructor.
    #[cfg(test)]
    pub(crate) fn stderr_only() -> Self {
        Self {
            file: Mutex::new(None),
        }
    }

    /// Emits one `timestamp [INFO] label : message` line.
    pub(crate) fn info(&self, label: &str, msg: &str) {
        let line = format_info_line(label, msg);
        eprintln!("{}", line);
        // Fail soft on both write errors and lock poisoning: the terminal
        // copy already went out, and a panic elsewhere must not turn every
        // later log line into a second failure.
        if let Ok(mut guard) = self.file.lock() {
            if let Some(writer) = guard.as_mut() {
                let _ = writeln!(writer, "{}", line);
                let _ = writer.flush();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn info_line_uses_shared_padded_label_protocol() {
        let line = format_info_line("Isoform output", "Writing bedpe...");
        let body = line.split_once(" [INFO] ").expect("timestamp prefix").1;
        assert_eq!(
            body,
            format!("{:<18}: {}", "Isoform output", "Writing bedpe...")
        );
    }

    #[test]
    fn create_truncates_and_mirrors_lines() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("cohort");
        std::fs::write(prefix.with_extension("log"), "stale line\n").unwrap();
        let logger = CohortLogger::create(prefix.to_str().unwrap()).unwrap();
        logger.info("Matrix output", "Writing bsj matrix...");
        let text = std::fs::read_to_string(prefix.with_extension("log")).unwrap();
        assert_eq!(text.lines().count(), 1);
        assert!(text.contains(" [INFO] Matrix output     : Writing bsj matrix..."));
    }
}
