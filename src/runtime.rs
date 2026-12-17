//! Runtime diagnostics configuration shared by Scan1/Scan2/validator code.
//!
//! The hot paths still expose the historical `CIRI_TRACE_*` / `CIRI_PROFILE_*`
//! environment-variable behavior for ad hoc debugging, but the preferred entry
//! point is now the CLI. This module keeps that wiring in one place so the
//! algorithm code can query "should I trace/profile?" without knowing whether
//! the request came from an environment variable or an explicit command-line
//! flag.
//!
//! Environment reads are cached per process (2026-12-14): `std::env::var`
//! takes the process-wide environment lock and allocates on every call, so a
//! per-read-group or per-candidate query that consults the environment
//! directly serializes every rayon worker on that lock. Each switch below is
//! therefore read exactly once and memoized in a `OnceLock`; the documented
//! contract is that these variables are fixed for the lifetime of the process
//! (they are set before the binary starts), which the previous uncached reads
//! only appeared to relax.

use anyhow::Result;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::{Mutex, OnceLock};

/// Shared boolean environment-switch convention for the `CIRI_*` knobs.
///
/// A switch is off when the variable is unset, empty, or one of the boolean
/// false words (`0`, `false`, `off`, `no`, case-insensitive, surrounding
/// whitespace ignored); any other non-empty value means on (`1`, `true`, `on`,
/// `yes` or any other token). Centralizing the rule keeps the per-site
/// statics from drifting into slightly different definitions of "enabled",
/// and the explicit false words stop `CIRI_KEEP_SPILL=false` from silently
/// meaning "keep". Callers on hot paths must still memoize the result with
/// `OnceLock`; this helper only standardizes parsing.
#[inline]
pub(crate) fn env_flag(name: &'static str) -> bool {
    std::env::var(name).is_ok_and(|value| env_flag_value(&value))
}

/// Applies the boolean switch convention to one already-read value.
///
/// Split from [`env_flag`] so the word table is unit-testable without
/// mutating the process environment (which is unsound to race with other
/// threads in the test harness).
#[inline]
fn env_flag_value(value: &str) -> bool {
    !matches!(
        value.trim().to_ascii_lowercase().as_str(),
        "" | "0" | "false" | "off" | "no"
    )
}

/// Process-wide runtime diagnostics options initialized from the CLI.
struct RuntimeConfig {
    trace_reads: HashSet<String>,
    trace_writer: Option<Mutex<BufWriter<File>>>,
    perf_writer: Option<Mutex<BufWriter<File>>>,
}

static RUNTIME_CONFIG: OnceLock<RuntimeConfig> = OnceLock::new();

thread_local! {
    /// Tracks whether the current thread is inside a traced `is_bsj_hg2` call.
    ///
    /// This keeps `--trace` focused on the requested read IDs instead of turning
    /// on verbose validator branch logging for every candidate in the process.
    static TRACE_HG2_ACTIVE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Initializes the optional trace/perf outputs for the current process.
///
/// This should be called once near startup. Later calls are ignored so tests
/// and library users do not need to coordinate teardown.
pub fn init_runtime(
    trace_reads: Option<&str>,
    trace_log_path: Option<&str>,
    perf_path: Option<&str>,
) -> Result<()> {
    let reads = trace_reads
        .map(|raw| {
            raw.split(',')
                .filter_map(|token| {
                    let t = token.trim();
                    (!t.is_empty()).then(|| t.to_string())
                })
                .collect::<HashSet<_>>()
        })
        .unwrap_or_default();
    let trace_writer = match (trace_log_path, reads.is_empty()) {
        (Some(path), false) => Some(Mutex::new(BufWriter::new(File::create(path)?))),
        _ => None,
    };
    let perf_writer = match perf_path {
        Some(path) => Some(Mutex::new(BufWriter::new(File::create(path)?))),
        None => None,
    };
    let _ = RUNTIME_CONFIG.set(RuntimeConfig {
        trace_reads: reads,
        trace_writer,
        perf_writer,
    });
    Ok(())
}

/// Returns whether the given read ID is selected for targeted tracing.
#[inline]
pub fn should_trace_read(read_id: &str) -> bool {
    if let Some(config) = RUNTIME_CONFIG.get() {
        if config.trace_reads.contains(read_id) {
            return true;
        }
    }
    env_trace_reads().contains(read_id)
}

/// Returns the `CIRI_TRACE_READS` id set parsed once per process.
///
/// This predicate runs per read group in Scan1/Scan2. The previous
/// implementation re-read and re-split the environment on every call, so a
/// 16-thread run paid the environment lock plus two allocations per read
/// group even when tracing was off; the empty-set fast path below is a single
/// hash lookup.
fn env_trace_reads() -> &'static HashSet<String> {
    static READS: OnceLock<HashSet<String>> = OnceLock::new();
    READS.get_or_init(|| {
        std::env::var("CIRI_TRACE_READS")
            .map(|raw| {
                raw.split(',')
                    .map(|token| token.trim().to_string())
                    .filter(|token| !token.is_empty())
                    .collect()
            })
            .unwrap_or_default()
    })
}

/// Returns whether any CLI-provided trace reads are active.
#[inline]
pub fn cli_trace_enabled() -> bool {
    RUNTIME_CONFIG
        .get()
        .is_some_and(|config| !config.trace_reads.is_empty())
}

/// Executes a closure while enabling `is_bsj_hg2` branch tracing on this thread.
#[inline]
pub fn with_trace_hg2_scope<T>(enabled: bool, f: impl FnOnce() -> T) -> T {
    let prev = TRACE_HG2_ACTIVE.with(|flag| {
        let prev = flag.get();
        flag.set(enabled);
        prev
    });
    let out = f();
    TRACE_HG2_ACTIVE.with(|flag| flag.set(prev));
    out
}

/// Returns whether `is_bsj_hg2` branch-level trace output is active.
#[inline]
pub fn trace_hg2_enabled() -> bool {
    TRACE_HG2_ACTIVE.with(|flag| flag.get())
        || *CIRI_TRACE_HG2_ENV.get_or_init(|| env_flag("CIRI_TRACE_HG2"))
}

/// `CIRI_TRACE_HG2` parsed once per process (see `env_flag`).
static CIRI_TRACE_HG2_ENV: OnceLock<bool> = OnceLock::new();

/// Returns whether Scan1 profiling is enabled.
///
/// Called per validator candidate inside `is_bsj_hg2`; the environment half
/// of the check is memoized so the default (profiling off) costs one atomic
/// load instead of an environment read per candidate.
#[inline]
pub fn scan1_profile_enabled() -> bool {
    RUNTIME_CONFIG
        .get()
        .is_some_and(|config| config.perf_writer.is_some())
        || *CIRI_PROFILE_SCAN1_ENV.get_or_init(|| env_flag("CIRI_PROFILE_SCAN1"))
}

/// `CIRI_PROFILE_SCAN1` parsed once per process (see `env_flag`).
static CIRI_PROFILE_SCAN1_ENV: OnceLock<bool> = OnceLock::new();

/// Returns whether Scan2 profiling is enabled (see [`scan1_profile_enabled`]).
#[inline]
pub fn scan2_profile_enabled() -> bool {
    RUNTIME_CONFIG
        .get()
        .is_some_and(|config| config.perf_writer.is_some())
        || *CIRI_PROFILE_SCAN2_ENV.get_or_init(|| env_flag("CIRI_PROFILE_SCAN2"))
}

/// `CIRI_PROFILE_SCAN2` parsed once per process (see `env_flag`).
static CIRI_PROFILE_SCAN2_ENV: OnceLock<bool> = OnceLock::new();

/// Emits one targeted read-trace line either to the configured file or stderr.
pub fn emit_trace_line(line: &str) {
    if let Some(config) = RUNTIME_CONFIG.get() {
        if let Some(writer) = &config.trace_writer {
            let mut writer = writer.lock().unwrap();
            let _ = writeln!(writer, "{}", line);
            let _ = writer.flush();
            return;
        }
    }
    eprintln!("{}", line);
}

/// Emits one profiling line either to the configured file or to stderr.
pub fn emit_perf_line(line: &str) {
    if let Some(config) = RUNTIME_CONFIG.get() {
        if let Some(writer) = &config.perf_writer {
            let mut writer = writer.lock().unwrap();
            let _ = writeln!(writer, "{}", line);
            let _ = writer.flush();
            return;
        }
    }
    eprintln!("{}", line);
}

#[cfg(test)]
mod tests {
    use super::env_flag_value;

    #[test]
    fn env_flag_boolean_words_are_off() {
        for value in [
            "", " ", "0", "false", "FALSE", "False", "off", "OFF", "no", "No", " no ",
        ] {
            assert!(!env_flag_value(value), "{value:?} must be off");
        }
    }

    #[test]
    fn env_flag_any_other_non_empty_value_is_on() {
        for value in ["1", "true", "TRUE", "on", "yes", "2", "verbose", " 1 "] {
            assert!(env_flag_value(value), "{value:?} must be on");
        }
    }
}
