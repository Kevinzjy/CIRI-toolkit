//! Shared progress-bar styling for the ciri CLI (Scan1, Scan2,
//! ciri-assemble, simulator).
//!
//! Every toolkit bar renders its ETA through the custom `{avg_eta}` key
//! defined here instead of indicatif's built-in `{eta}`. The template text
//! and rendering stay byte-for-byte identical to the 2026-11-29
//! `docs/03` 进度条与日志格式规范, so this is a display-semantics change
//! only and needs no user-facing wording update.

use std::time::Duration;

use indicatif::{HumanDuration, ProgressState, ProgressStyle};

/// Writes the whole-run-average ETA into the render buffer for the
/// `{avg_eta}` key (2026-12-02 user contract). indicatif's built-in
/// `{eta}` divides the remaining units by a 15-second-window
/// exponential-moving-average rate; whenever a bar stalls (tail straggler
/// bins, a heavy locus, or a large BAM block that takes minutes to decode),
/// the estimator treats the stall as a "0 steps" pseudo-update and decays
/// the rate toward ~0, so the display exploded to "thousands of years"
/// while only a handful of units remained. Extrapolating from the
/// whole-run average (`elapsed/pos`, i.e. `elapsed * remaining/pos`) is
/// stall-proof: the estimate freezes at a sane value while no increments
/// arrive, at the cost of reacting slower to mid-phase throughput
/// changes, which is the right trade-off for the toolkit's long steady
/// scan/quantification phases. Rendering mirrors indicatif's compact
/// `{eta}` output (`{:#}` HumanDuration, e.g. "2m13s") so all bars keep
/// their previous look.
fn write_avg_eta(state: &ProgressState, w: &mut dyn std::fmt::Write) {
    // The first draw can happen before any increment (pos == 0); clamping
    // to 1 keeps the extrapolation finite and shows the full-run worst
    // case until the first real sample. The value is recomputed from live
    // atomic state at every draw, so concurrent worker increments are
    // picked up automatically and only this render string depends on them.
    let _ = write!(
        w,
        "{}",
        format_avg_eta(state.pos(), state.len().unwrap_or(0), state.elapsed())
    );
}

/// Pure whole-run-average ETA computation, split from `write_avg_eta` so
/// the stall-proof extrapolation stays unit-testable without constructing
/// an indicatif `ProgressState` (its constructor is crate-private).
fn format_avg_eta(pos: u64, len: u64, elapsed: Duration) -> String {
    // Mirrors the clamp documented on `write_avg_eta`: pos == 0 renders
    // the full-run worst case instead of dividing by zero.
    let pos = pos.max(1);
    let remaining = len.saturating_sub(pos) as f64;
    let eta = elapsed.as_secs_f64() / pos as f64 * remaining;
    format!("{:#}", HumanDuration(Duration::from_secs_f64(eta)))
}

/// Builds the standard bar style with the shared average-ETA key
/// registered. All callers keep chaining `.progress_chars("#>-")` so the
/// helper stays a drop-in replacement for
/// `ProgressStyle::default_bar().template(...)`.
pub(crate) fn progress_style(template: &str) -> anyhow::Result<ProgressStyle> {
    // with_key must run before template(): template() validates that every
    // placeholder is a known key, so registration order makes template
    // typos fail fast instead of silently rendering nothing.
    ProgressStyle::default_bar()
        .with_key("avg_eta", write_avg_eta)
        .template(template)
        .map_err(|err| anyhow::anyhow!("progress bar template error: {err}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn avg_eta_is_stall_proof() {
        use std::time::Duration;
        // Halfway through: whole-run average extrapolates the same rate.
        assert_eq!(format_avg_eta(50, 100, Duration::from_secs(100)), "2m");
        // Finished bar: zero remaining renders "0s", never an explosion.
        assert_eq!(format_avg_eta(100, 100, Duration::from_secs(1000)), "0s");
        // First draw before any increment: pos clamps to 1 and shows the
        // full-run worst case (99 remaining units x 60s).
        assert_eq!(format_avg_eta(0, 100, Duration::from_secs(60)), "2h");
        // Tail with a few units left: whole-run average renders a tiny
        // value ("0s") that underestimates the straggler's true remaining
        // time but stays sane - the accepted trade-off versus indicatif's
        // EMA rate, which decays toward zero during the stall and
        // exploded to "thousands of years".
        assert_eq!(
            format_avg_eta(999_990, 1_000_000, Duration::from_secs(600)),
            "0s"
        );
    }
}
