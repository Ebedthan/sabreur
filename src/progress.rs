// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

//! Progress display and the small formatting helpers behind sabreur's
//! console output.
//!
//! Progress is measured in *bytes of the input file consumed*, not reads:
//! the total number of reads isn't known in advance (and counting them
//! would mean reading a possibly compressed file twice), but the file size
//! is, and it works the same for plain and compressed input. The demux
//! loops only bump two global counters; a separate thread redraws the bar
//! a few times a second, so the hot loop pays almost nothing.

use std::fs::File;
use std::io::{IsTerminal, Read, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

static BYTES_READ: AtomicU64 = AtomicU64::new(0);
static RECORDS: AtomicU64 = AtomicU64::new(0);

/// Called by the demux loops once per read (or read pair).
pub fn count_record() {
    RECORDS.fetch_add(1, Ordering::Relaxed);
}

/// A reader that adds every byte it hands out to a counter.
pub struct CountingReader<R> {
    inner: R,
    counter: &'static AtomicU64,
}

impl<R> CountingReader<R> {
    pub fn new(inner: R, counter: &'static AtomicU64) -> Self {
        CountingReader { inner, counter }
    }
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.counter.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Open `path` like `niffler::send::from_path` (compression auto-detected),
/// but count the raw bytes read from the file so progress can be shown.
pub fn open_counted(path: &str) -> anyhow::Result<Box<dyn Read + Send>> {
    let file = File::open(path)?;
    let (reader, _) = niffler::send::get_reader(Box::new(CountingReader::new(file, &BYTES_READ)))?;
    Ok(reader)
}

/// A progress bar on stderr, redrawn from a background thread. Dropping it
/// stops the thread and clears the line, so it never leaves debris behind,
/// even if the run ends with an error.
pub struct Bar {
    stop: Arc<AtomicBool>,
    handle: Option<JoinHandle<()>>,
}

impl Bar {
    /// Start drawing, unless `enabled` is false or stderr isn't a terminal
    /// (output piped to a file or a CI log): then this does nothing.
    pub fn start(total_bytes: u64, enabled: bool) -> Bar {
        let stop = Arc::new(AtomicBool::new(false));
        if !enabled || total_bytes == 0 || !std::io::stderr().is_terminal() {
            return Bar { stop, handle: None };
        }
        let thread_stop = Arc::clone(&stop);
        let started = Instant::now();
        let handle = std::thread::spawn(move || {
            let mut err = std::io::stderr();
            while !thread_stop.load(Ordering::Relaxed) {
                let fraction = BYTES_READ.load(Ordering::Relaxed) as f64 / total_bytes as f64;
                let line =
                    render_line(fraction, RECORDS.load(Ordering::Relaxed), started.elapsed());
                let _ = write!(err, "\r\x1b[2K{line}");
                let _ = err.flush();
                std::thread::sleep(Duration::from_millis(100));
            }
        });
        Bar {
            stop,
            handle: Some(handle),
        }
    }
}

impl Drop for Bar {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
            let mut err = std::io::stderr();
            let _ = write!(err, "\r\x1b[2K");
            let _ = err.flush();
        }
    }
}

const BAR_WIDTH: usize = 24;

/// One line of the progress display, e.g.
/// `  [██████████░░░░░░░░░░░░░░]  42%  1.2M reads  18.4k/s  ETA 0:25`
pub fn render_line(fraction: f64, records: u64, elapsed: Duration) -> String {
    let fraction = fraction.clamp(0.0, 1.0);
    let filled = (fraction * BAR_WIDTH as f64).round() as usize;
    let bar = format!("{}{}", "█".repeat(filled), "░".repeat(BAR_WIDTH - filled));
    let secs = elapsed.as_secs_f64();
    let rate = if secs > 0.0 {
        records as f64 / secs
    } else {
        0.0
    };
    let eta = if fraction > 0.01 && secs >= 1.0 {
        format_clock(Duration::from_secs_f64(secs * (1.0 - fraction) / fraction))
    } else {
        "--:--".to_string()
    };
    format!(
        "  [{bar}] {:>3.0}%  {} reads  {}/s  ETA {eta}",
        fraction * 100.0,
        format_compact(records as f64),
        format_compact(rate),
    )
}

/// 1234567 -> "1,234,567"
pub fn format_count(n: u64) -> String {
    let digits = n.to_string();
    let groups: Vec<&str> = digits
        .as_bytes()
        .rchunks(3)
        .rev()
        .map(|chunk| std::str::from_utf8(chunk).unwrap_or(""))
        .collect();
    groups.join(",")
}

/// 950 -> "950", 12_345 -> "12.3k", 1_240_000 -> "1.24M"
pub fn format_compact(n: f64) -> String {
    if n < 1_000.0 {
        format!("{n:.0}")
    } else if n < 1_000_000.0 {
        format!("{:.1}k", n / 1_000.0)
    } else {
        format!("{:.2}M", n / 1_000_000.0)
    }
}

/// 25s -> "0:25", 3725s -> "1:02:05"
fn format_clock(d: Duration) -> String {
    let s = d.as_secs();
    if s >= 3600 {
        format!("{}:{:02}:{:02}", s / 3600, (s / 60) % 60, s % 60)
    } else {
        format!("{}:{:02}", s / 60, s % 60)
    }
}

/// 0.4s -> "0.4s", 68.9s -> "1m 09s", 4000s -> "1h 06m 40s"
pub fn format_duration(d: Duration) -> String {
    let total = d.as_secs_f64();
    if total < 10.0 {
        format!("{total:.1}s")
    } else {
        let s = total.round() as u64;
        if s < 60 {
            format!("{s}s")
        } else if s < 3600 {
            format!("{}m {:02}s", s / 60, s % 60)
        } else {
            format!("{}h {:02}m {:02}s", s / 3600, (s / 60) % 60, s % 60)
        }
    }
}

// Tests
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_format_count_adds_thousands_separators() {
        assert_eq!(format_count(0), "0");
        assert_eq!(format_count(999), "999");
        assert_eq!(format_count(1_000), "1,000");
        assert_eq!(format_count(74_992), "74,992");
        assert_eq!(format_count(1_234_567), "1,234,567");
    }

    #[test]
    fn test_format_compact_scales_units() {
        assert_eq!(format_compact(950.0), "950");
        assert_eq!(format_compact(12_345.0), "12.3k");
        assert_eq!(format_compact(1_240_000.0), "1.24M");
    }

    #[test]
    fn test_format_duration_picks_a_readable_unit() {
        assert_eq!(format_duration(Duration::from_millis(400)), "0.4s");
        assert_eq!(format_duration(Duration::from_secs(42)), "42s");
        assert_eq!(format_duration(Duration::from_secs_f64(68.9)), "1m 09s");
        assert_eq!(format_duration(Duration::from_secs(4000)), "1h 06m 40s");
    }

    #[test]
    fn test_render_line_shows_percent_reads_rate_and_eta() {
        let line = render_line(0.5, 1_000_000, Duration::from_secs(10));
        assert!(line.contains(" 50%"));
        assert!(line.contains("1.00M reads"));
        assert!(line.contains("100.0k/s"));
        // Half done after 10 s means about 10 s left.
        assert!(line.contains("ETA 0:10"));
        assert_eq!(line.matches('█').count(), 12);
        assert_eq!(line.matches('░').count(), 12);
    }

    #[test]
    fn test_render_line_has_no_eta_at_the_very_start_and_clamps_overshoot() {
        let start = render_line(0.0, 0, Duration::from_millis(100));
        assert!(start.contains("ETA --:--"));
        assert!(start.contains("  0%"));
        let over = render_line(1.7, 10, Duration::from_secs(5));
        assert!(over.contains("100%"));
        assert_eq!(over.matches('░').count(), 0);
    }

    #[test]
    fn test_counting_reader_counts_every_byte_read() {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let data = vec![7u8; 10_000];
        let mut reader = CountingReader::new(&data[..], &COUNTER);
        let mut sink = Vec::new();
        reader.read_to_end(&mut sink).unwrap();
        assert_eq!(sink.len(), 10_000);
        assert_eq!(COUNTER.load(Ordering::Relaxed), 10_000);
    }

    #[test]
    fn test_open_counted_reads_compressed_input_transparently() {
        let mut reader = open_counted("tests/test.fq.gz").unwrap();
        let mut text = Vec::new();
        reader.read_to_end(&mut text).unwrap();
        assert!(text.starts_with(b"@"));
    }

    #[test]
    fn test_bar_is_inert_when_disabled() {
        // Must neither spawn a thread nor print anything.
        let bar = Bar::start(1_000, false);
        assert!(bar.handle.is_none());
    }
}
