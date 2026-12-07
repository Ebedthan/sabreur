// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

//! Structured run report: a JSON file (for pipelines to parse) plus a
//! human-readable summary (for a person to skim), both written next to a
//! run's demultiplexed output. Captures what a later reader of the output
//! would otherwise have to reconstruct from logs or guesswork: which
//! sabreur version and parameters produced this output, which input files
//! went in, and how many reads landed where -- split by sample, and for
//! each sample by whether every barcode component matched exactly or only
//! within the allowed tolerance.

use std::io::Write;
use std::path::{Path, PathBuf};

use anyhow::Context;
use serde::Serialize;

#[derive(Debug, Serialize)]
pub struct RunReport {
    pub tool: &'static str,
    pub version: &'static str,
    pub generated_at: String,
    pub mode: &'static str,
    pub dual_index: bool,
    pub parameters: Parameters,
    pub inputs: Inputs,
    pub samples: Vec<SampleReport>,
    pub unknown: u32,
    /// Only present for dual/combinatorial-index runs, where an index hop
    /// is structurally possible.
    pub hopped: Option<u32>,
    pub total_records: u64,
    pub walltime_seconds: f64,
}

#[derive(Debug, Serialize)]
pub struct Parameters {
    pub errors: u8,
    pub long_read: bool,
    pub search_window: usize,
    pub allow_ambiguous_barcodes: bool,
}

#[derive(Debug, Serialize)]
pub struct Inputs {
    pub barcode_file: FileIdentity,
    pub forward: FileIdentity,
    pub reverse: Option<FileIdentity>,
}

/// Enough to tell, after the fact, whether a report was produced from the
/// input files it claims: path, size, and last-modified time. Not a
/// cryptographic guarantee (a hash would be, at the cost of a full extra
/// read of every input), but cheap and enough to catch the common case of
/// "which version of this file did I actually run."
#[derive(Debug, Serialize)]
pub struct FileIdentity {
    pub path: String,
    pub size_bytes: Option<u64>,
    pub modified: Option<String>,
}

impl FileIdentity {
    pub fn of(path: &str) -> Self {
        let meta = std::fs::metadata(path).ok();
        let size_bytes = meta.as_ref().map(|m| m.len());
        let modified = meta
            .and_then(|m| m.modified().ok())
            .map(|t| chrono::DateTime::<chrono::Utc>::from(t).to_rfc3339());
        FileIdentity {
            path: path.to_string(),
            size_bytes,
            modified,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct SampleReport {
    pub names: Vec<String>,
    pub total: u32,
    /// Every required barcode component matched with zero distance.
    pub exact: u32,
    /// Assigned to this sample, but at least one component only matched
    /// within tolerance (a mismatch, for Hamming matching, or an edit,
    /// for edit-distance matching).
    pub mismatched: u32,
}

impl RunReport {
    /// Render the human-readable summary (what `run_report.txt` holds).
    pub fn render_human(&self) -> String {
        let mut out = String::new();
        out.push_str(&format!("{} v{} run report\n", self.tool, self.version));
        out.push_str(&format!("generated: {}\n", self.generated_at));
        out.push_str(&format!(
            "mode: {}{}\n",
            self.mode,
            if self.dual_index {
                " (dual-index)"
            } else {
                " (single-index)"
            }
        ));
        out.push_str(&format!("walltime: {:.3}s\n\n", self.walltime_seconds));

        out.push_str("parameters:\n");
        out.push_str(&format!("  errors:         {}\n", self.parameters.errors));
        if self.parameters.long_read {
            out.push_str(&format!(
                "  window:         {}\n",
                self.parameters.search_window
            ));
        }
        out.push_str(&format!(
            "  allow-ambiguous-barcodes: {}\n\n",
            self.parameters.allow_ambiguous_barcodes
        ));

        out.push_str("inputs:\n");
        out.push_str(&format!(
            "  barcode file: {}\n",
            self.inputs.barcode_file.path
        ));
        out.push_str(&format!("  forward:      {}\n", self.inputs.forward.path));
        if let Some(reverse) = &self.inputs.reverse {
            out.push_str(&format!("  reverse:      {}\n", reverse.path));
        }
        out.push('\n');

        out.push_str("per-sample counts (total / exact / mismatched):\n");
        for sample in &self.samples {
            out.push_str(&format!(
                "  {:<30} {:>10} {:>10} {:>10}\n",
                sample.names.join("/"),
                sample.total,
                sample.exact,
                sample.mismatched
            ));
        }
        out.push('\n');

        out.push_str(&format!("unknown/unmatched: {}\n", self.unknown));
        if let Some(hopped) = self.hopped {
            out.push_str(&format!("index hops:        {}\n", hopped));
        }
        out.push_str(&format!("total records:     {}\n", self.total_records));

        out
    }

    /// The short summary printed to the console at the end of a run: how
    /// long it took, how many reads, and where each sample's reads went.
    /// (`run_report.txt` holds the full detail.)
    pub fn render_console_summary(&self, report_path: &Path) -> String {
        use crate::progress::{format_count, format_duration};

        let mut rows: Vec<(String, u64)> = self
            .samples
            .iter()
            .map(|s| (s.names.join("/"), s.total as u64))
            .collect();
        rows.push(("unknown".to_string(), self.unknown as u64));
        if let Some(hopped) = self.hopped {
            rows.push(("index hops".to_string(), hopped as u64));
        }

        let name_width = rows.iter().map(|(name, _)| name.len()).max().unwrap_or(0);
        let total = self.total_records.max(1) as f64;

        let mut out = format!(
            "done in {} \u{b7} {} reads\n\n",
            format_duration(std::time::Duration::from_secs_f64(self.walltime_seconds)),
            format_count(self.total_records)
        );
        for (name, count) in &rows {
            out.push_str(&format!(
                "  {:<name_width$}  {:>11}  {:>5.1}%\n",
                name,
                format_count(*count),
                *count as f64 / total * 100.0
            ));
        }
        out.push_str(&format!("\nreport: {}", report_path.display()));
        out
    }

    /// Write both `run_report.json` and `run_report.txt` into `dir`
    /// (normally the run's output directory). Best-effort: a failure
    /// here is reported to the caller but should never be treated as
    /// fatal to a run that otherwise completed -- the demultiplexed
    /// output is the primary deliverable, the report is provenance on
    /// top of it.
    pub fn write_to_dir(&self, dir: &Path) -> anyhow::Result<(PathBuf, PathBuf)> {
        let json_path = dir.join("run_report.json");
        let txt_path = dir.join("run_report.txt");

        let json =
            serde_json::to_string_pretty(self).context("Failed to serialize run report to JSON")?;
        std::fs::write(&json_path, json)
            .with_context(|| format!("Failed to write '{}'", json_path.display()))?;

        let mut txt_file = std::fs::File::create(&txt_path)
            .with_context(|| format!("Failed to create '{}'", txt_path.display()))?;
        txt_file
            .write_all(self.render_human().as_bytes())
            .with_context(|| format!("Failed to write '{}'", txt_path.display()))?;

        Ok((json_path, txt_path))
    }
}

// Tests -----------------------------------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    fn sample_report() -> RunReport {
        RunReport {
            tool: "sabreur",
            version: "1.0.0",
            generated_at: "2026-01-01T00:00:00+00:00".to_string(),
            mode: "single-end",
            dual_index: false,
            parameters: Parameters {
                errors: 1,
                long_read: false,
                search_window: 20,
                allow_ambiguous_barcodes: false,
            },
            inputs: Inputs {
                barcode_file: FileIdentity::of("tests/does_not_exist.tsv"),
                forward: FileIdentity::of("tests/test.fa.gz"),
                reverse: None,
            },
            samples: vec![
                SampleReport {
                    names: vec!["sample_A".to_string()],
                    total: 10,
                    exact: 8,
                    mismatched: 2,
                },
                SampleReport {
                    names: vec!["sample_B".to_string()],
                    total: 5,
                    exact: 5,
                    mismatched: 0,
                },
            ],
            unknown: 3,
            hopped: None,
            total_records: 18,
            walltime_seconds: 0.042,
        }
    }

    #[test]
    fn test_file_identity_of_existing_file_has_size_and_mtime() {
        let id = FileIdentity::of("tests/test.fa.gz");
        assert_eq!(id.path, "tests/test.fa.gz");
        assert!(id.size_bytes.is_some());
        assert!(id.modified.is_some());
    }

    #[test]
    fn test_file_identity_of_missing_file_has_no_size_or_mtime_but_keeps_path() {
        // A report must never fail to build just because an input path
        // can no longer be stat'd by the time it's written -- it should
        // record what it can and leave the rest empty.
        let id = FileIdentity::of("tests/does_not_exist.tsv");
        assert_eq!(id.path, "tests/does_not_exist.tsv");
        assert!(id.size_bytes.is_none());
        assert!(id.modified.is_none());
    }

    #[test]
    fn test_json_round_trips_the_key_fields() {
        let report = sample_report();
        let json = serde_json::to_string(&report).unwrap();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();

        assert_eq!(value["version"], "1.0.0");
        assert_eq!(value["unknown"], 3);
        assert_eq!(value["hopped"], serde_json::Value::Null);
        assert_eq!(value["total_records"], 18);
        assert_eq!(value["samples"][0]["names"][0], "sample_A");
        assert_eq!(value["samples"][0]["exact"], 8);
        assert_eq!(value["samples"][0]["mismatched"], 2);
    }

    #[test]
    fn test_human_summary_includes_per_sample_counts_and_totals() {
        let report = sample_report();
        let text = report.render_human();

        assert!(text.contains("sample_A"));
        assert!(text.contains("sample_B"));
        assert!(text.contains("unknown/unmatched: 3"));
        assert!(text.contains("total records:     18"));
        // Single-index run: no index-hop line at all.
        assert!(!text.contains("index hops"));
    }

    #[test]
    fn test_human_summary_includes_hop_line_for_dual_index_runs() {
        let mut report = sample_report();
        report.dual_index = true;
        report.hopped = Some(4);
        let text = report.render_human();
        assert!(text.contains("index hops:        4"));
    }

    #[test]
    fn test_write_to_dir_creates_both_files_with_expected_content() {
        let dir = tempfile::tempdir().unwrap();
        let report = sample_report();

        let (json_path, txt_path) = report.write_to_dir(dir.path()).unwrap();
        assert!(json_path.ends_with("run_report.json"));
        assert!(txt_path.ends_with("run_report.txt"));

        let json_content = std::fs::read_to_string(&json_path).unwrap();
        assert!(json_content.contains("\"total_records\": 18"));

        let txt_content = std::fs::read_to_string(&txt_path).unwrap();
        assert!(txt_content.contains("sample_A"));
    }

    #[test]
    fn test_console_summary_lists_samples_unknown_and_shares() {
        let mut report = sample_report();
        report.walltime_seconds = 68.9;
        report.hopped = Some(2);
        let text = report.render_console_summary(Path::new("out/run_report.txt"));

        assert!(text.starts_with("done in 1m 09s"));
        assert!(text.contains("18 reads"));
        assert!(text.contains("sample_A"));
        assert!(text.contains("unknown"));
        assert!(text.contains("index hops"));
        assert!(text.contains("report: out/run_report.txt"));
        // sample_A: 10 of 18 reads.
        assert!(text.contains(" 55.6%"));
    }

    #[test]
    fn test_console_summary_has_no_hop_row_for_single_index_runs() {
        let report = sample_report();
        let text = report.render_console_summary(Path::new("r.txt"));
        assert!(!text.contains("index hops"));
    }
}
