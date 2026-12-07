// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::process;
use std::time::Instant;

use anyhow::{anyhow, Context};
use clap::Parser;
use cli::Cli;
use log::{error, info, warn};

mod barcode;
mod cli;
mod demux;
mod matching;
mod report;
mod utils;

/// `EX_CANTCREAT` from sysexits.h: a (user-specified) output path
/// couldn't be created. Inlined rather than pulled in from a dependency
/// for one constant used at a single call site.
const EXIT_CANTCREAT: i32 = 73;

fn main() -> anyhow::Result<()> {
    let start_time = Instant::now();
    let cli = Cli::parse();

    utils::setup_logging(cli.quiet)?; // Settting up logging
    let forward_format = utils::which_format(&cli.forward)?;
    let mut output_format = forward_format;
    let errors = cli.tolerance();
    let level = utils::to_niffler_level(cli.level);

    // Handle compression
    if let Some(fmt_str) = cli.format {
        output_format = utils::to_niffler_format(fmt_str)?;
        info!(
            "Output files will {} compressed",
            utils::to_compression_ext(output_format)
        );
    }

    // Determine mode
    let is_pe = cli.reverse.is_some();
    if cli.long_read && is_pe {
        return Err(anyhow!(
            "--long-read cannot be combined with a reverse file: long-read platforms \
             (Oxford Nanopore, PacBio) aren't sequenced as paired-end reads."
        ));
    }
    info!(
        "sabreur v{} starting up in {} mode",
        env!("CARGO_PKG_VERSION"),
        if cli.long_read {
            "long-read"
        } else if is_pe {
            "paired-end"
        } else {
            "single-end"
        }
    );

    // Read and validate the barcode file up front, before touching the
    // output directory, so a malformed barcode file fails fast without
    // side effects on disk.
    let barcode_content = fs::read_to_string(&cli.barcode)?;
    let table = barcode::parse_barcode_table(&barcode_content)
        .with_context(|| format!("Invalid barcode file '{}'", cli.barcode))?;

    if table.paired != is_pe {
        return Err(anyhow!(
            "Barcode file '{}' is set up for {} mode ('sample2' column {}), but the command \
             line is set up for {} mode. These must match.",
            cli.barcode,
            if table.paired {
                "paired-end"
            } else {
                "single-end"
            },
            if table.paired { "present" } else { "absent" },
            if is_pe { "paired-end" } else { "single-end" }
        ));
    }

    if cli.allow_ambiguous_barcodes {
        warn!(
            "Skipping the barcode-separation check (--allow-ambiguous-barcodes): reads that tie \
             between two barcodes will be routed to the unknown/unmatched output."
        );
    } else {
        barcode::check_barcode_separation(&table, errors, cli.long_read)
            .with_context(|| format!("Invalid barcode file '{}'", cli.barcode))?;
    }

    let mut record_stats: HashMap<usize, u32> = HashMap::new();

    if cli.long_read {
        info!(
            "Matching barcodes by edit distance (max {} edit(s)), searching both strands within \
             {} base(s) of either read end",
            errors, cli.search_window
        );
    } else if errors != 0 {
        warn!("Allowing up to {} mismatch(es) per barcode", errors);
    }

    // Output directory handling
    if cli.output.exists() {
        if !cli.force {
            error!(
                "Output folder '{}' already exists. Use `--force` to overwrite.",
                cli.output.display()
            );
            process::exit(EXIT_CANTCREAT);
        }

        info!("Reusing directory {}", cli.output.display());
        fs::remove_dir_all(&cli.output).with_context(|| {
            anyhow!(
                "Failed to remove '{}'. Check your permissions.",
                cli.output.display()
            )
        })?;
    }

    fs::create_dir_all(&cli.output).with_context(|| {
        anyhow!(
            "Failed to create '{}'. Check your permissions.",
            cli.output.display()
        )
    })?;

    // Helper to create a persistent, per-output-file writer. Each writer is
    // opened and wrapped with its compressor exactly once here, then reused
    // for every record written to that file, this is what avoids
    // re-creating a compressor per record. Return type must match
    // utils::create_output_writer exactly: Box<dyn Write + Send>, wrapped
    // in anyhow::Result (not niffler::Error, anyhow converts it via `?`
    // inside create_output_writer already).
    let create_writer =
        |name: &str, format| -> anyhow::Result<Box<dyn std::io::Write + Send + 'static>> {
            let path = utils::create_relpath_from(&cli.output, name, format);
            utils::create_output_writer(&path, format, level)
        };

    // Single-end/long-read data writes one output file per sample (and
    // per shared bucket); paired-end data writes two (R1, R2), which may
    // each carry their own compression format when the user didn't
    // force one with --format.
    let n_outputs = if is_pe { 2 } else { 1 };
    let mut reverse_format = output_format;
    if let Some(reverse_path) = &cli.reverse {
        reverse_format = utils::which_format(reverse_path)?;
        if output_format != niffler::send::compression::Format::No {
            reverse_format = output_format;
        }
    }
    let format_for_slot = |slot: usize| {
        if slot == 0 {
            output_format
        } else {
            reverse_format
        }
    };

    // Build one Outputs (1 or 2 writers) per sample, in the same order as
    // `table.samples`, so a sample's index doubles as its position in
    // this Vec -- this is what lets the demux loops address a sample's
    // files by the plain `usize` a MatchIndex match resolves to.
    let mut sample_outputs: Vec<demux::Outputs> = Vec::with_capacity(table.samples.len());
    for sample in &table.samples {
        let mut writers = Vec::with_capacity(n_outputs);
        for (slot, _) in sample.names.iter().enumerate().take(n_outputs) {
            writers.push(create_writer(&sample.names[slot], format_for_slot(slot))?);
        }
        sample_outputs.push(writers);
    }

    // The extension follows the input: FASTQ in, `.fq` out; FASTA in, `.fa` out.
    let bucket_ext = utils::bucket_extension(&cli.forward);

    // Build a shared bucket's output file(s) (unknown, or hopped) under a
    // given base name, returning both the writers and the paths (the
    // paths are needed afterward to delete an empty bucket's files).
    let build_bucket =
        |base_name: &str| -> anyhow::Result<(demux::Outputs, Vec<std::path::PathBuf>)> {
            let mut writers = Vec::with_capacity(n_outputs);
            let mut paths = Vec::with_capacity(n_outputs);
            for slot in 0..n_outputs {
                let name = if is_pe {
                    format!("{base_name}_R{}.{bucket_ext}", slot + 1)
                } else {
                    format!("{base_name}.{bucket_ext}")
                };
                let path = utils::create_relpath_from(&cli.output, &name, format_for_slot(slot));
                writers.push(utils::create_output_writer(
                    &path,
                    format_for_slot(slot),
                    level,
                )?);
                paths.push(path);
            }
            Ok((writers, paths))
        };

    let (unknown_outputs, unknown_paths) = build_bucket("unknown")?;

    // The hopped bucket only exists for dual/combinatorial-index runs --
    // single-index data has one barcode component, which can't disagree
    // with itself, so a hop is structurally impossible there.
    let (hopped_outputs, hopped_paths) = if table.dual_index {
        let (outputs, paths) = build_bucket("hopped")?;
        (Some(outputs), paths)
    } else {
        (None, Vec::new())
    };

    let mut targets = demux::DemuxTargets {
        samples: sample_outputs,
        unknown: unknown_outputs,
        hopped: hopped_outputs,
    };

    let index = demux::MatchIndex::build(&table)?;
    let mut exact_stats: HashMap<usize, u32> = HashMap::new();

    // Main processing
    let (unk_count, hop_count) = if cli.long_read {
        demux::longread_demux(
            &cli.forward,
            &index,
            &mut targets,
            errors,
            cli.search_window,
            &mut record_stats,
            &mut exact_stats,
        )?
    } else if let Some(reverse_path) = &cli.reverse {
        demux::pe_demux(
            &cli.forward,
            reverse_path,
            &index,
            &mut targets,
            errors,
            &mut record_stats,
            &mut exact_stats,
        )?
    } else {
        demux::se_demux(
            &cli.forward,
            &index,
            &mut targets,
            errors,
            &mut record_stats,
            &mut exact_stats,
        )?
    };

    if !cli.quiet {
        for (idx, sample) in table.samples.iter().enumerate() {
            if let Some(&count) = record_stats.get(&idx) {
                info!(
                    "{} records found for sample {}",
                    count,
                    sample.names.join("/")
                );
            }
        }
        if unk_count > 0 {
            info!("{} records routed to unknown/unmatched", unk_count);
        }
        if hop_count > 0 {
            warn!(
                "{} records flagged as index hops (each barcode component matched \
                 unambiguously, but to parts of two different samples)",
                hop_count
            );
        }
    }

    // Flush every writer now, before deciding which (if any) shared-bucket
    // files to delete. Writers are held open for the whole run for
    // performance, so nothing is guaranteed to be fully on disk until
    // this point.
    for outputs in targets.samples.iter_mut() {
        for writer in outputs.iter_mut() {
            writer.flush().context("Failed to flush an output file")?;
        }
    }
    for writer in targets.unknown.iter_mut() {
        writer.flush().context("Failed to flush an output file")?;
    }
    for writer in targets.hopped.iter_mut().flatten() {
        writer.flush().context("Failed to flush an output file")?;
    }

    if unk_count == 0 {
        for path in &unknown_paths {
            fs::remove_file(path)?;
        }
    }
    if hop_count == 0 {
        for path in &hopped_paths {
            fs::remove_file(path)?;
        }
    }

    let duration = start_time.elapsed();

    // Structured run report: provenance for anything downstream that
    // reads this output later, independent of whether logs were kept.
    // Best-effort -- a failure to write it is a warning, not a reason to
    // report the whole run as failed, since the demultiplexed output
    // itself is already complete and on disk at this point.
    let samples_report: Vec<report::SampleReport> = table
        .samples
        .iter()
        .enumerate()
        .map(|(idx, sample)| {
            let total = record_stats.get(&idx).copied().unwrap_or(0);
            let exact = exact_stats.get(&idx).copied().unwrap_or(0);
            report::SampleReport {
                names: sample.names.clone(),
                total,
                exact,
                mismatched: total.saturating_sub(exact),
            }
        })
        .collect();
    let total_records: u64 = samples_report.iter().map(|s| s.total as u64).sum::<u64>()
        + unk_count as u64
        + hop_count as u64;

    let run_report = report::RunReport {
        tool: "sabreur",
        version: env!("CARGO_PKG_VERSION"),
        generated_at: chrono::Utc::now().to_rfc3339(),
        mode: if cli.long_read {
            "long-read"
        } else if is_pe {
            "paired-end"
        } else {
            "single-end"
        },
        dual_index: table.dual_index,
        parameters: report::Parameters {
            errors,
            long_read: cli.long_read,
            search_window: cli.search_window,
            allow_ambiguous_barcodes: cli.allow_ambiguous_barcodes,
        },
        inputs: report::Inputs {
            barcode_file: report::FileIdentity::of(&cli.barcode),
            forward: report::FileIdentity::of(&cli.forward),
            reverse: cli.reverse.as_deref().map(report::FileIdentity::of),
        },
        samples: samples_report,
        unknown: unk_count,
        hopped: table.dual_index.then_some(hop_count),
        total_records,
        walltime_seconds: duration.as_secs_f64(),
    };

    match run_report.write_to_dir(&cli.output) {
        Ok((json_path, txt_path)) => {
            if !cli.quiet {
                info!(
                    "Run report written to {} and {}",
                    json_path.display(),
                    txt_path.display()
                );
            }
        }
        Err(e) => warn!("Failed to write run report: {e:#}"),
    }

    if !cli.quiet {
        info!("Results saved in {}", cli.output.display());
        info!(
            "Walltime: {}h:{}m:{}s {}ms",
            duration.as_secs() / 3600,
            (duration.as_secs() / 60) % 60,
            duration.as_secs() % 60,
            duration.as_millis() % 1000
        );
        info!("Thanks. Share. Come again!");
    }

    Ok(())
}
