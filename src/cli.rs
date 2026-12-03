// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

use clap::{Parser, ValueEnum};
use std::path::PathBuf;

#[derive(Debug, Parser)]
#[command(
    name = "sabreur",
    author = "Anicet Ebou, anicet.ebou@gmail.com",
    version,
    about,
    long_about = "Sort FASTA/FASTQ reads by barcode, from Illumina to Nanopore.\n\n\
                  Single or dual (combinatorial) indexes, single-end or paired-end, short or \
                  long reads: one binary, one barcode file. Before touching any read, sabreur \
                  checks that your barcodes can be told apart at the chosen tolerance, and \
                  refuses to run if they cannot. Every run writes a report (run_report.json \
                  and run_report.txt) next to the output.",
    override_usage = "sabreur [OPTIONS] <BARCODES> <R1> [R2]"
)]
pub struct Cli {
    /// Barcode file (tab-separated, with a header row)
    #[arg(
        value_name = "BARCODES",
        value_parser = is_file,
        long_help = "Tab-separated barcode file with a header row. Column *names* (not \
                     position or count) decide the file's shape:\n  \
                     barcode1   required: the (first) barcode sequence\n  \
                     sample1    required: the sample name / output file name\n  \
                     barcode2   optional: a second barcode component; its presence turns \
                     on dual/combinatorial-index mode\n  \
                     sample2    optional: a second output name; its presence turns on \
                     paired-end mode\n\n\
                     Example (single-index, paired-end):\n  \
                     barcode1\\tsample1\\tsample2\n  \
                     ACGTAC\\tsample_A_R1.fq\\tsample_A_R2.fq\n  \
                     TGCATG\\tsample_B_R1.fq\\tsample_B_R2.fq\n\n\
                     All barcodes in the same column must be the same length and valid IUPAC \
                     nucleotide codes. The full (barcode1, barcode2) combination per row must \
                     be unique; a single component may otherwise repeat across rows."
    )]
    pub barcode: String,

    /// Reads (FASTA/FASTQ, plain or compressed)
    #[arg(value_name = "R1", value_parser = is_file)]
    pub forward: String,

    /// Reverse reads, for paired-end runs
    #[arg(value_name = "R2", value_parser = is_file)]
    pub reverse: Option<String>,

    /// Errors allowed per barcode [default: 0, or 2 in long-read mode]
    ///
    /// Short reads: substitutions only (Hamming distance). In long-read mode (`--long-read`):
    /// substitutions, insertions and deletions (edit distance).
    #[arg(short, long, value_name = "N")]
    pub errors: Option<u8>,

    /// Output directory
    #[arg(short, long, default_value = "sabreur_out")]
    pub output: PathBuf,

    /// Output compression [default: same as input]
    #[arg(short, long, value_enum, value_name = "FMT")]
    pub format: Option<CompressionFormat>,

    /// Compression level (1-9)
    #[arg(
        short,
        long,
        default_value_t = 1,
        hide_possible_values = true,
        hide_short_help = true
    )]
    pub level: u8,

    /// Reuse the output directory if it exists
    #[arg(long, action = clap::ArgAction::SetTrue)]
    pub force: bool,

    /// Skip the barcode-separation safety check
    ///
    /// Proceed even if two registered barcodes are too close together to
    /// be reliably distinguished at the chosen tolerance (--errors);
    /// normally a hard error. Reads that tie between two barcodes are
    /// routed to the unknown/unmatched output either way.
    #[arg(long, action = clap::ArgAction::SetTrue, hide_short_help = true)]
    pub allow_ambiguous_barcodes: bool,

    /// Long reads (Nanopore, PacBio): allow indels, search both strands
    ///
    /// Matches barcodes by edit distance instead of Hamming distance,
    /// searches both strands, and looks for the barcode near either end
    /// of the read. Single-end only, so no reverse file may be given.
    #[arg(long, action = clap::ArgAction::SetTrue)]
    pub long_read: bool,

    /// Bases from each read end searched for a barcode (--long-read)
    ///
    /// Raise it if your kit places the barcode further from the read end,
    /// for example after an adapter. Larger windows are slower.
    #[arg(
        long = "window",
        value_name = "BASES",
        default_value_t = 20,
        hide_short_help = true
    )]
    pub search_window: usize,

    /// Decrease program verbosity
    #[arg(short, long, action = clap::ArgAction::SetTrue)]
    pub quiet: bool,
}

#[derive(Debug, Copy, Clone, ValueEnum, PartialEq, Eq)]
pub enum CompressionFormat {
    Gz,
    Xz,
    Bz2,
    Zst,
    /// Uncompressed output
    #[value(name = "none")]
    No,
}

impl Cli {
    /// Errors allowed per barcode: the user's choice, else 0 for short
    /// reads and 2 for long reads.
    pub fn tolerance(&self) -> u8 {
        self.errors.unwrap_or(if self.long_read { 2 } else { 0 })
    }
}

fn is_file(s: &str) -> Result<String, String> {
    if std::path::Path::new(s).is_file() {
        Ok(s.to_string())
    } else {
        Err("path does not exist".to_string())
    }
}
