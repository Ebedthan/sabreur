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
    long_about = "sabreur demultiplexes FASTA/FASTQ reads by barcode: Illumina-style short \
                  reads (single-end or paired-end) and Oxford Nanopore/PacBio long reads, \
                  single or dual/combinatorial indexes, all from one binary.\n\n\
                  Give it a barcode file (see,help on the BARCODE argument for its format) \
                  and one or two read files. Before demultiplexing anything, it checks that \
                  the registered barcodes are far enough apart to be reliably told apart at \
                  the chosen tolerance, and refuses to run otherwise, a barcode-design \
                  mistake caught up front beats a silently corrupted run.",
    override_usage = "sabreur [options] <BARCODE> <FORWARD FILE> [<REVERSE FILE>]",
    after_help = "Note: `sabreur -h` prints a short and concise overview while `sabreur,help` gives all details."
)]
pub struct Cli {
    /// Input barcode file (tab-separated, with a header row)
    #[arg(
        value_name = "BARCODE",
        value_parser = is_file,
        long_help = "Tab-separated barcode file with a header row. Column *names* (not \
                     position or count) decide the file's shape:\n  \
                     barcode1   required, the (first) barcode sequence\n  \
                     sample1    required, the sample name / output file name\n  \
                     barcode2   optional, a second barcode component; its presence turns \
                     on dual/combinatorial-index mode\n  \
                     sample2    optional, a second output name; its presence turns on \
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

    /// Input forward fastx file
    #[arg(value_name = "FORWARD", value_parser = is_file)]
    pub forward: String,

    /// Input reverse fastx file (optional)
    #[arg(value_name = "REVERSE", value_parser = is_file)]
    pub reverse: Option<String>,

    /// Maximum number of mismatches
    #[arg(short, long, default_value_t = 0)]
    pub mismatch: u8,

    /// Output directory
    #[arg(short, long, default_value = "sabreur_out")]
    pub output: PathBuf,

    /// Output files compression format
    #[arg(short, long, value_enum, hide_possible_values = true)]
    pub format: Option<CompressionFormat>,

    /// Compression level (1-9)
    #[arg(short, long, default_value_t = 1, hide_possible_values = true)]
    pub level: u8,

    /// Force reuse of output directory
    #[arg(long, action = clap::ArgAction::SetTrue)]
    pub force: bool,

    /// Skip the barcode-separation safety check
    ///
    /// Proceed even if two registered barcodes are too close together to
    /// be reliably distinguished at the chosen tolerance (--mismatch, or
    ///,max-edits in,long-read mode); normally a hard error. Reads
    /// that tie between two barcodes are routed to the unknown/unmatched
    /// output either way.
    #[arg(long, action = clap::ArgAction::SetTrue)]
    pub allow_ambiguous_barcodes: bool,

    /// Treat input as long reads (Oxford Nanopore, PacBio)
    ///
    /// Match barcodes by indel-tolerant edit distance instead of Hamming
    /// distance, search both strands, and look for the barcode near
    /// either end of the read. Single-end only (long-read platforms
    /// aren't paired-end), so a reverse file may not be given alongside
    /// this flag.
    #[arg(long, action = clap::ArgAction::SetTrue)]
    pub long_read: bool,

    /// Maximum edit distance (substitutions + insertions + deletions)
    /// allowed when matching barcodes in,long-read mode
    #[arg(long, default_value_t = 2)]
    pub max_edits: u8,

    /// How many bases of drift to tolerate when searching for a barcode
    /// near either end of a long read, in,long-read mode
    #[arg(long, default_value_t = 20)]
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
}

fn is_file(s: &str) -> Result<String, String> {
    if std::path::Path::new(s).is_file() {
        Ok(s.to_string())
    } else {
        Err("path does not exist".to_string())
    }
}
