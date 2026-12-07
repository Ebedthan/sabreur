// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

use std::fs::File;
use std::io::{self, IsTerminal};
use std::path::{Path, PathBuf};

use crate::cli;

pub fn setup_logging(quiet: bool) -> anyhow::Result<()> {
    let level_filter = if quiet {
        log::LevelFilter::Warn
    } else {
        log::LevelFilter::Debug
    };

    // The log file keeps everything, with timestamps, for later debugging.
    let file_config = fern::Dispatch::new()
        .format(|out, message, record| {
            out.finish(format_args!(
                "{}[{}][{}] {}",
                chrono::Local::now().format("[%Y-%m-%d][%H:%M:%S]"),
                record.target(),
                record.level(),
                message
            ))
        })
        .chain(fern::log_file("sabreur.log")?);

    // The console stays clean: messages are printed as they are, and only
    // warnings and errors get a (colored, on a terminal) label.
    let use_color = io::stdout().is_terminal();
    let stdout_config = fern::Dispatch::new()
        .format(move |out, message, record| match record.level() {
            log::Level::Warn => out.finish(format_args!(
                "{}: {}",
                label("warning", "33", use_color),
                message
            )),
            log::Level::Error => out.finish(format_args!(
                "{}: {}",
                label("error", "31", use_color),
                message
            )),
            _ => out.finish(format_args!("{}", message)),
        })
        .chain(io::stdout());

    fern::Dispatch::new()
        .level(level_filter)
        .chain(file_config)
        .chain(stdout_config)
        .apply()?;

    Ok(())
}

/// `text`, in the given ANSI color when `color` is set.
fn label(text: &str, ansi_code: &str, color: bool) -> String {
    if color {
        format!("\x1b[{ansi_code}m{text}\x1b[0m")
    } else {
        text.to_string()
    }
}

pub fn create_relpath_from(
    basedir: &Path,
    filename: &str,
    extension: niffler::send::compression::Format,
) -> PathBuf {
    basedir.join(format!("{}{}", filename, to_compression_ext(extension)))
}

// to_niffler_format function
pub fn to_niffler_format(
    format: cli::CompressionFormat,
) -> anyhow::Result<niffler::send::compression::Format> {
    match format {
        cli::CompressionFormat::Gz => Ok(niffler::send::compression::Format::Gzip),
        cli::CompressionFormat::Bz2 => Ok(niffler::send::compression::Format::Bzip),
        cli::CompressionFormat::Xz => Ok(niffler::send::compression::Format::Lzma),
        cli::CompressionFormat::Zst => Ok(niffler::send::compression::Format::Zstd),
        cli::CompressionFormat::No => Ok(niffler::send::compression::Format::No),
    }
}

// Convert niffler compression format to a file extension
pub fn to_compression_ext(compression: niffler::send::compression::Format) -> &'static str {
    match compression {
        niffler::send::compression::Format::Gzip => ".gz",
        niffler::send::compression::Format::Bzip => ".bz2",
        niffler::send::compression::Format::Lzma => ".xz",
        niffler::send::compression::Format::Zstd => ".zst",
        niffler::send::compression::Format::No => "",
    }
}

// Convert an integer to a niffler::Level
pub fn to_niffler_level(int_level: u8) -> niffler::Level {
    match int_level {
        1 => niffler::Level::One,
        2 => niffler::Level::Two,
        3 => niffler::Level::Three,
        4 => niffler::Level::Four,
        5 => niffler::Level::Five,
        6 => niffler::Level::Six,
        7 => niffler::Level::Seven,
        8 => niffler::Level::Eight,
        9 => niffler::Level::Nine,
        _ => niffler::Level::One,
    }
}

// Barcode matching (Hamming-window / strand-aware / tie policy) moved to
// src/matching.rs (find_best_match); see its own test module for the
// equivalent coverage plus the new window/strand capabilities.

pub fn which_format(filename: &str) -> anyhow::Result<niffler::send::compression::Format> {
    let file = File::open(filename)?;
    let raw_in = Box::new(io::BufReader::new(file));
    let (_, compression) = niffler::send::sniff(raw_in)?;
    Ok(compression)
}

/// File extension for the shared `unknown` and `hopped` outputs, chosen
/// from the first record of the input: `.fq` for FASTQ, `.fa` for FASTA.
/// Falls back to `.fa` if the file is empty or unreadable; any real
/// problem with the input is reported by the demultiplexing step itself.
pub fn bucket_extension(filename: &str) -> &'static str {
    let Ok((reader, _)) = niffler::send::from_path(filename) else {
        return "fa";
    };
    let Ok(mut fastx) = needletail::parse_fastx_reader(reader) else {
        return "fa";
    };
    match fastx.next() {
        Some(Ok(record)) if record.format() == needletail::parser::Format::Fastq => "fq",
        _ => "fa",
    }
}

// Write to provided data to a fasta file in append mode
pub fn write_seqs(
    writer: &mut dyn std::io::Write,
    record: &needletail::parser::SequenceRecord,
) -> anyhow::Result<()> {
    match record.format() {
        needletail::parser::Format::Fasta => needletail::parser::write_fasta(
            record.id(),
            record.seq().as_ref(),
            writer,
            needletail::parser::LineEnding::Unix,
        ),
        needletail::parser::Format::Fastq => needletail::parser::write_fastq(
            record.id(),
            record.seq().as_ref(),
            record.qual(),
            writer,
            needletail::parser::LineEnding::Unix,
        ),
    }?;

    Ok(())
}

// Create the persistent, per-output-file writer for a barcode's output
// file: opens the file once and wraps it once with the appropriate
// (de)compressor. Called once per output file at startup, not per record.
//
// Return type is a plain anyhow::Result (error type anyhow::Error), for
// consistency with every other function in this file. niffler::get_writer
// returns Result<_, niffler::Error>; the `?` below converts that into
// anyhow::Error via anyhow's blanket From impl, the same way the `?` on
// `.open(path)` already converts std::io::Error.
pub fn create_output_writer(
    path: &Path,
    compression: niffler::send::compression::Format,
    level: niffler::Level,
) -> anyhow::Result<Box<dyn std::io::Write + Send + 'static>> {
    let file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)?;
    let inner = niffler::send::get_writer(Box::new(file), compression, level)?;
    if compression == niffler::send::compression::Format::No {
        // Nothing to compress: a plain buffer is all that is needed.
        Ok(Box::new(std::io::BufWriter::with_capacity(
            256 * 1024,
            inner,
        )))
    } else {
        Ok(Box::new(ThreadedWriter::new(inner)))
    }
}

const CHUNK_SIZE: usize = 256 * 1024;
const CHANNEL_CAPACITY: usize = 4;

enum Msg {
    Data(Vec<u8>),
    Flush(std::sync::mpsc::SyncSender<io::Result<()>>),
}

/// Moves the (CPU-heavy) compression of one output file onto its own
/// thread. Bytes written here are batched into chunks and handed over a
/// bounded channel, so at most CHANNEL_CAPACITY + 1 chunks per output are
/// in flight and memory stays bounded. Dropping the writer closes the
/// channel and joins the thread, which drops the inner encoder and so
/// finalizes the compressed stream.
pub struct ThreadedWriter {
    buf: Vec<u8>,
    tx: Option<std::sync::mpsc::SyncSender<Msg>>,
    handle: Option<std::thread::JoinHandle<()>>,
    error: std::sync::Arc<std::sync::Mutex<Option<io::Error>>>,
}

impl ThreadedWriter {
    pub fn new(mut inner: Box<dyn io::Write + Send + 'static>) -> Self {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Msg>(CHANNEL_CAPACITY);
        let error = std::sync::Arc::new(std::sync::Mutex::new(None));
        let worker_error = std::sync::Arc::clone(&error);
        let handle = std::thread::spawn(move || {
            for msg in rx {
                let res = match msg {
                    Msg::Data(chunk) => inner.write_all(&chunk),
                    Msg::Flush(ack) => {
                        let res = inner.flush();
                        let _ = ack.send(match &res {
                            Ok(()) => Ok(()),
                            Err(e) => Err(io::Error::new(e.kind(), e.to_string())),
                        });
                        res
                    }
                };
                if let Err(e) = res {
                    *worker_error.lock().unwrap() = Some(e);
                    return; // dropping rx makes the producer's next send fail
                }
            }
            // Channel closed: `inner` is dropped here, finalizing the stream.
        });
        ThreadedWriter {
            buf: Vec::with_capacity(CHUNK_SIZE),
            tx: Some(tx),
            handle: Some(handle),
            error,
        }
    }

    fn worker_error(&self) -> io::Error {
        match self.error.lock().unwrap().take() {
            Some(e) => e,
            None => io::Error::new(io::ErrorKind::BrokenPipe, "compression thread stopped"),
        }
    }

    fn send(&mut self, msg: Msg) -> io::Result<()> {
        match &self.tx {
            Some(tx) if tx.send(msg).is_ok() => Ok(()),
            _ => Err(self.worker_error()),
        }
    }

    fn send_buffered(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let chunk = std::mem::replace(&mut self.buf, Vec::with_capacity(CHUNK_SIZE));
        self.send(Msg::Data(chunk))
    }
}

impl io::Write for ThreadedWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.buf.extend_from_slice(data);
        if self.buf.len() >= CHUNK_SIZE {
            self.send_buffered()?;
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.send_buffered()?;
        let (ack_tx, ack_rx) = std::sync::mpsc::sync_channel(1);
        self.send(Msg::Flush(ack_tx))?;
        match ack_rx.recv() {
            Ok(res) => res,
            Err(_) => Err(self.worker_error()),
        }
    }
}

impl Drop for ThreadedWriter {
    fn drop(&mut self) {
        let _ = self.send_buffered();
        drop(self.tx.take()); // close the channel so the worker finishes
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

// Tests -----------------------------------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_create_relpath_from() {
        assert_eq!(
            create_relpath_from(
                &PathBuf::from("path"),
                "file",
                niffler::send::compression::Format::Gzip
            ),
            PathBuf::from("path/file.gz")
        );
    }

    #[test]
    fn test_to_niffler_level() {
        assert_eq!(to_niffler_level(1), niffler::Level::One);
        assert_eq!(to_niffler_level(2), niffler::Level::Two);
        assert_eq!(to_niffler_level(3), niffler::Level::Three);
        assert_eq!(to_niffler_level(4), niffler::Level::Four);
        assert_eq!(to_niffler_level(5), niffler::Level::Five);
        assert_eq!(to_niffler_level(6), niffler::Level::Six);
        assert_eq!(to_niffler_level(7), niffler::Level::Seven);
        assert_eq!(to_niffler_level(8), niffler::Level::Eight);
        assert_eq!(to_niffler_level(9), niffler::Level::Nine);
    }

    #[test]
    fn test_to_niffler_format() {
        assert_eq!(
            to_niffler_format(cli::CompressionFormat::Gz).unwrap(),
            niffler::send::compression::Format::Gzip
        );
        assert_eq!(
            to_niffler_format(cli::CompressionFormat::Xz).unwrap(),
            niffler::send::compression::Format::Lzma
        );
        assert_eq!(
            to_niffler_format(cli::CompressionFormat::Bz2).unwrap(),
            niffler::send::compression::Format::Bzip
        );
        assert_eq!(
            to_niffler_format(cli::CompressionFormat::Zst).unwrap(),
            niffler::send::compression::Format::Zstd
        );
    }

    #[test]
    fn test_to_compression_ext() {
        assert_eq!(
            to_compression_ext(niffler::send::compression::Format::Gzip),
            ".gz"
        );
        assert_eq!(
            to_compression_ext(niffler::send::compression::Format::Lzma),
            ".xz"
        );
        assert_eq!(
            to_compression_ext(niffler::send::compression::Format::Bzip),
            ".bz2"
        );
        assert_eq!(
            to_compression_ext(niffler::send::compression::Format::Zstd),
            ".zst"
        );
        assert_eq!(
            to_compression_ext(niffler::send::compression::Format::No),
            ""
        );
    }

    #[test]
    fn test_which_format() {
        assert_eq!(
            which_format("tests/test.fa.gz").unwrap(),
            niffler::send::compression::Format::Gzip
        );
        assert_eq!(
            which_format("tests/reads_1.fa.bz2").unwrap(),
            niffler::send::compression::Format::Bzip
        );
        assert_eq!(
            which_format("tests/reads_1.fa.xz").unwrap(),
            niffler::send::compression::Format::Lzma
        );
        assert_eq!(
            which_format("tests/test.fq.zst").unwrap(),
            niffler::send::compression::Format::Zstd
        );
    }

    // Barcode matching moved to src/matching.rs (find_best_match); see its
    // own test module for the equivalent coverage plus the new
    // window/strand capabilities.

    // Barcode-file parsing/validation moved to src/barcode.rs
    // (parse_barcode_table / check_barcode_separation); see its own test
    // module for the equivalent coverage under the new schema.

    // -- create_output_writer ---------------------------------------------

    #[test]
    fn test_create_output_writer_roundtrip_uncompressed() {
        use std::io::Read;

        let tmp = tempfile::NamedTempFile::new().expect("Cannot create temp file");
        let path = tmp.path().to_path_buf();

        {
            let mut writer = create_output_writer(
                &path,
                niffler::send::compression::Format::No,
                niffler::Level::One,
            )
            .expect("create_output_writer failed");
            writer.write_all(b">read1\nACGT\n").expect("write failed");
            writer.flush().expect("flush failed");
        }

        let mut content = String::new();
        std::fs::File::open(&path)
            .unwrap()
            .read_to_string(&mut content)
            .unwrap();
        assert_eq!(content, ">read1\nACGT\n");
    }

    #[test]
    fn test_create_output_writer_roundtrip_gzip() {
        let tmp = tempfile::NamedTempFile::new().expect("Cannot create temp file");
        let path = tmp.path().to_path_buf();

        {
            let mut writer = create_output_writer(
                &path,
                niffler::send::compression::Format::Gzip,
                niffler::Level::One,
            )
            .expect("create_output_writer failed");
            writer.write_all(b">read1\nACGT\n").expect("write failed");
            // Dropping here finalizes the gzip stream (see the Drop-based
            // finalization caveat discussed for niffler's boxed writers).
        }

        let (_, format) =
            niffler::send::sniff(Box::new(io::BufReader::new(File::open(&path).unwrap())))
                .expect("sniff failed");
        assert_eq!(format, niffler::send::compression::Format::Gzip);
    }

    #[test]
    fn test_threaded_writer_roundtrip_many_chunks_all_formats() {
        use std::io::{Read, Write};
        let data: Vec<u8> = (0..3_000_000u32).map(|i| (i % 251) as u8).collect();
        for fmt in [
            niffler::send::compression::Format::Gzip,
            niffler::send::compression::Format::Bzip,
            niffler::send::compression::Format::Zstd,
        ] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("out");
            {
                let mut w = create_output_writer(&path, fmt, niffler::Level::One).unwrap();
                for piece in data.chunks(7777) {
                    w.write_all(piece).unwrap();
                }
                w.flush().unwrap();
            }
            let (mut r, got) = niffler::send::from_path(&path).unwrap();
            assert_eq!(got, fmt);
            let mut out = Vec::new();
            r.read_to_end(&mut out).unwrap();
            assert!(out == data, "roundtrip mismatch for {:?}", fmt);
        }
    }

    #[test]
    fn test_threaded_writer_reports_worker_write_error() {
        use std::io::Write;
        struct Failing;
        impl Write for Failing {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("disk full"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let mut w = ThreadedWriter::new(Box::new(Failing));
        w.write_all(&vec![0u8; 300_000]).unwrap();
        let err = w.flush().unwrap_err();
        assert!(err.to_string().contains("disk full"));
    }

    #[test]
    fn test_bucket_extension_follows_input_format() {
        // FASTQ input (plain and compressed) -> .fq
        assert_eq!(bucket_extension("tests/test.fq.gz"), "fq");
        assert_eq!(bucket_extension("tests/test.fq.zst"), "fq");
        // FASTA input -> .fa
        assert_eq!(bucket_extension("tests/test.fa.gz"), "fa");
    }

    #[test]
    fn test_bucket_extension_falls_back_to_fa_for_missing_or_empty_input() {
        assert_eq!(bucket_extension("tests/does_not_exist.fq"), "fa");

        let dir = tempfile::tempdir().unwrap();
        let empty = dir.path().join("empty.fq");
        std::fs::write(&empty, b"").unwrap();
        assert_eq!(bucket_extension(empty.to_str().unwrap()), "fa");
    }
}
