// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

use std::collections::HashMap;
use std::io::Write;

use crate::barcode::BarcodeTable;
use crate::matching::{self, MatchMode, SearchWindow, Strand};
use crate::utils::write_seqs;

/// One sample's (or the shared unknown/hopped bucket's) open output
/// file(s): one writer for single-end/long-read data, two for
/// paired-end.
pub type Outputs = Vec<Box<dyn Write + Send + 'static>>;

/// Every output destination for one run: one `Outputs` per registered
/// sample (same order as `BarcodeTable::samples`), one shared `unknown`
/// destination for reads where at least one barcode component had no
/// unambiguous match, and, for dual/combinatorial-index runs only,
/// one shared `hopped` destination for reads whose components each
/// matched unambiguously but to parts of two *different* samples (an
/// index hop), rather than one registered combination.
pub struct DemuxTargets {
    /// `samples[i]` holds sample `i`'s writers (same index as
    /// `BarcodeTable::samples`).
    pub samples: Vec<Outputs>,
    pub unknown: Outputs,
    pub hopped: Option<Outputs>,
}

/// A small index built once from a `BarcodeTable`'s samples, letting the
/// demux loops search each barcode component independently (against
/// just the distinct values used for that component) and then resolve a
/// matched combination back to the sample that declared it, or
/// recognize it as a combination nobody declared, which is exactly what
/// an index hop looks like.
pub struct MatchIndex<'a> {
    /// `components[i]` is the sorted, deduplicated set of distinct
    /// barcode values used for component i, across all samples.
    components: Vec<Vec<&'a [u8]>>,
    /// Maps a confirmed combination of matched component values back to
    /// its index into `BarcodeTable::samples`.
    combo_to_sample: HashMap<Vec<&'a [u8]>, usize>,
}

impl<'a> MatchIndex<'a> {
    pub fn build(table: &'a BarcodeTable) -> anyhow::Result<Self> {
        let n_components = table
            .samples
            .first()
            .map(|s| s.components.len())
            .ok_or_else(|| anyhow::anyhow!("Barcode table has no samples"))?;

        let mut components: Vec<Vec<&'a [u8]>> = vec![Vec::new(); n_components];
        let mut combo_to_sample = HashMap::new();

        for (idx, sample) in table.samples.iter().enumerate() {
            let combo: Vec<&'a [u8]> = sample.components.iter().map(|c| c.seq.as_bytes()).collect();
            for (i, &bc) in combo.iter().enumerate() {
                components[i].push(bc);
            }
            combo_to_sample.insert(combo, idx);
        }

        for comp in &mut components {
            comp.sort_unstable();
            comp.dedup();
        }

        Ok(MatchIndex {
            components,
            combo_to_sample,
        })
    }

    pub fn n_components(&self) -> usize {
        self.components.len()
    }
}

/// The outcome of trying to identify a sample from one template's (a
/// read's, or a read pair's) barcode evidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Assignment {
    Sample(usize),
    /// Every required component matched unambiguously, but not to the
    /// same registered sample, e.g. component 1 matches sample A's
    /// barcode and component 2 matches sample B's barcode. Only
    /// possible for dual/combinatorial-index data (single-index data
    /// has one component, which can't disagree with itself).
    Hopped,
    /// At least one component had no unambiguous match.
    Unknown,
}

/// Resolve one template's assignment from one matched barcode (or lack
/// of one) per required component. Shared by every demux entry point so
/// the match/ambiguous/hop policy lives in exactly one place and can
/// never silently drift between single-end, paired-end and long-read
/// code paths.
fn resolve_assignment(index: &MatchIndex, matched: &[Option<(&[u8], u8)>]) -> Assignment {
    if matched.iter().any(Option::is_none) {
        return Assignment::Unknown;
    }
    let combo: Vec<&[u8]> = matched
        .iter()
        .map(|m| m.expect("checked above").0)
        .collect();
    match index.combo_to_sample.get(&combo) {
        Some(&idx) => Assignment::Sample(idx),
        None => Assignment::Hopped,
    }
}

/// True when every required component matched with zero distance (a
/// perfect match, as opposed to a match that only came within
/// tolerance). Used for the run report's exact-vs-mismatched breakdown;
/// has no effect on routing, which only cares about `Assignment`.
fn is_exact_match(matched: &[Option<(&[u8], u8)>]) -> bool {
    matched.iter().all(|m| matches!(m, Some((_, 0))))
}

/// Write `data` into the right destination(s) for `assignment`, and bump
/// the matching counter. `data` is a slice of exactly 1 (single-end/
/// long-read) or 2 (paired-end) records.
#[allow(clippy::too_many_arguments)]
fn route(
    assignment: Assignment,
    is_exact: bool,
    targets: &mut DemuxTargets,
    records: &[&needletail::parser::SequenceRecord],
    nb_records: &mut HashMap<usize, u32>,
    nb_exact: &mut HashMap<usize, u32>,
    unk_count: &mut u32,
    hop_count: &mut u32,
) -> anyhow::Result<()> {
    let outputs = match assignment {
        Assignment::Sample(idx) => {
            *nb_records.entry(idx).or_insert(0) += 1;
            if is_exact {
                *nb_exact.entry(idx).or_insert(0) += 1;
            }
            targets
                .samples
                .get_mut(idx)
                .expect("a Sample assignment's index always comes from MatchIndex, built from the same table")
        }
        Assignment::Hopped => {
            *hop_count += 1;
            targets
                .hopped
                .as_mut()
                .expect("a Hopped assignment can only occur for dual-index data, which always allocates a hopped output")
        }
        Assignment::Unknown => {
            *unk_count += 1;
            &mut targets.unknown
        }
    };

    for (writer, record) in outputs.iter_mut().zip(records) {
        write_seqs(writer.as_mut(), record)?;
    }

    Ok(())
}

/// A function to demultiplex a FASTA/FASTQ file. Supports both
/// single-index (one component, searched across the whole read) and
/// dual/combinatorial-index (two components: the first searched at the
/// start of the read, the second searched in whatever follows it ,
/// i.e. the two barcodes are expected back-to-back at the read's start).
pub fn se_demux(
    file: &str,
    index: &MatchIndex,
    targets: &mut DemuxTargets,
    mismatch: u8,
    nb_records: &mut HashMap<usize, u32>,
    nb_exact: &mut HashMap<usize, u32>,
) -> anyhow::Result<(u32, u32)> {
    let reader = crate::progress::open_counted(file)?;
    let mut reader = needletail::parse_fastx_reader(reader)?;

    let dual = index.n_components() == 2;
    let window = SearchWindow::exact();
    let mode = MatchMode::Hamming {
        max_mismatch: mismatch,
    };

    // All component-1 candidates share one length (enforced at barcode-
    // file parse time), so any one of them tells us where component 2's
    // search region starts for the dual-index case.
    let bc1_len = index.components[0]
        .first()
        .ok_or_else(|| anyhow::anyhow!("Barcode data is empty"))?
        .len();

    let mut unk_count = 0u32;
    let mut hop_count = 0u32;

    while let Some(record) = reader.next() {
        crate::progress::count_record();
        let record = record?;
        let seq = record.seq();

        let m0 =
            matching::find_best_match(&index.components[0], &seq, &window, Strand::Forward, mode)
                .map(|m| (m.barcode, m.distance));

        let matched: Vec<Option<(&[u8], u8)>> = if dual {
            let evidence2: &[u8] = if seq.len() > bc1_len {
                &seq[bc1_len..]
            } else {
                &[]
            };
            let m1 = matching::find_best_match(
                &index.components[1],
                evidence2,
                &window,
                Strand::Forward,
                mode,
            )
            .map(|m| (m.barcode, m.distance));
            vec![m0, m1]
        } else {
            vec![m0]
        };

        let assignment = resolve_assignment(index, &matched);
        let is_exact = is_exact_match(&matched);
        route(
            assignment,
            is_exact,
            targets,
            &[&record],
            nb_records,
            nb_exact,
            &mut unk_count,
            &mut hop_count,
        )?;
    }

    Ok((unk_count, hop_count))
}

/// Demultiplex long-read data (e.g. Oxford Nanopore, PacBio): a single
/// file, no mate-pairing, indel-tolerant edit-distance matching, both
/// strands searched (long-read orientation relative to the barcode
/// isn't fixed the way short-read R1/R2 is).
///
/// Single-index: the barcode may sit near either end of the read; the
/// start-anchored window is tried first, and the end-anchored window
/// next if nothing unambiguous turns up there.
///
/// Dual/combinatorial-index: this is the natural fit for long-read
/// native barcoding kits that attach one barcode near each end of the
/// read. Component 1 is searched in the start-anchored window and
/// component 2 in the end-anchored window, independently and both
/// required , unlike the single-index fallback, there is no "try the
/// other end instead" here, since the two ends carry different
/// information.
pub fn longread_demux(
    file: &str,
    index: &MatchIndex,
    targets: &mut DemuxTargets,
    max_edits: u8,
    search_window: usize,
    nb_records: &mut HashMap<usize, u32>,
    nb_exact: &mut HashMap<usize, u32>,
) -> anyhow::Result<(u32, u32)> {
    let reader = crate::progress::open_counted(file)?;
    let mut reader = needletail::parse_fastx_reader(reader)?;

    if index.components[0].is_empty() {
        return Err(anyhow::anyhow!("Barcode data is empty"));
    }

    let dual = index.n_components() == 2;
    let start_window = SearchWindow::start_tolerant(search_window);
    let end_window = SearchWindow::end_tolerant(search_window);
    let mode = MatchMode::EditDistance { max_edits };

    let mut unk_count = 0u32;
    let mut hop_count = 0u32;

    while let Some(record) = reader.next() {
        crate::progress::count_record();
        let record = record?;
        let seq = record.seq();

        let matched: Vec<Option<(&[u8], u8)>> = if dual {
            // A read is only ever one physical strand: if component 0 is
            // found near the start, component 1 must be looked for near
            // the end of that *same* orientation, not independently
            // allowed to flip strand. Searching each component for
            // Strand::Both on its own would let a component-0 match on
            // the forward read combine with a component-1 match that
            // only exists on the reverse complement of the very same
            // sequence , a physically impossible pairing, and exactly
            // what happens when a barcode's reverse complement equals
            // another component's sequence. So we resolve one orientation
            // for the whole read first (forward, falling back to reverse
            // complement), then search both components within it.
            let m0_fwd = matching::find_best_match(
                &index.components[0],
                &seq,
                &start_window,
                Strand::Forward,
                mode,
            )
            .map(|m| (m.barcode, m.distance));
            let m1_fwd = matching::find_best_match(
                &index.components[1],
                &seq,
                &end_window,
                Strand::Forward,
                mode,
            )
            .map(|m| (m.barcode, m.distance));

            if m0_fwd.is_some() && m1_fwd.is_some() {
                vec![m0_fwd, m1_fwd]
            } else {
                let revcomp = matching::reverse_complement(&seq);
                let m0_rev = matching::find_best_match(
                    &index.components[0],
                    &revcomp,
                    &start_window,
                    Strand::Forward,
                    mode,
                )
                .map(|m| (m.barcode, m.distance));
                let m1_rev = matching::find_best_match(
                    &index.components[1],
                    &revcomp,
                    &end_window,
                    Strand::Forward,
                    mode,
                )
                .map(|m| (m.barcode, m.distance));

                if m0_rev.is_some() && m1_rev.is_some() {
                    vec![m0_rev, m1_rev]
                } else {
                    // Neither orientation is fully consistent. Report
                    // whichever orientation found strictly more
                    // components, so the read still surfaces as "missing
                    // a component" (unknown) rather than silently
                    // combining matches found under different strands.
                    let fwd_hits = m0_fwd.is_some() as u8 + m1_fwd.is_some() as u8;
                    let rev_hits = m0_rev.is_some() as u8 + m1_rev.is_some() as u8;
                    if rev_hits > fwd_hits {
                        vec![m0_rev, m1_rev]
                    } else {
                        vec![m0_fwd, m1_fwd]
                    }
                }
            }
        } else {
            let m0 = matching::find_best_match(
                &index.components[0],
                &seq,
                &start_window,
                Strand::Both,
                mode,
            )
            .or_else(|| {
                matching::find_best_match(
                    &index.components[0],
                    &seq,
                    &end_window,
                    Strand::Both,
                    mode,
                )
            })
            .map(|m| (m.barcode, m.distance));
            vec![m0]
        };

        let assignment = resolve_assignment(index, &matched);
        let is_exact = is_exact_match(&matched);
        route(
            assignment,
            is_exact,
            targets,
            &[&record],
            nb_records,
            nb_exact,
            &mut unk_count,
            &mut hop_count,
        )?;
    }

    Ok((unk_count, hop_count))
}

/// A function to demultiplex a pair of FASTA/FASTQ files. Mates always
/// stay paired: the assignment is decided once per pair and applied to
/// both records together. Single-index: decided from the forward (R1)
/// read only (preserves the original sabreur behavior). Dual-index:
/// component 1 is searched in the forward read and component 2 in the
/// reverse read , the natural mapping for an inline dual-index
/// amplicon design (a barcode on each primer).
pub fn pe_demux(
    forward: &str,
    reverse: &str,
    index: &MatchIndex,
    targets: &mut DemuxTargets,
    mismatch: u8,
    nb_records: &mut HashMap<usize, u32>,
    nb_exact: &mut HashMap<usize, u32>,
) -> anyhow::Result<(u32, u32)> {
    let forward_reader = crate::progress::open_counted(forward)?;
    let (reverse_reader, _) = niffler::send::from_path(reverse)?;

    let mut forward_fastx_reader = needletail::parse_fastx_reader(forward_reader)?;
    let mut reverse_fastx_reader = needletail::parse_fastx_reader(reverse_reader)?;

    if index.components[0].is_empty() {
        return Err(anyhow::anyhow!("Barcode data is empty"));
    }

    let dual = index.n_components() == 2;
    let window = SearchWindow::exact();
    let mode = MatchMode::Hamming {
        max_mismatch: mismatch,
    };

    let mut unk_count = 0u32;
    let mut hop_count = 0u32;

    loop {
        let fwd_item = forward_fastx_reader.next();
        let rev_item = reverse_fastx_reader.next();

        let (fwd_record, rev_record) = match (fwd_item, rev_item) {
            (Some(f), Some(r)) => {
                crate::progress::count_record();
                (f?, r?)
            }
            (None, None) => break,
            _ => {
                return Err(anyhow::anyhow!(
                    "Forward and reverse files have a different number of \
                     records; they are not properly paired."
                ));
            }
        };

        let fwd_seq = fwd_record.seq();
        let m0 = matching::find_best_match(
            &index.components[0],
            &fwd_seq,
            &window,
            Strand::Forward,
            mode,
        )
        .map(|m| (m.barcode, m.distance));

        let matched: Vec<Option<(&[u8], u8)>> = if dual {
            let rev_seq = rev_record.seq();
            let m1 = matching::find_best_match(
                &index.components[1],
                &rev_seq,
                &window,
                Strand::Forward,
                mode,
            )
            .map(|m| (m.barcode, m.distance));
            vec![m0, m1]
        } else {
            vec![m0]
        };

        let assignment = resolve_assignment(index, &matched);
        let is_exact = is_exact_match(&matched);
        route(
            assignment,
            is_exact,
            targets,
            &[&fwd_record, &rev_record],
            nb_records,
            nb_exact,
            &mut unk_count,
            &mut hop_count,
        )?;
    }

    Ok((unk_count, hop_count))
}

// Tests ,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
#[cfg(test)]
mod tests {
    use super::*;
    use crate::barcode::{BarcodeComponent, Sample};

    fn boxed_tempfile() -> Box<dyn Write + Send + 'static> {
        Box::new(tempfile::tempfile().expect("Cannot create temp file"))
    }

    fn named_writer() -> (
        std::path::PathBuf,
        Box<dyn Write + Send + 'static>,
        tempfile::NamedTempFile,
    ) {
        let guard = tempfile::NamedTempFile::new().expect("Cannot create named temp file");
        let path = guard.path().to_path_buf();
        let writer: Box<dyn Write + Send + 'static> =
            Box::new(guard.reopen().expect("Cannot reopen temp file"));
        (path, writer, guard)
    }

    fn flush_targets(targets: &mut DemuxTargets) {
        for outputs in targets.samples.iter_mut() {
            for w in outputs.iter_mut() {
                w.flush().expect("flush failed");
            }
        }
        for w in targets.unknown.iter_mut() {
            w.flush().expect("flush failed");
        }
        if let Some(hopped) = targets.hopped.as_mut() {
            for w in hopped.iter_mut() {
                w.flush().expect("flush failed");
            }
        }
    }

    fn single_index_table(barcode: &str, n_outputs: usize) -> BarcodeTable {
        BarcodeTable {
            samples: vec![Sample {
                components: vec![BarcodeComponent {
                    seq: barcode.to_string(),
                }],
                names: (0..n_outputs).map(|i| format!("s{i}")).collect(),
            }],
            dual_index: false,
            paired: n_outputs == 2,
        }
    }

    // , se_demux, single-index ,,,,,,,,,,,,,,,,,,,,,,,-

    #[test]
    fn test_se_demux_routes_reads_to_correct_files() {
        use std::io::Read;

        let table = single_index_table("ACCGTA", 1);
        let index = MatchIndex::build(&table).unwrap();

        let (bc_path, bc_writer, _g1) = named_writer();
        let (unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // tests/test.fa.gz: read1 matches ACCGTA exactly; read2 does not
        // (no ATTGTT registered here); read3 matches nothing; read4 is
        // shorter than the barcode (must not panic, must land in unknown).
        let (unk_count, hop_count) = se_demux(
            "tests/test.fa.gz",
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 3);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut bc_content = String::new();
        std::fs::File::open(&bc_path)
            .unwrap()
            .read_to_string(&mut bc_content)
            .unwrap();
        assert!(bc_content.contains("read1"));
        assert!(!bc_content.contains("read2"));

        let mut unk_content = String::new();
        std::fs::File::open(&unk_path)
            .unwrap()
            .read_to_string(&mut unk_content)
            .unwrap();
        assert!(unk_content.contains("read2"));
        assert!(unk_content.contains("read3"));
        assert!(unk_content.contains("read4"));
    }

    #[test]
    fn test_se_demux_tracks_exact_vs_mismatched_separately_per_sample() {
        // At ,mismatch 1, a perfect match and a 1-mismatch match are
        // both assigned to the sample (nb_records counts both), but only
        // the perfect one is "exact" (nb_exact counts just it) , this is
        // exactly the distinction the run report needs to tell a clean
        // match from one that only passed within tolerance.
        let table = single_index_table("ACCGTA", 1);
        let index = MatchIndex::build(&table).unwrap();

        let bc_writer = boxed_tempfile();
        let unk_writer = boxed_tempfile();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        let mut input = tempfile::NamedTempFile::new().unwrap();
        write!(input, ">exact\nACCGTArest\n>one_mismatch\nACCGTTrest\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = se_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            1,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), Some(&2));
        assert_eq!(nb_exact.get(&0), Some(&1));
        assert_eq!(unk_count, 0);
        assert_eq!(hop_count, 0);
    }

    #[test]
    fn test_se_demux_empty_barcode_data_errors() {
        // A table whose only sample's component list ends up empty is
        // not constructible through the real parser (it rejects empty
        // files), so this exercises the defensive check directly via a
        // table with zero samples.
        let table = BarcodeTable {
            samples: vec![],
            dual_index: false,
            paired: false,
        };
        assert!(MatchIndex::build(&table).is_err());
    }

    // , se_demux, dual-index ,,,,,,,,,,,,,,,,,,,,,,,,,

    #[test]
    fn test_se_demux_dual_index_routes_by_both_components() {
        use std::io::Read;

        // Two barcodes back-to-back at the read's start: "AAAA" + "CCCC".
        let table = BarcodeTable {
            samples: vec![Sample {
                components: vec![
                    BarcodeComponent {
                        seq: "AAAA".to_string(),
                    },
                    BarcodeComponent {
                        seq: "CCCC".to_string(),
                    },
                ],
                names: vec!["s1".to_string()],
            }],
            dual_index: true,
            paired: false,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (bc_path, bc_writer, _g1) = named_writer();
        let (unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        let mut input = tempfile::NamedTempFile::new().unwrap();
        // read1: both components present and correct -> sample.
        // read2: component 1 correct, component 2 wrong -> unknown.
        write!(input, ">read1\nAAAACCCCrest\n>read2\nAAAAGGGGrest\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = se_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut bc_content = String::new();
        std::fs::File::open(&bc_path)
            .unwrap()
            .read_to_string(&mut bc_content)
            .unwrap();
        assert!(bc_content.contains("read1"));
        assert!(!bc_content.contains("read2"));

        let mut unk_content = String::new();
        std::fs::File::open(&unk_path)
            .unwrap()
            .read_to_string(&mut unk_content)
            .unwrap();
        assert!(unk_content.contains("read2"));
    }

    #[test]
    fn test_se_demux_dual_index_hop_routes_to_hopped_not_unknown() {
        use std::io::Read;

        // Two registered samples: (AAAA,CCCC) and (TTTT,GGGG). A read
        // carrying AAAA + GGGG matches each component unambiguously, but
        // that combination was never registered together , an index
        // hop, not a plain unmatched read.
        let table = BarcodeTable {
            samples: vec![
                Sample {
                    components: vec![
                        BarcodeComponent {
                            seq: "AAAA".to_string(),
                        },
                        BarcodeComponent {
                            seq: "CCCC".to_string(),
                        },
                    ],
                    names: vec!["s1".to_string()],
                },
                Sample {
                    components: vec![
                        BarcodeComponent {
                            seq: "TTTT".to_string(),
                        },
                        BarcodeComponent {
                            seq: "GGGG".to_string(),
                        },
                    ],
                    names: vec!["s2".to_string()],
                },
            ],
            dual_index: true,
            paired: false,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (s1_path, s1_writer, _g1) = named_writer();
        let (s2_path, s2_writer, _g2) = named_writer();
        let (unk_path, unk_writer, _g3) = named_writer();
        let (hop_path, hop_writer, _g4) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![s1_writer], vec![s2_writer]],
            unknown: vec![unk_writer],
            hopped: Some(vec![hop_writer]),
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        let mut input = tempfile::NamedTempFile::new().unwrap();
        write!(input, ">hopread\nAAAAGGGGrest\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = se_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(hop_count, 1);
        assert_eq!(unk_count, 0);
        assert!(nb_records.is_empty());

        flush_targets(&mut targets);

        let mut hop_content = String::new();
        std::fs::File::open(&hop_path)
            .unwrap()
            .read_to_string(&mut hop_content)
            .unwrap();
        assert!(hop_content.contains("hopread"));

        for path in [&s1_path, &s2_path, &unk_path] {
            let mut content = String::new();
            std::fs::File::open(path)
                .unwrap()
                .read_to_string(&mut content)
                .unwrap();
            assert!(!content.contains("hopread"));
        }
    }

    // , longread_demux ,,,,,,,,,,,,,,,,,,,,,,,,,,,,-

    #[test]
    fn test_longread_demux_falls_back_from_start_window_to_end_window() {
        use std::io::Read;

        let table = single_index_table("ACCGTACC", 1);
        let index = MatchIndex::build(&table).unwrap();

        let (bc_path, bc_writer, _g1) = named_writer();
        let (unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        let read1_seq = "NNNACCGTCCrestoftheread"; // 1-base deletion, near start
        let read2_seq = "somewhatlongreadbodyhereACCGTACC"; // intact, near the end
        let read3_seq = "TTTTTTTTTTTTTTTTTTTTTTTT"; // no match

        let mut input = tempfile::NamedTempFile::new().expect("Cannot create temp file");
        write!(
            input,
            ">read1\n{read1_seq}\n>read2\n{read2_seq}\n>read3\n{read3_seq}\n"
        )
        .expect("write failed");
        input.flush().expect("flush failed");

        let (unk_count, hop_count) = longread_demux(
            input.path().to_str().expect("non-utf8 path"),
            &index,
            &mut targets,
            1,
            5,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("longread_demux failed");

        assert_eq!(nb_records.get(&0), Some(&2));
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut bc_content = String::new();
        std::fs::File::open(&bc_path)
            .unwrap()
            .read_to_string(&mut bc_content)
            .unwrap();
        assert!(bc_content.contains("read1"));
        assert!(bc_content.contains("read2"));
        assert!(!bc_content.contains("read3"));

        let mut unk_content = String::new();
        std::fs::File::open(&unk_path)
            .unwrap()
            .read_to_string(&mut unk_content)
            .unwrap();
        assert!(unk_content.contains("read3"));
    }

    #[test]
    fn test_longread_demux_empty_barcode_data_errors() {
        let table = BarcodeTable {
            samples: vec![],
            dual_index: false,
            paired: false,
        };
        assert!(MatchIndex::build(&table).is_err());
    }

    #[test]
    fn test_longread_demux_dual_index_requires_both_ends() {
        use std::io::Read;

        // Component 1 expected near the start, component 2 near the end.
        let table = BarcodeTable {
            samples: vec![Sample {
                components: vec![
                    BarcodeComponent {
                        seq: "AAAACCCC".to_string(),
                    },
                    BarcodeComponent {
                        seq: "GGGGTTTT".to_string(),
                    },
                ],
                names: vec!["s1".to_string()],
            }],
            dual_index: true,
            paired: false,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (bc_path, bc_writer, _g1) = named_writer();
        let (_unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // read1: both ends present -> sample.
        // read2: only the start barcode present, nothing matching at the
        // end -> unknown (dual-index requires BOTH, no single-end-style
        // fallback).
        let read1 = "AAAACCCCmiddlebodyhereGGGGTTTT";
        let read2 = "AAAACCCCmiddlebodyherehere";

        let mut input = tempfile::NamedTempFile::new().unwrap();
        write!(input, ">read1\n{read1}\n>read2\n{read2}\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = longread_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            10,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut bc_content = String::new();
        std::fs::File::open(&bc_path)
            .unwrap()
            .read_to_string(&mut bc_content)
            .unwrap();
        assert!(bc_content.contains("read1"));
        assert!(!bc_content.contains("read2"));
    }

    #[test]
    fn test_longread_demux_dual_index_does_not_mix_strands_across_components() {
        // Component 1 ("AAAACCCC") and component 2 ("GGGGTTTT") are exact
        // reverse-complement partners of each other. A read that only
        // carries component 1 near its start, with no component 2
        // anywhere, must NOT be assigned: searching each component for
        // Strand::Both independently would let component 1 match on the
        // forward read while component 2 "matches" on the reverse
        // complement of that very same sequence , a physically
        // impossible combination, since one read is only ever one
        // strand. This must route to unknown.
        let table = BarcodeTable {
            samples: vec![Sample {
                components: vec![
                    BarcodeComponent {
                        seq: "AAAACCCC".to_string(),
                    },
                    BarcodeComponent {
                        seq: "GGGGTTTT".to_string(),
                    },
                ],
                names: vec!["s1".to_string()],
            }],
            dual_index: true,
            paired: false,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (_bc_path, bc_writer, _g1) = named_writer();
        let (_unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // No "GGGGTTTT" anywhere in this read , its only relation to
        // component 2 is that component 1's reverse complement happens
        // to equal it, which must not be enough.
        let read = "AAAACCCCmiddlebodyherehere";

        let mut input = tempfile::NamedTempFile::new().unwrap();
        write!(input, ">read\n{read}\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = longread_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            10,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), None);
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);
    }

    #[test]
    fn test_longread_demux_dual_index_matches_when_whole_read_is_reverse_complemented() {
        use std::io::Read;

        // The legitimate counterpart to the test above: a long-read
        // molecule can genuinely be sequenced on either strand. When
        // BOTH components are found consistently in the reverse
        // complement , not just one of them , that's a real match and
        // must still be assigned.
        let table = BarcodeTable {
            samples: vec![Sample {
                components: vec![
                    BarcodeComponent {
                        seq: "AAAACCCC".to_string(),
                    },
                    BarcodeComponent {
                        seq: "TTGGCCAA".to_string(),
                    },
                ],
                names: vec!["s1".to_string()],
            }],
            dual_index: true,
            paired: false,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (bc_path, bc_writer, _g1) = named_writer();
        let (_unk_path, unk_writer, _g2) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![bc_writer]],
            unknown: vec![unk_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // Build the read in true (forward-strand) orientation, then
        // reverse-complement the whole thing, exactly as would happen if
        // the molecule were sequenced from the other strand.
        let true_strand = b"AAAACCCCmiddlebodyhereTTGGCCAA";
        let read = String::from_utf8(matching::reverse_complement(true_strand)).unwrap();

        let mut input = tempfile::NamedTempFile::new().unwrap();
        write!(input, ">read\n{read}\n").unwrap();
        input.flush().unwrap();

        let (unk_count, hop_count) = longread_demux(
            input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            10,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 0);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);
        let mut bc_content = String::new();
        std::fs::File::open(&bc_path)
            .unwrap()
            .read_to_string(&mut bc_content)
            .unwrap();
        assert!(bc_content.contains("read"));
    }

    // , pe_demux, single-index ,,,,,,,,,,,,,,,,,,,,,,,,,

    #[test]
    fn test_pe_demux_keeps_mates_paired_and_routes_from_r1_only() {
        use std::io::Read;

        let table = single_index_table("ACCGTA", 2);
        let index = MatchIndex::build(&table).unwrap();

        let (fwd_path, fwd_writer, _g1) = named_writer();
        let (rev_path, rev_writer, _g2) = named_writer();
        let (unk_fwd_path, unk_fwd_writer, _g3) = named_writer();
        let (unk_rev_path, unk_rev_writer, _g4) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![fwd_writer, rev_writer]],
            unknown: vec![unk_fwd_writer, unk_rev_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // pair1's R1 carries barcode ACCGTA; its R2 mate does NOT. Both
        // records of pair1 must end up together, since the decision is
        // made from R1 only. pair2 matches nothing on R1, so both of its
        // mates go to unknown together.
        let (unk_count, hop_count) = pe_demux(
            "tests/test_R1.fq.gz",
            "tests/test_R2.fq.gz",
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("pe_demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut fwd_content = String::new();
        std::fs::File::open(&fwd_path)
            .unwrap()
            .read_to_string(&mut fwd_content)
            .unwrap();
        assert!(fwd_content.contains("pair1"));
        assert!(!fwd_content.contains("pair2"));

        let mut rev_content = String::new();
        std::fs::File::open(&rev_path)
            .unwrap()
            .read_to_string(&mut rev_content)
            .unwrap();
        assert!(rev_content.contains("pair1"));
        assert!(!rev_content.contains("pair2"));

        let mut unk_fwd_content = String::new();
        std::fs::File::open(&unk_fwd_path)
            .unwrap()
            .read_to_string(&mut unk_fwd_content)
            .unwrap();
        assert!(unk_fwd_content.contains("pair2"));

        let mut unk_rev_content = String::new();
        std::fs::File::open(&unk_rev_path)
            .unwrap()
            .read_to_string(&mut unk_rev_content)
            .unwrap();
        assert!(unk_rev_content.contains("pair2"));
    }

    #[test]
    fn test_pe_demux_errors_on_unequal_record_counts() {
        let table = single_index_table("ACCGTA", 2);
        let index = MatchIndex::build(&table).unwrap();
        let mut targets = DemuxTargets {
            samples: vec![vec![boxed_tempfile(), boxed_tempfile()]],
            unknown: vec![boxed_tempfile(), boxed_tempfile()],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        // test_R1.fq.gz has 2 records, short_R2.fq.gz has only 1 , this
        // must be a clear error, not silently truncate to the shorter file.
        let result = pe_demux(
            "tests/test_R1.fq.gz",
            "tests/short_R2.fq.gz",
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        );
        assert!(result.is_err());
    }

    // , pe_demux, dual-index ,,,,,,,,,,,,,,,,,,,,,,,,,

    #[test]
    fn test_pe_demux_dual_index_uses_r1_and_r2_independently() {
        use std::io::Read;

        // One sample identified by (R1 barcode, R2 barcode) together.
        let table = BarcodeTable {
            samples: vec![Sample {
                components: vec![
                    BarcodeComponent {
                        seq: "AAAA".to_string(),
                    },
                    BarcodeComponent {
                        seq: "TTTT".to_string(),
                    },
                ],
                names: vec!["s1_R1".to_string(), "s1_R2".to_string()],
            }],
            dual_index: true,
            paired: true,
        };
        let index = MatchIndex::build(&table).unwrap();

        let (fwd_path, fwd_writer, _g1) = named_writer();
        let (rev_path, rev_writer, _g2) = named_writer();
        let (unk_fwd_path, unk_fwd_writer, _g3) = named_writer();
        let (unk_rev_path, unk_rev_writer, _g4) = named_writer();
        let mut targets = DemuxTargets {
            samples: vec![vec![fwd_writer, rev_writer]],
            unknown: vec![unk_fwd_writer, unk_rev_writer],
            hopped: None,
        };
        let mut nb_records: HashMap<usize, u32> = HashMap::new();
        let mut nb_exact: HashMap<usize, u32> = HashMap::new();

        let mut fwd_input = tempfile::NamedTempFile::new().unwrap();
        let mut rev_input = tempfile::NamedTempFile::new().unwrap();
        // pair1: R1 has AAAA, R2 has TTTT -> matches the registered combo.
        // pair2: R1 has AAAA, R2 has GGGG -> R2 component doesn't match
        // anything registered -> unknown (not a hop: with only one
        // sample registered, there's no "other" sample's component to
        // disagree with).
        write!(fwd_input, ">pair1\nAAAArest\n>pair2\nAAAArest\n").unwrap();
        write!(rev_input, ">pair1\nTTTTrest\n>pair2\nGGGGrest\n").unwrap();
        fwd_input.flush().unwrap();
        rev_input.flush().unwrap();

        let (unk_count, hop_count) = pe_demux(
            fwd_input.path().to_str().unwrap(),
            rev_input.path().to_str().unwrap(),
            &index,
            &mut targets,
            0,
            &mut nb_records,
            &mut nb_exact,
        )
        .expect("pe_demux failed");

        assert_eq!(nb_records.get(&0), Some(&1));
        assert_eq!(unk_count, 1);
        assert_eq!(hop_count, 0);

        flush_targets(&mut targets);

        let mut fwd_content = String::new();
        std::fs::File::open(&fwd_path)
            .unwrap()
            .read_to_string(&mut fwd_content)
            .unwrap();
        assert!(fwd_content.contains("pair1"));
        assert!(!fwd_content.contains("pair2"));

        let mut rev_content = String::new();
        std::fs::File::open(&rev_path)
            .unwrap()
            .read_to_string(&mut rev_content)
            .unwrap();
        assert!(rev_content.contains("pair1"));
        assert!(!rev_content.contains("pair2"));

        let mut unk_fwd_content = String::new();
        std::fs::File::open(&unk_fwd_path)
            .unwrap()
            .read_to_string(&mut unk_fwd_content)
            .unwrap();
        assert!(unk_fwd_content.contains("pair2"));

        let mut unk_rev_content = String::new();
        std::fs::File::open(&unk_rev_path)
            .unwrap()
            .read_to_string(&mut unk_rev_content)
            .unwrap();
        assert!(unk_rev_content.contains("pair2"));
    }
}
