// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

use std::collections::HashSet;

use anyhow::anyhow;

const IUPAC_CODES: &[u8] = b"ACGTUNRYSWKMBDHV";
const XXX: &str = "XXX";

// Recognized barcode-file header columns. Presence of "barcode2" turns on
// dual/combinatorial-index mode; presence of "sample2" turns on
// paired-end mode. Any other header name is rejected as a typo rather
// than silently ignored.
const KNOWN_COLUMNS: &[&str] = &["barcode1", "barcode2", "sample1", "sample2"];

/// One barcode component attached to a sample (e.g. an i7 or i5 index).
/// Search-window / strand / match-mode fields will be added here in a
/// later milestone; kept as a single-field struct now so those additions
/// don't touch call sites.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BarcodeComponent {
    pub seq: String,
}

/// A sample as declared in the barcode file: identified by 1 (single
/// index) or 2 (dual/combinatorial index) barcode components, and
/// writing to 1 (single-end) or 2 (paired-end) output name slots.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sample {
    pub components: Vec<BarcodeComponent>,
    pub names: Vec<String>,
}

/// The parsed, validated content of a barcode file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BarcodeTable {
    pub samples: Vec<Sample>,
    pub dual_index: bool,
    pub paired: bool,
}

/// Parse a barcode file's content into a `BarcodeTable`. The first line
/// is a tab-separated header whose column *names* (not position or
/// count) determine the file's shape:
///   - "barcode1" (required), "sample1" (required)
///   - "barcode2" (optional) -> dual/combinatorial-index mode
///   - "sample2"  (optional) -> paired-end mode
///
/// Every data row must have the same number of tab-separated fields as
/// the header, in the same column order.
pub fn parse_barcode_table(content: &str) -> anyhow::Result<BarcodeTable> {
    let mut lines = content.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| anyhow!("Barcode file is empty"))?;
    let header: Vec<&str> = header_line.split('\t').collect();

    if header.iter().all(|h| h.trim().is_empty()) {
        return Err(anyhow!("Barcode file is empty"));
    }

    for &h in &header {
        if !KNOWN_COLUMNS.contains(&h) {
            return Err(anyhow!(
                "Barcode file header contains unrecognized column '{}'. Recognized columns are: {}.",
                h,
                KNOWN_COLUMNS.join(", ")
            ));
        }
    }

    let col_index = |name: &str| header.iter().position(|&h| h == name);
    let barcode1_idx = col_index("barcode1")
        .ok_or_else(|| anyhow!("Barcode file header is missing required column 'barcode1'"))?;
    let sample1_idx = col_index("sample1")
        .ok_or_else(|| anyhow!("Barcode file header is missing required column 'sample1'"))?;
    let barcode2_idx = col_index("barcode2");
    let sample2_idx = col_index("sample2");

    let dual_index = barcode2_idx.is_some();
    let paired = sample2_idx.is_some();
    let expected_cols = header.len();
    let n_components = if dual_index { 2 } else { 1 };

    let mut samples = Vec::new();
    let mut seen_keys: HashSet<Vec<String>> = HashSet::new();
    let mut component_lens: Vec<Option<usize>> = vec![None; n_components];

    for (idx, line) in lines.enumerate() {
        let line_no = idx + 2; // +1 for the header line, +1 for 1-based numbering
        if line.is_empty() {
            continue;
        }

        let row: Vec<&str> = line.split('\t').collect();
        if row.len() != expected_cols {
            return Err(anyhow!(
                "Barcode file line {}: expected {} tab-separated column(s) matching the header, found {}",
                line_no,
                expected_cols,
                row.len()
            ));
        }
        if row.iter().any(|f| f.is_empty()) {
            return Err(anyhow!(
                "Barcode file line {}: contains an empty field",
                line_no
            ));
        }

        let barcode1 = row[barcode1_idx];
        let barcode2 = barcode2_idx.map(|i| row[i]);
        let sample1 = row[sample1_idx].to_string();
        let sample2 = sample2_idx.map(|i| row[i].to_string());

        let component_seqs: Vec<&str> = std::iter::once(barcode1).chain(barcode2).collect();

        for (component_idx, &bc) in component_seqs.iter().enumerate() {
            if bc.eq_ignore_ascii_case(XXX) {
                return Err(anyhow!(
                    "Barcode file line {}: '{}' is reserved internally for unknown/unmatched reads and cannot be used as a barcode",
                    line_no,
                    XXX
                ));
            }
            if !bc
                .bytes()
                .all(|b| IUPAC_CODES.contains(&b.to_ascii_uppercase()))
            {
                return Err(anyhow!(
                    "Barcode file line {}: barcode '{}' contains characters that are not valid IUPAC nucleotide codes",
                    line_no,
                    bc
                ));
            }
            match component_lens[component_idx] {
                None => component_lens[component_idx] = Some(bc.len()),
                Some(len) if len != bc.len() => {
                    return Err(anyhow!(
                        "Barcode file line {}: barcode '{}' has length {}, but earlier barcodes in column {} have length {}. All barcodes in the same column must be the same length.",
                        line_no,
                        bc,
                        bc.len(),
                        component_idx + 1,
                        len
                    ));
                }
                _ => {}
            }
        }

        let key: Vec<String> = component_seqs.iter().map(|s| s.to_string()).collect();
        if !seen_keys.insert(key) {
            return Err(anyhow!(
                "Barcode file line {}: this barcode combination appears more than once",
                line_no
            ));
        }

        let components = component_seqs
            .into_iter()
            .map(|s| BarcodeComponent { seq: s.to_string() })
            .collect();
        let names = std::iter::once(sample1).chain(sample2).collect();

        samples.push(Sample { components, names });
    }

    if samples.is_empty() {
        return Err(anyhow!("Barcode file has no data rows"));
    }

    Ok(BarcodeTable {
        samples,
        dual_index,
        paired,
    })
}

// Hamming distance between two byte strings, counting only up to the
// length of the shorter one. Barcodes within the same component column
// are already validated to share one length by `parse_barcode_table`,
// so in practice `a.len() == b.len()` whenever this is called from
// `check_barcode_separation`.
fn hamming(a: &str, b: &str) -> usize {
    a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count()
}

/// Pre-flight check: refuse to start a run whose registered barcodes are
/// mathematically ambiguous at the given mismatch tolerance. Two
/// barcodes A and B with pairwise Hamming distance d(A,B) <= 2*mismatch
/// have at least one reachable sequence equidistant from both -- some
/// read could tie between them no matter how the matcher breaks ties,
/// because the ambiguity is in the barcode *design*, not the matching
/// algorithm. The same triangle-inequality argument holds for edit
/// (Levenshtein) distance, which is also a metric -- but the metric used
/// here MUST match the one the matcher will actually use: for two
/// equal-length barcodes, edit distance can be far smaller than Hamming
/// distance (e.g. "ACGTC" vs "CGTCA" differ at all 5 positions --
/// Hamming distance 5 -- but are only a delete-and-append apart -- edit
/// distance 2). Using Hamming distance to pre-flight-check a barcode set
/// that will actually be matched by edit distance would silently miss
/// real ambiguity, so `use_edit_distance` selects the correct metric.
/// Checked independently per barcode component column, since each
/// component is matched independently.
pub fn check_barcode_separation(
    table: &BarcodeTable,
    tolerance: u8,
    use_edit_distance: bool,
) -> anyhow::Result<()> {
    let n_components = if table.dual_index { 2 } else { 1 };
    let threshold = 2 * tolerance as usize;
    let metric_name = if use_edit_distance {
        "edit distance"
    } else {
        "base(s)"
    };
    let flag_name = "--errors";

    for component_idx in 0..n_components {
        let mut seqs: Vec<&str> = table
            .samples
            .iter()
            .map(|s| s.components[component_idx].seq.as_str())
            .collect();
        seqs.sort_unstable();
        seqs.dedup();

        for i in 0..seqs.len() {
            for j in (i + 1)..seqs.len() {
                let d = if use_edit_distance {
                    triple_accel::levenshtein(seqs[i].as_bytes(), seqs[j].as_bytes()) as usize
                } else {
                    hamming(seqs[i], seqs[j])
                };
                if d <= threshold {
                    return Err(anyhow!(
                        "Barcode design is ambiguous at {} {}: barcodes '{}' and '{}' \
                         (barcode column {}) are only {} {} apart, so some read could tie \
                         between them. Lower {}, redesign these barcodes, or pass \
                         `--allow-ambiguous-barcodes` to proceed anyway (such reads will be \
                         routed to the unknown/unmatched output).",
                        flag_name,
                        tolerance,
                        seqs[i],
                        seqs[j],
                        component_idx + 1,
                        d,
                        metric_name,
                        flag_name
                    ));
                }
            }
        }
    }

    Ok(())
}

// Tests -----------------------------------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    // -- parse_barcode_table: valid shapes ---------------------------------

    #[test]
    fn test_parse_valid_se_single_index() {
        let content = "barcode1\tsample1\nACCGTA\tsample1\nATTGTT\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(!table.dual_index);
        assert!(!table.paired);
        assert_eq!(table.samples.len(), 2);
        assert_eq!(
            table.samples[0].components,
            vec![BarcodeComponent {
                seq: "ACCGTA".into()
            }]
        );
        assert_eq!(table.samples[0].names, vec!["sample1".to_string()]);
    }

    #[test]
    fn test_parse_valid_pe_single_index() {
        let content = "barcode1\tsample1\tsample2\nACCGTA\ts1_R1\ts1_R2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(!table.dual_index);
        assert!(table.paired);
        assert_eq!(
            table.samples[0].names,
            vec!["s1_R1".to_string(), "s1_R2".to_string()]
        );
    }

    #[test]
    fn test_parse_valid_se_dual_index() {
        let content = "barcode1\tbarcode2\tsample1\nACCGTA\tTTGGCC\tsample1\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(table.dual_index);
        assert!(!table.paired);
        assert_eq!(
            table.samples[0].components,
            vec![
                BarcodeComponent {
                    seq: "ACCGTA".into()
                },
                BarcodeComponent {
                    seq: "TTGGCC".into()
                }
            ]
        );
    }

    #[test]
    fn test_parse_valid_pe_dual_index() {
        let content = "barcode1\tbarcode2\tsample1\tsample2\nACCGTA\tTTGGCC\ts1_R1\ts1_R2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(table.dual_index);
        assert!(table.paired);
    }

    #[test]
    fn test_parse_header_column_order_independent() {
        // sample1 declared before barcode1 in the header; parsing must
        // still find the right value for each by name, not position.
        let content = "sample1\tbarcode1\nreadA\tACCGTA\n";
        let table = parse_barcode_table(content).unwrap();
        assert_eq!(table.samples[0].components[0].seq, "ACCGTA");
        assert_eq!(table.samples[0].names[0], "readA");
    }

    // -- parse_barcode_table: rejections ------------------------------------

    #[test]
    fn test_parse_empty_file_rejected() {
        assert!(parse_barcode_table("").is_err());
    }

    #[test]
    fn test_parse_no_data_rows_rejected() {
        assert!(parse_barcode_table("barcode1\tsample1\n").is_err());
    }

    #[test]
    fn test_parse_missing_required_barcode1_rejected() {
        let content = "sample1\nreadA\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_missing_required_sample1_rejected() {
        let content = "barcode1\nACCGTA\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_unrecognized_column_rejected() {
        let content = "barcode1\tSample1\nACCGTA\treadA\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_row_column_count_mismatch_rejected() {
        let content = "barcode1\tsample1\tsample2\nACCGTA\treadA\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_empty_field_rejected() {
        let content = "barcode1\tsample1\nACCGTA\t\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_xxx_barcode_rejected_case_insensitive() {
        let content = "barcode1\tsample1\nxxx\tsample1\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_non_iupac_characters_rejected() {
        let content = "barcode1\tsample1\nACCZTA\tsample1\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_mixed_length_in_same_column_rejected() {
        let content = "barcode1\tsample1\nACCGTA\tsample1\nACC\tsample2\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_duplicate_single_barcode_rejected() {
        let content = "barcode1\tsample1\nACCGTA\tsample1\nACCGTA\tsample2\n";
        assert!(parse_barcode_table(content).is_err());
    }

    #[test]
    fn test_parse_dual_index_allows_shared_component_across_different_pairs() {
        // barcode1 repeated is fine as long as the FULL (barcode1,
        // barcode2) combination is unique -- that's the whole point of
        // combinatorial indexing.
        let content =
            "barcode1\tbarcode2\tsample1\nACCGTA\tTTGGCC\tsample1\nACCGTA\tAAAACC\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        assert_eq!(table.samples.len(), 2);
    }

    #[test]
    fn test_parse_dual_index_duplicate_combination_rejected() {
        let content =
            "barcode1\tbarcode2\tsample1\nACCGTA\tTTGGCC\tsample1\nACCGTA\tTTGGCC\tsample2\n";
        assert!(parse_barcode_table(content).is_err());
    }

    // -- check_barcode_separation --------------------------------------------

    #[test]
    fn test_separation_ok_when_well_separated() {
        let content = "barcode1\tsample1\nACCGTA\tsample1\nTTTTTT\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(check_barcode_separation(&table, 1, false).is_ok());
    }

    #[test]
    fn test_separation_rejects_ambiguous_pair_at_nonzero_mismatch() {
        // Two distinct barcodes 1 base apart: at mismatch=1 a read could
        // tie between them (threshold = 2*1 = 2 >= 1).
        let content = "barcode1\tsample1\nACCGTA\tsample1\nACCGTT\tsample2\n"; // distance 1
        let table = parse_barcode_table(content).unwrap();
        assert!(check_barcode_separation(&table, 1, false).is_err());
    }

    #[test]
    fn test_separation_boundary_distance_equal_to_threshold_rejected() {
        // distance 2, mismatch 1 -> threshold = 2*1 = 2 -> d <= threshold -> reject
        let content = "barcode1\tsample1\nACCGTA\tsample1\nACTGTT\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        let d = hamming("ACCGTA", "ACTGTT");
        assert_eq!(d, 2);
        assert!(check_barcode_separation(&table, 1, false).is_err());
    }

    #[test]
    fn test_separation_just_above_threshold_accepted() {
        // distance 3, mismatch 1 -> threshold = 2 -> d > threshold -> ok
        let content = "barcode1\tsample1\nACCGTA\tsample1\nAGTGTC\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        let d = hamming("ACCGTA", "AGTGTC");
        assert_eq!(d, 3);
        assert!(check_barcode_separation(&table, 1, false).is_ok());
    }

    #[test]
    fn test_separation_checks_each_dual_index_column_independently() {
        // barcode1 column is fine (well separated); barcode2 column has
        // an ambiguous pair at mismatch 1. Must still be caught even
        // though it's not in the first component.
        let content = "barcode1\tbarcode2\tsample1\n\
                        AAAAAA\tACCGTA\tsample1\n\
                        TTTTTT\tACCGTT\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(check_barcode_separation(&table, 1, false).is_err());
    }

    #[test]
    fn test_separation_edit_distance_catches_what_hamming_misses() {
        // "ACGTC" and "CGTCA" differ at all 5 positions under Hamming
        // (distance 5 -- the Hamming check would wave this through at
        // --mismatch 1, threshold 2) but are a delete-and-append apart
        // under edit distance (distance 2 -- genuinely ambiguous at
        // --max-edits 1, threshold 2). This is exactly why the
        // separation check must use the SAME metric the matcher does.
        let content = "barcode1\tsample1\nACGTC\tsample1\nCGTCA\tsample2\n";
        let table = parse_barcode_table(content).unwrap();

        assert!(check_barcode_separation(&table, 1, false).is_ok()); // Hamming: misses it
        assert!(check_barcode_separation(&table, 1, true).is_err()); // edit distance: catches it
    }

    #[test]
    fn test_separation_edit_distance_respects_threshold() {
        // Two barcodes an edit distance of 4 apart must be accepted at
        // --max-edits 1 (threshold 2).
        let content = "barcode1\tsample1\nAAAAAAAA\tsample1\nTTTTTTTT\tsample2\n";
        let table = parse_barcode_table(content).unwrap();
        assert!(check_barcode_separation(&table, 1, true).is_ok());
    }
}
