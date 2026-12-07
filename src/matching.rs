// Copyright 2021-2026 Anicet Ebou.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed except according
// to those terms.

//! Generalized barcode matching.
//!
//! Today's matcher (what v0.7 shipped) checked a barcode against exactly
//! one fixed slice of the read: offset 0, forward strand, Hamming
//! distance. This module generalizes all three of those choices without
//! changing that default behavior:
//!   - `SearchWindow` lets a barcode be searched across a small range of
//!     start offsets, so short-read heterogeneity spacers don't break
//!     matching.
//!   - `Strand` lets a barcode also be searched on the read's reverse
//!     complement, needed for long-read kits where orientation isn't
//!     fixed.
//!   - `MatchMode` separates *how* distance is computed -- Hamming for
//!     short reads, or bounded edit (Levenshtein) distance for
//!     indel-heavy long-read platforms (Nanopore/PacBio) -- from the
//!     position/strand search around it.
//!
//! `find_best_match` ties these together and keeps the same ambiguity
//! policy the original `best_barcode_match` had: among all barcodes
//! within tolerance anywhere in the search space, the one with the
//! fewest edits wins; a genuine tie between two *different* barcodes
//! (not two offsets/strands of the same barcode) returns `None` so the
//! caller routes the read to unknown rather than guessing.
//!
//! Edit-distance search uses `triple_accel::levenshtein_search_simd_with_opts`
//! (verified against its real source/API before use -- see the project
//! history around the niffler signature mismatch for why that matters
//! here). Rather than probing discrete offsets the way Hamming does,
//! edit-distance search resolves a `SearchWindow` into one contiguous
//! byte region and searches it in a single unanchored pass: an
//! insertion/deletion shifts where the barcode actually starts, so a
//! discrete per-offset search would be both slower and conceptually
//! wrong for indel-tolerant matching.

use std::ops::Range;

use triple_accel::levenshtein::{levenshtein_search_simd_with_opts, LEVENSHTEIN_COSTS};
use triple_accel::SearchType;

/// Which strand(s) to search a barcode against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// Only the read as given.
    Forward,
    /// The read as given, and its reverse complement.
    Both,
}

/// Which orientation an actual match was found on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Orientation {
    Forward,
    Reverse,
}

/// Where in a read to look for a barcode: a small range of candidate
/// start offsets, either counted from the start of the (possibly
/// reverse-complemented) read, or from its end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SearchWindow {
    pub offsets: Range<usize>,
    pub from_end: bool,
}

impl SearchWindow {
    /// Today's v0.7 behavior: the barcode must start exactly at offset 0.
    pub fn exact() -> Self {
        SearchWindow {
            offsets: 0..1,
            from_end: false,
        }
    }

    /// Search every start offset from 0 up to and including `max_offset`,
    /// to tolerate a variable-length heterogeneity spacer before the
    /// barcode.
    pub fn start_tolerant(max_offset: usize) -> Self {
        SearchWindow {
            offsets: 0..(max_offset + 1),
            from_end: false,
        }
    }

    /// A window anchored near the end of the read instead of the start
    /// (e.g. a long-read barcode expected near the read's tail).
    /// `max_offset` is how far from the very end the barcode's start may
    /// drift.
    pub fn end_tolerant(max_offset: usize) -> Self {
        SearchWindow {
            offsets: 0..(max_offset + 1),
            from_end: true,
        }
    }

    /// Resolve this window, for a haystack of `haystack_len` and a
    /// barcode of `bc_len`, into the concrete list of valid start
    /// offsets into the haystack (valid meaning `start + bc_len <=
    /// haystack_len`). Used by Hamming search. Never panics on a
    /// haystack shorter than the barcode -- it simply yields no offsets.
    fn resolve(&self, haystack_len: usize, bc_len: usize) -> Vec<usize> {
        if bc_len > haystack_len {
            return Vec::new();
        }
        let max_start = haystack_len - bc_len;
        self.offsets
            .clone()
            .filter_map(|k| {
                if self.from_end {
                    // k = distance from the end; start = max_start - k.
                    (k <= max_start).then_some(max_start - k)
                } else {
                    // k is the start offset directly.
                    (k <= max_start).then_some(k)
                }
            })
            .collect()
    }

    /// Resolve this window into a single contiguous byte region of the
    /// haystack to search in one unanchored edit-distance pass. `slack`
    /// extra bases beyond the barcode length absorb a possible
    /// insertion. Returns `None` if no valid, non-empty region exists
    /// (e.g. the haystack is shorter than the window needs).
    fn edit_distance_region(
        &self,
        haystack_len: usize,
        bc_len: usize,
        slack: usize,
    ) -> Option<(usize, usize)> {
        if haystack_len == 0 {
            return None;
        }
        let first_offset = self.offsets.start;
        let last_offset = self.offsets.end.saturating_sub(1);

        let (region_start, region_end) = if self.from_end {
            let max_start = haystack_len.saturating_sub(bc_len);
            let region_start = max_start.saturating_sub(last_offset).saturating_sub(slack);
            (region_start, haystack_len)
        } else {
            let region_start = first_offset.min(haystack_len);
            let region_end = (last_offset + bc_len + slack).min(haystack_len);
            (region_start, region_end)
        };

        (region_start < region_end).then_some((region_start, region_end))
    }
}

/// How to compute the distance between a barcode and a read slice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchMode {
    /// Substitution-only distance; cheap, appropriate for short reads
    /// where indel errors are rare.
    Hamming { max_mismatch: u8 },
    /// Substitutions, insertions and deletions; needed for long-read
    /// platforms (Nanopore/PacBio) whose dominant error mode is indels.
    EditDistance { max_edits: u8 },
}

/// The outcome of a successful, unambiguous match.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MatchResult<'a> {
    pub barcode: &'a [u8],
    pub offset: usize,
    pub strand: Orientation,
    pub distance: u8,
}

fn hamming(a: &[u8], b: &[u8]) -> u8 {
    a.iter().zip(b.iter()).map(|(x, y)| (x != y) as u8).sum()
}

fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other, // N and anything unexpected pass through unchanged
    }
}

/// Reverse complement of a nucleotide sequence (IUPAC-code aware).
/// Hand-rolled rather than pulled from a crate: it is a handful of lines
/// and trivially testable on its own, which beats taking on an
/// unverified dependency API for something this small.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

/// Build the list of (orientation, haystack) pairs to search, given the
/// read and, when needed, its precomputed reverse complement.
fn haystacks_for<'h>(
    read_seq: &'h [u8],
    revcomp: Option<&'h [u8]>,
    strand: Strand,
) -> Vec<(Orientation, &'h [u8])> {
    let mut haystacks = vec![(Orientation::Forward, read_seq)];
    if strand == Strand::Both {
        haystacks.push((
            Orientation::Reverse,
            revcomp.expect("revcomp must be precomputed when Strand::Both"),
        ));
    }
    haystacks
}

/// This barcode's best (lowest-distance) Hamming match anywhere in the
/// allowed offsets/strands, or `None` if nothing is within tolerance.
fn hamming_best_for_barcode(
    bc: &[u8],
    read_seq: &[u8],
    revcomp: Option<&[u8]>,
    window: &SearchWindow,
    strand: Strand,
    max_mismatch: u8,
) -> Option<(u8, usize, Orientation)> {
    let mut best: Option<(u8, usize, Orientation)> = None;

    for (orientation, haystack) in haystacks_for(read_seq, revcomp, strand) {
        for offset in window.resolve(haystack.len(), bc.len()) {
            let slice = &haystack[offset..offset + bc.len()];
            let d = hamming(bc, slice);
            if d > max_mismatch {
                continue;
            }
            match best {
                None => best = Some((d, offset, orientation)),
                Some((bd, _, _)) if d < bd => best = Some((d, offset, orientation)),
                _ => {}
            }
        }
    }

    best
}

/// This barcode's best (lowest-edit-distance) match anywhere in the
/// window's resolved region, on the allowed strand(s), or `None` if
/// nothing is within tolerance. `slack` bounds how much longer than the
/// barcode the searched region is, to absorb a possible insertion.
fn edit_distance_best_for_barcode(
    bc: &[u8],
    read_seq: &[u8],
    revcomp: Option<&[u8]>,
    window: &SearchWindow,
    strand: Strand,
    max_edits: u8,
) -> Option<(u8, usize, Orientation)> {
    let mut best: Option<(u8, usize, Orientation)> = None;
    let slack = max_edits as usize;

    for (orientation, haystack) in haystacks_for(read_seq, revcomp, strand) {
        let Some((region_start, region_end)) =
            window.edit_distance_region(haystack.len(), bc.len(), slack)
        else {
            continue;
        };
        let region = &haystack[region_start..region_end];

        for m in levenshtein_search_simd_with_opts(
            bc,
            region,
            max_edits as u32,
            SearchType::Best,
            LEVENSHTEIN_COSTS,
            false,
        ) {
            // triple_accel guarantees m.k <= the k threshold we passed
            // (max_edits, a u8), so this cast never truncates.
            let d = m.k as u8;
            let offset = region_start + m.start;
            match best {
                None => best = Some((d, offset, orientation)),
                Some((bd, _, _)) if d < bd => best = Some((d, offset, orientation)),
                _ => {}
            }
        }
    }

    best
}

/// Apply the shared cross-barcode tie policy: the lowest-distance
/// candidate wins; a tie at the lowest distance between two *different*
/// barcodes is ambiguous (`None`). Shared by both match modes so the
/// ambiguity policy can never silently drift between them.
fn resolve_best<'a>(
    candidates: impl Iterator<Item = (&'a [u8], u8, usize, Orientation)>,
) -> Option<MatchResult<'a>> {
    let mut best: Option<(u8, &'a [u8], usize, Orientation)> = None;
    let mut tied = false;

    for (bc, d, offset, orientation) in candidates {
        match best {
            None => best = Some((d, bc, offset, orientation)),
            Some((bd, _, _, _)) if d < bd => {
                best = Some((d, bc, offset, orientation));
                tied = false;
            }
            Some((bd, _, _, _)) if d == bd => tied = true,
            _ => {}
        }
    }

    if tied {
        None
    } else {
        best.map(|(distance, barcode, offset, strand)| MatchResult {
            barcode,
            offset,
            strand,
            distance,
        })
    }
}

/// Search `barcodes` against `read_seq` according to `window`, `strand`,
/// and `mode`, and return the single best unambiguous match, if any.
///
/// For each barcode, the best (lowest-distance) match achievable
/// anywhere in the search space (any allowed offset, any allowed strand)
/// is found first; barcodes are then compared against each other by
/// that best distance. This means a barcode matching at two different
/// offsets, or on both strands, is not itself an ambiguity -- it's still
/// one barcode, hence one sample. Ambiguity is only ever between two
/// *different* barcode sequences tied at the same best distance.
pub fn find_best_match<'a>(
    barcodes: &[&'a [u8]],
    read_seq: &[u8],
    window: &SearchWindow,
    strand: Strand,
    mode: MatchMode,
) -> Option<MatchResult<'a>> {
    // Reverse complement is only computed when actually needed, so the
    // common forward-only, short-read path pays nothing for it.
    let revcomp = match strand {
        Strand::Forward => None,
        Strand::Both => Some(reverse_complement(read_seq)),
    };

    match mode {
        MatchMode::Hamming { max_mismatch } => resolve_best(barcodes.iter().filter_map(|&bc| {
            hamming_best_for_barcode(
                bc,
                read_seq,
                revcomp.as_deref(),
                window,
                strand,
                max_mismatch,
            )
            .map(|(d, offset, orientation)| (bc, d, offset, orientation))
        })),
        MatchMode::EditDistance { max_edits } => resolve_best(barcodes.iter().filter_map(|&bc| {
            edit_distance_best_for_barcode(
                bc,
                read_seq,
                revcomp.as_deref(),
                window,
                strand,
                max_edits,
            )
            .map(|(d, offset, orientation)| (bc, d, offset, orientation))
        })),
    }
}

// Tests -----------------------------------------------------------------------------
#[cfg(test)]
mod tests {
    use super::*;

    fn hamming_mode(max_mismatch: u8) -> MatchMode {
        MatchMode::Hamming { max_mismatch }
    }

    fn edit_mode(max_edits: u8) -> MatchMode {
        MatchMode::EditDistance { max_edits }
    }

    // -- parity with the original best_barcode_match behavior ---------------

    #[test]
    fn test_exact_wins_over_mismatch() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA", b"ATTGTT"];
        let seq = b"ACCGTA";
        let m = find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(1),
        )
        .unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.offset, 0);
        assert_eq!(m.distance, 0);
    }

    #[test]
    fn test_prefers_lower_mismatch_count() {
        let barcodes: Vec<&[u8]> = vec![b"AACGTA", b"TTTGTA"];
        let seq = b"ACCGTA";
        let m = find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(3),
        )
        .unwrap();
        assert_eq!(m.barcode, b"AACGTA".as_ref());
    }

    #[test]
    fn test_ambiguous_tie_returns_none() {
        let barcodes: Vec<&[u8]> = vec![b"AACGTA", b"ACCGTT"];
        let seq = b"ACCGTA";
        assert!(find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(1)
        )
        .is_none());
    }

    #[test]
    fn test_no_candidate_within_threshold() {
        let barcodes: Vec<&[u8]> = vec![b"TTTTTT"];
        let seq = b"ACCGTA";
        assert!(find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(1)
        )
        .is_none());
    }

    #[test]
    fn test_single_exact_candidate() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"ACCGTA";
        let m = find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(0),
        )
        .unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
    }

    #[test]
    fn test_short_read_shorter_than_barcode_yields_no_match_not_panic() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"AC"; // shorter than the barcode
        assert!(find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(0)
        )
        .is_none());
    }

    // -- position-tolerant window (direction 4) ------------------------------

    #[test]
    fn test_window_finds_barcode_shifted_by_spacer() {
        // A 2-base heterogeneity spacer ("NN") precedes the barcode.
        // SearchWindow::exact() (offset 0 only) must NOT find it...
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"NNACCGTAREST";
        assert!(find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(0)
        )
        .is_none());

        // ...but a window tolerant of up to a 2-base spacer must.
        let window = SearchWindow::start_tolerant(2);
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, hamming_mode(0)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.offset, 2);
    }

    #[test]
    fn test_window_still_enforces_mismatch_threshold_at_every_offset() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        // Barcode present at offset 2, but with 2 mismatches baked in.
        let seq = b"NNAGCGTT";
        let window = SearchWindow::start_tolerant(2);
        assert!(
            find_best_match(&barcodes, seq, &window, Strand::Forward, hamming_mode(1)).is_none()
        );
    }

    #[test]
    fn test_window_same_barcode_at_multiple_offsets_is_not_a_tie() {
        // The barcode matches exactly at offset 0 AND, coincidentally,
        // within tolerance at offset 1 too -- that must NOT be treated
        // as an ambiguous tie, since it's the same barcode either way.
        let barcodes: Vec<&[u8]> = vec![b"AAAA"];
        let seq = b"AAAAA"; // offset 0: AAAA (0 mm); offset 1: AAAA (0 mm)
        let window = SearchWindow::start_tolerant(1);
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, hamming_mode(0)).unwrap();
        assert_eq!(m.barcode, b"AAAA".as_ref());
    }

    // -- reverse-complement / strand search -----------------------------------

    #[test]
    fn test_reverse_complement_basic() {
        assert_eq!(reverse_complement(b"ACGT"), b"ACGT"); // palindrome
        assert_eq!(reverse_complement(b"AACCGGTT"), b"AACCGGTT".to_vec());
        assert_eq!(reverse_complement(b"GATTACA"), b"TGTAATC".to_vec());
    }

    #[test]
    fn test_reverse_complement_handles_iupac_codes() {
        // N stays N; R (A/G) <-> Y (C/T) swap under complementation.
        assert_eq!(reverse_complement(b"ANR"), b"YNT".to_vec());
    }

    #[test]
    fn test_strand_forward_does_not_find_reverse_complement_match() {
        let barcodes: Vec<&[u8]> = vec![b"GATTACA"];
        let seq = reverse_complement(b"GATTACA"); // == TGTAATC
        assert!(find_best_match(
            &barcodes,
            &seq,
            &SearchWindow::exact(),
            Strand::Forward,
            hamming_mode(0)
        )
        .is_none());
    }

    #[test]
    fn test_strand_both_finds_reverse_complement_match() {
        let barcodes: Vec<&[u8]> = vec![b"GATTACA"];
        let seq = reverse_complement(b"GATTACA");
        let m = find_best_match(
            &barcodes,
            &seq,
            &SearchWindow::exact(),
            Strand::Both,
            hamming_mode(0),
        )
        .unwrap();
        assert_eq!(m.barcode, b"GATTACA".as_ref());
        assert_eq!(m.strand, Orientation::Reverse);
    }

    #[test]
    fn test_strand_both_prefers_forward_when_both_match_equally_well() {
        // A palindromic sequence matches identically on both strands;
        // this is the same barcode either way, so it must resolve
        // (not tie), and forward wins by being checked first.
        let barcodes: Vec<&[u8]> = vec![b"ACGT"];
        let seq = b"ACGT";
        let m = find_best_match(
            &barcodes,
            seq,
            &SearchWindow::exact(),
            Strand::Both,
            hamming_mode(0),
        )
        .unwrap();
        assert_eq!(m.barcode, b"ACGT".as_ref());
        assert_eq!(m.strand, Orientation::Forward);
    }

    // -- edit-distance matching (direction 5) --------------------------------

    #[test]
    fn test_edit_distance_exact_match() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"ACCGTAREST";
        let window = SearchWindow::start_tolerant(2);
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(2)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.distance, 0);
        assert_eq!(m.offset, 0);
    }

    #[test]
    fn test_edit_distance_tolerates_insertion_before_barcode() {
        // A single inserted base shifts the true start by 1 -- something
        // Hamming at a fixed offset cannot see past, but edit distance
        // naturally absorbs since it's searching a region, not a slot.
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"XACCGTAREST";
        let window = SearchWindow::start_tolerant(0); // no Hamming-style offset tolerance given
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.distance, 0); // the barcode itself is found intact
        assert_eq!(m.offset, 1);
    }

    #[test]
    fn test_edit_distance_tolerates_deletion_inside_barcode() {
        // One base deleted from within the barcode itself (a long-read
        // sequencing error), not just drift before it.
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"]; // 6 bases
        let seq = b"NNACCGTREST"; // "ACCGT" + "REST": the trailing 'A' of
                                  // the barcode is missing
        let window = SearchWindow::start_tolerant(2);
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.distance, 1);
    }

    #[test]
    fn test_edit_distance_no_match_beyond_threshold() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"TTTTTTTTTT";
        let window = SearchWindow::start_tolerant(2);
        assert!(find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).is_none());
    }

    #[test]
    fn test_edit_distance_ambiguous_tie_returns_none() {
        // Two distinct barcodes both reachable at the same edit distance
        // from the read -- a genuine tie, must route to unknown.
        let barcodes: Vec<&[u8]> = vec![b"AAAAAA", b"CAAAAA"];
        let seq = b"TAAAAA"; // 1 substitution from each
        let window = SearchWindow::exact();
        assert!(find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).is_none());
    }

    #[test]
    fn test_edit_distance_end_tolerant_window_for_long_read_tail_barcode() {
        // Barcode expected near the read's tail (e.g. a long-read kit
        // that attaches it at the 3' end), with a couple of bases of
        // drift and one indel tolerated.
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq = b"SOMELONGREADBODYXXACCGTAZZ"; // barcode sits near the end, offset by trailing "ZZ"
        let window = SearchWindow::end_tolerant(4);
        let m = find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.distance, 0);
    }

    #[test]
    fn test_edit_distance_strand_both_finds_barcode_on_reverse_complement() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let fwd_seq = b"NNACCGTAREST";
        let seq = reverse_complement(fwd_seq);
        let window = SearchWindow::start_tolerant(2);
        let m = find_best_match(&barcodes, &seq, &window, Strand::Both, edit_mode(1)).unwrap();
        assert_eq!(m.barcode, b"ACCGTA".as_ref());
        assert_eq!(m.strand, Orientation::Reverse);
    }

    #[test]
    fn test_edit_distance_empty_haystack_yields_no_match_not_panic() {
        let barcodes: Vec<&[u8]> = vec![b"ACCGTA"];
        let seq: &[u8] = b"";
        let window = SearchWindow::start_tolerant(2);
        assert!(find_best_match(&barcodes, seq, &window, Strand::Forward, edit_mode(1)).is_none());
    }
}
