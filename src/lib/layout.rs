//! Reference geometry: panels on one shared scale, and what each CIGAR segment covers.
//!
//! Alignments far apart on a contig, or on different contigs, get their own
//! panels with a broken axis between them. Every panel uses the same bases per
//! column, so lengths compare across breaks.

use std::collections::BTreeMap;
use std::ops::RangeInclusive;

use crate::mods;
use crate::record::{Op, Record};

/// Columns between panels, where the axis break is drawn.
pub const BREAK: usize = 6;
/// Insertions and deletions at least this long are structural and always drawn.
pub const SV_MIN: u64 = 50;
/// Skips at least this long are splice junctions.
pub const SPLICE_MIN: u64 = 50;
/// At most this many panels; alignments beyond them are listed instead.
pub const MAX_PANELS: usize = 4;

#[derive(Clone, Debug, PartialEq)]
pub struct Panel {
    pub contig: String,
    pub lo: i64,
    pub hi: i64,
    pub x0: usize,
    pub x1: usize,
}

impl Panel {
    pub fn col(&self, pos: i64) -> usize {
        self.at(self.offset(pos))
    }

    /// Every column from `lo` through `hi`, each base reaching the next base's column.
    pub fn span(&self, lo: i64, hi: i64) -> RangeInclusive<usize> {
        let last = self.offset(hi).max(self.offset(hi + 1) - 1);
        self.col(lo)..=self.at(last)
    }

    fn cols(&self) -> i64 {
        i64::try_from(self.x1 - self.x0 + 1).unwrap_or(i64::MAX)
    }

    fn offset(&self, pos: i64) -> i64 {
        (pos - self.lo) * self.cols() / (self.hi - self.lo + 1).max(1)
    }

    fn at(&self, offset: i64) -> usize {
        self.x0 + usize::try_from(offset.clamp(0, self.cols() - 1)).unwrap_or(0)
    }

    pub fn contains(&self, contig: &str, pos: i64) -> bool {
        self.contig == contig && self.lo <= pos && pos <= self.hi
    }

    // Columns and spans are far below 2^52, so the conversion is exact.
    #[allow(clippy::cast_precision_loss)]
    pub fn bases_per_col(&self) -> f64 {
        (self.hi - self.lo + 1) as f64 / (self.x1 - self.x0 + 1) as f64
    }

    /// Whether single bases are smaller than a column.
    pub fn is_coarse(&self) -> bool {
        self.bases_per_col() > 2.5
    }

    /// Deletions at least this long are drawn as gaps; shorter ones vanish into the bar.
    // The value is a small positive column count.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    pub fn big_deletion(&self) -> u64 {
        SV_MIN.max((2.0 * self.bases_per_col()) as u64)
    }
}

/// Place `spans` (contig, lo, hi) into panels across `width` columns starting at `x0`.
pub fn panels(spans: &[(String, i64, i64)], x0: usize, width: usize) -> Vec<Panel> {
    let mut order: Vec<&str> = Vec::new();
    for (contig, _, _) in spans {
        if !order.contains(&contig.as_str()) {
            order.push(contig);
        }
    }
    let mut out: Vec<Panel> = Vec::new();
    for contig in order {
        let mut ranges: Vec<(i64, i64)> = spans
            .iter()
            .filter(|(c, _, _)| c == contig)
            .map(|(_, lo, hi)| (*lo, *hi))
            .collect();
        ranges.sort_unstable();
        let mut current = ranges[0];
        for &(lo, hi) in &ranges[1..] {
            if lo - current.1 < 1000.max(2 * (current.1 - current.0)) {
                current.1 = current.1.max(hi);
            } else {
                out.push(bare_panel(contig, current));
                current = (lo, hi);
            }
        }
        out.push(bare_panel(contig, current));
    }
    out.truncate(MAX_PANELS);
    for p in &mut out {
        let margin = 3.max((p.hi - p.lo) / 25);
        p.lo -= margin;
        p.hi += margin;
    }
    scale(&mut out, x0, width);
    out
}

fn bare_panel(contig: &str, (lo, hi): (i64, i64)) -> Panel {
    Panel {
        contig: contig.to_string(),
        lo,
        hi,
        x0: 0,
        x1: 0,
    }
}

// Column counts are small; float math only apportions them.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn scale(panels: &mut [Panel], x0: usize, width: usize) {
    let n = panels.len();
    let usable = width.saturating_sub(BREAK * (n - 1)).max(n);
    let min_cols = (usable / n).clamp(4, 14) as f64;
    let total: f64 = panels.iter().map(|p| (p.hi - p.lo + 1) as f64).sum();
    let mut per_col = total / usable as f64;
    let mut cols = vec![0.0; n];
    for _ in 0..4 {
        for (c, p) in cols.iter_mut().zip(panels.iter()) {
            *c = min_cols.max((p.hi - p.lo + 1) as f64 / per_col);
        }
        per_col *= cols.iter().sum::<f64>() / usable as f64;
    }
    let mut x = x0;
    for (p, c) in panels.iter_mut().zip(cols) {
        let want = c * per_col;
        let pad = ((want - (p.hi - p.lo + 1) as f64) / 2.0).max(0.0) as i64;
        p.lo -= pad;
        p.hi += pad;
        p.x0 = x;
        p.x1 = x + (c.round() as usize).max(1) - 1;
        x = p.x1 + 1 + BREAK;
    }
    if let Some(last) = panels.last_mut() {
        last.x1 = (x0 + width).saturating_sub(1).max(last.x0);
    }
}

/// A CIGAR segment placed on the reference. Clips occupy a stub before or after the alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Segment {
    pub op: Op,
    /// First and last reference positions drawn, inclusive.
    pub r0: i64,
    pub r1: i64,
    /// First query index the segment covers in SEQ.
    pub q0: usize,
    /// The operation's full length.
    pub len: u64,
}

/// Clips longer than a small share of the alignment are drawn as a fixed stub.
pub fn visible_clip(record: &Record, n: u64) -> u64 {
    n.min(20.max((record.end() - record.pos + 1) / 12))
}

fn signed(n: u64) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

/// The reference interval a record is drawn across, clip stubs included.
pub fn extent(record: &Record) -> (i64, i64) {
    let clip = |ops: &mut dyn Iterator<Item = &(u32, Op)>| -> u64 {
        ops.take_while(|(_, op)| op.is_clip())
            .map(|(n, _)| visible_clip(record, u64::from(*n)))
            .sum()
    };
    let lead = clip(&mut record.cigar.iter());
    let tail = clip(&mut record.cigar.iter().rev());
    (
        signed(record.pos) - signed(lead),
        signed(record.end()) + signed(tail),
    )
}

pub fn segments(record: &Record) -> Vec<Segment> {
    let (mut r, mut q) = (extent(record).0, 0usize);
    let mut out = Vec::with_capacity(record.cigar.len());
    let mut seen_aligned = false;
    for &(n, op) in &record.cigar {
        let len = u64::from(n);
        let n_us = usize::try_from(n).unwrap_or(usize::MAX);
        match op {
            Op::HardClip | Op::SoftClip => {
                let vis = signed(visible_clip(record, len));
                let skipped = if op == Op::SoftClip && !seen_aligned {
                    n_us - usize::try_from(vis).unwrap_or(0)
                } else {
                    0
                };
                out.push(Segment {
                    op,
                    r0: r,
                    r1: r + vis - 1,
                    q0: q + skipped,
                    len,
                });
                r += vis;
                if op == Op::SoftClip {
                    q += n_us;
                }
            }
            Op::Match | Op::SeqMatch | Op::SeqMismatch => {
                seen_aligned = true;
                out.push(Segment {
                    op: Op::Match,
                    r0: r,
                    r1: r + signed(len) - 1,
                    q0: q,
                    len,
                });
                r += signed(len);
                q += n_us;
            }
            Op::Insertion => {
                out.push(Segment {
                    op,
                    r0: r,
                    r1: r,
                    q0: q,
                    len,
                });
                q += n_us;
            }
            Op::Deletion | Op::Skip => {
                out.push(Segment {
                    op,
                    r0: r,
                    r1: r + signed(len) - 1,
                    q0: q,
                    len,
                });
                r += signed(len);
            }
            Op::Pad => {}
        }
    }
    out
}

/// A record with everything its drawing needs, computed once.
pub struct Placed<'a> {
    pub record: &'a Record,
    pub segments: Vec<Segment>,
    pub mismatches: Vec<(u64, u8)>,
    pub mods: Result<Vec<mods::Track>, mods::Dropped>,
}

impl<'a> Placed<'a> {
    pub fn new(record: &'a Record, keep_mods: Option<&[String]>) -> Self {
        Self {
            record,
            segments: segments(record),
            mismatches: record.mismatches(),
            mods: mods::tracks(record, keep_mods),
        }
    }

    pub fn contig(&self) -> &str {
        self.record.contig.as_deref().unwrap_or("*")
    }

    /// The panel holding this record's first aligned base.
    pub fn panel<'p>(&self, panels: &'p [Panel]) -> Option<&'p Panel> {
        panels
            .iter()
            .find(|p| p.contains(self.contig(), signed(self.record.pos)))
    }

    /// Too many small events to draw one by one: summarize them in a divergence strip.
    pub fn is_dense(&self, panel: &Panel) -> bool {
        let big = panel.big_deletion();
        let small = self
            .record
            .cigar
            .iter()
            .filter(|(n, op)| {
                let n = u64::from(*n);
                (*op == Op::Insertion && n < SV_MIN) || (*op == Op::Deletion && n < big)
            })
            .count()
            + self.mismatches.len();
        let cells = panel.col(signed(self.record.end())) - panel.col(signed(self.record.pos)) + 1;
        small * 4 > cells
    }

    /// The minimum quality per column, or the mean once a column holds more than eight bases.
    pub fn quals(&self, panel: &Panel) -> BTreeMap<usize, f64> {
        let quals = &self.record.qual;
        let mut per: BTreeMap<usize, Vec<u8>> = BTreeMap::new();
        for s in &self.segments {
            match s.op {
                Op::Match | Op::SoftClip => {
                    for (i, r) in (s.r0..=s.r1).enumerate() {
                        if let Some(&q) = quals.get(s.q0 + i) {
                            for c in panel.span(r, r) {
                                per.entry(c).or_default().push(q);
                            }
                        }
                    }
                }
                Op::Insertion => {
                    let end = (s.q0 + usize::try_from(s.len).unwrap_or(0)).min(quals.len());
                    if s.q0 < end {
                        per.entry(panel.col(s.r0))
                            .or_default()
                            .extend(&quals[s.q0..end]);
                    }
                }
                _ => {}
            }
        }
        per.into_iter().map(|(c, v)| (c, summarize(&v))).collect()
    }

    /// The share of each column's bases that differ from the reference: mismatches and small indels.
    // Base counts per column are small; the ratio is for display.
    #[allow(clippy::cast_precision_loss)]
    pub fn divergence(&self, panel: &Panel) -> BTreeMap<usize, f64> {
        let big = panel.big_deletion();
        let mut bases: BTreeMap<usize, u64> = BTreeMap::new();
        let mut diffs: BTreeMap<usize, u64> = BTreeMap::new();
        for s in &self.segments {
            let small_deletion = s.op == Op::Deletion && s.len < big;
            if s.op == Op::Match || small_deletion {
                for c in (s.r0..=s.r1).flat_map(|r| panel.span(r, r)) {
                    *bases.entry(c).or_default() += 1;
                    if small_deletion {
                        *diffs.entry(c).or_default() += 1;
                    }
                }
            } else if s.op == Op::Insertion && s.len < SV_MIN {
                *diffs.entry(panel.col(s.r0)).or_default() += s.len;
            }
        }
        for &(pos, _) in &self.mismatches {
            for c in panel.span(signed(pos), signed(pos)) {
                *diffs.entry(c).or_default() += 1;
            }
        }
        bases
            .into_iter()
            .map(|(c, n)| (c, diffs.get(&c).copied().unwrap_or(0) as f64 / n as f64))
            .collect()
    }

    /// The reference position of each aligned SEQ index.
    pub fn reference_positions(&self) -> BTreeMap<usize, i64> {
        let mut out = BTreeMap::new();
        for s in self.segments.iter().filter(|s| s.op == Op::Match) {
            for (i, r) in (s.r0..=s.r1).enumerate() {
                out.insert(s.q0 + i, r);
            }
        }
        out
    }

    /// Mean modification probability per column, per modification type.
    pub fn mod_columns(&self, panel: &Panel) -> Vec<(String, BTreeMap<usize, f64>)> {
        let Ok(tracks) = &self.mods else {
            return Vec::new();
        };
        let positions = self.reference_positions();
        tracks
            .iter()
            .map(|t| {
                let mut per: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
                for &(index, prob) in &t.calls {
                    if let Some(&r) = positions.get(&index) {
                        per.entry(panel.col(r)).or_default().push(prob);
                    }
                }
                (t.label.clone(), mean_map(per))
            })
            .collect()
    }
}

// Display only: means of small groups of probabilities.
#[allow(clippy::cast_precision_loss)]
pub fn mean_map(per: BTreeMap<usize, Vec<f64>>) -> BTreeMap<usize, f64> {
    per.into_iter()
        .map(|(c, v)| (c, v.iter().sum::<f64>() / v.len() as f64))
        .collect()
}

// Display only: a quality summary for one column.
#[allow(clippy::cast_precision_loss)]
pub fn summarize(values: &[u8]) -> f64 {
    if values.len() <= 8 {
        f64::from(values.iter().copied().min().unwrap_or(0))
    } else {
        values.iter().map(|&q| f64::from(q)).sum::<f64>() / values.len() as f64
    }
}

/// A round tick step so labels sit at least `min_cols` columns apart.
// Tick steps are positive and far below 2^52.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
pub fn tick_step(bases_per_col: f64, min_cols: usize) -> i64 {
    let raw = (bases_per_col * min_cols as f64).max(1.0);
    let magnitude = 10f64.powf(raw.log10().floor());
    for m in [1.0, 2.0, 5.0, 10.0] {
        if m * magnitude >= raw {
            return (m * magnitude) as i64;
        }
    }
    (10.0 * magnitude) as i64
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(line: &str) -> Record {
        Record::parse(line).unwrap()
    }

    #[test]
    fn far_alignments_get_their_own_panels_on_one_scale() {
        let spans = vec![
            ("chr7".to_string(), 1000, 1150),
            ("chr7".to_string(), 1200, 1350),
            ("chrX".to_string(), 500, 550),
        ];
        let ps = panels(&spans, 10, 80);
        assert_eq!(ps.len(), 2);
        assert_eq!(ps[0].contig, "chr7");
        assert_eq!(ps[1].x0, ps[0].x1 + 1 + BREAK);
        assert_eq!(ps[1].x1, 89);
        let ratio = ps[0].bases_per_col() / ps[1].bases_per_col();
        assert!((0.8..1.25).contains(&ratio), "{ratio}");
    }

    fn panel(bases: i64, cols: usize) -> Panel {
        Panel {
            contig: "chr1".to_string(),
            lo: 100,
            hi: 99 + bases,
            x0: 10,
            x1: 9 + cols,
        }
    }

    #[test]
    fn bases_wider_than_a_column_cover_every_column() {
        let p = panel(80, 92);
        let covered: Vec<usize> = (p.lo..=p.hi).flat_map(|r| p.span(r, r)).collect();
        assert_eq!(covered, (p.x0..=p.x1).collect::<Vec<_>>());
        assert_eq!(p.span(100, 149), 10..=66);
    }

    #[test]
    fn bases_narrower_than_a_column_keep_one_column_each() {
        let p = panel(200, 92);
        assert!((p.lo..=p.hi).all(|r| p.span(r, r) == (p.col(r)..=p.col(r))));
    }

    #[test]
    fn long_clips_become_stubs() {
        let r = rec("q\t0\tchr1\t1000\t60\t6000S1200M\t*\t0\t0\t*\t*");
        assert_eq!(visible_clip(&r, 6000), 100);
        assert_eq!(extent(&r), (900, 2199));
        let s = segments(&r);
        assert_eq!(
            (s[0].op, s[0].r0, s[0].r1, s[0].len),
            (Op::SoftClip, 900, 999, 6000)
        );
        assert_eq!(s[0].q0, 5900);
        assert_eq!((s[1].r0, s[1].q0), (1000, 6000));
    }

    #[test]
    fn insertions_sit_between_reference_bases() {
        let r = rec("q\t0\tchr1\t100\t60\t5M2I5M\t*\t0\t0\t*\t*");
        let s = segments(&r);
        assert_eq!(
            (s[1].op, s[1].r0, s[1].q0, s[1].len),
            (Op::Insertion, 105, 5, 2)
        );
        assert_eq!((s[2].r0, s[2].q0), (105, 7));
    }

    #[test]
    fn tick_steps_are_round() {
        assert_eq!(tick_step(3.3, 11), 50);
        assert_eq!(tick_step(324.0, 11), 5000);
    }
}
