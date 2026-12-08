//! Base by base: each read's bases at their reference positions, wrapped to the width.
//!
//! Matching bases are dim in the template's color, so mismatches, indels and
//! clips stand out. No reference is needed: where a read matches, its base is
//! the reference base.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::BuildHasher;

use ratatui_core::style::{Color, Style};

use crate::canvas::Canvas;
use crate::frame::{divider, rule};
use crate::glyphs::{
    PINK, PURPLE, base_style, bold, chip, dim, faint, fg, qual_stats, qual_style, spark, strand,
    thousands,
};
use crate::layout::SPLICE_MIN;
use crate::record::{Kind, Op, Record};
use crate::template::Template;
use crate::view::record_label;

/// Where the overview's axis starts.
const X0: usize = 11;
/// Where each record's strand arrow goes, in line with the records section.
pub const ARROW: usize = 9;
/// Where a wrapped read's continuation mark goes, a column clear of its strand arrow.
const MORE: usize = X0 + 1;
/// Where bases start, leaving room for the continuation mark.
const X1: usize = MORE + 2;
/// Alignments closer than this on one contig wrap together.
const JOIN: u64 = 300;
/// Reference bases shown either side of the alignments.
const PAD: u64 = 5;

/// What a read shows at one reference position.
#[derive(Clone, Copy)]
enum Cell {
    Base {
        base: u8,
        qual: Option<u8>,
        mismatch: bool,
        clipped: bool,
    },
    Deleted,
    Skipped {
        junction: bool,
    },
}

struct Lane<'a> {
    record: &'a Record,
    cells: BTreeMap<u64, Cell>,
    /// Inserted bases, keyed by the reference position they precede.
    insertions: BTreeMap<u64, Vec<u8>>,
}

fn lane(record: &Record, splice: bool) -> Lane<'_> {
    let mismatches: HashSet<u64> = record
        .mismatches()
        .into_iter()
        .map(|(pos, _)| pos)
        .collect();
    let mut cells = BTreeMap::new();
    let mut insertions = BTreeMap::new();
    let (mut r, mut q) = (record.pos, 0usize);
    let base_at = |q: usize| record.seq.get(q).copied();
    let qual_at = |q: usize| record.qual.get(q).copied();
    let leading_clip = record
        .cigar
        .iter()
        .take_while(|(_, op)| matches!(op, Op::HardClip | Op::SoftClip))
        .filter(|(_, op)| *op == Op::SoftClip)
        .map(|(n, _)| u64::from(*n))
        .sum::<u64>();
    let mut seen_aligned = false;
    for &(n, op) in &record.cigar {
        let n64 = u64::from(n);
        let n_us = usize::try_from(n).unwrap_or(0);
        match op {
            Op::SoftClip => {
                let start = if seen_aligned {
                    r
                } else {
                    r.saturating_sub(leading_clip)
                };
                for i in 0..n_us {
                    let pos = start + i as u64;
                    if let (Some(base), true) = (base_at(q + i), pos > 0) {
                        cells.insert(
                            pos,
                            Cell::Base {
                                base,
                                qual: qual_at(q + i),
                                mismatch: false,
                                clipped: true,
                            },
                        );
                    }
                }
                q += n_us;
            }
            Op::Match | Op::SeqMatch | Op::SeqMismatch => {
                seen_aligned = true;
                for i in 0..n_us {
                    let pos = r + i as u64;
                    let base = base_at(q + i).unwrap_or(b'=');
                    let mismatch = mismatches.contains(&pos) || op == Op::SeqMismatch;
                    cells.insert(
                        pos,
                        Cell::Base {
                            base,
                            qual: qual_at(q + i),
                            mismatch,
                            clipped: false,
                        },
                    );
                }
                r += n64;
                q += n_us;
            }
            Op::Insertion => {
                let bases: Vec<u8> = (q..q + n_us).filter_map(base_at).collect();
                insertions.insert(r, bases);
                q += n_us;
            }
            Op::Deletion => {
                for pos in r..r + n64 {
                    cells.insert(pos, Cell::Deleted);
                }
                r += n64;
            }
            Op::Skip => {
                let junction = splice && u64::from(n) >= SPLICE_MIN;
                for pos in r..r + n64 {
                    cells.insert(pos, Cell::Skipped { junction });
                }
                r += n64;
            }
            Op::HardClip | Op::Pad => {}
        }
    }
    Lane {
        record,
        cells,
        insertions,
    }
}

/// Stretches of one contig to draw, each `(contig, first, last)`, joining nearby alignments.
fn stretches(records: &[&Record]) -> Vec<(String, u64, u64)> {
    let mut spans: Vec<(String, u64, u64)> = records
        .iter()
        .filter_map(|r| Some((r.contig.clone()?, r.pos, r.end())))
        .collect();
    spans.sort();
    let mut out: Vec<(String, u64, u64)> = Vec::new();
    for (contig, lo, hi) in spans {
        match out.last_mut() {
            Some(last) if last.0 == contig && lo <= last.2 + JOIN => last.2 = last.2.max(hi),
            _ => out.push((contig, lo, hi)),
        }
    }
    for s in &mut out {
        s.1 = s.1.saturating_sub(PAD).max(1);
        s.2 += PAD;
    }
    out
}

/// An axis under labels: a tick at every tenth base, labeled where the labels fit,
/// the first in full and the rest as offsets from it.
fn ruler(
    cv: &mut Canvas,
    contig: &str,
    (lo, hi): (u64, u64),
    first: bool,
    len: Option<u64>,
    at: &[u64],
) {
    let (labels, axis) = (cv.row(), cv.row());
    if first {
        cv.put(labels, 2, contig, bold());
    }
    // The axis runs under the continuation marks too, so they sit inside the chart.
    let span = usize::try_from(hi - lo).unwrap_or(0) + 1;
    cv.put(axis, X0, &"─".repeat(X1 - X0 + span + 2), faint());
    let mut anchor: Option<u64> = None;
    let mut free = X1;
    for pos in (lo..=hi).filter(|p| p % 10 == 0) {
        let x = X1 + usize::try_from(pos - lo).unwrap_or(0);
        cv.put(axis, x, "┴", faint());
        let text = match anchor {
            None => thousands(pos),
            Some(a) => format!("+{}", pos - a),
        };
        let start = x.saturating_sub(text.len() / 2).max(X1);
        if start >= free && start + text.len() <= cv.width().saturating_sub(2) {
            let style = if anchor.is_none() {
                bold().fg(Color::DarkGray)
            } else {
                faint()
            };
            free = cv.put(labels, start, &text, style) + 2;
            anchor.get_or_insert(pos);
        }
    }
    let end = X1 + span - 1;
    if lo == 1 {
        cv.put(axis, X0, &" ".repeat(X1 - X0), Style::default());
        cv.put(axis, X1, "└", faint());
    }
    if len == Some(hi) {
        cv.put(axis, end + 1, &" ".repeat(2), Style::default());
        cv.put(axis, end, "┘", faint());
    }
    for pos in at.iter().filter(|p| (lo..=hi).contains(p)) {
        let x = X1 + usize::try_from(pos - lo).unwrap_or(0);
        cv.put(axis, x, "▼", bold().fg(Color::Yellow));
    }
}

/// The bases section of a template: every primary and supplementary alignment, base
/// by base, with each `at` position marked.
pub fn section<S: BuildHasher>(
    cv: &mut Canvas,
    t: &Template,
    color: Color,
    at: &[(String, u64)],
    lengths: &HashMap<String, u64, S>,
    splice: bool,
) {
    let records: Vec<&Record> = t
        .records
        .iter()
        .filter(|r| r.is_mapped() && r.kind() != Kind::Secondary)
        .collect();
    if records.is_empty() {
        return;
    }
    let lanes: Vec<Lane> = records.iter().map(|r| lane(r, splice)).collect();
    // The full width, less room for a continuation mark at each end.
    let cols = cv.width().saturating_sub(X1 + 4).max(10) as u64;
    divider(cv, "bases");
    for (contig, lo, hi) in stretches(&records) {
        let len = lengths.get(&contig).copied();
        let hi = len.map_or(hi, |n| hi.min(n.max(lo)));
        let mut start = lo;
        while start <= hi {
            let end = (start + cols - 1).min(hi);
            let marks: Vec<u64> = at
                .iter()
                .filter(|(c, _)| *c == contig)
                .map(|(_, pos)| *pos)
                .collect();
            ruler(cv, &contig, (start, end), start == lo, len, &marks);
            for l in lanes.iter().filter(|l| {
                l.record.contig.as_deref() == Some(contig.as_str())
                    && l.cells.range(start..=end).next().is_some()
            }) {
                draw(cv, l, start, end, color, &marks);
            }
            start = end + 1;
        }
    }
}

fn draw(cv: &mut Canvas, l: &Lane, start: u64, end: u64, color: Color, at: &[u64]) {
    let col = |pos: u64| X1 + usize::try_from(pos - start).unwrap_or(0);
    let inserted: Vec<(&u64, &Vec<u8>)> = l.insertions.range(start..=end).collect();
    if !inserted.is_empty() {
        let y = cv.row();
        let mut free = 0;
        for (pos, bases) in inserted {
            let x = col(*pos);
            let x = cv.put(y, x.max(free), "▾", bold().fg(PURPLE));
            let text = String::from_utf8_lossy(bases).into_owned();
            free = cv.put(y, x, &text, fg(PURPLE)) + 1;
        }
    }
    let y = cv.row();
    let secondary_style = |s| {
        if l.record.kind() == Kind::Supplementary {
            dim(s)
        } else {
            s
        }
    };
    cv.put(y, 2, &record_label(l.record), secondary_style(bold()));
    let (median, top) = qual_stats(&l.record.qual);
    let has_quals = !l.record.qual.is_empty();
    let q_row = has_quals.then(|| cv.row());
    for (&pos, cell) in l.cells.range(start..=end) {
        let x = col(pos);
        match *cell {
            Cell::Base {
                base,
                qual,
                mismatch,
                clipped,
            } => {
                let (text, style) = if clipped {
                    (
                        char::from(base.to_ascii_lowercase()).to_string(),
                        dim(faint()),
                    )
                } else if mismatch {
                    (char::from(base).to_string(), base_style(base))
                } else {
                    (char::from(base).to_string(), dim(fg(color)))
                };
                let style = if at.contains(&pos) {
                    chip(style.fg.unwrap_or(color))
                } else {
                    style
                };
                cv.put(y, x, &text, style);
                if let (Some(row), Some(q)) = (q_row, qual) {
                    let style = if clipped {
                        dim(faint())
                    } else {
                        qual_style(f64::from(q), median)
                    };
                    cv.put(row, x, spark(f64::from(q), top), style);
                }
            }
            Cell::Deleted => {
                cv.put(y, x, "─", bold().fg(Color::Red));
            }
            Cell::Skipped { junction: true } => {
                cv.put(y, x, "·", bold().fg(PINK));
            }
            Cell::Skipped { junction: false } => {
                cv.put(y, x, "┄", faint());
            }
        }
    }
    cv.put(y, ARROW, strand(l.record.is_reverse()), fg(color));
    // A read that runs on from the previous block or into the next is marked where it wraps.
    if l.cells.range(..start).next_back().is_some() {
        cv.put(y, MORE, "⋯", faint());
    }
    if l.cells.range(end + 1..).next().is_some() {
        cv.put(y, col(end) + 2, "⋯", faint());
    }
}

/// One record to list in an `at` section, with its label and color.
pub struct AtRow<'a> {
    pub record: &'a Record,
    pub label: String,
    pub color: Color,
    /// Whether a dotted rule separates this row from the rows above.
    pub rule: bool,
}

/// Each record's base at `at`, with its quality and whether it matches the reference.
pub fn at_rows(cv: &mut Canvas, t: &Template, at: &(String, u64), color: Color, splice: bool) {
    let rows: Vec<AtRow> = t
        .records
        .iter()
        .map(|r| AtRow {
            record: r,
            label: record_label(r),
            color,
            rule: false,
        })
        .collect();
    at_section(cv, &rows, at, splice);
}

/// Each row's base at `at`, with its quality and whether it matches the reference.
pub fn at_section(cv: &mut Canvas, rows: &[AtRow], at: &(String, u64), splice: bool) {
    let (contig, pos) = at;
    divider(cv, &format!("at {contig}:{}", thousands(*pos)));
    let y = cv.height() - 1;
    cv.put(
        y,
        3,
        &format!("at {contig}:{}", thousands(*pos)),
        bold().fg(Color::Yellow),
    );
    let mut any = false;
    let mut pending = false;
    for row in rows.iter().filter(|row| {
        row.record.is_mapped() && row.record.contig.as_deref() == Some(contig.as_str())
    }) {
        let (r, color) = (row.record, row.color);
        pending |= row.rule;
        let l = lane(r, splice);
        let Some(cell) = l.cells.get(pos).copied() else {
            continue;
        };
        if pending && any {
            rule(cv);
        }
        pending = false;
        any = true;
        let y = cv.row();
        cv.put(y, 2, &row.label, bold());
        cv.put(y, ARROW, strand(r.is_reverse()), fg(color));
        let x = match cell {
            Cell::Base {
                base,
                qual,
                mismatch,
                clipped,
            } => {
                let style = if mismatch {
                    chip(base_style(base).fg.unwrap_or(Color::Red))
                } else {
                    bold().fg(color)
                };
                let x = cv.put(y, X1, &format!(" {} ", char::from(base)), style);
                let x = match qual {
                    Some(q) => cv.put(
                        y,
                        x + 2,
                        &format!("Q{q}"),
                        qual_style(f64::from(q), f64::from(q.max(30))),
                    ),
                    None => x,
                };
                let (word, style) = if clipped {
                    ("soft-clipped", faint())
                } else if mismatch {
                    ("mismatch", fg(Color::Red))
                } else {
                    ("matches", faint())
                };
                cv.put(y, x + 2, word, style)
            }
            Cell::Deleted => cv.put(y, X1, " ─  deleted", bold().fg(Color::Red)),
            Cell::Skipped { junction: true } => cv.put(y, X1, " ·  spliced", bold().fg(PINK)),
            Cell::Skipped { junction: false } => cv.put(y, X1, " ┄  spliced", faint()),
        };
        if let Some(bases) = l.insertions.get(pos) {
            let text = String::from_utf8_lossy(bases).into_owned();
            cv.put(y, x + 2, &format!("▾{text} inserted before"), fg(PURPLE));
        }
    }
    if !any {
        let y = cv.row();
        cv.put(y, 2, "no alignment covers this position", faint());
    }
}
