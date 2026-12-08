//! One line per template: upper half blocks for R1, lower half blocks for R2.

use std::collections::{BTreeMap, BTreeSet};

use unicode_width::UnicodeWidthStr;

use crate::canvas::Canvas;
use crate::glyphs::{
    PINK, bold, contig_style, dim, faint, fg, human_bp, mapq_pie, mapq_style, orientation_color,
    thousands,
};
use crate::layout::{Panel, SPLICE_MIN, extent, panels, segments};
use crate::record::{Kind, Mate, Op, flags};
use crate::template::{Orientation, Template};
use crate::view::Options;
use ratatui_core::style::Color;

pub(crate) const NAME: usize = 21;
pub(crate) const GLYPH: usize = 34;

pub fn header(width: usize) -> Canvas {
    let mut cv = Canvas::new(width);
    let y = cv.row();
    for (x, text) in [
        (0, "template"),
        (NAME + 1, "orient"),
        (NAME + 8, "insert"),
        (NAME + 17, "▀▄█"),
        (NAME + 21, "R1·R2·both"),
        (NAME + 18 + GLYPH, "MAPQ"),
        (NAME + 25 + GLYPH, "where"),
    ] {
        cv.put(y, x, text, dim(faint()));
    }
    rule(&mut cv);
    cv
}

/// A faint dotted rule across the whole width, between the column names and the lines.
pub(crate) fn rule(cv: &mut Canvas) {
    let y = cv.row();
    let w = cv.width();
    cv.put(y, 0, &"┈".repeat(w), dim(faint()));
}

fn short_name(name: &str) -> String {
    let chars: Vec<char> = name.chars().collect();
    if chars.len() <= NAME {
        return name.to_string();
    }
    let head: String = chars[..7].iter().collect();
    let tail: String = chars[chars.len() - (NAME - 8)..].iter().collect();
    format!("{head}…{tail}")
}

pub fn line(t: &Template, opts: &Options) -> Canvas {
    let width = opts.width;
    let mut cv = Canvas::new(width);
    let y = cv.row();
    let orientation = t.orientation();
    let color = orientation_color(orientation);
    cv.put(y, 0, &short_name(&t.name), bold());
    let label = if orientation == Orientation::Unmapped {
        "none"
    } else {
        orientation.label()
    };
    cv.put(y, NAME + 1, label, bold().fg(color));
    let insert = t.insert_size().map_or("·".to_string(), |(n, _)| {
        if n < 100_000 {
            thousands(n)
        } else {
            human_bp(n)
        }
    });
    cv.put(
        y,
        (NAME + 14).saturating_sub(insert.chars().count()),
        &insert,
        faint(),
    );
    let gx = NAME + 16;
    let shown: Vec<_> = t
        .records
        .iter()
        .filter(|r| r.is_mapped() && r.kind() != Kind::Secondary)
        .collect();
    if shown.is_empty() {
        cv.put(y, gx, "░░░░░░░░  ░░░░░░░░", dim(faint()));
    } else {
        let mut spans: Vec<(String, i64, i64)> = shown
            .iter()
            .map(|r| {
                let (lo, hi) = extent(r);
                (r.contig.clone().unwrap_or_default(), lo, hi)
            })
            .collect();
        for ph in &t.phantoms {
            spans.push((
                ph.contig.clone(),
                i64::try_from(ph.pos).unwrap_or(0),
                i64::try_from(ph.end()).unwrap_or(0),
            ));
        }
        let ps = panels(&spans, gx, GLYPH);
        let mut solid: BTreeMap<usize, BTreeSet<Mate>> = BTreeMap::new();
        let mut faint_cells: BTreeMap<usize, BTreeSet<Mate>> = BTreeMap::new();
        let mut skipped: BTreeSet<usize> = BTreeSet::new();
        let find = |contig: &str, pos: i64| -> Option<&Panel> {
            ps.iter().find(|p| p.contains(contig, pos))
        };
        for r in &shown {
            let Some(p) = find(
                r.contig.as_deref().unwrap_or(""),
                i64::try_from(r.pos).unwrap_or(0),
            ) else {
                continue;
            };
            let target = if r.kind() == Kind::Supplementary {
                &mut faint_cells
            } else {
                &mut solid
            };
            for s in segments(r) {
                match s.op {
                    Op::Match | Op::Deletion => {
                        for c in p.span(s.r0, s.r1) {
                            target.entry(c).or_default().insert(r.mate());
                        }
                    }
                    Op::Skip => {
                        skipped.extend(p.span(s.r0, s.r1));
                        let glyph = if r.mate() == Mate::R2 { "▁" } else { "▔" };
                        let style = if opts.splice && s.len >= SPLICE_MIN {
                            bold().fg(PINK)
                        } else {
                            dim(fg(color))
                        };
                        for c in p.span(s.r0, s.r1) {
                            cv.put(y, c, glyph, style);
                        }
                    }
                    _ => {}
                }
            }
        }
        for ph in &t.phantoms {
            if let Some(p) = find(&ph.contig, i64::try_from(ph.pos).unwrap_or(0)) {
                let (lo, hi) = (
                    i64::try_from(ph.pos).unwrap_or(0),
                    i64::try_from(ph.end()).unwrap_or(0),
                );
                for c in p.span(lo, hi) {
                    faint_cells.entry(c).or_default().insert(ph.mate);
                }
            }
        }
        let columns: BTreeSet<usize> = solid.keys().chain(faint_cells.keys()).copied().collect();
        let mates: BTreeSet<Mate> = solid
            .values()
            .chain(faint_cells.values())
            .flatten()
            .copied()
            .collect();
        if mates.contains(&Mate::R1) && mates.contains(&Mate::R2) {
            let breaks: BTreeSet<usize> = ps[..ps.len() - 1]
                .iter()
                .flat_map(|p| p.x1 + 3..p.x1 + 5)
                .collect();
            if let (Some(&lo), Some(&hi)) = (columns.first(), columns.last()) {
                for c in lo..hi {
                    if !columns.contains(&c) && !skipped.contains(&c) && !breaks.contains(&c) {
                        cv.put(y, c, "─", dim(fg(color)));
                    }
                }
            }
        }
        for c in columns {
            let mates = solid
                .get(&c)
                .or_else(|| faint_cells.get(&c))
                .cloned()
                .unwrap_or_default();
            let glyph = if mates.len() > 1 {
                "█"
            } else if mates.contains(&Mate::R2) {
                "▄"
            } else {
                "▀"
            };
            let style = if solid.contains_key(&c) {
                fg(color)
            } else {
                dim(fg(color))
            };
            cv.put(y, c, glyph, style);
        }
        for p in &ps[..ps.len() - 1] {
            cv.put(y, p.x1 + 3, "╱╱", faint());
        }
    }
    // A pie per alignment in mate order; a mate known only from mate fields gets a
    // dimmed pie from MQ, or a dot without it.
    let mut pies: Vec<(Mate, Kind, Option<u8>, bool)> = shown
        .iter()
        .map(|r| {
            (
                r.mate(),
                r.kind(),
                Some(r.mapq),
                r.kind() == Kind::Supplementary,
            )
        })
        .chain(
            t.phantoms
                .iter()
                .map(|p| (p.mate, Kind::Primary, p.mapq, true)),
        )
        .collect();
    pies.sort_by_key(|(mate, kind, _, _)| (*mate, *kind));
    let mut x = NAME + 18 + GLYPH;
    for (_, _, mapq, faded) in pies {
        let (glyph, style) = mapq.map_or(("·", faint()), |q| (mapq_pie(q), mapq_style(q)));
        x = cv.put(y, x, glyph, if faded { dim(style) } else { style });
    }
    let problems = crate::checks::check(t, &opts.lengths);
    if !problems.is_empty() {
        let color = if problems
            .iter()
            .any(|p| p.severity == crate::checks::Severity::Error)
        {
            Color::Red
        } else {
            Color::Yellow
        };
        cv.put(y, NAME + 17 + GLYPH, "!", bold().fg(color));
    }
    if t.records.iter().any(|r| r.has(flags::DUPLICATE)) {
        cv.put(y, NAME + 21 + GLYPH, "DUP", bold().fg(Color::Yellow));
    }
    // Each place the template aligns, nearby alignments merged; mates known only
    // from mate fields are faint.
    let mut places: Vec<(String, u64, u64, bool)> = Vec::new();
    let aligned = shown
        .iter()
        .filter_map(|r| Some((r.contig.clone()?, r.pos, r.end(), false)));
    let inferred = t
        .phantoms
        .iter()
        .map(|p| (p.contig.clone(), p.pos, p.end(), true));
    for (contig, lo, hi, phantom) in aligned.chain(inferred) {
        match places
            .iter_mut()
            .find(|p| p.0 == contig && lo <= p.2 + 1_000 && p.1 <= hi + 1_000)
        {
            Some(p) => {
                p.1 = p.1.min(lo);
                p.2 = p.2.max(hi);
                p.3 &= phantom;
            }
            None => places.push((contig, lo, hi, phantom)),
        }
    }
    let x0 = NAME + 25 + GLYPH;
    let full: usize = places
        .iter()
        .map(|(contig, lo, _, _)| contig.width() + 1 + thousands(*lo).width() + 2)
        .sum();
    // Positions when every place fits, otherwise the contigs alone.
    let shown_places: Vec<(String, Option<u64>, bool)> = if x0 + full <= width + 2 {
        places
            .iter()
            .map(|(c, lo, _, ph)| (c.clone(), Some(*lo), *ph))
            .collect()
    } else {
        let mut contigs: Vec<(String, Option<u64>, bool)> = Vec::new();
        for (c, _, _, ph) in &places {
            match contigs.iter_mut().find(|(seen, _, _)| seen == c) {
                Some(seen) => seen.2 &= *ph,
                None => contigs.push((c.clone(), None, *ph)),
            }
        }
        contigs
    };
    let mut x = x0;
    let mut last = x0;
    for (i, (contig, lo, phantom)) in shown_places.iter().enumerate() {
        let position = lo
            .map(|lo| format!(":{}", thousands(lo)))
            .unwrap_or_default();
        let more = shown_places.len() - i - 1;
        let reserve = if more > 0 { 4 } else { 0 };
        if x + contig.width() + position.width() + reserve > width {
            cv.put(y, x, &format!("+{}", shown_places.len() - i), faint());
            break;
        }
        let style = |s| if *phantom { dim(s) } else { s };
        let after = cv.put(y, x, contig, style(contig_style(contig)));
        last = cv.put(y, after, &position, style(faint())) - 1;
        x = last + if lo.is_some() { 3 } else { 2 };
    }
    let records: Vec<&crate::record::Record> = t.records.iter().collect();
    if let Some(igv) = opts.igv_for(&records) {
        let loci = crate::igv::loci(t);
        if !loci.is_empty() {
            let url = igv.url_many(&loci);
            let name = short_name(&t.name);
            cv.link(y, 0, name.width().saturating_sub(1), url.clone());
            if last > x0 {
                cv.link(y, x0, last.min(cv.width() - 1), url);
            }
        }
    }
    cv
}
