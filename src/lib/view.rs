//! The template view: reads on a shared reference axis, then records and tags.

use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

use ratatui_core::style::{Color, Style};
use unicode_width::UnicodeWidthStr;

use crate::bases::ARROW;
use crate::canvas::Canvas;
use crate::checks::{self, Severity};
use crate::dictionary::{Dictionary, Group, Render};
use crate::frame::{divider, frame, spans};
use crate::glyphs::{
    PINK, PURPLE, base_style, bold, chip, compact, contig_chip, contig_style, dim, faint, fg,
    human_bp, mapq_pie, mapq_style, orientation_color, plain, qual_stats, qual_style, spark,
    thousands,
};
use crate::igv::{self, Igv};
use crate::layout::{BREAK, Panel, Placed, SPLICE_MIN, SV_MIN, panels, tick_step};
use crate::record::{Kind, Mate, Op, Record, flags};
use crate::snippet::Snippets;
use crate::template::{Orientation, Template};
use crate::values::{self, Spans};

pub(crate) const GUTTER: usize = 9;
pub(crate) const RIGHT: usize = 9;
/// Where a record row's locus starts, one column past its strand arrow.
const CONTIG: usize = ARROW + 3;

/// Which tags to show.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TagChoice {
    None,
    All,
    Only(Vec<String>),
}

#[derive(Clone)]
pub struct Options {
    pub width: usize,
    pub tags: TagChoice,
    pub programs: Vec<String>,
    pub mods: Option<Vec<String>>,
    pub mod_threshold: f64,
    /// Contig lengths from the header, for checking alignment ends.
    pub lengths: HashMap<String, u64>,
    /// Link loci to IGV desktop when set.
    pub igv: Option<Igv>,
    /// Where links write the records they open, when IGV cannot load the input.
    pub snippets: Option<Arc<Snippets>>,
    /// Draw each read base by base below the overview.
    pub bases: bool,
    /// A reference position to mark through the drawing and report per record.
    pub at: Vec<(String, u64)>,
    /// Draw skips of at least [`SPLICE_MIN`] as splice junctions.
    pub splice: bool,
}

impl Options {
    /// The links for `records`, loading a small BAM of them beside any input IGV can load.
    pub fn igv_for(&self, records: &[&Record]) -> Option<Cow<'_, Igv>> {
        let igv = self.igv.as_ref()?;
        Some(match self.snippets.as_ref().and_then(|s| s.bam(records)) {
            Some(path) => Cow::Owned(Igv {
                snippet: Some((
                    path.to_string_lossy().into_owned(),
                    igv::track_name(records),
                )),
                ..igv.clone()
            }),
            None => Cow::Borrowed(igv),
        })
    }

    pub fn dictionary(&self) -> &'static Dictionary {
        Dictionary::builtin()
    }

    /// The tags of `records` to show, in order, families included.
    /// The tags to list, by group, then alphabetically with each quality tag after its bases.
    pub fn shown_tags(&self, records: &[&Record]) -> Vec<String> {
        let mut present: Vec<(String, char)> = Vec::new();
        for r in records {
            for f in &r.fields {
                if !present.iter().any(|(t, _)| *t == f.tag) {
                    present.push((f.tag.clone(), f.kind));
                }
            }
        }
        let mut shown: Vec<(String, char)> = match &self.tags {
            TagChoice::None => Vec::new(),
            TagChoice::All => present,
            TagChoice::Only(wanted) => self
                .dictionary()
                .family(wanted, &self.programs)
                .into_iter()
                .filter_map(|t| present.iter().find(|(p, _)| *p == t).cloned())
                .collect(),
        };
        shown.sort_by_cached_key(|(tag, kind)| {
            let entry = self.dictionary().lookup(tag, *kind, &self.programs);
            // Qualities follow their bases, and ML probabilities follow their MM calls.
            let partner = entry
                .filter(|e| e.render.is_quality() || matches!(tag.as_str(), "ML" | "Ml"))
                .and_then(|e| e.pair.clone());
            let base = partner.clone().unwrap_or_else(|| tag.clone());
            (
                self.group(tag, *kind),
                base.to_ascii_lowercase(),
                base,
                partner.is_some(),
            )
        });
        shown.into_iter().map(|(tag, _)| tag).collect()
    }

    pub fn group(&self, tag: &str, kind: char) -> Group {
        self.dictionary()
            .lookup(tag, kind, &self.programs)
            .map_or(Group::Other, |e| e.group)
    }

    pub fn label(&self, tag: &str, kind: char) -> (String, Render) {
        self.dictionary()
            .lookup(tag, kind, &self.programs)
            .map_or((String::new(), Render::Other), |e| {
                (e.label.clone(), e.render)
            })
    }
}

pub(crate) fn signed(n: u64) -> i64 {
    i64::try_from(n).unwrap_or(i64::MAX)
}

pub fn record_label(r: &Record) -> String {
    let base = r.mate().label();
    match (r.kind(), r.mate()) {
        (Kind::Primary, _) => base.to_string(),
        (Kind::Supplementary, Mate::Single) => "sup".to_string(),
        (Kind::Secondary, Mate::Single) => "sec".to_string(),
        (Kind::Supplementary, _) => format!("{base} sup"),
        (Kind::Secondary, _) => format!("{base} sec"),
    }
}

/// Draw one template.
pub fn template(t: &Template, opts: &Options) -> Canvas {
    if t.is_unmapped() {
        return crate::card::card(t, opts);
    }
    let width = opts.width;
    let orientation = t.orientation();
    let color = orientation_color(orientation);
    let plot_x0 = 2 + GUTTER;
    let plot_w = width.saturating_sub(4 + GUTTER + RIGHT).max(10);

    let placed: Vec<Placed> = t
        .records
        .iter()
        .filter(|r| r.is_mapped())
        .map(|r| Placed::new(r, opts.mods.as_deref()))
        .collect();
    let mut spans_on_ref: Vec<(String, i64, i64)> = placed
        .iter()
        .map(|p| {
            let (lo, hi) = crate::layout::extent(p.record);
            (p.contig().to_string(), lo, hi)
        })
        .collect();
    for ph in &t.phantoms {
        spans_on_ref.push((ph.contig.clone(), signed(ph.pos), signed(ph.end())));
    }
    let panels = panels(&spans_on_ref, plot_x0, plot_w);

    let mut cv = Canvas::new(width);
    let top = cv.row();
    drawing(&mut cv, t, &placed, &panels, opts);
    if opts.bases {
        crate::bases::section(&mut cv, t, color, &opts.at, &opts.lengths, opts.splice);
    }
    for at in &opts.at {
        crate::bases::at_rows(&mut cv, t, at, color, opts.splice);
    }

    divider(&mut cv, "records");
    let rows: Vec<Row> = t
        .records
        .iter()
        .map(|r| Row {
            record: r,
            color,
            label: record_label(r),
            heading: None,
            rule: false,
        })
        .collect();
    record_rows(&mut cv, &rows, opts);

    let problems = checks::check(t, &opts.lengths);
    problem_rows(&mut cv, &problems);

    let shown: Vec<&Record> = t.records.iter().collect();
    let tags = opts.shown_tags(&shown);
    if !tags.is_empty() {
        divider(&mut cv, "tags");
        let labels: Vec<String> = shown.iter().map(|r| record_label(r)).collect();
        tag_matrix(&mut cv, &shown, &labels, &tags, opts, color);
    }
    let bottom = cv.row();
    frame(
        &mut cv,
        top,
        bottom,
        &vec![(t.name.clone(), bold())],
        &with_problems(summary(t, orientation), &problems),
    );
    let records: Vec<&Record> = t.records.iter().collect();
    if let Some(igv) = opts.igv_for(&records) {
        let loci = crate::igv::loci(t);
        if !loci.is_empty() {
            cv.link(top, 3, 2 + t.name.width(), igv.url_many(&loci));
        }
    }
    cv
}

/// The reference axis and a lane per read, with the read axis for long chimeras.
fn drawing(cv: &mut Canvas, t: &Template, placed: &[Placed], panels: &[Panel], opts: &Options) {
    let width = cv.width();
    let orientation = t.orientation();
    let color = orientation_color(orientation);
    let (label_row, axis_row) = (cv.row(), cv.row());
    axis(cv, panels, &opts.lengths, label_row, axis_row);
    cv.put(label_row, width - 2 - RIGHT + 1, "MAPQ", faint());
    let off_axis = placed.iter().filter(|p| p.panel(panels).is_none()).count();
    if off_axis > 0 {
        cv.put(
            axis_row,
            width - 2 - RIGHT + 1,
            &format!("+{off_axis} more"),
            fg(Color::Yellow),
        );
    }

    if orientation == Orientation::Fr {
        overlap(cv, t, panels, color);
    }

    lanes(cv, t, placed, panels, color, opts);

    at_marks(cv, &opts.at, panels, axis_row);

    let long_chimera = t
        .records
        .iter()
        .any(|r| r.kind() == Kind::Primary && r.field("SA").is_some() && r.query_len() >= 1000);
    if long_chimera {
        divider(cv, "read axis");
        cv.append(&read_axis_rows(t, width));
    }
}

/// A yellow mark on the axis at each `at` position, with a guide down through the lanes.
pub(crate) fn at_marks(cv: &mut Canvas, at: &[(String, u64)], panels: &[Panel], axis_row: usize) {
    let bottom = cv.height();
    for (contig, pos) in at {
        let Some(panel) = panels.iter().find(|p| p.contains(contig, signed(*pos))) else {
            continue;
        };
        let x = panel.col(signed(*pos));
        cv.put(axis_row, x, "▼", bold().fg(Color::Yellow));
        for y in axis_row + 1..bottom {
            if cv.symbol(y, x) == " " {
                cv.put(y, x, "┊", dim(fg(Color::Yellow)));
            }
        }
    }
}

/// A problems section listing each one, red for errors and yellow for warnings.
pub fn problem_rows(cv: &mut Canvas, problems: &[checks::Problem]) {
    if problems.is_empty() {
        return;
    }
    divider(cv, "problems");
    for p in problems {
        let y = cv.row();
        let color = match p.severity {
            Severity::Error => Color::Red,
            Severity::Warning => Color::Yellow,
        };
        cv.put(y, 2, "!", bold().fg(color));
        cv.put(y, 4, &p.record, bold());
        cv.put(y, 11, &p.message, fg(color));
    }
}

/// The summary led by a count of problems, red when any is an error.
pub fn with_problems(summary: Spans, problems: &[checks::Problem]) -> Spans {
    if problems.is_empty() {
        return summary;
    }
    let color = if problems.iter().any(|p| p.severity == Severity::Error) {
        Color::Red
    } else {
        Color::Yellow
    };
    let mut out = vec![
        (format!("! {}", problems.len()), bold().fg(color)),
        ("  ".into(), plain()),
    ];
    out.extend(summary);
    out
}

pub fn summary(t: &Template, orientation: Orientation) -> Spans {
    let color = orientation_color(orientation);
    let mut out: Spans = Vec::new();
    for (bit, word, chip) in [
        (flags::DUPLICATE, " DUP ", Color::Yellow),
        (flags::QC_FAIL, " QCFAIL ", Color::Red),
    ] {
        if t.records.iter().any(|r| r.has(bit)) {
            out.push((word.into(), bold().fg(chip)));
        }
    }
    match orientation {
        Orientation::Single
        | Orientation::Orphan
        | Orientation::Unknown
        | Orientation::Unmapped => {
            out.push((orientation.label().into(), bold().fg(color)));
        }
        _ => out.push((format!(" {} ", orientation.label()), chip(color))),
    }
    let primaries: Vec<&Record> = t
        .records
        .iter()
        .filter(|r| r.kind() == Kind::Primary && r.has(flags::PAIRED))
        .collect();
    if !primaries.is_empty() && primaries.iter().all(|r| r.has(flags::PROPER_PAIR)) {
        out.push((" ✓".into(), bold().fg(Color::Green)));
    }
    if let Some((size, from_tlen)) = t.insert_size() {
        out.push((format!("  {} bp", thousands(size)), plain()));
        if from_tlen {
            out.push((" (TLEN)".into(), faint()));
        }
    }
    let count = |kind: Kind| t.records.iter().filter(|r| r.kind() == kind).count();
    let mut extra = Vec::new();
    for (kind, word) in [(Kind::Supplementary, "sup"), (Kind::Secondary, "sec")] {
        let n = count(kind);
        if n > 0 {
            extra.push(format!("{n} {word}"));
        }
    }
    let mut text = format!("  {} rec", t.records.len());
    if !extra.is_empty() {
        text = format!("{text} ({})", extra.join(", "));
    }
    out.push((text, faint()));
    out
}

/// Corners mark a contig's first base and, when its length is known, its last.
fn contig_ends(
    cv: &mut Canvas,
    row: usize,
    x0: usize,
    x1: usize,
    first: Option<usize>,
    last: Option<usize>,
) {
    if let Some(c) = first {
        cv.put(row, x0, &" ".repeat(c - x0), Style::default());
        cv.put(row, c, "└", faint());
    }
    if let Some(c) = last {
        cv.put(row, c + 1, &" ".repeat(x1 - c), Style::default());
        cv.put(row, c, "┘", faint());
    }
}

pub(crate) fn axis(
    cv: &mut Canvas,
    panels: &[Panel],
    lengths: &HashMap<String, u64>,
    label_row: usize,
    axis_row: usize,
) {
    let gray = faint();
    for (i, p) in panels.iter().enumerate() {
        let (chip, chip_style) = contig_chip(&p.contig);
        let mut x = cv.put(label_row, p.x0, &chip, chip_style) + 1;
        cv.put(axis_row, p.x0, &"─".repeat(p.x1 - p.x0 + 1), gray);
        let step = tick_step(p.bases_per_col(), 11);
        let first = (p.lo.div_euclid(step) + 1) * step;
        let mut anchor: Option<i64> = None;
        let mut tick = first;
        while tick <= p.hi {
            let c = p.col(tick);
            if c >= p.x1 {
                break;
            }
            cv.put(axis_row, c, "┴", gray);
            let text = match anchor {
                None => thousands(u64::try_from(tick).unwrap_or(0)),
                Some(a) => format!("+{}", thousands(u64::try_from(tick - a).unwrap_or(0))),
            };
            let centered = c.saturating_sub(text.width() / 2);
            let candidates: &[usize] = if anchor.is_none() {
                &[centered, c]
            } else {
                &[centered]
            };
            for &start in candidates {
                if start >= x && start + text.width() <= p.x1 + 1 {
                    let style = if anchor.is_none() {
                        bold().fg(Color::DarkGray)
                    } else {
                        gray
                    };
                    x = cv.put(label_row, start, &text, style) + 2;
                    anchor.get_or_insert(tick);
                    break;
                }
            }
            tick += step;
        }
        let len = lengths.get(&p.contig).and_then(|&n| i64::try_from(n).ok());
        contig_ends(
            cv,
            axis_row,
            p.x0,
            p.x1,
            (p.lo <= 1).then(|| p.col(1)),
            len.filter(|&n| p.hi >= n).map(|n| p.col(n)),
        );
        if let Some(next) = panels.get(i + 1) {
            let bx = p.x1 + 2;
            cv.put(axis_row, bx, "╱╱", gray);
            if next.contig == p.contig {
                let gap = human_bp(u64::try_from(next.lo - p.hi).unwrap_or(0));
                if gap.width() < BREAK {
                    cv.put(label_row, bx.saturating_sub(1), &gap, dim(gray));
                }
            }
        }
    }
}

fn overlap(cv: &mut Canvas, t: &Template, panels: &[Panel], color: Color) {
    let (Some(a), Some(b)) = (t.primary(Mate::R1), t.primary(Mate::R2)) else {
        return;
    };
    if !(a.is_mapped() && b.is_mapped()) || a.contig != b.contig {
        return;
    }
    let (lo, hi) = (a.pos.max(b.pos), a.end().min(b.end()));
    if hi <= lo {
        return;
    }
    let Some(p) = panels
        .iter()
        .find(|p| p.contains(a.contig.as_deref().unwrap_or("*"), signed(lo)))
    else {
        return;
    };
    let y = cv.row();
    let (c0, c1) = p.span(signed(lo), signed(hi)).into_inner();
    let bracket = format!("╭{}╮", "─".repeat(c1.saturating_sub(c0 + 1)));
    cv.put(y, c0, &bracket, fg(color));
    let x = cv.put(
        y,
        c1 + 2,
        &format!("{} bp", thousands(hi - lo + 1)),
        bold().fg(color),
    );
    cv.put(y, x + 1, "overlap", faint());
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum LaneKey {
    Read(Mate),
    Secondary(usize),
}

fn lanes(
    cv: &mut Canvas,
    t: &Template,
    placed: &[Placed],
    panels: &[Panel],
    color: Color,
    opts: &Options,
) {
    let width = cv.width();
    let mut lanes: BTreeMap<LaneKey, Vec<&Placed>> = BTreeMap::new();
    for (i, p) in placed.iter().enumerate() {
        let key = if p.record.kind() == Kind::Secondary {
            LaneKey::Secondary(i)
        } else {
            LaneKey::Read(p.record.mate())
        };
        lanes.entry(key).or_default().push(p);
    }
    for ph in &t.phantoms {
        lanes.entry(LaneKey::Read(ph.mate)).or_default();
    }
    for r in t.records.iter().filter(|r| !r.is_mapped()) {
        lanes.entry(LaneKey::Read(r.mate())).or_default();
    }
    // One read too divergent to letter gives every read a diff strip, so they compare.
    let any_dense = placed
        .iter()
        .any(|p| p.panel(panels).is_some_and(|panel| p.is_dense(panel)));
    for (key, members) in &lanes {
        if !matches!(key, LaneKey::Secondary(_)) {
            junctions(cv, members, panels, color);
        }
        let y = cv.row();
        let secondary = matches!(key, LaneKey::Secondary(_));
        let mate = match key {
            LaneKey::Read(m) => *m,
            LaneKey::Secondary(_) => members[0].record.mate(),
        };
        cv.put(
            y,
            2,
            mate.label(),
            if secondary { dim(bold()) } else { bold() },
        );
        if secondary {
            cv.put(y, 5, "sec", faint());
        }
        let in_panel: Vec<(&Placed, &Panel)> = members
            .iter()
            .filter_map(|p| p.panel(panels).map(|panel| (*p, panel)))
            .collect();
        let has_quals = in_panel.iter().any(|(p, _)| !p.record.qual.is_empty());
        let dense = any_dense && !in_panel.is_empty();
        let mut mod_labels: Vec<String> = Vec::new();
        for (p, _) in &in_panel {
            if let Ok(tracks) = &p.mods {
                for track in tracks {
                    if !mod_labels.contains(&track.label) {
                        mod_labels.push(track.label.clone());
                    }
                }
            }
        }
        let qual_row = has_quals.then(|| cv.row());
        let diff_row = dense.then(|| cv.row());
        let mod_rows: Vec<(String, usize)> = mod_labels
            .iter()
            .map(|label| (label.clone(), cv.row()))
            .collect();
        if dense || !mod_rows.is_empty() {
            if let Some(row) = qual_row {
                cv.put(row, 4, "qual", dim(faint()));
            }
            if let Some(row) = diff_row {
                cv.put(row, 4, "diff", dim(faint()));
            }
            for (label, row) in &mod_rows {
                cv.put(*row, 4, label, dim(faint()));
            }
        }
        for (p, panel) in &in_panel {
            let lane_color = if p.record.kind() == Kind::Secondary {
                Color::DarkGray
            } else {
                color
            };
            for (c, (_, symbol, style)) in glyphs(p, panel, lane_color, opts.splice) {
                cv.put(y, c, &symbol, style);
            }
            if let Some(row) = qual_row {
                let (median, top) = qual_stats(&p.record.qual);
                for (c, q) in p.quals(panel) {
                    cv.put(row, c, spark(q, top), qual_style(q, median));
                }
            }
            if let Some(row) = diff_row {
                for (c, rate) in p.divergence(panel) {
                    let style = if rate >= 0.12 {
                        fg(Color::Red)
                    } else if rate >= 0.05 {
                        fg(Color::Yellow)
                    } else {
                        dim(faint())
                    };
                    cv.put(row, c, spark(rate, 0.20), style);
                }
            }
            for (label, columns) in p.mod_columns(panel) {
                if let Some((_, row)) = mod_rows.iter().find(|(l, _)| *l == label) {
                    for (c, prob) in columns {
                        let style = fg(if prob >= opts.mod_threshold {
                            Color::Red
                        } else {
                            Color::Blue
                        });
                        cv.put(*row, c, spark(prob, 1.0), style);
                    }
                }
            }
        }
        if let LaneKey::Read(m) = key {
            for ph in t.phantoms.iter().filter(|ph| ph.mate == *m) {
                if let Some(panel) = panels
                    .iter()
                    .find(|p| p.contains(&ph.contig, signed(ph.pos)))
                {
                    let (c0, c1) = panel.span(signed(ph.pos), signed(ph.end())).into_inner();
                    let ghost = dim(fg(color));
                    cv.put(y, c0, &"┄".repeat(c1 - c0 + 1), ghost);
                    let (tip, arrow) = if ph.reverse { (c0, "◁") } else { (c1, "▷") };
                    cv.put(y, tip, arrow, ghost);
                    cv.put(y, 5, "mate", dim(faint()));
                }
            }
            let unmapped = t.records.iter().any(|r| !r.is_mapped() && r.mate() == *m);
            if unmapped && members.is_empty() {
                cv.put(y, 2 + GUTTER, "unmapped", dim(faint()));
            }
        }
        let mut x = width - 2 - RIGHT + 1;
        for (p, _) in &in_panel {
            x = cv.put(y, x, mapq_pie(p.record.mapq), mapq_style(p.record.mapq));
        }
        if in_panel.is_empty()
            && let LaneKey::Read(m) = key
            && let Some(q) = t
                .phantoms
                .iter()
                .find(|ph| ph.mate == *m)
                .and_then(|ph| ph.mapq)
        {
            let x = cv.put(y, x, mapq_pie(q), dim(mapq_style(q)));
            cv.put(y, x + 1, &q.to_string(), dim(faint()));
        }
        if (1..=2).contains(&in_panel.len()) {
            let values: Vec<String> = in_panel
                .iter()
                .map(|(p, _)| p.record.mapq.to_string())
                .collect();
            cv.put(y, x + 1, &values.join("·"), faint());
        }
    }
}

/// A bracket over a split read, from where one part leaves the read to where the next begins.
fn junctions(cv: &mut Canvas, members: &[&Placed], panels: &[Panel], color: Color) {
    let mut parts: Vec<&&Placed> = members
        .iter()
        .filter(|p| p.record.kind() != Kind::Secondary && p.panel(panels).is_some())
        .collect();
    if parts.len() < 2 {
        return;
    }
    parts.sort_by_key(|p| p.record.query_span().0);
    let y = cv.row();
    for pair in parts.windows(2) {
        let (a, b) = (pair[0].record, pair[1].record);
        let (Some(pa), Some(pb)) = (pair[0].panel(panels), pair[1].panel(panels)) else {
            continue;
        };
        let leave = if a.is_reverse() { a.pos } else { a.end() };
        let enter = if b.is_reverse() { b.end() } else { b.pos };
        let (ca, cb) = (pa.col(signed(leave)), pb.col(signed(enter)));
        let (c0, c1) = (ca.min(cb), ca.max(cb));
        if c1 <= c0 + 1 {
            continue;
        }
        cv.put(
            y,
            c0,
            &format!("╭{}╮", "─".repeat(c1 - c0 - 1)),
            dim(fg(color)),
        );
        let a_contig = a.contig.as_deref().unwrap_or("*");
        let b_contig = b.contig.as_deref().unwrap_or("*");
        let label: Spans = if a_contig == b_contig {
            vec![(format!(" {} ", human_bp(enter.abs_diff(leave))), fg(color))]
        } else {
            vec![
                (format!(" {a_contig}"), contig_style(a_contig)),
                (" → ".into(), faint()),
                (format!("{b_contig} "), contig_style(b_contig)),
            ]
        };
        let label_width: usize = label.iter().map(|(t, _)| t.width()).sum();
        let room = c1 - c0 - 1;
        if label_width <= room {
            spans(cv, y, c0 + 1 + (room - label_width) / 2, &label);
        }
    }
}

pub(crate) type Cells = BTreeMap<usize, (u8, String, Style)>;

/// The symbol in each column of one alignment's lane, with drawing priorities.
pub(crate) fn glyphs(p: &Placed, panel: &Panel, color: Color, splice: bool) -> Cells {
    let record = p.record;
    let secondary = record.kind() == Kind::Secondary;
    let base = if record.kind() == Kind::Primary {
        bold().fg(color)
    } else if secondary {
        dim(fg(color))
    } else {
        fg(color)
    };
    let (coarse, dense, big) = (panel.is_coarse(), p.is_dense(panel), panel.big_deletion());
    let mut cells: Cells = BTreeMap::new();
    let set = |cells: &mut Cells, c: usize, prio: u8, symbol: &str, style: Style| {
        if c < panel.x0 || c > panel.x1 {
            return;
        }
        if cells.get(&c).is_none_or(|(p, _, _)| *p < prio) {
            cells.insert(c, (prio, symbol.to_string(), style));
        }
    };
    let label = |cells: &mut Cells, c0: usize, c1: usize, text: &str, style: Style| -> bool {
        let room = c1 + 1 - c0;
        if room < text.width() + 2 {
            return false;
        }
        let start = c0 + (room - text.width()) / 2;
        for (i, ch) in text.chars().enumerate() {
            cells.insert(start + i, (3, ch.to_string(), style));
        }
        true
    };
    for s in &p.segments {
        let (c0, c1) = panel.span(s.r0, s.r1).into_inner();
        let small = dense && s.len < big;
        let junction = splice && s.len >= SPLICE_MIN;
        for c in c0..=c1 {
            match s.op {
                Op::SoftClip => set(&mut cells, c, 0, "╌", dim(fg(color))),
                Op::HardClip => set(&mut cells, c, 0, "┈", dim(faint())),
                Op::Match => set(&mut cells, c, 1, "━", base),
                Op::Deletion if small => set(&mut cells, c, 1, "━", base),
                Op::Deletion => set(&mut cells, c, 2, "─", fg(color)),
                Op::Skip if junction => set(&mut cells, c, 5, "·", bold().fg(PINK)),
                Op::Skip => set(&mut cells, c, 2, "┄", dim(fg(color))),
                _ => {}
            }
        }
        match s.op {
            Op::SoftClip if s.len > s.r1.saturating_sub(s.r0).unsigned_abs() + 1 => {
                label(&mut cells, c0, c1, &compact(s.len), faint());
            }
            Op::HardClip => {
                let text = compact(s.len);
                if !label(&mut cells, c0, c1, &text, dim(faint())) {
                    // Outside the stub when the panel has room, else over it while some stub shows.
                    let start = if s.r0 < signed(record.pos) {
                        c0.saturating_sub(text.width()).max(panel.x0)
                    } else {
                        (c1 + 1).min((panel.x1 + 1).saturating_sub(text.width()))
                    };
                    let end = start + text.width();
                    let stub = (c0..=c1.min(panel.x1)).filter(|c| !(start..end).contains(c));
                    if stub.count() == 0 {
                        continue;
                    }
                    for (i, ch) in text.chars().enumerate() {
                        let c = start + i;
                        if (panel.x0..=panel.x1).contains(&c)
                            && cells.get(&c).is_none_or(|(prio, _, _)| *prio == 0)
                        {
                            cells.insert(c, (0, ch.to_string(), dim(faint())));
                        }
                    }
                }
            }
            Op::Skip if junction => {
                label(&mut cells, c0, c1, &compact(s.len), bold().fg(PINK));
            }
            Op::Deletion if !small && coarse => {
                label(&mut cells, c0, c1, &compact(s.len), bold().fg(Color::Red));
            }
            Op::Insertion if !dense || s.len >= SV_MIN => {
                let c = panel.col(s.r0);
                let caret = bold().fg(PURPLE);
                set(&mut cells, c, 4, "▾", caret);
                if coarse && s.len >= SV_MIN {
                    for (i, ch) in compact(s.len).chars().enumerate() {
                        set(&mut cells, c + 1 + i, 4, &ch.to_string(), caret);
                    }
                }
            }
            _ => {}
        }
    }
    if !dense {
        for &(pos, b) in &p.mismatches {
            set(
                &mut cells,
                panel.col(signed(pos)),
                4,
                &char::from(b).to_string(),
                base_style(b),
            );
        }
    }
    let aligned = p
        .segments
        .iter()
        .filter(|s| matches!(s.op, Op::Match | Op::Deletion))
        .flat_map(|s| <[usize; 2]>::from(panel.span(s.r0, s.r1).into_inner()))
        .filter(|c| (panel.x0..=panel.x1).contains(c));
    let tip = if record.is_reverse() {
        aligned.min()
    } else {
        aligned.max()
    };
    if let Some(tip) = tip {
        let arrow = if record.is_reverse() { "◀" } else { "▶" };
        // A mismatch under the tip keeps its color, so it is not lost to the arrowhead.
        let mismatch = (!dense)
            .then(|| {
                p.mismatches
                    .iter()
                    .find(|(pos, _)| panel.col(signed(*pos)) == tip)
            })
            .flatten();
        let style = match mismatch {
            Some(&(_, b)) => chip(base_style(b).fg.unwrap_or(Color::Red)),
            None if secondary => dim(bold().fg(color)),
            None => bold().fg(color),
        };
        cells.insert(tip, (5, arrow.to_string(), style));
    }
    cells
}

/// The FLAG value, then the words the drawing does not already convey.
///
/// Mate, strand and record kind are left out: the label and arrow carry them.
fn flag_spans(r: &Record) -> Spans {
    const IMPLIED: u16 = flags::PAIRED
        | flags::FIRST
        | flags::LAST
        | flags::REVERSE
        | flags::SECONDARY
        | flags::SUPPLEMENTARY;
    let mut out: Spans = vec![(format!("{:<5}", r.flag), dim(faint()))];
    let mut words = 0;
    for (bit, word) in flags::WORDS {
        if !r.has(bit) || bit & IMPLIED != 0 {
            continue;
        }
        if words > 0 {
            out.push(("·".into(), dim(faint())));
        }
        words += 1;
        let word = if bit == flags::MATE_REVERSE {
            "mate rev"
        } else {
            word
        };
        let word = if bit == flags::PROPER_PAIR {
            "✓ proper"
        } else {
            word
        };
        let loud = match bit {
            flags::PROPER_PAIR => Some(Color::Green),
            flags::DUPLICATE | flags::MATE_UNMAPPED => Some(Color::Yellow),
            flags::QC_FAIL => Some(Color::Red),
            flags::SUPPLEMENTARY => Some(Color::Cyan),
            flags::SECONDARY | flags::UNMAPPED => Some(Color::DarkGray),
            _ => None,
        };
        out.push((word.into(), loud.map_or(faint(), |c| bold().fg(c))));
    }
    out
}

pub fn cigar_spans(r: &Record) -> Spans {
    let style = |op: Op| match op {
        Op::SeqMismatch => fg(Color::Red),
        Op::SoftClip | Op::Skip => faint(),
        Op::HardClip => dim(faint()),
        Op::Insertion => bold().fg(PURPLE),
        Op::Deletion => bold().fg(Color::Red),
        _ => plain(),
    };
    if r.cigar.is_empty() {
        return vec![("*".into(), faint())];
    }
    let text_len: usize = r.cigar.iter().map(|(n, _)| n.to_string().len() + 1).sum();
    if text_len <= 20 {
        return r
            .cigar
            .iter()
            .map(|(n, op)| (format!("{n}{}", op.symbol()), style(*op)))
            .collect();
    }
    let mut totals: Vec<(Op, u64)> = Vec::new();
    for &(n, op) in &r.cigar {
        let op = if matches!(op, Op::SeqMatch | Op::SeqMismatch) {
            Op::Match
        } else {
            op
        };
        match totals.iter_mut().find(|(o, _)| *o == op) {
            Some((_, total)) => *total += u64::from(n),
            None => totals.push((op, u64::from(n))),
        }
    }
    let order = [
        Op::Match,
        Op::Insertion,
        Op::Deletion,
        Op::Skip,
        Op::SoftClip,
        Op::HardClip,
    ];
    let mut out: Spans = order
        .iter()
        .filter_map(|op| totals.iter().find(|(o, _)| o == op))
        .map(|(op, n)| (format!("{}{} ", compact(*n), op.symbol()), style(*op)))
        .collect();
    out.push((
        format!("({} ops)", thousands(r.cigar.len() as u64)),
        dim(faint()),
    ));
    out
}

/// How much of NM and AS a record row shows: the score bar and the divergence rate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Detail {
    bar: bool,
    rate: bool,
}

/// Where a template's record rows put NM and the flags, chosen so they sit just after the
/// longest CIGAR and scores, and no nearer than [`NM_X`] and [`FLAGS_X`] so templates line up too.
#[derive(Clone, Copy, Debug, Default)]
struct Columns {
    nm: usize,
    flags: usize,
}

/// The least column for NM, leaving room for a CIGAR of up to six characters, such as 30M20S.
const NM_X: usize = 47;
/// The least column for the flags, after NM and its rate.
const FLAGS_X: usize = NM_X + 13;

/// What drawing a record row found: where its CIGAR and its scores ended, where its flags
/// began, and whether they wrapped.
struct Fit {
    cigar_end: usize,
    scores_end: usize,
    flags: usize,
    wrapped: bool,
}

/// From richest to plainest; a template uses the richest that keeps every row on one line.
const DETAILS: [Detail; 3] = [
    Detail {
        bar: true,
        rate: true,
    },
    Detail {
        bar: false,
        rate: true,
    },
    Detail {
        bar: false,
        rate: false,
    },
];

/// One record row to draw, with an optional heading row above it.
pub(crate) struct Row<'a> {
    pub record: &'a Record,
    pub color: Color,
    pub label: String,
    pub heading: Option<Spans>,
    /// Whether a dotted rule separates this row from the rows above.
    pub rule: bool,
}

/// Link every position still unlinked in a drawing, such as junctions, tag values and the
/// read axis, to IGV, loading `records` when IGV cannot load the input.
pub fn link_positions(cv: &mut Canvas, records: &[&Record], opts: &Options) {
    let Some(igv) = opts.igv_for(records) else {
        return;
    };
    let known = |c: &str| opts.lengths.is_empty() || opts.lengths.contains_key(c);
    for (y, x0, x1, contig, pos) in cv.positions(known) {
        cv.link(
            y,
            x0,
            x1,
            igv.url(&contig, pos.saturating_sub(20).max(1), pos + 20),
        );
    }
}

/// Record rows that share NM and AS columns and one level of detail.
pub(crate) fn record_rows(cv: &mut Canvas, rows: &[Row], opts: &Options) {
    let width = cv.width();
    let trial = |row: &Row, detail: Detail, columns: Columns| {
        record_row(&mut Canvas::new(width), row, width, None, detail, columns)
    };
    let nm = rows
        .iter()
        .map(|row| trial(row, DETAILS[0], Columns::default()).cigar_end + 3)
        .max()
        .unwrap_or(0)
        .max(NM_X);
    let columns = |detail: Detail| {
        let flags = rows
            .iter()
            .map(|row| trial(row, detail, Columns { nm, flags: 0 }).flags)
            .max();
        Columns {
            nm,
            flags: flags.unwrap_or(0).max(FLAGS_X),
        }
    };
    // Novoalign's AS is a penalty, lower being better, so a meter would mislead.
    let penalty = opts.programs.iter().any(|p| p == "novoalign");
    let allowed: Vec<Detail> = DETAILS
        .into_iter()
        .filter(|d| !(penalty && d.bar))
        .collect();
    // When flags wrap whatever the detail, keep the richest scores that still fit the row.
    let detail = allowed
        .iter()
        .copied()
        .find(|&d| rows.iter().all(|row| !trial(row, d, columns(d)).wrapped))
        .or_else(|| {
            allowed.iter().copied().find(|&d| {
                rows.iter()
                    .all(|row| trial(row, d, columns(d)).scores_end <= width.saturating_sub(2))
            })
        })
        .unwrap_or(DETAILS[DETAILS.len() - 1]);
    let columns = columns(detail);
    let records: Vec<&Record> = rows.iter().map(|row| row.record).collect();
    let igv = opts.igv_for(&records);
    for row in rows {
        if row.rule {
            crate::frame::rule(cv);
        }
        if let Some(heading) = &row.heading {
            let y = cv.row();
            spans(cv, y, 2, heading);
        }
        record_row(cv, row, width, igv.as_deref(), detail, columns);
    }
}

/// Draw one record's row.
fn record_row(
    cv: &mut Canvas,
    row: &Row,
    width: usize,
    igv: Option<&Igv>,
    detail: Detail,
    columns: Columns,
) -> Fit {
    let (r, color) = (row.record, row.color);
    let y = cv.row();
    let secondary = r.kind() == Kind::Secondary;
    cv.put(
        y,
        2,
        &row.label,
        if secondary { dim(bold()) } else { bold() },
    );
    let arrow_color = if secondary { Color::DarkGray } else { color };
    if !r.is_mapped() {
        cv.put(y, ARROW + 1, "·", faint());
        cv.put(y, CONTIG, "unmapped", faint());
        let x = columns.flags.max(FLAGS_X);
        spans(cv, y, x, &flag_spans(r));
        return Fit {
            cigar_end: 0,
            scores_end: 0,
            flags: 0,
            wrapped: false,
        };
    }
    cv.put(
        y,
        ARROW,
        crate::glyphs::strand(r.is_reverse()),
        fg(arrow_color),
    );
    let contig = r.contig.as_deref().unwrap_or("*");
    let x = cv.put(y, CONTIG, contig, contig_style(contig));
    let x = cv.put(y, x, &format!(":{}", thousands(r.pos)), plain());
    if let Some(igv) = igv {
        cv.link(
            y,
            CONTIG,
            x - 1,
            igv.url(contig, r.pos.saturating_sub(20).max(1), r.end() + 20),
        );
    }
    let x = (x + 2).max(33);
    cv.put(y, x, mapq_pie(r.mapq), mapq_style(r.mapq));
    let x = cv.put(y, x + 1, &format!("{:>2}", r.mapq), faint()) + 2;
    let cigar_end = spans(cv, y, x, &cigar_spans(r));
    let mut x = (cigar_end + 3).max(columns.nm);
    let mut scores_end = cigar_end;
    if let Some(nm) = r.int_field("NM") {
        scores_end = spans(cv, y, x, &edit_spans(r, nm, detail.rate));
        x = (scores_end + 2).max(x + if detail.rate { 12 } else { 6 });
    }
    if let Some(score) = r.int_field("AS") {
        scores_end = spans(cv, y, x, &score_spans(r, score, detail.bar));
        x = (scores_end + 2).max(x + if detail.bar { 21 } else { 15 });
    }
    let x = (x + 2).max(columns.flags);
    let flags = x;
    let words = flag_spans(r);
    let needed: usize = words.iter().map(|(t, _)| t.width()).sum();
    let wrapped = x + needed > width.saturating_sub(2);
    let (y, x) = if wrapped { (cv.row(), CONTIG) } else { (y, x) };
    spans(cv, y, x, &words);
    Fit {
        cigar_end,
        scores_end,
        flags,
        wrapped,
    }
}

/// Bases aligned to the reference or inserted: what NM is counted over.
fn aligned_bases(r: &Record) -> u64 {
    r.cigar
        .iter()
        .filter(|(_, op)| {
            matches!(
                op,
                Op::Match | Op::SeqMatch | Op::SeqMismatch | Op::Insertion | Op::Deletion
            )
        })
        .map(|(n, _)| u64::from(*n))
        .sum()
}

/// NM colored by how far the alignment diverges: green at 0, plain below 2%,
/// yellow below 5% and red above, followed by the rate.
fn edit_spans(r: &Record, nm: i64, with_rate: bool) -> Spans {
    let bases = aligned_bases(r).max(1);
    // Display only: a rate from small counts.
    #[allow(clippy::cast_precision_loss)]
    let rate = nm.max(0) as f64 / bases as f64 * 100.0;
    let color = match rate {
        0.0 => Some(Color::Green),
        r if r < 2.0 => None,
        r if r < 5.0 => Some(Color::Yellow),
        _ => Some(Color::Red),
    };
    let style = color.map_or(plain(), |c| bold().fg(c));
    let mut out = vec![("NM ".to_string(), faint()), (nm.to_string(), style)];
    if nm > 0 && with_rate {
        let text = if rate < 0.1 {
            format!(" {rate:.2}%")
        } else if rate < 10.0 {
            format!(" {rate:.1}%")
        } else {
            format!(" {rate:.0}%")
        };
        out.push((text, color.map_or(faint(), fg)));
    }
    out
}

/// AS with a bar of the score over the bases in SEQ, then Δ, its lead over the
/// second-best score in XS: green when clear, yellow when close and red when tied.
fn score_spans(r: &Record, score: i64, with_bar: bool) -> Spans {
    const BAR: usize = 5;
    let length: u64 = r
        .cigar
        .iter()
        .filter(|(_, op)| *op != Op::HardClip && op.consumes_query())
        .map(|(n, _)| u64::from(*n))
        .sum::<u64>()
        .max(1);
    // Display only: a ratio of small scores.
    #[allow(clippy::cast_precision_loss)]
    let ratio = (score.max(0) as f64 / length as f64).min(1.0);
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let filled = (ratio * BAR as f64).round() as usize;
    let color = if ratio >= 0.9 {
        Color::Green
    } else if ratio >= 0.6 {
        Color::Yellow
    } else {
        Color::Red
    };
    let mut out = vec![
        ("AS ".to_string(), faint()),
        (format!("{score:<3} "), plain()),
    ];
    if with_bar {
        out.push(("▰".repeat(filled), fg(color)));
        out.push(("▱".repeat(BAR - filled), dim(faint())));
    }
    if let Some(xs) = r
        .int_field("XS")
        .filter(|_| r.field("XS").is_some_and(|f| f.kind == 'i'))
    {
        let margin = score - xs;
        let color = if margin <= 0 {
            Color::Red
        } else if margin * 10 < score.max(1) {
            Color::Yellow
        } else {
            Color::Green
        };
        out.push((if with_bar { " Δ" } else { "Δ" }.to_string(), fg(color)));
        out.push((margin.to_string(), bold().fg(color)));
    }
    out
}

/// A group's name at the right of row `y`, when the values leave room for it.
pub fn group_name(cv: &mut Canvas, y: usize, group: Group) {
    let name = group.label();
    let x = cv.width().saturating_sub(2 + name.width());
    if (x.saturating_sub(1)..x + name.width()).all(|c| cv.symbol(y, c) == " ") {
        cv.put(y, x, name, dim(faint()));
    }
}

/// Tag values with a column per record, wrapped into blocks when the records do not fit side by side.
pub(crate) fn tag_matrix(
    cv: &mut Canvas,
    records: &[&Record],
    labels: &[String],
    tags: &[String],
    opts: &Options,
    color: Color,
) {
    const MIN_COLUMN: usize = 16;
    let width = cv.width();
    let x0 = 36;
    let room = width.saturating_sub(2 + x0);
    let per_block = (room / MIN_COLUMN).max(1);
    let blocks = records.len().div_ceil(per_block);
    let per_block = records.len().div_ceil(blocks.max(1)).max(1);
    let colw = (room / per_block).max(8);
    let repeated = labels
        .iter()
        .enumerate()
        .any(|(i, l)| labels[..i].contains(l));
    for (b, block) in records.chunks(per_block).enumerate() {
        if b > 0 {
            cv.row();
        }
        let y = cv.row();
        let y_locus = repeated.then(|| cv.row());
        for (i, r) in block.iter().enumerate() {
            let x = x0 + i * colw;
            let label = &labels[b * per_block + i];
            cv.put(y, x, label, bold().fg(Color::DarkGray));
            if let (Some(yl), Some(contig)) = (y_locus, r.contig.as_deref()) {
                let locus = format!("{contig}:{}", thousands(r.pos));
                let shown = values::fit(vec![(locus, faint())], colw - 1);
                spans(cv, yl, x, &shown);
            }
        }
        let mut last_group = None;
        for tag in tags {
            let y = cv.row();
            cv.put(y, 2, tag, bold());
            let kind = records
                .iter()
                .find_map(|r| r.field(tag))
                .map_or('Z', |f| f.kind);
            let (label, render) = opts.label(tag, kind);
            let label_room = x0 - 7;
            let label = if label.width() > label_room {
                format!(
                    "{}…",
                    label.chars().take(label_room - 1).collect::<String>()
                )
            } else {
                label
            };
            cv.put(y, 5, &label, faint());
            let values: Vec<Option<&str>> = records
                .iter()
                .map(|r| r.field(tag).map(|f| f.value.as_str()))
                .collect();
            let same = records.len() > 1 && values.windows(2).all(|w| w[0] == w[1]);
            let cells: Vec<Option<Vec<Spans>>> = block
                .iter()
                .map(|r| {
                    r.field(tag).map(|f| {
                        values::json_lines(f, render, colw - 1)
                            .unwrap_or_else(|| vec![values::value(f, render, colw - 1, color)])
                    })
                })
                .collect();
            let height = cells.iter().flatten().map(Vec::len).max().unwrap_or(1);
            let rows: Vec<usize> = std::iter::once(y)
                .chain((1..height).map(|_| cv.row()))
                .collect();
            for (i, cell) in cells.into_iter().enumerate() {
                let cx = x0 + i * colw;
                let Some(lines) = cell else {
                    cv.put(y, cx, "·", dim(faint()));
                    continue;
                };
                for (row, mut drawn) in rows.iter().zip(lines) {
                    if same {
                        for (_, style) in &mut drawn {
                            *style = dim(*style);
                        }
                    }
                    spans(cv, *row, cx, &drawn);
                }
            }
            let group = opts.group(tag, kind);
            if last_group != Some(group) {
                last_group = Some(group);
                group_name(cv, y, group);
            }
        }
    }
}

/// Each alignment placed by where it falls along the read, then the junctions between them.
pub fn read_axis_rows(t: &Template, width: usize) -> Canvas {
    let mut cv = Canvas::new(width);
    let alns: Vec<&Record> = {
        let mut v: Vec<&Record> = t
            .records
            .iter()
            .filter(|r| r.is_mapped() && r.kind() != Kind::Secondary)
            .collect();
        v.sort_by_key(|r| r.query_span().0);
        v
    };
    let length = alns.iter().map(|r| r.query_len()).max().unwrap_or(1).max(1);
    let (x0, right) = (2 + GUTTER, 30);
    let w = width.saturating_sub(4 + GUTTER + right).max(10);
    let col = |q: u64| {
        let offset = usize::try_from(q * w as u64 / length).unwrap_or(0);
        x0 + offset.min(w - 1)
    };
    let (label_row, axis_row) = (cv.row(), cv.row());
    cv.put(label_row, 2, "read", bold());
    cv.put(axis_row, x0, &"─".repeat(w), faint());
    // Lengths and widths here are far below 2^52.
    #[allow(clippy::cast_precision_loss)]
    let step = tick_step(length as f64 / w as f64, 9).max(1);
    let last = compact(length);
    let last_start = (col(length) + 1).saturating_sub(last.width()).max(x0);
    let mut q = 0;
    let mut free = x0;
    while q <= length {
        let c = col(q);
        cv.put(axis_row, c, if q == 0 { "└" } else { "┴" }, faint());
        let text = if q == 0 { "0".to_string() } else { compact(q) };
        let start = c.saturating_sub(text.width() / 2).max(x0);
        if start >= free && start + text.width() < last_start {
            free = cv.put(label_row, start, &text, faint()) + 1;
        }
        q += u64::try_from(step).unwrap_or(1);
    }
    cv.put(axis_row, col(length), "┘", faint());
    if last_start >= free {
        cv.put(label_row, last_start, &last, faint());
    }
    cv.put(label_row, width - right + 1, "aligned to", faint());
    cv.put(label_row, width - 8, "MAPQ", faint());
    let palette = [Color::Blue, Color::Magenta, Color::Cyan, Color::Yellow];
    let mut contig_colors: Vec<(String, Color)> = Vec::new();
    let mut color_of = |contig: &str| -> Color {
        if let Some((_, c)) = contig_colors.iter().find(|(name, _)| name == contig) {
            return *c;
        }
        let c = palette[contig_colors.len() % palette.len()];
        contig_colors.push((contig.to_string(), c));
        c
    };
    let mut colors = Vec::new();
    for r in &alns {
        let y = cv.row();
        let contig = r.contig.as_deref().unwrap_or("*");
        let c = color_of(contig);
        colors.push(c);
        cv.put(
            y,
            2,
            if r.kind() == Kind::Primary {
                "prim"
            } else {
                "sup"
            },
            bold(),
        );
        let (lo, hi) = r.query_span();
        cv.put(y, x0, &"┄".repeat(w), dim(faint()));
        let (c0, c1) = (col(lo), col(hi.saturating_sub(1)));
        cv.put(y, c0, &"━".repeat(c1 - c0 + 1), bold().fg(c));
        let (tip, arrow) = if r.is_reverse() {
            (c0, "◀")
        } else {
            (c1, "▶")
        };
        cv.put(y, tip, arrow, bold().fg(c));
        let x = cv.put(y, width - right + 1, contig, contig_style(contig));
        let x = cv.put(y, x, &format!(":{}", thousands(r.pos)), plain());
        cv.put(
            y,
            x + 1,
            if r.is_reverse() { "−" } else { "+" },
            bold().fg(c),
        );
        cv.put(y, width - 8, mapq_pie(r.mapq), mapq_style(r.mapq));
        cv.put(y, width - 6, &r.mapq.to_string(), faint());
    }
    divider(&mut cv, "junctions");
    for (i, pair) in alns.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        let y = cv.row();
        let (_, a_hi) = a.query_span();
        let (b_lo, _) = b.query_span();
        let left = if a.is_reverse() { a.pos } else { a.end() };
        let right_ref = if b.is_reverse() { b.end() } else { b.pos };
        let x = cv.put(y, 2, &format!("read {}", thousands(a_hi)), bold());
        let a_contig = a.contig.as_deref().unwrap_or("*");
        let b_contig = b.contig.as_deref().unwrap_or("*");
        let x = cv.put(
            y,
            x + 2,
            &format!("{a_contig}:{}", thousands(left)),
            bold().fg(colors[i]),
        );
        let x = cv.put(y, x + 1, "→", faint());
        let x = cv.put(
            y,
            x + 1,
            &format!("{b_contig}:{}", thousands(right_ref)),
            bold().fg(colors[i + 1]),
        );
        let gap = i64::try_from(b_lo).unwrap_or(0) - i64::try_from(a_hi).unwrap_or(0);
        let text = match gap {
            0 => "no gap".to_string(),
            g if g > 0 => format!("{g} bp unaligned"),
            g => format!("{} bp overlap (microhomology)", -g),
        };
        let x = cv.put(y, x + 2, &text, faint());
        let kind = if a_contig == b_contig {
            "same contig"
        } else {
            "inter-chromosomal"
        };
        cv.put(y, x + 2, kind, fg(Color::Yellow));
    }
    cv
}
