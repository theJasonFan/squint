//! Templates that share a tag drawn as one family, such as the reads of one molecule
//! grouped by fgbio `GroupReadsByUmi`, with each duplex strand's depth and an account
//! of which mismatches both strands carry.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::iter::Peekable;

use anyhow::Result;
use ratatui_core::style::{Color, Style};
use unicode_width::UnicodeWidthStr;

use crate::bases::{AtRow, at_section as at_section_rows};
use crate::canvas::Canvas;
use crate::frame::{divider, frame, rule};
use crate::glyphs::{
    PURPLE, base_style, bold, chip, contig_style, dim, faint, fg, mapq_pie, mapq_style, plain,
    qual_stats, qual_style, spark, thousands,
};
use crate::layout::{Panel, Placed, panels};
use crate::oneline::{GLYPH, NAME};
use crate::record::{Kind, Op, Record};
use crate::template::Template;
use crate::values::Spans;
use crate::view::{
    GUTTER, Options, RIGHT, Row, axis, glyphs, record_label, record_rows, signed, tag_matrix,
};

/// The tag fgbio, fgumi and Picard give each read of one source molecule.
const TAG: &str = "MI";
/// Templates read ahead to see whether reads of one molecule sit together.
const LOOKAHEAD: usize = 200;
/// Reads drawn per strand before the rest are counted instead; the depth, consensus
/// and verdicts still count every read.
const MAX_READS: usize = 6;
/// Mismatches listed before the rest are counted instead.
const MAX_ALTS: usize = 12;

/// One drawing: a family of templates that share the tag, or a template without it.
pub enum Item {
    Family {
        id: String,
        members: Vec<(Option<String>, Template)>,
    },
    Template(Template),
}

/// The family a template belongs to and its strand: `7/A` is family 7, strand A.
fn key(t: &Template, tag: &str) -> Option<(String, Option<String>)> {
    Some(molecule(
        &t.records.iter().find_map(|r| r.field(tag))?.value,
    ))
}

/// A molecule's ID and its duplex strand, from an MI value such as `7/A`.
pub(crate) fn molecule(value: &str) -> (String, Option<String>) {
    match value.rsplit_once('/') {
        Some((id, strand))
            if !id.is_empty()
                && !strand.is_empty()
                && strand.chars().all(|c| c.is_ascii_alphabetic()) =>
        {
            (id.to_string(), Some(strand.to_string()))
        }
        _ => (value.to_string(), None),
    }
}

type Stream = Box<dyn Iterator<Item = Result<Template>>>;

/// The templates again, and whether to draw them as families: when templates of
/// different names that share an MI sit together, as `GroupReadsByUmi` writes
/// them, or when the header says template-coordinate order and records carry MI.
/// A consensus BAM, one template per MI, is drawn template by template.
pub fn detect(mut templates: Stream, template_coordinate: bool) -> (Stream, bool) {
    let mut ahead = Vec::new();
    let (mut previous, mut any, mut grouped) = (None, false, false);
    while ahead.len() < LOOKAHEAD && !grouped {
        let Some(next) = templates.next() else {
            break;
        };
        let failed = next.is_err();
        if let Ok(t) = &next {
            let id = key(t, TAG).map(|(id, _)| id);
            any |= id.is_some();
            grouped = id.is_some()
                && previous
                    .as_ref()
                    .is_some_and(|(name, p)| *name != t.name && *p == id);
            previous = Some((t.name.clone(), id));
        }
        ahead.push(next);
        if failed {
            break;
        }
    }
    let families = grouped || (template_coordinate && any);
    (Box::new(ahead.into_iter().chain(templates)), families)
}

/// Adjacent templates grouped by the molecule their MI gives.
pub struct Families<I: Iterator<Item = Result<Template>>> {
    inner: Peekable<I>,
}

impl<I: Iterator<Item = Result<Template>>> Families<I> {
    pub fn new(inner: I) -> Self {
        Self {
            inner: inner.peekable(),
        }
    }
}

impl<I: Iterator<Item = Result<Template>>> Iterator for Families<I> {
    type Item = Result<Item>;

    fn next(&mut self) -> Option<Self::Item> {
        let t = match self.inner.next()? {
            Ok(t) => t,
            Err(e) => return Some(Err(e)),
        };
        let Some((id, strand)) = key(&t, TAG) else {
            return Some(Ok(Item::Template(t)));
        };
        let mut members = vec![(strand, t)];
        loop {
            let next = match self.inner.peek() {
                Some(Ok(n)) => key(n, TAG),
                _ => None,
            };
            match next {
                Some((next_id, strand)) if next_id == id => {
                    if let Some(Ok(t)) = self.inner.next() {
                        members.push((strand, t));
                    }
                }
                _ => break,
            }
        }
        Some(Ok(Item::Family { id, members }))
    }
}

/// How a mismatch is carried across the family.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Verdict {
    BothStrands,
    OneStrand,
    Consensus,
    Minority,
    /// Carried by too few reads for anything to confirm it: one read on one strand,
    /// or one template of a simplex family.
    Unconfirmed,
}

impl Verdict {
    fn color(self) -> Color {
        match self {
            Self::BothStrands | Self::Consensus => Color::Green,
            Self::OneStrand => Color::Yellow,
            Self::Minority => Color::Red,
            Self::Unconfirmed => Color::DarkGray,
        }
    }

    /// Where the mismatch is listed: what the family backs first, single-read errors last.
    fn rank(self) -> u8 {
        match self {
            Self::BothStrands | Self::Consensus => 0,
            Self::OneStrand => 1,
            Self::Unconfirmed => 2,
            Self::Minority => 3,
        }
    }

    /// Whether the mismatch is marked on the axis and in one line: the family backs
    /// it, or one strand does.
    fn is_marked(self) -> bool {
        matches!(self, Self::BothStrands | Self::OneStrand | Self::Consensus)
    }

    /// The style of the mark for a mismatch on the axis and in one line.
    fn mark(self) -> Style {
        bold().fg(self.color())
    }

    fn spans(self) -> (&'static str, Style) {
        match self {
            Self::BothStrands => ("both strands", bold().fg(Color::Green)),
            Self::OneStrand => ("one strand", bold().fg(Color::Yellow)),
            Self::Consensus => ("consensus", bold().fg(Color::Green)),
            Self::Minority => ("minority", fg(Color::Red)),
            Self::Unconfirmed => ("unconfirmed", faint()),
        }
    }
}

/// The slot a strand takes: A first and upper, B second and lower, whichever are present.
fn slot(strand: Option<&str>, i: usize) -> usize {
    match strand {
        Some("A") => 0,
        Some("B") => 1,
        _ => i,
    }
}

/// How a strand is labeled: fgbio's duplex strands A and B as α and β.
fn label(strand: &str) -> &str {
    match strand {
        "A" => "α",
        "B" => "β",
        other => other,
    }
}

fn strand_color(i: usize) -> Color {
    [Color::Blue, PURPLE, Color::Cyan, Color::Yellow][i % 4]
}

/// What a family's drawings share: its strands, each strand's reads with the
/// number of the template each belongs to, and the family's mismatches.
struct Parts<'a> {
    strands: Vec<Option<String>>,
    slots: Vec<usize>,
    placed: Vec<Vec<Placed<'a>>>,
    numbers: Vec<Vec<usize>>,
    alts: Vec<Alt>,
}

impl<'a> Parts<'a> {
    fn new(members: &'a [(Option<String>, Template)]) -> Self {
        let strands: Vec<Option<String>> = members
            .iter()
            .map(|(s, _)| s.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mut placed = Vec::new();
        let mut numbers = Vec::new();
        for strand in &strands {
            let mut reads = Vec::new();
            let mut ns = Vec::new();
            for (n, (s, t)) in members.iter().enumerate() {
                if s != strand {
                    continue;
                }
                for r in t
                    .records
                    .iter()
                    .filter(|r| r.is_mapped() && r.kind() != Kind::Secondary)
                {
                    reads.push(Placed::new(r, Some(&[])));
                    ns.push(n + 1);
                }
            }
            placed.push(reads);
            numbers.push(ns);
        }
        let alts = alts(&strands, &placed, &numbers);
        let slots = strands
            .iter()
            .enumerate()
            .map(|(i, s)| slot(s.as_deref(), i))
            .collect();
        Self {
            strands,
            slots,
            placed,
            numbers,
            alts,
        }
    }

    fn duplex(&self) -> bool {
        self.strands.iter().flatten().count() >= 2
    }

    fn panels(&self, x0: usize, width: usize) -> Vec<Panel> {
        let extents: Vec<(String, i64, i64)> = self
            .placed
            .iter()
            .flatten()
            .map(|p| {
                let (lo, hi) = crate::layout::extent(p.record);
                (p.contig().to_string(), lo, hi)
            })
            .collect();
        panels(&extents, x0, width)
    }

    /// Reads covering each column, per strand.
    fn depth(&self, panels: &[Panel]) -> Vec<BTreeMap<usize, usize>> {
        self.placed
            .iter()
            .map(|reads| {
                let mut depth: BTreeMap<usize, usize> = BTreeMap::new();
                for p in reads {
                    let Some(panel) = p.panel(panels) else {
                        continue;
                    };
                    let columns: BTreeSet<usize> = p
                        .segments
                        .iter()
                        .filter(|s| matches!(s.op, Op::Match | Op::Deletion))
                        .flat_map(|s| panel.span(s.r0, s.r1))
                        .collect();
                    for c in columns {
                        *depth.entry(c).or_default() += 1;
                    }
                }
                depth
            })
            .collect()
    }

    /// Counts of mismatches the family backs, one strand carries, and neither,
    /// red when any is a minority and gray when one template is all that carries them.
    fn tally(&self) -> [(usize, Color); 3] {
        let count = |vs: &[Verdict]| self.alts.iter().filter(|a| vs.contains(&a.verdict)).count();
        let minority = count(&[Verdict::Minority]);
        [
            (
                count(&[Verdict::BothStrands, Verdict::Consensus]),
                Color::Green,
            ),
            (count(&[Verdict::OneStrand]), Color::Yellow),
            (
                minority + count(&[Verdict::Unconfirmed]),
                if minority > 0 {
                    Color::Red
                } else {
                    Color::DarkGray
                },
            ),
        ]
    }
}

/// A row marking where a list stops: "⋯ and 54 more reads".
fn more(cv: &mut Canvas, n: usize, what: &str) {
    if n == 0 {
        return;
    }
    let y = cv.row();
    cv.put(y, 3, "⋯", faint());
    let plural = match (n, what) {
        (1, _) => what.to_string(),
        (_, "mismatch") => "mismatches".to_string(),
        _ => format!("{what}s"),
    };
    cv.put(y, 5, &format!("and {n} more {plural}"), faint());
}

/// One mismatch: where it is, its change, its reads per strand and its verdict.
fn alt_row(cv: &mut Canvas, parts: &Parts, alt: &Alt, locus: bool) {
    let y = cv.row();
    let mut x = 2;
    if locus {
        x = cv.put(y, x, &alt.contig, contig_style(&alt.contig));
        x = cv.put(y, x, &format!(":{}", thousands(alt.pos)), plain()) + 2;
    }
    if let Some(reference) = alt.reference {
        x = cv.put(y, x, &char::from(reference).to_string(), faint());
        x = cv.put(y, x, ">", faint());
    }
    x = cv.put(
        y,
        x,
        &char::from(alt.base).to_string(),
        bold().patch(base_style(alt.base)),
    ) + 2;
    for (i, (strand, (n, depth))) in parts.strands.iter().zip(&alt.counts).enumerate() {
        if let Some(s) = strand {
            x = cv.put(y, x, label(s), bold().fg(strand_color(parts.slots[i]))) + 1;
        }
        let text = format!("{n}/{depth}");
        x = cv.put(y, x, &text, if *n > 0 { plain() } else { faint() }) + 2;
    }
    let (word, style) = alt.verdict.spans();
    cv.put(y, x.max(if locus { 40 } else { 24 }), word, style);
}

/// Every read's base at one position, strand by strand, then the family's verdict there.
fn at_section(cv: &mut Canvas, parts: &Parts, at: &(String, u64), splice: bool) {
    let rows: Vec<AtRow> = parts
        .placed
        .iter()
        .zip(&parts.numbers)
        .zip(&parts.slots)
        .enumerate()
        .flat_map(|(i, ((reads, numbers), slot))| {
            reads
                .iter()
                .zip(numbers)
                .take(MAX_READS)
                .enumerate()
                .map(move |(k, (p, n))| AtRow {
                    record: p.record,
                    label: format!("{n:>2} {}", p.record.mate().label()),
                    color: strand_color(*slot),
                    rule: i > 0 && k == 0,
                })
        })
        .collect();
    at_section_rows(cv, &rows, at, splice);
    let hidden: usize = parts
        .placed
        .iter()
        .map(|reads| reads.len().saturating_sub(MAX_READS))
        .sum();
    more(cv, hidden, "read");
    for alt in parts
        .alts
        .iter()
        .filter(|a| a.contig == at.0 && a.pos == at.1)
    {
        alt_row(cv, parts, alt, false);
    }
}

/// The column a mismatch falls in, when a panel holds it.
fn column(alt: &Alt, panels: &[Panel]) -> Option<usize> {
    panels
        .iter()
        .find(|p| p.contains(&alt.contig, signed(alt.pos)))
        .map(|p| p.col(signed(alt.pos)))
}

/// The column names over one line per family.
pub fn header(width: usize) -> Canvas {
    let mut cv = Canvas::new(width);
    let y = cv.row();
    for (x, text) in [
        (0, "family"),
        (NAME + 1, "kind"),
        (NAME + 11, "size"),
        (NAME + 21, "α·β·both"),
        (NAME + 18 + GLYPH, "alts"),
        (NAME + 25 + GLYPH, "where"),
    ] {
        cv.put(y, x, text, dim(faint()));
    }
    let (a, b) = (strand_color(0), strand_color(1));
    for (i, style) in [fg(a), fg(b), fg(a).bg(b)].into_iter().enumerate() {
        cv.put(y, NAME + 17 + i, if i == 1 { "▄" } else { "▀" }, style);
    }
    crate::oneline::rule(&mut cv);
    cv
}

/// The key to the alts counts, after the last family line.
pub fn legend(width: usize) -> Canvas {
    let mut cv = Canvas::new(width);
    let y = cv.row();
    let mut x = cv.put(y, 0, "alts: ", dim(faint()));
    for (i, verdict) in [Verdict::BothStrands, Verdict::OneStrand, Verdict::Minority]
        .into_iter()
        .enumerate()
    {
        if i > 0 {
            x = cv.put(y, x, " · ", dim(faint()));
        }
        x = cv.put(y, x, verdict.spans().0, dim(fg(verdict.color())));
    }
    cv
}

/// One line for a family: its kind, templates per strand, where each strand
/// covers, its mismatches by verdict and where it is.
pub fn line(id: &str, members: &[(Option<String>, Template)], opts: &Options) -> Canvas {
    let parts = Parts::new(members);
    let mut cv = Canvas::new(opts.width);
    let y = cv.row();
    let name = cv.put(y, 0, &format!("{TAG} {id}"), bold());
    let (kind, style) = parts.kind();
    cv.put(y, NAME + 1, kind, style);
    let counts: Vec<String> = parts
        .strands
        .iter()
        .map(|s| members.iter().filter(|(m, _)| m == s).count().to_string())
        .collect();
    let counts = counts.join("·");
    cv.put(
        y,
        (NAME + 15).saturating_sub(counts.chars().count()),
        &counts,
        plain(),
    );
    let panels = parts.panels(NAME + 16, GLYPH);
    let depth = parts.depth(&panels);
    // Where two marks share a column, the stronger verdict is drawn.
    let mut marked: Vec<&Alt> = parts
        .alts
        .iter()
        .filter(|a| a.verdict.is_marked())
        .collect();
    marked.sort_by_key(|a| std::cmp::Reverse(a.verdict.rank()));
    let marks: BTreeMap<usize, &Alt> = marked
        .into_iter()
        .filter_map(|a| column(a, &panels).map(|c| (c, a)))
        .collect();
    let columns: BTreeSet<usize> = depth.iter().flat_map(|d| d.keys().copied()).collect();
    for c in columns {
        if let Some(alt) = marks.get(&c) {
            cv.put(
                y,
                c,
                &char::from(alt.base).to_string(),
                chip(alt.verdict.color()),
            );
            continue;
        }
        let covers = |slot: usize| {
            depth
                .iter()
                .zip(&parts.slots)
                .any(|(d, s)| *s == slot && d.contains_key(&c))
        };
        let (upper, lower) = (covers(0), covers(1));
        let (symbol, style) = match (upper, lower) {
            (true, true) => ("▀", fg(strand_color(0)).bg(strand_color(1))),
            (true, false) => ("▀", fg(strand_color(0))),
            _ => ("▄", fg(strand_color(1))),
        };
        cv.put(y, c, symbol, style);
    }
    let mut x = NAME + 18 + GLYPH;
    for (i, (n, color)) in parts.tally().into_iter().enumerate() {
        if i > 0 {
            x = cv.put(y, x, "·", dim(faint()));
        }
        let style = if n > 0 {
            bold().fg(color)
        } else {
            dim(faint())
        };
        x = cv.put(y, x, &n.to_string(), style);
    }
    if let Some(p) = parts
        .placed
        .iter()
        .flatten()
        .min_by_key(|p| (p.contig().to_string(), p.record.pos))
    {
        let start = (NAME + 25 + GLYPH).max(x + 1);
        let x = cv.put(y, start, p.contig(), contig_style(p.contig()));
        let end = cv.put(y, x, &format!(":{}", thousands(p.record.pos)), plain());
        let loci = crate::igv::loci_of(members.iter().map(|(_, t)| t));
        let records: Vec<&Record> = members.iter().flat_map(|(_, t)| &t.records).collect();
        if let Some(igv) = opts.igv_for(&records).filter(|_| !loci.is_empty()) {
            let url = igv.url_many(&loci);
            cv.link(y, 0, name - 1, url.clone());
            cv.link(y, start, end.min(cv.width()) - 1, url);
        }
    }
    cv
}

impl Parts<'_> {
    fn kind(&self) -> (&'static str, Style) {
        if self.duplex() {
            ("duplex", bold().fg(Color::Green))
        } else {
            ("simplex", bold())
        }
    }
}

/// Draw a family: the axis and the consensus, each strand's depth and reads,
/// then its mismatches, records and tags.
#[allow(clippy::too_many_lines)]
pub fn draw(id: &str, members: &[(Option<String>, Template)], opts: &Options) -> Canvas {
    let width = opts.width;
    let right = width - 2 - RIGHT + 1;
    let parts = Parts::new(members);
    let panels = parts.panels(3 + GUTTER, width.saturating_sub(5 + GUTTER + RIGHT).max(10));
    let depth = parts.depth(&panels);

    let mut cv = Canvas::new(width);
    let top = cv.row();
    let (label_row, axis_row) = (cv.row(), cv.row());
    axis(&mut cv, &panels, &opts.lengths, label_row, axis_row);
    cv.put(label_row, right, "MAPQ", faint());

    // Where every strand has a read, what a consensus of the family would call.
    let y = cv.row();
    cv.put(y, 2, "quick cons", bold());
    let shared: BTreeSet<usize> = depth
        .first()
        .map(|d| {
            d.keys()
                .copied()
                .filter(|c| depth.iter().all(|other| other.contains_key(c)))
                .collect()
        })
        .unwrap_or_default();
    let mut calls: BTreeMap<usize, (String, Style)> = BTreeMap::new();
    for alt in &parts.alts {
        let Some(c) = column(alt, &panels).filter(|c| shared.contains(c)) else {
            continue;
        };
        match alt.verdict {
            Verdict::BothStrands | Verdict::Consensus => {
                let style = bold().patch(base_style(alt.base));
                calls.insert(c, (char::from(alt.base).to_string(), style));
            }
            Verdict::OneStrand => {
                calls.insert(c, ("N".into(), bold().fg(Color::Yellow)));
            }
            Verdict::Minority | Verdict::Unconfirmed => {}
        }
    }
    for &c in &shared {
        match calls.get(&c) {
            Some((text, style)) => cv.put(y, c, text, *style),
            None => cv.put(y, c, "━", dim(fg(Color::Green))),
        };
    }

    for (i, ((strand, reads), numbers)) in parts
        .strands
        .iter()
        .zip(&parts.placed)
        .zip(&parts.numbers)
        .enumerate()
    {
        let color = strand_color(parts.slots[i]);
        if i > 0 {
            rule(&mut cv);
        }
        let y = cv.row();
        if let Some(s) = strand {
            cv.put(y, 2, label(s), bold().fg(color));
        }
        cv.put(y, 4, "depth", dim(faint()));
        let max = depth[i].values().copied().max().unwrap_or(0);
        // Display only: small read counts.
        #[allow(clippy::cast_precision_loss)]
        for (&c, &n) in &depth[i] {
            cv.put(y, c, spark(n as f64, max as f64), dim(fg(color)));
        }
        cv.put(y, right, &format!("{max}×"), faint());
        for (p, n) in reads.iter().zip(numbers).take(MAX_READS) {
            let y = cv.row();
            cv.put(
                y,
                2,
                &format!("{n:>2} {}", p.record.mate().label()),
                faint(),
            );
            cv.put(y, right, mapq_pie(p.record.mapq), mapq_style(p.record.mapq));
            let Some(panel) = p.panel(&panels) else {
                continue;
            };
            for (c, (_, symbol, style)) in glyphs(p, panel, color, opts.splice) {
                cv.put(y, c, &symbol, style);
            }
            if !p.record.qual.is_empty() {
                let y = cv.row();
                let (median, top) = qual_stats(&p.record.qual);
                for (c, q) in p.quals(panel) {
                    cv.put(y, c, spark(q, top), qual_style(q, median));
                }
            }
        }
        more(&mut cv, reads.len().saturating_sub(MAX_READS), "read");
    }

    // Each mismatch the family backs is marked on the axis and down through the reads.
    let last = cv.height();
    for alt in parts.alts.iter().filter(|a| a.verdict.is_marked()) {
        let Some(c) = column(alt, &panels) else {
            continue;
        };
        cv.put(axis_row, c, "▼", alt.verdict.mark());
        for y in axis_row + 1..last {
            if cv.symbol(y, c) == " " {
                cv.put(y, c, "┊", dim(fg(alt.verdict.color())));
            }
        }
    }

    crate::view::at_marks(&mut cv, &opts.at, &panels, axis_row);

    for at in &opts.at {
        at_section(&mut cv, &parts, at, opts.splice);
    }

    if !parts.alts.is_empty() {
        divider(&mut cv, "alts");
        let mut listed: Vec<&Alt> = parts.alts.iter().collect();
        listed.sort_by_key(|a| a.verdict.rank());
        for alt in listed.into_iter().take(MAX_ALTS) {
            alt_row(&mut cv, &parts, alt, true);
        }
        more(
            &mut cv,
            parts.alts.len().saturating_sub(MAX_ALTS),
            "mismatch",
        );
    }

    divider(&mut cv, "records");
    // The records of the templates whose reads are drawn above.
    let drawn: BTreeSet<usize> = parts
        .numbers
        .iter()
        .flat_map(|ns| ns.iter().take(MAX_READS).copied())
        .collect();
    let shown = |n: usize| drawn.is_empty() || drawn.contains(&(n + 1));
    let mut rows: Vec<Row> = Vec::new();
    let mut last = None;
    for (n, (strand, t)) in members.iter().enumerate().filter(|(n, _)| shown(*n)) {
        let i = parts.strands.iter().position(|s| s == strand).unwrap_or(0);
        let color = strand_color(parts.slots[i]);
        let next = last.is_some_and(|l| l != i);
        last = Some(i);
        for (k, r) in t.records.iter().enumerate() {
            let heading = (k == 0).then(|| {
                let mut spans: Spans = vec![(format!("{:>2} ", n + 1), bold())];
                if let Some(s) = strand {
                    spans.push((format!("{} ", label(s)), bold().fg(color)));
                }
                spans.push((t.name.clone(), faint()));
                spans
            });
            rows.push(Row {
                record: r,
                color,
                label: format!("   {}", record_label(r)),
                heading,
                rule: next && k == 0,
            });
        }
    }
    record_rows(&mut cv, &rows, opts);
    let listed = (0..members.len()).filter(|n| shown(*n)).count();
    more(&mut cv, members.len() - listed, "template");

    let records: Vec<&Record> = rows.iter().map(|row| row.record).collect();
    let tags = opts.shown_tags(&records);
    if !tags.is_empty() {
        divider(&mut cv, "tags");
        let labels: Vec<String> = members
            .iter()
            .enumerate()
            .filter(|(n, _)| shown(*n))
            .flat_map(|(n, (_, t))| {
                t.records
                    .iter()
                    .map(move |r| format!("{} {}", n + 1, record_label(r)))
            })
            .collect();
        tag_matrix(
            &mut cv,
            &records,
            &labels,
            &tags,
            opts,
            strand_color(parts.slots[0]),
        );
    }

    let bottom = cv.row();
    let counts: Vec<String> = parts
        .strands
        .iter()
        .map(|s| {
            let n = members.iter().filter(|(m, _)| m == s).count();
            match s {
                Some(s) => format!("{} {n}", label(s)),
                None => format!("{n} templates"),
            }
        })
        .collect();
    let (kind, style) = parts.kind();
    let total: usize = members.iter().map(|(_, t)| t.records.len()).sum();
    let summary: Spans = vec![
        (kind.into(), style),
        (format!("  {}", counts.join(" · ")), plain()),
        (format!("  {total} rec"), faint()),
    ];
    frame(
        &mut cv,
        top,
        bottom,
        &vec![(format!("{TAG} {id}"), bold())],
        &summary,
    );
    let records: Vec<&Record> = members.iter().flat_map(|(_, t)| &t.records).collect();
    if let Some(igv) = opts.igv_for(&records) {
        let loci = crate::igv::loci_of(members.iter().map(|(_, t)| t));
        if !loci.is_empty() {
            cv.link(top, 3, 2 + TAG.len() + 1 + id.width(), igv.url_many(&loci));
        }
    }
    cv
}

struct Alt {
    contig: String,
    pos: u64,
    /// The reference base when MD gives it.
    reference: Option<u8>,
    base: u8,
    /// Reads with the base and reads covering the position, per strand.
    counts: Vec<(usize, usize)>,
    verdict: Verdict,
}

/// Every mismatched base in the family, with how many reads on each strand carry it.
fn alts(strands: &[Option<String>], by_strand: &[Vec<Placed>], numbers: &[Vec<usize>]) -> Vec<Alt> {
    let mut seen: BTreeMap<(String, u64, u8), Vec<usize>> = BTreeMap::new();
    let mut templates: HashMap<(String, u64, u8), BTreeSet<usize>> = HashMap::new();
    let mut references: HashMap<(String, u64), u8> = HashMap::new();
    for (i, placed) in by_strand.iter().enumerate() {
        for (p, n) in placed.iter().zip(&numbers[i]) {
            for (pos, reference) in p.record.mismatch_references() {
                references.insert((p.contig().to_string(), pos), reference);
            }
            for &(pos, base) in &p.mismatches {
                if base.eq_ignore_ascii_case(&b'N') {
                    continue;
                }
                let key = (p.contig().to_string(), pos, base);
                templates.entry(key.clone()).or_default().insert(*n);
                seen.entry(key).or_insert_with(|| vec![0; strands.len()])[i] += 1;
            }
        }
    }
    let wanted: BTreeSet<(String, i64)> = seen
        .keys()
        .map(|(c, pos, _)| (c.clone(), signed(*pos)))
        .collect();
    let mut depth: HashMap<(String, i64), Vec<usize>> = HashMap::new();
    for (i, placed) in by_strand.iter().enumerate() {
        for p in placed {
            for r in p.reference_positions().into_values() {
                let key = (p.contig().to_string(), r);
                if wanted.contains(&key) {
                    depth.entry(key).or_insert_with(|| vec![0; strands.len()])[i] += 1;
                }
            }
        }
    }
    let duplex = strands.iter().flatten().count() >= 2;
    seen.into_iter()
        .map(|((contig, pos, base), carried)| {
            let carriers = templates
                .get(&(contig.clone(), pos, base))
                .map_or(0, BTreeSet::len);
            let covering = depth
                .get(&(contig.clone(), signed(pos)))
                .cloned()
                .unwrap_or_else(|| vec![0; strands.len()]);
            let counts: Vec<(usize, usize)> = carried.into_iter().zip(covering).collect();
            let majority = |(n, d): &(usize, usize)| *d > 0 && n * 2 > *d;
            let present = counts.iter().filter(|(_, d)| *d > 0).count();
            let backed = counts.iter().filter(|c| majority(c)).count();
            // Two strands agreeing confirm each other; one strand alone needs two reads.
            let strong = counts.iter().any(|c| majority(c) && c.0 >= 2);
            let verdict = if duplex {
                if backed >= 2 && backed == present {
                    Verdict::BothStrands
                } else if strong {
                    Verdict::OneStrand
                } else if backed >= 1 {
                    Verdict::Unconfirmed
                } else {
                    Verdict::Minority
                }
            } else if backed >= 1 && carriers >= 2 {
                Verdict::Consensus
            } else if backed >= 1 {
                Verdict::Unconfirmed
            } else {
                Verdict::Minority
            };
            Alt {
                reference: references.get(&(contig.clone(), pos)).copied(),
                contig,
                pos,
                base,
                counts,
                verdict,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Record;

    fn template(mi: &str) -> Template {
        let name = format!("q{mi}");
        let line = format!("{name}\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\tMI:Z:{mi}");
        Template::new(name, vec![Record::parse(&line).unwrap()])
    }

    #[test]
    fn duplex_strands_share_a_family() {
        assert_eq!(
            key(&template("7/A"), "MI"),
            Some(("7".into(), Some("A".into())))
        );
        assert_eq!(key(&template("7"), "MI"), Some(("7".into(), None)));
        assert_eq!(key(&template("a/b/1"), "MI"), Some(("a/b/1".into(), None)));
        assert_eq!(key(&template("7/A"), "CB"), None);
    }

    #[test]
    fn families_are_found_only_where_molecules_sit_together() {
        let stream = |mis: &[&str]| -> Stream {
            let templates: Vec<Result<Template>> = mis.iter().map(|mi| Ok(template(mi))).collect();
            Box::new(templates.into_iter())
        };
        assert!(detect(stream(&["1/A", "1/B", "2/A"]), false).1);
        assert!(!detect(stream(&["1", "2", "3"]), false).1);
        assert!(detect(stream(&["1", "2", "3"]), true).1);
        let (again, _) = detect(stream(&["1", "2", "3"]), false);
        assert_eq!(again.count(), 3);
    }

    #[test]
    fn adjacent_templates_are_grouped() {
        let templates = ["7/A", "7/B", "8/A", "7/A"].map(|mi| Ok(template(mi)));
        let sizes: Vec<usize> = Families::new(templates.into_iter())
            .map(|item| match item.unwrap() {
                Item::Family { members, .. } => members.len(),
                Item::Template(_) => 0,
            })
            .collect();
        assert_eq!(sizes, vec![2, 1, 1]);
    }
}
