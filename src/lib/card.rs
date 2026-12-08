//! The card for unmapped templates: bases, qualities and tags, per read.
//!
//! Unmapped records always show their tags, since barcodes and UMIs are what
//! they carry.

use ratatui_core::style::Color;
use unicode_width::UnicodeWidthStr;

use crate::canvas::Canvas;
use crate::frame::{divider, frame, spans};
use crate::glyphs::{bold, compact, dim, faint, fg, qual_stats, qual_style, spark, thousands};
use crate::layout::{mean_map, summarize, tick_step};
use crate::mods;
use crate::record::Record;
use crate::template::Template;
use crate::values::{self, bins};
use crate::view::{Options, TagChoice, problem_rows, record_label, summary, with_problems};

const X0: usize = 9;
const VALUE_X: usize = 42;

pub fn card(t: &Template, opts: &Options) -> Canvas {
    let width = opts.width;
    let mut cv = Canvas::new(width);
    let top = cv.row();
    for (i, r) in t.records.iter().enumerate() {
        if t.records.len() > 1 {
            if i == 0 {
                let y = cv.row();
                cv.put(y, 2, &record_label(r), bold().fg(Color::DarkGray));
            } else {
                divider(&mut cv, &record_label(r));
            }
        }
        read_block(&mut cv, r, opts);
    }
    let problems = crate::checks::check(t, &opts.lengths);
    problem_rows(&mut cv, &problems);
    let bottom = cv.row();
    let mut right = with_problems(summary(t, t.orientation()), &problems);
    if let Some(r) = t.records.first() {
        right.push((format!("  {} bp", thousands(r.seq.len() as u64)), faint()));
    }
    frame(
        &mut cv,
        top,
        bottom,
        &vec![(t.name.clone(), bold())],
        &right,
    );
    cv
}

fn read_block(cv: &mut Canvas, r: &Record, opts: &Options) {
    let width = cv.width();
    let w = width.saturating_sub(X0 + 2 + 13).max(10);
    let len = r.seq.len();
    if len > 0 {
        ruler(cv, len, w);
        let y = cv.row();
        cv.put(y, 2, "SEQ", bold());
        if len <= w {
            for (i, b) in r.seq.iter().enumerate() {
                cv.put(y, X0 + i, &char::from(*b).to_string(), fg(Color::Blue));
            }
        } else {
            let k = (w - 16) / 2;
            let x = cv.put(
                y,
                X0,
                &String::from_utf8_lossy(&r.seq[..k]),
                fg(Color::Blue),
            );
            cv.put(
                y,
                x,
                &format!(" … {} bp … ", thousands((len - 2 * k) as u64)),
                dim(faint()),
            );
            cv.put(
                y,
                X0 + w - k,
                &String::from_utf8_lossy(&r.seq[len - k..]),
                fg(Color::Blue),
            );
        }
        cv.put(
            y,
            X0 + w.min(len) + 2,
            &format!("{} bp", thousands(len as u64)),
            faint(),
        );
        if !r.qual.is_empty() {
            let y = cv.row();
            cv.put(y, 2, "QUAL", faint());
            let (median, top) = qual_stats(&r.qual);
            for (j, (a, b)) in bins(r.qual.len(), w).enumerate() {
                let q = summarize(&r.qual[a..b]);
                cv.put(y, X0 + j, spark(q, top), qual_style(q, median));
            }
            cv.put(
                y,
                X0 + w.min(len) + 2,
                &format!("median Q{median:.0}"),
                faint(),
            );
        }
        mod_strips(cv, r, w, opts);
    }
    tags(cv, r, opts);
}

fn ruler(cv: &mut Canvas, len: usize, w: usize) {
    let (labels, ticks) = (cv.row(), cv.row());
    cv.put(labels, 2, "cycle", faint());
    let cols = w.min(len);
    cv.put(ticks, X0, &"─".repeat(cols), faint());
    // Lengths and widths are far below 2^52.
    #[allow(clippy::cast_precision_loss)]
    let step = if len <= w {
        10
    } else {
        tick_step(len as f64 / w as f64, 9)
    };
    let step = usize::try_from(step).unwrap_or(10).max(1);
    let label = |q: usize| {
        if q <= 1 {
            "1".to_string()
        } else if len <= w {
            q.to_string()
        } else {
            compact(q as u64)
        }
    };
    let last = label(len);
    let last_start = (X0 + cols).saturating_sub(last.width()).max(X0);
    let mut q = 0;
    let mut free = X0;
    while q <= len {
        let c = X0 + (q.saturating_sub(1) * cols / len.max(1)).min(cols - 1);
        cv.put(ticks, c, if q == 0 { "└" } else { "┴" }, faint());
        let text = label(q);
        let start = c.saturating_sub(text.width() / 2).max(X0);
        if start >= free && start + text.width() < last_start {
            free = cv.put(labels, start, &text, faint()) + 1;
        }
        q += step;
    }
    cv.put(ticks, X0 + cols - 1, "┘", faint());
    if last_start >= free {
        cv.put(labels, last_start, &last, faint());
    }
}

fn mod_strips(cv: &mut Canvas, r: &Record, w: usize, opts: &Options) {
    let len = r.seq.len();
    let tracks = match mods::tracks(r, opts.mods.as_deref()) {
        Ok(tracks) => tracks,
        Err(mods::Dropped::LengthMismatch) => {
            let y = cv.row();
            cv.put(y, 2, "mods dropped: MN does not match SEQ", faint());
            return;
        }
    };
    let cols = w.min(len);
    for track in tracks {
        let y = cv.row();
        cv.put(y, 2, &track.label, faint());
        let mut per: std::collections::BTreeMap<usize, Vec<f64>> =
            std::collections::BTreeMap::new();
        for &(index, prob) in &track.calls {
            per.entry(index * cols / len.max(1)).or_default().push(prob);
        }
        for (c, prob) in mean_map(per) {
            let color = if prob >= opts.mod_threshold {
                Color::Red
            } else {
                Color::Blue
            };
            cv.put(y, X0 + c, spark(prob, 1.0), fg(color));
        }
        let high = track
            .calls
            .iter()
            .filter(|(_, p)| *p >= opts.mod_threshold)
            .count();
        cv.put(
            y,
            X0 + cols + 2,
            &format!("{high}/{} ≥ {}", track.calls.len(), opts.mod_threshold),
            faint(),
        );
    }
}

pub fn clip_label(label: &str, room: usize) -> String {
    if label.width() <= room {
        label.to_string()
    } else {
        format!(
            "{}…",
            label
                .chars()
                .take(room.saturating_sub(1))
                .collect::<String>()
        )
    }
}

/// The sequence tag a quality tag describes, such as CR for CY.
fn owner(opts: &Options, qtag: &str, kind: char) -> Option<String> {
    opts.dictionary()
        .lookup(qtag, kind, &opts.programs)
        .and_then(|e| e.pair.clone())
}

fn tags(cv: &mut Canvas, r: &Record, opts: &Options) {
    let choice = if opts.tags == TagChoice::None {
        TagChoice::All
    } else {
        opts.tags.clone()
    };
    let shown = Options {
        width: opts.width,
        tags: choice,
        programs: opts.programs.clone(),
        mods: opts.mods.clone(),
        mod_threshold: opts.mod_threshold,
        lengths: std::collections::HashMap::new(),
        igv: None,
        snippets: None,
        bases: false,
        at: Vec::new(),
        splice: false,
    }
    .shown_tags(&[r]);
    if shown.is_empty() {
        return;
    }
    divider(cv, "tags");
    let width = cv.width();
    let room = width.saturating_sub(VALUE_X + 2);
    let mut partners: Vec<String> = Vec::new();
    let mut last_group = None;
    for tag in &shown {
        if partners.contains(tag) {
            continue;
        }
        let Some(field) = r.field(tag) else { continue };
        let (label, render) = opts.label(tag, field.kind);
        let y = cv.row();
        cv.put(y, 2, tag, bold());
        cv.put(y, 5, &clip_label(&label, VALUE_X - 7), faint());
        let accent = if label.contains("UMI") {
            crate::glyphs::PURPLE
        } else {
            Color::Green
        };
        if let Some(lines) = values::json_lines(field, render, room) {
            for (i, line) in lines.iter().enumerate() {
                let y = if i == 0 { y } else { cv.row() };
                spans(cv, y, VALUE_X, line);
            }
        } else if render.is_sequence() {
            spans(
                cv,
                y,
                VALUE_X,
                &values::fit(values::seq(&field.value, accent), room),
            );
        } else {
            spans(
                cv,
                y,
                VALUE_X,
                &values::value(field, render, room, Color::Blue),
            );
        }
        let group = opts.group(tag, field.kind);
        if last_group != Some(group) {
            last_group = Some(group);
            crate::view::group_name(cv, y, group);
        }
        if !render.is_sequence() {
            continue;
        }
        let pair = opts
            .dictionary()
            .lookup(tag, field.kind, &opts.programs)
            .and_then(|e| e.pair.clone());
        if let Some(qtag) = pair.filter(|q| shown.contains(q) && !partners.contains(q))
            && let Some(qfield) = r.field(&qtag)
            && owner(opts, &qtag, qfield.kind).is_none_or(|o| o == *tag || !shown.contains(&o))
        {
            let (qlabel, _) = opts.label(&qtag, qfield.kind);
            let y = cv.row();
            cv.put(y, 2, &qtag, faint());
            cv.put(y, 5, &clip_label(&qlabel, VALUE_X - 7), dim(faint()));
            spans(
                cv,
                y,
                VALUE_X,
                &values::fit(values::quals(&qfield.value, room), room),
            );
            partners.push(qtag);
        }
    }
}
