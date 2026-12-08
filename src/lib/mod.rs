//! Draw SAM, BAM and CRAM templates in the terminal.

pub mod bases;
pub mod canvas;
pub mod card;
pub mod checks;
pub mod dictionary;
pub mod family;
pub mod frame;
pub mod glyphs;
pub mod igv;
pub mod image;
pub mod input;
pub mod layout;
pub mod mods;
pub mod oneline;
pub mod record;
pub mod region;
pub mod snippet;
pub mod svg;
pub mod template;
pub mod values;
pub mod view;

use std::io::{self, IsTerminal, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use crate::canvas::Canvas;
use crate::template::{Template, Templates};
pub use crate::view::TagChoice;

/// Columns used when the output is not a terminal.
pub const DEFAULT_WIDTH: usize = 100;
/// Wider terminals are not filled, since drawings stop gaining detail and get harder to scan.
pub const MAX_WIDTH: usize = 120;
/// The narrowest drawing squint attempts.
pub const MIN_WIDTH: usize = 60;

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum When {
    Auto,
    Always,
    Never,
}

/// How `--svg` writes its drawing.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum Svg {
    /// An inline image in a terminal that can show one, otherwise SVG markup.
    Auto,
    /// SVG markup, even in a terminal.
    Markup,
    /// An inline image, even when piped.
    Inline,
}

pub struct Args {
    pub input: PathBuf,
    pub reference: Option<PathBuf>,
    pub oneline: bool,
    pub tags: TagChoice,
    pub width: Option<usize>,
    pub color: When,
    pub limit: Option<usize>,
    pub mods: Option<Vec<String>>,
    pub mod_threshold: f64,
    pub links: When,
    pub bases: bool,
    pub at: Vec<(String, u64)>,
    pub splice: bool,
    /// Regions to query on an indexed BAM or CRAM, completing each template from the index.
    pub regions: Vec<String>,
    /// Draw everything as one SVG instead of text.
    pub svg: Option<Svg>,
}

/// Whether to write ANSI colors, honoring `NO_COLOR` in auto mode.
pub fn use_color(when: When) -> bool {
    match when {
        When::Always => true,
        When::Never => false,
        When::Auto => std::env::var_os("NO_COLOR").is_none() && io::stdout().is_terminal(),
    }
}

/// The drawing width: the flag, then the terminal, then [`DEFAULT_WIDTH`].
pub fn width(requested: Option<usize>) -> usize {
    requested
        .or_else(|| {
            terminal_size::terminal_size_of(io::stdout())
                .map(|(terminal_size::Width(w), _)| usize::from(w).min(MAX_WIDTH))
        })
        .unwrap_or(DEFAULT_WIDTH)
        .max(MIN_WIDTH)
}

pub fn run(args: &Args) -> Result<()> {
    if let Some(file) = args.regions.iter().find(|r| Path::new(r).is_file()) {
        anyhow::bail!(
            "squint reads one input, and {file} looks like a file, not a region; \
             run squint once per file, such as: for f in *.bam; do squint \"$f\"; done"
        );
    }
    let (header, templates): (input::Header, Box<dyn Iterator<Item = Result<Template>>>) =
        if args.regions.is_empty() {
            let input = input::open(&args.input, args.reference.as_deref())?;
            (input.header.clone(), Box::new(Templates::new(input)))
        } else {
            let (mut fetcher, header) =
                region::Fetcher::open(&args.input, args.reference.as_deref())?;
            let templates = region::templates(&mut fetcher, &args.regions, args.limit)?;
            (header, Box::new(templates.into_iter().map(Ok)))
        };
    let igv = match args.links {
        _ if args.svg.is_some() => None,
        When::Never => None,
        When::Auto if !io::stdout().is_terminal() => None,
        _ => Some(igv::Igv {
            file: igv::source(&args.input, &header.programs_lines),
            genome: igv::genome(&header.lengths, &header.assemblies),
            scheme: igv::Scheme::detect(),
            snippet: None,
        }),
    };
    let snippets = igv
        .as_ref()
        .and_then(|_| snippet::Snippets::new(&header.text))
        .map(std::sync::Arc::new);
    let opts = view::Options {
        width: width(args.width),
        tags: args.tags.clone(),
        programs: header.programs.clone(),
        mods: args.mods.clone(),
        mod_threshold: args.mod_threshold,
        lengths: header.lengths.clone(),
        bases: args.bases,
        at: args.at.clone(),
        splice: args.splice,
        igv,
        snippets,
    };
    let mut output = match args.svg.map(protocol) {
        Some(Some(protocol)) => Output::Inline {
            drawing: Canvas::new(opts.width),
            protocol,
            each: !args.oneline,
        },
        Some(None) => Output::Markup(Canvas::new(opts.width)),
        None => Output::Text(use_color(args.color)),
    };
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    let (templates, families) = family::detect(templates, header.template_coordinate);
    let result = (|| -> Result<()> {
        if args.oneline {
            let header = if families {
                family::header(opts.width)
            } else {
                oneline::header(opts.width)
            };
            output.write(&mut out, &header)?;
        }
        let items: Box<dyn Iterator<Item = Result<family::Item>>> = if args.limit == Some(0) {
            Box::new(std::iter::empty())
        } else if families {
            Box::new(family::Families::new(templates))
        } else {
            Box::new(templates.map(|t| t.map(family::Item::Template)))
        };
        let mut drawn = false;
        for (i, item) in items.enumerate() {
            let item = item?;
            drawn = true;
            if i > 0 && !args.oneline {
                output.gap(&mut out)?;
            }
            let mut canvas = match &item {
                family::Item::Template(t) if args.oneline => oneline::line(t, &opts),
                family::Item::Template(t) => view::template(t, &opts),
                family::Item::Family { id, members } if args.oneline => {
                    family::line(id, members, &opts)
                }
                family::Item::Family { id, members } => family::draw(id, members, &opts),
            };
            if opts.igv.is_some() {
                let records: Vec<&record::Record> = match &item {
                    family::Item::Template(t) => t.records.iter().collect(),
                    family::Item::Family { members, .. } => {
                        members.iter().flat_map(|(_, t)| &t.records).collect()
                    }
                };
                view::link_positions(&mut canvas, &records, &opts);
            }
            output.write(&mut out, &canvas)?;
            output.flush(&mut out, opts.width, false)?;
            if args.limit.is_some_and(|limit| i + 1 >= limit) {
                break;
            }
        }
        if args.oneline && families && drawn {
            output.write(&mut out, &family::legend(opts.width))?;
        }
        output.flush(&mut out, opts.width, true)?;
        if let Output::Markup(drawing) = &output {
            out.write_all(svg::document(drawing, "squint").as_bytes())?;
        }
        out.flush()?;
        Ok(())
    })();
    match result {
        Err(e)
            if e.downcast_ref::<io::Error>()
                .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe) =>
        {
            Ok(())
        }
        other => other.context("could not draw the input"),
    }
}

/// The most rows in one inline image; taller images exceed what terminals will draw.
const INLINE_ROWS: usize = 150;

/// Where drawings go: straight out as text, gathered into one SVG, or out as inline images.
enum Output {
    Text(bool),
    Markup(Canvas),
    /// Images of at most [`INLINE_ROWS`] rows, one per drawing when `each` is set.
    Inline {
        drawing: Canvas,
        protocol: image::Protocol,
        each: bool,
    },
}

impl Output {
    fn write(&mut self, out: &mut impl Write, canvas: &Canvas) -> io::Result<()> {
        match self {
            Output::Text(color) => out.write_all(canvas.render(*color).as_bytes()),
            Output::Markup(drawing) | Output::Inline { drawing, .. } => {
                drawing.append(canvas);
                Ok(())
            }
        }
    }

    /// Write out inline images that are due, or every pending row when `last` is set.
    fn flush(&mut self, out: &mut impl Write, columns: usize, last: bool) -> Result<()> {
        let Output::Inline {
            drawing,
            protocol,
            each,
        } = self
        else {
            return Ok(());
        };
        while drawing.height() >= INLINE_ROWS || (last || *each) && drawing.height() > 0 {
            let rest = drawing.split_off(INLINE_ROWS);
            let png = svg::png(&svg::document(drawing, "squint"), 2.0)?;
            out.write_all(image::escape(&png, columns, *protocol, image::in_tmux()).as_bytes())?;
            *drawing = rest;
        }
        Ok(())
    }

    /// The blank line between two drawings.
    fn gap(&mut self, out: &mut impl Write) -> io::Result<()> {
        match self {
            Output::Text(_) | Output::Inline { .. } => out.write_all(b"\n"),
            Output::Markup(drawing) => {
                drawing.row();
                Ok(())
            }
        }
    }
}

/// The image protocol to show an SVG drawing with, or `None` to write its markup.
fn protocol(mode: Svg) -> Option<image::Protocol> {
    match mode {
        Svg::Markup => None,
        Svg::Auto => io::stdout().is_terminal().then(image::detect).flatten(),
        Svg::Inline => Some(image::detect().unwrap_or(image::Protocol::Iterm)),
    }
}
