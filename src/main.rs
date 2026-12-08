//! Draw SAM, BAM and CRAM templates in the terminal, at a glance.
use std::path::PathBuf;
use std::process;

use anyhow::Error;
use clap::builder::styling::{AnsiColor, Effects, Style, Styles};
use clap::{CommandFactory, FromArgMatches, Parser};
use env_logger::Env;
use log::error;
use mimalloc::MiMalloc;
use squint::{Args, Svg, TagChoice, When, run};

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

pub(crate) const HEADER: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
pub(crate) const USAGE: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
pub(crate) const LITERAL: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
pub(crate) const PLACEHOLDER: Style = AnsiColor::Cyan.on_default();
pub(crate) const ERROR: Style = AnsiColor::Red.on_default().effects(Effects::BOLD);
pub(crate) const VALID: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
pub(crate) const INVALID: Style = AnsiColor::Yellow.on_default().effects(Effects::BOLD);

/// The tool's one-line description at the top of the help: magenta, the same
/// color code as the [`FOOTER`], so the help opens and closes in one color.
pub(crate) const TITLE: Style = AnsiColor::Magenta.on_default();
/// Indented code examples and backtick-wrapped terms in help text.
pub(crate) const CODE: Style = AnsiColor::Yellow.on_default();
/// The license footer at the bottom of the help, shared with the [`TITLE`].
pub(crate) const FOOTER: Style = AnsiColor::Magenta.on_default();
/// The right-hand description column of an indented two-column table.
pub(crate) const FADED: Style = AnsiColor::BrightBlack.on_default();

/// Cargo's color style.
/// [source](https://github.com/crate-ci/clap-cargo/blob/master/src/style.rs)
pub(crate) const CARGO_STYLING: Styles = Styles::styled()
    .header(HEADER)
    .usage(USAGE)
    .literal(LITERAL)
    .placeholder(PLACEHOLDER)
    .error(ERROR)
    .valid(VALID)
    .invalid(INVALID);

/// Draw SAM, BAM and CRAM templates in the terminal, at a glance.
///
/// squint draws each template, the records that share a read name, in a box:
/// its reads on a shared reference axis in their true orientations, with
/// mismatches, insertions, deletions, clips and base qualities, then one row
/// per record with MAPQ, CIGAR, NM, AS and flags. Records are streamed:
/// neighbors that share a name are drawn together, and a mate that is not
/// next to its partner is drawn from the mate fields (RNEXT, PNEXT, MC).
///
/// COLORS
///
///   FR     blue, the expected orientation of a proper pair
///   RF     yellow, mates facing outward
///   FF RR  magenta, mates on the same strand
///   inter  cyan, mates on different contigs
///   chrX   pink chip; chrY blue; chrM red; other contigs gray
///   MAPQ   ○ ◔ ◑ ◕ ● from 0 to 60, red, yellow or green
///   NM     green at 0, yellow from 2% of aligned bases, red from 5%
///   AS     ▰▰▰▱▱ the score over the read's bases; Δ its lead over XS
///   ✓      green for a proper pair; ! red or yellow for integrity problems
///
/// Unmapped templates are drawn as cards of bases, qualities and tags. Long
/// chimeric reads gain a read axis that places each alignment along the read.
///
/// Reads grouped by UMI, with the MI tag fgbio writes, are drawn a source
/// molecule at a time: each duplex strand with its depth, the consensus the
/// family supports, and every mismatch marked as carried by both strands, one
/// strand or a minority of reads.
///
/// EXAMPLES
///
///   squint 'in.bam'
///   squint 'in.bam' 'chr7:55,200,000-55,202,000'
///   samtools view -h 'in.bam' 'chr7:55191700-55192000' | squint
///   squint --oneline 'in.bam' | less -R
///   squint --tags=CB,RX 'unmapped.bam'
#[derive(Debug, Parser)]
#[command(
    author,
    version,
    color = clap::ColorChoice::Always,
    rename_all = "kebab-case",
    verbatim_doc_comment
)]
#[clap(styles = CARGO_STYLING)]
// Each switch is its own flag on the command line.
#[allow(clippy::struct_excessive_bools)]
struct Cli {
    /// SAM, BAM or CRAM, or `-` for standard input. The format is detected.
    #[arg(value_name = "INPUT", default_value = "-", verbatim_doc_comment)]
    input: PathBuf,

    /// Regions of an indexed BAM or CRAM, such as chr7 or chr7:55,200,000-55,202,000.
    ///
    /// Each template with a record in a region is drawn whole: its mate,
    /// supplementary alignments and placed unmapped mate are fetched from the
    /// index wherever they are.
    #[arg(value_name = "REGION", value_hint = clap::ValueHint::Other, verbatim_doc_comment)]
    region: Vec<String>,

    /// A region, as for REGION; repeat it for more.
    #[arg(
        long = "region",
        value_name = "REGION",
        value_hint = clap::ValueHint::Other,
        verbatim_doc_comment
    )]
    regions: Vec<String>,

    /// Indexed FASTA that CRAM records were compressed against.
    #[arg(short = 'r', long, value_name = "FASTA", verbatim_doc_comment)]
    reference: Option<PathBuf>,

    /// One line per template instead of a box.
    #[arg(long, verbatim_doc_comment)]
    oneline: bool,

    #[allow(clippy::doc_markdown)]
    /// Show tags: `--tags` for every tag, `--tags=CB,RX` for only those.
    ///
    /// Asking for a tag also brings in its family, such as CY for CB and ML for MM.
    /// Unmapped templates always show their tags. A JSON value too wide for its
    /// line spreads over up to 40 indented lines; set SQUINT_JSON_LINES to change
    /// that limit, or to 1 to keep it on one clipped line.
    #[arg(
        long,
        value_name = "TAG",
        num_args = 0..=1,
        require_equals = true,
        value_delimiter = ',',
        value_parser = tag,
        overrides_with = "no_tags",
        verbatim_doc_comment
    )]
    tags: Option<Vec<String>>,

    /// Show no tags, overriding an earlier --tags.
    #[arg(long, overrides_with = "tags")]
    no_tags: bool,

    /// Width in columns; the terminal width up to 120 by default, or 100 when piped.
    #[arg(short = 'w', long, value_name = "COLUMNS", verbatim_doc_comment)]
    width: Option<usize>,

    /// When to color the output; auto honors `NO_COLOR`.
    #[arg(
        long,
        value_enum,
        value_name = "WHEN",
        default_value_t = When::Auto,
        verbatim_doc_comment
    )]
    color: When,

    /// Draw everything as one SVG image, styled like a terminal window.
    ///
    /// In a terminal that shows images, such as iTerm2, WezTerm, Kitty, Ghostty
    /// or VS Code, it appears inline instead, one image per drawing; redirect to
    /// save the SVG markup.
    ///
    ///   auto    inline in such a terminal, markup otherwise
    ///   markup  SVG markup, even in a terminal
    ///   inline  inline images, even when piped
    ///
    /// For example: squint --svg 'in.bam' > 'in.svg'
    #[arg(
        long,
        value_enum,
        value_name = "MODE",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "auto",
        hide_possible_values = true,
        verbatim_doc_comment
    )]
    #[allow(clippy::doc_markdown)]
    svg: Option<Svg>,

    /// Draw each read base by base below the overview, wrapped to the width.
    ///
    /// Matching bases are dim, mismatches take IGV's colors, deletions are red,
    /// insertions are spelled out above the read and soft clips are lowercase.
    #[arg(long, overrides_with = "no_bases", verbatim_doc_comment)]
    bases: bool,

    /// Mark a reference position, such as chr7:55,201,000, through each drawing and
    /// list every record's base there with its quality. Repeat for more positions.
    #[arg(long, value_name = "LOCUS", value_parser = locus, verbatim_doc_comment)]
    at: Vec<(String, u64)>,

    /// Draw no bases section, overriding an earlier --bases.
    #[arg(long, overrides_with = "bases")]
    no_bases: bool,

    /// Draw splice junctions, CIGAR N skips of 50 bp or more, as pink dots.
    ///
    /// For spliced alignments, such as from minimap2 -x splice. The overview
    /// writes each junction's length in its dots, --bases dots each skipped
    /// base and --oneline draws junctions pink. Shorter skips keep the dim dashes.
    #[arg(long, verbatim_doc_comment)]
    splice: bool,

    #[allow(clippy::doc_markdown)]
    /// Link each locus to IGV desktop.
    ///
    /// A link loads the input file into IGV, alongside any open tracks, and jumps
    /// to the locus. For standard input, the file comes from the last
    /// `samtools view` in the header; IGV cannot load SAM text, a pipe or a BAM
    /// without an index. Links also load a small indexed BAM of just the records
    /// they open, as a track with their read name or MI, kept a day in the
    /// user's cache; set SQUINT_SNIPPETS=off to write none. When the
    /// header's chr1 length or @SQ AS value matches hg38, hg19, hg18, mm39, mm10
    /// or rn6, links also switch IGV to that genome unless it is already open.
    ///
    /// When igvlink handles igv:// links here, links are igv:// and start IGV if
    /// it is closed; otherwise they need IGV running with its batch port (60151)
    /// on. Set SQUINT_IGV=igvlink or SQUINT_IGV=http to choose, such as on a
    /// remote server whose links you click on a laptop running igvlink.
    ///
    ///   auto    when writing to a terminal
    ///   always  even when piped
    ///   never   no links
    #[arg(
        long,
        value_enum,
        value_name = "WHEN",
        default_value_t = When::Auto,
        hide_possible_values = true,
        verbatim_doc_comment
    )]
    links: When,

    /// Draw at most this many templates.
    #[arg(short = 'n', long, value_name = "N", verbatim_doc_comment)]
    limit: Option<usize>,

    /// Only these base modifications, comma separated, such as --mods=5mC,5hmC.
    ///
    /// Names are 5mC, 5hmC, 5fC, 5caC, 4mC, 6mA, 8oxoG, 5hmU, 5fU, 5caU, inosine,
    /// pseU and xao. The MM tag's own code works too, such as m for 5mC or 21839
    /// for 4mC, and a code with no name is drawn as written.
    #[arg(long, value_name = "MOD", value_delimiter = ',', verbatim_doc_comment)]
    mods: Option<Vec<String>>,

    /// Modification probability, from 0 to 1, at or above which a call is drawn red.
    #[arg(
        long,
        value_name = "P",
        default_value_t = 0.5,
        value_parser = probability,
        verbatim_doc_comment
    )]
    mod_threshold: f64,

    /// Print a completion script for this shell and exit.
    ///
    /// For zsh: squint --completions zsh > ~/.zfunc/_squint
    #[arg(long, value_name = "SHELL", value_enum, verbatim_doc_comment)]
    completions: Option<clap_complete::Shell>,
}

fn locus(text: &str) -> Result<(String, u64), String> {
    let (contig, pos) = text
        .rsplit_once(':')
        .ok_or_else(|| format!("a locus is CONTIG:POSITION, not {text:?}"))?;
    let pos: u64 = pos
        .replace(',', "")
        .parse()
        .map_err(|_| format!("the position in {text:?} is not a number"))?;
    if contig.is_empty() || pos == 0 {
        return Err(format!(
            "a locus is CONTIG:POSITION with a 1-based position, not {text:?}"
        ));
    }
    Ok((contig.to_string(), pos))
}

fn tag(text: &str) -> Result<String, String> {
    let bytes = text.as_bytes();
    let valid =
        bytes.len() == 2 && bytes[0].is_ascii_alphabetic() && bytes[1].is_ascii_alphanumeric();
    if valid {
        Ok(text.to_string())
    } else {
        Err(format!(
            "a SAM tag is a letter then a letter or digit, like CB, not {text:?}"
        ))
    }
}

fn probability(text: &str) -> Result<f64, String> {
    text.parse::<f64>()
        .ok()
        .filter(|p| (0.0..=1.0).contains(p))
        .ok_or_else(|| format!("a probability is a number from 0 to 1, not {text:?}"))
}

/// The ANSI escape that starts `style`, or an empty string when `color` is off
/// (honoring `NO_COLOR`). Its matching reset comes from [`esc_reset`].
fn esc(style: Style, color: bool) -> String {
    if color {
        style.render().to_string()
    } else {
        String::new()
    }
}

/// The reset escape for `style` (a full SGR reset), or empty when `color` is off.
fn esc_reset(style: Style, color: bool) -> String {
    if color {
        style.render_reset().to_string()
    } else {
        String::new()
    }
}

/// Paint the first line of `text` in the [`TITLE`] color (the tool's one-line
/// description), leaving the rest of the text untouched.
fn title_first_line(text: &str, color: bool) -> String {
    let title = esc(TITLE, color);
    let reset = esc_reset(TITLE, color);
    match text.split_once('\n') {
        Some((first, rest)) => format!("{title}{first}{reset}\n{rest}"),
        None => format!("{title}{text}{reset}"),
    }
}

/// Drop the backticks around terms (`` `like this` ``), painting each term with
/// the `code` escape. `after` is the escape that restores the surrounding text's
/// color once a term ends.
fn paint_backtick_terms(text: &str, code: &str, after: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(open) = rest.find('`') {
        out.push_str(&rest[..open]);
        let tail = &rest[open + 1..];
        if let Some(close) = tail.find('`') {
            out.push_str(code);
            out.push_str(&tail[..close]);
            out.push_str(after);
            rest = &tail[close + 1..];
        } else {
            out.push('`');
            rest = tail;
            break;
        }
    }
    out.push_str(rest);
    out
}

/// Split an indented two-column row into (left, gap, right) at the first run of
/// two or more spaces that follows the left-hand term.
fn split_two_column(content: &str) -> Option<(&str, &str, &str)> {
    let bytes = content.as_bytes();
    let mut seen_term = false;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b' ' {
            let start = i;
            while i < bytes.len() && bytes[i] == b' ' {
                i += 1;
            }
            if seen_term && i - start >= 2 {
                return Some((&content[..start], &content[start..i], &content[i..]));
            }
        } else {
            seen_term = true;
            i += 1;
        }
    }
    None
}

/// Style one help string, dropping backticks throughout:
///
/// - indented two-column rows: the left code term in [`CODE`], the right
///   description column in [`FADED`];
/// - indented description continuations (deeper indent, no term): all [`FADED`];
/// - indented single-column examples (a bare command): all [`CODE`];
/// - prose: default color, with backtick terms painted in [`CODE`].
fn style_help_text(text: &str, color: bool) -> String {
    let code = esc(CODE, color);
    let faded = esc(FADED, color);
    let reset = esc_reset(CODE, color);
    text.split_inclusive('\n')
        .map(|line| {
            let (content, newline) = match line.strip_suffix('\n') {
                Some(content) => (content, "\n"),
                None => (line, ""),
            };
            if !content.starts_with("  ") || content.trim().is_empty() {
                return format!("{}{newline}", paint_backtick_terms(content, &code, &reset));
            }
            let indent = content.len() - content.trim_start().len();
            if indent > 2 {
                let painted = paint_backtick_terms(content, &code, &faded);
                format!("{faded}{painted}{reset}{newline}")
            } else if content.trim_start().starts_with(env!("CARGO_PKG_NAME")) {
                let painted = paint_backtick_terms(content, &code, &code);
                format!("{code}{painted}{reset}{newline}")
            } else if let Some((left, gap, right)) = split_two_column(content) {
                let left = paint_backtick_terms(left, &code, &code);
                let right = paint_backtick_terms(right, &code, &faded);
                format!("{code}{left}{reset}{gap}{faded}{right}{reset}{newline}")
            } else {
                let painted = paint_backtick_terms(content, &code, &code);
                format!("{code}{painted}{reset}{newline}")
            }
        })
        .collect()
}

/// Style a command's help: paint the first line of the about text in the
/// [`TITLE`] color, apply [`style_help_text`] to the abouts and every option's
/// help, and add the license footer.
fn decorate_help(cmd: clap::Command, color: bool) -> clap::Command {
    let about = cmd.get_about().map(ToString::to_string);
    let long_about = cmd
        .get_long_about()
        .map(ToString::to_string)
        .or_else(|| about.clone());

    let footer = format!(
        "{}MIT License 2026 · Clint Valentine{}",
        esc(FOOTER, color),
        esc_reset(FOOTER, color),
    );

    let choice = if color {
        clap::ColorChoice::Always
    } else {
        clap::ColorChoice::Never
    };
    let mut cmd = cmd.color(choice);
    if let Some(about) = about {
        cmd = cmd.about(title_first_line(&style_help_text(&about, color), color));
    }
    if let Some(long_about) = long_about {
        cmd = cmd.long_about(title_first_line(
            &style_help_text(&long_about, color),
            color,
        ));
    }
    cmd = cmd
        .next_line_help(true)
        .after_help(footer.clone())
        .after_long_help(footer);
    cmd.mut_args(|mut arg| {
        if let Some(help) = arg.get_help().map(ToString::to_string) {
            arg = arg.help(style_help_text(&help, color));
        }
        if let Some(long_help) = arg.get_long_help().map(ToString::to_string) {
            arg = arg.long_help(style_help_text(&long_help, color));
        }
        arg
    })
}

/// Main binary entrypoint.
#[cfg(not(tarpaulin_include))]
fn main() -> Result<(), Error> {
    let color = std::env::var_os("NO_COLOR").is_none();

    let env = Env::default().default_filter_or("info,usvg=error,simplecss=error");
    let write_style = if color {
        env_logger::WriteStyle::Auto
    } else {
        env_logger::WriteStyle::Never
    };
    env_logger::Builder::from_env(env)
        .write_style(write_style)
        .init();

    // Help text is hand-wrapped, and clap would count the injected ANSI escapes as width.
    let mut cmd = decorate_help(Cli::command().term_width(usize::MAX), color);
    let matches = cmd.get_matches_mut();
    let cli = Cli::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());

    if let Some(shell) = cli.completions {
        clap_complete::generate(shell, &mut Cli::command(), "squint", &mut std::io::stdout());
        process::exit(0);
    }

    let args = Args {
        input: cli.input,
        reference: cli.reference,
        oneline: cli.oneline,
        tags: match cli.tags.filter(|_| !cli.no_tags) {
            None => TagChoice::None,
            Some(tags) if tags.is_empty() => TagChoice::All,
            Some(tags) => TagChoice::Only(tags),
        },
        width: cli.width,
        color: cli.color,
        limit: cli.limit,
        mods: cli.mods,
        mod_threshold: cli.mod_threshold,
        links: cli.links,
        bases: cli.bases && !cli.no_bases,
        at: cli.at,
        splice: cli.splice,
        regions: cli.region.into_iter().chain(cli.regions).collect(),
        svg: cli.svg,
    };

    match run(&args) {
        Ok(()) => process::exit(0),
        Err(e) => {
            error!("{e:#}");
            process::exit(1);
        }
    }
}
