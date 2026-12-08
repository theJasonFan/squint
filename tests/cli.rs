//! The real binary on small SAM and BAM files.
//!
//! Drawings are compared with golden files in `tests/golden`; run with
//! `UPDATE_GOLDEN=1` to rewrite them after an intended change.
#![allow(clippy::format_collect)]

use std::fs::{self, File};
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};
use pretty_assertions::assert_eq;
use rstest::rstest;
use tempfile::TempDir;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

fn squint() -> Command {
    let mut cmd = Command::cargo_bin("squint").unwrap();
    cmd.env_remove("NO_COLOR");
    cmd
}

fn draw(args: &[&str]) -> String {
    let output = squint()
        .args(args)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    String::from_utf8(output).unwrap()
}

fn golden(name: &str, actual: &str) {
    golden_file(&format!("{name}.txt"), actual);
}

fn golden_file(file: &str, actual: &str) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/golden")
        .join(file);
    if std::env::var_os("UPDATE_GOLDEN").is_some() {
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, actual).unwrap();
    }
    let expected = fs::read_to_string(&path)
        .unwrap_or_else(|_| panic!("missing {}; run with UPDATE_GOLDEN=1", path.display()));
    assert_eq!(actual, expected);
}

#[rstest]
#[case("pair-overlap")]
#[case("split-read")]
#[case("lone-mate")]
#[case("rf-spliced-dup")]
#[case("long-chimera")]
#[case("unmux-unmapped")]
#[case("hifi-unmapped")]
#[case("ont-mods-unmapped")]
#[case("broken-pair")]
#[case("duplex-tp53")]
fn draws_each_fixture(#[case] name: &str) {
    let path = data(&format!("{name}.sam"));
    let out = draw(&["--width", "100", "--color", "never", path.to_str().unwrap()]);
    golden(name, &out);
}

#[test]
fn a_panel_wider_than_its_region_has_no_holes() {
    let path = data("broken-pair.sam");
    let out = draw(&["--width", "120", "--color", "never", path.to_str().unwrap()]);
    golden("broken-pair-wide", &out);
}

#[test]
fn draws_every_tag_on_request() {
    let path = data("pair-overlap.sam");
    let out = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        "--tags",
        path.to_str().unwrap(),
    ]);
    golden("pair-overlap-all-tags", &out);
}

#[test]
fn a_requested_tag_brings_its_quality_tag() {
    let path = data("unmux-unmapped.sam");
    let out = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        "--tags=CB",
        path.to_str().unwrap(),
    ]);
    assert!(out.contains("│ CB "), "{out}");
    assert!(out.contains("│ CY "), "{out}");
    assert!(!out.contains("│ RX "), "{out}");
}

#[test]
fn a_quality_tag_is_drawn_once_under_the_bases_it_describes() {
    let input = "@PG\tID:unmux\tPN:unmux\n\
        q\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tCB:Z:AAAACCCC\tCR:Z:AAAACCCG\tCY:Z:EEEEEEE#\n";
    let out = squint()
        .args(["-w", "100", "--color", "never", "--tags"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert_eq!(out.matches("│ CY ").count(), 1, "{out}");
    let rows: Vec<&str> = out.lines().filter(|l| l.contains("│ C")).collect();
    let cr = rows.iter().position(|l| l.contains("│ CR ")).unwrap();
    assert!(rows[cr + 1].contains("│ CY "), "{out}");
}

#[test]
fn grouped_reads_are_drawn_as_families() {
    let path = data("grouped.sam");
    let out = draw(&["-w", "100", "--color", "never", path.to_str().unwrap()]);
    golden("grouped-mi", &out);
    assert!(
        out.contains("T>G  α 6/6  β 4/4         both strands"),
        "{out}"
    );
    assert!(
        out.contains("A>T  α 0/3  β 2/2         one strand"),
        "{out}"
    );
    assert!(out.contains("T>A  α 1/3  β 0/2         minority"), "{out}");
}

#[test]
fn oneline_draws_a_line_per_family() {
    let path = data("grouped.sam");
    let out = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        "--oneline",
        path.to_str().unwrap(),
    ]);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 5, "{out}");
    assert!(lines[0].starts_with("family"), "{out}");
    assert!(lines[1].chars().all(|c| c == '┈'), "{out}");
    assert!(lines[2].contains("duplex     3·2"), "{out}");
    assert!(lines[2].contains("1·1·1  chr7:1,000"), "{out}");
    assert!(
        lines[4].starts_with("alts: both strands · one strand · minority"),
        "{out}"
    );
}

#[test]
fn family_names_and_places_link_to_igv() {
    let path = data("grouped.sam");
    let home = tempfile::tempdir().unwrap();
    let out = squint()
        .env("HOME", home.path())
        .env("XDG_CONFIG_HOME", home.path().join(".config"))
        .env("XDG_CACHE_HOME", home.path().join(".cache"))
        .env("SQUINT_IGV", "http")
        .args([
            "--links",
            "always",
            "--color",
            "never",
            "--oneline",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    let line = out.lines().find(|l| l.contains("MI 7")).expect(&out);
    let prefix = "\u{1b}]8;;http://localhost:60151/load?file=";
    let file = &line[prefix.len()..line.find("&name=").unwrap()];
    assert!(
        line.starts_with(prefix) && Path::new(file).exists(),
        "{line}"
    );
    let link =
        format!("{prefix}{file}&name=MI%207&genome=hg38&locus=chr7:980-1169&merge=true\u{1b}\\");
    assert!(line.contains(&format!("{link}MI 7")), "{line}");
    assert!(line.contains(&format!("{link}chr7:1,000")), "{line}");
}

#[test]
fn oneline_draws_real_duplex_families() {
    let path = data("duplex-tp53-families.sam");
    let out = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        "--oneline",
        path.to_str().unwrap(),
    ]);
    golden("duplex-tp53-oneline", &out);
}

#[test]
fn at_repeats_and_reaches_families() {
    let path = data("duplex-tp53.sam");
    let out = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        "--at",
        "chr17:7,674,215",
        "--at",
        "chr17:7674089",
        path.to_str().unwrap(),
    ]);
    assert_eq!(out.lines().nth(2).unwrap().matches('▼').count(), 4, "{out}");
    assert!(out.contains("├─ at chr17:7,674,215"), "{out}");
    assert!(out.contains("G>A  α 2/2  β 0/2     one strand"), "{out}");
    assert!(out.contains("A>C  α 2/2  β 2/2     both strands"), "{out}");
}

#[test]
fn oneline_draws_a_line_per_template() {
    let mut input = String::new();
    for name in ["pair-overlap", "split-read", "lone-mate", "rf-spliced-dup"] {
        let text = fs::read_to_string(data(&format!("{name}.sam"))).unwrap();
        input.extend(
            text.lines()
                .filter(|l| !l.starts_with('@'))
                .map(|l| format!("{l}\n")),
        );
    }
    let out = squint()
        .args(["--oneline", "-w", "100", "--color", "never", "-"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    golden("oneline", &String::from_utf8(out).unwrap());
}

#[test]
fn headerless_sam_on_standard_input_is_drawn() {
    let text = fs::read_to_string(data("pair-overlap.sam")).unwrap();
    let body: String = text
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| format!("{l}\n"))
        .collect();
    let out = squint()
        .args(["-w", "100", "--color", "never"])
        .write_stdin(body)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert!(out.contains("39 bp overlap"), "{out}");
}

#[test]
fn bam_input_is_detected() {
    let dir = TempDir::new().unwrap();
    let bam_path = dir.path().join("pair.bam");
    let mut reader = File::open(data("pair-overlap.sam"))
        .map(std::io::BufReader::new)
        .map(sam::io::Reader::new)
        .unwrap();
    let header = reader.read_header().unwrap();
    let mut writer = bam::io::Writer::new(File::create(&bam_path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.finish(&header).unwrap();
    drop(writer);
    let from_bam = draw(&["-w", "100", "--color", "never", bam_path.to_str().unwrap()]);
    let from_sam = draw(&[
        "-w",
        "100",
        "--color",
        "never",
        data("pair-overlap.sam").to_str().unwrap(),
    ]);
    assert_eq!(from_bam, from_sam);
}

#[test]
fn mates_apart_are_drawn_apart_with_phantoms() {
    let text = fs::read_to_string(data("pair-overlap.sam")).unwrap();
    let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('@')).collect();
    let other = "other\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII";
    let input = format!("{}\n{other}\n{}\n", records[0], records[1]);
    let out = squint()
        .args(["-w", "100", "--color", "never"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert_eq!(out.matches("╭─ SRR13948565.1000001").count(), 2, "{out}");
    assert_eq!(out.matches(" mate ").count(), 2, "{out}");
}

#[test]
fn color_follows_the_flag_and_no_color() {
    let path = data("pair-overlap.sam");
    let path = path.to_str().unwrap();
    assert!(draw(&["--color", "always", path]).contains('\u{1b}'));
    assert!(!draw(&["--color", "never", path]).contains('\u{1b}'));
    let out = squint()
        .env("NO_COLOR", "1")
        .arg(path)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    assert!(!String::from_utf8(out).unwrap().contains('\u{1b}'));
}

#[test]
fn limit_stops_early() {
    let mut input = String::new();
    for name in ["pair-overlap", "lone-mate"] {
        input.push_str(&fs::read_to_string(data(&format!("{name}.sam"))).unwrap());
    }
    let out = squint()
        .args(["-n", "1", "--color", "never", "-"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    assert_eq!(String::from_utf8(out).unwrap().matches("╭─ SRR").count(), 1);
}

#[test]
fn svg_gathers_every_template_into_one_document_when_piped() {
    let mut input = String::new();
    for name in ["pair-overlap", "lone-mate"] {
        input.push_str(&fs::read_to_string(data(&format!("{name}.sam"))).unwrap());
    }
    let out = squint()
        .args(["--svg", "-"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert!(out.starts_with("<svg "));
    assert!(out.ends_with("</svg>\n"));
    assert_eq!(out.matches("<svg ").count(), 1);
    assert!(!out.contains('\u{1b}'));
    let single = draw(&["--svg", data("pair-overlap.sam").to_str().unwrap()]);
    assert!(out.len() > single.len() + 1000);
}

/// The drawing as a dark viewer shows it, without its stylesheet, and as a light
/// viewer shows it, with its light rules always on.
fn themes(svg: &str) -> (String, String) {
    let open = "<style>@media (prefers-color-scheme: light){";
    let start = svg
        .find(open)
        .expect("an SVG drawing has a light stylesheet");
    let end = start + svg[start..].find("}</style>\n").unwrap();
    let dark = format!("{}{}", &svg[..start], &svg[end + "}</style>\n".len()..]);
    let light = format!(
        "{}<style>{}</style>\n{}",
        &svg[..start],
        &svg[start + open.len()..end],
        &svg[end + "}</style>\n".len()..]
    );
    (dark, light)
}

#[rstest]
#[case("pair-overlap", &[])]
#[case("rf-spliced-dup", &[])]
#[case("long-chimera", &[])]
#[case("unmux-unmapped", &[])]
#[case("duplex-tp53", &[])]
#[case("duplex-tp53-families", &["--oneline"])]
fn svg_drawings_match_their_dark_and_light_goldens(#[case] name: &str, #[case] args: &[&str]) {
    let path = data(&format!("{name}.sam"));
    let mut all = vec!["--svg=markup", "--width", "100"];
    all.extend_from_slice(args);
    all.push(path.to_str().unwrap());
    let (dark, light) = themes(&draw(&all));
    let name = if args.is_empty() {
        name.to_string()
    } else {
        format!("{name}-oneline")
    };
    golden_file(&format!("svg/{name}-dark.svg"), &dark);
    golden_file(&format!("svg/{name}-light.svg"), &light);
}

#[rstest]
#[case(&[], "\u{1b}]1337;File=inline=1;")]
#[case(&[("KITTY_WINDOW_ID", "1")], "\u{1b}_Gf=100,a=T,")]
fn svg_inline_writes_an_image_escape(#[case] env: &[(&str, &str)], #[case] start: &str) {
    let path = data("pair-overlap.sam");
    let mut cmd = squint();
    for var in [
        "TERM",
        "TERM_PROGRAM",
        "LC_TERMINAL",
        "KITTY_WINDOW_ID",
        "TMUX",
    ] {
        cmd.env_remove(var);
    }
    let out = cmd
        .envs(env.iter().copied())
        .args(["--svg=inline", path.to_str().unwrap()])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    assert!(String::from_utf8(out).unwrap().starts_with(start));
}

#[test]
fn templates_are_separated_by_a_blank_line() {
    let mut input = String::new();
    for name in ["pair-overlap", "lone-mate"] {
        input.push_str(&fs::read_to_string(data(&format!("{name}.sam"))).unwrap());
    }
    let out = squint()
        .args(["--color", "never", "-"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert!(out.contains("╯\n\n╭─ SRR"));
    assert!(!out.starts_with('\n'));
}

/// A read with a 60 bp junction and a 20 bp skip, drawn with `args`.
fn spliced(args: &[&str]) -> String {
    let seq = "ACGT".repeat(8);
    let qual = "I".repeat(32);
    let input = format!("s\t0\tchr1\t100\t60\t10M60N12M20N10M\t*\t0\t0\t{seq}\t{qual}\n");
    let out = squint()
        .args(["-w", "160"])
        .args(args)
        .arg("-")
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    String::from_utf8(out).unwrap()
}

#[test]
fn splice_dots_a_junction_and_dashes_a_short_skip() {
    let out = spliced(&["--color", "never", "--bases", "--splice"]);
    let overview = out.lines().find(|l| l.contains("━")).unwrap();
    assert!(overview.contains("60·"), "{out}");
    assert!(overview.contains("━┄"), "{out}");
    let bases = out.lines().find(|l| l.contains("ACGT")).unwrap();
    assert!(bases.contains(&format!("C{}G", "·".repeat(60))), "{out}");
    assert!(bases.contains(&format!("C{}G", "┄".repeat(20))), "{out}");
}

#[test]
fn without_splice_every_skip_is_dashed() {
    let out = spliced(&["--color", "never", "--bases"]);
    assert!(!out.contains('·'), "{out}");
    let bases = out.lines().find(|l| l.contains("ACGT")).unwrap();
    assert!(bases.contains(&format!("C{}G", "┄".repeat(60))), "{out}");
}

#[rstest]
#[case(&["--oneline", "--color", "always", "--splice"], true)]
#[case(&["--oneline", "--color", "always"], false)]
fn oneline_draws_a_junction_pink_only_with_splice(#[case] args: &[&str], #[case] pink: bool) {
    let out = spliced(args);
    assert!(out.contains('▔'), "{out}");
    assert_eq!(
        out.matches("38;5;211m▔").count(),
        usize::from(pink),
        "{out}"
    );
}

#[test]
fn arrowheads_survive_clips_and_mismatches() {
    let seq = "ACGT".repeat(15);
    let qual = "I".repeat(60);
    let input = format!(
        "f\t0\tchr1\t100\t60\t40M20S\t*\t0\t0\t{seq}\t{qual}\tMD:Z:39G0\n\
         r\t16\tchr1\t100\t60\t20S40M\t*\t0\t0\t{seq}\t{qual}\tMD:Z:0T39\n"
    );
    let out = squint()
        .args(["--color", "never", "-w", "80", "-"])
        .write_stdin(input)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert!(out.contains("━▶╌"), "{out}");
    assert!(out.contains("╌◀━"), "{out}");
}

#[test]
fn links_load_a_snippet_of_input_igv_cannot_load() {
    let path = data("pair-overlap.sam");
    let home = tempfile::tempdir().unwrap();
    let out = squint()
        .env("HOME", home.path())
        .env("XDG_CONFIG_HOME", home.path().join(".config"))
        .env("XDG_CACHE_HOME", home.path().join(".cache"))
        .env_remove("SQUINT_IGV")
        .args([
            "--links",
            "always",
            "--color",
            "never",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    let prefix = "\u{1b}]8;;http://localhost:60151/load?file=";
    let start = out.find(prefix).expect(&out) + prefix.len();
    let file = &out[start..start + out[start..].find('&').unwrap()];
    let file = Path::new(file);
    assert_eq!(file.extension().and_then(|e| e.to_str()), Some("bam"));
    assert!(file.starts_with(home.path()), "{}", file.display());
    assert!(file.exists() && file.with_extension("bam.csi").exists());
    assert!(out[start..].starts_with(&format!("{}&name=", file.display())));
    assert!(out[start..].contains("&locus=chr7:55191680-"));
    assert!(out.contains("\u{1b}]8;;\u{1b}\\"));
}

#[test]
fn snippets_can_be_turned_off() {
    let path = data("pair-overlap.sam");
    let home = tempfile::tempdir().unwrap();
    let out = squint()
        .env("HOME", home.path())
        .env("XDG_CACHE_HOME", home.path().join(".cache"))
        .env("SQUINT_IGV", "http")
        .env("SQUINT_SNIPPETS", "off")
        .args([
            "--links",
            "always",
            "--color",
            "never",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    assert!(
        out.contains("\u{1b}]8;;http://localhost:60151/goto?locus=chr7:55191680-"),
        "{out}"
    );
    assert!(!out.contains("load?file="), "{out}");
    assert!(!home.path().join("Library").exists() && !home.path().join(".cache").exists());
}

#[test]
fn every_position_links_to_igv() {
    let path = data("long-chimera.sam");
    let home = tempfile::tempdir().unwrap();
    let out = squint()
        .env("HOME", home.path())
        .env("SQUINT_IGV", "http")
        .env("SQUINT_SNIPPETS", "off")
        .args([
            "--links",
            "always",
            "--color",
            "never",
            "-w",
            "100",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    let junction = out
        .lines()
        .find(|l| l.contains("inter-chromosomal"))
        .expect(&out);
    for (locus, text) in [
        ("chr1:12018137-12018177", "chr1:12,018,157"),
        ("chr4:88126007-88126047", "chr4:88,126,027"),
    ] {
        let link =
            format!("\u{1b}]8;;http://localhost:60151/goto?locus={locus}\u{1b}\\{text}\u{1b}]8;;");
        assert!(junction.contains(&link), "{junction}");
    }
}

#[test]
fn links_load_an_indexed_input_beside_a_snippet() {
    let path = data("indexed/reads.bam");
    let home = tempfile::tempdir().unwrap();
    let out = squint()
        .env("HOME", home.path())
        .env("XDG_CACHE_HOME", home.path().join(".cache"))
        .env("SQUINT_IGV", "http")
        .args([
            "--links",
            "always",
            "--color",
            "never",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    let file = fs::canonicalize(&path).unwrap();
    let start = out
        .find(&format!("load?file={},", file.display()))
        .expect(&out);
    let link = &out[start..start + out[start..].find('\u{1b}').unwrap()];
    let snippet = &link[link.find(',').unwrap() + 1..link.find("&name=").unwrap()];
    assert!(Path::new(snippet).starts_with(home.path()), "{link}");
    assert!(link.contains("&name=reads.bam,"), "{link}");
}

fn links(home: &Path, var: Option<&str>) -> String {
    let mut cmd = squint();
    cmd.env("HOME", home)
        .env("XDG_CONFIG_HOME", home.join(".config"))
        .env("XDG_CACHE_HOME", home.join(".cache"))
        .env_remove("SQUINT_IGV");
    if let Some(var) = var {
        cmd.env("SQUINT_IGV", var);
    }
    let path = data("pair-overlap.sam");
    let out = cmd
        .args([
            "--links",
            "always",
            "--color",
            "never",
            path.to_str().unwrap(),
        ])
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    String::from_utf8(out).unwrap()
}

#[test]
fn links_go_through_igvlink_when_it_handles_igv_links() {
    let home = tempfile::tempdir().unwrap();
    if cfg!(target_os = "macos") {
        fs::create_dir_all(home.path().join("Applications/igvlink.app")).unwrap();
    } else {
        let config = home.path().join(".config");
        fs::create_dir_all(&config).unwrap();
        fs::write(
            config.join("mimeapps.list"),
            "[Default Applications]\nx-scheme-handler/igv=igvlink.desktop\n",
        )
        .unwrap();
    }
    if cfg!(unix) {
        assert!(links(home.path(), None).contains("\u{1b}]8;;igv://load?file="));
    }
    assert!(
        links(home.path(), Some("http")).contains("\u{1b}]8;;http://localhost:60151/load?file=")
    );
}

#[test]
fn squint_igv_picks_igvlink_links_without_igvlink_here() {
    let home = tempfile::tempdir().unwrap();
    assert!(links(home.path(), Some("igvlink")).contains("\u{1b}]8;;igv://load?file="));
    assert!(links(home.path(), Some("IGVLINK")).contains("\u{1b}]8;;igv://load?file="));
}

#[test]
fn bases_wrap_each_read_base_by_base() {
    let path = data("pair-overlap.sam");
    let out = draw(&["--bases", "-w", "100", path.to_str().unwrap()]);
    golden("pair-overlap-bases", &out);
    assert!(out.contains("├─ bases"));
    assert!(out.contains("▾C"));
    assert!(out.contains("──"));
}

#[test]
fn prints_shell_completions() {
    let out = draw(&["--completions", "zsh"]);
    assert!(out.starts_with("#compdef squint"));
    assert!(out.contains("--bases"));
}

#[test]
fn at_marks_a_position_and_lists_each_base() {
    let path = data("pair-overlap.sam");
    let out = draw(&[
        "--at",
        "chr7:55,191,720",
        "-w",
        "100",
        path.to_str().unwrap(),
    ]);
    assert!(out.contains("├─ at chr7:55,191,720"));
    assert!(out.contains("▼"));
    let bad = squint()
        .args(["--at", "chr7"])
        .assert()
        .failure()
        .get_output()
        .stderr
        .clone();
    assert!(String::from_utf8(bad).unwrap().contains("CONTIG:POSITION"));
}

fn indexed(name: &str) -> String {
    data(&format!("indexed/{name}"))
        .to_str()
        .unwrap()
        .to_string()
}

#[test]
fn regions_fetch_each_template_whole_from_the_index() {
    let bam = indexed("reads.bam");
    let out = draw(&[
        "--oneline",
        "-w",
        "120",
        &bam,
        "chrM:100-120",
        "--region",
        "chrM:200-210",
    ]);
    let far = out.lines().find(|l| l.starts_with("far")).unwrap();
    assert!(
        far.contains("●●"),
        "the far mate is fetched, not drawn from mate fields: {far}"
    );
    let split = out.lines().find(|l| l.starts_with("split")).unwrap();
    assert!(
        split.contains("●●●") && split.contains("chrM:9,000"),
        "{split}"
    );
    assert!(!out.contains("orphan"));
}

#[test]
fn regions_find_a_placed_unmapped_mate() {
    let out = draw(&["-w", "100", &indexed("reads.bam"), "chrM:250-255"]);
    assert!(out.contains("R2      · unmapped"), "{out}");
}

#[test]
fn crams_are_read_whole_and_by_region_with_a_reference() {
    let (cram, fasta) = (indexed("reads.cram"), indexed("ref.fa"));
    let whole = draw(&["--oneline", "-r", &fasta, &cram]);
    // Sorted by position, a whole-file stream meets each mate on its own.
    assert_eq!(whole.lines().count(), 8, "{whole}");
    let region = draw(&["-r", &fasta, &cram, "chrM:200-210"]);
    assert!(region.contains("R1 sup ─▶ chrM:9,000"), "{region}");
}

#[test]
fn regions_need_an_indexed_file() {
    squint()
        .args(["-", "chrM:1-10"])
        .write_stdin("")
        .assert()
        .failure()
        .stderr(predicates::str::contains("indexed BAM or CRAM"));
}

#[test]
fn a_malformed_record_is_an_error() {
    squint()
        .args(["--color", "never", "-"])
        .write_stdin("q\t0\tchr1\t1\n")
        .assert()
        .failure()
        .stderr(predicates::str::contains("11 tab-separated columns"));
}

#[test]
fn a_file_where_a_region_goes_is_explained() {
    let (first, second) = (data("broken-pair.sam"), data("grouped.sam"));
    squint()
        .args([&first, &second])
        .assert()
        .failure()
        .stderr(predicates::str::contains(format!(
            "squint reads one input, and {} looks like a file, not a region",
            second.display()
        )));
}

#[test]
fn rulers_end_in_corners_at_a_contigs_first_base() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("start.sam");
    let (seq, qual) = ("ACGT".repeat(10), "I".repeat(40));
    fs::write(
        &path,
        format!("@SQ\tSN:chrM\tLN:16569\nr1\t0\tchrM\t1\t60\t40M\t*\t0\t0\t{seq}\t{qual}\n"),
    )
    .unwrap();
    let out = squint()
        .args(["--color", "never", "--width", "90", "--bases"])
        .arg(&path)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let out = String::from_utf8(out).unwrap();
    let axes: Vec<&str> = out.lines().filter(|l| l.contains('┴')).collect();
    assert_eq!(axes.len(), 2, "{out}");
    for axis in axes {
        let corner = axis.find('└').expect(axis);
        assert!(
            axis[..corner].trim_start_matches('│').trim().is_empty(),
            "{axis}"
        );
    }
}
