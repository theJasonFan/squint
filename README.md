![Banner for squint](.github/img/squint_banner.svg)

---

[![Install with bioconda](https://img.shields.io/badge/Install%20with-bioconda-brightgreen.svg)](http://bioconda.github.io/recipes/squint/README.html)
[![Anaconda Version](https://anaconda.org/bioconda/squint/badges/version.svg)](http://bioconda.github.io/recipes/squint/README.html)
[![Build Status](https://github.com/clintval/squint/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/clintval/squint/actions/workflows/ci.yml?query=branch%3Amain)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Language](https://img.shields.io/badge/language-rust-dea588.svg)](https://www.rust-lang.org/)

Draw SAM, BAM and CRAM templates in the terminal, at a glance.

Install with mamba, conda, or run directly with pixi:

```bash
pixi exec -c conda-forge -c bioconda squint --help
```

<details>
<summary>The full <code>squint --help</code></summary>

```console
❯ squint --help
Draw SAM, BAM and CRAM templates in the terminal, at a glance.

squint draws each template, the records that share a read name, in a box:
its reads on a shared reference axis in their true orientations, with
mismatches, insertions, deletions, clips and base qualities, then one row
per record with MAPQ, CIGAR, NM, AS and flags. Records are streamed:
neighbors that share a name are drawn together, and a mate that is not
next to its partner is drawn from the mate fields (RNEXT, PNEXT, MC).

COLORS

  FR     blue, the expected orientation of a proper pair
  RF     yellow, mates facing outward
  FF RR  magenta, mates on the same strand
  inter  cyan, mates on different contigs
  chrX   pink chip; chrY blue; chrM red; other contigs gray
  MAPQ   ○ ◔ ◑ ◕ ● from 0 to 60, red, yellow or green
  NM     green at 0, yellow from 2% of aligned bases, red from 5%
  AS     ▰▰▰▱▱ the score over the read's bases; Δ its lead over XS
  ✓      green for a proper pair; ! red or yellow for integrity problems

Unmapped templates are drawn as cards of bases, qualities and tags. Long
chimeric reads gain a read axis that places each alignment along the read.

Reads grouped by UMI, with the MI tag fgbio writes, are drawn a source
molecule at a time: each duplex strand with its depth, the consensus the
family supports, and every mismatch marked as carried by both strands, one
strand or a minority of reads.

EXAMPLES

  squint 'in.bam'
  squint 'in.bam' 'chr7:55,200,000-55,202,000'
  samtools view -h 'in.bam' 'chr7:55191700-55192000' | squint
  squint --oneline 'in.bam' | less -R
  squint --tags=CB,RX 'unmapped.bam'

Usage: squint [OPTIONS] [INPUT] [REGION]...

Arguments:
  [INPUT]
          SAM, BAM or CRAM, or - for standard input. The format is detected.
          
          [default: -]

  [REGION]...
          Regions of an indexed BAM or CRAM, such as chr7 or chr7:55,200,000-55,202,000.
          
          Each template with a record in a region is drawn whole: its mate,
          supplementary alignments and placed unmapped mate are fetched from the
          index wherever they are.

Options:
      --region <REGION>
          A region, as for REGION; repeat it for more.

  -r, --reference <FASTA>
          Indexed FASTA that CRAM records were compressed against.

      --oneline
          One line per template instead of a box.

      --tags[=<TAG>]
          Show tags: --tags for every tag, --tags=CB,RX for only those.
          
          Asking for a tag also brings in its family, such as CY for CB and ML for MM.
          Unmapped templates always show their tags. A JSON value too wide for its
          line spreads over up to 40 indented lines; set SQUINT_JSON_LINES to change
          that limit, or to 1 to keep it on one clipped line.

      --no-tags
          Show no tags, overriding an earlier --tags

  -w, --width <COLUMNS>
          Width in columns; the terminal width up to 120 by default, or 100 when piped.

      --color <WHEN>
          When to color the output; auto honors NO_COLOR.
          
          [default: auto]
          [possible values: auto, always, never]

      --svg[=<MODE>]
          Draw everything as one SVG image, styled like a terminal window.
          
          In a terminal that shows images, such as iTerm2, WezTerm, Kitty, Ghostty
          or VS Code, it appears inline instead, one image per drawing; redirect to
          save the SVG markup.
          
            auto    inline in such a terminal, markup otherwise
            markup  SVG markup, even in a terminal
            inline  inline images, even when piped
          
          For example: squint --svg 'in.bam' > 'in.svg'

      --bases
          Draw each read base by base below the overview, wrapped to the width.
          
          Matching bases are dim, mismatches take IGV's colors, deletions are red,
          insertions are spelled out above the read and soft clips are lowercase.

      --at <LOCUS>
          Mark a reference position, such as chr7:55,201,000, through each drawing and
          list every record's base there with its quality. Repeat for more positions.

      --no-bases
          Draw no bases section, overriding an earlier --bases

      --splice
          Draw splice junctions, CIGAR N skips of 50 bp or more, as pink dots.
          
          For spliced alignments, such as from minimap2 -x splice. The overview
          writes each junction's length in its dots, --bases dots each skipped
          base and --oneline draws junctions pink. Shorter skips keep the dim dashes.

      --links <WHEN>
          Link each locus to IGV desktop.
          
          A link loads the input file into IGV, alongside any open tracks, and jumps
          to the locus. For standard input, the file comes from the last
          samtools view in the header; IGV cannot load SAM text, a pipe or a BAM
          without an index. Links also load a small indexed BAM of just the records
          they open, as a track with their read name or MI, kept a day in the
          user's cache; set SQUINT_SNIPPETS=off to write none. When the
          header's chr1 length or @SQ AS value matches hg38, hg19, hg18, mm39, mm10
          or rn6, links also switch IGV to that genome unless it is already open.
          
          When igvlink handles igv:// links here, links are igv:// and start IGV if
          it is closed; otherwise they need IGV running with its batch port (60151)
          on. Set SQUINT_IGV=igvlink or SQUINT_IGV=http to choose, such as on a
          remote server whose links you click on a laptop running igvlink.
          
            auto    when writing to a terminal
            always  even when piped
            never   no links
          
          [default: auto]

  -n, --limit <N>
          Draw at most this many templates.

      --mods <MOD>
          Only these base modifications, comma separated, such as --mods=5mC,5hmC.
          
          Names are 5mC, 5hmC, 5fC, 5caC, 4mC, 6mA, 8oxoG, 5hmU, 5fU, 5caU, inosine,
          pseU and xao. The MM tag's own code works too, such as m for 5mC or 21839
          for 4mC, and a code with no name is drawn as written.

      --mod-threshold <P>
          Modification probability, from 0 to 1, at or above which a call is drawn red.
          
          [default: 0.5]

      --completions <SHELL>
          Print a completion script for this shell and exit.
          
          For zsh: squint --completions zsh > ~/.zfunc/_squint
          
          [possible values: bash, elvish, fish, powershell, zsh]

  -h, --help
          Print help (see a summary with '-h')

  -V, --version
          Print version

MIT License 2026 · Clint Valentine
```

</details>

## Quick Start

Draw every template in a file, or pipe records in from `samtools`:

```bash
squint 'in.bam'
samtools view -h 'in.bam' | squint
```

Query regions of an indexed BAM or CRAM like `samtools`, and each template is drawn whole, with its mate and supplementary alignments fetched from the index wherever they are:

```bash
squint 'in.bam' 'chr7:55,200,000-55,202,000'
squint --reference 'ref.fa' 'in.cram' 'chr7:55,201,000'
```

Install completions for your shell with `squint --completions zsh`, or bash, fish, elvish or powershell.

## Drawings as Images

Add `--svg` to any command and squint draws its output as one SVG image, styled like a terminal window.
Redirect it to a file to put a drawing in a README, a pull request or a paper:

```bash
squint --svg 'in.bam' 'chr7:55,201,000' > 'egfr.svg'
```

In a terminal that shows images, such as iTerm2, WezTerm, Kitty, Ghostty or VS Code, the same command previews the drawings inline as images, one per card, much like `imgcat`.
Use `--svg=markup` to write the SVG to a terminal anyway, and `--svg=inline` to send the images even when piped.
Inside tmux, inline images need `set -g allow-passthrough on`.

Text is drawn as outlines of [Fira Code](https://github.com/tonsky/FiraCode), which is built into squint, so an image looks the same in every browser and viewer, and squint makes it offline on a machine with no fonts installed.
Each image follows the viewer's color scheme, light or dark, and keeps the dark theme in viewers that ignore it.

## Examples

The examples use public HG002 alignments from Genome in a Bottle:

```bash
GIAB='https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son'
ILLUMINA="$GIAB/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam"
HIFI="$GIAB/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam"
```

### A Read Pair in EGFR

Sort a region by name so mates arrive together, then draw one template.

```bash
samtools view -b "$ILLUMINA" 'chr7:55200000-55202000' | samtools sort -n -o 'egfr.bam'
samtools view -h 'egfr.bam' | grep -e '^@' -e 'HISEQ1:18:H8VC6ADXX:2:2115:3366:92529' | squint
```

<img src=".github/img/egfr-pair.svg" width="100%" alt="An Illumina read pair in EGFR on a shared chr7 axis, R1 forward and R2 reverse, overlapping by 110 bp, with a mismatch both mates share, two more in R2 and quality strips under each read.">

The bracket over the reads marks where R1 and R2 overlap.

Mismatched bases take IGV's colors, and each quality strip dips yellow below Q20 and red below Q10.

### Base by Base

Add `--bases` to draw every read base by base below the overview, wrapped to the width, and `--at` to mark one position and list each read's base there.

```bash
samtools view -h 'egfr.bam' | grep -e '^@' -e 'HISEQ1:18:H8VC6ADXX:2:2115:3366:92529' | squint --bases --at 'chr7:55,201,000'
```

<img src=".github/img/egfr-bases.svg" width="100%" alt="The EGFR read pair with a bases section: each read's bases at their reference positions, matching bases dim, the shared A and R2's two other mismatches in color, and a quality strip under each read, wrapped into three blocks.">

Matching bases are dim, so mismatches stand out; deletions are red, insertions are spelled out above the read and soft clips are lowercase.

### One Line per Template

Scan many templates at once with `--oneline`, where upper half blocks are R1 and lower half blocks are R2.

```bash
squint --oneline -n 8 'egfr.bam'
```

<img src=".github/img/oneline.svg" width="100%" alt="Eight read pairs, one per line, with R1 as upper half blocks and R2 as lower half blocks joined by a line, each with its MAPQ and locus.">

A mate outside the fetched region is drawn faint, from the mate fields of the record that is present.

### A Long Read Split Between Two Chromosomes

A HiFi read aligned to chr7 with its last 7 kb on chrX, both parts at MAPQ 60.

```bash
read='m84039_230928_213653_s3/134873676/ccs'
{ samtools view -h "$HIFI" 'chr7:54954629-54954630'; samtools view "$HIFI" 'chrX:64405403-64405404'; } | grep -e '^@' -e "$read" | squint --tags
```

<img src=".github/img/split.svg" width="100%" alt="A PacBio HiFi read on a broken axis, aligned to chr7 and then chrX, with a junction bracket, 5mC strips, a read axis, the junction between its two parts and every tag of both records, grouped.">

The read axis places each alignment where it falls along the read, in the order it was sequenced.

The junctions list where one part leaves the reference and the next begins, and any bases between them.

With `--tags` alone, every tag is listed by group, with barcode qualities as strips and long arrays as sparklines.

### Methylation on a HiFi Read

A 30 kb HiFi read across the EGFR promoter, with its 5mC calls and phasing tags.

```bash
samtools view -h "$HIFI" 'chr7:55019000-55019100' \
    | grep -e '^@' -e 'm84039_230928_213653_s3/220989191/ccs' \
    | squint --tags=MM,np,rq,HP,PS
```

<img src=".github/img/hifi-5mc.svg" width="100%" alt="A 30 kb HiFi read on chr7 with quality, divergence and 5mC strips, then its MM, ML, pass, accuracy and phasing tags in groups.">

### A Duplex UMI Family

Reads grouped by UMI with fgbio `GroupReadsByUmi` are drawn one molecule at a time.

```bash
squint 'grouped.bam'
```

<img src=".github/img/duplex-family.svg" width="100%" alt="One duplex molecule over TP53: a quick consensus row, then strand α (A) and strand β (B), each with its depth, reads and base qualities, three variants that both strands carry marked in green, a change that only strand α carries masked as N in the quick consensus, and a table of each mismatch with its read counts per strand.">

The quick cons row is not a consensus read from the file but squint's own call: it keeps what both strands agree on and masks one-strand changes as N. The duplex strands fgbio writes as `/A` and `/B` in MI are labeled α and β.

Each mismatch is marked as on both strands, on one strand, or on a minority of reads.

With `--oneline`, each family takes one line with its size per strand and its mismatches.

```bash
squint --oneline 'grouped.bam'
```

<img src=".github/img/duplex-oneline.svg" width="100%" alt="Sixteen UMI families over TP53, one per line, each with its kind, its size per strand, strand α as upper half blocks and strand β as lower half blocks, the variants it backs as colored letters, and its mismatches counted by verdict.">


### A Long Read Across Three Chromosomes

A HiFi read whose parts align to chr7, chr8 and chr1, each at MAPQ 60.

```bash
read='m84039_230928_213653_s3/187503043/ccs'
{
    samtools view -h "$HIFI" 'chr7:50654723-50654724'
    samtools view "$HIFI" 'chr8:436291-436292'
    samtools view "$HIFI" 'chr1:217206192-217206193'
} | grep -e '^@' -e "$read" | squint
```

<img src=".github/img/jumps.svg" width="100%" alt="A PacBio HiFi read on an axis broken into chr7, chr8 and chr1 panels, with junction brackets, 5mC strips, a read axis placing each part along the read and the two junctions between them.">

## Development and Testing

See the [contributing guide](./CONTRIBUTING.md) for more information.

## License

squint is under the [MIT License](LICENSE).
It bundles Fira Code, under the [SIL Open Font License 1.1](assets/fonts/OFL.txt), to draw text in images.
