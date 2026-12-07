# smvplot
smvplot is a cmd line python tool to generate IGV-like screenshots.

### Install
Install the package via pip

```
 pip install smvplot
```

### Usage
```
$ smvplot --help
usage: visualize.py [-h] --bam_paths STR --bam_names STR --ref FILE [--exclude_flag INT] [--map_quality INT] [--base_quality INT] [--max_depth_plot INT] [--vaf] [--for_gSmVs] [--vcf FILE] [--bed FILE] [--annotations FILE] [--annotation_names STR] [--prefix PREFIX] [--window N] [--samtoolsbin N] [--tabixbin N] [--plot_dir DIR] [--out_format STR] [--out_filename STR] [--ref_base STR] [--alt_base STR]
                    [--sort_by_variant] [--bam_types STR] [--read_color_by STR] [--read_color_scheme STR] [--shade_variant_by_baseq]
                    [region]

This script generates a png file for each entry in a vcf file, a bed file or a manually specified region.

positional arguments:
  region                syntax either 'chr:start-end' or 'chr:center', use --vcf or --bed for more convenience

optional arguments:
  -h, --help            show this help message and exit
  --bam_paths STR       input list of bam files separated by comma. Maximum 3 BAM files
  --bam_names STR       input list of names separated by comma. Same length as BAM files
  --ref FILE            input reference genome file (fastq format)
  --exclude_flag INT    Exclude the reads with corresponding SAM flags, [default = 3840]
  --map_quality INT     Minimum mapping quality for the reads, [default = 20]
  --base_quality INT    Minimum base quality for the variant, [default = 13]
  --max_depth_plot INT  Maximum read depth used to plot the high coverage region, [default = 500]
  --vaf                 Include the VAF of the central position in the plot title. Requires reference genome
  --for_gSmVs           For the gSmVs workflow used internally in DKFZ, the VAFs are directly sourced from the input VCF.
  --vcf FILE            input vcf file ( as an alternative use --bed )
  --bed FILE            input bed file ( as an alternative use --vcf )
  --annotations FILE    Annotation track in bed format is indexed with a tabix. The fourth column could contain the annotation text for the segments. A comma can separate multiple files.
  --annotation_names STR
                        annotation names separated by comma. Same length as annotation files
  --prefix PREFIX       target directory and file name prefix for generated output files, [default = smvplot]
  --window N            the output file for position X will show the region [X-window,X+window], [default = 100]
  --samtoolsbin N       the path to the samtools binary, [default = samtools]
  --tabixbin N          the path to the tabix binary, [default = tabix]
  --plot_dir DIR        subfolder for the plots
  --out_format STR      Output format of the plot, [default = pdf]
  --out_filename STR    Output filename of the plot, [default = None]
  --ref_base STR        Reference base for the variant entry, [default = ]
  --alt_base STR        Alternate base for the variant entry, [default = ]
  --sort_by_variant     Sort the reads based on the variant base
  --bam_types STR       input list of BAM types (dna, rna, auto) separated by comma. Same length as BAM files or single value applied to all, [default = auto]
  --read_color_by STR   How to color reads: auto (IGV-like: DNA by read strand, RNA by first-of-pair strand), strand, pair, none, [default = auto]
  --read_color_scheme STR
                        Color scheme for reads: igv (pink/blue for strand, green/purple for pair) or grey (monochrome shades), [default = igv]
  --shade_variant_by_baseq
                        Shade each mismatch (variant) base by its base quality: higher quality is drawn darker/more opaque, lower quality fainter. Deletions carry no base quality and are unaffected.
```

### Example plots
On the GIAB samples

1. For a single variant from a single BAM
```
smvplot 
  --bam_paths HG001_merged.mdup.bam \
  --bam_names HG001 \
  --ref GRCh38_decoy_ebv_phiX_alt_hla_chr.fa \
  --plot_dir ~/smvplot_test \
  --prefix giab_HG001 \
  --out_format png
  chr1:3339544
```
![](examples/giab_HG001_chr1_3339544.png)

2. For a single variant from a TRIO (3 BAMs)

```
smvplot \
  --bam_paths HG002_merged.mdup.bam,HG003_merged.mdup.bam,HG004_merged.mdup.bam \
  --bam_names HG002_Son,HG003_Father,HG004_Mother \
  --ref GRCh38_decoy_ebv_phiX_alt_hla_chr.fa \
  --plot_dir ~/smvplot_test \
  --prefix giab_HG00234 \
  --out_format png \
  chr1:783175
```
![](examples/giab_HG00234_chr1_783175.png)

3. For multiple variants from a VCF/BED file

```
smvplot \
  --bam_paths HG002_merged.mdup.bam,HG003_merged.mdup.bam,HG004_merged.mdup.bam \
  --bam_names HG002_Son,HG003_Father,HG004_Mother \
  --ref GRCh38_decoy_ebv_phiX_alt_hla_chr.fa \
  --plot_dir ~/smvplot_test \
  --prefix giab_HG00234 \
  --out_format png \
  --vcf giab_benchmark_variants.vcf # --bed giab_benchmark_variants.vcf
```
### Changelog

**0.5.1**
- Bug fix: VCF input now correctly picks up each variant's REF/ALT. Previously the per-row REF/ALT were only applied when `--ref_base`/`--alt_base` were already set on the command line (whose default is empty), so in the normal VCF workflow `ref_base`/`alt_base` stayed empty — silently disabling variant-aware read sorting (`--sort_by_variant`), the indel/MNV handling, and the recomputed VAF for the whole VCF path. REF/ALT are now always taken from the VCF row.
- Bug fix: Multi-allelic ALT fields (e.g. `A,C`) are now split and the first allele is used for sorting and VAF; the plot title still shows the full ALT.

**0.5.0**
- Feature: Added `--shade_variant_by_baseq`. When set, each mismatch (variant) base is shaded by its base quality — higher-quality bases are drawn darker/more opaque, lower-quality bases fainter — making low-confidence variant calls visually distinct. Only the variant base is shaded; reads keep their existing coloring. Deletions carry no base quality and are unaffected. Off by default, so existing plots are unchanged.

**0.4.1**
- Change: `--sort_by_variant` now prioritises the called indel. Reads carrying the indel of interest (matching type and length derived from `--ref_base`/`--alt_base`) are placed first, then the remaining indels grouped by type (insertions, then deletions) and length, then reference reads, then reads not covering the site. This harmonizes indel sorting with the SNV/MNV behaviour, where the called `--alt_base` already sorts first.

**0.4.0**
- Feature: IGV-like "sort by base" for `--sort_by_variant`. For SNVs, all non-reference bases now cluster together grouped by base identity (called alt first, then each other base in its own block, then reference reads), making it easier to compare the amount of different non-reference bases.
- Feature: Indel reads are now sorted by type and indel length, so each distinct indel length clusters together (harmonized with IGV).
- Feature: Overlapping annotation segments are now stacked onto separate levels (IGV "expanded" view) instead of being overpainted in a single row. Each segment keeps its own box and 4th-column label; segments are not merged or grouped. The annotation track height scales with the number of stacked levels.
- Refactor: Extracted the read ordering into a testable `sort_reads_by_variant` function and the annotation stacking into `pack_annotation_levels`; added unit tests for base grouping, indel-length sorting, annotation packing, and the empty-reads case. Sorting (and the new annotation stacking) applies to RNA tracks identically.

**0.3.1**
- Change: `--read_color_by auto` is now IGV-like and uses the same Pink (`#e69696` forward) / Blue (`#9696e6` reverse) codes for DNA and RNA. DNA reads are colored by each read's own strand; RNA reads are colored by **first-of-pair strand** (both mates of a fragment share one color, reflecting transcript direction). Pair coloring remains available via `--read_color_by pair`.

**0.3.0**
- Feature: Added `--bam_types` (`dna`, `rna`, `auto`) with automatic RNA detection fallback based on spliced CIGARs (`N`), splice tags, and aligner headers.
- Feature: Distinct coloring for DNA strand vs RNA pair:
  - **IGV scheme (`default`)**: DNA strand uses Pink (`#e69696`) / Blue (`#9696e6`); RNA pair uses Soft Green (`#88c999`, R1) / Soft Purple (`#b39ddb`, R2).
  - **Grey scheme**: DNA strand uses Light Grey (`#c8c8c8`) / Dark Grey (`#707070`); RNA pair uses Cool Slate Grey (`#a0b0bc`, R1) / Dark Slate Grey (`#506070`, R2).
- Feature: Added `--read_color_by` (`auto`, `strand`, `pair`, `none`) and `--read_color_scheme` (`igv`, `grey`).
- Feature: Matched read arrowhead and tail notch colors to the exact read shade.
- Bug fix: Fixed read metadata alignment (`reverses`, `flags`) during `--sort_by_variant`.
- Bug fix: Fixed `UnboundLocalError` for `region_chrom` when `--out_filename` is omitted.

**0.2.0**
- Minor: Read sorting and VAF calculation for Multi-variant mode

**0.1.0**
- Minor: Read sorting by input ref/alt based via cmd parameter

**0.0.5.2**
- Bug fix in plot_region argument

**0.0.5**
- Patch: Update VAF calculation

**0.0.4.14**
- Container generated via github actions and pushed to dockerhub

**0.0.4**
- Added container

**0.0.3.2**
- Minor bug fixes

**0.0.3**
- Removed the underhand issue in the RNAseq histograms
- Limit the VAF float decimals
- In a multi-BAM settings, ignore the BAMs if the path does not exist

**0.0.2**
- Add VAF to the title via pysamstats

**0.0.1**
- Inital version upload to the PIP 

### Acknowledgements
The `visualize.py` was originally written for the [DKFZ somatic indel workflow](https://github.com/DKFZ-ODCF/IndelCallingWorkflow) by Philip Ginsbach and Ivo Buchhalter. Here I have updated script to a python package and added a possibility of a third BAM and a RNAseq BAM file. And also generalized the BAM inputs.
