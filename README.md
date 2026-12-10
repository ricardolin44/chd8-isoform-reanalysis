# CHD8 isoform reanalysis

Isoform- and splicing-level reanalysis of public CHD8 RNA-seq and ChIP-seq data, run as batch jobs on an HPC
cluster (Altair Grid Engine).

> **Status: work in progress.** This repository shows the analysis pipeline. Results, figures and notes are not
> included; they will be released with the write-up.

## Question

CHD8 is one of the genes most strongly associated with autism. Studies of Chd8-mutant models mostly report changes
in gene-level expression. This project asks whether loss of CHD8 also changes *which isoforms* of a gene are
expressed (alternative splicing and isoform switching), and whether such changes agree across independent
datasets, developmental stages and models.

## Datasets (all public)

| Dataset | Accession | Model and tissue | Design |
|---|---|---|---|
| Katayama | DDBJ DRA003116 | Mouse, 6 stages (E10.5 to adult) | Chd8 het vs WT, 36 samples, single-end 51 bp |
| Gompers et al. 2017, *Nat Neurosci* | GSE99331 / PRJNA388479 | Mouse forebrain, 5 stages (E12.5 to P56) | Chd8+/del5 vs WT, one sample per group; also CHD8 ChIP-seq |
| Wang et al. 2017, *Mol Autism* | GSE85417 / PRJNA338401 | Human iPSC-derived cerebral organoids | CHD8+/- (4) vs +/+ (2), paired-end 100 bp |
| Kerschbamer | GSE148057 / PRJNA622964 | Human cells | hnRNPL knockdown vs scrambled siRNA (4 vs 4); a non-CHD8 splicing perturbation |
| Lee et al. 2023, *Front Mol Neurosci* | GSE167053 / PRJNA702794 | Mouse whole brain, P0 / P25 / P80 | Chd8 S62X het vs WT, both sexes, 3 replicates (36 samples) |
| Yim et al. 2025, *Cell Genomics* | GSE273270 / PRJNA1141139 | Mouse cortex, E12.5 / E17.5 / P25 | Chd8+/- vs WT, both sexes, 3 replicates (36 samples) |
| Canales et al. 2025 (preprint) | GSE300997 / PRJNA1282974 | Adult mouse cortex (P60) | 127 samples: germline and Camk2a-Cre conditional Chd8 lines, whole-cell and subcellular fractions |
| Cotney et al. 2015, *Nat Commun* | GSE57369 / PRJNA246355 | Human neural stem cells, mouse E17.5 cortex | CHD8 ChIP-seq |

Every RNA-seq dataset goes through the same pipeline, adapted to its library type (single- or paired-end, strandedness,
read length, replicate structure). This repository contains the reference implementation, written for the Yim
dataset, plus the ChIP-seq processing and the permutation-null method.

## RNA-seq pipeline (`rnaseq_pipeline/`)

```mermaid
flowchart LR
  A[ENA download] --> B[FastQC, fastp]
  B --> C[STAR alignment]
  B --> D[Salmon quantification<br/>GENCODE transcriptome]
  C --> E[featureCounts, DESeq2<br/>gene level]
  C --> F[rMATS<br/>splicing events]
  C --> G[StringTie assembly and merge<br/>novel isoforms]
  G --> H[Salmon on the<br/>merged transcriptome]
  D --> I[IsoformSwitchAnalyzeR<br/>with CPC2 and Pfam/HMMER]
  H --> I
  D --> J[SUPPA2<br/>PSI and diffSplice]
  F --> K[Cross-tool concordance<br/>by gene and by coordinates]
  I --> K
  J --> K
```

| Folder | What it does |
|---|---|
| `01_data_prep/` | Download from ENA, FastQC before and after fastp trimming, Salmon and STAR index builds (GENCODE vM39), Salmon quantification and STAR alignment as task arrays over the sample sheet |
| `02_deseq_gene_level/` | featureCounts (reverse-stranded) and DESeq2 with the original study's design, so gene-level results can be compared with the publication; volcano plots |
| `03_salmon_gencode_isoformswitch/` | IsoformSwitchAnalyzeR on the GENCODE annotation, with coding potential (CPC2) and protein domains (Pfam via HMMER) |
| `04_star_rmats/` | rMATS on the STAR alignments (all five event types), filtering, and concordance with IsoformSwitchAnalyzeR |
| `05_star_stringtie_isoformswitch/` | StringTie per-sample assembly and merge, a decoy-aware Salmon index of the merged transcriptome, and the same IsoformSwitchAnalyzeR analysis on it, so isoforms missing from GENCODE are also tested |
| `06_salmon_suppa/` | SUPPA2 events, PSI and differential splicing; concordance with rMATS by gene and by exact genomic coordinates, and with IsoformSwitchAnalyzeR |
| `_lib/` | Shared IsoformSwitchAnalyzeR helpers, including workarounds for bugs in v2.10.0 |

## ChIP-seq pipeline (`chipseq_pipeline/`)

Reprocesses the CHD8 ChIP-seq data of Cotney et al. 2015: download, fastp, bowtie2 alignment to GRCm39 with a
MAPQ ≥ 30 unique-alignment filter and duplicate removal, MACS2 peak calling (no input control exists in the series,
so a stricter q < 0.01 is used), and assignment of peaks to genes by promoter (1 kb upstream of the TSS) and TSS ± 5 kb
windows.

## Permutation null (`permutation_null/`)

How many splicing events would rMATS call significant if genotype carried no signal? Each null draw reruns rMATS on
shuffled sample labels. Because `rmats.py --task prep` (reading the BAMs) runs once per stage and every draw runs
only `--task post` against those cached junction counts, one draw takes minutes instead of re-reading every BAM, and
hundreds of draws fit in one array job. See [`permutation_null/README.md`](permutation_null/README.md).

## Engineering notes

- **Cluster execution.** Every step is a Grid Engine job script. Per-sample steps are task arrays that read their
  sample from the sample sheet (`qsub -t 1-36`). Memory requests are sized from input size and earlier validated runs.
- **Silent failures, found and fixed.** Three failures produced plausible but wrong output. Each now has a guard
  in the scripts where it occurred:
  - `R --slave --vanilla` exited 0 after an error inside a loop, so later steps "succeeded" on missing input.
    Guard: the IsoformSwitchAnalyzeR scripts catch an error in one stage x cohort combination, log it and go on
    with the rest (`_lib/isoform_switch_helpers.R` and both `part1` scripts).
  - OpenBLAS started one thread per host core (192) inside a 2-slot job, so rMATS's FDR step crashed and the
    missing files were read as "0 significant events". Guard in `permutation_null/run_post_array.sh`: BLAS and
    OpenMP threads pinned to the slot count, and a task whose rMATS output is missing fails instead of reporting 0.
  - CRLF line endings in a CSV joblist silently corrupted the last sample ID of every row. Guard: the joblist row
    is stripped of `\r` before it is split, and the shell loops over the sample sheet do the same.

  These fixes are not yet applied across the whole pipeline. Strict mode (`set -eo pipefail`) is in 20 of the 38
  shell scripts, and the main rMATS script (`rnaseq_pipeline/04_star_rmats/01_run_rmats.sh`) has neither it nor
  the thread pin.
- **Library parameters taken from the data.** Strandedness from the library kit (`-s 2`, `fr-firststrand`), read
  length from the fastp reports, and STAR `sjdbOverhang` from the read length.
- **Two isoform references.** Isoform switching is tested on both GENCODE and a StringTie-assembled transcriptome,
  so isoforms missing from the annotation are not overlooked.
- **Coordinate-level concordance.** rMATS and SUPPA2 calls are matched by exact genomic coordinates, after
  reconciling rMATS's 0-based starts with SUPPA2's 1-based event IDs and SUPPA2's opposite ΔPSI sign. This is
  stricter than "both tools flagged the same gene".

## Running the scripts

The scripts expect one folder per dataset with numbered stage folders:

```
<dataset>_chd8_isoform_analysis/
  00_raw_data/  01_scripts/  02_logs/  03_references/  04_qc/
  05_clean_data/  06_quantification/  07_downstream_analysis/
```

`rnaseq_pipeline/` is the `01_scripts/` folder of the Yim dataset. Replace `/path/to/autism_isoform` with your own
project root. Each script starts with a comment giving its inputs, its outputs and what must run before it. Tools
run in conda environments, one per tool (for example `salmon_quant`, `star_align`, `rmats_env`, `suppa_env`); the
environment name is in each script. Some comments mention scripts of other datasets in the full project; those
are not included here.

## Not included

- Results, figures and notes (withheld until the write-up).
- Downstream analyses beyond the pipeline above, and the adaptations for the other RNA-seq datasets.
- Raw data: download it from the accessions above.

## License

No license yet: all rights reserved. Please ask before reusing this code. A license will be added when the work is
published. Contact: open an issue on this repository.
