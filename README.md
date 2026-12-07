# MGnify amplicon analysis pipeline

This repository contains the v6 [MGnify](https://www.ebi.ac.uk/metagenomics) amplicon analysis pipeline. It is, first and foremost, a refactor of the existing [v5.0 amplicon analysis pipeline](https://github.com/EBI-Metagenomics/pipeline-v5), replacing CWL with [Nextflow](https://www.nextflow.io/) as its workflow management system. This pipeline re-implements all [existing closed-reference v5.0 features](https://docs.mgnify.org/src/docs/analysis.html#amplicon-analysis-pipeline), and makes multiple significant changes and additions.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/visuals/amplicon-analysis-pipeline_metromap_dark.png">
  <img alt="amplicon-analysis-pipeline metro map" src="assets/visuals/amplicon-analysis-pipeline_metromap.png">
</picture>

## Pipeline description

### Features

The amplicon analysis pipeline v6 re-implements all of the existing features from v5.0:

- Reads quality control
- rRNA sequence extraction using [Infernal/cmsearch](https://github.com/EddyRivasLab/infernal/tree/master)
- Closed-reference-based taxonomic classification and visualiation of rRNA using [MAPseq](https://github.com/meringlab/MAPseq) and [Krona](https://github.com/marbl/Krona)

The amplicon analysis pipeline v6 also contains multiple significant changes:

- Refactoring from CWL to [Nextflow](https://www.nextflow.io/) for pipeline definition
- Simplification of reads quality control using [fastp](https://github.com/OpenGene/fastp)
- Addition of 5.8S to the regions analysed to identify ITS sequences.
- Automatic amplified region inference for 16S and 18S rRNA
- Automatic primer identification, trimming, and validation
- Addition of Amplicon Sequence Variant (ASV) calling using [DADA2](https://benjjneb.github.io/dada2/index.html)
- Taxonomic classification and visualisation of ASVs using [MAPseq](https://github.com/meringlab/MAPseq) and [Krona](https://github.com/marbl/Krona) to complement the existing closed-reference analysis
- Addition of [PR2](https://pr2-database.org/) as a reference database
- Updating of existing reference databases ([SILVA](https://www.arb-silva.de/), [UNITE](https://unite.ut.ee/), [ITSoneDB](https://itsonedb.cloud.ba.infn.it), [Rfam](https://rfam.org/))

### Valid amplicons

At this stage, the only sequence amplicons that this pipeline is built for are:

| Amplicon | Closed-reference analysis | ASV analysis |
| :------: | :-----------------------: | :----------: |
|   16S    |             ✓             |      ✓       |
|   18S    |             ✓             |      ✓       |
|   LSU    |             ✓             |      ✗       |
|   ITS    |             ✓             |      ✗       |

### Tools

| Tool                                                                                            | Version | Purpose                                                |
| ----------------------------------------------------------------------------------------------- | ------- | ------------------------------------------------------ |
| [bbmap](https://sourceforge.net/projects/bbmap)                                                 | 39.18   | Standardise reads FASTQ files                          |
| [fastp](https://github.com/OpenGene/fastp)                                                      | 1.0.1   | Read quality control                                   |
| [SeqFu](https://github.com/telatin/seqfu2)                                                      | 1.20.3  | FASTQ sanity checking                                  |
| [seqtk](https://github.com/lh3/seqtk)                                                           | 1.4     | FASTQ file manipulation                                |
| [SeqKit](https://bioinf.shenwei.me/seqkit/)                                                     | 2.9.0   | FASTQ file manipulation                                |
| [easel](https://github.com/EddyRivasLab/easel)                                                  | 0.49    | FASTA file manipulation                                |
| [bedtools](https://bedtools.readthedocs.io/en/latest/)                                          | 2.30.0  | FASTA sequence masking                                 |
| [Infernal/cmsearch](https://github.com/EddyRivasLab/infernal/tree/master)                       | 1.1.5   | rRNA sequence searching                                |
| [cmsearch_tblout_deoverlap](https://github.com/nawrockie/cmsearch_tblout_deoverlap/tree/master) | 0.09    | Deoverlapping of cmsearch results                      |
| [MAPseq](https://github.com/meringlab/MAPseq)                                                   | 2.1.1b  | Reference-based taxonomic classification of rRNA       |
| [Krona](https://github.com/marbl/Krona)                                                         | 2.8.1   | Krona chart visualisation                              |
| [cutadapt](https://cutadapt.readthedocs.io/en/stable/)                                          | 4.6     | Primer trimming                                        |
| [R](https://www.r-project.org/)                                                                 | 4.3.3   | R programming language (runs DADA2)                    |
| [DADA2](https://benjjneb.github.io/dada2/index.html)                                            | 1.30.0  | ASV calling                                            |
| [MultiQC](https://github.com/MultiQC/MultiQC)                                                   | 1.24.1  | Result aggregation into HTML reports                   |
| [mgnify-pipelines-toolkit](https://github.com/EBI-Metagenomics/mgnify-pipelines-toolkit)        | 0.1.8   | Toolkit containing various in-house processing scripts |
| [PIMENTO](https://github.com/EBI-Metagenomics/PIMENTO)                                          | 1.3.2   | Primer inference toolkit used in the pipeline          |

### Reference databases

This pipeline uses five different reference databases. The files the pipeline uses are processed from the raw files available on each database's website, for use by MAPseq and cmsearch. We provide ready-made versions of these processed files on our FTP, which you can find here:

| Reference database                            | Version | Purpose                           | Processed file paths                                                                                                                                          |
| --------------------------------------------- | ------- | --------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [SILVA](https://www.arb-silva.de/)            | 138.1   | SSU+LSU rRNA database             | https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/silva-ssu/ https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/silva-lsu/ |
| [PR2](https://pr2-database.org/)              | 5.0     | Protist-focused SSU rRNA database | https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/pr2/                                                                                      |
| [UNITE](https://unite.ut.ee/)                 | 9.0     | ITS database                      | https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/unite/                                                                                    |
| [ITSoneDB](https://itsonedb.cloud.ba.infn.it) | 1.141   | ITS database                      | https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/itsonedb/                                                                                 |
| [Rfam](https://rfam.org/)                     | 14.10   | rRNA covariance models            | https://ftp.ebi.ac.uk/pub/databases/metagenomics/pipelines/tool-dbs/rfam/                                                                                     |

> [!NOTE]  
> The preprocessed databases are generated with the [Microbiome Informatics reference-databases-preprocessing-pipeline](https://github.com/EBI-Metagenomics/reference-databases-preprocessing-pipeline).

## How to run

### Requirements

At the moment the only prerequisites for running it are Nextflow and [Docker](https://www.docker.com/)/[Singularity](https://docs.sylabs.io/guides/3.5/user-guide/introduction.html), since all of the Nextflow processes use pre-built containers.

### Input shape2

The input data for the pipeline is amplicon sequencing reads (either paired-end or single-end) in the form of FASTQ files. These files should be specified using a `.csv` samplesheet file with this format:

```
sample,fastq_1,fastq_2,single_end
SRR9674618,/path/to/reads/SRR9674618.fastq.gz,,true
SRR17062740,/path/to/reads/SRR17062740_1.fastq.gz,/path/to/reads/SRR17062740_2.fastq.gz,false
```

### Defining reference MAPseq databases

MAPseq databases for assigning taxonomy to sequences (i.e. reads or ASVs) are set under `params.mapseq_dbs`. Each database has a fixed role:

| Database    | Default label | Target | ASVs (default ASV label) |
| ----------- | ------------- | ------ | ------------------------ |
| `silva_ssu` | `SILVA-SSU`   | SSU    | yes (`DADA2-SILVA`)      |
| `silva_lsu` | `SILVA-LSU`   | LSU    | no                       |
| `pr2`       | `PR2`         | SSU    | yes (`DADA2-PR2`)        |
| `itsonedb`  | `ITSoneDB`    | ITS    | no                       |
| `unite`     | `UNITE`       | ITS    | no                       |

```groovy
params {
    mapseq_dbs {
        unite {
            fasta     = "/dbs/unite_9.0/UNITE.fasta"
            tax       = "/dbs/unite_9.0/UNITE-tax.txt"
            otu       = "/dbs/unite_9.0/UNITE.otu"
            mscluster = "/dbs/unite_9.0/UNITE.fasta.mscluster"
            label     = "UNITE"         // names the OTU outputs (taxonomy-summary/<label>/)
        }
        // silva_ssu and pr2 also take asv_label, which names the ASV outputs
    }
}
```

- Leave a database's `fasta` unset to disable it. Single values can be set on the command line, e.g. `--mapseq_dbs.unite.label MyITS`.
- `skip_otu`, `skip_asv`: turn OTU or ASV assignment off for all databases.

To use a custom database, put it in the database with the matching role and override its label. ITS databases are always masked and sanity-checked, whatever their label.

`params.mapseq_databases` was removed in v6.2.5. To migrate, rename it to `mapseq_dbs`, rename `itsone` to `itsonedb`, and drop each entry's `target`, `run_otu`, `run_asv` and `tax_ranks` (use `skip_otu` / `skip_asv` instead).

Examples can be found in `conf/test_dbs.config`.

### Execution

You can run the current version of the pipeline on SLURM like this:

```bash
nextflow run ebi-metagenomics/amplicon-analysis-pipeline \
    -r main \
    -profile codon_slurm \
    --input /path/to/samplesheet.csv \
    --outdir /path/to/outputdir
```

If you want to run the pipeline on deeply-sequenced reads, DADA2 can become a serious bottleneck. To counter this, we embed an extra step that runs after DADA2 has already failed twice with resources that are usually enough on average samples. This will massively boost time and cpu resources DADA2 asks for.

## Outputs

### Output directory structure

Example output directory structure for one run (`ERR4334351`):

```
├── ERR4334351
│   ├── amplified-region-inference
│   │   ├── ERR4334351.16S.V3-V4.txt
│   │   └── ERR4334351.tsv
│   ├── asv
│   │   ├── 16S-V3-V4
│   │   │   └── ERR4334351_16S-V3-V4_asv_read_counts.tsv
│   │   ├── ERR4334351_asv_seqs.fasta
│   │   ├── ERR4334351_DADA2-PR2_asv_tax.tsv
│   │   ├── ERR4334351_DADA2-SILVA_asv_tax.tsv
│   ├── primer-identification
│   │   ├── ERR4334351.cutadapt.json
│   │   ├── fwd_primers.fasta
│   │   ├── rev_primers.fasta
│   │   └── ERR4334351_primer_validation.tsv
│   ├── qc
│   │   ├── ERR4334351.merged.fastq.gz
│   │   ├── ERR4334351_length_filter.fastp.json
│   │   ├── ERR4334351_merging.fastp.json
│   │   ├── ERR4334351_trimming.fastp.json
│   │   ├── ERR4334351_dada2_errors.txt
│   │   ├── ERR4334351_dada2_stats.tsv
│   │   ├── ERR4334351_multiqc_report.html
│   │   ├── ERR4334351_seqfu.tsv
│   │   └── ERR4334351_suffix_header_err.json
│   ├── sequence-categorisation
│   │   ├── ERR4334351_SSU.fasta
│   │   ├── ERR4334351_SSU_rRNA_archaea.RF01959.fa
│   │   ├── ERR4334351_SSU_rRNA_bacteria.RF00177.fa
│   │   └── ERR4334351.tblout.deoverlapped
│   └── taxonomy-summary
│       ├── DADA2-PR2
│       │   ├── ERR4334351_16S-V3-V4_DADA2-PR2_asv_krona_counts.txt
│       │   ├── ERR4334351_16S-V3-V4.html
│       │   └── ERR4334351_DADA2-PR2.mseq
│       ├── DADA2-SILVA
│       │   ├── ERR4334351_16S-V3-V4_DADA2-SILVA_asv_krona_counts.txt
│       │   ├── ERR4334351_16S-V3-V4.html
│       │   └── ERR4334351_DADA2-SILVA.mseq
│       ├── PR2
│       │   ├── ERR4334351.html
│       │   ├── ERR4334351_PR2.mseq
│       │   ├── ERR4334351_PR2.tsv
│       │   └── ERR4334351_PR2.txt
│       └── SILVA-SSU
│           ├── ERR4334351.html
│           ├── ERR4334351_SILVA-SSU.mseq
│           ├── ERR4334351_SILVA-SSU.tsv
│           └── ERR4334351_SILVA-SSU.txt
├── pipeline_info
│   ├── execution_report_2025-03-25_14-13-55.html
│   ├── execution_timeline_2025-03-25_14-13-55.html
│   ├── execution_trace_2025-03-25_14-13-55.txt
│   ├── pipeline_dag_2025-03-25_14-13-55.html
│   └── software_versions.yml
├── bco.json
├── study_multiqc_report.html
├── qc_passed_runs.csv
├── qc_failed_runs.csv
└── primer_validation_summary.json
```

For a more detailed description of the different output files, see the [Output](docs/output.md) file.

### DADA2 merge mode

The `--dada2_merge_mode` parameter controls how paired-end reads are handled during the ASV calling step:

| Value                | Behaviour                                                                                                                    |
| -------------------- | ---------------------------------------------------------------------------------------------------------------------------- |
| `standard` (default) | Merge overlapping read pairs; discard pairs that fail to merge                                                               |
| `gap`                | Merge reads inserting a `NNNNNNNNNN` spacer if there is no overlap (uses DADA2's `justConcatenate` option)                   |
| `separate`           | Run DADA2 independently on forward and reverse reads; concatenate the two ASV sets into a single output FASTA and stats file |

> **Note:** `gap` and `separate` only differ from `standard` for paired-end samples. Single-end samples are unaffected by this parameter.

> **Note (separate mode):** Forward ASVs are labelled `seq_f_N` and reverse ASVs `seq_r_N` in the output FASTA. The downstream count-table step uses the forward map only, so reverse ASVs will be classified by MAPseq but will not receive read counts.

## Citations

This pipeline uses code developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/master/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
