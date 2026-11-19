# Loufouma-Mbouaka et al. (2026): *Acanthamoeba castellanii* multi-omics analysis

This repository contains analysis code, reference annotations, selected intermediate results, and tables associated with the manuscript:

> **Multi-omics analyses reveal transcriptional and proteostatic regulation in *Acanthamoeba castellanii* upon contact with human corneal epithelial cells**  
> Loufouma-Mbouaka et al. (2026).

The study investigates the early molecular response of *A. castellanii* strain 1BU (genotype T4B) after **1 hour of contact with human corneal epithelial cells (HCECs)**, compared with amoebae cultured without HCECs. It combines RNA sequencing, intracellular proteomics, and extracellular proteomics (referred to as secretomics in the manuscript).

The scripts are shared primarily as a **reference for the computational methods, analysis decisions, and calculations** underlying the manuscript. They are not intended as a fully automated, portable pipeline. Some code uses local directory paths, external tools, data files not included here, or R objects produced by earlier analysis steps. Nevertheless, individual scripts and R Markdown sections can be adapted and rerun using the appropriate inputs.

## Repository structure

```text
.
├── scripts/
│   ├── remove_host_map_to_genome.sh
│   ├── map_count_reads.sh
│   ├── bash_functions.sh
│   ├── analyse_mappings.Rmd
│   ├── ac_de_report.Rmd
│   ├── rnaseq_funcs.R
│   ├── add_annotations.R
│   └── compare_rnaseq_proteomics.Rmd
├── References/
│   ├── 1BU_Barisic/                  # Strain 1BU genome assembly
│   ├── Acastellanii_Neff/           # Neff genome assembly
│   ├── AmoebaDB-67_AcastellaniiNeff/ # AmoebaDB Neff reference
│   ├── Acastellanii_genome_annotation/
│   │   └── C3/                     # C3 reference, gene models and annotations
│   └── all_uniprot_kofamKoala_result.txt
├── Results/
│   ├── FeatureCounts/               # Gene-level read count tables and summaries
│   ├── LOGS/                        # Processing and mapping/QC logs
│   ├── DE_results/                  # Differential expression result tables
│   └── ac_de.RData                  # Saved R data used in downstream reports
├── Proteomics/                     # Differential protein abundance tables and UniProt mapping
└── RBH_BLAST/                      # BLAST results for reciprocal-best-hit mapping
```


## Scripts 

| Analysis / task | Main files | What they contain |
| --- | --- | --- |
| Read trimming, removal of human-derived reads, initial alignment against alternative *Acanthamoeba* genomes | [`scripts/remove_host_map_to_genome.sh`](scripts/remove_host_map_to_genome.sh), [`scripts/bash_functions.sh`](scripts/bash_functions.sh) | Shell commands/functions for `fastp`, `bowtie2`, `STAR` and `samtools` |
| Mapping to the chosen C3 reference, RNA-seq QC and read counting | [`scripts/map_count_reads.sh`](scripts/map_count_reads.sh), [`scripts/bash_functions.sh`](scripts/bash_functions.sh) | STAR mapping, Picard RNA-seq QC and `featureCounts` |
| Comparison of reference genomes, sample QC, gene annotation, differential expression and enrichment calculations | [`scripts/analyse_mappings.Rmd`](scripts/analyse_mappings.Rmd) | Main exploratory/analysis notebook; includes the edgeR model, gene filtering, annotation handling and gene-set analysis |
| RNA-seq result figures and interactive tables | [`scripts/ac_de_report.Rmd`](scripts/ac_de_report.Rmd) | A report with mapping/QC summaries, PCA, MA/volcano plots, heatmaps and enrichment results |
| Reusable R functions | [`scripts/rnaseq_funcs.R`](scripts/rnaseq_funcs.R) | Helpers for filtering, PCA/MDS, plotting, differential expression summaries and enrichment-related calculations |
| Additional annotation by protein similarity | [`scripts/add_annotations.R`](scripts/add_annotations.R) | Processing GFF annotations and DIAMOND hits to associate C3 genes with annotations from related amoebae |
| RNA-seq, intracellular proteomics and extracellular proteomics integration | [`scripts/compare_rnaseq_proteomics.Rmd`](scripts/compare_rnaseq_proteomics.Rmd) | Reciprocal-best-hit mapping, cross-omics comparison, correlation/volcano plots, UpSet plots and functional enrichment |

### Reference genomes and annotations

The RNA-seq reads originate from *A. castellanii* strain 1BU. Several *Acanthamoeba* assemblies were assessed as mapping references: the 1BU assembly, two Neff references, and the **C3 strain (ATCC 50739)**. The C3 reference was selected for downstream gene-expression analysis because of its combination of read-mapping performance and available gene annotations, as described in the manuscript.

The directory [`References/Acastellanii_genome_annotation/C3/`](References/Acastellanii_genome_annotation/C3/) contains the C3 genomic FASTA, GFF3/GTF gene models and files derived for the alignment/QC workflow (`.ref_flat`, `.dict`, rRNA interval list). It also includes functional annotation resources, including:

- `emapper_Acanthamoeba_castellanii_C3_gffread_20261015.annotations`: eggNOG-mapper annotations;
- `C3_blastkoala_KO.txt` and `acastellanii_C3_KAAS_KO.txt`: KEGG Orthology assignments from the indicated annotation workflows;
- `blasted_C3_vs_acaneff_nfowl_ngrub_annos.tsv`: combined annotations from sequence matches to *A. castellanii* Neff and other amoebae;
- `eggnog_C3/`: additional eggNOG-related files from an odler eggnog version.


### RNA-seq inputs and results

The experiment comprises **three biological replicates per condition** (1BU control and 1BU + HCEC). The deposited reads were processed by trimming with `fastp`, filtering reads that mapped to the human genome with `bowtie2`, and aligning remaining reads using `STAR`. Gene counts were generated using `featureCounts`; mapping and RNA-seq quality metrics were collected using tools including Picard.

The [`Results/FeatureCounts/`](Results/FeatureCounts/) directory provides per-sample count files for the two conditions, and [`Results/LOGS/`](Results/LOGS/) contains logs/metrics from processing and reference-genome comparisons. [`Results/DE_results/`](Results/DE_results/) contains reported differential-expression tables, including `DE_genes.xlsx` and a significant-DE-gene TSV. The R Markdown reports refer to the saved analysis objects in `Results/ac_de.RData` and to other outputs of the exploratory notebook.

For the **statistical implementation**, see `analyse_mappings.Rmd` and the helper functions in `rnaseq_funcs.R`. The manuscript describes filtering on low expression and gene length, differential expression using **edgeR quasi-likelihood generalized linear models** (`glmQLFit`), and gene-set enrichment using **fgsea**. The gene-ranking statistic used for enrichment is:

```text
rank = sign(log2 fold change) × sqrt(F statistic)
```

The scripts provide the filtering operations, model setup and plotting choices used in the analyses.

### Proteomics and multi-omics comparison

The [`Proteomics/`](Proteomics/) directory contains results from TMT-based measurements of the **intracellular proteome** (`..._P_...xlsx`) and **extracellular proteome** (`..._S_...xlsx`), as well as a UniProt mapping file. The supplied result tables originate from differential-abundance analyses conducted with `limma`, as described in the manuscript. Raw mass-spectrometry processing and protein quantification are described in the manuscript's Methods section; this repository principally documents the downstream comparison of the supplied protein-level results.

RNA-seq quantification uses C3 gene identifiers, whereas the proteomics tables use protein accessions from a UniProt-based search database. To compare the omics layers, [`compare_rnaseq_proteomics.Rmd`](scripts/compare_rnaseq_proteomics.Rmd) uses **reciprocal best BLASTP hits (RBH)** between C3 proteins and the UniProt protein sequences. The BLAST tabular outputs are provided in:

- [`RBH_BLAST/c3_vs_uniprot.tsv`](RBH_BLAST/c3_vs_uniprot.tsv)
- [`RBH_BLAST/uniprot_vs_c3.tsv`](RBH_BLAST/uniprot_vs_c3.tsv)

The notebook selects top hits in each search direction, with identity and coverage filtering, and retains reciprocal matches to link the identifiers.

## Public data and accompanying manuscript

- **RNA-seq raw reads:** ENA accession [PRJEB114241](https://www.ebi.ac.uk/ena/browser/view/PRJEB114241).
- **Mass spectrometry data:** PRIDE / ProteomeXchange identifier [PXD067753](https://www.ebi.ac.uk/pride/archive/projects/PXD067753).
- **Methods, experimental design and interpretation:** Loufouma-Mbouaka et al. (2026), *Multi-omics analyses reveal transcriptional and proteostatic regulation in Acanthamoeba castellanii upon contact with human corneal epithelial cells*.

This repository focuses on the computational analyses and annotations; it does not contain all raw data or experimental procedures, including microscopy and RT-qPCR methods. Please consult the manuscript when interpreting the results and cite the study if using this code or the associated datasets.

## License

See [`LICENSE`](LICENSE) for the terms governing reuse of repository contents.