# Analysis inputs for the soil metagenomics study

The study compares three replicated surface sites (SG, LC and NA) and three depths at Nahuelbuta (NA). The single AZ sample C01 provides context for site comparisons and enters continuous environmental models. The sample key is [samples.tsv](counts/samples.tsv).

## Locate the data

| Manuscript evidence | Public inputs |
|---|---|
| Table S1 and Fig. 1 | [Tables C1–C4](https://zenodo.org/records/25438294/files/Tables_C1-C4_Metagenomics.xlsx?download=1), [Data C1](https://zenodo.org/records/25438294/files/Data_C1_Metagenomics.xlsx?download=1) sheets Soil_inputs, Soil_donors and Soil_means, and [observed group means](plot_data/soil_observed_group_means.tsv) |
| Tables S2 and S3, Figs. 2–4 and S1 | [Model inputs](counts/), [ordination scores and loadings](plot_data/), [distance matrices](../soil_analysis/inputs/), [soil code](../soil_analysis/) and [KO code](KO_models.R) |
| Table S4, Figs. 5, 6, S2 and S3 | [Genome index](genomes/index.tsv), [fixed reference](genomes/), [read counts](counts/mag_counts.tsv.gz), [bacterial tree and mapping counts](../soil_analysis/inputs/), Data C1 sheets MAG_reads, MAG_by_sample, MAG_calls, MAG_neighborhoods and MAG_comparisons |
| Fig. 7 | [Five candidate proteins, 16 UniProt references, metadata, alignments and the maximum-likelihood tree](AmoA/). See the metadata for accessions and source links. Reference sequences from [UniProt](https://www.uniprot.org/) are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). |
| Supplementary Data S1 | Full KO comparisons are also in [Data C2](https://zenodo.org/records/25438294/files/Data_C2_Surface_sites.xlsx?download=1), [C3](https://zenodo.org/records/25438294/files/Data_C3_NA_depth.xlsx?download=1) and [C4](https://zenodo.org/records/25438294/files/Data_C4_NA_complete_pits.xlsx?download=1). Sample-level markers, phosphate gene counts, carrier membership and read mapping are in Data C1. |

[ENA PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) provides raw reads for 17 libraries. Comparisons use C01 and C04–C17. The 228-genome reference includes 46 genomes assembled from C03 or C18. Their source libraries have no site or depth assignment in the comparisons.

## Check the inputs and reproduce the models

Run the commands from the repository root. The checksum list covers all input data files, including the genome archives. Each archive contains 19 complete FASTA files concatenated in MAG identifier order. The original identifiers identify the source MAG for each contig.

```sh
shasum -a 256 -c study_inputs/SHA256SUMS.txt
gzip -dc study_inputs/genomes/MAG*.fna.gz > MAG_reference.fna
Rscript --vanilla study_inputs/KO_models.R KO_results
```

The tested environment used R 4.5.1, edgeR 4.6.3, limma 3.64.3 and statmod 1.5.1. The script checks the edgeR and limma versions to prevent changes in inference across releases. It starts from raw fractional KO counts for 9,031 KOs. The compressed gene counts, nucleotide lengths and gene-to-KO map support inspection of the aggregation. For genes assigned to multiple KOs the divisor is n_valid_KO. TMM factors and library sizes are derived from the full gene catalogue within each subset. The ten-sample surface offsets are for description. The design matrices retain NB as the original code for NA. The first column in mag_counts.tsv.gz contains MAG identifiers.

| Model | Samples | Tested KOs | Omnibus BH FDR below 0.05 |
|---|---:|---:|---:|
| A_surface | 9 | 6,934 | 923 |
| AB_depth, adjusted for pit | 8 | 7,704 | 2,229 |
| AB_complete_depth, two complete pits | 6 | 7,500 | 1,219 |

The workflow checks the retained KO set against the frozen filtering decisions. Each output file is a separate multiple-testing family. The marker registry and TPM tables include different marker definitions. Use the analysis_variant column when selecting the primary definition.

For the soil and carrier analyses, download the five linked metagenomics workbooks from [Zenodo](https://doi.org/10.5281/zenodo.25438294) with their original filenames into a directory named supplements. Table S1A corresponds to C1A, S1B to C1B, and so on through S4 and C4. The journal and dissertation workbooks package the same core analyses in different sheets. The soil scripts use the C filenames and worksheet names directly.

```sh
Rscript --vanilla soil_analysis/run.R supplements soil_results
python3 soil_analysis/support.py soil_results
```

See [software requirements and further checks](../soil_analysis/README.md). The older repository snapshots document earlier analyses. Use this directory for the current models.

