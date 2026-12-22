# Analysis inputs for the soil metagenomics study

The study compares three replicated surface sites (SG, LC and NA) and three depths at Nahuelbuta (NA). The single AZ sample C01 provides context for site comparisons and enters continuous environmental models. The sample key is [samples.tsv](counts/samples.tsv).

## Rebuild the reported results

Start from a clean checkout. Download the five workbooks from [Zenodo 1.1.4](https://doi.org/10.5281/zenodo.25438294) to a folder named supplements at the repository root. Use their original filenames as listed in [the soil guide](../soil_analysis/README.md). Tables C1–C4 provide the corresponding base data for Tables S1–S4. The new diagnostics here supplement that release. See [the validation tables](audit/results/) for direct inspection.

Run these commands from the repository root. R 4.5.1 with Bioconductor 3.21 was used for the tests. In a separate project library install edgeR 4.6.3, limma 3.64.3, statmod 1.5.1, vegan 2.7-2, permute 0.9-8, readxl 1.4.5 and data.table 1.17.8. Use the archived releases when the current repositories provide different versions. The preflight checks these exact versions. The mapping and carrier scripts use the Python 3 standard library.

~~~sh
shasum -a 256 -c study_inputs/SHA256SUMS.txt
shasum -a 256 -c soil_analysis/SHA256SUMS.txt
Rscript --vanilla study_inputs/check_versions.R
Rscript --vanilla study_inputs/KO_models.R KO_results
Rscript --vanilla soil_analysis/run.R supplements soil_results
python3 soil_analysis/support.py soil_results
Rscript --vanilla study_inputs/validation.R
python3 study_inputs/carriers.py
python3 study_inputs/compare.py
~~~

| Question | Data and procedure | Output |
|---|---|---|
| Which libraries were analysed? | [Identity audit](audit/sample_identity.tsv), distances to the 15 retained libraries, independent amplicon profiles and raw-read GC percentages. The comparison supports exclusion without assigning new labels. C02 did not yield a library. | [Sample key](counts/samples.tsv). NA is a site code. Set na.strings="" when reading this key in R. |
| Can the gene and KO tables be joined? | In validation.R link the nucleotide lengths to gene counts by identifier. Split a multi-KO count by its number of valid KOs. Check the KO count matrix, Bray distances and four full-catalogue TMM fits. | Fig. 2 and Table S3A, including the rCLR sensitivity. The primary surface test excludes C01. |
| Which markers enter the tests? | S2B starts from the candidate-filtered TPM table and compares four marker definitions. DRAM and eggNOG candidates in audit retain names and descriptions for the registry KOs. carriers.py records pass/fail and checks the 2,263 accepted primary MAG calls. | validation/S2B.tsv, DRAM_decisions.tsv, eggNOG_decisions.tsv. The registry includes nifD/H/K, with no matching KO records in the catalog. |
| Why are there two dispersion settings? | S3A tests median distances with small-sample bias adjustment. S2B uses median distances after Lingoes correction. Labels are permuted within pits at NA. The seed for each randomized test is 42. | S2B and S3A are checked against separate reference files. |
| How sensitive are KO tests? | Full gene-catalogue TMM is primary. KOref uses all 9,031 KO rows to estimate the alternative offsets before restricting tests to the original family. The leave-one-library analysis re-estimates full-catalogue offsets and filtering. | normalization.tsv, mult_*.tsv, leave_one.tsv and influence.tsv. Each omnibus test has its own BH correction. |
| Are surface associations dependent on estimated values? | Refit soil PCA after excluding C11, C14 and C17, with and without C01. Test gene and KO composition separately and adjust together within each scenario. | observed.tsv and Table S3B. |
| Can Fig. 5B and the phosphate results be checked? | Full DRAM ORF counts per genome are in MAG_ORFs.tsv. Within each eligible phylum, average hits per 1,000 ORFs across all MAGs, including zeroes. Additional Pst components are in Pst_components.tsv. | Figure5B.tsv and P_sensitivity.tsv. The 182-genome diagnostic removes rows and rescales within each sample, keeping the original mappings. |
| Can the plots be redrawn? | For Figs. 2, 6 and S1 run python3 study_inputs/figures.py with PyMuPDF and set FIG_FONT_DIR to the directory containing Arial, Arial Bold, Arial Italic and Arial Bold Italic TTF files. Coordinates in Fig. 6C are 1-based and inclusive. Only the MAG156 contig 25 display is reversed. | validation/Figures. S2A uses the bacterial tree in soil_analysis. S2B uses [the ar53 tree](audit/gtdbtk.ar53.nwk) and [tip labels](audit/archaea_tips.tsv). Fig. 7 uses different sequences and a protein tree. |

The sequence-to-count workflow is documented in the article. The runnable downstream checks above start at the archived counts and marker tables. The 15-library abundance matrix uses a fixed reference, including 46 genomes assembled from the two libraries with unresolved provenance. No ecological label was reassigned.

### AmoA and PmoA comparison

The files in [AmoA](AmoA/) include the five queries, 16 references, accession metadata, alignments and tree. To repeat the alignment and inference, use a separate output directory. The original IQ-TREE 3.1.3 run selected LG+F+G4. Its seed was 42.

~~~sh
mkdir -p validation/proteins
mafft --localpair --maxiterate 1000 --thread 2 study_inputs/AmoA/amoA_pmoA_combined_unaligned.faa > validation/proteins/aligned.faa
trimal -in validation/proteins/aligned.faa -out validation/proteins/trimmed.faa -automated1
iqtree3 -s validation/proteins/trimmed.faa -m MFP -B 1000 --alrt 1000 -T AUTO -seed 42 --prefix validation/proteins/amoA_pmoA_ml
~~~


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

