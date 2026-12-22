# Chilean soil metagenomics: resource-use potential

Code for **“Regional differentiation and genomic context of microbial resource-use potential along the Chilean Coastal Cordillera.”**

**Sample identities.** The ENA archive [PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) contains 17 libraries. C03 (ERR17676175) and C18 (ERR17676190) retain their recorded labels, but their soil identities remain unresolved. We excluded both from every sample comparison. The pooled catalogue and the fixed reference retain their sequences, including 46 MAGs from the two libraries. Use [the run key](study_inputs/audit/ENA_runs.tsv) and [the identity checks](study_inputs/audit/sample_identity.tsv) to select the 15 analysed libraries. C02 yielded no library.

## Journal article

[Rebuild Tables S2B and S3A, audit marker assignments and inspect the sensitivity analyses](study_inputs/README.md#rebuild-the-reported-results). [Validation tables for the article and Chapter 4](study_inputs/audit/results/) include the original and alternative normalisations, measured-only soil models, genome subsets and Fig. 5B source values.

[Start here for the public analysis inputs and reproduction instructions](study_inputs/README.md). The package includes the 15-library count matrices, model-specific TMM offsets and designs, fixed 228-genome reference, protein alignments and figure source data. The [raw reads](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) are public. For the article, use the two supplied workbooks, `Tables_S1-S4.xlsx` and `Supplementary_Data_S1.xlsx`. The journal workflow reads them directly.

See the [marker evidence](study_inputs/README.md#how-to-interpret-the-marker-tables) for K00436, K02361, the ten-sample pstS comparison and the MAG-level CO dehydrogenase signatures.

## Separate dissertation archive · Chapter 4

- [Soil analysis code](soil_analysis/README.md) reproduces the soil ordination, the models in Table C3B, genome contributions and marker summaries. The environmental models use 11 soil variables, with a six-variable sensitivity analysis. The soil inputs exclude phosphorus assays and derived ratios. Phosphorus acquisition and storage genes remain in the functional analyses.
- [Zenodo 1.1.4](https://doi.org/10.5281/zenodo.25438294) provides **Tables C1–C4** and **Data C1–C4**. The `MAG_reads` sheet in Data C1 provides genome lengths and mapped reads for 228 MAGs across 15 libraries. Data C1 also includes phosphate uptake and storage co-occurrence, gene annotations and carrier abundances. The supplementary figures appear in the dissertation. See also [all data releases](https://doi.org/10.5281/zenodo.23192642).
- [ENA PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) contains the raw reads for 17 libraries. Abundances use C01 and C04–C17 against a fixed reference of 228 MAGs. Of these genomes, 46 were assembled from C03 or C18.
- The three-site surface test uses nine libraries from SG, LC and NA. The primary surface soil model also includes C01 (AZ). The NA depth analysis uses eight libraries, including six from complete profiles.

## Earlier analyses

The [15-library guide](release_2026-11-05/README.md), [code manifest](release_2026-11-05/CODE_MANIFEST.json) and [input manifest](release_2026-11-05/INPUT_MANIFEST.json) document the preceding study workflow and its larger intermediate files. The [figure guide](dissertation_v21/README.md) covers an earlier Figure 22. Use the soil analysis directory for the corrected soil data and the current genome and marker tables.

The [earlier figure guide](figs.md), `script/figures.py`, and the root `CODE_MANIFEST.json` describe the earlier manuscript snapshot. The [October synchronization tag](https://github.com/Xiuling-Wang/chile-soil-metagenomics/tree/thesis-sync-2026-10-23) and [v49 tag](https://github.com/Xiuling-Wang/chile-soil-metagenomics/tree/v49) retain those code states.

## Supporting measurements

Library mapping percentages (Figure C3) and the labelled bacterial phylogeny (Figure C2A). See [reproduction instructions](soil_analysis/README.md#supporting-measurements).
