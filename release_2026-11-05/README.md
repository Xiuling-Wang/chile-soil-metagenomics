# Archived metagenomic analysis code

> **Historical record · 5 November 2026.** These instructions apply only to the snapshot named below. For the journal article, start with the [repository overview](../README.md#journal-article) and the [article workflow](../study_inputs/README.md#rebuild-the-reported-results). The workflow uses public inputs in this repository and the two workbooks supplied with the article.


This release accompanies source-paper V16 and the accepted thesis V17. The November analysis excludes original C03 and C18 because their identities were unresolved, retains C01 and C04–C17, and performs no remapping. The fixed gene catalogue and 228-MAG reference are retained, including genomes originally assembled from excluded libraries as reference members only. The raw ENA archive still contains 17 runs.

## Entry points for this snapshot

Run from a complete project root with the input layout in INPUT_MANIFEST.json. The November snapshot includes scripts and requires separately supplied inputs. Use a separate writable project copy for a rerun.

1. script/c03_c18_exclude_both_matrices_20261028.R — retained analysis sets, full-catalog library sizes, TMM factors and KO/MAG matrices.
2. script/c03_c18_exclude_both_curated_20261028.R — frozen annotation-name filters and within-module fractional allocation. Uses source_code/38_curated_module_validation.R in this release; only its quantification expressions are evaluated.
3. script/c03_c18_exclude_both_statistics_20261028.R — composition, restricted permutations, soil-axis/missing-data sensitivity and category/module summaries.
4. script/c03_c18_exclude_both_edgeR_20261028.R — full-family KO omnibus and pairwise tests, robust pit-adjusted depth models and the complete-pit sensitivity.
5. script/c03_c18_exclude_both_outputs_20261028.R — adopted result export and regression checks. This provenance/export stage additionally requires the historical comparison outputs named in the script.
6. script/815_v55_leave_C01_out_DIAGNOSTIC.R — separately labelled leave-C01-out soil-axis diagnostic. It does not replace the primary soil-PCA analysis.

The replicated surface comparison is SG/LC/NA n=9. AZ C01 is descriptive. Primary NA depth n=8; complete-pit sensitivity n=6. No climate-class replication is inferred from one site per climate class. Curated-marker and whole-KO representations have distinct assignment rules. The depth KO model includes pit; depth distance tests restrict permutations within pit.

## Inputs and result files

The retained-library metadata and result workbooks accompanying dissertation V21 are in [Zenodo 1.0.8](https://doi.org/10.5281/zenodo.24613367). Tables C1–C4 use the dissertation worksheet labels (Table C1A, Table C1B, Table C2A, Table C2B, Table C3A, Table C3B and Table C4). Data C1 is a separate workbook with 18 sheets, including NA_marker_pairwise, Selected_MAG_neighbourhoods and Analysis_notes. The latter records model definitions and sources. A full rerun uses the matrices and intermediates in the [input manifest](INPUT_MANIFEST.json).

INPUT_MANIFEST.json records required frozen input paths/hashes without distributing them. The scripts also reference the fixed gene catalogue, MAG annotations, marker registry and historical diagnostic outputs; inspect each entry point before execution. For later selected-MAG neighbourhood annotations and display construction, the accompanying November workbooks provide the released evidence; this code release does not claim to reproduce all final figures or automatically rebuild every workbook sheet.

## Changes and validation

The distributed R files were copied from the November project and syntax-checked. Only project-root paths and the frozen-source location were adapted. Line counts and scientific expressions were preserved. No model was rerun for this publication update. CODE_MANIFEST.json records both source and distributed hashes.

Earlier numbered scripts and renderers remain historical provenance. In particular, scripts 261, 281, 332 and 420 and the old figure runner predate the C03/C18 exclusion and do not define the November analysis. The 23 October release documented the earlier submission. No new software/data licence is assigned by this code synchronization.
