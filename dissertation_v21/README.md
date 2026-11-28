# Dissertation Figure 22

This plotting script uses the same frozen evidence as Figure 6 of the metagenomic source manuscript. It reads the existing marker assignments, genome quality, taxonomy, abundance and genomic annotations for the figure. The rendering check reproduced the source Figure 6 PDF visually.

```sh
Rscript dissertation_v21/render_figure22.R /path/to/metagenomics-inputs outputs/figure22
```

The renderer requires R with data.table, dplyr, ggplot2, patchwork, ggtext and jsonlite and a Cairo PDF device. It writes `Figure_6.pdf`, the plotted source-data tables and a render receipt. The input root must contain these files, using the same relative paths as the study archive.

| Input | Relative path |
| --- | --- |
| Curated marker assignments | `analysis/EM_CO_carrier_fix_2026-11-01/MAG_marker_assignments_cox_fixed.tsv` |
| Marker registry | `script/_functional_marker_registry.R` |
| DRAM annotations | `data/processed/metagenome_output/MAGs/dram/annotations.tsv` |
| Genome quality | `analysis/C03_C18_correction_2026-10-28/catalog_audit/MAG_all_source_quality_abundance.tsv` |
| Taxonomy | `data/processed/metagenome_output/MAGs/gtdb_taxonomy.tsv` |
| Retained abundance data | `analysis/C03_C18_correction_2026-10-28/exclude_both/adopted/MAG_relative_percent_15_libraries.tsv` |
| Retained metadata | `analysis/C03_C18_correction_2026-10-28/exclude_both/adopted/metadata_15_libraries.tsv` |

The [Zenodo Data C1 workbook](https://doi.org/10.5281/zenodo.24613367) provides the released selected-MAG evidence and Appendix C files. The [analysis guide](../release_2026-11-05/README.md) documents the upstream model and input layout.
