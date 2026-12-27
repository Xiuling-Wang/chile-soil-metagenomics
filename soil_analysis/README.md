# Soil gradients, resource-use genes and genome contributions

## Journal article

Follow the [article instructions](../study_inputs/README.md#rebuild-the-reported-results) for the commands and tested software. Use the two workbooks supplied with the article in their own directory. Table S1A provides soil measurements, Table S3B the soil models and Table S4 the reference genomes. Supplementary Data S1 provides KO results, marker abundances, genome contributions and the complete heatmap matrix. The article runs the soil analysis before the additional measured-only checks.

## Dissertation only

Download `Tables_C1-C4_Metagenomics.xlsx`, `Data_C1_Metagenomics.xlsx`, `Data_C2_Surface_sites.xlsx`, `Data_C3_NA_depth.xlsx` and `Data_C4_NA_complete_pits.xlsx` from [Zenodo 1.1.5](https://doi.org/10.5281/zenodo.25698333). `SUPP` must point to the folder containing the downloaded files. Set `OUT` to a separate results directory. The script checks the calculated tables against the release and records the R session.

Tested with R 4.5.1, vegan 2.7-2, permute 0.9-8, readxl 1.4.5.

```sh
SUPP="/path/to/supplementary_materials"
OUT="results_metagenomics"
Rscript --vanilla soil_analysis/run.R "$SUPP" "$OUT"
```

## Soil models

The script reconstructs the 15 × 11 matrix from Table C1A and the entries in `Soil_donors`. The 144 observed values supply the group summaries. Principal components use the complete matrix with 21 estimates. For six values in C11 the adjacent-layer means match the model inputs and the source sheet identifies the method as inferred. At SG the pH, conductivity, total C and total N values use the revised depth assignments. Soil phosphorus measurements and derived ratios are excluded.

The first two standardized soil components explain 58.97% and 12.94% of the variance. The two matrices in `inputs/` contain the Bray–Curtis dissimilarities of Hellinger-transformed gene and KO profiles for C01 and C04–C17. They are the distance inputs for the dbRDA models.

| Table C3B comparison | Libraries | Soil axes | Permutations |
| --- | --- | --- | --- |
| Surface, including AZ | 10 | 15 libraries | 999 |
| Nahuelbuta depths | 8 | 15 libraries | All 71 non-identity permutations within pits |
| Surface without C01 | 9 | 15 libraries | 999 |
| Surface without C01, refitted | 9 | 14 libraries | 999 |

Each comparison uses the 11 properties and a six-property subset (pH, conductivity, moisture, oxalate-extractable Mn, ammonium and nitrate). Each pair of gene and KO tests forms one Benjamini–Hochberg family. Results are in `C3B_environment.tsv`.

## Genome and marker summaries

1. For each library, divide mapped reads by genome length and scale the sum over all 228 MAGs to 100%. Compute group means from library percentages and rank the genomes within each group. The assembly library and the library with the highest relative abundance are distinct fields. The fixed catalogue includes 46 genomes assembled from C03 or C18.
2. Use Table C4 for lineages and `MAG_calls` for marker membership. A marker is counted once per genome. For combined sets, all named markers must occur in that genome. The first 17 comparisons use all MAGs as the denominator. The last three use the carrier percentage within the named lineage before averaging across libraries. Outputs include `MAG_percentages.tsv`, `MAG_membership.tsv` and `MAG_comparisons.tsv`.
3. Reconstruct TMM CPM from the fractional counts and fitted offsets in `Marker_samples`. Calculate the reported means for SG, LC and NA with three surface libraries per site. AZ has one descriptive observation. The marker summaries retain phosphorus acquisition and storage genes such as `pstS`, `phoD` and `ppk1`.
4. Recalculate the Benjamini–Hochberg adjustment within each of the three omnibus KO families in Data C2, C3 and C4, respectively. The surface, NA depth and complete-pit analyses contain 6,934, 7,704 and 7,500 tests, respectively. The script uses the supplied test statistics and starts after gene quantification and model fitting for these KO analyses.

## Additional summaries

`P_marker_examples.tsv` lists the calls for `pstS`, `ppk1` and `phoD` in MAG138 and MAG156. `P_marker_lineages.tsv` counts the recovered Actinomycetota and AD3 genomes carrying each marker and both `pstS` and `ppk1`. These are unweighted counts of genomes. The sample-weighted comparisons appear separately in `MAG_comparisons.tsv`.

## Data C1 · Phosphate uptake and storage

For each of 228 MAGs the script checks pstS, ppk1 and phoD against MAG_calls and counts all four Pst components from the annotated ORF counts in MAG_by_sample. P_carrier_abundance.tsv reports seven carrier sets across 15 libraries and six group means. P_top_five_NA.tsv uses the five highest mean abundances in each Nahuelbuta layer. P_marker_lineages.tsv distinguishes the two-marker criterion from the four Pst components together with ppk1.

## Supporting measurements

The [library totals](inputs/mapping_counts.tsv) use individual reads for the mapped fraction. Genome abundance uses length-normalised CoveragePileup counts in physical coverage mode. See [count definitions](../study_inputs/README.md#read-counts-and-mag-abundance). For Figure C2A, use the supplied bacterial tree, Table C4 and the same sheet in Data C1 with ape, dplyr, ggplot2, ggtree, ggnewscale, grid, ragg, RColorBrewer and readxl. The plot identifies MAG166 as the sister of MAG122.

Run with Python 3.9 or later from the repository root. The script writes TSV files in the output directory.

```sh
python3 soil_analysis/support.py "$OUT"
Rscript --vanilla soil_analysis/figure_C2A.R "$SUPP" "$OUT"
```

### Population contributions

See [lineage contributions](../study_inputs/README.md#lineage-contributions) for the four outputs shared with the article. For the dissertation, Figure 22 corresponds to article Figure 6, Figure 23 to Figure 7, and Figure C4 to Figure S4. Data C1 includes the *soxC* carrier contrast in MAG_comparisons and the two abundance denominators in P_overlap.
