# Chapter 4 · Soil gradients, resource-use genes and genome contributions

## Run from the repository root

Download `Tables_C1-C4_Metagenomics.xlsx`, `Data_C1_Metagenomics.xlsx` and `MAG_reads.tsv` from [Zenodo 1.1.0](https://doi.org/10.5281/zenodo.25267223). `SUPP` must point to the folder containing the unzipped files. Set `OUT` to a separate results directory. The script checks the calculated tables against the release and records the R session.

Tested with R 4.5.1, vegan 2.7-2, permute 0.9-8, readxl 1.4.5.

```sh
SUPP="/path/to/V95_Supplementary_Materials"
OUT="results_v95_metagenomics"
Rscript --vanilla dissertation_v95/run.R "$SUPP" "$OUT"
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
4. Recalculate the Benjamini–Hochberg adjustment within each of the three complete omnibus KO families in Data C1. The surface, NA depth and complete-pit analyses contain 6,934, 7,704 and 7,500 tests, respectively. The script uses the supplied test statistics and starts after gene quantification and model fitting for these KO analyses.
