# Analysis inputs for the soil metagenomics study

The study compares three replicated surface sites (SG, LC and NA) and three depths at Nahuelbuta (NA). The single AZ sample C01 provides context for site comparisons and enters continuous environmental models. The sample key is [samples.tsv](counts/samples.tsv).

**Sample identities.** The ENA archive [PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) contains 17 libraries. C03 (ERR17676175) and C18 (ERR17676190) retain their recorded labels, but their soil identities remain unresolved. Neither enters the sample comparisons. The pooled catalogue and the fixed reference retain their sequences, including 46 MAGs from the two libraries. Use [the run key](audit/ENA_runs.tsv) and [the identity checks](audit/sample_identity.tsv) to select the 15 analysed libraries. C02 yielded no library.

In the original design matrices, `NB` and `pitNB2` refer to Nahuelbuta and its second pit. The [R](sample_key.R) and [Python](study_keys.py) readers accept NA or NB as the site and either prefix for its pits. They return NA as text, check the eight Nahuelbuta samples against the design and reject blanks. Numeric missing values and model column names retain their original meaning.

## Rebuild the reported results

Place the two supplementary files provided with the article in a folder named `supplements` at the repository root. Use `Tables_S1-S4.xlsx` and `Supplementary_Data_S1.xlsx`. They contain all workbook inputs for the soil, gene and genome analyses. The scripts use sheet names and the first data rows, so keep the workbook structure intact. The [validation tables](audit/results/) provide the expected sensitivity results.

Run these commands from the repository root. R 4.5.1 with Bioconductor 3.21 was used for the tests. In a separate project library install edgeR 4.6.3, limma 3.64.3, statmod 1.5.1, vegan 2.7-2, permute 0.9-8, readxl 1.4.5 and data.table 1.17.8. Use the archived releases when the current repositories provide different versions. The preflight stops on a missing or different package version. A different R version triggers a message. The mapping and carrier scripts use the Python 3 standard library. The workbook check in the full workflow also uses openpyxl (tested with Python 3.12.3 and openpyxl 3.1.5).

~~~sh
shasum -a 256 -c study_inputs/SHA256SUMS.txt
shasum -a 256 -c soil_analysis/SHA256SUMS.txt
Rscript --vanilla study_inputs/check_versions.R
Rscript --vanilla study_inputs/KO_models.R KO_results
Rscript --vanilla soil_analysis/run.R supplements soil_results
python3 soil_analysis/support.py soil_results
Rscript --vanilla study_inputs/validation.R
python3 study_inputs/carriers.py
Rscript --vanilla study_inputs/marker_scope.R
python3 study_inputs/cox_signatures.py
python3 study_inputs/profiles.py
python3 study_inputs/k02361.py --check --workbook supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/lineages.py --check-book supplements/Supplementary_Data_S1.xlsx
Rscript --vanilla study_inputs/phosphatases.R --check-book
python3 study_inputs/phosphatase_context.py --check-book
python3 study_inputs/na_profiles.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/carrier_components.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/marker_distribution.py --supplements supplements
python3 study_inputs/marker_carriers.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/depth_pairs.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/archaeal_contrasts.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/forest_profiles.py --check-book supplements/Supplementary_Data_S1.xlsx
python3 study_inputs/compare.py
Rscript --vanilla study_inputs/ordination.R
Rscript --vanilla study_inputs/reporting.R
~~~

The checks start from archived counts and marker tables. The article describes the sequence processing. The model tables are in `KO_results/`, soil and genome summaries in `soil_results/` and independent checks in `validation/`. The comparison script requires all 60 [reference tables](audit/results/), including six outputs from `soil_results/`. The soil script separately checks soil inputs, 885 heatmap cells, genome percentages and the contributions of the top five MAGs at each depth.

### Phosphatases at Nahuelbuta

Run `Rscript --vanilla study_inputs/phosphatases.R --check-book` after the KO models and validation steps. The script reads measured pH and total C from Table S1A. Omit `--check-book` to generate the results without comparing them to the Phosphatases_NA worksheet of Supplementary Data S1.

- [Individual samples](audit/results/Phosphatases_samples.tsv). For each library, divide fractional KO counts by the effective library size from the full gene catalogue for the eight-library depth model and multiply by one million. These are community TMM-CPM. The screened marker TPM and recovered-genome shares in Profile_P are separate measures.
- [Depth tests](audit/results/Phosphatases_tests.tsv). K01113 (*phoD*) belongs to the marker panel. K09474 (associated with the class A acid phosphatase gene *phoN*) and K22390 (type 7) are exploratory acid phosphatase comparisons from the full KO results. Means give equal weight to each sample at the indicated depth. For each pit-adjusted omnibus test, control the Benjamini–Hochberg FDR across all retained KOs, using 7,704 KOs for eight samples and 7,500 for the six samples from NA1 and NA2. The columns distinguish the full gene catalogue offsets from the KO-based TMM sensitivity analysis.
- [Within-pit differences](audit/results/Phosphatases_paired.tsv). Subtract each pit’s topsoil value from its subsoil values. The five contrasts share three topsoils. The depth tests use the original samples.
- [External organic carbon](audit/SOC_NA.tsv). Source: Scheibe A, Sierra CA and Spohn M (2022), [Zenodo dataset](https://doi.org/10.5281/zenodo.7389812), [study](https://doi.org/10.5194/bg-20-827-2023). The extract contains carbon concentrations in percent from `Scheibe_2022.xlsx` (MD5 `6b08175b0721132fc4f139aff5292b55`). Use the profile name in profile!D and coordinates in F:G. Join the layer labels in layer!D to the layer depths in I:J and organic carbon in AR (`lyr_c_org`). Match Nb_1, Nb_2 and Nb_3 to NA1, NA2 and NA3 by coordinates and depth. Keep the eight matching layers only. The comparison is descriptive. The external data do not replace missing measurements in Table S1A or enter the KO models.

Run `python3 study_inputs/phosphatase_context.py --check-book` to reproduce sections D–F of Phosphatases_NA. The script reads soil observations from Table S1A, the full-catalogue TMM offsets, archived gene and MAG counts, KO assignments, screened MAG calls and the soil depth results. The optional check compares the output with Supplementary Data S1.

- [Topsoil libraries](audit/results/phoD_topsoil.tsv) and [site means](audit/results/phoD_sites.tsv). Use the nine 5–10 cm libraries from SG, LC and NA. Calculate community K01113 CPM with the surface model offsets and read the site FDR from `KO_results/A_surface_omnibus.tsv`. For each library divide each MAG count by genome length and sum the resulting weights for *phoD* carriers, grouped by phylum or pooled. Divide by the total weight of all 228 MAGs. Average the three library percentages per site. The site test concerns the community KO. The MAG shares are descriptive. Average only observed pH values (two at NA because C11 lacks a measurement).
- [K09474 annotations](audit/results/K09474_assignments.tsv). The community catalogue contains 41 genes assigned to K09474 alone and 49 also assigned to K19302. Allocate half of each shared count to each KO. The single-KO comparison keeps the eight-library full-catalogue offsets and uses only the 41 genes to check the direction of each within-pit difference. The reported depth test uses all counts allocated to K09474.

### Archaeal class comparisons

[Archaeal_comparison.tsv](audit/results/Archaeal_comparison.tsv) pairs 15 independent soil iDNA extracts by site, pit and depth. The [unrarefied counts](audit/archaeal_amplicons.tsv) are sums by class from the SILVA v138 ASV table underlying [Wang et al.](https://doi.org/10.1016/j.apsoil.2026.107678). See the [amplicon project](https://www.ebi.ac.uk/ena/browser/view/PRJEB73502). Include only Bacteria and Archaea in the prokaryotic total. C07 and C09 have fewer than 202 archaeal reads. The 60–80 cm samples extend beyond the published depth analysis. The comparison is descriptive and does not link individual ASVs to genomes.

Run `python3 study_inputs/archaeal_contrasts.py --check-book supplements/Supplementary_Data_S1.xlsx`. Within Archaea, B and N denote Bathyarchaeia and Nitrososphaeria. The B bound adds all archaeal reads without a class assignment to B. For each MAG, divide the mapped fragment count by genome length. Sum the weights by [class](audit/archaea_tips.tsv) and use either all 228 genomes or the seven archaeal genomes as denominator. The four Bathyarchaeia belong to GTDB order 40CM-2-53-6, corresponding to [Houtuarculales](https://doi.org/10.1126/sciadv.adf5069).

Subtract each pit's topsoil share from its corresponding subsoil shares, using all 228 genomes as denominator. The change in the Bathyarchaeia share divided by the change in the archaeal share describes its contribution to the increase. Five contrasts share three topsoils. The two assays have distinct denominators. Neither the change nor the ratio measures an absolute cell count.

#### Resolution and paired contrasts

Supplementary Data S1, panels D–F of Archaeal_comparison, describes the eight forest samples. V4 reads from the Uni515-For/Uni806-Rev survey are grouped by their original SILVA v138 labels. Panel D retains all assigned classes (including Thermoprotei). The restricted upper bound adds only Crenarchaeota reads without a class to Bathyarchaeia. All other class-unassigned reads in this table belong to Thermoplasmatota. The genus breakdown within Nitrososphaeria separates Candidatus Nitrososphaera, Candidatus Nitrosotalea, other named genera and unassigned reads. The two reference genomes from this class belong to Nitrososphaera.

Panel E applies the subtraction in panel C to archaeal and class shares of all prokaryotic reads. Divide the change in each class share by the change in the total archaeal share, then multiply by 100. The residual combines all other archaeal classes and unresolved reads. A negative contribution denotes a decrease. Compare these descriptive contributions across assays without pooling the denominators.

Panel F compares AD3 (SILVA class within Chloroflexi) with GTDB Dormibacterota and SILVA Actinobacteriota with GTDB Actinomycetota. Each denominator includes all prokaryotic reads or all 228 MAGs. The [genome assignments](audit/MAG_ORFs.tsv) are applied to length-normalised mapped fragments. The paired contrasts do not depend on restricting either assay to shared phyla.

### Archaeal lineages and phosphatase carriers in matched forest soils

[Forest profiles](audit/results/Forest_profiles.tsv) lists the eight Nahuelbuta samples by pit and depth. The five subsoil comparisons reuse three topsoils. Each comparison is descriptive. To check these panels separately from the archived upstream results, run `python3 study_inputs/forest_profiles.py --use-reference --check-book supplements/Supplementary_Data_S1.xlsx` from the repository root.

- **Genus resolution.** Panel D of Archaeal_comparison partitions Nitrososphaeria reads into two named genera, other genera and unassigned reads. For C15 these counts are 162 *Candidatus Nitrosotalea*, one *Candidatus Nitrososphaera*, zero other and 972 unassigned. Of 3,775 subsoil reads in the class, 577 resolved to genus, including 575 *Candidatus Nitrosotalea*. These are pooled counts, not sample means. Both recovered Nitrososphaeria genomes belong to *Nitrososphaera*.
- **Read recruitment.** Panel G reports fragments per megabase of each recovered Bathyarchaeia genome per million processed reads. Divide each [fragment count](counts/mag_counts.tsv.gz) by [genome length](genomes/index.tsv) in bp and by [processed reads](../soil_analysis/inputs/mapping_counts.tsv), then multiply by 10^12. These values are the per-bp coverage indices in Carrier_coverage multiplied by 10^6 for readability. Ratios are unchanged. Both indices use processed reads as the library denominator. The four genomes belong to GTDB order 40CM-2-53-6, corresponding to Houtuarculales in [Hou et al.](https://doi.org/10.1126/sciadv.adf5069).
- **Phosphate release.** The second panel of Profile_P aligns full K01113 TMM-CPM, screened *phoD* TPM and carrier shares across all pits. It joins the recalculated phosphatase, profile and phylum tables by sample. Changes in percentage points are relative to the same pit's topsoil. In pit NA2, compare C14 and C17 separately with C11. The total includes carriers outside the two named phyla. The full KO in C14 was close to its topsoil value although screened TPM fell.
- **Phylum and carrier shares.** The third panel of Profile_P compares the phylum in two assays with its *phoD*-carrying subset in the MAGs. The [amplicon table](audit/archaeal_amplicons.tsv) gives raw SILVA v138 Proteobacteria counts summed over ASVs by matched iDNA sample. Divide by all classified prokaryotic reads, including archaeal reads. The corresponding GTDB Pseudomonadota shares use all recovered MAGs, with phylum and carrier abundances calculated separately. The 16S data describe phylum membership without identifying carriers.

### Forest depth contrasts

[NA_marker_pairwise.tsv](audit/results/NA_marker_pairwise.tsv) reports the three pairwise comparisons for each of seven KOs, including nasB (K00360) and pgaC/icaA (K11936). Run `python3 study_inputs/depth_pairs.py` after the KO models. The optional `--check-book supplements/Supplementary_Data_S1.xlsx` checks all 42 rows against the NA_marker_pairwise sheet.

For each contrast the script verifies the Benjamini–Hochberg adjustment across the full set of tested KOs before selecting the seven markers. Both models adjust for pit. The primary model uses eight libraries and 7,704 KOs. The sensitivity model uses six libraries and 7,500 KOs. Negative log2 fold changes indicate lower representation at the first depth. The pairwise tests are distinct from the overall depth test and from the individual within-pit directions of screened marker TPM.

### Community markers and recovered carriers

Run `python3 study_inputs/marker_carriers.py` from the repository root. Add `--check-book supplements/Supplementary_Data_S1.xlsx` to verify the four tables against Supplementary Data S1. The calculation uses the archived inputs and writes to `validation/`.

- [Paired marker TPM](audit/results/NA_marker_TPM.tsv) compares screened nasB (K00360), hyaB/hybC (K06281), wza/gfcE (K01991) and isochorismate synthase (K02361) in each forest subsoil with its own 5–10 cm reference. The five rows represent three pits. The 20–40 and 60–80 cm samples from one pit share a topsoil, so the rows describe directions. Whole-KO depth tests use the eight samples with a pit term. See the [overlap of K05922 and K06281](audit/results/K05922_allocation.tsv) for the separate surface comparison.
- [Within-pit contrasts](audit/results/NA_marker_contrasts.tsv) pairs each community marker with its carrier share among recovered genomes. For each sample, divide fragment counts by reference lengths and sum over carriers. Divide by the sum across all 228 MAGs and multiply by 100. The change in percentage points is subsoil minus topsoil. The community annotation screen and accepted MAG calls use distinct catalogues and denominators. Their comparison does not apportion the change in community TPM to specific genomes. [Coverage indices](audit/results/Carrier_samples.tsv) are provided separately for comparison with overall mapping.
- [Carrier lineages](audit/results/Carrier_lineages.tsv) counts distinct genomes per trait in Actinomycetota (97), Dormibacterota (AD3, 62) and all other phyla (69). Pst + Ppk1 requires K02040, K02038, K02037, K02036 and K00937 in the same MAG. These three tables appear in sections C–E of Carrier_coverage.
- [K02361 overlap](audit/results/K02361_overlap.tsv) groups gene identifiers by preferred annotation in eggNOG and joins them to all assigned KOs. K02552 also occurs on 111 of 125 K02361 genes, including genes with three or more assignments. Each gene contributes once to its name group. Assignment counts and [contributions to changes in TPM](audit/results/K02361_contrasts.tsv) measure different quantities. See Isochorismate and [quinone-associated gene tests](audit/results/Quinone_context.tsv) for the depth comparison.

### Marker distribution and carbon fixation

Run `python3 study_inputs/marker_distribution.py` from the repository root to reproduce the two tables without the article supplements. Add `--supplements supplements` to check Table S2A, the sample key, the 885 screened TPM values, the 2,263 accepted MAG annotations and the CBB_markers worksheet.

- [Marker distribution](audit/results/Marker_distribution.tsv) starts with the 70 primary KOs in the [registry](counts/curated_marker_registry.tsv.gz). A sample counts as positive when its [untransformed TPM](counts/curated_feature_sample_TPM.tsv.gz) is greater than zero after annotation screening (tier `primary`, variant `primary_marker_fractional`). Of 59 detected markers, 53 occur in all 15 samples. The 11 KOs with no accepted catalogue annotation have zero detections and no reported mean TPM. Missing cells within a detected KO trigger an error. Group means include observed zeros. AZ represents one sample and serves as a descriptive comparison. NA-S, NA-M and NA-D denote 5–10, 20–40 and 60–80 cm, respectively. [Whole-KO models](KO_models.R) test differences in relative abundance separately.
- For each KO, the number of carriers counts distinct MAGs with an [accepted DRAM annotation](audit/MAG_calls_reference.tsv). The community and MAG screens use separate annotations. The KO links the two summaries without assigning community reads to individual MAGs.
- [CBB markers in the same genome](audit/results/CBB_carriers.tsv) lists the intersection for K00855 (*prk*), K01601 (*rbcL*) and K01602 (*rbcS*). Each of the 20 genomes contributes one row with its phylum, assembly library and gene IDs. The markers indicate genetic potential associated with the Calvin–Benson–Bassham cycle. Assembly labels record provenance only. The fixed set includes genomes assembled from libraries with unresolved soil identities.

### Changes in carrier abundance

Run `python3 study_inputs/carrier_components.py` from the repository root to regenerate both tables. Add `--check-book supplements/Supplementary_Data_S1.xlsx` to compare the SG and NA topsoils and successive depths in pit NA2 with sections J and K of Phosphatases_NA.

- [Group and carrier shares](audit/results/Carrier_inputs.tsv). For each sample, divide each fragment count by MAG length and express it as a percentage of the sum across the 228 recovered MAGs. Sum these percentages within each group (W) and within its carriers (U). The markers are K17225 (*soxC*) and K01113 (*phoD*) from the screened calls. SG and NA use equal weights for the three topsoils per site. Compute f as U/W after averaging U and W. The table expresses f as a percentage. This ratio can differ from the mean of three sample ratios. C11, C14 and C17 span 5–10, 20–40 and 60–80 cm in NA2.
- [Contributions to each contrast](audit/results/Carrier_components.tsv). The change in U from start to end is (W1 − W0) × (f0 + f1)/2 + (f1 − f0) × (W0 + W1)/2, using f as a fraction. The first term measures change in group abundance and the second measures shifts between carriers and other MAGs within that group. Both terms are in percentage points. The midpoint calculation treats the two endpoints symmetrically and returns their exact difference before rounding. Within-pit comparisons include all five subsoil versus topsoil pairs and both successive subsoil pairs.
- The sum across phyla uses each carrier once. Xanthobacteraceae is nested within Pseudomonadota and is examined separately at family rank. Attribution depends on rank. Contributions of opposite signs can cancel, so small net differences are best read in percentage points. Marker calls stay fixed for every MAG. The decomposition describes relative abundance within this catalogue.

### Variation among forest soil pits

Run `python3 study_inputs/na_profiles.py` from the repository root. Append `--check-book supplements/Supplementary_Data_S1.xlsx` to check sections G–I in Phosphatases_NA and the corresponding carrier shares in P_carriers.

- [Phylum and carrier shares](audit/results/NA_phyla.tsv). For each of the eight Nahuelbuta samples, divide each MAG count by its genome length. Use the sum for all 228 MAGs as the denominator throughout. The three phylum totals include all MAGs assigned to that phylum. The two carrier columns include only MAGs with a screened K01113 call in that phylum. The last column includes carriers from every phylum. AD3 denotes Dormibacterota.
- [Within-pit changes](audit/results/NA_phoD_contrasts.tsv). Subtract the topsoil share from the subsoil share in each pit. The changes in percentage points attributable to Actinomycetota, Pseudomonadota and all other phyla sum to the total change. These five contrasts share three topsoils. The comparison of C14 with C11 addresses a different question from the comparison with C13 and C15 at the same depth.
- [KO dissimilarities](audit/results/NA_KO_distances.tsv). Select all eight samples from the [Bray–Curtis matrix of Hellinger-transformed KO abundances](../soil_analysis/inputs/KO_Hellinger_Bray_15.tsv), checked against the count table by `validation.R`. The C14 row compares NA2 at 20–40 cm with three topsoils (C10–C12), two other samples at 20–40 cm (C13 and C15) and two deeper samples (C16 and C17). These are descriptive distances before the ordination in Fig. S1C. The depth test remains the pit-restricted analysis in Table S3A.

### Lineage and depth comparisons

Run `python3 study_inputs/lineages.py` from the repository root to regenerate eleven tables with Python's standard library. No article workbook is needed for this calculation. The optional `--check-book supplements/Supplementary_Data_S1.xlsx` checks every data cell against the six worksheets below. The full workflow compares 59 results with the [reference tables](audit/results/). Use the supplements accompanying this version of the article.

| Worksheet | Analysis and source | Results |
|---|---|---|
| P_ranks | Rank genomes by mean MAG share separately at each NA depth. Weight samples equally. Divide the sum of means for joint carriers outside the five highest ranks by the sum for all 223 remaining genomes. For the other percentages the denominator includes all 228. | [Partition](audit/results/P_rank_partition.tsv), [ranked genomes](audit/results/P_top_five.tsv), [sample values](audit/results/P_depth_checks.tsv) |
| Carrier_coverage | Divide each physical count by genome length in bp, sum over the selected genomes and scale to a million processed reads using [mapping totals](../soil_analysis/inputs/mapping_counts.tsv). Divide deep by topsoil values within each pit for this index, its all-MAG counterpart and marker TPM. Index ratios cannot be subtracted from TPM ratios to estimate unassigned genes. | [Samples](audit/results/Carrier_samples.tsv), [ratios](audit/results/Carrier_endpoints.tsv) |
| AD3_phosphatases | Scan [DRAM KO calls](audit/AD3_orthologs.tsv.gz) for the two candidate acid phosphatases [K09474](https://www.kegg.jp/entry/K09474) and [K22390](https://www.kegg.jp/entry/K22390) separately from curated markers. Count K01113 and K01077 for comparison. The extract records the MAG, ORF identifier, KO field (dash if blank) and original row number for all 177,263 annotated ORFs in the 62 Dormibacterota MAGs. | [Screen](audit/results/AD3_screen.tsv), [subsets](audit/results/AD3_summary.tsv) |
| soxC_matched | Match [Bradyrhizobium ASV_18 counts](audit/ASV18_iDNA.tsv) from the [bacterial iDNA survey](https://doi.org/10.1016/j.scitotenv.2024.173846) to topsoil metagenomes by soil sample using the library IDs in Soil_inputs. Each bacterial library was rarefied to 9,435 reads. C07 has no retained bacterial library. An ASV does not establish a strain match to a MAG. | [Eight matches](audit/results/soxC_pairs.tsv), [ranges](audit/results/soxC_ranges.tsv), [separate nine-sample contrast](audit/results/soxC_topsoil.tsv) |
| Archaea_depth | Sum the shares of all seven [archaeal MAGs](audit/archaea_tips.tsv) by class and compare each Bathyarchaeia MAG with the same pit's surface sample. | [Class shares](audit/results/Archaea_by_class.tsv) |
| Nitrate_depth | Compare [nitrate N and its source](audit/NA_nitrate.tsv), summed annotation-screened community TPM and MAG shares. Table S1A provides seven measured values. C11 is an estimate matching the mean of the adjacent NA2 layers at 0–5 and 10–20 cm (Soil_donors). The SG–NA comparison of measured concentrations excludes C11. Restrict the MAG comparison to the five assimilatory nitrate reduction markers detected in the community catalogue. Count each carrier once. | [Nitrate and markers](audit/results/Nitrate_markers.tsv) |

[Genome quality and taxonomy](audit/MAG_classification.tsv) are the completeness, contamination, class and family columns from Table S4. The 60-MAG quality subset and the 182-MAG assembly subset are independent selections. [Curated MAG calls](audit/MAG_calls_reference.tsv) and the [other Pst subunits](audit/Pst_components.tsv) define the carrier sets. [Community marker abundances](counts/curated_feature_sample_TPM.tsv.gz) use the primary fractional allocation at marker resolution. The same sample key and physical counts apply to all comparisons.

The eight leave-one-out models refit filtering, TMM offsets and dispersion after each omission. Use the significant count divided by the tested count in each row of [leave_one.tsv](audit/results/leave_one.tsv). All eight NA samples enter the primary model.

### K02361 by preferred name

From the repository root, run the first command with Python 3 alone. The second also checks the article workbook with openpyxl.

~~~sh
python3 study_inputs/k02361.py --check
python3 study_inputs/k02361.py --check --workbook supplements/Supplementary_Data_S1.xlsx
~~~

[The script](k02361.py) joins the [KO assignments](counts/gene_to_KO.tsv.gz) to [eggNOG preferred names](audit/eggNOG_candidates.tsv.gz) by gene ID. Each gene's TPM equals one million times its [read count](counts/gene_counts.tsv.gz) per [base pair](counts/gene_lengths.tsv.gz) divided by the sum of counts per base pair across the **whole catalogue** in that library. The script writes three TSV files to `validation/`. With `--check` it compares them with the archived files linked below.

| Output | Interpretation and location in Supplementary Data S1 |
| --- | --- |
| [Gene TPM](audit/results/K02361_genes.tsv) | 125 genes by 15 libraries, with length and number of valid KO assignments. A dash denotes no preferred name. |
| [Sample TPM](audit/results/K02361_by_sample.tsv) | The four name groups sum to K02361 in Heatmap_TPM D28:R28. The eight Nahuelbuta samples correspond to Isochorismate B18:F25. |
| [Paired contrasts](audit/results/K02361_contrasts.tsv) | Isochorismate B30:F34 gives subsoil minus topsoil TPM within each pit. Row 35 averages C16 − C10 and C17 − C11. NA3 contributes only a 20–40 cm contrast. Row 36 divides each group's mean difference by the total mean difference and multiplies by 100. A decrease gives a negative share. |

The [pooled counts](audit/results/Name_breakdown.tsv) in Name_breakdown rows 7–10 use a different denominator. Each gene contributes its reads divided by the number of valid KO assignments, pooled over all 15 libraries. These percentages describe allocated reads. The paired contrasts use gene TPM, and the script checks each total against the [primary marker table](counts/curated_feature_sample_TPM.tsv.gz). The preferred names identify annotations and cannot distinguish which biosynthetic pathway used the product.

### Expected KO results

| Model | Samples | Tested KOs | Omnibus BH FDR below 0.05 |
|---|---:|---:|---:|
| A_surface | 9 | 6,934 | 923 |
| AB_depth, adjusted for pit | 8 | 7,704 | 2,229 |
| AB_complete_depth, two complete pits | 6 | 7,500 | 1,219 |

The workflow checks the retained KO set against the frozen filtering decisions. Each output file is a separate multiple-testing family. The marker registry and TPM tables include different marker definitions. Use the analysis_variant column when selecting the primary definition.

The soil script fits the first 16 models in Table S3B and writes S3B_environment.tsv. The last four rows are measured-only models. Reproduce those rows with study_inputs/validation.R, using scenarios all-observed-PCA12 and also-no-AZ-PCA11 in validation/observed.tsv.

### Read counts and MAG abundance

[Library statistics](../soil_analysis/inputs/mapping_counts.tsv) and [per-genome counts](counts/mag_counts.tsv.gz) originate from the same alignments. In Fig. S3 the unit is a single quality-filtered read. Divide SAMtools `reads_mapped` by `raw_total_sequences` and multiply by 100. Each mate counts separately. The median across the 15 libraries is 24.4%.

For genome abundances, CoveragePileup 39.06 used `physical=t` and `minmapq=0`. Secondary alignments were excluded. A properly paired fragment counts once. In these 15 libraries the sum across 228 genomes equals `reads_mapped - reads_properly_paired / 2 + supplementary_alignments`. The `pileup_physical` column records the independent total from each log. Divide each genome's physical count by its length, then divide by the sum of all 228 length-normalised counts in that sample. Multiply by 100 for percentages. For the 182-genome comparison, omit MAGs assembled from C03 or C18 and rescale within each sample before ranking.

[Reporting checks](reporting.R) write these tables under `validation/`.

| File | Interpretation |
|---|---|
| mapping_units.tsv | Library-level SAMtools counts, physical counts and sums from the individual MAGs |
| marker_overlap.tsv | Omnibus tests passing BH FDR < 0.05 under both sets of TMM offsets, for all KOs and for the marker panel |
| category_directions.tsv | Sign of the change from 5–10 to 60–80 cm for each complete profile and the two-pit mean. The columns compare screened TPM and whole-KO TMM-CPM. |
| wza_carriers.tsv | Combined relative abundance of the 33 MAGs carrying wza/gfcE |
| ranked_Pst_Ppk1.tsv | Joint carriers among the five most abundant genomes and their contribution to total MAG abundance in each reference set |

The three KO test sheets in Supplementary Data S1 use KO IDs as keys. The two example fields contain gene-level annotations where available. The panel symbol comes from the 70 markers in Table S2A. A blank panel symbol means the KO is outside this panel. For K02361 the catalogue label entC and the panel label entC/menF refer to the same KO.

### Figure sources

| Figure | Input | Check |
|---|---|---|
| 1 | Table S1A and [soil means](plot_data/soil_observed_group_means.tsv) | Panel D uses measured means. The soil PCA uses 144 measurements and 21 estimates. |
| 2 and S1 | [Distances](../soil_analysis/inputs/), [scores and loadings](plot_data/), Tables S3A and S3B | The [ordination script](ordination.R) checks coordinates and writes fitted statistics and axis percentages to validation/ordination_labels.tsv. Surface PCoA displays AZ but the site test uses the three replicated sites. |
| 3 and 4 | [Screened TPM](counts/curated_feature_sample_TPM.tsv.gz) and Heatmap_TPM in Supplementary Data S1 | Select `primary_marker_fractional` and `tier = primary`. Standardize log10(TPM + 1) within each marker using the sample SD. The colour scale ends at ±2.5. Marker_samples covers the tests only. |
| 5 | Table S4, MAG_calls and [physical counts](counts/mag_counts.tsv.gz) | Scale by MAG length and sum across 228 MAGs. Panel B includes phyla with ≥5 genomes and includes zero values in mean marker density. |
| 6 | [Phosphate carrier plot](phosphate_figure.py), P_carriers and MAG_by_sample in Supplementary Data S1 | For each of eight NA libraries, sum each phylum’s share of total MAG abundance. Panel A requires all four Pst components and Ppk1. Panel B requires PhoD. The two groups can overlap. |
| 7 | [Selected markers](audit/Selected_MAG_markers.tsv), [motifs](audit/results/Cox_signatures.tsv) and [31 displayed ORFs](audit/Selected_MAG_neighbourhoods.tsv) | Check gene labels against the calls. Coordinates are 1-based and inclusive. Only MAG156 contig 25 is reversed for display. |
| S2 | [Bacterial tree](../soil_analysis/inputs/bacteria.nwk), [archaeal tree](audit/gtdbtk.ar53.nwk) and [tips](audit/archaea_tips.tsv) | Compare whole-study bacterial means and group-specific archaeal means with MAG_by_sample. |
| S3 | [Mapped and total reads](../soil_analysis/inputs/mapping_counts.tsv) | Compare with MAG_mapping using all quality-filtered reads per sample. |
| S4 | [K10944 proteins and provenance](AmoA/) | See the optional protein analysis below and the accession metadata for reference attribution. |

Fig. 7A and 7C highlight the same carbon fixation and phosphate genes. Fig. 7B uses independent baselines on the same scale, extending just beyond 3% to include the largest observed value (3.114% in C12, NA-S). The dots show individual soils and the bars show group means for groups with replicates.

For Fig. 7C, the four regions use a common 0–11 kb axis. On MAG156 contig 5 the interval covers positions 27,655–38,439, from ppk1 through pstB. The gap between ppk1 and pstS is 4,777 bp. The [Pst component calls](audit/Pst_components.tsv) give the corresponding ORF identifiers. The expanded neighbourhood table in Supplementary Data S1 includes five additional MAG166 ORFs. The curated marker panel in Fig. 7A and the neighbourhood annotations in Fig. 7C serve different purposes.

Figs. 4A and 5B group the PQQ biosynthesis genes pqqA–E with gcd. Any qualifying gene contributes to the category. Among the recovered genomes, 67 have a pqq gene and only MAG089 has gcd. The three genomes in Fig. 7A carry pqq genes and lack gcd.

In Fig. 5B, blank cells indicate no accepted marker in that category. The mean includes genomes with zero hits. The reporting script uses “Hydrogenase homologues” for the archived “Hydrogenase homologs” category.

For Fig. S2 the colour scales show mean relative abundance in parts per thousand on a log10 scale. For each sample, divide each genome's length-normalised count by the total across all 228 MAGs. Average across the 15 samples for panel A or within each group for panel B. Transform each mean as log10(mean fraction × 1,000 + 0.001). The [panel A script](../soil_analysis/figure_C2A.R) uses the two article workbooks when invoked as Rscript soil_analysis/figure_C2A.R supplements validation/Figures.

To regenerate Figs. 2, 7 and S1 after the checks, run `python3 study_inputs/figures.py` with PyMuPDF and set `FIG_FONT_DIR` to the folder containing the Arial, Arial Bold, Arial Italic and Arial Bold Italic TTF files. The PDFs are written to `validation/Figures/`. For Fig. 6 use Python 3 with NumPy, openpyxl and PyMuPDF, plus R with Cairo graphics and Arial installed. Run this command after creating the figure directory above.

~~~sh
python3 study_inputs/phosphate_figure.py supplements/Supplementary_Data_S1.xlsx validation/Figures/Figure_6.pdf --audit-dir validation/figure_6_audit
~~~

The script checks the bars against all 228 MAGs and reports the largest plotting difference in percentage points. The historical root requirements file covers earlier scripts.

#### Figure 5B marker labels

The [reference table](audit/results/Figure5B.tsv) retains the category names used to group hits. The figure labels describe the evidence for each group. The same genes contribute to each pair of labels.

| Archived category | Figure 5B label | Interpretation |
|---|---|---|
| DNRA | Nitrite-to-ammonium reduction | NirBD can reduce nitrite to ammonium in both assimilatory and dissimilatory pathways. The MAG calls in Supplementary Data S1 use the reaction name. |
| Hydroxylamine oxidation | K10535 candidates | Three candidate genes occur in the community catalogue. None qualified in the recovered MAGs. |
| Catecholate siderophore synthesis | Catecholate-related genes | The K02361 product also contributes to menaquinone biosynthesis. |
| Putative CO oxidation | CO dehydrogenase homologues | Any coxS, coxM or coxL homologue counts. Motif assignments apply only to CoxL. |

### Reference genomes

The first column of mag_counts.tsv.gz is labelled Sample and contains 228 MAG IDs. The [genome index](genomes/index.tsv) lists the fixed reference. Each [archive](genomes/) contains 19 genomes in identifier order. To build the reference FASTA, run `gzip -dc study_inputs/genomes/MAG*.fna.gz > MAG_reference.fna` from the repository root.

### Lineage contributions

[The soil and genome script](../soil_analysis/run.R) reads Table S4 and Supplementary Data S1, then writes the following six comparison tables to `soil_results/`. The same calculations use Table C4 and Data C1 in the dissertation workflow.

- [Genome membership](audit/results/soxC_membership.tsv) counts curated *soxC* calls within each MAG. Each carrier contributes its abundance once, regardless of gene copy number.
- [Topsoil comparisons](audit/results/soxC_topsoil.tsv) give the difference between Nahuelbuta and Santa Gracia in percentage points. The denominator for the contribution of Xanthobacteraceae is the difference for all *soxC* carriers. Community KO abundance is measured separately.
- [Phosphate contrasts](audit/results/P_contrasts_pp.tsv) partition C13 minus C15 and C14 minus C15 by phylum for MAGs encoding the complete Pst system and Ppk1 (Fig. 6A).
- [Overlap](audit/results/P_overlap.tsv) reports the abundance of Pst and Ppk1 carriers and of the subset also carrying *phoD*, each relative to all MAGs in the reference set. The last column uses only the Pst and Ppk1 carriers as its denominator.

- [Carrier contributions by phylum](audit/results/P_lineages.tsv) gives eight samples for each reference set. The percentages in columns F–K use all MAGs in the set. The leading phylum is the one with the greatest summed abundance of MAGs encoding PstSCAB and Ppk1. Phyla are ranked individually before grouping the smaller contributions for display.
- [Paired endpoint differences](audit/results/P_pit_changes.tsv) compares 60–80 cm with 5–10 cm within NA1 and NA2. The change in total carrier share equals the change for AD3 plus the change for all other phyla. In both pits AD3 replaced Actinomycetota as the largest contributor in all three sets. Only in the quality subset did the AD3 increase fall short of the decrease in the other phyla combined.

For the *phoD* analysis, column M of the lineage table uses only PstSCAB–Ppk1 carriers outside AD3 as the denominator. Columns N–P partition that percentage among the phyla carrying *phoD*. The last column of the paired table gives the change in that within-group percentage. Supplementary Data S1 reports these calculations in P_carriers, rows 26–71, and the endpoint comparison by phylum in rows 73–98.

The primary reference contains 228 genomes. Two separate checks retain 182 genomes after excluding C03 and C18 assemblies or 60 genomes with at least 90% completeness and less than 5% contamination. Each check keeps the read assignments and rescales within each sample before averaging.

### Sensitivity and marker checks

Figure 2 shows KO composition. Supplementary Data S1 reports the [normalisation checks](audit/results/normalization.tsv) in KO_sensitivity and all eight leave-one-out fits in NA_influence. The primary depth model includes C10 and the seven other NA libraries. Gene-based and KO-based TMM use the same filtered KO set within each design. The overlap counts KOs with FDR below 0.05 under both normalisations.

[Surface_tests](audit/results/Surface_tests.tsv) extracts the five surface markers after correction over all 6,934 tested KOs per contrast. [Pit_markers](audit/results/Pit_markers.tsv) pairs each subsoil library with its own topsoil using screened marker TPM. The five contrasts share three surface samples. [Profile_P](audit/results/Profile_P.tsv) links community *phoD* TPM to the distribution of carriers among 228 MAGs. [P_endpoints](audit/results/P_endpoints.tsv) gives changes in percentage points from 5–10 to 60–80 cm in the two complete profiles. These descriptive comparisons use the primary sample set.

[K05922 allocation](audit/results/K05922_allocation.tsv) reports counts assigned to K05922 after dividing each gene count by its number of valid KO annotations. Also_K06281 is the contribution from genes annotated with both KOs. Other is the sum of the four gene columns. Both percentages use the allocated K05922 count in that row as the denominator. C04-C12 is the subtotal for the replicated surface sites. Exclude this subtotal when aggregating the 15 individual libraries.

The [exploratory comparison of five quinone-related KOs](audit/results/Quinone_context.tsv) covers four NA depth fits. The FDR values come from the full omnibus tests for each fit.

| Question | Data and procedure | Output |
|---|---|---|
| Which libraries were analysed? | [Identity audit](audit/sample_identity.tsv), distances to the 15 retained libraries, independent amplicon profiles and raw-read GC percentages. The comparison supports exclusion without assigning new labels. C02 did not yield a library. | [Sample key](counts/samples.tsv). NA is a site code. Set na.strings="" when reading this key in R. |
| Can the gene and KO tables be joined? | In validation.R link the nucleotide lengths to gene counts by identifier. Split a multi-KO count by its number of valid KOs. Check the KO count matrix, Bray distances and four full-catalogue TMM fits. | Fig. 2 and Table S3A, including the rCLR sensitivity. The primary surface test excludes C01. |
| Which markers enter the tests? | S2B starts from the candidate-filtered TPM table and compares four marker definitions. DRAM and eggNOG candidates in audit retain names and descriptions for the registry KOs. carriers.py records pass/fail and checks the 2,263 accepted primary MAG calls. | validation/S2B.tsv, DRAM_decisions.tsv, eggNOG_decisions.tsv. The registry includes nifD/H/K, with no matching KO records in the catalog. |
| Why are there two dispersion settings? | S3A tests median distances with small-sample bias adjustment. S2B uses median distances after Lingoes correction. Labels are permuted within pits at NA. The seed for each randomized test is 42. | S2B and S3A are checked against separate reference files. |
| How sensitive are KO tests? | Full gene-catalogue TMM is primary. KOref uses all 9,031 KO rows to estimate the alternative offsets before restricting tests to the original family. The leave-one-library analysis re-estimates full-catalogue offsets and filtering. | normalization.tsv, mult_*.tsv, leave_one.tsv and influence.tsv. Each omnibus test has its own BH correction. |
| Are surface associations dependent on estimated values? | Refit soil PCA after excluding C11, C14 and C17, with and without C01. Test gene and KO composition separately and adjust together within each scenario. | observed.tsv and Table S3B. |
| Can Fig. 5B and the phosphate results be checked? | Full DRAM ORF counts per genome are in MAG_ORFs.tsv. Within each eligible phylum, average hits per 1,000 ORFs across all MAGs, including zeroes. Additional Pst components are in Pst_components.tsv. | Figure5B.tsv and P_sensitivity.tsv. The 182-genome diagnostic removes rows and rescales within each sample, keeping the original mappings. |

## How to interpret the marker tables

The differential tests use whole KOs and adjust over the full retained family. Symbols such as hoxH and entC identify registry rows. The heatmaps use screened TPM. Do not assign a whole-KO p value to a screened subset. The two workbooks accompany the article. Download the entire repository at the linked commit before running the commands above.

| Question | Files in audit/results | Check |
|---|---|---|
| Which genes drive K00436? | Marker_scope, Name_breakdown, K00436_filter | One candidate passes the name screen. Replacing the whole-KO row with screened counts excludes it in all three designs. |
| What changes in the two complete profiles? | Isochorismate, [K02361 contrasts](#k02361-by-preferred-name) | Compare means of surface and deep endpoints with and without K02361 (entC/menF). |
| Which pstS values can be ranked together? | Pst_surface | The common ten-library TMM fit and screened TPM are separate descriptive comparisons. |
| Which MAGs have Form I-like signatures? | Cox_signatures | The 341 entries in audit/K03520_coordinates.tsv come from MAG_calls. The script reads the archived assemblies and tests the reported motifs. The broader carrier definition remains separate. |

The four-marker set for the isochorismate comparison comprises K00216, K01252, K02361 and K02363. K10535 has three hao-labelled gene entries with cytochrome descriptions. Neither a category label nor a sequence motif measures metabolic activity.

### AmoA and PmoA comparison

The files in [AmoA](AmoA/) include the five queries, 16 references, accession metadata, alignments and tree. To repeat the alignment and inference, use a separate output directory. The original IQ-TREE 3.1.3 run selected LG+F+G4. Its seed was 42.

~~~sh
mkdir -p validation/proteins
mafft --localpair --maxiterate 1000 --thread 2 study_inputs/AmoA/amoA_pmoA_combined_unaligned.faa > validation/proteins/aligned.faa
trimal -in validation/proteins/aligned.faa -out validation/proteins/trimmed.faa -automated1
iqtree3 -s validation/proteins/trimmed.faa -m MFP -B 1000 --alrt 1000 -T AUTO -seed 42 --prefix validation/proteins/amoA_pmoA_ml
~~~
