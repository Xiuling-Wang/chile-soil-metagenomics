# Regional differentiation and genomic context of soil microbial resource-use potential along the Chilean Coastal Cordillera

## Journal article

Download the repository and place the two article supplements, `Tables_S1-S4.xlsx` and `Supplementary_Data_S1.xlsx`, in `supplements/` at the repository root. Follow the [article workflow](study_inputs/README.md#rebuild-the-reported-results) from that root.

The workflow starts from archived counts and marker tables. The [sample key](study_inputs/counts/samples.tsv) identifies the 15 samples used in comparisons. Raw reads for the 17 sequenced libraries are available from [ENA PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235).

- [Read counts and MAG abundance](study_inputs/README.md#read-counts-and-mag-abundance) explains the two counting units. The [article checks](study_inputs/reporting.R) compare the 15 libraries, both TMM references, paired depth contrasts and the top five genomes in each layer.
- [Figure sources](study_inputs/README.md#figure-sources) link all eleven figures to their inputs. The [Fig. 5B label key](study_inputs/README.md#figure-5b-marker-labels) matches archived categories to the terms used in the article. The [phosphate plot](study_inputs/phosphate_figure.py) reproduces Fig. 6. The [other plotting script](study_inputs/figures.py) regenerates Figs. 2, 7 and S1. The [Fig. 7C regions](study_inputs/audit/Selected_MAG_neighbourhoods.tsv) include the complete phosphate transport gene cluster in MAG156.
- [Lineage contributions](study_inputs/README.md#lineage-contributions) link the topsoil difference in *soxC* carrier abundance to Xanthobacteraceae and partition the phosphate carrier differences among the three mid-depth samples. The AmoA evidence is in Fig. S4.
- [Phosphate carriers by phylum](study_inputs/audit/results/P_lineages.tsv) and [paired differences](study_inputs/audit/results/P_pit_changes.tsv) separate changes in the leading carrier phylum from changes in total carrier abundance across three reference sets.
- [K02361 depth contrasts](study_inputs/README.md#k02361-by-preferred-name) partition the change in isochorismate synthase abundance by eggNOG preferred name. Run `python3 study_inputs/k02361.py --check` from the repository root to reproduce [the paired differences](study_inputs/audit/results/K02361_contrasts.tsv) without the article workbooks.
- [Archaeal class comparisons](study_inputs/README.md#archaeal-class-comparisons) compare independent iDNA amplicon and metagenome profiles from 15 soils. Within the three forest pits, the analysis separates changes in the total archaeal share from the contributions of individual classes and compares AD3 with Actinomycetota. [Matched forest profiles](study_inputs/README.md#archaeal-lineages-and-phosphatase-carriers-in-matched-forest-soils) link genus assignments, recruitment of four Bathyarchaeia genomes and changes in *phoD* carriers to each soil pit.
- [Forest depth contrasts](study_inputs/README.md#forest-depth-contrasts) gives the three depth comparisons for seven markers, including nasB and pgaC/icaA, in the primary and sensitivity models.
- [Community markers and recovered carriers](study_inputs/README.md#community-markers-and-recovered-carriers) compares the four marker contrasts within forest soil pits, trait distributions across phyla and overlapping isochorismate synthase assignments.
- [Marker distribution and carbon fixation](study_inputs/README.md#marker-distribution-and-carbon-fixation) compares how often a marker occurs in the 15 soil samples with how many of the 228 recovered genomes carry it. The [CBB table](study_inputs/audit/results/CBB_carriers.tsv) identifies genomes carrying *prk*, *rbcL* and *rbcS* together.
- [Marker evidence](study_inputs/README.md#how-to-interpret-the-marker-tables) covers hydrogenase candidates, isochorismate synthase, phosphate uptake and CO dehydrogenase homologues.
- [Phosphatases in topsoils and along soil profiles](study_inputs/README.md#phosphatases-at-nahuelbuta) compares *phoD* carriers across sites and community phosphatase genes within pits. The analyses distinguish measured pH, total carbon and independently measured organic carbon, and separate genes assigned only to K09474 from those also assigned to K19302.
- [Variation among forest soil pits](study_inputs/README.md#variation-among-forest-soil-pits) links the abundance of the main phyla to within-pit changes in *phoD* carriers and pairwise differences in KO composition at Nahuelbuta.
- [Changes in carrier abundance](study_inputs/README.md#changes-in-carrier-abundance) shows how to separate changes in the abundance of a taxon from changes in the fraction of its abundance represented by *soxC* or *phoD* carriers.
- [Genome and marker contrasts](study_inputs/README.md#lineage-and-depth-comparisons) cover the contribution of the five most abundant genomes, coverage of gene carriers per million processed reads, candidate phosphatases in AD3, the matched bacterial survey, archaeal classes and nitrate assimilation. Run `python3 study_inputs/lineages.py` from the repository root for the eleven tables without the article workbooks.
- [Reference genomes](study_inputs/README.md#reference-genomes) include 228 MAGs and their assembly records.

## Separate dissertation archive · Chapter 4

- [Soil analysis code](soil_analysis/README.md) reproduces the soil ordination, the models in Table C3B, genome contributions and marker summaries. The environmental models use 11 soil variables, with a six-variable sensitivity analysis. The soil inputs exclude phosphorus assays and derived ratios. Phosphorus acquisition and storage genes remain in the functional analyses.
- [Zenodo 1.1.5](https://doi.org/10.5281/zenodo.25698333) provides **Tables C1–C4** and **Data C1–C4**. The `MAG_reads` sheet in Data C1 provides genome lengths and mapped reads for 228 MAGs across 15 libraries. Data C1 also identifies the MAGs encoding phosphate uptake and storage together and the lineages contributing to the *soxC* carrier contrast. The supplementary figures appear in the dissertation. See also [all data releases](https://doi.org/10.5281/zenodo.23192642).
- [ENA PRJEB123235](https://www.ebi.ac.uk/ena/browser/view/PRJEB123235) contains the raw reads for 17 libraries. Abundances use C01 and C04–C17 against a fixed reference of 228 MAGs. Of these genomes, 46 were assembled from C03 or C18.
- The three-site surface test uses nine libraries from SG, LC and NA. The primary surface soil model also includes C01 (AZ). The NA depth analysis uses eight libraries, including six from complete profiles.

## Earlier analyses

The [October checks](checks.md), [October figure guide](figs.md) and [November analysis](release_2026-11-05/README.md) record earlier workflows. Their descriptions of input availability apply only to those snapshots.

The [15-library guide](release_2026-11-05/README.md), [code manifest](release_2026-11-05/CODE_MANIFEST.json) and [input manifest](release_2026-11-05/INPUT_MANIFEST.json) document the preceding study workflow and its larger intermediate files. The [figure guide](dissertation_v21/README.md) covers an earlier Figure 22. Use the soil analysis directory for the corrected soil data and the current genome and marker tables.

The [earlier figure guide](figs.md), `script/figures.py`, and the root `CODE_MANIFEST.json` describe the earlier manuscript snapshot. The [October synchronization tag](https://github.com/Xiuling-Wang/chile-soil-metagenomics/tree/thesis-sync-2026-10-23) and [v49 tag](https://github.com/Xiuling-Wang/chile-soil-metagenomics/tree/v49) retain those code states.

## Supporting measurements

Library mapping percentages (Figure C3) and the labelled bacterial phylogeny (Figure C2A). See [reproduction instructions](soil_analysis/README.md#supporting-measurements).
