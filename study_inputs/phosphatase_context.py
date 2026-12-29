"""Rebuild the topsoil and K09474 comparisons in Supplementary Data S1.

Run from the project root after KO_models.R and phosphatases.R. The workbook
with observations is Tables_S1-S4.xlsx. The second workbook is used only by
--check-book to validate the results and nitrate provenance.
"""
import argparse
import csv
import gzip
import math
from pathlib import Path
from statistics import mean

import openpyxl
from study_keys import sample_key, mag_counts

folder = Path("study_inputs")
audit = folder / "audit"
counts = folder / "counts"
out = Path("validation")
sheets = Path("supplements")
sites = ("SG", "LC", "NA")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def assignments():
    # Divide each gene's count among its valid KO assignments, as in the
    # original count table. Retain the denominator when auditing a subset.
    hits = {}
    secondary = set()
    with gzip.open(counts / "gene_to_KO.tsv.gz", "rt") as stream:
        for line in stream:
            if not any(x in line for x in ("\tK01113\t", "\tK09474\t", "\tK19302\t")):
                continue
            gene, ko, copies = line.rstrip().split("\t")
            if ko == "K19302":
                secondary.add(gene)
            else:
                require(gene not in hits, "Overlapping or duplicate target genes")
                hits[gene] = (ko, int(copies))
    acid = {g for g, (k, n) in hits.items() if k == "K09474"}
    require(len(acid) == 90 and len(acid & secondary) == 49, "K09474 membership")
    require(all(hits[g][1] == 1 + (g in secondary) for g in acid), "Other co-assignments")
    with gzip.open(counts / "gene_counts.tsv.gz", "rt") as stream:
        fields = next(stream).strip().split("\t")[1:]
        data = {s: [0., 0., 0.] for s in fields}
        seen = set()
        for line in stream:
            gene, row = line.split("\t", 1)
            if gene not in hits:
                continue
            require(gene not in seen, "Duplicate gene")
            seen.add(gene)
            ko, n = hits[gene]
            index = 0 if ko == "K01113" else 1 + (gene in secondary)
            for s, v in zip(fields, row.split(), strict=True):
                data[s][index] += int(v) / n
    require(seen == hits.keys(), "Missing counts")
    return data


def calculate():
    design = sample_key()
    top = [r for r in design if r["site"] in sites and r["depth_cm"] == "5-10"]
    require(len(top) == 9, "Topsoil libraries")
    obs = openpyxl.load_workbook(sheets / "Tables_S1-S4.xlsx", read_only=True, data_only=True)
    soil = {r[0]: r for r in obs["Table S1A"].iter_rows(min_row=4, max_row=18, values_only=True)}
    obs.close()
    require(soil["C11"][9] is None and soil["C11"][15] is None, "C11 measurements")
    values = assignments()
    offsets = {(r["analysis"], r["sample_id"]): float(r["effective_library_size"])
               for r in read(counts / "TMM_offsets.tsv")}
    test, = [r for r in read(Path("KO_results/A_surface_omnibus.tsv")) if r["KO"] == "K01113"]
    mag = mag_counts()
    length = {r["MAG"]: int(r["length_bp"]) for r in read(folder / "genomes/index.tsv")}
    taxon = {r["MAG"]: r["phylum"] for r in read(audit / "MAG_ORFs.tsv")}
    carriers = {r["MAG"] for r in read(audit / "MAG_calls_reference.tsv") if r["KO"] == "K01113"}
    require(len(carriers) == 54 and carriers <= mag.keys() == taxon.keys() == length.keys(),
            "Reference catalogue or carrier set")
    samples = []
    for r in top:
        s = r["sample_id"]
        require(soil[s][1] == r["site"] and soil[s][3] == r["depth_cm"], s)
        normalized = {m: int(mag[m][s]) / length[m] for m in mag}
        total = math.fsum(normalized.values())

        def share(phylum=None):
            return 100 * math.fsum(normalized[m] for m in carriers
                                   if phylum is None or taxon[m] == phylum) / total

        samples.append([s, r["site"], soil[s][9], values[s][0] * 1e6 / offsets["A_surface", s],
                        share(), share("Actinomycetota"), share("Pseudomonadota")])
    summary = []
    for site in sites:
        group = [r for r in samples if r[1] == site]
        ph = [r[2] for r in group if r[2] is not None]
        require(len(group) == 3 and len(ph) == (2 if site == "NA" else 3), "pH availability")
        summary.append([site, len(group), len(ph), mean(ph)] +
                       [mean(r[j] for r in group) for j in range(3, 7)])
    depth = read(out / "Phosphatases_samples.tsv")
    subset = []
    for r in depth:
        s = r["sample"]
        _, single, shared = values[s]
        factor = 1e6 / offsets["AB_depth", s]
        require(math.isclose((single + shared) * factor, float(r["K09474"]), abs_tol=1e-8), s)
        subset.append([s, r["pit"], r["depth_cm"], single, shared, single + shared,
                       100 * shared / (single + shared), factor * single])
    require(len(subset) == 8, "NA samples")
    return {
        "phoD_topsoil": (30, "sample site measured_pH K01113_CPM phoD_pct Actinomycetota_pct Pseudomonadota_pct", samples),
        "phoD_sites": (41, "site n n_pH mean_pH mean_K01113_CPM phoD_pct Actinomycetota_pct Pseudomonadota_pct", summary),
        "K09474_assignments": (48, "sample pit depth_cm single_count shared_count assigned_count shared_pct single_CPM", subset)
    }, float(test["FDR"]), soil


def validate(tables, fdr, soil):
    book = openpyxl.load_workbook(sheets / "Supplementary_Data_S1.xlsx", read_only=True, data_only=True)
    sheet = list(book["Phosphatases_NA"].values)
    for key, (start, _, data) in tables.items():
        for i, row in enumerate(data, start):
            for j, val in enumerate(row):
                value = sheet[i-1][j]
                if isinstance(val, (int, float)):
                    require(math.isclose(val, value, rel_tol=1e-10, abs_tol=1e-9), (key, i, j+1))
                else:
                    require(value == val, (key, i, j+1))
    require(f"FDR = {fdr:.3f}" in sheet[43][0], "Surface test")
    nitrate = {r["sample_id"]: r for r in read(audit / "NA_nitrate.tsv")}
    donor = list(book["Soil_donors"].values)[7]
    require(donor[0] == "C11" and "NO" in donor[1], "Nitrate donors")
    for s, obs in nitrate.items():
        expected = mean([donor[4], donor[6]]) if s == "C11" else soil[s][15]
        require(math.isclose(float(obs["nitrate_N_mg_kg"]), expected, abs_tol=1e-8), s)
        require(obs["source"] == ("Estimated" if s == "C11" else "Measured"), s)
    book.close()
    print("All three comparison tables, the surface test and nitrate sources match.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-book", action="store_true")
    args = parser.parse_args()
    tables, fdr, soil = calculate()
    for key, (_, fields, rows) in tables.items():
        with (out / (key + ".tsv")).open("w", newline="") as handle:
            tab = csv.writer(handle, delimiter="\t", lineterminator="\n")
            tab.writerow(fields.split())
            tab.writerows(rows)
    print("K01113 topsoil FDR", fdr)
    if args.check_book:
        validate(tables, fdr, soil)
