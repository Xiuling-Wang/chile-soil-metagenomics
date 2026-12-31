"""Compare community markers with carriers in the fixed 228-genome reference."""
import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path

from marker_distribution import check, inputs, read
from study_keys import sample_key, mag_counts

OUT = Path("validation")
LOCATIONS = {
    "NA_marker_contrasts": ("Carrier_coverage", 33),
    "Carrier_lineages": ("Carrier_coverage", 46),
    "NA_marker_TPM": ("Carrier_coverage", 54),
    "K02361_overlap": ("Isochorismate", 40),
}


def overlap():
    with gzip.open("study_inputs/audit/eggNOG_candidates.tsv.gz", "rt") as stream:
        hits = [r for r in csv.DictReader(stream, delimiter="\t") if r["KO"] == "K02361"]
    names = {r["GeneName"]: r["Name"] for r in hits}
    check(len(names) == len(hits) == 125, "K02361 candidates")
    assigned = defaultdict(set)
    with gzip.open("study_inputs/counts/gene_to_KO.tsv.gz", "rt") as stream:
        next(stream)
        for line in stream:
            g, k, _ = line.rstrip("\r\n").split("\t")
            if k == "K02361":
                check(g in names, g)
            if g in names:
                assigned[g].add(k)
    check(all("K02361" in assigned[g] for g in names), "Assignment mismatch")
    table = [["name", "genes", "also_K02552", "without_K02552",
              "only_K02361", "three_or_more_KOs"]]
    check(set(names.values()) == {"menF", "entC", "dhbC", "-"}, "Unrecognised gene name")
    for label in ("menF", "entC", "dhbC", "-", "All"):
        subset = [assigned[g] for g in names if label == "All" or names[g] == label]
        both = sum("K02552" in ks for ks in subset)
        table.append(["Unnamed" if label == "-" else label, len(subset), both,
                      len(subset) - both, sum(len(ks) == 1 for ks in subset),
                      sum(len(ks) >= 3 for ks in subset)])
    check(table[-1][1:4] == [125, 111, 14], "Check multi-annotated genes")
    return table


def calculate():
    _, _, tpm, genomes, genes, _ = inputs()
    ko = {k: set(v) for k, v in genes.items()}
    for item in read("audit/Pst_components.tsv"):
        ko.setdefault(item["KO"], set()).add(item["MAG"])
    carriers = [set.intersection(*(ko[k] for k in ("K02040", "K02038", "K02037",
                                                   "K02036", "K00937"))),
                ko["K01113"], ko["K01991"], ko["K02361"]]
    labels = ["Pst + Ppk1", "phoD", "wza/gfcE", "K02361"]
    phylum = {m: v["phylum"] for m, v in genomes.items()}
    act = {m for m, p in phylum.items() if p == "Actinomycetota"}
    ad3 = {m for m, p in phylum.items() if p.startswith("Dormibacterota")}
    check([len(act), len(ad3)] == [97, 62], "Reference phyla")
    groups = [act, ad3, set(genomes) - act - ad3]
    lines = [["trait", "carriers", "phyla", "Actinomycetota", "Dormibacterota", "other_phyla"]]
    for name, c in zip(labels, carriers):
        row = [name, len(c), len({phylum[m] for m in c}), *(len(c & g) for g in groups)]
        check(row[1] == sum(row[3:]), name)
        lines.append(row)
    check([r[1] for r in lines[1:]] == [112, 54, 33, 6], "Carrier counts")
    counts = mag_counts()
    lengths = {r["MAG"]: int(r["length_bp"]) for r in read("genomes/index.tsv")}
    check(counts.keys() == lengths.keys() == genomes.keys(), "MAG keys")
    na = [r for r in sample_key() if r["site"] == "NA"]
    top = {r["pit"]: r["sample_id"] for r in na if r["depth_cm"] == "5-10"}
    sub = [r for r in na if r["depth_cm"] != "5-10"]
    check(len(top) == 3 and len(sub) == 5, "NA sample key")
    weights = {r["sample_id"]: {m: int(c[r["sample_id"]]) / lengths[m]
                                for m, c in counts.items()} for r in na}

    def share(k, s):
        return 100 * math.fsum(weights[s][m] for m in ko[k]) / math.fsum(weights[s].values())

    pairs = [["KO", "pit", "surface", "subsoil", "subsoil_cm", "surface_TPM",
              "subsoil_TPM", "surface_share_pct", "subsoil_share_pct", "delta_pp"]]
    for k in ("K02361", "K01991"):
        for row in sub:
            i, j = top[row["pit"]], row["sample_id"]
            a, b = share(k, i), share(k, j)
            check(tpm[k][j] > tpm[k][i], (k, j))
            check(all(tpm[x][j] < tpm[x][i] for x in ("K00360", "K06281")), j)
            pairs.append([k, row["pit"], i, j, row["depth_cm"], tpm[k][i], tpm[k][j],
                          a, b, b - a])
    check([sum(r[9] > 0 for r in pairs[1:] if r[0] == k)
           for k in ("K02361", "K01991")] == [0, 2], "Direction of change")
    markers = ("K00360", "K06281", "K01991", "K02361")
    by_pit = [["pit", "surface", "subsoil", "subsoil_cm",
               *(k + suffix for k in markers for suffix in ("_surface", "_subsoil"))]]
    for row in sub:
        i, j = top[row["pit"]], row["sample_id"]
        by_pit.append([row["pit"], i, j, row["depth_cm"],
                       *(tpm[k][s] for k in markers for s in (i, j))])
    return dict(NA_marker_TPM=by_pit, NA_marker_contrasts=pairs, Carrier_lineages=lines, K02361_overlap=overlap())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-book", type=Path)
    args = parser.parse_args()
    tables = calculate()
    OUT.mkdir(exist_ok=True)
    for key, rows in tables.items():
        with (OUT / (key + ".tsv")).open("w", newline="") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
        print(key, len(rows) - 1, "rows")
    if args.check_book:
        import openpyxl
        book = openpyxl.load_workbook(args.check_book, read_only=True, data_only=True)
        try:
            for key, (tab, start) in LOCATIONS.items():
                rows = tables[key][1:]
                actual = list(book[tab].iter_rows(min_row=start, max_row=start+len(rows)-1,
                                                   max_col=len(rows[0]), values_only=True))
                check(len(actual) == len(rows), key)
                for i, (a, b) in enumerate(zip(actual, rows), start):
                    for j, (x, y) in enumerate(zip(a, b), 1):
                        ok = x == y if isinstance(y, str) else math.isclose(x, y, abs_tol=1e-9)
                        check(ok, (tab, i, j, x, y))
        finally:
            book.close()
        print("All four tables match Supplementary Data S1.")


if __name__ == "__main__":
    main()
