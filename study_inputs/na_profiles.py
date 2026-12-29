"""Recover the Nahuelbuta contrasts from the original MAG and KO tables.

Run from the repository root. Optionally compare the results with sections
G–I in Supplementary Data S1. No workbook is needed to generate the tables.
"""
import argparse
import csv
import math
from pathlib import Path
from study_keys import sample_key, mag_counts

root = Path("study_inputs")
audit = root / "audit"
matrix = Path("soil_analysis/inputs/KO_Hellinger_Bray_15.tsv")
out = Path("validation")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def profiles():
    design = sample_key()
    samples = {r["sample_id"]: r for r in design if r["site"] == "NA"}
    top = {r["pit"]: s for s, r in samples.items() if r["depth_cm"] == "5-10"}
    require(len(samples) == 8 and len(top) == 3, "Depth design")
    counts = mag_counts()
    size = {r["MAG"]: int(r["length_bp"]) for r in read(root / "genomes/index.tsv")}
    phylum = {r["MAG"]: r["phylum"] for r in read(audit / "MAG_ORFs.tsv")}
    carriers = {r["MAG"] for r in read(audit / "MAG_calls_reference.tsv") if r["KO"] == "K01113"}
    require(len(carriers) == 54 and carriers <= counts.keys() == size.keys() == phylum.keys(),
            "Incomplete catalogue or marker list")
    phyla = sorted(set(phylum.values()))
    act, ad3, pse = "Actinomycetota", "Dormibacterota (AD3)", "Pseudomonadota"
    shares = {}
    for s, sample in samples.items():
        raw = {m: int(row[s]) / size[m] for m, row in counts.items()}
        total = math.fsum(raw.values())
        require(total > 0, s)

        def percent(ids, group=None):
            return 100 * math.fsum(raw[m] for m in ids
                                   if group is None or phylum[m] == group) / total

        all_phyla = {p: percent(counts, p) for p in phyla}
        require(math.isclose(math.fsum(all_phyla.values()), 100), s)
        shares[s] = [s, sample["pit"], sample["depth_cm"],
                     all_phyla[act], all_phyla[ad3], all_phyla[pse],
                     percent(carriers, act), percent(carriers, pse), percent(carriers)]
        require(max(all_phyla.values()) == max(shares[s][3:6]), "Other dominant phylum")
    paired = []
    for s, row in shares.items():
        ref = top[row[1]]
        if s == ref:
            continue
        a, b, overall = [row[j] - shares[ref][j] for j in (6, 7, 8)]
        paired.append([row[1], ref, s, row[2], a, b, overall - a - b, overall])
    require(len(paired) == 5, "Missing same-pit contrast")

    # Compare all eight samples in the original Bray–Curtis matrix. No
    # projection, Lingoes correction or new hypothesis test enters this step.
    records = read(matrix)
    distances = {r["sample_id"]: r for r in records}
    ids = {r["sample_id"] for r in design}
    require(len(records) == len(ids) and distances.keys() == ids, "KO sample IDs")
    for s in ids:
        require(distances[s].keys() == ids | {"sample_id"}, s)
        for t in ids:
            x = float(distances[s][t])
            require(0 <= x <= 1 and (s != t or x == 0) and
                    math.isclose(x, float(distances[t][s])), (s, t))
    ko = [[s, *(float(distances[s][t]) for t in samples)] for s in samples]
    return {
        "NA_phyla": (60, "sample pit depth_cm Actinomycetota_pct AD3_pct Pseudomonadota_pct "
                     "Actinomycetota_phoD_pct Pseudomonadota_phoD_pct all_phoD_pct", list(shares.values())),
        "NA_phoD_contrasts": (71, "pit topsoil subsoil depth_cm Actinomycetota_pp "
                              "Pseudomonadota_pp other_phyla_pp all_phoD_pp", paired),
        "NA_KO_distances": (79, "sample " + " ".join(samples), ko),
    }


def check(tables, file):
    import openpyxl
    book = openpyxl.load_workbook(file, read_only=True, data_only=True)
    try:
        rows = list(book["Phosphatases_NA"].values)
        for key, (start, header, data) in tables.items():
            if key == "NA_KO_distances":
                require(list(rows[start - 2][1:]) == header.split()[1:], "KO column IDs")
            for i, record in enumerate(data, start):
                for j, x in enumerate(record):
                    y = rows[i - 1][j]
                    equal = y == x if isinstance(x, str) else (
                        isinstance(y, (int, float)) and math.isclose(x, y, abs_tol=1e-9))
                    require(equal, (key, i, j + 1, x, y))
        # The main carrier table lists all, Actinomycetota and Pseudomonadota in H–J.
        original = list(book["P_carriers"].values)[3:11]
        for row, other in zip(tables["NA_phyla"][2], original, strict=True):
            require(row[:2] == list(other[:2]), row[0])
            for j, k in [(8, 7), (6, 8), (7, 9)]:
                require(math.isclose(row[j], other[k], abs_tol=1e-8), (row[0], j))
    finally:
        book.close()
    print("All NA profiles, paired contributions and KO distances match the workbook.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-book", type=Path)
    args = parser.parse_args()
    tables = profiles()
    out.mkdir(exist_ok=True)
    for name, (_, header, data) in tables.items():
        with (out / (name + ".tsv")).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
    if args.check_book:
        check(tables, args.check_book)
