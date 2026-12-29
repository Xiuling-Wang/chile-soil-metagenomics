"""Partition changes in soxC and phoD carrier shares within the recovered MAG catalogue."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
from study_keys import sample_key, mag_counts

root = Path("study_inputs")
audit = root / "audit"
out = Path("validation")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def profiles():
    design = sample_key()
    counts = mag_counts()
    size = {r["MAG"]: int(r["length_bp"]) for r in read(root / "genomes/index.tsv")}
    phylum = {r["MAG"]: r["phylum"] for r in read(audit / "MAG_ORFs.tsv")}
    family = {r["MAG"]: r["family"] for r in read(audit / "MAG_classification.tsv")}
    calls = read(audit / "MAG_calls_reference.tsv")
    require(len(counts) == 228 and counts.keys() == size.keys() == phylum.keys() == family.keys(),
            "Inconsistent MAG catalogue")
    markers = {gene: {r["MAG"] for r in calls if r["KO"] == ko}
               for gene, ko in [("soxC", "K17225"), ("phoD", "K01113")]}
    require([len(g) for g in markers.values()] == [10, 54]
            and all(g <= counts.keys() for g in markers.values()), "Screened marker sets")
    samples = {r["sample_id"]: r for r in design}
    units = {name: [name] for name in samples}
    raw = {}
    for s in samples:
        v = {m: int(row[s]) / size[m] for m, row in counts.items()}
        total = math.fsum(v.values())
        require(total > 0 and min(v.values()) >= 0, s)
        raw[s] = {m: 100 * x / total for m, x in v.items()}
    for site in ["SG", "NA"]:
        units[site] = [s for s, r in samples.items() if r["site"] == site and r["depth_cm"] == "5-10"]
        require(len(units[site]) == 3, site)

    def pct(label, members):
        return mean(math.fsum(raw[s][m] for m in members) for s in units[label])

    # Contributions use percentages of all MAGs for W and a fraction for f.
    levels, changes = [], []

    def contrast(gene, start, end, group, members, rank):
        carrying = members & markers[gene]
        w0, w1 = (pct(key, members) for key in [start, end])
        u0, u1 = (pct(key, carrying) for key in [start, end])
        require(min(w0, w1) > 0, (group, start, end))
        a, b = u0 / w0, u1 / w1
        require(0 <= min(a, b) <= max(a, b) <= 1, group)
        levels.append([gene, start, end, w0, w1, rank, group, 100*a, 100*b, u0, u1])
        x, y = (w1 - w0) * (a + b) / 2, (b - a) * (w0 + w1) / 2
        require(math.isclose(x+y, u1-u0, abs_tol=1e-12), (group, x, y))
        return [gene, start, end, u0, u1, rank, group, x, y, u1-u0]

    fam = "Xanthobacteraceae"
    group = {m for m in counts if family[m] == fam}
    require(len(group) == 5 and len(group & markers["soxC"]) == 4, fam)
    changes.append(contrast("soxC", "SG", "NA", fam, group, "Family"))
    # Each subsoil is compared with its own topsoil. Also compare adjacent
    # subsoils in the two pits with a 60–80 cm sample.
    pairs = [(g, "SG", "NA") for g in markers]
    for s, row in samples.items():
        if row["site"] != "NA" or row["depth_cm"] == "5-10":
            continue
        for depth in (["5-10"] if row["depth_cm"] == "20-40" else ["5-10", "20-40"]):
            ref, = [t for t, r in samples.items() if r["pit"] == row["pit"] and r["depth_cm"] == depth]
            pairs.append(("phoD", ref, s))
    require(len(pairs) == 9, pairs)
    for gene, start, end in pairs:
        rows = []
        for p in sorted({phylum[m] for m in markers[gene]}):
            members = {m for m in counts if phylum[m] == p}
            rows.append(contrast(gene, start, end, p, members, "Phylum"))
        changes.extend(rows)
        a, b, x, y, net = (math.fsum(r[j] for r in rows) for j in (3, 4, 7, 8, 9))
        require(math.isclose(pct(start, markers[gene]), a, abs_tol=1e-10)
                and math.isclose(pct(end, markers[gene]), b, abs_tol=1e-10)
                and math.isclose(b-a, x+y, abs_tol=1e-10), (gene, start, end))
        changes.append([gene, start, end, a, b, "Sum", "All phyla", x, y, net])
    return {
        "Carrier_inputs": ("gene start end W0_pct W1_pct rank group f0_pct f1_pct U0_pct U1_pct", levels),
        "Carrier_components": ("gene start end U0_pct U1_pct rank group "
                               "group_abundance_pp within_group_pp net_pp", changes)
    }


def subset(row):
    # The workbook shows the site contrast and successive NA2 horizons.
    return tuple(row[1:3]) in {("SG", "NA"), ("C11", "C14"), ("C14", "C17")}


def check(tables, file):
    import openpyxl
    book = openpyxl.load_workbook(file, read_only=True, data_only=True)
    try:
        rows = list(book["Phosphatases_NA"].values)
        for (key, (_, data)), start, cols in zip(tables.items(), [90, 112],
                                                   [(0, 1, 2, 3, 4, 5, 6, 7, 8), (0, 1, 2, 3, 4, 7, 6, 8, 9)],
                                                   strict=True):
            part = [r for r in data if subset(r)]
            require(len(part) == (19 if start == 90 else 23), "Workbook row count")
            for i, record in enumerate(part, start):
                for j, col in enumerate(cols):
                    x, y = record[col], rows[i - 1][j]
                    equal = y == x if isinstance(x, str) else (
                        isinstance(y, (int, float)) and math.isclose(x, y, abs_tol=1e-9))
                    require(equal, (key, i, j+1, x, y))
    finally:
        book.close()
    print("All carrier inputs and components in sections J and K match the workbook.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-book", type=Path)
    args = parser.parse_args()
    tables = profiles()
    out.mkdir(exist_ok=True)
    for name, (header, data) in tables.items():
        with (out / (name + ".tsv")).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
    if args.check_book:
        check(tables, args.check_book)
