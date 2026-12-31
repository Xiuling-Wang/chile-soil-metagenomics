"""Reconstruct community marker occurrence and CBB co-carriage from the study inputs."""
import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from study_keys import sample_key

ROOT = Path("study_inputs")
CBB = {"K00855": "prk", "K01601": "rbcL", "K01602": "rbcS"}
GROUPS = ("AZ", "SG", "LC", "NA-S", "NA-M", "NA-D")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(filename):
    path = ROOT / filename
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def keyed(rows, key):
    ans = {r[key]: r for r in rows}
    check(len(ans) == len(rows), f"Duplicate {key}")
    return ans


def group(row):
    if row["site"] != "NA":
        return row["site"]
    return {"5-10": "NA-S", "20-40": "NA-M", "60-80": "NA-D"}[row["depth_cm"]]


def inputs():
    samples = {r["sample_id"]: group(r) for r in sample_key()}
    panel = keyed([r for r in read("counts/curated_marker_registry.tsv.gz")
                   if r["tier"] == "primary"], "KO")
    counts = keyed(read("audit/results/eggNOG_summary.tsv"), "KO")
    check(len(panel) == 70 and panel.keys() <= counts.keys(), "Incomplete marker registry")
    eligible = {k for k in panel if int(counts[k]["accepted"]) > 0}
    values = defaultdict(dict)
    for row in read("counts/curated_feature_sample_TPM.tsv.gz"):
        if row["analysis_variant"] != "primary_marker_fractional" or row["tier"] != "primary":
            continue
        k, s, v = row["marker"], row["sample_id"], float(row["TPM"])
        check(s not in values[k] and v >= 0 and math.isfinite(v), (k, s, v))
        values[k][s] = v
    # Only a KO with no accepted catalogue hit can lack a matrix row.
    check(values.keys() == eligible, "Check the 59 screened rows against the annotation audit")
    for k, v in values.items():
        check(v.keys() == samples.keys(), f"Missing or unexpected sample for {k}")
    genomes = keyed(read("audit/MAG_ORFs.tsv"), "MAG")
    check(set(genomes) == {f"MAG{i:03d}" for i in range(1, 229)}, "Incomplete MAG list")
    calls = keyed(read("audit/MAG_calls_reference.tsv"), "GeneName")
    check(len(calls) == 2263, "Incomplete accepted MAG annotations")
    genes = defaultdict(lambda: defaultdict(list))
    for gene, row in calls.items():
        m, k = row["MAG"], row["KO"]
        check(m in genomes and k in panel, (gene, m, k))
        genes[k][m].append(gene)
    return panel, samples, values, genomes, genes, calls


def summarize(panel, samples, values, genomes, genes):
    by_ko = []
    for k, record in panel.items():
        # Leave group means empty where the annotation filter gave no matrix row.
        detected = [s for s, v in values.get(k, {}).items() if v > 0]
        row = {"KO": k, "symbol": record["symbol"], "samples_positive": len(detected),
               "carrier_MAGs": len(genes[k])}
        for g in GROUPS:
            ids = [s for s in samples if samples[s] == g]
            row[g + "_positive"] = sum(s in detected for s in ids)
            row[g + "_mean_TPM"] = mean(values[k][s] for s in ids) if k in values else ""
        by_ko.append(row)
    shared = {r["KO"] for r in by_ko if r["samples_positive"] == len(samples)}
    chosen = sorted(set.intersection(*(set(genes[k]) for k in CBB)))
    carriers = []
    for m in chosen:
        origin = genomes[m]["assembly_library"]
        check(origin in samples or origin in ("C03", "C18"), (m, origin))
        row = {"MAG": m, "phylum": genomes[m]["phylum"], "assembly_library": origin,
               "assembly_label": f"{origin} ({samples.get(origin, 'unresolved')})"}
        for k, symbol in CBB.items():
            row[symbol + "_ORFs"] = len(genes[k][m])
            row[symbol + "_IDs"] = ", ".join(sorted(genes[k][m]))
        carriers.append(row)
    check(len(shared) == 53 and sum(r["samples_positive"] > 0 for r in by_ko) == 59,
          "Unexpected distribution across the 15 samples")
    check(shared >= set(CBB) | {"K02567", "K00368", "K05922", "K17225", "K02040"},
          "Check the shared set")
    check(len(carriers) == 20 and set(chosen) >= {"MAG122", "MAG138", "MAG156"},
          "Check within-MAG co-carriage")
    print(f"{len(shared)} of {len(values)} screened KOs in all {len(samples)} samples.")
    print(f"{len(chosen)} of {len(genomes)} MAGs with all three CBB markers:",
          dict(Counter(r["phylum"] for r in carriers)))
    return by_ko, carriers


def verify(directory, samples, values, calls, by_ko, carriers):
    import openpyxl

    tables = openpyxl.load_workbook(directory / "Tables_S1-S4.xlsx", read_only=True, data_only=True)
    book = openpyxl.load_workbook(directory / "Supplementary_Data_S1.xlsx", read_only=True, data_only=True)
    try:
        def rows(w, tab, first, last):
            return list(w[tab].iter_rows(min_row=first, max_row=last, values_only=True))

        def same(actual, expected):
            return actual == expected or (isinstance(expected, float) and actual is not None
                                          and math.isclose(actual, expected, abs_tol=0.00000051))

        def compare(rows_, target, where):
            check(len(rows_) == len(target), f"Row count at {where}")
            for idx, (r, expected) in enumerate(zip(rows_, target)):
                check(len(r) >= len(expected) and all(same(x, y) for x, y in zip(r, expected)),
                      (where, idx, r, expected))

        table = rows(tables, "Table S2A", 4, 73)
        expected = {r["KO"]: r for r in by_ko}
        check({r[2] for r in table} == expected.keys(), "KO keys in Table S2A")
        for r in table:
            k = r[2]
            check(r[8:10] == (expected[k]["samples_positive"], expected[k]["carrier_MAGs"]), k)
        key = rows(tables, "Table S1A", 4, 18)
        check([r[0] for r in key] == list(samples), "Table S1A sample keys")
        for r in key:
            check(group({"site": r[1], "depth_cm": r[3]}) == samples[r[0]], r[0])
        heat = rows(book, "Heatmap_TPM", 4, 63)
        check(heat[0][3:18] == tuple(samples), "Heatmap sample order")
        check({r[1] for r in heat[1:]} == values.keys(), "Screened KO identifiers")
        for r in heat[1:]:
            compare([r[3:18]], [[values[r[1]][s] for s in samples]], r[1])
        accepted = rows(book, "MAG_calls", 4, 2266)
        check({(r[0], r[2], r[4]) for r in accepted} ==
              {(v["MAG"], v["KO"], g) for g, v in calls.items()}, "MAG annotations")
        summary = [[k, symbol, expected[k]["samples_positive"], expected[k]["carrier_MAGs"],
                    *[expected[k][g + "_mean_TPM"] for g in GROUPS]] for k, symbol in CBB.items()]
        compare(rows(book, "CBB_markers", 5, 7), summary, "CBB marker rows")
        joint = [[r["MAG"], r["phylum"], r["assembly_label"],
                  *[r[s + "_ORFs"] for s in CBB.values()],
                  *[r[s + "_IDs"] for s in CBB.values()]] for r in carriers]
        compare(rows(book, "CBB_markers", 12, 31), joint, "CBB genome rows")
        print("Matched both workbooks, all 885 TPM cells, 2,263 MAG calls and 20 joint carriers.")
    finally:
        tables.close()
        book.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplements", type=Path, help="Folder containing both article workbooks")
    args = parser.parse_args()
    panel, samples, values, genomes, genes, calls = inputs()
    by_ko, carriers = summarize(panel, samples, values, genomes, genes)
    if args.supplements:
        verify(args.supplements, samples, values, calls, by_ko, carriers)
    out = Path("validation")
    out.mkdir(exist_ok=True)
    for name, rows in (("Marker_distribution", by_ko), ("CBB_carriers", carriers)):
        with (out / (name + ".tsv")).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
