"""Rebuild the K02361 contribution to the paired depth contrasts in Supplementary Data S1."""
import argparse
import csv
import gzip
import math
from collections import Counter
from pathlib import Path

from study_keys import sample_key

BASE = Path("study_inputs")
COUNTS = BASE / "counts"
AUDIT = BASE / "audit"
OUT = Path("validation")
NAMES = ("menF", "entC", "dhbC", "-")
COLUMNS = ["menF", "entC", "dhbC", "Unnamed", "Total K02361"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def matches(actual, expected, key):
    require(len(actual) == len(expected), f"{key}: column count")
    for i, (a, b) in enumerate(zip(actual, expected), 1):
        if isinstance(b, (float, int)):
            ok = a is not None and math.isclose(float(a), b, abs_tol=1e-8, rel_tol=1e-9)
        else:
            ok = a == b
        require(ok, f"{key}, column {i}: {a!r} vs {b!r}")


def marker_rows(path, field="KO"):
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row[field] == "K02361":
                yield row


def read_catalogue(samples):
    tags = list(marker_rows(AUDIT / "eggNOG_candidates.tsv.gz"))
    names = {row["GeneName"]: row["Name"] for row in tags}
    mappings = list(marker_rows(COUNTS / "gene_to_KO.tsv.gz"))
    multiplicity = {row["GeneName"]: int(row["n_valid_KO"]) for row in mappings}
    require(len(names) == len(tags) == len(mappings) == 125 and names.keys() == multiplicity.keys(),
            "K02361 annotations must match 125 unique catalogue genes")
    require(set(names.values()) == set(NAMES), "Unexpected preferred name")

    # Every gene in a library contributes to the TPM denominator.
    lengths = {}
    with gzip.open(COUNTS / "gene_lengths.tsv.gz", "rb") as f:
        for line in f:
            gene, bp = line.split()
            if gene in lengths or int(bp) <= 0:
                raise ValueError(f"Invalid or duplicate gene length: {gene!r}")
            lengths[gene] = int(bp)
    denominators = [0.0] * len(samples)
    keep = {}
    ids = {k.encode() for k in names}
    with gzip.open(COUNTS / "gene_counts.tsv.gz", "rb") as f:
        matches(next(f).decode().split(), ["GeneName", *samples], "Count header")
        for line in f:
            gene, *fields = line.split()
            bp = lengths.pop(gene)
            if len(fields) != len(samples):
                raise ValueError(f"Incomplete count row: {gene!r}")
            counts = list(map(int, fields))
            for j, n in enumerate(counts):
                denominators[j] += n / bp
            if gene in ids:
                keep[gene.decode()] = bp, counts
    require(not lengths and keep.keys() == names.keys(), "Count and length IDs differ")
    require(min(denominators) > 0, "Empty library")

    genes = []
    allocated = Counter()
    for gene in sorted(keep):
        bp, counts = keep[gene]
        name, nk = names[gene], multiplicity[gene]
        # Fractional KO counts apply only to Name_breakdown.
        allocated[name] += sum(counts) / nk
        values = [1e6 * (n / bp) / d for n, d in zip(counts, denominators)]
        genes.append([gene, name, bp, nk, *values])
    sizes = Counter(names.values())
    pooled = [["K02361", k, 1, sizes[k], allocated[k], 100 * allocated[k] / sum(allocated.values())]
              for k in sorted(NAMES)]
    return genes, pooled


def summarise(key, genes):
    values, by_sample = {}, []
    for j, row in enumerate(key):
        sample = row["sample_id"]
        groups = [math.fsum(g[4 + j] for g in genes if g[1] == k) for k in NAMES]
        values[sample] = [*groups, math.fsum(groups)]
        by_sample.append([sample, row["site"], row["pit"], row["depth_cm"], *values[sample]])
    primary = [r for r in marker_rows(COUNTS / "curated_feature_sample_TPM.tsv.gz", "marker")
               if r["tier"] == "primary" and r["analysis_variant"] == "primary_marker_fractional"]
    require(len(primary) == len(values) and {r["sample_id"] for r in primary} == values.keys(),
            "Marker sample IDs differ")
    for row in primary:
        sid = row["sample_id"]
        matches([row["TPM"]], [values[sid][-1]], f"{sid} primary marker TPM")

    # Match each subsoil to the topsoil in the same pit. NA3 has no deep sample.
    top = {pit: sid for sid, site, pit, depth, *_ in by_sample if site == "NA" and depth == "5-10"}
    contrasts, deep = [], []
    for sid, site, pit, depth, *abundance in by_sample:
        if site != "NA" or depth == "5-10":
            continue
        ref = top[pit]
        change = [b - a for a, b in zip(values[ref], abundance)]
        contrasts.append([f"{sid} − {ref}", *change])
        if depth == "60-80":
            deep.append(change)
    require(len(contrasts) == 5 and len(deep) == 2, "Unexpected depth pairs")
    means = [math.fsum(col) / len(deep) for col in zip(*deep)]
    shares = [100 * change / means[-1] for change in means]
    contrasts.extend([["Mean (60–80 cm)", *means], ["Share of net rise (%)", *shares]])
    return by_sample, contrasts


def check_workbook(path, samples, contrasts, pooled):
    from openpyxl import load_workbook
    wb = load_workbook(path, read_only=True, data_only=True)
    try:
        def check(sheet, start, rows):
            cells = list(wb[sheet].iter_rows(min_row=start, max_row=start + len(rows) - 1,
                                             max_col=len(rows[0]), values_only=True))
            require(len(cells) == len(rows), f"Missing rows in {sheet}")
            for i, (actual, expected) in enumerate(zip(cells, rows), start):
                matches(actual, expected, f"{sheet} row {i}")

        na = [[f"{sid} / {pit} / " + depth.replace("-", "–"), *v]
              for sid, site, pit, depth, *v in samples if site == "NA"]
        check("Isochorismate", 17, [["Sample / pit / depth", *COLUMNS], *na])
        check("Isochorismate", 29, [["Subsoil − topsoil", *COLUMNS], *contrasts])
        check("Name_breakdown", 7, pooled)
        check("Heatmap_TPM", 4, [["Panel", "KO", "Marker", *[r[0] for r in samples]]])
        check("Heatmap_TPM", 28, [["Fig. 4A", "K02361", "entC / menF", *[r[-1] for r in samples]]])
        endpoints = []
        for pit in ("NA1", "NA2"):
            v = {r[3]: r[-1] for r in samples if r[2] == pit}
            endpoints.append([pit, v["5-10"], v["60-80"]])
        endpoints.append(["Mean", *(sum(pair) / 2 for pair in zip(*[r[1:] for r in endpoints]))])
        check("Isochorismate", 11, [["K02361", pit, s, d, 100 * (d / s - 1)] for pit, s, d in endpoints])
    finally:
        wb.close()
    print("S1 matched: Isochorismate (75 values plus 3 endpoint rows), Heatmap_TPM and Name_breakdown.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with archived TSVs")
    parser.add_argument("--workbook", type=Path, help="also check the article XLSX file (requires openpyxl)")
    args = parser.parse_args()
    key = sample_key()
    ids = [r["sample_id"] for r in key]
    genes, pooled = read_catalogue(ids)
    samples, contrasts = summarise(key, genes)
    if args.check:
        with (AUDIT / "results/Name_breakdown.tsv").open() as f:
            ref = [r for r in csv.reader(f, delimiter="\t") if r[0] == "K02361"]
        require(len(ref) == len(pooled), "Unexpected number of K02361 names")
        for old, new in zip(ref, pooled):
            matches(old, new, "Pooled counts for " + new[1])
    tables = {
        "K02361_genes.tsv": [["GeneName", "Name", "length_bp", "n_valid_KO", *ids], *genes],
        "K02361_by_sample.tsv": [["sample_id", "site", "pit", "depth_cm", *COLUMNS], *samples],
        "K02361_contrasts.tsv": [["Contrast", *COLUMNS], *contrasts],
    }
    OUT.mkdir(exist_ok=True)
    for name, rows in tables.items():
        if args.check:
            with (AUDIT / "results" / name).open(encoding="utf-8") as f:
                ref = list(csv.reader(f, delimiter="\t"))
            require(len(rows) == len(ref), f"Row count differs in {name}")
            for i, (x, y) in enumerate(zip(ref, rows), 1):
                matches(x, y, f"{name} row {i}")
        with (OUT / name).open("w", newline="", encoding="utf-8") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
        print(name, len(rows) - 1, "rows matched" if args.check else "rows written")
    if args.workbook:
        check_workbook(args.workbook, samples, contrasts, pooled)


if __name__ == "__main__":
    main()
