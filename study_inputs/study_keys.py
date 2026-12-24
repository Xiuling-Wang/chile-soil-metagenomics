"""Read the fixed study keys without changing raw files or model terms."""
import csv
import gzip
import re
from pathlib import Path

BASE = Path("study_inputs/counts")


def sample_key(path=BASE / "samples.tsv"):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 15:
        raise ValueError("Expected 15 samples")
    for i, row in zip([1, *range(4, 18)], rows):
        if row["site"] == "NB":
            row["site"] = "NA"
        row["pit"] = re.sub(r"^NB([1-3])$", r"NA\1", row["pit"] or "")
        site = "AZ" if i == 1 else "SG" if i < 7 else "LC" if i < 10 else "NA"
        depth = "5-10" if i < 13 else "20-40" if i < 16 else "60-80"
        if row != dict(sample_id=f"C{i:02}", site=site, pit=site+str((i-1)%3+1), depth_cm=depth):
            raise ValueError(f"Unexpected site, pit, depth or sample ID at C{i:02}")
    return rows


def mag_counts():
    # The original count export labels its genome identifier column 'Sample'.
    with gzip.open(BASE / "mag_counts.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    counts = {r["Sample"]: r for r in rows}
    if len(rows) != 228 or set(counts) != {f"MAG{i:03}" for i in range(1,229)}:
        raise ValueError("Expected one count row per reference MAG")
    return counts
