"""Within-pit contrasts and surface marker tests. Run from the repository root."""
from pathlib import Path
from collections import defaultdict
import csv, gzip

src = Path("study_inputs")
out = Path("validation")


def read(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(sheet, header, data):
    with (out / (sheet + ".tsv")).open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


# Extract adjusted P values after testing the full filtered KO set.
def tests(contrast):
    path = Path("KO_results") / ("A_surface_" + contrast + ".tsv")
    return {r["KO"]: r for r in read(path)}


primary = tests("omnibus")
alt = {r["KO"]: r["q"] for r in read(out / "mult_A_surface.tsv")}
pairs = [tests(k) for k in ("NA_vs_SG", "LC_vs_SG", "NA_vs_LC")]
assert len(primary) == 6934 and all(t.keys() == primary.keys() for t in [alt, *pairs])
surface = []
for ko, gene in [("K02567", "napA"), ("K00368", "nirK"), ("K05922", "hydrogenase marker"),
                 ("K17225", "soxC"), ("K02040", "pstS")]:
    surface.append([ko, gene, primary[ko]["FDR"], alt[ko], pairs[0][ko]["logFC"],
                    *(t[ko]["FDR"] for t in pairs)])
save("Surface_tests", "KO Marker Site_FDR KOref_site_FDR log2FC_NA_vs_SG FDR_NA_vs_SG FDR_LC_vs_SG FDR_NA_vs_LC", surface)

na = {r["sample_id"]: (r["pit"], r["depth_cm"]) for r in read(src / "counts/samples.tsv")
      if r["site"] == "NA"}
top = {p: s for s, (p, d) in na.items() if d == "5-10"}
tpm = {}
for r in read(src / "counts/curated_feature_sample_TPM.tsv.gz"):
    if r["analysis_variant"] == "primary_marker_fractional" and r["tier"] == "primary":
        k = r["sample_id"], r["marker"]
        if k[1] in {"K02361", "K01991", "K00360", "K01113"}:
            assert k not in tpm
            tpm[k] = float(r["TPM"])
contrasts = []
for s, (pit, depth) in na.items():
    if s == top[pit]:
        continue
    for ko, label in [("K02361", "isochorismate synthase"), ("K01991", "wza/gfcE"), ("K00360", "nasB")]:
        a, b = tpm[top[pit], ko], tpm[s, ko]
        contrasts.append([pit, top[pit], s, depth, ko, label, a, b, b-a])
assert len(contrasts) == 15 and len(top) == 3
save("Pit_markers", "Pit Surface Subsoil Subsoil_cm KO Marker Surface_TPM Subsoil_TPM Change_TPM", contrasts)

# Denominator is the sum of length-normalised counts for all 228 recovered MAGs.
phy = {r["MAG"]: r["phylum"] for r in read(src / "audit/MAG_ORFs.tsv")}
sizes = {r["MAG"]: float(r["length_bp"]) for r in read(src / "genomes/index.tsv")}
counts = {r["Sample"]: r for r in read(src / "counts/mag_counts.tsv.gz")}
genes = defaultdict(set)
for name in ("MAG_calls_reference", "Pst_components"):
    for r in read(src / ("audit/" + name + ".tsv")):
        genes[r["MAG"]].add(r["KO"])
pst = {"K02040", "K02038", "K02037", "K02036"}
complete = {m for m in phy if pst <= genes[m]}
joint = {m for m in complete if "K00937" in genes[m]}
pho = {m for m in phy if "K01113" in genes[m]}
act = {m for m in phy if phy[m] == "Actinomycetota"}
ad3 = {m for m in phy if "Dormibacterota" in phy[m]}
pseudo = {m for m in phy if phy[m] == "Pseudomonadota"}
assert len(phy) == 228 and len(joint) == 112 and len(pho) == 54
ref = {r["library"]: r for r in read(out / "P_by_library.tsv") if r["MAGs"] == "228"}
profiles, endpoints = [], []
values = {}
for s, (pit, depth) in na.items():
    mass = {m: float(counts[m][s])/sizes[m] for m in phy}
    total = sum(mass.values())

    def pct(ids):
        return 100 * sum(mass[m] for m in sorted(ids)) / total

    fractions = [pct(t) for t in (joint & act, joint & ad3, joint, pho)]
    assert abs(fractions[2] - float(ref[s]["joint_pct"])) < 1e-8
    assert abs(fractions[3] - float(ref[s]["phoD_pct"])) < 1e-8
    values[s] = fractions
    profiles.append([pit, s, depth, *fractions, pct(pseudo), pct(pseudo & pho),
                     100*pct(pseudo & pho)/pct(pseudo), tpm[s, "K01113"]])
for s, (pit, depth) in na.items():
    if depth == "60-80":
        endpoints.append([pit, top[pit], s, *(b-a for a, b in zip(values[top[pit]], values[s]))])
assert len(endpoints) == 2
save("Profile_P", "Pit Sample Depth_cm Joint_Actino_pct Joint_AD3_pct Joint_all_pct phoD_all_pct "
     "Pseudo_pct Pseudo_phoD_pct phoD_in_Pseudo_pct phoD_TPM", profiles)
save("P_endpoints", "Pit Surface Deep Joint_Actino_pp Joint_AD3_pp Joint_all_pp phoD_all_pp", endpoints)
print("Phyla with complete Pst, complete Pst + Ppk1 or PhoD:",
      *(len({phy[m] for m in ids}) for ids in (complete, joint, pho)))
