"""Compare recalculated estimates with the public reference, allowing rounding."""
from pathlib import Path
import csv,math
def equal(x,y):
    if x==y:return True
    try:return math.isclose(float(x),float(y),abs_tol=1e-8,rel_tol=1e-7)
    except ValueError:return False
required = (
    'Archaeal_comparison.tsv',
    'Forest_profiles.tsv',
    'NA_marker_pairwise.tsv',
    'NA_marker_TPM.tsv',
    'NA_marker_contrasts.tsv',
    'Carrier_lineages.tsv',
    'K02361_overlap.tsv',
    'Marker_distribution.tsv',
    'CBB_carriers.tsv',
    'Carrier_inputs.tsv',
    'Carrier_components.tsv',
    'NA_phyla.tsv',
    'NA_phoD_contrasts.tsv',
    'NA_KO_distances.tsv',
    'phoD_topsoil.tsv',
    'phoD_sites.tsv',
    'K09474_assignments.tsv',
    'Phosphatases_tests.tsv',
    'Phosphatases_samples.tsv',
    'Phosphatases_paired.tsv',
    'AD3_screen.tsv',
    'AD3_summary.tsv',
    'Archaea_by_class.tsv',
    'Carrier_endpoints.tsv',
    'Carrier_samples.tsv',
    'Nitrate_markers.tsv',
    'P_depth_checks.tsv',
    'P_rank_partition.tsv',
    'P_top_five.tsv',
    'soxC_pairs.tsv',
    'soxC_ranges.tsv',
    'Cox_signatures.tsv',
    'DRAM_summary.tsv',
    'Figure5B.tsv',
    'Isochorismate.tsv',
    'K00436_filter.tsv',
    'K02361_by_sample.tsv',
    'K02361_contrasts.tsv',
    'K02361_genes.tsv',
    'K05922_allocation.tsv',
    'Marker_scope.tsv',
    'Name_breakdown.tsv',
    'P_by_library.tsv',
    'P_endpoints.tsv',
    'P_sensitivity.tsv',
    'Pit_markers.tsv',
    'Profile_P.tsv',
    'Pst_surface.tsv',
    'Quinone_context.tsv',
    'Surface_tests.tsv',
    'eggNOG_summary.tsv',
    'leave_one.tsv',
    'normalization.tsv',
    'observed.tsv',
)
base = Path("study_inputs/audit/results")
genome_tables = ('soxC_membership.tsv', 'soxC_topsoil.tsv', 'P_overlap.tsv', 'P_contrasts_pp.tsv',
                 'P_lineages.tsv', 'P_pit_changes.tsv')
required += genome_tables
def output(name):
    return (Path("soil_results") if name in genome_tables else Path("validation")) / name
files = [p for name in required for p in (base/name, output(name))]
missing = [str(f) for f in files if not f.is_file()]
if missing:
    raise FileNotFoundError("Run the workflow from the repository root. Missing files: " + ", ".join(missing))
for name in required:
    path = base/name
    with path.open() as a,output(name).open() as b:
        expected=list(csv.reader(a,delimiter='\t'))
        actual=list(csv.reader(b,delimiter='\t'))
        if not expected or len(actual)!=len(expected):raise ValueError(path.name)
        for i,(x,y) in enumerate(zip(expected,actual),1):
            if len(x)!=len(y) or not all(equal(c,d)for c,d in zip(x,y)):
                raise ValueError((path.name,i))
        print(path.name,len(expected)-1,'rows matched')
print(f"All {len(required)} reference tables matched.")
