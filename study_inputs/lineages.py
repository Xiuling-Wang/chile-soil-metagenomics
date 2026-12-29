"""Calculate sample, lineage and depth contrasts from the archived study inputs.

Run at the repository root. The calculation needs no workbooks. --check-book
independently compares the published spreadsheet with the recalculated rows.
"""
import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from study_keys import mag_counts, sample_key

study = Path('study_inputs')
audit = study / 'audit'
out = Path('validation')
# Table name, worksheet and first Excel data row (one based).
locations = {
    'P_rank_partition': ('P_ranks', 5),
    'P_top_five': ('P_ranks', 13),
    'P_depth_checks': ('P_ranks', 32),
    'Carrier_endpoints': ('Carrier_coverage', 5),
    'Carrier_samples': ('Carrier_coverage', 13),
    'AD3_summary': ('AD3_phosphatases', 5),
    'AD3_screen': ('AD3_phosphatases', 12),
    'soxC_pairs': ('soxC_matched', 5),
    'soxC_ranges': ('soxC_matched', 17),
    'Archaea_by_class': ('Archaea_depth', 5),
    'Nitrate_markers': ('Nitrate_depth', 5),
}


def rows(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def require(test, message):
    if not test:
        raise ValueError(message)


def calculate():
    design = {r['sample_id']: r for r in sample_key()}
    na = [i for i, r in design.items() if r['site'] == 'NA']
    surface = [i for i, r in design.items() if r['depth_cm'] == '5-10' and r['site'] != 'AZ']
    mag = mag_counts()
    ids = set(mag)
    size = {r['MAG']: int(r['length_bp']) for r in rows(study / 'genomes/index.tsv')}
    tax = {r['MAG']: r for r in rows(audit / 'MAG_classification.tsv')}
    info = {r['MAG']: r for r in rows(audit / 'MAG_ORFs.tsv')}
    mapping = {r['Sample']: r for r in rows(Path('soil_analysis/inputs/mapping_counts.tsv'))}
    require(set(size) == set(tax) == set(info) == ids, 'Genome keys disagree')
    require(set(mapping) == set(design), 'Library keys disagree')
    subset = {m for m in ids if info[m]['assembly_library'] not in ('C03', 'C18')}
    strict = {m for m in ids if float(tax[m]['completeness_pct']) >= 90
              and float(tax[m]['contamination_pct']) < 5}
    ad3 = {m for m in ids if info[m]['phylum'].startswith('Dormibacterota')}
    require((len(subset), len(strict), len(ad3)) == (182, 60, 62), 'Reference subsets')
    carriers = defaultdict(set)
    for file in ['MAG_calls_reference.tsv', 'Pst_components.tsv']:
        for r in rows(audit / file):
            carriers[r['KO']].add(r['MAG'])
    joint = set.intersection(*(carriers[k] for k in ['K02040','K02038','K02037','K02036','K00937']))
    pho = carriers['K01113']
    require(len(joint) == 112 and len(joint & ad3) == 47 and not ad3 & pho, 'P carrier sets')
    tpm = {}
    nitrogen = set()
    for r in rows(study / 'counts/curated_feature_sample_TPM.tsv.gz'):
        if r['analysis_variant'] != 'primary_marker_fractional' or r['resolution'] != 'marker':
            continue
        k = r['marker']
        tpm[k, r['sample_id']] = float(r['TPM'])
        if r['category'] == 'Assimilatory nitrate reduction':
            nitrogen.add(k)
    require(nitrogen == {'K00360','K00366','K00367','K00372','K10534'}, 'N marker panel')
    nmag = set.union(*(carriers[k] for k in nitrogen))
    idx, total, abundance, mapped = {}, {}, {}, {}
    for i in design:
        count = int(mapping[i]['raw_total_sequences'])
        mapped[i] = 100 * int(mapping[i]['reads_mapped']) / count
        idx[i] = {m: int(mag[m][i]) / size[m] * 1e6 / count for m in mag}
        total[i] = math.fsum(idx[i].values())
        abundance[i] = {m: 100 * idx[i][m] / total[i] for m in mag}

    def share(i, group):
        return math.fsum(abundance[i][m] for m in group)

    def depth(i):
        return design[i]['depth_cm']

    def pit(i):
        return design[i]['pit']

    result = {}

    def table(name, fields):
        data = []
        result[name] = (fields.split(), data)
        return data

    partition = table('P_rank_partition', 'depth_cm n carriers_top5 all_joint_pct top5_pct top5_joint_pct other_joint_pct other_total_pct joint_within_other_pct phoD_pct')
    ranked = table('P_top_five', 'depth_cm rank MAG phylum mean_pct joint phoD in_182 in_60')
    checks = table('P_depth_checks', 'sample pit depth_cm joint_pct phoD_pct pstS_TPM ppk1_TPM phoD_TPM')
    for d in ('5-10', '20-40', '60-80'):
        group = [i for i in na if depth(i) == d]
        av = {m: mean(abundance[i][m] for i in group) for m in mag}
        top = sorted(mag, key=lambda m: (-av[m], m))[:5]
        other = ids.difference(top)
        def weight(ms):
            return math.fsum(av[m] for m in ms)
        remain = weight(other & joint)
        partition.append([d, len(group), len(joint.intersection(top)), weight(joint), weight(top),
                          weight(joint.intersection(top)), remain, weight(other), 100*remain/weight(other), weight(pho)])
        for rank, m in enumerate(top, 1):
            ranked.append([d, rank, m, info[m]['phylum'], av[m], int(m in joint), int(m in pho),
                           int(m in subset), int(m in strict)])
        for i in group:
            checks.append([i, pit(i), d, share(i,joint), share(i,pho),
                           tpm['K02040',i], tpm['K00937',i], tpm['K01113',i]])

    endpoint = table('Carrier_endpoints', 'KO pit surface deep mapped_surface_pct mapped_deep_pct share_surface_pct share_deep_pct carrier_ratio all_ratio marker_TPM_ratio MAGs')
    samples = table('Carrier_samples', 'KO sample pit depth_cm processed_reads mapped_pct share_pct carrier_index all_index marker_TPM')
    for ko in ('K02361','K01991'):
        ms = carriers[ko]
        scaled = {i: math.fsum(idx[i][m] for m in ms) for i in na}
        for i in na:
            samples.append([ko,i,pit(i),depth(i),int(mapping[i]['raw_total_sequences']),mapped[i],
                            share(i,ms),scaled[i],total[i],tpm[ko,i]])
            if depth(i) == '60-80':
                j, = [s for s in na if pit(s) == pit(i) and depth(s) == '5-10']
                endpoint.append([ko,pit(i),j,i,mapped[j],mapped[i],share(j,ms),share(i,ms),
                                 scaled[i]/scaled[j],total[i]/total[j],tpm[ko,i]/tpm[ko,j],len(ms)])

    hits = defaultdict(list)
    counts = Counter()
    for r in rows(audit / 'AD3_orthologs.tsv.gz'):
        m, k = r['MAG'], r['KO']
        counts[m] += 1
        if k in ('K09474','K22390','K01113','K01077'):
            hits[m].append((k, r['ORF'], int(r['DRAM_row'])))
    require(set(counts) == ad3 and all(counts[m] == int(info[m]['total_ORFs']) for m in ad3),
            'Incomplete AD3 annotations')
    require(all(len(v) == 1 and v[0][0] in ('K09474','K22390') for v in hits.values()), 'Check AD3 calls')
    acid = table('AD3_summary', 'reference_n AD3_n K09474 K22390 either either_and_joint phoD phoA')
    screen = table('AD3_screen', 'MAG assembly ORFs KO ORF DRAM_row joint in_182 in_60')
    for group in (ids,subset,strict):
        detected = group.intersection(hits)
        by_ko = Counter(hits[m][0][0] for m in detected)
        acid.append([len(group),len(group & ad3),by_ko['K09474'],by_ko['K22390'],len(detected),
                     len(detected & joint),by_ko['K01113'],by_ko['K01077']])
    for m in sorted(ad3, key=lambda m: (m not in hits,m)):
        screen.append([m,info[m]['assembly_library'],counts[m],*(hits[m][0] if m in hits else ('-','-','-')),
                       int(m in joint),int(m in subset),int(m in strict)])

    sox = carriers['K17225']
    fam = {m for m in ids if tax[m]['family'] == 'Xanthobacteraceae'}
    four = sox & fam
    require((len(sox), len(fam), len(four)) == (10,5,4), 'soxC membership')
    pairs = table('soxC_pairs', 'sample site bacterial_library ASV18_reads bacterial_reads ASV18_pct four_pct family_pct four_within_family_pct soxC_TPM')
    ranges = table('soxC_ranges', 'site n ASV18_min_pct ASV18_max_pct four_min_pct four_max_pct soxC_min_TPM soxC_max_TPM')
    for r in rows(audit / 'ASV18_iDNA.tsv'):
        i = r['sample_id']
        a,b = int(r['ASV18_reads']),int(r['bacterial_reads'])
        pairs.append([i,design[i]['site'],r['bacterial_library'],a,b,100*a/b,share(i,four),
                      share(i,fam),100*share(i,four)/share(i,fam),tpm['K17225',i]])
    require([p[0] for p in pairs] == [i for i in surface if i != 'C07'], 'Matched soils')
    for site in ('SG','LC','NA'):
        group = [p for p in pairs if p[1] == site]
        ranges.append([site,len(group),*(op(p[j] for p in group) for j in (5,6,9) for op in (min,max))])
    for col in (2,4,6):
        require(all(a[col+1] < b[col] for a,b in zip(ranges,ranges[1:])), 'Ranges overlap')

    arch = {r['MAG'] for r in rows(audit / 'archaea_tips.tsv')}
    bathy = {m for m in arch if tax[m]['class'] == 'Bathyarchaeia'}
    nit = {m for m in arch if tax[m]['class'] == 'Nitrososphaeria'}
    require((len(arch),len(bathy),len(nit)) == (7,4,2), 'Archaeal classes')
    ar = table('Archaea_by_class','sample pit depth_cm archaea_pct Bathyarchaeia_pct Nitrososphaeria_pct Thermoplasmata_pct Bathy_within_arch_pct Nitro_within_arch_pct Bathy_above_surface_n')
    nr = table('Nitrate_markers','sample pit depth_cm nitrate_N_mg_kg '+' '.join(k+'_TPM' for k in sorted(nitrogen))+' sum_TPM MAGs carriers_pct nitrate_source')
    nitrate = {r['sample_id']:r for r in rows(audit/'NA_nitrate.tsv')}
    for i in na:
        j, = [s for s in na if pit(s) == pit(i) and depth(s) == '5-10']
        count = sum(abundance[i][m] > abundance[j][m] for m in bathy) if j != i else '-'
        a,b,n = share(i,arch),share(i,bathy),share(i,nit)
        ar.append([i,pit(i),depth(i),a,b,n,share(i,arch-bathy-nit),100*b/a,100*n/a,count])
        values = [tpm[k,i] for k in sorted(nitrogen)]
        nr.append([i,pit(i),depth(i),float(nitrate[i]['nitrate_N_mg_kg']),*values,
                   math.fsum(values),len(nmag),share(i,nmag),nitrate[i]['source']])
    return result


def check_book(path, data):
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        for name, (fields, records) in data.items():
            tab, start = locations[name]
            actual = list(book[tab].iter_rows(min_row=start, max_row=start+len(records)-1,
                                              max_col=len(fields), values_only=True))
            require(len(actual) == len(records), name)
            for n, (expected, row) in enumerate(zip(records,actual), start):
                for j,(a,b) in enumerate(zip(expected,row),1):
                    same = a == b or (isinstance(a,(float,int)) and isinstance(b,(float,int))
                                      and math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-10))
                    require(same, f'{tab} row {n} column {j}: {a} vs {b}')
    finally:
        book.close()
    print(f'{len(data)} tables matched the supplementary workbook.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-book',type=Path)
    args = parser.parse_args()
    output = calculate()
    require(set(output) == set(locations), 'Table list')
    out.mkdir(exist_ok=True)
    for name,(headers, records) in output.items():
        require(all(len(r)==len(headers) for r in records), name)
        with (out/(name+'.tsv')).open('w',newline='') as f:
            writer = csv.writer(f, delimiter='\t', lineterminator='\n')
            writer.writerow(headers)
            writer.writerows(records)
    if args.check_book:
        check_book(args.check_book, output)
    print(f'Wrote {len(output)} tables to {out}/')
