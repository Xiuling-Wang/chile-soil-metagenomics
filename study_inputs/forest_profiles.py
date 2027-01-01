"""Compare forest read recruitment and phoD profiles with the paired soil observations."""
import argparse
import csv
import math
from pathlib import Path
from archaeal_contrasts import compute, table
from study_keys import mag_counts

BATHY = ('MAG149', 'MAG150', 'MAG175', 'MAG183')
GENUS = ('Ca_Nitrosotalea', 'Ca_Nitrososphaera', 'other_N_genera')
CARRIERS = ('Actinomycetota_phoD_pct', 'Pseudomonadota_phoD_pct', 'all_phoD_pct')
INDEX = tuple(m + '_per_Mb_per_million' for m in BATHY)


def calculate(inputs):
    def prior(filename, key='sample'):
        return table(inputs / filename, key)
    ko = prior('Phosphatases_samples.tsv')
    screened = prior('Profile_P.tsv', 'Sample')
    lineages = prior('NA_phyla.tsv')
    members = table('audit/archaea_tips.tsv', 'MAG')
    assert set(BATHY) == {m for m, row in members.items() if row['class'] == 'Bathyarchaeia'}
    assert {r['genus'] for r in members.values() if r['class'] == 'Nitrososphaeria'} == {'Nitrososphaera'}
    mapping = table('../soil_analysis/inputs/mapping_counts.tsv', 'Sample')
    sizes = table('genomes/index.tsv', 'MAG')
    counts = mag_counts()
    amplicons = table('audit/archaeal_amplicons.tsv', 'sample')
    forest = [r for r in compute() if r['pit'].startswith('NA')]
    assert len(forest) == 8
    result = []
    for r in forest:
        s = r['sample']
        assert ko[s]['pit'] == screened[s]['Pit'] == lineages[s]['pit'] == r['pit']
        assert ko[s]['depth_cm'] == screened[s]['Depth_cm'] == lineages[s]['depth_cm'] == r['depth_cm']
        a = int(mapping[s]['raw_total_sequences'])
        # Multiplication by 10^12 reports fragments per Mb per million processed reads.
        ix = [1e12 * int(counts[m][s]) / int(sizes[m]['length_bp']) / a for m in BATHY]
        g = sum(r[k] for k in GENUS)
        assert g + r['N_genus_unassigned'] == r['Nitrososphaeria']
        row = dict(sample=s, pit=r['pit'], depth_cm=r['depth_cm'], processed_reads=a,
                   **dict(zip(INDEX, ix)), sum_per_Mb_per_million=sum(ix), surface=r['surface'],
                   N_reads=r['Nitrososphaeria'], N_named=g, N_unassigned=r['N_genus_unassigned'],
                   **{k:r[k] for k in GENUS}, K01113_TMM_CPM=float(ko[s]['K01113']),
                   screened_phoD_TPM=float(screened[s]['phoD_TPM']),
                   **{k:float(lineages[s][k]) for k in CARRIERS})
        assert math.isclose(row['all_phoD_pct'], float(screened[s]['phoD_all_pct']), abs_tol=1e-8)
        result.append(row)
    by_id = {v['sample']:v for v in result}
    for v in result:
        top = by_id.get(v['surface'])
        if v['depth_cm'] == '5-10':
            assert top is None
        else:
            assert top and top['pit'] == v['pit'] and top['depth_cm'] == '5-10'
        v['indices_above_surface'] = sum(v[k] > top[k] for k in INDEX) if top else 'NA'
        for key in CARRIERS:
            v[key.replace('_pct','_change_pp')] = v[key] - top[key] if top else 'NA'
        u = amplicons[v['sample']]
        n, p = int(u['SILVA_Proteobacteria']), int(u['prokaryotes'])
        assert 0 <= n <= p and p > 0
        v.update(prokaryotes=p, SILVA_Proteobacteria=n, Proteobacteria_16S_pct=100*n/p,
                 Pseudomonadota_MAG_pct=float(lineages[v['sample']]['Pseudomonadota_pct']))
        assert v['Pseudomonadota_phoD_pct'] <= v['Pseudomonadota_MAG_pct']+1e-9
    for v in result:
        top = by_id.get(v['surface'])
        for k in ('Proteobacteria_16S_pct','Pseudomonadota_MAG_pct'):
            v[k.replace('_pct','_change_pp')] = v[k]-top[k] if top else 'NA'
    return sorted(result, key=lambda v:(v['pit'], int(v['depth_cm'].split('-')[0])))


def panels(rows):
    base = ['sample','pit','depth_cm']
    return [('Archaeal_comparison',85,base+['processed_reads',*INDEX,'sum_per_Mb_per_million','indices_above_surface']),
            ('Profile_P',16,base+['K01113_TMM_CPM','screened_phoD_TPM',*CARRIERS,
                                 *(k.replace('_pct','_change_pp') for k in CARRIERS)]),
            ('Profile_P',29,base+['prokaryotes','SILVA_Proteobacteria','Proteobacteria_16S_pct',
                                 'Pseudomonadota_MAG_pct','Pseudomonadota_phoD_pct',
                                 'Proteobacteria_16S_change_pp','Pseudomonadota_MAG_change_pp',
                                 'Pseudomonadota_phoD_change_pp'])]


def check(path, rows):
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for sheet, first, fields in panels(rows):
        data = list(wb[sheet].values)
        for i,r in enumerate(rows,first):
            for j,k in enumerate(fields):
                x, y = r[k], data[i-1][j]
                assert x == y or (isinstance(x,float) and math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-10)), (sheet,i,k,x,y)
    wb.close()
    print('All three forest panels match all eight samples.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check-book', type=Path)
    parser.add_argument('--use-reference', action='store_true', help='Use the archived upstream tables for a standalone check')
    args = parser.parse_args()
    root = Path('validation')
    rows = calculate(Path('audit/results') if args.use_reference else (root.resolve()))
    root.mkdir(exist_ok=True)
    with (root / 'Forest_profiles.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    sub = [r for r in rows if r['surface'] != 'NA']
    assert len(sub) == 5
    print('Subsoil reads by genus and assignment status, pooled for description only')
    print({k:sum(r[k] for r in sub) for k in ('N_reads','N_named',*GENUS,'N_unassigned')})
    print('Higher recruitment indices than in matched topsoil:',sum(r['indices_above_surface'] for r in sub),'of',len(sub)*len(BATHY))
    if args.check_book:
        check(args.check_book,rows)
