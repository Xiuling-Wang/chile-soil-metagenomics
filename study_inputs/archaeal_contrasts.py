"""Class shares in two independent DNA datasets. Run from the repository root."""
import argparse
import csv
import math
from pathlib import Path
from study_keys import mag_counts, sample_key

def table(path, key):
    with Path('study_inputs', path).open(newline='') as stream:
        rows = list(csv.DictReader(stream,delimiter='\t'))
    out = {r[key]:r for r in rows}
    assert len(out)==len(rows)
    return out

def compute():
    meta = sample_key()
    amp = table('audit/archaeal_amplicons.tsv','sample')
    sizes = table('genomes/index.tsv','MAG')
    arch = table('audit/archaea_tips.tsv','MAG')
    mags = mag_counts()
    ph = table('audit/MAG_ORFs.tsv','MAG')
    assert set(ph)==set(mags) and len(mags)==228
    ad = [m for m in ph if ph[m]['phylum'].startswith('Dormibacterota')]
    act = [m for m in ph if ph[m]['phylum']=='Actinomycetota']
    assert len(ad)==62 and act
    assert list(amp)==[s['sample_id'] for s in meta] and len({r['idna'] for r in amp.values()})==15
    assert len(arch)==7 and set(mags)==set(sizes)
    bath = [m for m,r in arch.items() if r['class']=='Bathyarchaeia']
    nit = [m for m,r in arch.items() if r['class']=='Nitrososphaeria']
    assert len(bath)==4 and len(nit)==2 and {arch[m]['order'] for m in bath}=={'40CM-2-53-6'}
    output = {}
    surfaces = {}
    by_mag = {}
    for sample in meta:
        k = sample['sample_id']
        pit = sample['pit']
        r = amp[k]
        p,a,b,n,u = [int(r[c]) for c in ('prokaryotes','archaea','Bathyarchaeia','Nitrososphaeria','class_unassigned')]
        assert p>=a>=b+n+u and a>0 and min(b,n,u)>=0
        w = {m:float(row[k])/int(sizes[m]['length_bp']) for m,row in mags.items()}
        total = sum(w.values())
        assert total>0
        by_mag[k] = {m:100*w[m]/total for m in arch}
        A = sum(by_mag[k].values())
        B = sum(by_mag[k][m] for m in bath)
        N = sum(by_mag[k][m] for m in nit)
        assert A>0
        row = dict(sample=k,pit=pit,depth_cm=sample['depth_cm'],idna=r['idna'],prokaryotes=p,
                   archaea=a,Bathyarchaeia=b,Nitrososphaeria=n,class_unassigned=u,
                   arch_16S_pct=100*a/p,arch_MAG_pct=A,B_MAG_all_pct=B,
                   B_16S_arch_pct=100*b/a,B_bound_pct=100*(b+u)/a,B_MAG_arch_pct=100*B/A,
                   N_16S_arch_pct=100*n/a,N_MAG_arch_pct=100*N/A)
        fields = ['surface','delta_arch_pp','delta_B_pp','B_fraction_of_rise_pct','B_higher_n']
        if sample['depth_cm']=='5-10':
            surfaces[pit]=k
            row.update(dict.fromkeys(fields,'NA'))
        else:
            assert sample['site']=='NA'
            ref = surfaces[pit]
            da = A-output[ref]['arch_MAG_pct']
            db = B-output[ref]['B_MAG_all_pct']
            higher = sum(by_mag[k][m]>by_mag[ref][m] for m in bath)
            # Contributions are changes in shares of ALL reference MAGs, not ratios within archaea.
            row.update(zip(fields,[ref,da,db,100*db/da if da>0 else '',higher]))
        c,g,h,z,t,q,x,y = [int(r[j]) for j in ('compatible_unassigned','Ca_Nitrososphaera',
            'Ca_Nitrosotalea','N_genus_unassigned','Thermoplasmata','Thermoprotei','Actinobacteriota','AD3')]
        assert u>=c>=0 and min(g,h,z,t,q,x,y)>=0 and g+h+z<=n and b+n+u+t+q<=a and x+y<=p-a
        row.update(compatible_unassigned=c,B_compatible_bound_pct=100*(b+c)/a,
                   Ca_Nitrososphaera=g,Ca_Nitrosotalea=h,other_N_genera=n-g-h-z,N_genus_unassigned=z,
                   Thermoplasmata=t,Thermoprotei=q,Actinobacteriota=x,AD3=y,
                   Actino_16S_all_pct=100*x/p,AD3_16S_all_pct=100*y/p,
                   Actino_MAG_all_pct=100*sum(w[m] for m in act)/total,
                   AD3_MAG_all_pct=100*sum(w[m] for m in ad)/total)
        changes = ['delta_arch_16S_pp','B_16S_contribution_pct','N_16S_contribution_pct',
                   'Thermoplasmata_contribution_pct','Thermoprotei_contribution_pct','remaining_16S_pct']
        if row['surface']=='NA':
            row.update(dict.fromkeys(changes,'NA'))
        else:
            refrow = output[row['surface']]
            def change(col):
                return 100*(row[col]/p-refrow[col]/refrow['prokaryotes'])
            da16 = change('archaea')
            assert da16>0 and da>0
            parts = [100*change(f)/da16 for f in ('Bathyarchaeia','Nitrososphaeria','Thermoplasmata','Thermoprotei')]
            row.update(zip(changes,[da16,*parts,100-sum(parts)]))
        output[k]=row
    return list(output.values())

def sections(rows):
    keys=list(rows[0])
    return [(5,keys[:10],rows),(24,[keys[0],keys[1],*keys[9:17]],rows),
            (43,keys[:3]+keys[17:22],rows[10:]),
            (52,keys[:2]+keys[22:24]+[keys[7]]+keys[24:28]+[keys[5]],rows[7:]),
            (64,keys[:3]+[keys[17]]+keys[36:42],rows[10:]),
            (73,keys[:3]+[keys[4]]+keys[30:36],rows[7:])]

def check(path,rows):
    import openpyxl
    book=openpyxl.load_workbook(path,read_only=True,data_only=True)
    sheet=list(book['Archaeal_comparison'].values)
    for top,fields,part in sections(rows):
        for i,r in enumerate(part,top):
            for j,key in enumerate(fields):
                x,y=r[key],sheet[i-1][j]
                assert x==y or isinstance(x,float) and math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-13),(i,key,x,y)
    for i,r in enumerate(list(book['Archaea_depth'].values)[4:12]):
        v=rows[7+i]
        assert v['sample']==r[0]
        for key,j in [('arch_MAG_pct',3),('B_MAG_all_pct',4),('B_MAG_arch_pct',7),('N_MAG_arch_pct',8)]:
            assert math.isclose(v[key],r[j],abs_tol=0.000051),(i,key,v[key],r[j])
    book.close()
    print('Verified six panels, five within-pit contrasts per assay and eight forest samples.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check-book',type=Path)
    args=parser.parse_args()
    rows=compute()
    path=Path('validation/Archaeal_comparison.tsv')
    path.parent.mkdir(exist_ok=True)
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    if args.check_book:
        check(args.check_book,rows)
    for key in ['B_16S_arch_pct','B_MAG_arch_pct','B_bound_pct','B_compatible_bound_pct','B_fraction_of_rise_pct','B_higher_n']:
        vals=[r[key] for r in rows[10:]]
        print(key,min(vals),max(vals))
