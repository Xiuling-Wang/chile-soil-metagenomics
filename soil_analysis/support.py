"""Regenerate supporting data. Run with one argument, the output directory."""
from pathlib import Path
from statistics import mean, median
import csv, sys
src=Path(__file__).resolve().parent
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
def read(path,sep='\t'):
    with path.open(encoding='utf-8-sig') as h:
        return list(csv.DictReader(h,delimiter=sep))
def save(name,header,rows):
    with (out/(name+'.tsv')).open('w',newline='',encoding='utf-8') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
    print(name,len(rows))

rows=[]
for x in read(src/'inputs/mapping_counts.tsv'):
    a,b=int(x['reads_mapped']),int(x['raw_total_sequences'])
    assert 0<a<=b
    rows.append([x['Sample'],a,b,100*a/b])
assert len(set(x[0]for x in rows))==len(rows)==15
assert [round(f([r[3]for r in rows]),2)for f in (min,median,max)]==[16.58,24.44,56.68]
save('MAG_mapping',['Sample ID','Mapped reads','All reads','Mapped (%)'],rows)
