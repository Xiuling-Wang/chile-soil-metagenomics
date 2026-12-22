"""Check MAG-level motifs in the published K03520 calls, using MAG_calls coordinates."""
from pathlib import Path
import csv, gzip, re, itertools
qa=Path('.')
with open('study_inputs/audit/K03520_coordinates.tsv') as f:
 c=list(csv.reader(f,delimiter='\t'))[1:]
assert len(set(r[1] for r in c))==341
regions={r[2] for r in c}
ph={r['MAG']:r['phylum']for r in csv.DictReader((qa/'study_inputs/audit/MAG_ORFs.tsv').open(),delimiter='\t')}
seqs={}
for p in (qa/'study_inputs/genomes').glob('MAG*.gz'):
 with gzip.open(p,'rb')as f:
  for contig in f.read().split(b'>')[1:]:
   name,_,bases=contig.partition(b'\n');key=name.decode().split()[0]
   if key in regions:seqs[key]=b''.join(bases.split()).decode().upper()
tt=dict(zip((''.join(k)for k in itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
matches=[]
for mag,gid,ct,s,e,strand in c:
 dna=seqs[ct][int(s)-1:int(e)]
 assert len(dna)==int(e)-int(s)+1
 if strand=='-':dna=dna.translate(str.maketrans('ACGT','TGCA'))[::-1]
 prot=''.join(tt.get(dna[i:i+3],'X') for i in range(0,len(dna),3))
 m1=re.findall('AY.CSFR',prot);m3=re.findall('[AP]Y.GAGR',prot)
 matches.append((mag,ph[mag],gid,len(prot.rstrip('*')),','.join(m1) or '-',','.join(m3) or '-'))
assert len({r[0] for r in matches if r[4]!='-'})==46
with open('validation/Cox_signatures.tsv','w') as f:
 out=csv.writer(f,delimiter='\t',lineterminator='\n')
 out.writerow(['MAG','Phylum','Gene','Length_aa','Form_I_like','Form_II_like'])
 out.writerows(matches)
