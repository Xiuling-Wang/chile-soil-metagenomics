"""Audit marker decisions, Fig. 5B and reference-subset estimates (stdlib only)."""
from pathlib import Path
from study_keys import sample_key, mag_counts
from collections import Counter,defaultdict
from statistics import mean
import csv, gzip, re
src=Path('study_inputs')
a=src/'audit'
out=Path('validation')
out.mkdir(exist_ok=True)
def rows(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        yield from csv.DictReader(f,delimiter='\t')
def write(name,header,data):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(data)
def decide(rule,name,d):
    name=name.lower()
    d=d.lower()
    def token(names):
        return re.search('(^|[^a-z0-9])('+names+')([^a-z0-9]|$)',name) is not None
    if rule=='none':return True
    if rule=='hydrogenase_name':return 'hydrogenase' in name+' | '+d
    if rule=='rubisco_name':
        return token('rbcl|rbcs|cbbl|cbbs') or bool(re.search('rubisco|ribulose.{0,20}bisphosphate.{0,20}carboxylase',d))
    if rule=='prk_specific':
        return (token('prk|cbbp') or 'phosphoribulokinase' in d) and 'uridine kinase' not in name+' | '+d
    size={'coxS_specific':'small','coxM_specific':'(medium|middle)','coxL_specific':'large'}[rule]
    return token('(cox|cut)'+rule[3].lower()) or bool(re.search('carbon monoxide dehydrogenase.{0,40}'+size,d))

registry=list(rows(src/'counts/curated_marker_registry.tsv.gz'))
# Retain the original registry and harmonise the reported category spelling.
for row in registry:
    if row['category']=='Hydrogenase homologs':
        row['category']='Hydrogenase homologues'
rules=defaultdict(list)
for r in registry:rules[r['KO']].append(r)
accepted=set()
by_mag=defaultdict(set)
hit=Counter()
for db in ['DRAM','eggNOG']:
    counts=Counter()
    with (out/(db+'_decisions.tsv')).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['GeneName','KO','tier','category','rule','pass'])
        for row in rows(a/(db+'_candidates.tsv.gz')):
            gene,k=row['GeneName'],row['KO']
            desc=row['Description']
            if db=='DRAM':desc=desc.replace('-',' ')
            for r in rules[k]:
                keep=decide(r['gene_filter'],row.get('Name',''),desc)
                w.writerow([gene,k,r['tier'],r['category'],r['gene_filter'],int(keep)])
                counts[k,keep]+=1
                if db=='DRAM' and r['tier']=='primary' and keep:
                    m=row['MAG']
                    if (m,gene,k) not in accepted:
                        accepted.add((m,gene,k))
                        hit[m,r['category']]+=1
                        by_mag[m].add(k)
    write(db+'_summary.tsv',['KO','accepted','rejected'],[(k,counts[k,True],counts[k,False]) for k in sorted(rules)])
ref={(r['MAG'],r['GeneName'],r['KO']) for r in rows(a/'MAG_calls_reference.tsv')}
print('DRAM calls',len(accepted),'only in reference',len(ref-accepted),sorted(ref-accepted)[:2],'only in recomputed',len(accepted-ref),sorted(accepted-ref)[:2])
assert accepted==ref
mag={r['MAG']:r for r in rows(a/'MAG_ORFs.tsv')}
assert len(mag)==228 and sum(int(r['total_ORFs'])for r in mag.values())==689794
cat=sorted({r['category']for r in registry if r['tier']=='primary'})
ph=sorted({r['phylum']for r in mag.values()})
panel=[]
for p in ph:
    ids=[m for m in mag if mag[m]['phylum']==p]
    if len(ids)<5:continue
    for key in cat:
        n=sum(hit[m,key]>0 for m in ids)
        panel.append([p,len(ids),key,n,100*n/len(ids),mean(1000*hit[m,key]/int(mag[m]['total_ORFs'])for m in ids)])
write('Figure5B.tsv',['phylum','n','category','carriers','prevalence_pct','mean_hits_per_1000_ORFs'],panel)
sizes={r['MAG']:float(r['length_bp']) for r in rows(src/'genomes/index.tsv')}
raw=mag_counts()
assert set(raw)==set(mag)==set(sizes)
tips={r['MAG'] for r in rows(a/'archaea_tips.tsv')}
assert tips==set(re.findall('MAG[0-9]+',(a/'gtdbtk.ar53.nwk').read_text())) and len(tips)==7
samples=[r['sample_id'] for r in sample_key()]
regions=[samples[7:10],samples[10:13],samples[13:15]]
ps={'K02040','K02038','K02037','K02036','K00937'}
for r in rows(a/'Pst_components.tsv'):
    by_mag[r['MAG']].add(r['KO'])
joint={m for m in mag if ps<=by_mag[m]}
pho={m for m in mag if 'K01113' in by_mag[m]}
print('Pst/PPK1 and PhoD',len(joint),len(pho))
assert len(joint)==112 and len(pho)==54
records=[];detail=[]
for n in (228,182):
    ids=[m for m in mag if n==228 or mag[m]['assembly_library'] not in ['C03','C18']]
    assert len(ids)==n
    mat={}
    for s in samples:
        y={m:float(raw[m][s])/sizes[m] for m in ids}
        den=sum(y.values())
        mat[s]={m:100*v/den for m,v in y.items()}
    def weight(ms,s):return sum(mat[s].get(m,0) for m in sorted(ms))
    def gap(ms):return weight(ms,'C14')-mean(weight(ms,s) for s in ['C13','C15'])
    def avg(ms):return [mean(weight(ms,s)for s in g) for g in regions]
    def top5(g):return sorted(ids,key=lambda m:-mean(mat[s][m]for s in g))[:5]
    pseud={m for m in ids if mag[m]['phylum']=='Pseudomonadota'}
    ad={m for m in ids if 'Dormibacterota' in mag[m]['phylum']}
    diff=gap(pho)
    records.append([n,*avg(joint),*avg(pho),*[weight(pho,s)for s in regions[1]],diff,gap(pseud&pho),100*gap(pseud&pho)/diff,len(ad),len(joint&ad),len(pho&ad),len(set(top5(regions[0]))&set(top5(regions[2])))])
    for s in samples:
        detail.append([n,s,weight(joint,s),weight(pho,s),weight(pho&pseud,s)])
write('P_sensitivity.tsv',['MAGs','joint_S','joint_M','joint_D','phoD_S','phoD_M','phoD_D','C13','C14','C15','gap_pp','Pseudo_pp','Pseudo_pct_gap','AD3','joint_AD3','phoD_AD3','top5_overlap'],records)
write('P_by_library.tsv',['MAGs','library','joint_pct','phoD_pct','Pseudomonadota_phoD_pct'],detail)
print('Reconstructed',len(panel),'Fig. 5B cells. Gaps in percentage points:',[round(x[10],2)for x in records])

