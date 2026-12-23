from pathlib import Path
import csv, math, os
import pymupdf as fitz
B=Path('study_inputs/plot_data')
P=Path("validation")
(P/'Figures').mkdir(exist_ok=True,parents=True)
def data(f):return list(csv.DictReader((B/f).open(),delimiter=',' if f.endswith('csv') else '\t'))
def c(x):return tuple(z/255 for z in bytes.fromhex(x))
dark='152535';grey='4D6373';grid='D6DFE5';pale='F1F5F8'
fp=[str(Path(os.environ.get('FIG_FONT_DIR','/System/Library/Fonts/Supplemental'))/('Arial'+i+'.ttf')) for i in ('',' Bold',' Italic',' Bold Italic')]
ft=[fitz.Font(fontfile=f) for f in fp]
def page(w,h):
 global d,p
 d=fitz.open();p=d.new_page(width=w,height=h)
def t(x,y,txt,size=9,b=0,a=0,col=dark,rot=0):
 txt=str(txt);u=ft[b].text_length(txt,size)*a;px=x-u if not rot else x; py=y if not rot else y+u
 p.insert_text((px,py),txt,fontname='AX'+str(b),fontfile=fp[b],fontsize=size,color=c(col),rotate=rot)
def l(x,y,X,Y,col=grid,w=.6):p.draw_line((x,y),(X,Y),color=c(col),width=w)
def bar(x,y,X,Y,col):p.draw_rect(fitz.Rect(x,y,X,Y).normalize(),fill=c(col),color=None)
def dot(x,y,col,r=3.4,m=0):
 if m==0:p.draw_circle((x,y),r,fill=c(col),color=c('ffffff'),width=.45)
 elif m==1:p.draw_rect((x-r,y-r,x+r,y+r),fill=c(col),color=c('ffffff'),width=.45)
 else:p.draw_polyline([(x,y-r*1.25),(x+r*1.16,y+r),(x-r*1.16,y+r)],closePath=True,fill=c(col),color=c('ffffff'),width=.45)
def save(i):
 f=P/f'Figures/Figure_{i}.pdf'
 d.subset_fonts();d.save(f,garbage=4,deflate=True);d.close()
sites=['AZ','SG','LC','NA-S','NA-M','NA-D'];colors=['BE5032','C4891C','548B38','669DC0','366D99','153F62']
ids=data('KO_PCoA.tsv')
for dep in (False,True):
 page(542,550 if dep else 411)
 if dep:
  for k in [0,1]:
   a=k*269; t(a+3,15,'AB'[k],14,1);t(a+23,15,['Soil PC1 (59.0%)','Soil PC2 (12.9%)'][k]+'    ·    n = 15',11,1)
   z=a+176;scale=136
   for i,row in enumerate(data('environment_PCA_loadings.tsv')):
    y=35+i*16;v=float(row['PC'+str(k+1)]);name=['pH','Conductivity','Moisture','Total C','Total N','Fe','Al','Mn','Si','NH','NO'][i]
    t(a+58 if i<5 else a+47,y+3,name,9,0,1)
    if i>=5:t(a+48,y+5,'ox' if i<9 else ['4','3'][i-9],6.5)
    if i>=9:t(a+48,y-1.7,'+' if i==9 else '−',7)
    bar(z,y-5,z+v*scale,y+5,'3275A1' if v<0 else 'C35F43')
   l(z,25,z,204,grey);l(z-.8*scale,204,z+.6*scale,204,grey)
   for val in [-.8,-.4,0,.4]:t(z+val*scale,216,str(val).replace('-','−'),8,0,.5)
   t(a+161,230,'Loading',9,0,.5)
 off=247 if dep else 0
 for j in [0,1]:
  a=j*269; y=off
  t(a+3,y+15,'ABCD'[2*dep+j],14,1)
  t(a+23,y+15,(['KO composition by depth','Soil gradients and KO composition'] if dep else ['Surface KO composition','Soil gradients and KO composition'])[j],11,1)
  line1=['SG, LC and NA  ·  n = 9 tested','All four sites  ·  n = 10','Nahuelbuta  ·  n = 8','Nahuelbuta  ·  n = 8'][2*dep+j]
  line2=['0.506     BH-adjusted p = 0.004','0.401     BH-adjusted p = 0.021','0.517     BH-adjusted p = 0.250','0.551     BH-adjusted p = 0.083'][2*dep+j]
  t(a+46,y+32,line1,9.5,1,0,grey);t(a+46,y+45,'R² = '+line2,9,0,0,grey)
  x0=a+46;y0=y+54;ww=213;hh=170
  mn,mx,lo,hi,xt,yt=[(-.146,.084,-.1,.085,[-.1,-.05,0,.05],[-.05,0,.05]),(-.76,.69,-.595,.70,[-.6,-.3,0,.3,.6],[-.5,-.25,0,.25,.5]),(-.149,.149,-.075,.085,[-.1,-.05,0,.05,.1],[-.05,0,.05]),(-.63,.78,-.67,.69,[-.6,-.3,0,.3,.6],[-.6,-.3,0,.3,.6])][dep*2+j]
  X=lambda v:x0+(v-mn)*ww/(mx-mn)
  Y=lambda v:y0+hh-(v-lo)*hh/(hi-lo)
  for v in xt:l(X(v),y0,X(v),y0+hh,grid if v else 'A1B1BC');t(X(v),y0+hh+12,str(v).replace('-','−'),8.5,0,.5)
  for v in yt:l(x0,Y(v),x0+ww,Y(v),grid if v else 'A1B1BC');t(x0-5,Y(v)+3,str(v).replace('-','−'),8.5,0,1)
  l(x0,y0,x0,y0+hh,grey);l(x0,y0+hh,x0+ww,y0+hh,grey)
  nm='dbRDA' if j else 'PCoA';pct=[('47.4','17.4'),('82.2','17.8'),('69.1','13.7'),('83.5','16.5')][2*dep+j]
  t(x0+ww/2,y0+hh+26,nm+'1 ('+pct[0]+'%)',10,0,.5);t(a+11,y0+hh/2,nm+'2 ('+pct[1]+'%)',10,0,.5,rot=90)
  scope='depth' if dep else 'surface'
  q={r['sample_id']:r for r in ids if r['scope']==scope}
  if j:
   for row in data('KO_'+scope+'_dbRDA_coordinates.tsv'):q[row['sample_id']].update(row)
   for v in data(scope+'_KO_vectors.csv'):
    f=.415 if dep else .273;xx=X(float(v['dbRDA1'])*f);yy=Y(float(v['dbRDA2'])*f)
    an=math.atan2(yy-Y(0),xx-X(0));l(X(0),Y(0),xx,yy,dark,1)
    for o in [-.45,.45]:l(xx,yy,xx-5*math.cos(an+o),yy-5*math.sin(an+o),dark,1)
    dx,dy=([(12,0),(-9,13)] if dep else [(13,2),(-12,5)])[int(v['name'][-1])-1];t(xx+dx,yy+dy,v['name'],8.7,1,.5)
  for no,row in q.items():
   key='dbRDA' if j else 'Axis';x=X(float(row[key+'1']));y1=Y(float(row[key+'2']));idx=sites.index(row['group'])
   dot(x,y1,colors[idx] if dep or idx!=3 else colors[4],3.8,(idx-3) if dep else 0)
   dx,dy=([[(0,15),(0,-9),(13,-9),(15,6),(-18,-8),(6,-9),(-18,-5),(9,15)],[(0,-9),(15,0),(-8,16),(-17,-9),(19,7),(-3,16),(15,3),(-6,-9)]] if dep else [[(0,15),(-14,7),(-10,15),(0,-10),(0,-10),(-13,-7),(13,12),(17,-2),(1,15),(-1,15)],[(-1,-9),(-1,-9),(-19,2),(-1,-9),(4,15),(14,-11),(16,7),(-9,-9),(1,-9),(15,4)]] )[j][list(q).index(no)]
   t(x+dx,y1+dy,('C14' if dep and no=='C14' else row['pit_display']),8.3,0,.5)
 for i,label in enumerate(['5–10 cm','20–40 cm','60–80 cm'] if dep else ['AZ (descriptive in A)','SG','LC','NA']):
  x=([137,241,351] if dep else [120,257,321,385])[i];dot(x,off+271,colors[i+3] if dep else colors[i if i<3 else 4],3.8,i if dep else 0);t(x+9,off+274,label,9.5)
 if not dep:
  l(4,290,537,290);t(3,311,'C',14,1);t(23,311,'KOs differing among groups (FDR < 0.05)',10.7,1)
  with open('study_inputs/audit/results/normalization.tsv') as f:
   fit={(r['model'],r['reference']):r for r in csv.DictReader(f,delimiter='\t')}
  t(530,311,'Bar scale 0–30%',8.5,0,1,grey)
  for j,(label,x,colr) in enumerate([('Primary (gene TMM)',159,'376F98'),('Sensitivity (KO TMM)',301,'398173'),('Significant in both',430,'536573')]):
   t(x+50,332,label,9.4,1,.5,colr)
   for i,(lab,key) in enumerate([('Surface sites (n = 9)','A_surface'),('NA depths (n = 8)','AB_depth')]):
    r=fit[key,'control' if not j else 'KOref']; n=int(r['shared' if j==2 else 'significant']); m=int(r['tested'])
    y=350+i*33
    if not j:t(143,y+4,lab,9.4,0,1)
    bar(x,y-4,x+100,y+1,'E7EDF0');bar(x,y-4,x+100*n/m/.30,y+1,colr)
    t(x+50,y+13,f'{100*n/m:.1f}%  ({n:,}/{m:,})',9,0,.5)
 save('S1' if dep else 2)

# Panel A. Use the fixed marker table and explicit display aliases.
from collections import defaultdict
def tab(n):
 with (Path('study_inputs/audit')/n).open() as f:return list(csv.DictReader(f,delimiter='\t'))
mags=['MAG122','MAG138','MAG156']
cols=[193,279,366]
names=tab('Selected_MAG_markers.tsv')
calls=defaultdict(set)
for r in names:calls[r['MAG'],r['functional_category']].add(r['marker'])
sig=tab('results/Cox_signatures.tsv')
for g,n in zip(mags,[1,2,0]):
 assert sum(r['Form_I_like']!='-' for r in sig if r['MAG']==g)==n
 assert any(r['Form_II_like']!='-' for r in sig if r['MAG']==g)
quality=tab('figure6_metadata.tsv')
labels=[
 ('N fixation','','',''),('Hydroxylamine oxidation','','',''),('Nitrate/nitrite redox','','',''),
 ('Denitrification','','nirK',''),('Nitrite-to-ammonium reduction','','nirB, nirD',''),
 ('Assimilatory nitrate reduction','nasA, nirA','nasB',''),('Urea hydrolysis','ureABC','ureABC',''),
 ('PQQ biosynthesis','pqqBCDE','pqqBCDE','pqqC'),('P acquisition','phnJ, phoD\nppk1, pstS','phoD, pstS','ppk1, pstS'),
 ('Catecholate siderophore synthesis','','entABC',''),('EPS and aggregation','wza/gfcE','',''),
 ('Sulfur oxidation','fccB, soxABCXYZ','',''),('Sulfur redox (direction unresolved)','','',''),
 ('Hydrogenase homologues','','hyaA/hybO\nhyaB/hybC',''),('Putative CO oxidation','coxLMS\nI + II','coxLMS\nI + II','coxLMS\nII only'),('CBB carbon fixation',*['prk, rbcL, rbcS']*3)]
page(454,620)
t(3,13,'A',13,1);t(21,13,'Resource-use markers',10.5,1)
for k,lab in enumerate(['Genus','Phylum','Completeness / contamination','Assembly sample']):t(184,26+10*k,lab,8.2,1,1)
for j,q in enumerate(quality):
 x=cols[j];assert q['MAG']==mags[j]
 t(x,13,mags[j],10.6,1)
 for k,key in enumerate(['genus','phylum','quality','assembly']):t(x,26+10*k,q[key],7.9,2 if not k and j!=2 else 0)
blue,purple,green='3073A6','86598D','227B6A'
y=61
for start,stop,color,bg,lab in [(0,7,blue,'ECF3F9',['Nitrogen','metabolism']),(7,11,purple,'F5EFF6',['Mineral','resources']),(11,16,green,'E8F4F0',['Alternative','energy'])]:
 height=sum(11.3+9.5*any('\n'in w for w in r)for r in labels[start:stop])
 bar(2,y,68,y+height,bg);bar(2,y,3.8,y+height,color)
 for k,w in enumerate(lab):t(35,y+height/2-2+10*k,w,7.75,1,.5)
 for r in labels[start:stop]:
  h=11.3+9.5*any('\n'in w for w in r)
  bar(69,y,188,y+h,'F7F9FA');l(69,y+h,452,y+h,grid,.35)
  title={'Putative CO oxidation':'CO dehydrogenase homologues','Catecholate siderophore synthesis':'Catecholate-related genes','Hydroxylamine oxidation':'K10535 candidates'}.get(r[0],r[0])
  t(185,y+h/2+2.8,title,min(8.05,114/ft[0].text_length(title,1)),0,1)
  for j,cell in enumerate(r[1:]):
   key='Organic-acid weathering' if r[0]=='PQQ biosynthesis' else r[0]
   assert bool(cell)==bool(calls[mags[j],key]),(key,j,cell)
   x=cols[j]
   if not cell:t(x,y+h/2+2.8,'–',8.4,0,0,grey);continue
   dot(x+2.8,y+h/2,color,3.1)
   for k,v in enumerate(cell.split('\n')):
    style=3 if (r[0]=='CBB carbon fixation' or (j==2 and r[0]=='P acquisition')) else 2
    if r[0]=='Putative CO oxidation' and k:style=0
    if v=='entABC':v='entAB, K02361'
    assert ft[style].text_length(v,8.25)<77,(v,ft[style].text_length(v,8.25))
    t(x+9,y+8.5+k*9.3,v,8.25,style)
  y+=h
 y+=2.0
for x in [189.5,275,362]:l(x,61,x,y-2,grid,.5)
for j,col in enumerate([blue,purple,green]):dot(6+j*8,y+6,col,3)
t(30,y+9,'Detected',8);t(80,y+9,'–  Not detected',8,0,0,grey);t(176,y+9,'Bold italics',8,3);t(222,y+9,'identify focal genes shown in C.',8)
t(6,y+21,'I and II denote Form I-like and Form II-like K03520 motifs in each genome.',8)
y+=12
# Panel B. Scale mapped reads by MAG length before computing each sample's share.
import gzip
with gzip.open('study_inputs/counts/mag_counts.tsv.gz','rt')as f:raw=list(csv.DictReader(f,delimiter='\t'))
with open('study_inputs/genomes/index.tsv')as f:sizes={r['MAG']:float(r['length_bp'])for r in csv.DictReader(f,delimiter='\t')}
with open('study_inputs/counts/samples.tsv')as f:ids=[r['sample_id']for r in csv.DictReader(f,delimiter='\t')]
mat={r['Sample']:[float(r[i])/sizes[r['Sample']]for i in ids]for r in raw}
den=[sum(v[i]for v in mat.values()) for i in range(15)]
y+=27
t(3,y,'B',13,1);t(21,y,'Relative abundance (%)',10.5,1)
for j,x in enumerate(cols):t(x+34,y,mags[j],9.8,1,.5)
for x,label in [(20,'Group'),(83,'Depth (cm)'),(144,'Samples')]:t(x,y+13,label,8.05,1,.5,grey)
for k,lab in enumerate(sites):
 yy=y+22+k*12
 if not k%2:bar(2,yy-6,452,yy+6,pale)
 bar(2,yy-6,4,yy+6,colors[k]);t(9,yy+3,lab,8,1)
 t(83,yy+3,('5–10' if k<4 else ['20–40','60–80'][k-4]),8.1,0,.5)
 t(144,yy+3,'n = '+str([1,3,3,3,3,2][k]),8.1,0,.5)
for j,m in enumerate(mags):
 x=cols[j]+1
 for tick in range(4):l(x+tick*22,y+16,x+tick*22,y+88);t(x+tick*22,y+98,tick,7.8,0,.5)
 for k,(a,z) in enumerate([(0,1),(1,4),(4,7),(7,10),(10,13),(13,15)]):
  yy=y+22+k*12;v=[100*mat[m][i]/den[i]for i in range(a,z)]
  for n,value in enumerate(v):dot(x+value*22,yy+(n-(z-a-1)/2)*3.45,colors[k],2.3)
  if k:l(x+sum(v)*22/len(v),yy-5,x+sum(v)*22/len(v),yy+5,'151A22',1.05)
dot(8,y+95,grey,2.7);t(15,y+98,'Sample',8);l(57,y+90,57,y+99,dark,1.2);t(63,y+98,'Group mean (n > 1)',8)
# Panel C. Original strands and 1-based coordinates, reverse the full MAG156_25 interval.
y+=118
t(3,y,'C',13,1);t(21,y,'Gene neighbourhoods',10.5,1)
genes=tab('Selected_MAG_neighbourhoods.tsv')
palette={'CBB markers':'287C70','Other CBB-cycle enzymes':'B8DCD2','P markers':'865390','Other pst genes':'DDC6E6','Other KO-annotated genes':'D6DBDD','No KO assignment':'FFFFFF'}
for i,num in enumerate(['MAG122_3','MAG138_53','MAG156_25','MAG156_5']):
 yy=y+22+i*25;mid,no=num.split('_')
 if i<3:
  h=20 if i<2 else 45;bar(2,yy-11,45,yy-11+h,pale);t(23,yy-8+h/2,mid,8.15,1,.5)
 t(69,yy+(2 if i!=2 else -1),'Contig '+no,7.85,0,.5)
 if i==2:t(69,yy+8,'(reversed)',7.5,0,.5,grey)
 sub=[g for g in genes if g['contig']==num];assert sub,num
 for g in sub:
  left,right,start,end,strand=[int(g[a]) for a in ['region_start_bp','region_end_bp','start_bp','end_bp','strand']]
  lo,hi=(start-left,end+1-left) if g['reverse_display']=='False' else (right-end,right-start+1)
  direction=strand*(1 if g['reverse_display']=='False' else -1)
  x,X=93+lo*.0353,93+hi*.0353
  if direction<0:x,X=X,x
  b=X-direction*min(4,abs(X-x)*.45)
  p.draw_polyline([(x,yy-2.7),(b,yy-2.7),(b,yy-4.5),(X,yy),(b,yy+4.5),(b,yy+2.7),(x,yy+2.7)],closePath=True,width=.45,color=c('546473'),fill=c(palette[g['functional_class']]))
  if g['gene_label']:
   dx={'rbcL':-3,'rbcS':3,'pstC':-1,'pstA':1}.get(g['gene_label'],0)
   t((x+X)/2+dx,yy-6,g['gene_label'],8.05,3 if g['functional_class'] in ['CBB markers','P markers'] else 2,.5)
l(93,y+106,446,y+106,dark)
for v in range(0,11,2):x=93+35.3*v;l(x,y+106,x,y+109,dark);t(x,y+118,v,7.9,0,.5)
t(268,y+128,'Position in region (kb)',8.25,0,.5)
for i,lab in enumerate(palette):
 x=[9,166,296][i//2];yy=y+139+i%2*11
 p.draw_rect(fitz.Rect(x,yy-6,x+8,yy),color=c(grey),width=.4,fill=c(palette[lab]));t(x+12,yy,lab,7.9)
print('Final height',y+154)
assert y+154<620
p.set_cropbox(fitz.Rect(0,0,454,y+154))
save(6)

