from pathlib import Path
import csv, math, os
from study_keys import mag_counts, sample_key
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
# Use the fitted models for the statistics and the archived scores for placement.
with (P/'ordination_labels.tsv').open() as stream:
 fitted=list(csv.DictReader(stream,delimiter='\t'))
keys=[(s,m) for s in ('surface','depth') for m in ('PCoA','dbRDA')]
if [(x['scope'],x['method']) for x in fitted]!=keys:
 raise ValueError('Rebuild the four ordinations with study_inputs/ordination.R')
def fmt(row,key,places):
 value=float(row[key])
 if not math.isfinite(value):raise ValueError((row,key))
 return f'{value:.{places}f}'

def box(x,y,w,h):
 p.draw_rect(fitz.Rect(x,y,x+w,y+h),color=c('455765'),width=.68)

def stats(x,y,r2,q):
 # Only the statistical symbols are italic. Keep the squared exponent upright.
 pieces=[('R',10.4,2,0),('2',7.1,0,-4.1),(' = '+r2,10,0,0),('      adjusted ',10,0,0),('p',10.4,2,0),(' = '+q,10,0,0)]
 x-=sum(ft[i].text_length(txt,size) for txt,size,i,_ in pieces)/2
 for txt,size,i,dy in pieces:
  t(x,y+dy,txt,size,i)
  x+=ft[i].text_length(txt,size)

pitch=279
loads=data('environment_PCA_loadings.tsv')
assert [r['variable'] for r in loads]==['pH','Conductivity','moisture','C','N','Feo','Alo','Mno','Sio','NH4','NO3']
for dep in (False,True):
 page(548,519 if dep else 252)
 if dep:
  for k in (0,1):
   a=k*pitch
   t(a+4,15,'AB'[k],14,1)
   left=a+63;right=a+260;top=24;step=16.6;height=step*len(loads)
   scale=(right-left)/1.4
   z=left+.8*scale
   t((left+right)/2,15,f"PC{k+1} ("+fmt(fitted[0],"soil_PC"+str(k+1),1)+"%)",11,1,.5)
   for i,row in enumerate(loads):
    y=top+(i+.5)*step
    val=float(row['PC'+str(k+1)])
    assert -.8<val<.6
    name=['pH','Conductivity','Moisture','Total C','Total N','Fe','Al','Mn','Si','NH','NO'][i]
    rightlabel=left-5
    t(rightlabel if i<5 else rightlabel-8,y+3,name,9.15,0,1)
    if i>=5:t(rightlabel-7.8,y+4.8,'ox' if i<9 else ['4','3'][i-9],6.5)
    if i>=9:t(rightlabel-7.8,y-1.7,'+' if i==9 else '−',7)
    # Follow the row to the first visible edge of the corresponding bar.
    edge=min(z,z+val*scale)
    if edge>left+3:
     p.draw_line((left+1.1,y),(edge-1,y),color=c('96A7B2'),dashes='[2.25 1.7] 0',width=.62)
    bar(z,y-5,z+val*scale,y+5,'3275A1' if val<0 else 'C35F43')
   bottom=top+height
   l(z,top,z,bottom,grey,.7)
   box(left,top,right-left,height)
   for val in [-.8,-.4,0,.4]:
    x=z+val*scale
    l(x,bottom,x,bottom+2.6,grey,.65)
    t(x,bottom+12,str(val).replace('-','−'),8.5,0,.5)
   t((left+right)/2,bottom+25,'Loading',10,0,.5)
 off=264 if dep else 0
 for j in [0,1]:
  a=j*pitch
  y=off
  x0=a+47;y0=off+24;ww=213;hh=170
  t(a+4,off+15,'ABCD'[2*dep+j],14,1)
  stats(x0+ww/2,off+14.4,*[fmt(fitted[2*dep+j],field,3) for field in ('R2','adjusted_p')])
  mn,mx,lo,hi,xt,yt=[(-.146,.084,-.1,.085,[-.1,-.05,0,.05],[-.05,0,.05]),(-.76,.69,-.595,.70,[-.6,-.3,0,.3,.6],[-.5,-.25,0,.25,.5]),(-.149,.149,-.075,.085,[-.1,-.05,0,.05,.1],[-.05,0,.05]),(-.63,.78,-.67,.69,[-.6,-.3,0,.3,.6],[-.6,-.3,0,.3,.6])][dep*2+j]
  X=lambda v:x0+(v-mn)*ww/(mx-mn)
  Y=lambda v:y0+hh-(v-lo)*hh/(hi-lo)
  for v in xt:l(X(v),y0,X(v),y0+hh,grid if v else 'A1B1BC');t(X(v),y0+hh+12,str(v).replace('-','−'),8.5,0,.5)
  for v in yt:l(x0,Y(v),x0+ww,Y(v),grid if v else 'A1B1BC');t(x0-5,Y(v)+3,str(v).replace('-','−'),8.5,0,1)
  box(x0,y0,ww,hh)
  nm='dbRDA' if j else 'PCoA';pct=[fmt(fitted[2*dep+j],field,1) for field in ('axis1','axis2')]
  t(x0+ww/2,y0+hh+26,nm+'1 ('+pct[0]+'%)',10,0,.5);t(a+10,y0+hh/2,nm+'2 ('+pct[1]+'%)',10,0,.5,rot=90)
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
   dx,dy=([[(0,15),(-14,2),(14,-6),(16,6),(-17,-6),(5,-9),(-17,-6),(9,15)],[(0,-9),(15,0),(-10,13),(-17,-6),(18,6),(-5,15),(16,4),(-7,-9)]] if dep else [[(0,15),(-15,6),(-11,16),(0,-9),(-5,-10),(-13,-7),(13,13),(16,-2),(1,15),(-1,15)],[(-1,-9),(-1,-9),(-18,2),(-1,-9),(4,15),(12,-10),(15,8),(-10,-9),(1,-9),(15,4)]] )[j][list(q).index(no)]
   label='C14' if dep and no=='C14' else row['pit_display']
   u=ft[0].text_length(label,8.3)/2+.55
   bar(x+dx-u,y1+dy-6.55,x+dx+u,y1+dy+1.3,'FFFFFF')
   t(x+dx,y1+dy,label,8.3,0,.5)

 base=off+239
 if dep:
  t(145,base+3,'Depth (cm)',9.6,1)
  keys=[(226,'5–10'),(295,'20–40'),(369,'60–80')]
 else:
  t(146,base+3,'Site',9.8,1)
  keys=[(193,'AZ'),(250,'SG'),(309,'LC'),(366,'NA')]
 for i,(x,label) in enumerate(keys):
  dot(x,base,colors[i+3] if dep else colors[i if i<3 else 4],3.8,i if dep else 0)
  t(x+9,base+3.3,label,9.7)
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
def displayed_genes(cell):
 compact={"ureABC","pqqBCDE","entABC","soxABCXYZ","coxLMS"}
 genes=set()
 for token in cell.replace("\n",", ").split(", "):
  if token in compact:genes.update(token[:3]+letter for letter in token[3:])
  elif token not in {"","I + II","II only"}:genes.add(token.split("/")[0])
 return genes
page(454,710)
t(3,13,'A',13,1);t(21,13,'Resource-use markers',10.5,1)
for k,lab in enumerate(['Genus','Phylum','Completeness / contamination','Assembly sample']):t(184,26+10*k,lab,8.2,1,1)
for j,q in enumerate(quality):
 x=cols[j];assert q['MAG']==mags[j]
 t(x,13,mags[j],10.6,1)
 for k,key in enumerate(['genus','phylum','quality','assembly']):t(x,26+10*k,q[key],7.9,2 if not k and j!=2 else 0)
blue,purple,green='3073A6','86598D','227B6A'
y=64
for start,stop,color,bg,lab in [(0,7,blue,'ECF3F9',['Nitrogen','metabolism']),(7,11,purple,'F5EFF6',['Mineral','resources']),(11,16,green,'E8F4F0',['Alternative','energy'])]:
 height=sum(12.25+9.5*any('\n'in w for w in r)for r in labels[start:stop])
 bar(2,y,68,y+height,bg);bar(2,y,3.8,y+height,color)
 for k,w in enumerate(lab):t(35,y+height/2-2+10*k,w,7.75,1,.5)
 for r in labels[start:stop]:
  h=12.25+9.5*any('\n'in w for w in r)
  bar(69,y,188,y+h,'F7F9FA');l(69,y+h,452,y+h,grid,.35)
  title={'Putative CO oxidation':'CO dehydrogenase homologues','Catecholate siderophore synthesis':'Catecholate-related genes','Hydroxylamine oxidation':'K10535 candidates'}.get(r[0],r[0])
  t(185,y+h/2+2.8,title,min(8.05,114/ft[0].text_length(title,1)),0,1)
  for j,cell in enumerate(r[1:]):
   key='Organic-acid weathering' if r[0]=='PQQ biosynthesis' else r[0]
   actual={name.split("/")[0] for name in calls[mags[j],key]}
   if displayed_genes(cell)!=actual:raise ValueError((key,mags[j],cell,actual))
   x=cols[j]
   if not cell:t(x,y+h/2+2.8,'–',8.4,0,0,grey);continue
   dot(x+2.8,y+h/2,color,3.1)
   for k,v in enumerate(cell.split('\n')):
    style=3 if (r[0]=='CBB carbon fixation' or (j==2 and r[0]=='P acquisition')) else 2
    if r[0]=='Putative CO oxidation' and k:style=0
    if v=='entABC':v='entAB, K02361'
    assert ft[style].text_length(v,8.25)<77,(v,ft[style].text_length(v,8.25))
    t(x+9,y+9+k*9.3,v,8.25,style)
  y+=h
 y+=3.5
for x in [189.5,275,362]:l(x,64,x,y-3.5,grid,.5)
# The caption explains the symbols, bold italics and both K03520 motif classes.
y-=3.5
# Panel B. Scale mapped reads by MAG length before computing each sample's share.
import gzip
raw=list(mag_counts().values())
with open('study_inputs/genomes/index.tsv')as f:sizes={r['MAG']:float(r['length_bp'])for r in csv.DictReader(f,delimiter='\t')}
ids=[r['sample_id']for r in sample_key()]
mat={r['Sample']:[float(r[i])/sizes[r['Sample']]for i in ids]for r in raw}
den=[sum(v[i]for v in mat.values()) for i in range(15)]
y+=43
t(3,y,'B',13,1);t(21,y,'Relative abundance (%)',10.5,1)
for j,x in enumerate(cols):t(x+34,y,mags[j],9.8,1,.5)
for x,label in [(17,'Site'),(83,'Depth (cm)'),(144,'Samples')]:t(x,y+16,label,8.05,1,.5,grey)
for k,lab in enumerate(sites):
 yy=y+26+k*14
 if not k%2:bar(2,yy-7,452,yy+7,pale)
 bar(2,yy-7,4,yy+7,colors[k]);t(9,yy+3,lab if k<3 else "NA",8,1)
 t(83,yy+3,('5–10' if k<4 else ['20–40','60–80'][k-4]),8.1,0,.5)
 t(144,yy+3,str([1,3,3,3,3,2][k]),8.1,0,.5)
for j,m in enumerate(mags):
 x=cols[j]+1
 for tick in range(4):l(x+tick*22,y+19,x+tick*22,y+103);t(x+tick*22,y+114,tick,7.8,0,.5)
 for k,(a,z) in enumerate([(0,1),(1,4),(4,7),(7,10),(10,13),(13,15)]):
  yy=y+26+k*14;v=[100*mat[m][i]/den[i]for i in range(a,z)]
  for n,value in enumerate(v):dot(x+value*22,yy+(n-(z-a-1)/2)*4.2,colors[k],2.3)
  if k:l(x+sum(v)*22/len(v),yy-5,x+sum(v)*22/len(v),yy+5,'151A22',1.05)
dot(9,y+111,grey,2.7);t(16,y+114,'Sample',8);l(61,y+106,61,y+115,dark,1.2);t(67,y+114,'Group mean',8)
# Panel C. Original strands and 1-based coordinates, reverse the full MAG156_25 interval.
y+=159
t(3,y,'C',13,1);t(21,y,'Gene neighbourhoods',10.5,1)
genes=tab('Selected_MAG_neighbourhoods.tsv')
palette={'CBB markers':'287C70','Other CBB-cycle enzymes':'B8DCD2','P markers':'865390','Other pst genes':'DDC6E6','Other KO-annotated genes':'D6DBDD','No KO assignment':'FFFFFF'}
for i,num in enumerate(['MAG122_3','MAG138_53','MAG156_25','MAG156_5']):
 yy=y+26+i*26;mid,no=num.split('_')
 if i<3:
  h=20 if i<2 else 46;bar(2,yy-11,45,yy-11+h,pale);t(23,yy-8+h/2,mid,8.15,1,.5)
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
l(93,y+114,446,y+114,dark)
for v in range(0,11,2):x=93+35.3*v;l(x,y+114,x,y+117,dark);t(x,y+126,v,7.9,0,.5)
t(268,y+138,'Position in region (kb)',8.25,0,.5)
for i,lab in enumerate(palette):
 x=[9,166,296][i//2];yy=y+152+i%2*11
 p.draw_rect(fitz.Rect(x,yy-6,x+8,yy),color=c(grey),width=.4,fill=c(palette[lab]));t(x+12,yy,lab,7.9)
print('Final height',y+169)
assert y+169<690
p.set_cropbox(fitz.Rect(0,0,454,y+169))
save(6)


def check_layout():
    """Check the exported artwork, including frame closure and actual ink gaps."""
    for label, count in [('2', 2), ('S1', 4)]:
        with fitz.open(P / 'Figures' / f'Figure_{label}.pdf') as doc:
            pg = doc[0]
            paths = pg.get_drawings()
            frames = [a for a in paths if a['type'] == 's' and a['items'][0][0] == 're'
                      and a['rect'].width > 149 and a['rect'].height > 100]
            assert len(frames) == count
            symbols = [s for b in pg.get_text('dict')['blocks'] for row in b.get('lines', [])
                       for s in row['spans'] if s['text'] in ('R', 'p')]
            assert len(symbols) == 4 and all('Italic' in s['font'] for s in symbols)
            if label == 'S1':
                guides = [a['rect'] for a in paths if '2.25' in (a.get('dashes') or '')]
                bars = [a['rect'] for a in paths if a['type'] == 'f' and abs(a['rect'].height - 10) < .02]
                assert len(guides) == len(bars) == 22
                for guide, rect in zip(guides, bars):
                    assert abs(guide.y0 - (rect.y0 + rect.y1) / 2) < .02
                    assert abs(rect.x0 - guide.x1 - 1) < .02
            else:
                assert 'Site' in pg.get_text().split()
    with fitz.open(P / 'Figures' / 'Figure_6.pdf') as doc:
        pg = doc[0]
        tags = [next(w for w in pg.get_text('words') if w[4] == tag) for tag in 'ABC']
        assert max(w[0] for w in tags) - min(w[0] for w in tags) < .1
        for tag in tags[1:]:
            bottom = max(rect[3] for _, rect in pg.get_bboxlog() if rect[3] < tag[1])
            assert tag[1] - bottom >= 28, 'Panel spacing changed'
check_layout()

