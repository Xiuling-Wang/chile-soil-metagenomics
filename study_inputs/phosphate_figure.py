#!/usr/bin/env python3
"""Draw the two phosphate-carrier panels from Supplementary Data S1.
Usage: python3 study_inputs/phosphate_figure.py Supplementary_Data_S1.xlsx Figure_6.pdf --audit-dir audit
Needs openpyxl, NumPy, PyMuPDF, R with Cairo graphics, and the Arial font.
No raw counts, sample names or taxonomic labels are imputed.
"""
import argparse, csv, hashlib, json, math, subprocess, tempfile
from pathlib import Path
import numpy as np
import openpyxl
import pymupdf as pdf

COLS = ['#A6CEE3','#1F78B4','#B2DF8A','#B3B3B3']
PHY = ['Actinomycetota','Dormibacterota','Pseudomonadota']
W,H,GAP,LEG = 454,199,19,29
panels = ('A','B')

def data(file):
    book = openpyxl.load_workbook(file, data_only=True, read_only=True)
    table = list(book['P_carriers'].iter_rows(min_row=4,max_row=11,values_only=True))
    rows = list(book['MAG_by_sample'].iter_rows(min_row=4,values_only=True))
    names = list(book['MAG_by_sample'].iter_rows(min_row=3,max_row=3,values_only=True))[0]
    assert len(rows)==len(set(x[0] for x in rows))==228
    assert list(names[32:38])==[x+' ORFs' for x in ('pstS','pstC','pstA','pstB','ppk1','phoD')]
    assert [t[0] for t in table]==['C'+str(i) for i in range(10,18)]
    assert [t[1] for t in table]==['NA1','NA2','NA3']*2+['NA1','NA2']
    assert [t[2] for t in table]==['5–10']*3+['20–40']*3+['60–80']*2
    carrier = [[all((v or 0)>0 for v in x[32:37]),(x[37] or 0)>0] for x in rows]
    assert all(flag[0]==bool(x[40]) for x,flag in zip(rows,carrier))
    assert not any(c[1] and r[31]==PHY[1] for r,c in zip(rows,carrier))
    frame = []
    for t in table:
        j=names.index(t[0]+' (%)')
        assert math.isclose(sum(x[j] for x in rows),100,abs_tol=1e-8)
        series = [t[0],t[1],t[2]]
        for k,(total,group) in enumerate(((t[3],list(t[4:7])),(t[7],[t[8],0.,t[9]]))):
            group.append(total-sum(group))
            check=[0.]*4
            for r,c in zip(rows,carrier):
                if c[k]:
                    check[PHY.index(r[31]) if r[31] in PHY else 3]+=r[j]
            assert min(group)>=0 and np.allclose(group,check,rtol=0,atol=1e-8)
            series.extend(group)
        frame.append(series)
    book.close()
    return frame, [sum(v) for v in zip(*carrier)]+[sum(all(v) for v in carrier)]

# All positions below are physical points on a locked page (bottom-left origin).
R = r'''
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1],header=FALSE,sep="\t",fileEncoding="UTF-8")
w <- as.numeric(args[2]); h <- as.numeric(args[3]); lh <- as.numeric(args[4])
cols <- args[5:8]
openpdf <- function(path,height) {
  cairo_pdf(path,width=w/72,height=height/72,pointsize=10,family="Arial",bg="white")
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="Arial",xpd=NA,ps=10)
  plot.new(); plot.window(c(0,w),c(0,height))
}
lab <- function(x,y,s,pts=10,f=1,align=0.5,...) {
  text(x,y,s,adj=c(align,0.5),cex=pts/10,font=f,col="#161616",...)
}
for (j in 1:2) {
  id <- c("A","B")[j]
  openpdf(paste0(id,".pdf"),h)
  left <- 43; right <- w-5; low <- 33; high <- 153
  y <- function(x) low+(high-low)*x/75
  x <- c(68,115,162,222,269,316,376,423)
  lab(4,188,id,16,2,0)
  if (j==1) lab(left,188,"Complete Pst system and Ppk1",11.4,2,0)
  if (j==2) {
    tx <- "Alkaline phosphatase ("
    lab(left,188,tx,11.4,2,0)
    a <- left+strwidth(tx,font=2,cex=1.14)
    lab(a,188,"phoD",11.4,4,0)
    lab(a+strwidth("phoD",font=4,cex=1.14),188,")",11.4,2,0)
  }
  lab(10,(low+high)/2,"Relative abundance (%)",10.2,1,srt=90)
  for (v in seq(0,75,15)) {
    if (v>0 && v<75) segments(left,y(v),right,y(v),col="#E5E7E9",lwd=0.7)
    segments(left-3,y(v),left,y(v),lwd=0.85)
    lab(left-6,y(v),as.character(v),9.5,align=1)
  }
  for (g in list(1:3,4:6,7:8)) {
    lab(mean(x[g]),165,paste(d[g[1],3],"cm"),10.3,2)
  }
  for (q in c(192,346)) segments(q,low,q,high,lty="22",col="#85898E",lwd=0.85)
  for (i in seq_along(x)) {
    values <- as.numeric(d[i,(4:7)+4*(j-1)])
    edge <- c(0,cumsum(values))
    for (u in which(values>0)) {
      rect(x[i]-15,y(edge[u]),x[i]+15,y(edge[u+1]),col=cols[u],border=NA)
    }
    lab(x[i],20,d[i,1],10.2,1)
    lab(x[i],7.5,d[i,2],9.2,1)
  }
  rect(left,low,right,high,border="#212121",lwd=0.95)
  dev.off()
}
openpdf("legend.pdf",lh)
labels <- c("Actinomycetota","Dormibacterota","Pseudomonadota","Other")
fonts <- rep(1L, length(labels))
ww <- sapply(1:4,function(i) strwidth(labels[i],cex=0.96,font=fonts[i]))
ad <- strwidth(" (AD3)",cex=0.96,font=1)
heading <- strwidth("Phylum",font=2,cex=1.00)
start <- (w-(heading+4*13+sum(ww)+ad+4*13))/2
stopifnot(start>1)
lab(start,11,"Phylum",10,2,0)
pos <- start+heading+13
for(i in 1:4) {
  rect(pos,6.5,pos+9,15.5,col=cols[i],border=NA)
  lab(pos+13,11,labels[i],9.6,fonts[i],0)
  pos <- pos+13+ww[i]
  if (i==2) {lab(pos,11," (AD3)",9.6,1,0); pos <- pos+ad}
  pos <- pos+13
}
invisible(dev.off())
'''
def ink(page,offset):
    p=page.get_pixmap(matrix=pdf.Matrix(4,4),colorspace=pdf.csGRAY)
    yy,xx=np.nonzero(np.frombuffer(p.samples,dtype='uint8').reshape(p.height,p.width)<235)
    return [float(xx.min()/4),float(offset+H-(yy.max()+1)/4),
            float((xx.max()+1)/4),float(offset+H-yy.min()/4)]
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def render(source,output,audit):
    rows,counts=data(source)
    ledger={'figure_id':'Fig. 6','aspect_tolerance_pct':0.1,
            'source_panels_locked_before_composition':True,'uses_outer_boxes_for_alignment':False,
            'panels':[],'gaps':[dict(panel_a='A',panel_b='B',axis='y',kind='independent',min_pt=21,max_pt=32)]}
    with tempfile.TemporaryDirectory() as tmp:
        t=Path(tmp)
        with (t/'bars.tsv').open('w',encoding='utf-8',newline='') as f:
            csv.writer(f,delimiter='\t').writerows(rows)
        (t/'draw.R').write_text(R,encoding='utf-8')
        subprocess.run(['Rscript','--vanilla','draw.R','bars.tsv',str(W),str(H),str(LEG),*COLS],cwd=t,check=True)
        pieces={n:(t/(n+'.pdf')) for n in (*panels,'legend')}
        locks={n:digest(f) for n,f in pieces.items()}
        final=pdf.open()
        page=final.new_page(width=W,height=H*2+GAP+LEG)
        for n,top,ht in [('A',0,H),('B',H+GAP,H),('legend',H*2+GAP,LEG)]:
            with pdf.open(pieces[n]) as doc:
                src=doc[0]
                assert (src.rect.width,src.rect.height)==(W,ht)
                if n!='legend':
                    bottom=page.rect.height-top-ht
                    ledger['panels'].append(dict(id=n,source_width_pt=W,source_height_pt=ht,
                       placed_box_pt=[0,bottom,W,bottom+ht],ink_box_pt=ink(src,bottom),scale_x=1,scale_y=1,
                       source_sha256=locks[n]))
                page.show_pdf_page(pdf.Rect(0,top,W,top+ht),doc,0)
                assert digest(pieces[n])==locks[n]
            if audit:
                audit.mkdir(exist_ok=True,parents=True)
                (audit/(n+'.pdf')).write_bytes(pieces[n].read_bytes())
        final.save(output,deflate=True,garbage=4,no_new_id=True)
        final.close()
    # Compare vector rectangle dimensions against the individual MAGs.
    with pdf.open(output) as doc:
        page=doc[0]
        assert not page.get_images()
        errors=[]
        for ix,top in enumerate([0,H+GAP]):
            for i,xx in enumerate([68,115,162,222,269,316,376,423]):
                blocks=sorted([dr for dr in page.get_drawings() if dr.get('fill')
                        and abs(dr['rect'].width-30)<.1 and abs(dr['rect'].x0-xx+15)<.1
                        and top < dr['rect'].y0 < top+H],key=lambda dr:-dr['rect'].y1)
                values=rows[i][3+ix*4:7+ix*4]
                assert len(blocks)==sum(v>0 for v in values)
                for dr,k in zip(blocks,[k for k,v in enumerate(values) if v>0]):
                    assert '#'+''.join('%02X'%round(v*255) for v in dr['fill'])==COLS[k]
                    errors.append(abs(dr['rect'].height*75/120-values[k]))
                errors.append(abs((top+H-33-blocks[-1]['rect'].y0)*75/120-sum(values)))
        assert max(errors)<0.01
    if audit:
        def log(n,x):
            (audit/n).write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n')
        log('geometry.json',ledger)
        log('bars.json',dict(source=digest(source),output=digest(output),data=rows,
                             n_joint_phoD_both=counts,n_checks=len(errors),max_abs_pp=max(errors)))
    print('MAG counts (joint, phoD, both)',counts,'max plot error (pp)',max(errors))
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--audit-dir',type=Path)
    args=ap.parse_args()
    render(args.source,args.output,args.audit_dir)
