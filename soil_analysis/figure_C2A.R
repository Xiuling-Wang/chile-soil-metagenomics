# Run with the supplement directory and an output directory.
args=commandArgs(TRUE)
here=dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
suppressPackageStartupMessages({library(ggplot2);library(ggtree);library(dplyr);library(grid)})
tree=ape::ladderize(ape::read.tree(file.path(here,'inputs/bacteria.nwk')))
journal_files <- file.path(args[1],c("Tables_S1-S4.xlsx","Supplementary_Data_S1.xlsx"))
article <- any(file.exists(journal_files))
if (article && !all(file.exists(journal_files))) stop("Provide both journal supplements: Tables_S1-S4.xlsx and Supplementary_Data_S1.xlsx")
tab <- if (article) journal_files[1] else file.path(args[1],"Tables_C1-C4_Metagenomics.xlsx")
dat <- if (article) journal_files[2] else file.path(args[1],"Data_C1_Metagenomics.xlsx")
table_name <- function(n) paste0(if (article) "Table S" else "Table C", n)
meta=readxl::read_excel(tab,sheet=table_name("4"),skip=2)
cts=as.data.frame(readxl::read_excel(dat,sheet="MAG_reads",range="A3:Q231"))
x=as.matrix(cts[,-c(1,2)])/cts[[2]]
mm=log10(rowMeans(sweep(x,2,colSums(x),'/'))*1000+.001)
names(mm)=cts$MAG
pal=c(setNames(RColorBrewer::brewer.pal(12,"Paired")[1:9],c("Actinomycetota","Dormibacterota","Pseudomonadota","Acidobacteriota","Gemmatimonadota","Chloroflexota","Thermoproteota","Thermoplasmatota","Myxococcota")),Other="grey70")
br=c("Actinomycetota","Dormibacterota","Acidobacteriota","Pseudomonadota","Gemmatimonadota","Chloroflexota","Myxococcota","Other")
meta$phylum[sub(" .*","",meta$phylum)=="Dormibacterota"]="Dormibacterota"
tx=meta|>filter(Domain=="Bacteria")|>transmute(label=MAG,ph=ifelse(phylum %in% br,phylum,"Other"))
stopifnot(length(tree$tip.label)==221,setequal(tree$tip.label,tx$label),length(mm)==228)
focal=c('MAG122','MAG138','MAG156')
p=ggtree(tree,layout='fan',open.angle=16,size=.24,colour="grey38") %<+% tx +
 geom_tippoint(aes(fill=ph),shape=21,size=1.32,stroke=.12,colour="white",alpha=.96)+
 geom_tippoint(data=function(x)filter(x,isTip,label %in% focal),shape=23,size=2.05,stroke=.45,fill='#F2C14E',colour='black')+
 scale_fill_manual(values=pal,guide='none')
lab=p$data |> filter(isTip,label %in% c(focal,'MAG166'))
stopifnot(length(unique(lab$parent[lab$label %in% c('MAG122','MAG166')]))==1)
rad=max(p$data$x)
lim=range(mm)
print(lim)
mat=data.frame(average=mm[tree$tip.label])
p=gheatmap(p+ggnewscale::new_scale_fill(),mat,offset=.040,width=.130,color=NA,colnames=FALSE)
co=c("#F7FBFF","#9ECAE1","#4A6D8C")
lab=lab |> mutate(ly=case_when(label=="MAG122"~y-9,label=="MAG166"~y+9,TRUE~y),
 ax=rad+.014,ang=ifelse(label=="MAG156",0,(angle+90+360*(ly-y)/231+90)%%180-90))
stopifnot(all(as.integer(table(factor(tx$ph,levels=br)))==c(97,62,14,14,14,10,4,6)))
s=lab |> filter(label %in% c("MAG122","MAG166"))
p=p+scale_fill_gradientn(colours=co,limits=lim,guide='none')+
 geom_point(data=filter(s,label=='MAG166'),aes(x=x,y=y),inherit.aes=FALSE,shape=21,size=1.95,stroke=.48,colour="#222222",fill=pal['Pseudomonadota'])+
 geom_segment(data=s,aes(x=x+.014,xend=rad+.008,y=y,yend=ly+(y-ly)*.65),inherit.aes=FALSE,linewidth=.28,colour="grey20")+
 geom_text(data=lab,aes(x=ax,y=ly,label=label,angle=ang),inherit.aes=FALSE,family='Arial',fontface='bold',size=3.65)+
 theme_void(base_family='Arial')+theme(legend.position='none',plot.margin=margin(2,0,1,0))
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out=file.path(args[2],if (article) "Figure_S2A.png" else "Figure_C2A.png")
ragg::agg_png(out,width=16,height=17.35,units='cm',res=600,background='white')
grid.newpage()
print(p,vp=viewport(x=.5,y=.646,width=1,height=.708),newpage=FALSE)
txt=function(x,y,t,size=9.5,face='plain',just='left')grid.text(t,x,y,just=just,gp=gpar(fontfamily='Arial',fontsize=size,fontface=face))
txt(.012,.97,"A",14,'bold')
txt(.204,.262,"Mean relative abundance",9.6,'bold')
if (article) {
  txt(.204,.229,expression(log[10]*"("*"‰"*" + 0.001)"),9.2)
} else {
  txt(.204,.229,"log10 per mille",9.2)
}
grid.raster(as.raster(matrix(colorRampPalette(co)(256),nrow=1)),x=.298,y=.197,width=.188,height=.017)
for (v in c(lim[1],.5,lim[2]))txt(.204+.188*(v-lim[1])/diff(lim),.169,format(round(v,2)),8.5,just='center')
txt(.49,.262,"Selected bacterial MAGs",9.6,'bold')
pt=function(x,y,shape,fill,stroke)grid.points(unit(x,'npc'),unit(y,'npc'),pch=shape,size=unit(3,'mm'),gp=gpar(fill=fill,col=stroke))
pt(.503,.227,23,"#F2C14E","black")
txt(.527,.227,"MAG122, MAG138, MAG156",9)
pt(.503,.192,21,pal["Pseudomonadota"],"black")
txt(.527,.192,"MAG166",9)
txt(.204,.135,"Phylum",9.6,'bold')
for(i in 1:8){
 x=.213+.292*((i-1)%/%4);y=.105-.026*((i-1)%%4)
 k=br[i];pt(x,y,16,pal[k],pal[k])
 txt(x+.018,y,paste0(k,if(k=="Dormibacterota")" (AD3)" else ""," (",sum(tx$ph==k),")"),8.7)
}
dev.off()
