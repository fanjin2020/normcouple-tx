args <- commandArgs(TRUE)
stopifnot(length(args)==3L,as.character(getRversion())=="4.4.2")
src <- args[1]
refs <- args[2]
out <- args[3]
RNGkind("Mersenne-Twister","Inversion","Rejection")
read_csv <- function(path, ...) read.csv(path,check.names=FALSE,...)
save_tbl <- function(z,name) write.csv(z,file.path(out,paste0(name,".csv")),row.names=FALSE)
s <- read_csv(file.path(out,"samples.csv"))
classes <- c("B-cells","CD4","CD8","NK","Monocytes")
true_cells <- as.matrix(s[classes])
stopifnot(nrow(s)==141L, !anyDuplicated(s$gsm), all(true_cells>0),
          max(abs(rowSums(true_cells)-1))<1e-12)
raw <- read_csv(file.path(src,"GSE193141_counts.csv.gz"),colClasses=c("character","character",rep("integer",159)))
stopifnot(nrow(raw)==60664L,ncol(raw)==161L,identical(names(raw)[1:2],c("Geneid","GeneSymbol")),
          !anyDuplicated(raw$Geneid),all(s$count_column%in%names(raw)))
Y <- as.matrix(raw[s$count_column])
rownames(Y)<-raw$Geneid
colnames(Y)<-s$gsm
stopifnot(!anyNA(Y),min(Y)>=0)
rm(raw)

rs<-read_csv(refs)
rs<-rs[rs$cell%in%classes,,drop=FALSE]
stopifnot(length(unique(rs$donor))==4L,all(table(rs$donor,rs$cell)==1L))
r<-read.delim(file.path(src,"GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz"),
              check.names=FALSE,quote="",comment.char="",colClasses=c("character",rep("numeric",134)))
Z<-as.matrix(r[rs$library])
rownames(Z)<-r[[1]]
stopifnot(nrow(Z)==50045L,min(Z)>=0,!anyDuplicated(rownames(Z)),all(colSums(Z)>0))
rm(r)
Z<-sweep(Z,2,colSums(Z),"/")
A<-sapply(classes,function(k)rowMeans(Z[,rs$cell==k,drop=FALSE]))
common<-intersect(rownames(A),rownames(Y))
ref<-A[common,,drop=FALSE]
mcores<-lapply(seq_along(classes),function(k) {
  other<-do.call(pmax,as.data.frame(ref[,-k,drop=FALSE]))
  score<-log2((1e6*ref[,k]+1)/(1e6*other+1))
  f<-which(1e6*ref[,k]>=10 & score>0)
  stopifnot(length(f)>=25L)
  common[f[order(-score[f],common[f],method="radix")[seq_len(25L)]]]
})
names(mcores)<-classes
markers<-unlist(mcores,use.names=FALSE)
stopifnot(length(markers)==125L,!anyDuplicated(markers))
R<-ref[markers,,drop=FALSE]
mass<-colSums(R)
anchor<-mean(mass)
stopifnot(all(mass>0 & mass<1))
index<-split(seq_along(markers),factor(rep(classes,each=25L),levels=classes))

# Use the same TMM and dtangle implementations as the corrected SLE analysis.
ker<-new.env(parent=environment())
sys.source(file.path(src,"calcNormFactors.R"),envir=ker)
members<-paste0("dtangle/R/",c("baseline_fn.R","combine_Y_refs.R","dtangle.R","get_gamma.R",
                               "marker_list.R","phats_fn.R","process_markers.R","sysdata.rda"))
tmp<-tempfile()
dir.create(tmp)
utils::untar(file.path(src,"dtangle_2.0.9.tar.gz"),exdir=tmp,files=members,tar="internal")
for(f in members[grepl("\\.R$",members)])sys.source(file.path(tmp,f),envir=ker)
load(file.path(tmp,tail(members,1)),envir=ker)
lib<-colSums(Y)
eff<-lib*ker$calcNormFactors.default(Y,lib.size=lib,method="TMM")
M<-t(Y[markers,,drop=FALSE])
marker_total<-rowSums(M)
stopifnot(all(is.finite(eff)&eff>0),all(marker_total>0))
predict<-function(den,R,scale) {
  p<-ker$dtangle(Y=log2(1+scale*sweep(M,1,den,"/")),references=log2(1+scale*t(R)),
                 markers=index,n_markers=lengths(index),data_type="rna-seq")$estimates
  stopifnot(identical(dim(p),c(141L,5L)),identical(colnames(p),classes),all(is.finite(p)),
            min(p)>=0,max(abs(rowSums(p)-1))<1e-8)
  p
}
close_rows<-function(x)x/rowSums(x)
rna_a<-predict(eff,R,1e6)
panel_b<-predict(marker_total,sweep(R,2,mass,"/"),1e6*anchor)
rna_b<-close_rows(sweep(panel_b,2,mass,"/"))
stopifnot(max(abs(close_rows(sweep(rna_b,2,mass,"*"))-panel_b))<1e-12)
refsizes<-new.env(parent=emptyenv())
load(file.path(src,"mRNA_cell_default.rda"),envir=refsizes)
yields<-setNames(refsizes$mRNA_cell_default[c("Bcells","CD4_Tcells","CD8_Tcells","NKcells","Monocytes")],classes)
stopifnot(all(is.finite(yields)&yields>0))
cell_a<-close_rows(sweep(rna_a,2,yields,"/"))
cell_b<-close_rows(sweep(rna_b,2,yields,"/"))
for (nm in c("rna_a","rna_b","cell_a","cell_b")) {
  save_tbl(data.frame(gsm=s$gsm,get(nm),check.names=FALSE),nm)
}
save_tbl(data.frame(class=classes,reference_RNA_per_cell=yields,marker_mass=mass),"reference_scale")
save_tbl(data.frame(ensembl=markers,class=rep(classes,each=25L)),"marker_panel")
save_tbl(data.frame(gsm=s$gsm,raw_library=lib,eff_library=eff,marker_reads=marker_total),"denominators")

save_tbl(data.frame(count_genes=nrow(Y),reference_genes=nrow(Z),shared_genes=length(common),
  matched_donors=ncol(Y),markers=length(markers),min_age=min(s$age),max_age=max(s$age)),
  "preparation_summary")
