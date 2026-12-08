stopifnot(as.character(getRversion())=='4.4.2')
a<-commandArgs(TRUE);inroot<-a[1];src<-a[2];dest<-a[3];mapfile<-a[4];rd<-function(p)read.csv(p,check.names=FALSE,stringsAsFactors=FALSE)
ker<-new.env();sys.source(file.path(inroot,'calcNormFactors.R'),ker)
mods<-paste0('dtangle/R/',c('baseline_fn.R','combine_Y_refs.R','dtangle.R','get_gamma.R','marker_list.R','phats_fn.R','process_markers.R','sysdata.rda'))
tmp<-tempfile();dir.create(tmp);untar(file.path(inroot,'dtangle_2.0.9.tar.gz'),files=mods,exdir=tmp,tar='internal');for(f in head(mods,-1))sys.source(file.path(tmp,f),ker);load(file.path(tmp,tail(mods,1)),envir=ker)
cl<-c('B-cells','CD4','CD8','NK','Monocytes','Neutrophils')
mark<-rd(file.path(src,'markers.csv'));lib<-rd(file.path(src,'reference_libraries.csv'));map<-rd(mapfile);fam<-read.csv(file.path(src,'all59','expression.csv.gz'),check.names=FALSE)[[1]]
stopifnot(!anyDuplicated(fam),length(fam)==14522,!anyDuplicated(map$entrez),!anyDuplicated(map$ensembl),!any(fam%in%mark$gene_id))
ref0<-read.delim(file.path(inroot,'GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz'),check.names=FALSE);Z<-as.matrix(ref0[lib$library]);rownames(Z)<-ref0[[1]];stopifnot(all(table(lib$donor,lib$cell)==1))
Z<-sweep(Z,2,colSums(Z),'/');reference<-sapply(cl,function(k)rowMeans(Z[,lib$cell==k,drop=FALSE]))
rownames(reference)<-rownames(Z)
for(acc in c('GSE72509','GSE171110','GSE154918')){
 s<-rd(file.path(dest,paste0(acc,'_samples.csv')));id<-s$sample_id;stopifnot(!anyDuplicated(id),!anyDuplicated(s$subject))
 raw<-read.delim(file.path(inroot,paste0(acc,'_counts.gz')),check.names=FALSE);stopifnot(all(id%in%names(raw)),!anyDuplicated(raw[[1]]),!anyDuplicated(names(raw)))
 y<-as.matrix(raw[id]);rownames(y)<-as.character(raw[[1]]);stopifnot(all(is.finite(y)),min(y)>=0,all(y==floor(y)));tot<-colSums(y);stopifnot(min(tot)>0)
 eff<-tot*ker$calcNormFactors.default(y,lib.size=tot,method='TMM')
 mk<-mark;mk$entrez<-map$entrez[match(mk$gene_id,map$ensembl)];mk<-mk[as.character(mk$entrez)%in%rownames(y),]
 stopifnot(!anyDuplicated(mk$entrez),!anyDuplicated(mk$gene_id),all(table(mk$cell_class)>=15))
 R<-reference[mk$gene_id,,drop=FALSE];M<-t(y[as.character(mk$entrez),,drop=FALSE]);mass<-colSums(R);anchor<-mean(mass)
 mask<-lapply(cl,function(k)which(mk$cell_class==k));names(mask)<-cl
 infer<-function(den,R,scale){
   stopifnot(min(den)>0)
   p<-ker$dtangle(Y=log2(1+scale*sweep(M,1,den,'/')),references=log2(1+scale*t(R)),markers=mask,n_markers=lengths(mask),data_type='rna-seq')$estimates
   stopifnot(identical(rownames(p),id),identical(colnames(p),cl),all(is.finite(p)),min(p)>=0,max(abs(rowSums(p)-1))<1e-8);p
 }
 A<-infer(eff,R,1e6);bm<-infer(rowSums(M),sweep(R,2,mass,'/'),1e6*anchor);B<-sweep(bm,2,mass,'/');B<-B/rowSums(B)
 ent<-map$entrez[match(fam,map$ensembl)];ok<-as.character(ent)%in%rownames(y);g<-fam[ok]
 Y<-t(log2(1+1e6*sweep(y[as.character(ent[ok]),,drop=FALSE],2,eff,'/')))
 stopifnot(length(g)>1000,!any(g%in%mk$gene_id))
 for(v in if(acc=='GSE154918')c(acc,paste0(acc,'_WIMR')) else acc){
  take<-if(v==acc)rep(TRUE,length(id)) else s$prefix=='WIMR';out<-file.path(dest,v);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(s[take,setdiff(names(s),'prefix'),drop=FALSE],file.path(out,'samples.csv'),row.names=FALSE)
  write.csv(data.frame(gene=g),file.path(out,'genes.csv'),row.names=FALSE)
  for(k in c('A','B'))write.csv(data.frame(sample_id=id[take],get(k)[take,,drop=FALSE],check.names=FALSE),file.path(out,paste0(k,'.csv')),row.names=FALSE)
  writeBin(as.double(t(Y[take,,drop=FALSE])),file.path(out,'y.bin'),size=8,endian='little')
  write.csv(data.frame(cohort=v,n=sum(take),cases=sum(s$exposure[take]),genes=length(g),retained_markers=nrow(mk),maximum_fraction_change=max(abs(A[take,]-B[take,]))),file.path(out,'dimensions.csv'),row.names=FALSE)
  print(c(v,sum(take),length(g),nrow(mk)))
 }
}
