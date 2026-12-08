# Fixed protocol. Marker selection is reference-only; the tested response is never renormalized between arms.
build_blood <- function(src, out) {

  armA<-"fractions_a.csv";armB<-"fractions_b.csv"
  read_meta<-function(n)read.csv(file.path(out,n),colClasses="character",check.names=FALSE)
  ids_ok<-function(x)length(x)>0 && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  read_mat<-function(n,integer_counts=FALSE){
    f<-file.path(src,n)
    h<-names(read.delim(f,nrows=0,check.names=FALSE))
    z<-read.delim(f,check.names=FALSE,quote="",comment.char="",
                  colClasses=c("character",rep(if(integer_counts)"integer" else "numeric",length(h)-1)))
    ids<-z[[1]];m<-as.matrix(z[-1]);rownames(m)<-ids
    stopifnot(ids_ok(ids),ids_ok(colnames(m)),all(is.finite(m)),min(m)>=0)
    m
  }
  lanes<-read_meta("target_lanes.csv");people<-read_meta("cohort.csv");sorted<-read_meta("reference_libraries.csv")
  Ylane<-read_mat("GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz",TRUE)
  stopifnot(setequal(colnames(Ylane),lanes$lane),ids_ok(lanes$lane),all(table(lanes$donor_id)==2))
  removed<-people$donor_id=="SLE_21"
  stopifnot(sum(removed)==1L,people$exposure[removed]=="1",people$flowcell[removed]=="C8078ANXX",
            setequal(lanes$gsm[lanes$donor_id=="SLE_21"],c("GSM3057271","GSM3057272")))
  {
    people<-people[!removed,,drop=FALSE]
    lanes<-lanes[lanes$donor_id!="SLE_21",,drop=FALSE]
  }
  id<-people$donor_id
  used<-Ylane[,lanes$lane,drop=FALSE]
  Y<-t(rowsum(t(used),group=lanes$donor_id,reorder=FALSE))[,id,drop=FALSE]
  stopifnot(identical(dim(Y),c(62069L,59L)),
            sum(as.double(Y))==sum(as.double(used)),ncol(used)==2L*length(id))
  rm(Ylane,used)
  Z<-read_mat("GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz")
  stopifnot(identical(dim(Z),c(50045L,134L)),all(sorted$library %in% colnames(Z)),ids_ok(sorted$library))
  cell<-c("B-cells","CD4","CD8","NK","Monocytes","Neutrophils")
  stopifnot(all(table(sorted$donor,sorted$cell)==1),length(unique(sorted$donor))==4,
            setequal(sorted$cell,cell))
  Z<-Z[,sorted$library,drop=FALSE]
  # The deposited reference values are linear normalized counts. Do not treat these as raw target counts.
  stopifnot(min(colSums(Z))>0)
  Z<-sweep(Z,2,colSums(Z),"/")
  A<-sapply(cell,function(k) rowMeans(Z[,sorted$cell==k,drop=FALSE]))
  stopifnot(max(abs(colSums(A)-1))<1e-8)
  common<-intersect(rownames(A),rownames(Y)); ref<-A[common,,drop=FALSE]
  mark<-lapply(seq_along(cell),function(k){
    other<-do.call(pmax,as.data.frame(ref[,-k,drop=FALSE]))
    s<-log2((1e6*ref[,k]+1)/(1e6*other+1))
    ok<-which(1e6*ref[,k]>=10 & s>0)
    stopifnot(length(ok)>=25)
    common[ok[order(-s[ok],common[ok],method="radix")[1:25]]]
  })
  genes<-unlist(mark,use.names=FALSE);stopifnot(ids_ok(genes),length(genes)==150)
  owner<-rep(cell,each=25L);P<-ref[genes,,drop=FALSE];m<-colSums(P);anchor<-mean(m)
  stopifnot(all(m>0 & m<1))
  kidx<-lapply(cell,function(k)which(owner==k));names(kidx)<-cell
  # These files are unmodified code/data from edgeR 4.8.2 and dtangle 2.0.9.
  kernels<-new.env(parent=environment())
  sys.source(file.path(src,"calcNormFactors.R"),envir=kernels)
  members<-paste0("dtangle/R/",c("baseline_fn.R","combine_Y_refs.R","dtangle.R","get_gamma.R",
                                  "marker_list.R","phats_fn.R","process_markers.R","sysdata.rda"))
  tmp<-tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  utils::untar(file.path(src,"dtangle_2.0.9.tar.gz"),exdir=tmp,files=members,tar="internal")
  for(f in members[grepl("\\.R$",members)])sys.source(file.path(tmp,f),envir=kernels)
  load(file.path(tmp,tail(members,1)),envir=kernels)
  lib<-colSums(Y);stopifnot(min(lib)>0)
  eff<-lib*kernels$calcNormFactors.default(Y,lib.size=lib,method="TMM")
  M<-t(Y[genes,,drop=FALSE]);marklib<-rowSums(M)
  stopifnot(min(marklib)>0,all(is.finite(eff)),min(eff)>0)
  predict<-function(den,R,scale){
    p<-kernels$dtangle(Y=log2(1+scale*sweep(M,1,den,"/")),
                    references=log2(1+scale*t(R)),markers=kidx,n_markers=lengths(kidx),
                    data_type="rna-seq")$estimates
    stopifnot(identical(dim(p),c(length(id),6L)),identical(colnames(p),cell),
              all(is.finite(p)),min(p)>=0,max(abs(rowSums(p)-1))<1e-8)
    rownames(p)<-id;p
  }
  a<-predict(eff,P,1e6)
  bmarker<-predict(marklib,sweep(P,2,m,"/"),1e6*anchor)
  b<-sweep(bmarker,2,m,"/");b<-b/rowSums(b)
  recover<-sweep(b,2,m,"*");recover<-recover/rowSums(recover)
  stopifnot(max(abs(recover-bmarker))<1e-12)
  test<-rowSums(sweep(Y,2,lib/1e6,">="))>=ceiling(length(id)/2) & !rownames(Y)%in%genes
  stopifnot(sum(test)>1000,!any(rownames(Y)[test]%in%genes))
  resp<-log2(1+1e6*sweep(Y[test,,drop=FALSE],2,eff,"/"))
  s<-data.frame(sample_id=id,donor_id=id,exposure=as.numeric(people$exposure),
      cov_age=as.numeric(scale(as.numeric(people$cov_age))),cov_sex_male=as.numeric(people$cov_sex_male),
      cov_flowcell_caseonly=as.numeric(people$flowcell=="C7JK7ANXX"))
  put<-function(z,n)write.csv(z,file.path(out,n),row.names=FALSE)
  put(people,"analyzed_cohort.csv");put(lanes,"analyzed_lanes.csv")
  put(data.frame(gene_id=genes,cell_class=owner),"markers.csv")
  put(data.frame(cell_class=cell,reference_marker_mass=m,balanced_anchor=anchor),"reference_scale.csv")
  put(data.frame(sample_id=id,raw_library=lib,TMM_effective_library=eff,marker_reads=marklib),"denominators.csv")
  groups<-c("all59","shared_flowcell47")
  for(n in groups) {
    loc<-file.path(out,n);dir.create(loc,showWarnings=FALSE)
    take<-if(n==groups[1])rep(TRUE,length(id)) else people$flowcell=="C8078ANXX"
    ss<-s[take,,drop=FALSE]
    if(n!=groups[1])ss$cov_flowcell_caseonly<-NULL
    stopifnot(sum(ss$exposure)==(if(n==groups[1])31L else 19L)-1L,sum(!ss$exposure)==29)
    write.csv(ss,file.path(loc,"samples.csv"),row.names=FALSE)
    for(arm in c(armA,armB)){
      p<-if(arm==armA)a else b
      write.csv(data.frame(sample_id=id[take],p[take,,drop=FALSE],check.names=FALSE),
                file.path(loc,arm),row.names=FALSE)
    }
    con<-gzfile(file.path(loc,"expression.csv.gz"),"wt",compression=5)
    tryCatch(write.csv(data.frame(gene_id=rownames(resp),resp[,take,drop=FALSE],check.names=FALSE),
                       con,row.names=FALSE),finally=close(con))
  }
  put(data.frame(bulk_genes=nrow(Y),reference_genes=nrow(Z),shared_genes=length(common),
    planned_genes=sum(test),markers=length(genes),target_donors=length(id),
    reference_donors=length(unique(sorted$donor)),reference_libraries=nrow(sorted),
    classes=length(cell),dtangle_gamma=kernels$get_gamma("rna-seq")),"preparation_summary.csv")
}


a<-commandArgs(TRUE);stopifnot(length(a)==2);build_blood(a[1],a[2])
