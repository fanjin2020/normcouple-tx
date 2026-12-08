source("geometry.R")
a<-commandArgs(TRUE); prepared<-a[1];rawdir<-a[2];endpoints<-a[3];out<-a[4]
RNGkind("Mersenne-Twister","Inversion","Rejection")
rd <- function(file,...) read.csv(file,check.names=FALSE,...)
put <- function(obj,file) write.csv(obj,file.path(out,paste0(file,".csv")),row.names=FALSE,na="")
closed <- function(a) {stopifnot(all(is.finite(a)),min(a)>=0,max(abs(rowSums(a)-1))<1e-8);a}
tight <- function(a,b,tol=1e-8) stopifnot(identical(dim(a),dim(b)),length(a)==length(b),max(abs(a-b))<tol)
blood <- function() {
  loc<-endpoints;pr<-prepared
  src<-rawdir
  get<-function(p,n)rd(file.path(p,paste0(n,".csv")))
  den<-get(pr,"denominators");mark<-get(pr,"markers");refid<-get(pr,"reference_libraries");lanes<-get(pr,"analyzed_lanes")
  cells<-c("B-cells","CD4","CD8","NK","Monocytes","Neutrophils")
  take_matrix<-function(n){
    a<-read.delim(file.path(src,n),check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
    stopifnot(!anyDuplicated(a[[1]])); b<-as.matrix(a[-1]);rownames(b)<-a[[1]];b
  }
  ct<-take_matrix("GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz")
  stopifnot(all(table(lanes$donor_id)==2),!("SLE_21"%in%lanes$donor_id),all(lanes$lane%in%colnames(ct)))
  M<-rowsum(t(ct[mark$gene_id,lanes$lane,drop=FALSE]),lanes$donor_id,reorder=FALSE)[den$sample_id,,drop=FALSE]
  tight(as.numeric(rowSums(M)),as.numeric(den$marker_reads),1e-6)
  lib<-tapply(colSums(ct[,lanes$lane,drop=FALSE]),lanes$donor_id,sum)[den$sample_id]
  tight(as.numeric(lib),as.numeric(den$raw_library),1e-6);rm(ct)
  z<-take_matrix("GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz")[,refid$library,drop=FALSE]
  z<-sweep(z,2,colSums(z),"/")
  ref<-sapply(cells,function(c) rowMeans(z[mark$gene_id,refid$cell==c,drop=FALSE]));rm(z)
  mass<-colSums(ref); scale<-get(pr,"reference_scale");stopifnot(identical(scale$cell_class,cells));tight(as.numeric(mass),scale$reference_marker_mass)
  ids<-lapply(cells,function(k)which(mark$cell_class==k));names(ids)<-cells
  env<-new.env(parent=environment()); tmp<-tempfile();dir.create(tmp)
  libs<-paste0("dtangle/R/",c("baseline_fn.R","combine_Y_refs.R","dtangle.R","get_gamma.R","marker_list.R","phats_fn.R","process_markers.R","sysdata.rda"))
  untar(file.path(src,"dtangle_2.0.9.tar.gz"),files=libs,exdir=tmp,tar="internal")
  for (f in head(libs,-1))sys.source(file.path(tmp,f),envir=env)
  load(file.path(tmp,tail(libs,1)),envir=env)
  grid<-0:40/40
  Q<-lapply(grid,function(t){
    den_t<-exp((1-t)*log(den$TMM_effective_library)+t*log(den$marker_reads))
    s<-1e6*mean(mass)^t
    q<-env$dtangle(Y=log2(1+s*sweep(M,1,den_t,"/")),references=log2(1+s*t(sweep(ref,2,mass^t,"/"))),
                   markers=ids,n_markers=lengths(ids),data_type="rna-seq")$estimates
    stopifnot(identical(colnames(q),cells))
    q<-sweep(q,2,mass^t,"/");q<-closed(q/rowSums(q));rownames(q)<-den$sample_id;q
  })
  put(do.call(rbind,lapply(seq_along(grid),function(i)data.frame(t=grid[i],sample_id=den$sample_id,Q[[i]],check.names=FALSE))),"path_fractions")
  totals<-gridrows<-events<-list()
  for(set in c("all59","shared_flowcell47")){
    here<-file.path(pr,set); sam<-get(here,"samples");a<-get(here,"fractions_a");b<-get(here,"fractions_b")
    y<-rd(file.path(here,"expression.csv.gz"))
    ids_g<-y[[1]]; Y<-t(as.matrix(y[-1])); n<-length(ids_g)
    stopifnot(n==14522L,!anyDuplicated(ids_g),identical(names(y)[-1],sam$sample_id),
              identical(a$sample_id,sam$sample_id),identical(b$sample_id,sam$sample_id),
              identical(names(a)[-1],cells),identical(names(b)[-1],cells),!anyDuplicated(sam$sample_id))
    E<-get(file.path(loc,set),"genes");stopifnot(identical(ids_g,E$gene))
    ix<-match(sam$sample_id,den$sample_id);stopifnot(!anyNA(ix))
    tight(unname(Q[[1]][ix,]),unname(as.matrix(a[-1])));tight(unname(Q[[41]][ix,]),unname(as.matrix(b[-1])))
    cov<-cbind(intercept=1,as.matrix(sam[startsWith(names(sam),"cov_")]))
    for(path in c("input_refit","fraction_linear")){
      hits<-matrix(FALSE,n,41);prev<-NULL
      for(j in seq_along(grid)){
        t<-grid[j];p<-if(path=="input_refit")Q[[j]][ix,,drop=FALSE] else (1-t)*as.matrix(a[-1])+t*as.matrix(b[-1])
        D<-design(sam$exposure,cov,closed(p));fit<-fit_many(prep_fit(D),Y);q<-qbh(fit$p); hits[,j]<-q<=.05
        if(path=="input_refit" && j>1){
          delta<-which(hits[,j]!=hits[,j-1])
          if(length(delta)) {
            alone<-vapply(delta,function(h){pv<-prev;pv[h]<-fit$p[h];p.adjust(pv,"BH")[h]<=.05},logical(1))
            events[[length(events)+1L]]<-data.frame(cohort=set,step=j-1L,gene=ids_g[delta],
              gain=as.integer(hits[delta,j]),own_only=as.integer(alone),peers_needed=as.integer(alone!=hits[delta,j]))
          }
        }
        prev<-fit$p
        if(j%in%c(1,41)){k<-as.integer(j==41);tight(fit$beta,E[[paste0("beta",k)]]);tight(fit$se,E[[paste0("se",k)]]);tight(q,E[[paste0("q",k)]])}
        gridrows[[length(gridrows)+1L]]<-data.frame(cohort=set,path=path,t=t,discoveries=sum(hits[,j]),df=fit$df)
      }
      gz<-gzfile(file.path(out,sprintf("calls_%s_%s.csv.gz",set,path)),"wt")
      write.csv(data.frame(gene=ids_g,hits*1L),gz,row.names=FALSE);close(gz)
      for(step in c(1L,2L)){
        G<-hits[,seq(1,41,by=step),drop=FALSE];last<-ncol(G); eq<-G[,1]==G[,last]
        flips<-rowSums(G[,-1]!=G[,-last]);hid<-eq & flips>0
        totals[[length(totals)+1L]]<-data.frame(cohort=set,path=path,points=last,family=n,baseline=sum(G[,1]),alternative=sum(G[,last]),
          endpoint_crossings=sum(!eq),endpoint_stable=sum(eq),hidden=sum(hid),transient_entry=sum(hid&!G[,1]),transient_exit=sum(hid&G[,1]),
          any_change=sum(flips>0),multiple_flips=sum(flips>1),max_flips=max(flips))
      }
    }
  }
  put(do.call(rbind,totals),"path_summary");put(do.call(rbind,gridrows),"path_grid")
  ev<-do.call(rbind,events);put(ev,"path_local_events")
  ss<-list()
  for(k in unique(ev$cohort)){
    endpoint<-read.csv(file.path(endpoints,k,"peer_witnesses.csv"),colClasses=c(gene="character"))
    for(direction in c("loss","gain")){
      v<-ev[ev$cohort==k & ev$gain==as.integer(direction=="gain"),]
      ep<-endpoint[endpoint$direction==direction,];peer<-ep$gene[ep$minimum_peers>0]
      loc<-v$gene[v$peers_needed>0]
      ss[[length(ss)+1L]]<-data.frame(cohort=k,direction=direction,events=nrow(v),events_needing_peers=length(loc),unique_event_genes=length(unique(v$gene)),endpoint_crossings=nrow(ep),endpoint_needing_peers=length(peer),also_needing_peers_at_local_crossing=length(intersect(peer,loc)))
    }
  }
  put(do.call(rbind,ss),"path_local_summary")
}

blood()
