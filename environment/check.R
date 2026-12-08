a<-commandArgs(TRUE);stopifnot(length(a)>=1)
if(length(a)>1).libPaths(c(a[-1],.libPaths()))
same_version<-function(actual,expected)isTRUE(package_version(actual)==package_version(expected))
check<-function(r,pk){
  if(as.character(getRversion())!=r)stop("Need R ",r,", found ",getRversion())
  for(n in names(pk)){
    if(!requireNamespace(n,quietly=TRUE))stop("Cannot load ",n,"; need ",pk[[n]])
    actual<-getNamespaceVersion(n)
    if(!same_version(actual,pk[[n]]))stop("Need ",n," ",pk[[n]],"; found ",actual)
  }
}
switch(a[1],selftest=stopifnot(same_version("1.7.6","1.7-6"),!same_version("1.7-5","1.7-6"),!same_version("1.5.2","1.5.1")),
       audit=check("4.4.2",c()),voom=check("4.5.3",c(limma="3.66.0",statmod="1.5.2")),
       edger=check("4.4.2",c(edgeR="4.4.2",limma="3.62.2",locfit="1.5.9.12",statmod="1.5.1")),
       core={check("4.5.3",c(dtangle="2.0.9",edgeR="4.8.2",jsonlite="2.0.0",MuSiC="1.0.0",e1071="1.7.17"));stopifnot(identical(packageDescription("MuSiC")$RemoteSha,"f21fe67f5670d5e9fca0ad7550abaae3423eb59c"))},
       banks=check("4.5.3",c(SingleCellExperiment="1.32.0",Matrix="1.7-6",HDF5Array="1.38.0")),stop("Unknown profile"))
cat(a[1],"runtime OK\n")
