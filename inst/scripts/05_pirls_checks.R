library(copyspiral); ns<-asNamespace("copyspiral")
d<-readRDS("pirls_model.rds")$data
f<-ns$concord_one; b<-deparse(f); i<-grep("list\\(est = est",b); b[i]<-sub("list\\(est = est","list(h = h, rs = rs, rd = rd, est = est",b[i]); g<-eval(parse(text=b),envir=ns)
o<-lapply(1:5,function(m)g(d,d$ability[,m],2,.05))
sh<-sapply(o,function(x){T<-x$est[1];S<-x$est[2];r<-S/T;h<-(x$h[,2]-r*x$h[,1])/T;c(r,sum(h^2)*x$G/(x$G-1))})
r<-mean(sh[1,]);V<-mean(sh[2,])+1.2*var(sh[1,]);cat("share",r,"SE",sqrt(V),"CI",r+c(-1,1)*1.976*sqrt(V),"\n")
# Fieller-type bootstrap of ratio
set.seed(1);h<-o[[1]]$h;B<-replicate(5000,{i<-sample(nrow(h),replace=TRUE);e<-o[[1]]$est[1:2]+colSums(h[i,]);e[2]/e[1]});cat("boot PV1",quantile(B,c(.025,.5,.975)),"\n")
# item-standardised: same item weights for both kinds of pairs
Y<-d$Y;cl<-as.integer(d$class);bk<-as.integer(d$booklet);th<-rowMeans(d$ability)
A<-t(sapply(seq_len(ncol(Y)),function(j){i<-which(!is.na(Y[,j]));D<-length(d$alt[[j]]);X<-ns$basis(th[i],2);P<-ns$probs(X,ns$mnl(Y[i,j],X,D));R<-outer(Y[i,j],1:D,"==")-P;S<-tcrossprod(R);u<-upper.tri(S);c0<-outer(cl[i],cl[i],"==");b0<-outer(bk[i],bk[i],"==");k<-function(m)c(sum(S[u&m]),sum(u&m));c(k(c0&b0),k(c0&!b0),k(!c0&b0),k(!c0&!b0))}))
raw<-colSums(A);cat("pooled diff",raw[1]/raw[2]-raw[3]/raw[4]-(raw[5]/raw[6]-raw[7]/raw[8]),"\n")
w<-A[,2]*A[,4]/(A[,2]+A[,4]);e<-A[,1]/A[,2]-A[,3]/A[,4]-A[,5]/A[,6]+A[,7]/A[,8];cat("item-matched diff",sum(w*e)/sum(w)," ratio same/diff pairs range",range(A[,2]/A[,4]),"\n")
for(p in c(.0113,.0219,.0427))cat("power with observed SE",p,pt(qt(.95,157),157,ncp=p/.00583,lower.tail=FALSE),"\n")
