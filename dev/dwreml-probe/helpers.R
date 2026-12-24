## Probe helpers for dev/review-dwreml.md: the evaluation of a dwreml fit at given variance parameters through its
## coefficient matrix (snp = TRUE), Satterthwaite df by differences, and the same by hand from Sigma(theta).
## Run from this folder: Rscript --vanilla cases.R <case> [kr]   (one R process per case)
suppressMessages({library(dwreml);library(nlme)}); q<-function(e){capture.output(r<-e);r}; OP<-dwreml.options()
Xof<-function(m,d){ b<-coef(m)$fixed; k<-drop(m$vcoeff$fixed)!=0; sapply(rownames(b)[k],function(n) Reduce(`*`,lapply(strsplit(n,":")[[1]],function(s){ if(s=="(Intercept)") return(rep(1,nrow(d))); if(s%in%names(d)) return(d[[s]]); v<-names(d)[vapply(names(d),function(z) startsWith(s,paste0(z,"_")),NA)]; v<-v[which.max(nchar(v))]; as.numeric(as.character(d[[v]])==substring(s,nchar(v)+2))}))) }
ar<-function(r,n) r^abs(outer(1:n,1:n,"-")); ind<-function(f) model.matrix(~f-1)
get<-function(m){ on.exit(dwreml.options(snp=FALSE,fixgammas=FALSE,maxit=OP$maxit)); dwreml.options(maxit=1,fixgammas=TRUE,snp=TRUE); cl<-m$call; cl$G.param<-m$G.param; cl$R.param<-m$R.param; cl$data<-as.name("d"); q(eval(cl,globalenv())) }
Cof<-function(f){ t<-f$snp$C; n<-length(f$snp$rhs); i<-pmax(t[,1],t[,2]); j<-pmin(t[,1],t[,2]); Matrix::sparseMatrix(i=i,j=j,x=t[,3],dims=c(n,n),symmetric=TRUE) }
Vm<-function(f){ p<-sum(drop(f$vcoeff$fixed)!=0); C<-Cof(f); n<-nrow(C); E<-Matrix::sparseMatrix(i=1:p,j=1:p,x=1,dims=c(n,p)); as.matrix(Matrix::solve(C,E)[1:p,1:p])*f$sigma2 }
walk<-function(L,fun){ for(i in seq_along(L)) for(j in seq_along(L[[i]])) if(is.list(L[[i]][[j]])&&!is.null(L[[i]][[j]]$initial)) L[[i]][[j]]$initial<-fun(L[[i]][[j]]$initial,names(L)[i],names(L[[i]])[j]); L }
pars<-function(m){ o<-numeric(); g<-function(x,a,b){ if(!all(is.na(x))) o<<-c(o,x); x }; walk(m$G.param,g); walk(m$R.param,g); o }
setp<-function(m,nm,val){ hit<-0; s<-function(x,a,b){ k<-which(names(x)==nm & !is.na(x)); if(length(k)){ hit<<-hit+length(k); at<-attributes(x); x[k]<-val; attributes(x)<-at }; x }; m$G.param<-walk(m$G.param,s); m$R.param<-walk(m$R.param,s); if(hit!=1) stop("parameter ",nm," found ",hit," times"); m }
satt<-function(m,h=1e-3){ p<-pars(m); v<-m$vparameters; free<-!(m$vparameters.con%in%c("B","F","S")); A<-as.matrix(m$ai); V0<-Vm(get(m)); hasS<-nrow(A)==length(v)+1; s2<-m$sigma2
 t0<-proc.time()[[3]]; D<-lapply(which(free),function(i){ st<-if(m$vparameters.type[i]=="R") h else h*max(abs(v[i]),.05); a<-get(setp(m,names(v)[i],v[[i]]+st)); b<-get(setp(m,names(v)[i],v[[i]]-st)); if(max(abs(a$vparameters[i]-v[i]-st),abs(b$vparameters[i]-v[i]+st))>1e-10) stop("not moved: ",names(v)[i]); (Vm(a)/a$sigma2-Vm(b)/b$sigma2)*s2/(2*st) }); k<-which(free); if(hasS){ D<-c(D,list(V0/s2)); k<-c(k,nrow(A)) }
 list(V=V0,D=D,A=A[k,k,drop=FALSE],time=proc.time()[[3]]-t0) }
dfL<-function(z,L) apply(L,1,function(l){ v<-drop(l%*%z$V%*%l); g<-vapply(z$D,function(d) drop(l%*%d%*%l),0); 2*v^2/drop(g%*%z$A%*%g) })
hand<-function(m,d,Sig,resp="y"){ th<-c(m$vparameters,if(nrow(m$ai)>length(m$vparameters)) c(s2=m$sigma2)); S<-function(t) if(length(t)>length(m$vparameters)) Sig(t[seq_along(m$vparameters)],t[[length(t)]]) else Sig(t,m$sigma2)
 X<-Xof(m,d); y<-d[[resp]]; S0<-S(th); Si<-solve(S0); Phi<-solve(crossprod(X,Si%*%X)); P<-Si-Si%*%X%*%Phi%*%t(X)%*%Si; dS<-lapply(seq_along(th),function(i){ h<-1e-5*max(abs(th[i]),.05); a<-th;a[i]<-a[i]+h;b<-th;b[i]<-b[i]-h;(S(a)-S(b))/(2*h)}); Py<-P%*%y; W<-sapply(dS,function(s) s%*%Py); AI<-.5*crossprod(W,P%*%W); XS<-Si%*%X
 H<-matrix(0,length(th),length(th)); EI<-H; for(i in seq_along(th)) for(j in seq_along(th)) EI[i,j]<-.5*sum((P%*%dS[[i]])*t(P%*%dS[[j]])); list(V=Phi,D=lapply(dS,function(s) Phi%*%crossprod(XS,s%*%XS)%*%Phi),A=solve(AI),E=solve(EI)) }
cmp<-function(tag,m,d,Sig=NULL,resp="y"){ z<-satt(m); n<-ncol(z$V); L<-cbind(0,diag(n-1)); L<-L[seq_len(min(6,n-1)),,drop=FALSE]; r<-rbind(eval=dfL(z,L)); for(h in c(1e-2,1e-4)) r<-rbind(r,dfL(satt(m,h),L)); rownames(r)<-c("h=1e-3","h=1e-2","h=1e-4"); if(!is.null(Sig)){ H<-hand(m,d,Sig,resp); r<-rbind(r,HAND=dfL(H,L)); H$A<-H$E; r<-rbind(r,"HAND expected info"=dfL(H,L)); }; cat("== ",tag," npar",length(m$vparameters)," time",z$time,"\n"); print(round(r,4)) }

