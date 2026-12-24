## Kenward-Roger covariance by hand and from differences of the evaluation
rep1<-function(tag,m,d,Sig,resp="y"){ assign("d",d,globalenv()); k<-length(m$vparameters); s0<-m$sigma2; hasS<-nrow(m$ai)>k; lin<-hasS && all(m$vparameters.type%in%c("V","C")); 
 # parameters: components c = ratio x sigma2 (linear), else as they are
 J<-diag(nrow(m$ai)); if(lin){ J[cbind(1:k,1:k)]<-s0; J[1:k,k+1]<-unname(m$vparameters) }; W<-J%*%as.matrix(m$ai)%*%t(J); th<-if(lin) c(unname(m$vparameters)*s0,s0) else c(unname(m$vparameters),if(hasS) s0)
 Sg<-function(t){ if(lin) Sig(setNames(t[1:k]/t[k+1],names(m$vparameters)),t[k+1]) else if(hasS) Sig(setNames(t[1:k],names(m$vparameters)),t[k+1]) else Sig(setNames(t,names(m$vparameters)),s0) }
 X<-Xof(m,d); n<-length(th); h<-pmax(abs(th),.05)*1e-3; e<-function(i) replace(numeric(n),i,h[i]); Si<-solve(Sg(th)); Phi<-solve(crossprod(X,Si%*%X)); S1<-lapply(1:n,function(i)(Sg(th+e(i))-Sg(th-e(i)))/(2*h[i]))
 S2<-function(i,j) (Sg(th+e(i)+e(j))-Sg(th+e(i)-e(j))-Sg(th-e(i)+e(j))+Sg(th-e(i)-e(j)))/(4*h[i]*h[j]); A<-Si%*%X; P<-lapply(S1,function(s) -t(A)%*%s%*%A); M<-M1<-0*Phi; Rmax<-0
 for(i in 1:n) for(j in 1:n){ Q<-t(A)%*%S1[[i]]%*%Si%*%S1[[j]]%*%A; R<-t(A)%*%S2(i,j)%*%A; Rmax<-max(Rmax,abs(R)*W[i,j]); M1<-M1+W[i,j]*(Q-P[[i]]%*%Phi%*%P[[j]]); M<-M+W[i,j]*(Q-P[[i]]%*%Phi%*%P[[j]]-R/4) }
 KR<-Phi+2*Phi%*%M%*%Phi; K1<-Phi+2*Phi%*%M1%*%Phi; L<-cbind(0,diag(ncol(Phi)-1)); L<-L[seq_len(min(5,nrow(L))),,drop=FALSE]; se<-function(V) sqrt(rowSums((L%*%V)*L)); cat("== ",tag,"linear",lin,"n par",n,"\n"); r<-rbind(unadjusted=se(Phi),KR_hand=se(KR),KR_firstorder_hand=se(K1))
 F<-function(t){ v<-if(lin) t[1:k]/t[k+1] else t[1:k]; mm<-m; for(i in 1:k) if(abs(v[i]-m$vparameters[i])>0) mm<-setp(mm,names(m$vparameters)[i],v[i]); f<-get(mm); Vm(f)/f$sigma2*(if(hasS) t[k+1] else 1) }
 if(k<=6){ t0<-proc.time()[[3]]; F0<-F(th); h<-pmax(abs(th),.05)*3e-3; ne<-0; D<-0*F0; for(i in 1:n) for(j in i:n){ d2<-if(i==j) (F(th+e(i))-2*F0+F(th-e(i)))/h[i]^2 else (F(th+e(i)+e(j))-F(th+e(i)-e(j))-F(th-e(i)+e(j))+F(th-e(i)-e(j)))/(4*h[i]*h[j]); D<-D+(if(i==j)1 else 2)*W[i,j]*d2 }; r<-rbind(r,"Phi - sum W d2Phi (eval)"=se(F0-D)); cat("time",proc.time()[[3]]-t0,"\n") }
 print(signif(r,6)) }
