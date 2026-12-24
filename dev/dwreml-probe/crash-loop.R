## Repeated calls: "Rscript --vanilla crash-loop.R blocks eval 150" crashes or hangs dwreml 1.0.95 after 28-135 calls (CinvFull); "blocks fit" does not
a<-commandArgs(TRUE); case<-a[1]; mode<-a[2]; N<-as.integer(a[3]); source("helpers.R"); set.seed(1); data(list=c("oats","shf"),package="dwreml")
d<-as.data.frame(shf); d<-d[order(d$Row,d$Column),]; o<-as.data.frame(oats); sink("/dev/null")
fit<-switch(case, ar=function() dwreml(yield~Variety,residual=~ar1(Row):ar1(Column),data=d,trace=FALSE), blocks=function() dwreml(yield~Variety,random=~Rep+RowBlk+ColBlk,data=d,trace=FALSE), oats=function() dwreml(yield~Variety*Nitrogen,random=~Blocks/Wplots,data=o,trace=FALSE), us=function() dwreml(yield~Variety*Nitrogen,random=~us(Variety,init=c(200,100,200,100,100,200)/177):Blocks,data=o,trace=FALSE))
if(mode%in%c("eval","cinv")) { rhs<-if(case%in%c("ar","blocks")) "1+Variety" else "1+Variety*Nitrogen"; m0<-fit(); dwreml.options(CinvFull=as.formula(paste("Cij(TRUE)~",rhs))); if(mode=="eval") dwreml.options(maxit=1,fixgammas=TRUE) }
if(mode=="fixg") { m0<-fit(); dwreml.options(maxit=1,fixgammas=TRUE) }
for(i in seq_len(N)){ if(mode=="eval"){ cl<-m0$call; cl$G.param<-m0$G.param; cl$R.param<-m0$R.param; f<-eval(cl) } else f<-fit(); cat(i,"\n",file=stderr()) }
