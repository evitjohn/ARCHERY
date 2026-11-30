source("sim.R")
ancf <- function(tr,c){o<-character(0); while(tr[[c]]!="*"){c<-tr[[c]];o<-c(o,c)};o}
conc <- function(dl){ A<-dl$alphabet
  num <- den <- matrix(0,length(A),length(A),dimnames=list(A,A))
  for (p in dl$patients) { tr<-p$trees[[which.max(p$tree_w)]]; e<-p$events[p$events$in_alphabet,]
    cl<-tapply(e$clone,e$event,function(x)x[1]); evs<-names(cl)
    for(i in evs) for(j in evs) if(i!=j){ a<-cl[[i]];b<-cl[[j]]
      if(a %in% ancf(tr,b)){ num[i,j]<-num[i,j]+1; den[i,j]<-den[i,j]+1; den[j,i]<-den[j,i]+1 } } }
  ok <- den>=8 & upper.tri(den); fr<-num[ok]/den[ok]
  c(npairs=sum(ok), conc=mean(abs(2*fr-1)), strong=mean(fr>0.8|fr<0.2)) }
for (on in c(2,3.5,5,7)) { p<-default_par(); p$order_noise<-on
  r <- sapply(1:3, function(s) conc(sim_cohort(54,1,0,par=p,seed=s)))
  cat("order_noise",on,": npairs",round(mean(r[1,])),"conc",round(mean(r[2,]),3),"strong",round(mean(r[3,]),3),"\n") }
