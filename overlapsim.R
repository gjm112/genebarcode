The question: Can you help us calculate how improbable this is? 
  The current estimate is there are ~20,000 protein coding genes 
in the human genome, so clearly if you randomly drew 75 genes 
from 20,000 and 211 from 20,000, it would be highly improbable 
that 7 would be in common.

set.seed(1234)

n_overlap <- rep(NA, nsim)
for (i in 1:nsim){print(i)
x <- sample(1:20000,211)
y <- sample(1:20000,75)
n_overlap[i] <- length(intersect(x,y))
}
table(n_overlap)

#exact solution:
#exact <- (choose(20000,7)*choose(20000-7,211)*choose(20000-7-211,75))/choose(20000,211)*choose(20000,75)
#exact <- lchoose(20000,7) + lchoose(20000-7,75-7) + lchoose(20000-75,211-7) - lchoose(20000,211) - lchoose(20000,75)
exact <- lchoose(20000,7:30) + lchoose(20000-7:30,75-7:30) + lchoose(20000-75,211-7:30) - lchoose(20000,211) - lchoose(20000,75)
1/sum(exp(exact))


n_overlap <- function(i){
  print(i)
  x <- sample(1:20000,211)
  y <- sample(1:20000,75)
  return(length(intersect(x,y)))
}
library(parallel)
nsim <- 10000000
set.seed(1234)
start <- Sys.time()
overlap <- mclapply(1:nsim,n_overlap)
table(unlist(overlap))/nsim
end <- Sys.time()
end-start

nsim/sum(unlist(overlap)>=7)
sum(unlist(overlap)>=7)/nsim

