# Simulation

library(tidyverse)
library(mvtnorm)
library(reshape)
library(refund)
library(mgcv)
library(pracma)
library(future)
library(future.apply)

source("./Functions/eval.EF.R")
source("./Functions/eval.EF.grid.R")
source("./Functions/MSE_ef.R")
source("./Functions/dvfpca_ker.R")
source("./Functions/dvfpca_tpb.R")


Method = "TPB"

loop = data.frame(Case = rep(1:2, each = 6),
                 N = rep(c(100,500,100,500), each = 3),
                 SIG = rep(c(0.01, 0.1, 1), 4))

for(z in 1:12){

  Case = loop$Case[z]
  N = loop$N[z]
  SIG = loop$SIG[z]
  
  fn = paste0("./Data/Data - Case ", Case, " N", N, " Sig", SIG,".rds")
  
  data.list = readRDS(fn)
  
  plan("multisession", workers = 10)
  
  RESULTS = do.call(rbind, future_lapply(data.list, function(D){
    
    # fit   
    tC = system.time({
      
      if(Method == "Ker"){
        test = dvfpca_ker(m = D$mi, 
                                X = D$X, 
                                K = 10, 
                                M = 100, 
                                cov.est = 'face')
      }
      
      if(Method == "TPB"){
       test = dvfpca_tpb(m = D$mi, 
                          X = D$X, 
                          K = 10, 
                          M = 100,
                          covtpb.k = 100)
      }
    })
      
    # get MSE functions 
    
    Ye = sum((test$recon-D$X)^2)/N/nrow(test$recon)
    
    
      c(Ye, MSE_ef(test$eig_df, case = Case), tC['elapsed'])
  }, future.seed = T))
  
  plan(sequential)
  
  colnames(RESULTS) = c("X", "E1", "E2", "TC")
  
  fname = paste0("./Results/Case ", Case, " ", Method, " N", N, " Sig", SIG, ".rds")
  
  saveRDS(RESULTS, file = fname)
  print(paste0("Saved: ", fname))
  
}

