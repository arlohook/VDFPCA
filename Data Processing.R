library(tidyverse)
library(readxl)
library(c3dr)


n = 44
subs <- paste0("sub", sprintf("%02d", 1:n), "/")

participants = read_xlsx("./28890545/Participants/participant_log.xlsx", skip = 1)[-c(23:26),1:3]


path = "./28890545/Kinematic_data/Kinematic_data/Raw_c3d_files/"
DL = vector('list', n)

for(i in 1:n){
  folder = paste0(path, subs[i])
  if(i %in% c(5)){next}
  files = list.files(path = folder)
  
  files = files[grep("DJ", files)]
  nj = length(files)
  if(nj <1){next}
  
  DL[[i]] = list(matrix(NA, 1000, nj), numeric(nj), character(nj))
  
  DL[[i]][[3]] = files
  
  files = paste0(folder, files)

  
  
  for(j in 1:nj){
    dat <- c3d_read(files[j])
    FL = dat$forceplatform[[1]]$forces[,3]
    FR = dat$forceplatform[[2]]$forces[,3]
    FT = FL + FR
    CT = FT[(which(FT > 50)[1]):length(FT)]
    CT = CT[1:c(50+which(CT[-c(1:50)]<20)[1])]
    DL[[i]][[2]][j] = length(CT)
    CT = spline(y = CT, x = 1:length(CT), n = 1000)$y
    
    DL[[i]][[1]][,j] = CT
    
  }
}


DL = DL[lapply(DL, length)>0]

DUR = do.call(c, lapply(DL, function(i){i[[2]]}))

TRIALS = do.call(c, lapply(DL, function(i){i[[3]]}))

Meta = data.frame("participants" = paste0("sub",  substr(TRIALS, 2, 3)),
                  "fatigue" = grepl("_f_", TRIALS),
                  "duration" = DUR) %>%
       left_join(participants, by = "participants") %>%
       mutate("ACLR" = ifelse(`group (ACLG=1 ; CG=2)` == "1", T, F),
              "sex" = ifelse(`Gender (female=1; male=2)` == "1", "Female", "Male")) %>%
       select(participants, sex, ACLR, fatigue, duration)

FORCE = do.call(cbind, lapply(DL, function(i){i[[1]]}))

enforce_zero_endpoints <- function(X, time = seq_len(nrow(X))) {
  
  Tn <- nrow(X)
  N <- ncol(X)
  
  out <- matrix(NA, Tn, N)
  
  for(i in seq_len(N)) {
    
    endpoint_line <-
      X[1,i] +
      (time - time[1]) /
      (time[T] - time[1]) *
      (X[Tn,i] - X[1,i])
    
    out[,i] <- X[,i] - endpoint_line
  }
  out[1,] = 0
  out
}


FORCE = enforce_zero_endpoints(FORCE)

par(mfrow = c(1,2))
matplot(FORCE, type = 'l', ylab = "Force (N)", xlab = "Normalised Duration")
hist(DUR)

OUT = list("Meta" = Meta, "Forces" = FORCE)
saveRDS(OUT, file = "./Data/Drop Jump Data.rds")
