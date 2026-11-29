library(tidyverse)
library(kableExtra)

Case = 1

KerLow100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig0.01.rds"))
KerMid100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig0.1.rds"))
KerHigh100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig1.rds"))

KerLow500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig0.01.rds"))
KerMid500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig0.1.rds"))
KerHigh500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig1.rds"))

TPBLow100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig0.01.rds"))
TPBMid100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig0.1.rds"))
TPBHigh100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig1.rds"))

TPBLow500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig0.01.rds"))
TPBMid500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig0.1.rds"))
TPBHigh500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig1.rds"))


Full1 = data.frame(rbind(KerLow100, KerMid100, KerHigh100,
                        KerLow500, KerMid500, KerHigh500,
                        TPBLow100, TPBMid100, TPBHigh100,
                        TPBLow500, TPBMid500, TPBHigh500)) %>% 
       mutate("Case" = 1,
              "Model" = rep(c("Fast", "Thin Plate"), each = 3000),
              "Noise" = rep(c(0.01,0.1,1,0.01,0.1,1, 0.01,0.1,1,0.01,0.1,1), each = 500),
              "Sample" = rep(c(100,500,100,500), each = 1500))

Case = 2

KerLow100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig0.01.rds"))
KerMid100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig0.1.rds"))
KerHigh100 = readRDS(paste0("./Results/Case ", Case, " Ker N100 Sig1.rds"))

KerLow500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig0.01.rds"))
KerMid500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig0.1.rds"))
KerHigh500 = readRDS(paste0("./Results/Case ", Case, " Ker N500 Sig1.rds"))

TPBLow100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig0.01.rds"))
TPBMid100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig0.1.rds"))
TPBHigh100 = readRDS(paste0("./Results/Case ", Case, " TPB N100 Sig1.rds"))

TPBLow500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig0.01.rds"))
TPBMid500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig0.1.rds"))
TPBHigh500 = readRDS(paste0("./Results/Case ", Case, " TPB N500 Sig1.rds"))


Full2 = data.frame(rbind(KerLow100, KerMid100, KerHigh100,
                         KerLow500, KerMid500, KerHigh500,
                         TPBLow100, TPBMid100, TPBHigh100,
                         TPBLow500, TPBMid500, TPBHigh500)) %>% 
  mutate("Case" = 2,
         "Model" = rep(c("Fast", "Thin Plate"), each = 3000),
         "Noise" = rep(c(0.01,0.1,1,0.01,0.1,1, 0.01,0.1,1,0.01,0.1,1), each = 500),
         "Sample" = rep(c(100,500,100,500), each = 1500))


Full = rbind(Full1, Full2) %>% mutate(X = sqrt(X),
                                     E1 = sqrt(E1),
                                     E2 = sqrt(E2))

Sumdf = Full %>% group_by(Case, Model, Sample, Noise) %>%
        summarise("RMSE $x(t)$" = paste0(round(mean(X, na.rm = T), 3), " (", round(sd(X, na.rm = T), 3),")"),
                  "RMSE $phi_1(m,t)$" = paste0(round(mean(E1, na.rm = T), 3), " (", round(sd(E1, na.rm = T), 3),")"),
                  "RMSE $phi_2(m,t)$" = paste0(round(mean(E2, na.rm = T), 3), " (", round(sd(E2, na.rm = T), 3),")"),
                  "Time" = paste0(round(mean(TC, na.rm = T), 2), " (", round(sd(TC, na.rm = T), 2),")"))


tab <- Sumdf %>%
  pivot_wider(
    id_cols = c(Case, Sample, Noise),
    names_from = Model,
    values_from = c(`RMSE $x(t)$`,
                    `RMSE $phi_1(m,t)$`,
                    `RMSE $phi_2(m,t)$`,
                    Time)
  )


extract_mean <- function(x) {
  as.numeric(sub("^([0-9.]+).*", "\\1", x))
}

pairs <- list(
  c("RMSE $x(t)$_Fast",       "RMSE $x(t)$_Thin Plate"),
  c("RMSE $phi_1(m,t)$_Fast", "RMSE $phi_1(m,t)$_Thin Plate"),
  c("RMSE $phi_2(m,t)$_Fast", "RMSE $phi_2(m,t)$_Thin Plate"),
  c("Time_Fast",             "Time_Thin Plate")
)

for(p in pairs){
  
  f <- p[1]
  t <- p[2]
  
  fv <- extract_mean(tab[[f]])
  tv <- extract_mean(tab[[t]])
  
  tab[[f]][fv < tv] <-
    paste0("\\textbf{", tab[[f]][fv < tv], "}")
  
  tab[[t]][tv < fv] <-
    paste0("\\textbf{", tab[[t]][tv < fv], "}")
}

rmse_tab <- tab %>%
  select(
    Case,
    Sample,
    Noise,
    `RMSE $x(t)$_Fast`,
    `RMSE $x(t)$_Thin Plate`,
    `RMSE $phi_1(m,t)$_Fast`,
    `RMSE $phi_1(m,t)$_Thin Plate`,
    `RMSE $phi_2(m,t)$_Fast`,
    `RMSE $phi_2(m,t)$_Thin Plate`
  )

colnames(rmse_tab) <- c(
  "Case",
  "Sample",
  "Noise",
  "Fast",
  "TP",
  "Fast",
  "TP",
  "Fast",
  "TP"
)

kbl(
  rmse_tab,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  align = rep("c", 9),
  linesep = ""
) %>%
  add_header_above(
    c(
      " " = 3,
      "$x(t)$" = 2,
      "$phi_1(m,t)$" = 2,
      "$phi_2(m,t)$" = 2
    )
  ) %>%
  collapse_rows(
    columns = c(1,2),
    valign = "middle",
    latex_hline = "none"
  ) %>%
  kable_styling(
    latex_options = "hold_position",
    position = "center"
  )


time_tab <- tab %>%
  select(
    Case,
    Sample,
    Noise,
    Time_Fast,
    `Time_Thin Plate`
  )

colnames(time_tab) <- c(
  "Case",
  "n",
  "sigma",
  "Fast",
  "TP"
)

kbl(
  time_tab,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  align = rep("c", 5),
  linesep = ""
) %>%
  add_header_above(
    c(
      " " = 3,
      "Compute Time (s)" = 2
    )
  ) %>%
  collapse_rows(
    columns = c(1, 2),
    valign = "middle",
    latex_hline = "none"
  ) %>%
  kable_styling(
    latex_options = "hold_position",
    position = "center"
  )




# Eigen function plots 

Case = 1

source("./Functions/eval.EF.R")
source("./Functions/eval.EF.grid.R")


M = c(20,80)
mgrid = seq(M[1], M[2], length = 100)

EFS = do.call(rbind, lapply(1:10, function(k){
  
  eval.EF.grid(k = k, m_grid = mgrid, case = Case)
  
}))


Eigplot = ggplot(EFS, aes(x = t, y = m, colour = value))+
  geom_point()+
  facet_wrap(~pc)+
  theme_light()+
  scale_colour_gradientn(colours = viridis::mako(20))+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  labs(colour = "Value")+
  theme(panel.spacing = unit(1, "lines"))


Eigplot

ggsave(paste0("Case ", Case, " EigenFunctions.jpg"), Eigplot, height = 12, width = 16, units = "cm", dpi = 300)
