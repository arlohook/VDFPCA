library(tidyverse)
library(viridis)
library(refund)
library(mgcv)
source("./Functions/dvfpca_ker.R")

data = readRDS("./Data/Drop Jump Data.rds")

GRF_norm = data$Forces

dur = data$Meta$duration

# fit function
res = dvfpca_ker(m = dur, X = GRF_norm, K = 20, naivepve = 0.95, mean_basis = list(bs = c("ps", "ps"),
                                                          k  = c(5, 30),
                                                          m  = c(2, 2)))

# set PC to plot and number of SD
pc2plot = 1
nsd = 1

# get quartiles of duration to plot at 
q = quantile(dur, c(0.1, 0.5, 0.90))

idx = sapply(q, function(i){which.min(abs(res$m_grid-i))})

eval.points = res$m_grid[idx]

# get variance explained at each plotting duration for the PC
vxp = sapply(eval.points, function(i){
  
  lams = filter(res$lambda_df, m == i) %>% mutate(vx = value/sum(value))
  
  paste0(round(lams$vx[which(lams$pc == pc2plot)], 3)*100, "%")
})


# Plot mean function
mu = res$mean_df
MFP = ggplot(mu, aes(x = t, y = m, colour = value))+
  geom_point(size = 1.5)+
  scale_colour_gradientn(colours = mako(100))+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme_light()+
  labs(title = "Mean Function", 
       y = "Contact Duration (ms)", 
       x = "Contact Time (ms)",
       colour = "Force (N)")

pc = res$eig_df %>% filter(pc == pc2plot)
PCP = ggplot(pc, aes(x = t, y = m, colour = value))+
  geom_point(size = 1.5)+
  scale_colour_gradientn(colours = inferno(100))+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme_light()+
  labs(title = paste("Principal Component ", pc2plot),
       y = "Contact Duration (ms)", 
       x = "Contact Time (ms)",
       colour = "Force (N)")

# 10th Mean +/- PC
min  = filter(mu, m == eval.points[1])
min$pos = min$value+ (filter(pc, m == eval.points[1])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[1] & pc == pc2plot)$value))
min$neg = min$value- (filter(pc, m == eval.points[1])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[1] & pc == pc2plot)$value))

MnP = ggplot(min, aes(x = t))+
  geom_line(aes(y = value), colour = "black")+
  geom_line(aes(y = pos), colour = "red")+
  geom_line(aes(y = neg), colour = "blue")+
  labs(#title = paste0("Contact Duration = ", round(eval.points[1], 0)),
       subtitle = paste0("Variance Explained = ", vxp[1]),
       x = "Contact Time (ms)",
       y = "Force (N)")+
  theme_light()+
  lims(x = c(0, max(eval.points)), y = c(0, 3200))

MnP

# 50th  Mean +/- PC
mid  = filter(mu, m == eval.points[2])
mid$pos = mid$value+ (filter(pc, m == eval.points[2])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[2] & pc == pc2plot)$value))
mid$neg = mid$value- (filter(pc, m == eval.points[2])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[2] & pc == pc2plot)$value))

MdP = ggplot(mid, aes(x = t))+
  geom_line(aes(y = value), colour = "black")+
  geom_line(aes(y = pos), colour = "red")+
  geom_line(aes(y = neg), colour = "blue")+
  labs(#title = paste0("Contact Duration = ", round(eval.points[2], 0)),
       subtitle = paste0("Variance Explained = ", vxp[2]),
       x = "Contact Time (ms)",
       y = "Force (N)")+
  theme_light()+
  lims(x = c(0, max(eval.points)), y = c(0, 3200))


MdP

# 90th  Mean +/- PC
max  = filter(mu, m == eval.points[3])
max$pos = max$value+ (filter(pc, m == eval.points[3])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[3] & pc == pc2plot)$value))
max$neg = max$value- (filter(pc, m == eval.points[3])$value*nsd*sqrt(filter(res$lambda_df, m == eval.points[3] & pc == pc2plot)$value))

MxP =ggplot(max, aes(x = t))+
  geom_line(aes(y = value), colour = "black")+
  geom_line(aes(y = pos), colour = "red")+
  geom_line(aes(y = neg), colour = "blue")+
  labs(#title = paste0("Contact Duration = ", round(eval.points[3], 0)),
       subtitle = paste0("Variance Explained = ", vxp[3]),
       x = "Contact Time (ms)",
       y = "Force (N)")+
  theme_light()+
  lims(x = c(0, max(eval.points)), y = c(0, 3200))

MxP

PCP
# combine Plots

library(ggpubr)

# Figure 1
n = ncol(GRF_norm)
data.plot = data.frame(t = c(unlist(sapply(dur, function(m){seq(0,m, length = 1000)}))),
                       trial = rep(1:n, each = 1000),
                       force = as.vector(GRF_norm))

colours = sample(turbo(n), n, F)

DPlt = ggplot(data.plot, aes(x = t, y = force, colour = factor(trial)))+
  geom_line()+
  scale_colour_manual(values = colours)+
  theme_light()+
  theme(legend.position = 'none')+
  labs(x = "Contact Time (ms)", y = "Force (N)")

Durplt = ggplot(data = NULL, aes(x = dur))+
  geom_histogram(fill = "red", alpha = 0.6)+
  theme_light()+
  labs(x = "Contact Duration (ms)", y = "Count")

Durplt

fig1 = ggarrange(DPlt, Durplt, ncol = 2)

ggsave("Drop Jump Figure 1.jpg", fig1, dpi = 300, height = 8, width = 16, units = 'cm')

# Figure 2

TOP = ggarrange(MFP, PCP, ncol = 2)
BOTTOM = ggarrange(MnP, MdP,  MxP, ncol = 3)

fig2 = ggarrange(TOP, BOTTOM, nrow = 2)


ggsave("Drop Jump Figure 2.jpg", fig2, dpi = 300, height = 12, width = 20, units = 'cm')


# Figure 3

lmdf = res$lambda_df %>% group_by(m) %>% mutate(pve = value/sum(value)*100)

vxp.plt = ggplot(lmdf, aes(x = m, y = pve, fill = factor(pc))) +
  geom_area(position = "stack", alpha = 0.9)+
  labs(
    x = "Contact Duration (ms)",
    y = "Variance Explained (%)",
    fill = "Component"
  ) +
  ylim(0, 101) +
  theme_minimal()

vxp.plt
ggsave("Drop Jump Figure 3.jpg", vxp.plt, dpi = 300, height = 8, width = 10, units = 'cm')


# Figure 4

Meta = data$Meta %>% mutate("PC1" = res$scores[,1],
                            "PC2" = res$scores[,2],
                            "ACLR" = ifelse(ACLR, "ACLR", "Control"))

fig4 = ggplot(Meta, aes(x = PC1, y = PC2, colour = fatigue))+
        geom_point()+
        theme_light()+
        theme(legend.position = "bottom")+
        facet_wrap(~ACLR)+
        labs(colour = "Fatigue")

fig4
ggsave("Drop Jump Figure 4.jpg", fig4, dpi = 300, height = 8, width = 10, units = 'cm')
