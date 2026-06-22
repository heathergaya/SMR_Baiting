### Evaluate Results ####
library(coda) 
library(nimbleSCR)
library(terra)
library(truncnorm)
library(tidyr)

#### Grab results ####
# k = simulation number
# ModGroup= how many tagged 
# Dens_bias = relative bias in density estimate: (Est - True)/True
# lam01 = lam0 estimate (also called g0)
# sig1 = sigma estimate 
# N1C1 = CI includes the true value? (T/F)
# SDD1 = the SD of the abundance estimate (name is a little confusing, it's true)
# TSig = the Rho parameter used in simulation
# TOmeg = Omega parameter from simulation
# Model = Which model was run
# Scenario = paste0(TOmeg, TSig)
# Omega = formatting of the omega values for graphing later 
# ModGroup2 = ModGroup, but just the numeric part 
# Delta_rho = 0.4 - TSig
# CV = SD of the abundance estimate/ abundance estimate

sim.all <- readRDS('Simulation_Output.rds')
sim.all$Model <- ifelse(sim.all$Model == 'SCR', 'pmSCR', 
                        ifelse(sim.all$Model == 'Standard Walk SMR', 'SMR', 
                               'bSMR'))

library(dplyr)
simCIs <- sim.all %>% 
  group_by(Delta_rho, TOmeg, Model, ModGroup2) %>% 
  summarise(
    AvgBias = mean(Dens_bias),
    NCI.1 = mean(N1CI),
    NCI.11 = sum(N1CI),
    SD1N = mean(CV),
    sig.1 = mean(sig1),
    lam.1 = mean(lam01),
    AvgSD = sd(Dens_bias),
    n = n())

library(ggplot2)

#How many runs have large bias? 
sum(abs(sim.all$Dens_bias > 0.1))/nrow(sim.all)
round(sum(abs(sim.all$Dens_bias > 0.1) & sim.all$Model == 'pmSCR')/sum(abs(sim.all$Dens_bias > 0.1)),2)
round(sum(abs(sim.all$Dens_bias > 0.1) & sim.all$Model == 'bSMR')/sum(abs(sim.all$Dens_bias > 0.1)),2)
round(sum(abs(sim.all$Dens_bias > 0.1) & sim.all$Model == 'SMR')/sum(abs(sim.all$Dens_bias > 0.1)),2)

sim.all %>% 
  group_by(Model, ModGroup2) %>% 
  summarise(mean(CV))

sim.all %>% 
  group_by(Model, ModGroup2) %>% 
  summarise(mean(CV), 
            min(CV),
            max(CV))


ggplot(simCIs, aes(x = Delta_rho, y = AvgSD, col = Model,group = interaction(Delta_rho, Model)))+
  geom_point(position = position_dodge(width = .5))+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(TOmeg), labeller = 'label_parsed',scales = 'free_y')+
  ylab('SD in relative bias')+
  xlab(expression(Delta*rho))+
  #coord_cartesian(ylim = c(-0.5, .5))+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top')+
  scale_color_manual(values = c("#4E79A7","#c4844c","#8fa38a"))   # sage green



ggplot(sim.all, aes(x = Delta_rho, y = Dens_bias, fill = Model,group = interaction(Delta_rho, Model)))+
  geom_hline(yintercept = 0)+
  geom_boxplot(width = .6, position = position_dodge(width = .5), outliers = F, lwd = .45)+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(Omega), labeller = 'label_parsed',scales = 'free_y')+
  ylab('Relative bias in density')+
  xlab(expression(Delta*rho))+
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 60, hjust = .9),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top',
        strip.background = element_rect(fill = 'grey50'))+
  scale_fill_manual(values = c("#4E79A7","#c4844c","#8fa38a"))   # sage green


sim.all$lam01 <- ifelse(sim.all$lam01 > 1, 1, sim.all$lam01)


ggplot(sim.all, aes(x = Delta_rho, y = lam01, fill = Model,group = interaction(Delta_rho, Model)))+
  geom_boxplot(width = .5, position = position_dodge(width = .5), outliers = F)+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(Omega), labeller = 'label_parsed')+
  ylab(expression(lambda[0]))+
  xlab(expression(Delta*rho))+
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 60, hjust = .9),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top')+
  scale_fill_manual(values = c("#4E79A7","#c4844c","#8fa38a"))


ggplot(sim.all, aes(x = Delta_rho, y = CV, fill = Model,group = interaction(Delta_rho, Model)))+
  geom_boxplot(width = .5, position = position_dodge(width = .5), outliers = F)+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(Omega), labeller = 'label_parsed')+
  ylab('Coefficient of variation')+
  xlab(expression(Delta*rho))+
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 60, hjust = .9),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top',
        strip.background = element_rect(fill = 'grey50'))+
  scale_fill_manual(values = c("#4E79A7","#c4844c","#8fa38a"))


ggplot(sim.all, aes(x = Delta_rho, y = sig1, fill = Model,group = interaction(Delta_rho, Model)))+
  geom_boxplot(width = .5, position = position_dodge(width = .5), outliers = F)+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(Omega), labeller = 'label_parsed')+
  ylab(expression(sigma))+
  xlab(expression(Delta*rho))+
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 60, hjust = .9),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top')+
  scale_fill_manual(values = c("#4E79A7","#c4844c","#8fa38a"))



simCIs$Omega <- paste0('Omega == ', simCIs$TOmeg)
ggplot(simCIs, aes(x = Delta_rho, y = NCI.1, col = Model,group = interaction(Delta_rho, Model)))+
  geom_point(position = position_dodge(width = .5), cex = 3)+
  geom_line(position = position_dodge(width = .5), aes(group = Model))+
  theme_linedraw()+
  facet_grid(rows = vars(ModGroup2), cols = vars(Omega), labeller = 'label_parsed',scales = 'free_y')+
  ylab('Coverage')+
  xlab(expression(Delta*rho))+
  geom_hline(yintercept = 0.95, lty = 2)+
  #coord_cartesian(ylim = c(-0.5, .5))+
  theme(axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 60, hjust = .9),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 15),
        strip.text = element_text(size = 20),
        legend.position = 'top',
        strip.background = element_rect(fill = 'grey50'))+
  scale_color_manual(values = c("#4E79A7","#c4844c","#8fa38a"))   # sage green


### Tables ####
library(dplyr)
library(flextable)
library(officer)

# Clean and relabel table
tab_dat <- simCIs %>%
  ungroup() %>%
  mutate(
    Coverage = scales::percent(NCI.1, accuracy = 1),
    Bias = round(AvgBias, 2),
    CV = round(SD1N, 2),
    Sigma = round(sig.1, 2),
    Lambda = round(lam.1, 2)
  ) %>%
  select(
    ModGroup2,
    TOmeg,
    Delta_rho,
    Model,
    Bias,
    Coverage,
    CV,
    Sigma,
    Lambda
    #n
  ) %>%
  rename(
    `Tag Group` = ModGroup2,
    `Ω` = TOmeg,
    `Δρ` = Delta_rho,
    `Model Type` = Model,
    `Avg Bias` = Bias,
    `CI Coverage` = Coverage,
    `CV` = CV,
    `σ` = Sigma,
    `λ` = Lambda
    #`Sample Size` = n
  )

tab_dat <- tab_dat[order(tab_dat$`Tag Group`, tab_dat$Ω),]

# Create flextable
ft <- flextable(tab_dat)

ft <- ft %>%
  valign(valign = "center", part = "body")
pm_rows <- which(tab_dat$`Model Type` == "pmSCR")

# Styling
ft <- ft %>%
  fontsize(size = 10, part = "all") %>%
  align(align = "center", part = "all") %>%
  colformat_double(
    j = c("Avg Bias", "CV", "σ", "λ"),
    digits = 2
  ) %>%
  set_caption("Simulation CI Summary Table")

ft <- ft %>%
  hline(
    i = pm_rows,
    border = fp_border(color = "black", width = 1.5),
    part = "body"
  )
ft

library(officer)
library(flextable)

### Table for CIS specifically ####
tab <- simCIs %>%
  ungroup() %>%
  select(ModGroup2, TOmeg, Model, Delta_rho, NCI.1) %>%
  pivot_wider(
    names_from = Delta_rho,
    values_from = NCI.1
  ) %>%
  arrange(Model, ModGroup2, TOmeg)

tab

tab$TOmeg <- as.factor(tab$TOmeg)

tab <- tab[order(tab$ModGroup2, tab$TOmeg),]
cov_cols <- names(tab)[4:ncol(tab)]

tab_fmt <- tab |>
  mutate(
    across(all_of(cov_cols), ~ sprintf("%.2f", .x))
  )
# Create flextable
ft2 <- flextable(tab)

ft2 <- flextable(tab) |>
  colformat_double(
    j = c("-0.3", "-0.2", "-0.1", "0", "0.1", "0.2", "0.3"),
    digits = 2
  )

ft2 <- ft2 %>%
  merge_v(j = c("ModGroup2", "TOmeg","Model")) %>%
  valign(valign = "center", part = "body")

ft2

### Table for SD specifically ####
tab2 <- simCIs %>%
  ungroup() %>%
  select(ModGroup2, TOmeg, Model, Delta_rho, AvgSD) %>%
  pivot_wider(
    names_from = Delta_rho,
    values_from = AvgSD
  ) %>%
  arrange(Model, ModGroup2, TOmeg)

tab2

tab2$TOmeg <- as.factor(tab2$TOmeg)

tab2 <- tab2[order(tab2$ModGroup2, tab2$TOmeg),]
cov_cols <- names(tab2)[4:ncol(tab)]

tab2_fmt <- tab2 |>
  mutate(
    across(all_of(cov_cols), ~ sprintf("%.2f", .x))
  )
# Create flextable
ft22 <- flextable(tab2)

ft22 <- flextable(tab2) |>
  colformat_double(
    j = c("-0.3", "-0.2", "-0.1", "0", "0.1", "0.2", "0.3"),
    digits = 2
  )

ft22 <- ft22 %>%
  merge_v(j = c("ModGroup2", "TOmeg","Model")) %>%
  valign(valign = "center", part = "body")

ft22