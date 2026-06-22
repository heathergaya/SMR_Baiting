library(coda)
library(MCMCvis)
library(nimble)
library(ggplot2)

#### Review Results - GA first ####
nim.out <- readRDS('./ModelOutputs/BaitMod_res_May25.rds')
#MCMCvis::MCMCtrace(nim.out, pdf  = F, params = c('B', 'omega', 'sigma'))
params.out <- MCMCvis::MCMCsummary(nim.out, params = c('omega', 'sigma', 'B'))
#4 stages, non -nester (1), nester (2), poults (3), male (4)
# 3 time frames - pre, bait, post
params.out$Param <- c(rep('omega', 16), rep('sigma', 16), rep('B', 16))
params.out$Param <- factor(params.out$Param, levels = c('omega', 'sigma', 'B'))
params.out$Stage <- c('Female Non-Nester', 'Female Nester', 'Female w/ Poults', 'Male')
params.out$Treatment <- c(rep(c(rep('Pre \n(May)', 4),
                                rep('Unaffected', 4),
                                rep('Baiting \n(June)', 4),
                                rep('Post', 4)), 3))
params.out$Treatment <- factor(params.out$Treatment, levels = c('Pre \n(May)','Unaffected', 'Baiting \n(June)', 'Post'))

## Check overlap of parameters ####
omega.mat <- MCMCvis::MCMCchains(nim.out, params = c('omega'))
mean((omega.mat[, 9] - omega.mat[,1]) > 0)
mean((omega.mat[, 10] - omega.mat[,2]) > 0)
mean((omega.mat[, 11] - omega.mat[,3]) > 0)
mean((omega.mat[, 12] - omega.mat[,4]) > 0)

rho.mat <- MCMCvis::MCMCchains(nim.out, params = c('sigma'))
mean((rho.mat[, 9] - rho.mat[,1]) > 0)
mean((rho.mat[, 10] - rho.mat[,2]) > 0)
mean((rho.mat[, 11] - rho.mat[,3]) > 0)
mean((rho.mat[, 12] - rho.mat[,4]) > 0)

beta.mat <- MCMCvis::MCMCchains(nim.out, params = c('B'))
mean((beta.mat[, 9] - beta.mat[,1]) < 0)
mean((beta.mat[, 10] - beta.mat[,2]) > 0)
mean((beta.mat[, 11] - beta.mat[,3]) > 0)
mean((beta.mat[, 12] - beta.mat[,4]) < 0)

##### Review SRS Results ####
nim.out.SRS <- readRDS('./ModelOutputs/BaitMod_res_SRS.rds')
#MCMCvis::MCMCtrace(nim.out.SRS, pdf  = F, params = c('B', 'sigma'))
params.out.SRS <- MCMCvis::MCMCsummary(nim.out.SRS)
#4 stages, non -nester (1), nester (2), poults (3), male (4)
params.out.SRS$Param <- c(rep('B', 12),rep('sigma', 12))
params.out.SRS$Param <- factor(params.out.SRS$Param, levels = c('omega', 'sigma', 'B'))
params.out.SRS$Stage <- c('Female Non-Nester', 'Female Nester', 'Female w/ Poults', 'Male')
params.out.SRS$Treatment <- c(rep('Pre \n(May)', 4),rep('Baiting \n(June)', 4), rep('Post', 4))
params.out.SRS$Treatment <- factor(params.out.SRS$Treatment, levels = c('Pre \n(May)', 'Baiting \n(June)', 'Post'))

params.out.SRS$Site <- 'Control'
params.out$Site <- 'Treatment'
Compare_Baiting <- rbind(params.out.SRS[params.out.SRS$Treatment %in% c('Pre \n(May)', 'Baiting \n(June)'),],
                         params.out[params.out$Treatment %in% c('Pre \n(May)', 'Baiting \n(June)'),])


aa <- ggplot(Compare_Baiting[Compare_Baiting$Param == 'sigma',], aes(x = Treatment, y = `50%`, group = Site, col = Site))+
  geom_errorbar(aes(ymin= `2.5%`, ymax = `97.5%`), width = .1,lwd = 1, 
                position = position_dodge(width = .1))+
  geom_line(position = position_dodge(width = .1))+
  geom_point(position = position_dodge(width = .1), cex = 2, col = 'black')+
  geom_point(position = position_dodge(width = .1), cex = 1.5)+
  facet_wrap(~Stage, nrow = 1)+
  theme_linedraw()+
  xlab('')+
  ylab(expression(rho))+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 22),
        strip.text = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 18),
        legend.position = 'none',
        plot.margin = margin(t = 10, r = 10, b = 10, l = 25),
        strip.background = element_rect(fill = 'grey50'))+
  scale_color_manual(values = c('#D55E00', '#0072B2'))

aa

library(scales)
bb <- ggplot(Compare_Baiting[Compare_Baiting$Param == 'B',], aes(x = Treatment, y = `50%`, group = Site, col = Site))+
  geom_errorbar(aes(ymin= `2.5%`, ymax = `97.5%`), width = .1,lwd = 1, 
                position = position_dodge(width = .1))+
  geom_line(position = position_dodge(width = .1))+
  #geom_point( position = position_dodge(width = .1))+
  geom_point(position = position_dodge(width = .1), cex = 2, col = 'black')+
  geom_point(position = position_dodge(width = .1), cex = 1.5)+
  facet_wrap(~Stage, nrow = 1)+
  theme_linedraw()+
  ylab('B')+
  xlab('')+
  theme(axis.text = element_text(size = 20),
        axis.title = element_text(size = 22),
        strip.text = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 18),
        legend.position = 'bottom',
        plot.margin = margin(t = 10, r = 10, b = 10, l = 25),
        strip.background = element_rect(fill = 'grey50'))+
  scale_color_manual(values = c('#D55E00', '#0072B2'))
bb

cc <- ggplot(params.out[params.out$Param == 'omega' & params.out$Treatment != 'Post' & params.out$Treatment != 'Unaffected',], aes(x = Treatment, y = `50%`))+
  geom_errorbar(aes(ymin= `2.5%`, ymax = `97.5%`), width = .1,
                position = position_dodge(width = .4), lwd = 1, col ='#0072B2')+
  geom_point(position = position_dodge(width = .4), cex = 2, col = 'black')+
  geom_point(position = position_dodge(width = .4), cex = 1.5,col ='#0072B2')+
  facet_wrap(~Stage, nrow = 1)+
  theme_linedraw()+
  ylab(expression(Omega))+
  xlab('')+
  geom_hline(yintercept = 0, lty = 2)+
  theme(axis.text.x = element_blank(),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 22),
        strip.text = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 18),
        plot.margin = margin(t = 10, r = 10, b = 10, l = 25),
        strip.background = element_rect(fill = 'grey50'))

cc

library(patchwork)

(cc / aa / bb) 

(cc / aa / bb) +
  plot_layout(
    guides = "collect",
    heights = c(1, 1, 1)
  ) &
  theme(
    legend.position = "top",
    plot.margin = margin(0, 5, 0, 5),
    panel.spacing = unit(0.3, "lines")
  )

zero_line <- data.frame(Param = "omega")
Compare_Baiting$Param <- factor(Compare_Baiting$Param, levels = (c("omega", "sigma", "B")))
Compare_Baiting$Stage <- factor(Compare_Baiting$Stage, levels = (c("Female Non-Nester","Female Nester","Female w/ Poults", "Male")))
zero_line$Param <- factor(zero_line$Param, levels = c("omega", "sigma", "B"))

ggplot(Compare_Baiting, aes(x = Treatment, y = `50%`, group = Site, col = Site))+
  geom_errorbar(aes(ymin= `2.5%`, ymax = `97.5%`), width = .1,lwd = 1, 
                position = position_dodge(width = .1))+
  geom_line(position = position_dodge(width = .1))+
  geom_point(position = position_dodge(width = .1), cex = 2, col = 'black')+
  geom_point(position = position_dodge(width = .1), cex = 1.5)+
  geom_hline(data = zero_line,aes(yintercept = 0),linetype = 2) +
  #facet_grid(rows = vars(Param), cols = vars(Stage), scales = 'free')+
  facet_grid(
    rows = vars(Param),
    cols = vars(Stage),
    scales = "free",
    labeller = labeller(
      Param = as_labeller(c(
        omega = "Omega",
        sigma = "rho",
        B = "B"
      ), label_parsed),
      Stage = as_labeller(c(
        "Female Non-Nester" = "paste(Female, phantom())~(no~nest)",
        "Female Nester"     = "paste(Female, phantom())~(nesting)",
        "Female w/ Poults"  = "paste(Female, phantom())~(poults)",
        "Male"              = "Male"
      ), label_parsed)
    )
  )+
  theme_linedraw()+
  ylab('')+
  xlab('')+
  theme(axis.text = element_text(size = 20),
        axis.title = element_text(size = 22),
        strip.text = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 18),
        legend.position = 'bottom',
        plot.margin = margin(t = 10, r = 10, b = 10, l = 25),
        strip.background = element_rect(fill = 'grey50'))+
  scale_color_manual(values = c('#D55E00', '#0072B2'))
