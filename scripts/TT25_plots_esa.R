##############################################################################
# Prep
##############################################################################
# Libraries
library(tidyverse)
library(lme4)
library(car)
library(emmeans)
library(multcomp)
library(MuMIn)
library(ggpubr)

# Read compiled dataset
df <- read.csv("../data/TT25_tri_compiled.csv")

# Remove sterile plant treatment from analyses
df_noSterile <- df %>%
  filter(ExpFungSource != "Wsterile" & ExpFungSource != "NWsterile") %>%
  mutate(FullExpTrt = gsub("-", "_", FullExpTrt),
         wet_root_shoot = ifelse(wet_root_shoot == "Inf", NA,
                                 ifelse(wet_root_shoot > 20, NA, wet_root_shoot)),
         plot_trt_comb = str_c(PlantGMTrt, "_", ExpFungSource))

gm.colors <- c("#F1B700", "#00B2BE")
gm.colors_rev <- c("#00B2BE", "#F1B700")

# Bialic-Murphy et al. (2020) data
df_bm_testfig <- data.frame(gm_trt = c("weeded", "present"),
                            gm_growth = c(1.17, 1.135)) %>%
  mutate(gm_trt = factor(gm_trt, levels = c("weeded", "present")))

##############################################################################
# Bialic-Murphy et al. (2020)
##############################################################################
png("../drafts/figs/evan_esa/BM_popgrowth_fig.png", width = 5, height = 5, units = "in", res = 600)
ggplot(data = df_bm_testfig, aes(x = gm_trt, y = gm_growth, fill = gm_trt)) +
  geom_bar(stat = "identity", width = 0.5) +
  coord_cartesian(ylim = c(1, 1.2)) +
  scale_fill_manual(values = gm.colors_rev) +
  labs(x = "Garlic mustard",
       y = "Native species\npopulation growth rate (λ)") +
  guides(fill = "none") +
  theme_classic(base_size = 24) +
  theme(axis.title = element_text(face = "bold"),
        axis.text.x = element_text(color = "black"),
        legend.title = element_text(face = "bold"),
        legend.position = "bottom")
dev.off()


##############################################################################
# AM fungal hyphae
##############################################################################
# Model
amf_hyphae_tri <- lmer(AMF_asep_plant ~ PlantGMTrt * ExpSoilSource * ExpFungSource + 
                         wet_rhizome_mass_g + (1 | plot_field), 
                       data = df_noSterile)
Anova(amf_hyphae_tri)

# Put together compact letters
amf_hyphae_tri_cld <- data.frame(cld(
  emmeans(amf_hyphae_tri, pairwise~ExpFungSource), Letters = LETTERS)) %>%
  mutate(.group = trimws(.group, "both"))
  
# Plot
png("../drafts/figs/evan_esa/TT25_amf_categorical.png", width = 5, height = 6, 
    units = "in", res = 600)
ggplot(data = amf_hyphae_tri_cld, 
       aes(x = factor(ExpFungSource, levels = c("W", "NW")), 
           y = emmean, 
           fill = factor(ExpFungSource, levels = c("W", "NW")))) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.3, linewidth = 1.5) +
  geom_point(shape = 21, size = 7) +
  scale_x_discrete(labels = c("GM absent", "GM present")) +
  scale_y_continuous(limits = c(1, 2), breaks = c(1, 1.33, 1.67, 2)) +
  scale_fill_manual(values = gm.colors, labels = c("+GM", "-GM")) +
  labs(x = "AM fungal source",
       y = expression(bold("AM hyphal length (m g"["dry soil"]^"-1"*")"))) +
  guides(fill = "none") +
  theme_classic(base_size = 24) +
  theme(axis.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "bottom")
dev.off()

##############################################################################
# Leaf d15N - AM fungal length
##############################################################################
# Model
leaf15n_tri_amf <- lmer(leaf_d15n ~ ExpFungSource * AMF_asep_plant + (1 | plot_field), 
                        data = df_noSterile)
Anova(leaf15n_tri_amf)
test(emtrends(leaf15n_tri_amf, ~ExpFungSource, "AMF_asep_plant"))

leaf15n_tri_amf_regline <- data.frame(
  emmeans(leaf15n_tri_amf, ~ExpFungSource, "AMF_asep_plant",
          at = list(AMF_asep_plant = seq(0.25, 3.75, 0.01)))) %>%
  mutate(linetype = ifelse(ExpFungSource == "NW", "solid", "dashed"))

png("../drafts/figs/evan_esa/TT25_d15n_AMhyphae_plot.png", width = 7, height = 6,
    units = "in", res = 600)
ggplot(data = df_noSterile, 
       aes(x = AMF_asep_plant, y = leaf_d15n, fill = ExpFungSource)) +
  geom_point(shape = 21) +
  geom_ribbon(data = leaf15n_tri_amf_regline, 
              aes(y = emmean, ymin = lower.CL, ymax = upper.CL), alpha = 0.3) +
  geom_smooth(data = leaf15n_tri_amf_regline, 
              aes(y = emmean, color = ExpFungSource)) +
  scale_fill_manual(values = c("#F1B700", "#00B2BE"),
                    labels = c("GM present", "GM absent")) +
  scale_color_manual(values = c("#F1B700", "#00B2BE"),
                     labels = c("GM present", "GM absent")) + 
  scale_linetype_manual(values = c("dashed", "solid")) +
  scale_x_continuous(limits = c(0, 4), breaks = seq(0, 4, 1)) +
  scale_y_continuous(limits = c(-1, 4), breaks = seq(-1, 4, 1)) +
  labs(x = expression(bold("AM hyphal length (m g"^"-1"*" dry soil)")),
       y = expression(bold("Leaf "*delta^"15"*"N (‰)")),
       fill = "AM fungal source", color = "AM fungal source")  +
  guides(linetype = "none") +
  theme_classic(base_size = 20) +
  theme(axis.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "bottom")
dev.off()

##############################################################################
# Vcmax25 - AM fungal length
##############################################################################
# Model
vcmax25_tri_amf <- lmer(log(vcmax25) ~ ExpFungSource * AMF_asep_plant + (1 | machine) + (1 | plot_field), 
                        data = df_noSterile)
Anova(vcmax25_tri_amf)
test(emtrends(vcmax25_tri_amf, ~ExpFungSource, "AMF_asep_plant"))

vcmax25_tri_amf_regline <- data.frame(
  emmeans(vcmax25_tri_amf, ~ExpFungSource, "AMF_asep_plant",
          at = list(AMF_asep_plant = seq(0.25, 3.75, 0.01)))) %>%
  mutate(linetype = ifelse(ExpFungSource == "NW", "solid", "dashed"))

# Plot
png("../drafts/figs/evan_esa/TT25_vcmax_AMhyphae_plot.png", width = 7, height = 6,
    units = "in", res = 600)
ggplot(data = df_noSterile, 
       aes(x = AMF_asep_plant, y = log(vcmax25), fill = ExpFungSource)) +
  geom_point(shape = 21) +
  geom_ribbon(data = vcmax25_tri_amf_regline, 
              aes(y = emmean, ymin = lower.CL, ymax = upper.CL), alpha = 0.3) +
  geom_smooth(data = vcmax25_tri_amf_regline, 
              aes(y = emmean, linetype = linetype, color = ExpFungSource)) +
  scale_fill_manual(values = c("#F1B700", "#00B2BE"),
                    labels = c("GM present", "GM absent")) +
  scale_color_manual(values = c("#F1B700", "#00B2BE"),
                     labels = c("GM present", "GM absent")) + 
  scale_linetype_manual(values = c("dashed", "solid")) +
  scale_x_continuous(limits = c(0, 4), breaks = seq(0, 4, 1)) +
  scale_y_continuous(limits = c(-1, 4.5), breaks = seq(-1, 4, 1)) +
  labs(x = expression(bold("AM hyphal length (m g"^"-1"*" dry soil)")),
       y = expression(bold("ln ")*bolditalic("V")[bold("cmax25")]* bold(" ("*mu*"mol m"^"-2"*" s"^"-1"*")")),
       fill = "AM fungal source", color = "AM fungal source")  +
  guides(linetype = "none") +
  theme_classic(base_size = 24) +
  theme(axis.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "bottom")
dev.off()


png("../drafts/figs/evan_esa/TT25_d15n_vcmax_hyphae_plots.png",
    height = 12, width = 7, units = "in", res = 600)
ggarrange(leaf15n_tri_amf_plot, vcmax25_tri_amf_plot, nrow = 2,
          common.legend = TRUE, legend = "bottom")
dev.off()

###############
# Canopy photosynthesis
###############
df_noSterile$canopy_A_mmols[c(78)] <- NA

canopy_tri_amf <- lmer(log(canopy_A_mmols + 1) ~ ExpFungSource * AMF_asep_plant + (1 | machine) +
                         (1 | plot_field), data = df_noSterile)

Anova(canopy_tri_amf)
test(emtrends(canopy_tri_amf, ~ExpFungSource, "AMF_asep_plant"))

canopy_tri_amf_regline <- data.frame(
  emmeans(canopy_tri_amf, ~ExpFungSource, "AMF_asep_plant",
          at = list(AMF_asep_plant = seq(0.25, 3.75, 0.01)))) %>%
  mutate(linetype = ifelse(ExpFungSource == "NW", "solid", "dashed"))

# Plot
png("../drafts/figs/evan_esa/TT25_canopy_AMhyphae_plot.png", width = 7, height = 6,
    units = "in", res = 600)
ggplot(data = df_noSterile, 
       aes(x = AMF_asep_plant, y = log(canopy_A_mmols + 1), 
           fill = ExpFungSource)) +
  geom_point(shape = 21) +
  geom_ribbon(data = canopy_tri_amf_regline, 
              aes(y = emmean, ymin = lower.CL, ymax = upper.CL), alpha = 0.3) +
  geom_smooth(data = canopy_tri_amf_regline, 
              aes(y = emmean, linetype = linetype, color = ExpFungSource)) +
  scale_fill_manual(values = c("#F1B700", "#00B2BE"), 
                    labels = c("GM present", "GM absent")) +
  scale_color_manual(values = c("#F1B700", "#00B2BE"), 
                     labels = c("GM present", "GM absent")) +  
  scale_linetype_manual(values = c("dashed", "solid")) +
  scale_x_continuous(limits = c(0, 4), breaks = seq(0, 4, 1)) +
  scale_y_continuous(limits = c(-3, 3), breaks = seq(-3, 3, 1.5)) +
  labs(x = expression(bold("AM hyphal length (m g"^"-1"*" dry soil)")),
       y = expression(bold("ln ")*bolditalic("A")[bold("net_canopy")]* bold(" ("*mu*"mmol s"^"-1"*")")),
       fill = "AM fungal source", color = "AM fungal source")  +
  guides(linetype = "none") +
  theme_classic(base_size = 24) +
  theme(axis.title = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "bottom")
dev.off()
