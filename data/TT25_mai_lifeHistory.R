# Clean and analyze Maianthemum growth as of 11/16/26

# Libraries
library(tidyverse)
library(lme4)
library(car)
library(emmeans)
library(multcomp)
library(performance)
library(ggpubr)

# Stem allometric equation for total leaf area
calc_leafarea_mai <- function(x) exp(log(x)*1.6) # where x = stem length

# Load life history dataset
lifeHist_df <- read.csv("TT25_mai_lifeHIstory.csv", na.strings = "") %>%
  mutate(warm_date = mdy(warm_date),
         emerge_date = mdy(emerge_date),
         unwhorl_date = mdy(unwhorl_date)) %>%
  mutate(emerge_days_since_warm = as.numeric(emerge_date - warm_date),
         unwhorl_days_since_warm = as.numeric(unwhorl_date - warm_date),
         unwhorl_days_since_emerge = as.numeric(unwhorl_date - emerge_date),
         total_leaf_area = calc_leafarea_mai(stem_length_cm),
         color = gsub("_", "", color))
head(lifeHist_df)

# Load LI-600 measurements
li600_df <- read.csv("../li600/TT25_psf/2026-11-11/TT25_psf_eap_2026_11_16_13_07_13_1.csv")
colnames(li600_df) <- li600_df[1, ]
li600_df <- li600_df[-c(1, 2), ]

li600_clean <- li600_df %>%
  dplyr::select(Obs:Date, id, gsw:leaf_width, Fo:Qamb) %>%
  separate(id, into = c("id", "spp_trt"), sep = "_(?=[^_]*_[^_]*$)", 
           remove = TRUE, extra = "merge", fill = "left") %>%
  mutate(id = gsub("_", "-", id),
         color = gsub("mai_", "", spp_trt)) %>%
  dplyr::select(Obs:Date, Tag_number = id, color, gsw:Qamb)

head(li600_clean)

# Merge life history traits with LI-600 traits
full_df <- lifeHist_df %>% full_join(li600_clean, by = c("Tag_number", "color")) %>%
  mutate(across(gsw:Qamb, as.numeric))
head(full_df)


###############################################
# Visualize size distribution
###############################################
mai_stemlength_plot <- ggplot(data = lifeHist_df, 
                        aes(x = stem_length_cm)) +
  geom_histogram(alpha = 0.3, bins = 5) +
  scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10)) +
  labs(x = "Stem length (cm)",
       y = "Count") +
  theme_classic(base_size = 22)

mai_tla_plot <- ggplot(data = lifeHist_df, 
                              aes(x = total_leaf_area)) +
  geom_histogram(alpha = 0.3, bins = 5) +
  scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 10)) +
  labs(x = expression("Total leaf area (cm"^"2"*")"),
       y = "Count") +
  theme_classic(base_size = 22)

png("../drafts/figs/TT25_mai_size.png", height = 8, width = 6,
    units = "in", res = 600)
ggarrange(mai_stemlength_plot, mai_tla_plot,
          nrow = 2, ncol = 1, align = "hv")
dev.off()

###############################################
# Visualize stomatal conductance
###############################################
mai_gsw_plot <- ggplot(data = subset(full_df, gsw > 0), 
                              aes(x = gsw)) +
  geom_histogram(alpha = 0.3, bins = 7) +
  scale_x_continuous(limits = c(0, 0.15), breaks = seq(0, 0.15, 0.05)) +
  scale_y_continuous(limits = c(0, 20), breaks = seq(0, 20, 5)) +
  labs(x = expression("Stomatal conductance (mol m"^"-2"*"s"^"-1"*")"),
       y = "Count") +
  theme_classic(base_size = 22)
mai_gsw_plot

###############################################
# Visualize phipsii
###############################################
mai_phips2_plot <- ggplot(data = subset(full_df, PhiPS2 > 0.4), 
                       aes(x = PhiPS2)) +
  geom_histogram(alpha = 0.3, bins = 7) +
  scale_x_continuous(limits = c(0.4, 0.8), breaks = seq(0.4, 0.8, 0.1)) +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5)) +
  labs(x = expression(Phi["PSII"]),
       y = "Count") +
  theme_classic(base_size = 22)
mai_phips2_plot

png("../drafts/figs/TT25_mai_checkpoint.png", width = 12, height = 8,
    units = "in", res = 600)
ggarrange(mai_stemlength_plot, mai_tla_plot, mai_gsw_plot, mai_phips2_plot,
          ncol = 2, nrow = 2, align = "hv")
dev.off()

###############################################
# Stem length
###############################################
# Model
stem_length_model <- lmer(stem_length_cm ~ PlantGMTrt * ExpSoilSource * ExpFungSource + 
                      (1 | Plot), data = lifeHist_df)

# Check normality assumptions
plot(stem_length_model)
qqnorm(residuals(stem_length_model))
qqline(residuals(stem_length_model))
hist(residuals(stem_length_model))
shapiro.test(residuals(stem_length_model))
outlierTest(stem_length_model)

# Model output
summary(stem_length_model)
Anova(stem_length_model)
performance(stem_length_model)

# Post-hoc comparisons
cld(emmeans(stem_length_model, pairwise~PlantGMTrt * ExpSoilSource))

###############################################
# Total leaf area
###############################################
# Model
tla_model <- lmer(total_leaf_area ~ PlantGMTrt * ExpSoilSource * ExpFungSource + 
                      (1 | Plot), data = lifeHist_df)

# Check normality assumptions
plot(tla_model)
qqnorm(residuals(tla_model))
qqline(residuals(tla_model))
hist(residuals(tla_model))
shapiro.test(residuals(tla_model))
outlierTest(tla_model)

# Model output
summary(tla_model)
Anova(tla_model)
performance(tla_model)

# Post-hoc comparisons
cld(emmeans(tla_model, pairwise~PlantGMTrt * ExpSoilSource))

###############################################
# Days in growth chamber to emergence
###############################################
# Model
emergence_model <- lmer(emerge_days_since_warm ~ PlantGMTrt * ExpSoilSource * ExpFungSource + 
                    (1 | Plot), data = lifeHist_df)

# Check normality assumptions
plot(emergence_model)
qqnorm(residuals(emergence_model))
qqline(residuals(emergence_model))
hist(residuals(emergence_model))
shapiro.test(residuals(emergence_model))
outlierTest(emergence_model)

# Model output
summary(emergence_model)
Anova(emergence_model)
performance(emergence_model)

# Post-hoc comparisons
cld(emmeans(emergence_model, pairwise~PlantGMTrt * ExpSoilSource))

