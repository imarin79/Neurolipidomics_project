library(tidyverse)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggh4x)

setwd("~/Desktop/D20_TFA_P21/Final step")
getwd()

batch1 <- read.csv(
  "IsoCorrectoR_result_CorrectedFractions_Batch1.csv",
  check.names = FALSE
)

batch2 <- read.csv(
  "IsoCorrectoR_result_CorrectedFractions_Batch2.csv",
  check.names = FALSE
)

names(batch1)[1] <- "Measurement"
names(batch2)[1] <- "Measurement"

dim(batch1)
dim(batch2)

combined_isocor <- bind_rows(
  batch1 %>%
    pivot_longer(
      cols = -Measurement,
      names_to = "Sample",
      values_to = "value",
      values_transform = list(value = as.numeric)
    ),
  
  batch2 %>%
    pivot_longer(
      cols = -Measurement,
      names_to = "Sample",
      values_to = "value",
      values_transform = list(value = as.numeric)
    )
) %>%
  mutate(
    Compound = str_replace(Measurement, "_[0-9]+$", ""),
    Ion = str_extract(Measurement, "[0-9]+$"),
    Compound = gsub("\\.", ":", Compound)
  )

dim(combined_isocor)


combined_isocor <- combined_isocor %>%
  mutate(
    Mouse_ID = str_extract(Sample, "(?<=_)10[0-9]{3}(?=_)"),
    
    Tissue = case_when(
      str_detect(Sample, "_BS_") ~ "BS",
      str_detect(Sample, "_CB_") ~ "CB",
      str_detect(Sample, "_CTX_") ~ "CTX",
      str_detect(Sample, "_HP_") ~ "HP",
      str_detect(Sample, "_OB_") ~ "OB",
      str_detect(Sample, "_WM_") ~ "WM",
      TRUE ~ "QC"
    ),
    
    Sex = case_when(
      Mouse_ID %in% c("10479", "10480", "10481") ~ "Female",
      Mouse_ID %in% c("10451", "10452", "10478", "10482") ~ "Male",
      TRUE ~ "QC"
    )
  )

plasma_D2O <- tibble(
  Mouse_ID = c(
    "10451", "10452", "10478", "10482",
    "10479", "10480", "10481"
  ),
  Plasma_D2O_percent = c(
    1.6985, 1.8807, 2.3551, 1.9906,
    1.9421, 1.8930, 1.7511
  )
)


d <- combined_isocor %>%
  filter(
    Ion == "1",
    Sex %in% c("Female", "Male"),
    Tissue != "QC"
  ) %>%
  left_join(plasma_D2O, by = "Mouse_ID") %>%
  mutate(
    M1_percent = value * 100,
    D2O_normalized_M1_ratio =
      M1_percent / Plasma_D2O_percent
  )

# Check data
dim(d)

# Check for missing plasma enrichment
sum(is.na(d$Plasma_D2O_percent))

# Display the first few rows
head(d)

write.csv(
  d,
  "D2O_Normalized_M1_Combined.csv",
  row.names = FALSE
)


# Total measurements
dim(d)

# Number of mice
n_distinct(d$Mouse_ID)

# Number of fatty acids
n_distinct(d$Compound)

# Check measurements for each tissue and sex
d %>%
  count(Tissue, Sex)

# Check missing normalized values
sum(is.na(d$D2O_normalized_M1_ratio))

# Check range of normalized labeling
summary(d$D2O_normalized_M1_ratio)


#### Identify highest normalized M+1 ratios ####

d %>%
  arrange(desc(D2O_normalized_M1_ratio)) %>%
  dplyr::select(
    Mouse_ID,
    Sex,
    Tissue,
    Compound,
    M1_percent,
    Plasma_D2O_percent,
    D2O_normalized_M1_ratio
  ) %>%
  head(15)

#### Examine C16:0 ####

C16_data <- d %>%
  filter(Compound == "C16:0") %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = c("BS", "CB", "CTX", "HP", "OB", "WM")
    )
  )

# Display individual mouse measurements
C16_data %>%
  arrange(Sex, Mouse_ID, Tissue) %>%
  dplyr::select(
    Mouse_ID,
    Sex,
    Tissue,
    M1_percent,
    Plasma_D2O_percent,
    D2O_normalized_M1_ratio
  ) %>%
  print(n = Inf)
library(ggplot2)

p_C16 <- ggplot(
  C16_data,
  aes(
    x = Tissue,
    y = D2O_normalized_M1_ratio,
    group = Mouse_ID,
    color = Sex
  )
) +
  geom_line(
    alpha = 0.45,
    linewidth = 0.6
  ) +
  geom_point(
    size = 2
  ) +
  scale_color_manual(
    values = c(
      "Female" = "#E67A86",
      "Male" = "#3297E0"
    )
  ) +
  labs(
    x = "Brain region",
    y = "Plasma D2O-normalized M+1 ratio",
    color = "Sex"
  ) +
  theme_classic(base_size = 12)

print(p_C16)

#### Check mouse 10482 brainstem across all fatty acids ####

d %>%
  filter(Tissue == "BS") %>%
  group_by(Compound) %>%
  mutate(
    Median_other_mice = median(
      D2O_normalized_M1_ratio[Mouse_ID != "10482"],
      na.rm = TRUE
    )
  ) %>%
  filter(Mouse_ID == "10482") %>%
  mutate(
    Ratio_to_others =
      D2O_normalized_M1_ratio / Median_other_mice
  ) %>%
  ungroup() %>%
  dplyr::select(
    Compound,
    M1_percent,
    D2O_normalized_M1_ratio,
    Median_other_mice,
    Ratio_to_others
  ) %>%
  arrange(Ratio_to_others) %>%
  print(n = Inf)

#### Exclude confirmed sample preparation failure ####

d_clean <- d %>%
  filter(!(Mouse_ID == "10482" & Tissue == "BS"))

# Check dimensions
dim(d_clean)

# Check remaining measurements
d_clean %>%
  count(Tissue, Sex)


##Fit a linear mixed-effects model 
library(lme4)
library(lmerTest)
library(emmeans)
library(dplyr)

# Select C16:0 from the cleaned dataset
C16_clean <- d_clean %>%
  filter(Compound == "C16:0") %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = c("BS", "CB", "CTX", "HP", "OB", "WM")
    ),
    Sex = factor(Sex),
    Mouse_ID = factor(Mouse_ID)
  )

# Fit the mixed-effects model
model_C16 <- lmer(
  D2O_normalized_M1_ratio ~ Tissue + Sex + (1 | Mouse_ID),
  data = C16_clean,
  REML = TRUE
)

# Check model results
summary(model_C16)

# Test overall tissue and sex effects
anova(model_C16)

#### Tukey-adjusted pairwise comparisons ####

library(emmeans)

# Estimate the adjusted mean labeling for each brain region
em_C16 <- emmeans(model_C16, ~ Tissue)

# Display estimated marginal means
summary(em_C16)

# Compare all 15 pairs of brain regions
tukey_C16 <- pairs(em_C16, adjust = "tukey")

summary(tukey_C16)

#### Examine C16:0 model residuals ####

# Residuals versus fitted values
plot(model_C16)

# Q-Q plot for approximate residual normality
qqnorm(resid(model_C16))
qqline(resid(model_C16), col = "red")

# Identify observations with large residuals
C16_diagnostics <- C16_clean %>%
  mutate(
    fitted_value = fitted(model_C16),
    residual = resid(model_C16),
    scaled_residual = residual / sigma(model_C16)
  ) %>%
  arrange(scaled_residual)

C16_diagnostics %>%
  dplyr::select(
    Mouse_ID,
    Sex,
    Tissue,
    D2O_normalized_M1_ratio,
    fitted_value,
    scaled_residual
  ) %>%
  print(n = Inf)

#### Investigate mouse 10482 olfactory bulb ####

d_clean %>%
  filter(Tissue == "OB") %>%
  group_by(Compound) %>%
  mutate(
    Median_other_mice = median(
      M1_percent[Mouse_ID != "10482"],
      na.rm = TRUE
    )
  ) %>%
  filter(Mouse_ID == "10482") %>%
  mutate(
    Ratio_to_others = if_else(
      Median_other_mice > 0,
      M1_percent / Median_other_mice,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  dplyr::select(
    Compound,
    M1_percent,
    Median_other_mice,
    Ratio_to_others
  ) %>%
  arrange(Ratio_to_others) %>%
  print(n = Inf)

#### Sensitivity analysis for C16:0 ####

# Model excluding only mouse 10482 OB for C16:0
C16_sensitivity <- C16_clean %>%
  filter(!(Mouse_ID == "10482" & Tissue == "OB"))

model_C16_sensitivity <- lmer(
  D2O_normalized_M1_ratio ~ Tissue + Sex + (1 | Mouse_ID),
  data = C16_sensitivity,
  REML = TRUE
)

# Compare overall tests
anova(model_C16)

anova(model_C16_sensitivity)

# Compare Tukey-adjusted differences
summary(pairs(
  emmeans(model_C16_sensitivity, ~ Tissue,
          lmer.df = "satterthwaite"),
  adjust = "tukey"
))
#### Diagnostic plots for the sensitivity model ####

# Residuals vs fitted values
plot(model_C16_sensitivity)

# Q-Q plot
qqnorm(resid(model_C16_sensitivity))
qqline(resid(model_C16_sensitivity), col = "red")

# Check for singular fitting
isSingular(model_C16_sensitivity)

# Residual summary
summary(resid(model_C16_sensitivity))

library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)

# Prepare data
all_FA_data <- d_clean %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = c("BS", "CB", "CTX", "HP", "OB", "WM")
    ),
    Sex = factor(Sex),
    Mouse_ID = factor(Mouse_ID)
  )

# Fit one mixed-effects model per fatty acid
FA_models <- split(all_FA_data, all_FA_data$Compound) |>
  lapply(function(dat) {
    lmer(
      D2O_normalized_M1_ratio ~
        Tissue + Sex + (1 | Mouse_ID),
      data = dat,
      REML = TRUE
    )
  })

# Extract overall tissue and sex p-values
FA_results <- bind_rows(
  lapply(names(FA_models), function(fa) {
    
    a <- as.data.frame(anova(FA_models[[fa]]))
    
    tibble(
      Compound = fa,
      Tissue_p = a["Tissue", "Pr(>F)"],
      Sex_p = a["Sex", "Pr(>F)"],
      Singular = isSingular(FA_models[[fa]])
    )
  })
) %>%
  mutate(
    Tissue_FDR = p.adjust(Tissue_p, method = "BH"),
    Sex_FDR = p.adjust(Sex_p, method = "BH")
  ) %>%
  arrange(Tissue_FDR)

# Display results
print(FA_results, n = Inf)

#### Model diagnostics for all fatty acids ####

FA_diagnostics <- dplyr::bind_rows(
  lapply(names(FA_models), function(fa) {
    
    fit <- FA_models[[fa]]
    
    vc <- as.data.frame(VarCorr(fit))
    
    tibble(
      Compound = fa,
      Singular = isSingular(fit),
      Mouse_variance = vc$vcov[vc$grp == "Mouse_ID"][1],
      Residual_variance = sigma(fit)^2,
      Max_abs_scaled_residual =
        max(abs(resid(fit) / sigma(fit))),
      N = nobs(fit)
    )
  })
) %>%
  arrange(desc(Max_abs_scaled_residual))

print(FA_diagnostics, n = Inf)

#### Identify largest residual for each fatty acid ####

FA_outliers <- dplyr::bind_rows(
  lapply(names(FA_models), function(fa) {
    
    fit <- FA_models[[fa]]
    
    dat <- all_FA_data %>%
      filter(Compound == fa)
    
    dat %>%
      mutate(
        Scaled_residual = resid(fit) / sigma(fit),
        Abs_scaled_residual = abs(Scaled_residual)
      ) %>%
      arrange(desc(Abs_scaled_residual)) %>%
      slice(1) %>%
      dplyr::select(
        Compound,
        Mouse_ID,
        Sex,
        Tissue,
        M1_percent,
        D2O_normalized_M1_ratio,
        Scaled_residual
      )
  })
) %>%
  arrange(desc(abs(Scaled_residual)))

print(FA_outliers, n = Inf)

#### Exclude C24:0 due to inadequate analytical sensitivity ####

d_final <- d_clean %>%
  filter(Compound != "C24:0")

# Check remaining data
dim(d_final)

# Check remaining fatty acids
sort(unique(d_final$Compound))

# Save QC-filtered dataset
write.csv(
  d_final,
  "D2O_Normalized_M1_QC_Filtered.csv",
  row.names = FALSE
)
#### Create QC-filtered dataset ####

d_final <- d_clean %>%
  filter(!Compound %in% c("C22:0", "C24:0"))

# Verify
dim(d_final)

sort(unique(d_final$Compound))

# Save
write.csv(
  d_final,
  "D2O_Normalized_M1_QC_Filtered.csv",
  row.names = FALSE
)
library(dplyr)
library(lme4)
library(lmerTest)

# Prepare final dataset
final_data <- d_final %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = c("BS", "CB", "CTX", "HP", "OB", "WM")
    ),
    Sex = factor(Sex),
    Mouse_ID = factor(Mouse_ID)
  )

# Fit mixed-effects model for each fatty acid
final_models <- split(
  final_data,
  final_data$Compound
) |>
  lapply(function(dat) {
    lmer(
      D2O_normalized_M1_ratio ~
        Tissue + Sex + (1 | Mouse_ID),
      data = dat,
      REML = TRUE
    )
  })

# Extract overall p-values
final_results <- bind_rows(
  lapply(names(final_models), function(fa) {
    
    a <- as.data.frame(anova(final_models[[fa]]))
    
    tibble(
      Compound = fa,
      Tissue_p = a["Tissue", "Pr(>F)"],
      Sex_p = a["Sex", "Pr(>F)"],
      Singular = isSingular(final_models[[fa]])
    )
  })
) %>%
  mutate(
    Tissue_FDR = p.adjust(Tissue_p, method = "BH"),
    Sex_FDR = p.adjust(Sex_p, method = "BH")
  ) %>%
  arrange(Tissue_FDR)

print(final_results, n = Inf)

library(dplyr)
library(emmeans)

#### Tukey comparisons for final 12 fatty acids ####

final_tukey <- bind_rows(
  lapply(names(final_models), function(fa) {
    
    fit <- final_models[[fa]]
    
    comparisons <- as.data.frame(
      pairs(
        emmeans(
          fit,
          ~ Tissue,
          lmer.df = "satterthwaite"
        ),
        adjust = "tukey"
      )
    )
    
    comparisons %>%
      mutate(
        Compound = fa,
        Significant = p.value < 0.05
      ) %>%
      dplyr::select(
        Compound,
        contrast,
        estimate,
        SE,
        df,
        p.value,
        Significant
      )
  })
)

# Show significant comparisons only
final_tukey_sig <- final_tukey %>%
  filter(Significant) %>%
  arrange(Compound, p.value)

print(final_tukey_sig, n = Inf)

# Save complete comparison table
write.csv(
  final_tukey,
  "D2O_Final_12FA_Tukey_Comparisons.csv",
  row.names = FALSE
)
# Reset the NA printing option
options(na.print = "NA")

# Check the number of significant comparisons
nrow(final_tukey_sig)

# Display results
print(as.data.frame(final_tukey_sig), row.names = FALSE)

# Save mixed-effects model results
write.csv(
  final_results,
  "D2O_Final_12FA_Statistical_Results.csv",
  row.names = FALSE
)

# Save all Tukey comparisons
write.csv(
  final_tukey,
  "D2O_Final_12FA_Tukey_Comparisons.csv",
  row.names = FALSE
)

# Save significant Tukey comparisons
write.csv(
  final_tukey_sig,
  "D2O_Final_12FA_Significant_Comparisons.csv",
  row.names = FALSE
)
saveRDS(
  list(
    data = final_data,
    models = final_models,
    results = final_results,
    tukey = final_tukey,
    tukey_significant = final_tukey_sig
  ),
  "D2O_Final_Analysis_Objects.rds"
)
saveRDS(
  list(
    data = final_data,
    results = final_results,
    tukey = final_tukey,
    tukey_significant = final_tukey_sig
  ),
  "D2O_Final_Analysis_Results.rds"
)

# Save the model specification
model_info <- list(
  formula = "D2O_normalized_M1_ratio ~ Tissue + Sex + (1 | Mouse_ID)",
  method = "Linear mixed-effects model",
  estimation = "REML",
  posthoc = "Tukey-adjusted pairwise comparisons",
  multiple_testing = "BH-FDR across fatty acids"
)

saveRDS(
  model_info,
  "D2O_Model_Information.rds"
)

library(ggplot2)
library(dplyr)

#### Box plots for all 12 fatty acids ####

p_box_FA <- ggplot(
  final_data,
  aes(
    x = Tissue,
    y = D2O_normalized_M1_ratio,
    fill = Sex
  )
) +
  
  # Box plots
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.65,
    alpha = 0.65,
    outlier.shape = NA,
    linewidth = 0.4
  ) +
  
  # Individual mouse measurements
  geom_point(
    aes(color = Sex, group = Sex),
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.8
    ),
    size = 1.4,
    alpha = 0.85
  ) +
  
  # Separate panel for each fatty acid
  facet_wrap(
    ~ Compound,
    scales = "free_y",
    ncol = 3
  ) +
  
  scale_fill_manual(
    values = c(
      Female = "#E67A86",
      Male = "#3297E0"
    )
  ) +
  
  scale_color_manual(
    values = c(
      Female = "#E67A86",
      Male = "#3297E0"
    )
  ) +
  
  labs(
    x = "Brain region",
    y = "Plasma D2O-normalized M+1 ratio",
    fill = "Sex"
  ) +
  
  guides(color = "none") +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "top",
    axis.text.x = element_text(size = 10),
    panel.spacing = unit(1.2, "lines")
  )

print(p_box_FA)

library(ggh4x)

p_box_FA <- p_box_FA +
  ggh4x::facet_wrap2(
    ~ Compound,
    scales = "free_y",
    ncol = 3,
    axes = "all"
  ) +
  theme(
    axis.text.x = element_text(size = 10, color = "black"),
    axis.ticks.x = element_line(color = "black")
  )

print(p_box_FA)
ggsave(
  "D2O_12FA_Boxplots_All_XAxes.png",
  plot = p_box_FA,
  width = 14,
  height = 13,
  dpi = 300,
  bg = "white"
)

ggsave(
  "D2O_12FA_Boxplots_All_XAxes.pdf",
  plot = p_box_FA,
  width = 14,
  height = 13,
  units = "in",
  device = "pdf",
  bg = "white"
)


library(ggplot2)
library(dplyr)
library(ggh4x)

p_pooled <- ggplot(
  final_data,
  aes(
    x = Tissue,
    y = D2O_normalized_M1_ratio
  )
) +
  geom_boxplot(
    fill = "#A9C9D8",
    color = "black",
    width = 0.6,
    alpha = 0.65,
    outlier.shape = NA,
    linewidth = 0.4
  ) +
  geom_jitter(
    width = 0.10,
    size = 1.5,
    alpha = 0.8,
    color = "#264653"
  ) +
  ggh4x::facet_wrap2(
    ~ Compound,
    scales = "free_y",
    ncol = 3,
    axes = "all"
  ) +
  labs(
    x = "Brain region",
    y = "Plasma D2O-normalized M+1 ratio"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.ticks.x = element_line(color = "black"),
    panel.spacing = grid::unit(1.2, "lines")
  )

print(p_pooled)

> ggsave(
  +     "D2O_12FA_Pooled_Boxplots.pdf",
  +     plot = p_pooled,
  +     width = 14,
  +     height = 13,
  +     device = "pdf",
  +     bg = "white"
  + )
> library(dplyr)
> library(ggplot2)
> library(ggh4x)
> library(ggsignif)
> 
  > # Select up to 3 significant comparisons per fatty acid
  > sig_plot <- final_tukey %>%
  +     filter(p.value < 0.05) %>%
  +     group_by(Compound) %>%
  +     slice_min(order_by = p.value, n = 3, with_ties = FALSE) %>%
  +     ungroup() %>%
  +     mutate(
    +         group1 = sub(" - .*", "", contrast),
    +         group2 = sub(".* - ", "", contrast),
    +         stars = case_when(
      +             p.value < 0.001 ~ "***",
      +             p.value < 0.01  ~ "**",
      +             TRUE ~ "*"
      +         )
    +     )
> 
  > # Calculate bracket positions separately for each fatty acid
  > plot_ranges <- final_data %>%
  +     group_by(Compound) %>%
  +     summarise(
    +         ymax = max(D2O_normalized_M1_ratio, na.rm = TRUE),
    +         ymin = min(D2O_normalized_M1_ratio, na.rm = TRUE),
    +         .groups = "drop"
    +     ) %>%
  +     mutate(
    +         step = pmax((ymax - ymin) * 0.12, 0.15)
    +     )
> 
  > sig_plot <- sig_plot %>%
  +     left_join(plot_ranges, by = "Compound") %>%
  +     group_by(Compound) %>%
  +     arrange(p.value, .by_group = TRUE) %>%
  +     mutate(
    +         y_position = ymax + row_number() * step
    +     ) %>%
  +     ungroup()
> 
  > print(sig_plot, n = Inf)
p_pooled_sig <- p_pooled +
  ggsignif::geom_signif(
    data = sig_plot,
    aes(
      xmin = group1,
      xmax = group2,
      annotations = stars,
      y_position = y_position
    ),
    manual = TRUE,
    inherit.aes = FALSE,
    textsize = 3,
    tip_length = 0.01,
    linewidth = 0.35
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))

print(p_pooled_sig)
ggsave(
  "D2O_12FA_Pooled_Boxplots_Significance.pdf",
  plot = p_pooled_sig,
  width = 14,
  height = 14,
  device = "pdf",
  bg = "white"
)

ggsave(
  "D2O_12FA_Pooled_Boxplots_Significance.png",
  plot = p_pooled_sig,
  width = 14,
  height = 14,
  dpi = 300,
  bg = "white"
)

library(ggplot2)
library(dplyr)
library(ggh4x)

FA_order <- c(
  "C12:0", "C12:1", "C14:0", "C14:1",
  "C16:0", "C16:1w7", "C16:1w9",
  "C18:0", "C18:1w7", "C18:1w9",
  "C18:2w3", "C20:0"
)

tissue_plot_data <- d_final %>%
  mutate(
    Compound = factor(Compound, levels = FA_order),
    Tissue = factor(Tissue, levels = c("BS","CB","CTX","HP","OB","WM"))
  )

p_tissue_pooled <- ggplot(
  tissue_plot_data,
  aes(x = Compound, y = D2O_normalized_M1_ratio)
) +
  geom_boxplot(
    fill = "#A9C9D8",
    width = 0.65,
    alpha = 0.75,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.2,
    alpha = 0.75,
    color = "#264653"
  ) +
  ggh4x::facet_wrap2(
    ~ Tissue,
    ncol = 2,
    axes = "all"
  ) +
  labs(
    x = "Fatty acid",
    y = "Plasma D2O-normalized M+1 ratio"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 13),
    axis.text.x = element_text(
      angle = 55, hjust = 1, size = 9
    ),
    panel.spacing = grid::unit(1.5, "lines")
  )

print(p_tissue_pooled)
p_tissue_sex <- ggplot(
  tissue_plot_data,
  aes(
    x = Compound,
    y = D2O_normalized_M1_ratio,
    fill = Sex
  )
) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.65,
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_point(
    aes(color = Sex, group = Sex),
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.8
    ),
    size = 1.1,
    alpha = 0.8
  ) +
  ggh4x::facet_wrap2(
    ~ Tissue,
    ncol = 2,
    axes = "all"
  ) +
  scale_fill_manual(
    values = c(Female = "#E67A86", Male = "#3297E0")
  ) +
  scale_color_manual(
    values = c(Female = "#E67A86", Male = "#3297E0")
  ) +
  guides(color = "none") +
  labs(
    x = "Fatty acid",
    y = "Plasma D2O-normalized M+1 ratio",
    fill = "Sex"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 13),
    axis.text.x = element_text(
      angle = 55, hjust = 1, size = 9
    ),
    legend.position = "top",
    panel.spacing = grid::unit(1.5, "lines")
  )

print(p_tissue_sex)
ggsave("Figure4_Tissue_Pooled.pdf",
       p_tissue_pooled, width = 16, height = 14, device = "pdf")

ggsave("Figure4_Tissue_Pooled.png",
       p_tissue_pooled, width = 16, height = 14, dpi = 300)

ggsave("Figure5_Tissue_Male_Female.pdf",
       p_tissue_sex, width = 16, height = 14, device = "pdf")

ggsave("Figure5_Tissue_Male_Female.png",
       p_tissue_sex, width = 16, height = 14, dpi = 300)

library(dplyr)

tissue_main <- tissue_plot_data %>%
  filter(!Compound %in% c("C12:1", "C14:1")) %>%
  droplevels()

p_tissue_main <- ggplot(
  tissue_main,
  aes(x = Compound, y = D2O_normalized_M1_ratio)
) +
  geom_boxplot(
    fill = "#A9C9D8",
    width = 0.65,
    alpha = 0.75,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.3,
    alpha = 0.75,
    color = "#264653"
  ) +
  ggh4x::facet_wrap2(
    ~ Tissue,
    ncol = 2,
    axes = "all"
  ) +
  labs(
    x = "Fatty acid",
    y = "Plasma D2O-normalized M+1 ratio"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 10
    ),
    panel.spacing = grid::unit(1.5, "lines")
  )

print(p_tissue_main)

library(dplyr)
library(ggplot2)
library(ggh4x)
library(ggsignif)

#### Prepare final pooled data ####

final_plot <- final_data %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = c("BS", "CB", "CTX", "HP", "OB", "WM")
    ),
    Compound = factor(
      Compound,
      levels = c(
        "C12:0", "C12:1", "C14:0", "C14:1",
        "C16:0", "C16:1w7", "C16:1w9",
        "C18:0", "C18:1w7", "C18:1w9",
        "C18:2w3", "C20:0"
      )
    )
  )

#### Prepare Tukey significance brackets ####

final_sig <- final_tukey %>%
  filter(p.value < 0.05) %>%
  group_by(Compound) %>%
  slice_min(p.value, n = 3, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    group1 = sub(" - .*", "", contrast),
    group2 = sub(".* - ", "", contrast),
    stars = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      TRUE ~ "*"
    )
  )

# Calculate positions for significance brackets
FA_ranges <- final_plot %>%
  group_by(Compound) %>%
  summarise(
    ymax = max(D2O_normalized_M1_ratio, na.rm = TRUE),
    ymin = min(D2O_normalized_M1_ratio, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    step = pmax((ymax - ymin) * 0.12, 0.15)
  )

final_sig <- final_sig %>%
  left_join(FA_ranges, by = "Compound") %>%
  group_by(Compound) %>%
  arrange(p.value, .by_group = TRUE) %>%
  mutate(
    y_position = ymax + row_number() * step
  ) %>%
  ungroup()

#### Create final figure ####

p_final_pooled <- ggplot(
  final_plot,
  aes(
    x = Tissue,
    y = D2O_normalized_M1_ratio
  )
) +
  geom_boxplot(
    fill = "#A9C9D8",
    color = "#263238",
    width = 0.60,
    alpha = 0.75,
    outlier.shape = NA,
    linewidth = 0.35
  ) +
  geom_jitter(
    width = 0.10,
    size = 1.5,
    alpha = 0.80,
    color = "#264653"
  ) +
  ggh4x::facet_wrap2(
    ~ Compound,
    scales = "free_y",
    ncol = 3,
    axes = "all"
  ) +
  ggsignif::geom_signif(
    data = final_sig,
    aes(
      xmin = group1,
      xmax = group2,
      annotations = stars,
      y_position = y_position
    ),
    manual = TRUE,
    inherit.aes = FALSE,
    textsize = 3,
    tip_length = 0.01,
    linewidth = 0.35
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  labs(
    x = "Brain region",
    y = "Plasma D2O-normalized M+1 ratio"
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    axis.ticks.x = element_line(color = "black"),
    panel.spacing = grid::unit(1.3, "lines")
  )

print(p_final_pooled)

