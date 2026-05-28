setwd("~/Desktop/Internship")

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(broom)

f <- "data/PrOEF-250731-OPL4053-TA-Bravo_IMAC-Mouse.Brain.Lysates.(Vanishing.White.Matter)-v1.2.xlsx"

d_norm <- read_excel(
  f,
  sheet = "norm_site_data",
  na = "NA"
)

# Remove any samples related to colon
d_norm <- d_norm[, !grepl("Colon", names(d_norm))]

#Define samples
intensity_cols <- grep("^Log2 intensity", names(d_norm), value = TRUE)
intensity_cols <- intensity_cols[!grepl("Colon", intensity_cols)]

sample_info <- data.frame(
  sample = intensity_cols,
  Genotype = ifelse(grepl("WT", intensity_cols), "WT", "VWM"),
  Treatment = ifelse(grepl("Placebo", intensity_cols), "Placebo", "Trazodone")
)

sample_info$Genotype  <- factor(sample_info$Genotype, levels = c("WT","VWM"))
sample_info$Treatment <- factor(sample_info$Treatment, levels = c("Placebo","Trazodone"))

d_long <- pivot_longer(
  d_norm,
  cols = all_of(intensity_cols),
  names_to = "sample",
  values_to = "log2_intensity"
)

d_long <- merge(d_long, sample_info, by = "sample")

d_long <- d_long %>%
  mutate(
    phosphosite_label = paste0(`Amino acid`, `Positions within proteins`),
    protein_id_imac = sub(";.*", "", trimws(Proteins)),
    protein_name_imac = trimws(`Protein names`),
    gene_imac = trimws(`MaxQuant Gene Names`)
  )

#Remove duplicates
d_long <- d_long %>%
  distinct(protein_id_imac, `ppSTY ID 123`, sample, .keep_all = TRUE)

# Create 4 group variable
d_long$Group <- with(d_long, paste(Genotype, Treatment, sep = "_"))
d_long$Group <- factor(
  d_long$Group,
  levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone")
)

#Table
table(d_long$Group)

sample_info$Group <- with(sample_info, paste(Genotype, Treatment, sep = "_"))
sample_info$Group <- factor(
  sample_info$Group,
  levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone")
)

table(sample_info$Group)

###UP UNTIL HERE DATA LOADING AND MAKING THE EXPERIMENTAL GROUPS###

# Explore missing values

#Missing values per sample
na_per_sample <- d_long %>%
  group_by(sample, Genotype, Treatment) %>%
  summarise(
    n_na = sum(is.na(log2_intensity)),
    n_total = n(),
    prop_na = n_na / n_total,
    .groups = "drop"
  )

na_per_sample

#Missing values per phosphosite
na_per_site <- d_long %>%
  group_by(protein_id_imac, `ppSTY ID 123`) %>%
  summarise(
    n_na = sum(is.na(log2_intensity)),
    n_total = n(),
    prop_na = n_na / n_total,
    mean_intensity = mean(log2_intensity, na.rm = TRUE),
    .groups = "drop"
  )

na_per_site

#Plot missing values per sample
ggplot(na_per_sample, aes(x = sample, y = n_na, fill = Genotype)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Missing values per sample",
    x = "Sample",
    y = "Number of missing values"
  )

#Plot proportion missing per sample
ggplot(na_per_sample, aes(x = sample, y = prop_na, fill = Genotype)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Proportion of missing values per sample",
    x = "Sample",
    y = "Proportion missing"
  )

#Distribution of missing values per phosphosite
ggplot(na_per_site, aes(x = n_na)) +
  geom_histogram(binwidth = 1) +
  labs(
    title = "Distribution of missing values per phosphosite",
    x = "Number of missing values per phosphosite",
    y = "Count of phosphosites"
  )

#Relationship between signal intensity and missingness
ggplot(na_per_site, aes(x = mean_intensity, y = n_na)) +
  geom_point(alpha = 0.5) +
  labs(
    title = "Mean intensity vs missing values per phosphosite",
    x = "Mean log2 intensity",
    y = "Number of missing values per phosphosite"
  )

# Keep phosphosites with at least 1 measured value in each of the 4 groups
d_keep <- d_long %>%
  group_by(protein_id_imac, `ppSTY ID 123`) %>%
  filter(
    sum(!is.na(log2_intensity) & Group == "WT_Placebo") > 0,
    sum(!is.na(log2_intensity) & Group == "WT_Trazodone") > 0,
    sum(!is.na(log2_intensity) & Group == "VWM_Placebo") > 0,
    sum(!is.na(log2_intensity) & Group == "VWM_Trazodone") > 0
  ) %>%
  ungroup()

# Alternative: keep phosphosites with at least 2 measured values per group
d_keep_strict <- d_long %>%
  group_by(protein_id_imac, `ppSTY ID 123`) %>%
  filter(
    sum(!is.na(log2_intensity) & Group == "WT_Placebo") >= 2,
    sum(!is.na(log2_intensity) & Group == "WT_Trazodone") >= 2,
    sum(!is.na(log2_intensity) & Group == "VWM_Placebo") >= 2,
    sum(!is.na(log2_intensity) & Group == "VWM_Trazodone") >= 2
  ) %>%
  ungroup()

# Compare the two filtering strategies
cat("Phosphosites retained with >= 1 per group:", 
    n_distinct(d_keep$`ppSTY ID 123`), "\n")
cat("Phosphosites retained with >= 2 per group:", 
    n_distinct(d_keep_strict$`ppSTY ID 123`), "\n")
cat("Phosphosites lost by stricter filter:", 
    n_distinct(d_keep$`ppSTY ID 123`) - 
      n_distinct(d_keep_strict$`ppSTY ID 123`), "\n")
cat("Percentage retained:", 
    round(n_distinct(d_keep_strict$`ppSTY ID 123`) / 
            n_distinct(d_keep$`ppSTY ID 123`) * 100, 1), "%\n")

# Create profile string per phosphosite across all samples
site_profiles <- d_keep %>%
  group_by(protein_id_imac, `ppSTY ID 123`) %>%
  summarise(
    profile = paste(round(log2_intensity, 5), collapse = "_"),
    .groups = "drop"
  )

# Keep one representative phosphosite per identical profile within each gene
site_profiles_clean <- site_profiles %>%
  group_by(protein_id_imac, profile) %>%
  slice(1) %>%
  ungroup()

# Keep all rows for the retained phosphosites
d_keep_clean <- d_keep %>%
  semi_join(
    site_profiles_clean %>%
      select(protein_id_imac, `ppSTY ID 123`),
    by = c("protein_id_imac", "ppSTY ID 123")
  )

# Check how many phosphosites remain
dplyr::n_distinct(d_long$`ppSTY ID 123`)
dplyr::n_distinct(d_keep$`ppSTY ID 123`)
dplyr::n_distinct(d_keep_clean$`ppSTY ID 123`)

# Mean log2 intensity per phosphosite in each of the 4 groups
site_means <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`, Group) %>%
  summarise(mean_log2 = mean(log2_intensity, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Group, values_from = mean_log2)

head(site_means)

### RQ1: genotype effect (placebo only) ### 

# Keep only placebo samples
rq1_data <- d_keep_clean %>%
  filter(Treatment == "Placebo") %>%
  droplevels()

# Phosphosite annotation table
site_annotation <- d_keep_clean %>%
  distinct(
    `MaxQuant Gene Names`,
    `ppSTY ID 123`,
    phosphosite_label
  )

# Protein-level phosphosite summary
protein_site_summary <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`) %>%
  summarise(
    n_sites = n_distinct(phosphosite_label),
    Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
    .groups = "drop"
  )

# Calculate mean phosphosite intensity in WT placebo , mean phosphosite intensity in VWM placebo + fold change between them
rq1_means <- rq1_data %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  summarise(
    WT = mean(log2_intensity[Genotype == "WT"], na.rm = TRUE),
    VWM = mean(log2_intensity[Genotype == "VWM"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    log2FC_VWM_vs_WT_baseline = VWM - WT,
    FC_VWM_vs_WT_baseline = 2^(log2FC_VWM_vs_WT_baseline)
  )

# Fit linear model per phosphosite
rq1_fits <- rq1_data %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_intensity, Genotype) %>%
      filter(!is.na(log2_intensity), !is.na(Genotype)) %>%
      mutate(Genotype = droplevels(factor(Genotype)))
    
    if (nlevels(dat$Genotype) < 2) {
      return(tibble())
    }
    
    out <- tryCatch({
      broom::tidy(lm(log2_intensity ~ Genotype, data = dat))
    }, error = function(e) {
      tibble()
    })
    
    out
  }) %>%
  ungroup()

# Keep genotype effect term and correct for multiple testing
rq1_hits <- rq1_fits %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

# Significant hits
rq1_sig <- rq1_hits %>%
  filter(FDR < 0.10)

rq1_sig

# Join statistical results with mean intensities and fold changes
rq1_results <- rq1_sig %>%
  left_join(
    rq1_means,
    by = c("MaxQuant Gene Names", "ppSTY ID 123")
  )

# View main result table
rq1_results %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR,
         WT, VWM,
         log2FC_VWM_vs_WT_baseline, FC_VWM_vs_WT_baseline) %>%
  arrange(FDR)

# Top hits
rq1_results %>%
  mutate(abs_log2FC = abs(log2FC_VWM_vs_WT_baseline)) %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`,
         log2FC_VWM_vs_WT_baseline, FC_VWM_vs_WT_baseline,
         p.value, FDR, abs_log2FC) %>%
  head(10)

# Check EIF2B5
rq1_results %>%
  filter(`MaxQuant Gene Names` == "Eif2b5")

#Check how many significant phosphosites 
nrow(rq1_sig)

rq1_top10_slide <- rq1_results %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(abs_log2FC = abs(log2FC_VWM_vs_WT_baseline)) %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, phosphosite_label, `ppSTY ID 123`,
         log2FC_VWM_vs_WT_baseline, FC_VWM_vs_WT_baseline,
         p.value, FDR, abs_log2FC) %>%
  mutate(
    log2FC_VWM_vs_WT_baseline = round(log2FC_VWM_vs_WT_baseline, 2),
    FC_VWM_vs_WT_baseline = round(FC_VWM_vs_WT_baseline, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    Site_ID = `ppSTY ID 123`,
    log2FC = log2FC_VWM_vs_WT_baseline,
    Fold_change = FC_VWM_vs_WT_baseline,
    Abs_log2FC = abs_log2FC
  )

rq1_top10_slide

# FULL LIST for Appendix 1 — all 38 significant hits, no duplicate columns
rq1_full_appendix <- rq1_results %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(
    log2FC = round(log2FC_VWM_vs_WT_baseline, 2),
    FC     = round(FC_VWM_vs_WT_baseline, 2),       # 2^log2FC — this is the fold change
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  arrange(desc(abs(log2FC))) %>%
  select(
    Gene      = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC,
    FC,        # fold change, NOT a duplicate — this is 2^log2FC
    p_value,
    FDR
  )

rq1_full_appendix

# Export to Excel for pasting into Word appendix
library(writexl)
write_xlsx(rq1_full_appendix, "Appendix1_baseline_genotype_all_hits.xlsx")

#Compare FDRs
nrow(rq1_hits %>% filter(FDR < 0.05))
nrow(rq1_hits %>% filter(FDR < 0.10))

rq1_eif_gsk_slide <- rq1_hits %>%
  filter(`MaxQuant Gene Names` %in% c("Eif2b5", "Gsk3b")) %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  left_join(rq1_means, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(
    log2FC = round(log2FC_VWM_vs_WT_baseline, 2),
    Fold_change = round(FC_VWM_vs_WT_baseline, 2),
    p_value = signif(p.value, 2),
    FDR = signif(FDR, 2),
    Significance = ifelse(FDR < 0.10, "Yes", "No")
  ) %>%
  select(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    Site_ID = `ppSTY ID 123`,
    log2FC,
    Fold_change,
    p_value,
    FDR,
    Significance
  ) %>%
  arrange(Gene, desc(abs(log2FC)))

rq1_eif_gsk_slide

rq1_top10_clean <- rq1_results %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(
    log2FC = round(log2FC_VWM_vs_WT_baseline, 2),
    abs_log2FC = round(abs(log2FC_VWM_vs_WT_baseline), 2),
    p_value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC,
    abs_log2FC,
    p_value,
    FDR
  )

rq1_top10_clean

# RQ1 slide table: genotype effect at baseline/placebo
# Ranked by fold change, not log2FC
rq1_top10_slide <- rq1_results %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(
    log2FC = log2FC_VWM_vs_WT_baseline,
    Fold_change = FC_VWM_vs_WT_baseline
  ) %>%
  arrange(desc(Fold_change)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    Fold_change,
    log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    Fold_change = round(Fold_change, 2),
    log2FC = round(log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

rq1_top10_slide

#Volcano plot RQ1
library(ggrepel)

# Create volcano dataframe for RQ1
rq1_volcano_data <- rq1_hits %>%
  mutate(
    neg_log10_p = -log10(p.value),
    significant = ifelse(is.na(FDR), FALSE, FDR < 0.10),  # treat NA FDR as not significant
    label = ifelse(significant, `MaxQuant Gene Names`, NA)
  )

ggplot(rq1_volcano_data, aes(x = estimate, y = neg_log10_p)) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_text_repel(
    aes(label = label),
    size = 3,
    max.overlaps = 20
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(
    values = c("FALSE" = "#F8766D", "TRUE" = "#00BFC4"),  # red and teal, same as before
    labels = c("FALSE" = "FDR ≥ 0.10", "TRUE" = "FDR < 0.10"),
    name = NULL
  ) +
  labs(
    title = "Volcano Plot: Baseline Genotype Effect",
    x = "log2FC (VWM vs WT, placebo)",
    y = "-log10(p-value)"
  ) +
  theme_minimal()


### Full explicit phosphosite-level model ###
full_fits <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_intensity, Genotype, Treatment) %>%
      filter(
        !is.na(log2_intensity),
        !is.na(Genotype),
        !is.na(Treatment)
      ) %>%
      mutate(
        Genotype = droplevels(factor(Genotype)),
        Treatment = droplevels(factor(Treatment))
      )
    
    if (nlevels(dat$Genotype) < 2 || nlevels(dat$Treatment) < 2) {
      return(tibble())
    }
    
    out <- tryCatch({
      broom::tidy(lm(log2_intensity ~ Genotype * Treatment, data = dat))
    }, error = function(e) {
      tibble()
    })
    
    out
  }) %>%
  ungroup()

# Separate the 3 effects
full_genotype_hits <- full_fits %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

full_treatment_hits <- full_fits %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

full_interaction_hits <- full_fits %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

# Significant hits at FDR < 0.10
full_genotype_sig <- full_genotype_hits %>%
  filter(FDR < 0.10)

full_treatment_sig <- full_treatment_hits %>%
  filter(FDR < 0.10)

full_interaction_sig <- full_interaction_hits %>%
  filter(FDR < 0.10)

# Counts
nrow(full_genotype_sig)
nrow(full_treatment_sig)
nrow(full_interaction_sig)

# Top genotype hits
full_genotype_sig %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR, abs_log2FC) %>%
  head(10)

# Top treatment hits
full_treatment_sig %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR, abs_log2FC) %>%
  head(10)

# Top interaction hits
full_interaction_sig %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR, abs_log2FC) %>%
  head(10)

# Check candidate proteins in each effect

candidates <- c("Eif2b5", "Gsk3b", "Akt1", "Akt2", "Akt3")

# Genotype effect
full_genotype_sig %>%
  filter(`MaxQuant Gene Names` %in% candidates)

# Treatment effect
full_treatment_sig %>%
  filter(`MaxQuant Gene Names` %in% candidates)

# Interaction effect
full_interaction_sig %>%
  filter(`MaxQuant Gene Names` %in% candidates)

full_genotype_sig %>%
  select(`MaxQuant Gene Names`, estimate, p.value, FDR) %>%
  arrange(FDR) %>%
  head(10)

full_genotype_top10_slide <- full_genotype_sig %>%
  
  left_join(site_annotation,
            by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  
  arrange(desc(abs_log2FC)) %>%
  
  slice_head(n = 10) %>%
  
  select(
    `MaxQuant Gene Names`,
    phosphosite_label,
    estimate,
    abs_log2FC,
    p.value,
    FDR
  ) %>%
  
  mutate(
    estimate = round(estimate, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  
  rename(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC = estimate,
    p_value = p.value
  )

full_genotype_top10_slide

full_treatment_top10_slide <- full_treatment_sig %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, phosphosite_label, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR, abs_log2FC) %>%
  head(10) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    Site_ID = `ppSTY ID 123`,
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )
full_treatment_top10_slide

full_interaction_top10_slide <- full_interaction_sig %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  arrange(desc(abs_log2FC)) %>%
  select(`MaxQuant Gene Names`, phosphosite_label, `ppSTY ID 123`,
         estimate, fold_change, p.value, FDR, abs_log2FC) %>%
  head(10) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    Gene = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    Site_ID = `ppSTY ID 123`,
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )

full_interaction_top10_slide

full_genotype_sig <- full_genotype_hits %>% filter(FDR < 0.10)
full_treatment_sig <- full_treatment_hits %>% filter(FDR < 0.10)
full_interaction_sig <- full_interaction_hits %>% filter(FDR < 0.10)

library(ggrepel)

# Volcano plot: full phosphosite-level model, genotype effect
full_genotype_volcano_data <- full_genotype_hits %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  mutate(
    neg_log10_p = -log10(p.value),
    significant = FDR < 0.10,
    label = ifelse(significant, `MaxQuant Gene Names`, NA)
  )

ggplot(full_genotype_volcano_data, aes(x = estimate, y = neg_log10_p)) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_text_repel(
    aes(label = label),
    size = 3,
    max.overlaps = 20
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano Plot: Phosphosite-Level Genotype Effect",
    x = "log2FC VWM vs WT",
    y = "-log10(p-value)",
    color = "FDR < 0.10"
  ) +
  theme_minimal()

# FULL LIST — Appendix 2: Phosphosite-level model, genotype effect (all 38 hits)
full_genotype_appendix <- full_genotype_sig %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC      = round(estimate, 2),
    FC          = round(fold_change, 2),   # 2^log2FC — genuinely different column
    p_value     = signif(p.value, 2),
    FDR         = signif(FDR, 2)
  ) %>%
  select(
    Gene        = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC,
    FC,
    p_value,
    FDR
  )

full_genotype_appendix
write_xlsx(full_genotype_appendix, "Appendix2_phosphosite_model_genotype.xlsx")

# FULL LIST — Appendix 3: Phosphosite-level model, treatment effect (0 hits — will export empty)
full_treatment_appendix <- full_treatment_sig %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC      = round(estimate, 2),
    FC          = round(fold_change, 2),
    p_value     = signif(p.value, 2),
    FDR         = signif(FDR, 2)
  ) %>%
  select(
    Gene        = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC,
    FC,
    p_value,
    FDR
  )

full_treatment_appendix
write_xlsx(full_treatment_appendix, "Appendix3_phosphosite_model_treatment.xlsx")

# FULL LIST — Appendix 4: Phosphosite-level model, interaction effect (1 hit)
full_interaction_appendix <- full_interaction_sig %>%
  left_join(site_annotation, by = c("MaxQuant Gene Names", "ppSTY ID 123")) %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC      = round(estimate, 2),
    FC          = round(fold_change, 2),
    p_value     = signif(p.value, 2),
    FDR         = signif(FDR, 2)
  ) %>%
  select(
    Gene        = `MaxQuant Gene Names`,
    Phosphosite = phosphosite_label,
    log2FC,
    FC,
    p_value,
    FDR
  )

full_interaction_appendix
write_xlsx(full_interaction_appendix, "Appendix4_phosphosite_model_interaction.xlsx")

#Do the different phosphosites within EIF2B5 behave roughly in the same way across the 4 groups, or do they behave very differently?
plot_protein_sites_box_colored <- function(gene_name) {
  d_keep_clean %>%
    filter(`MaxQuant Gene Names` == gene_name, !is.na(log2_intensity)) %>%
    ggplot(aes(x = Group, y = log2_intensity)) +
    geom_boxplot(
      outlier.shape = NA,
      fill = "lightgrey",
      alpha = 0.5
    ) +
    geom_jitter(
      aes(color = phosphosite_label),
      width = 0.15,
      size = 3,
      alpha = 0.9
    ) +
    labs(
      title = gene_name,
      x = "Group",
      y = "Log2 intensity",
      color = "Phosphosite"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

plot_protein_sites_box_colored("Eif2b5")
plot_protein_sites_box_colored("Gsk3b")
plot_protein_sites_box_colored("Cpne5")

nrow(full_genotype_hits %>% filter(FDR < 0.10))

nrow(full_treatment_hits %>% filter(FDR < 0.10))

nrow(full_interaction_hits %>% filter(FDR < 0.10))

# Compare hits between baseline model (RQ1) and full phosphosite-level model
baseline_hits <- rq1_sig %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  mutate(in_baseline = TRUE)

full_hits <- full_genotype_sig %>%
  select(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  mutate(in_full = TRUE)

# Overlap
overlap <- inner_join(baseline_hits, full_hits, 
                      by = c("MaxQuant Gene Names", "ppSTY ID 123"))
nrow(overlap)

# Unique to baseline only
baseline_only <- anti_join(baseline_hits, full_hits,
                           by = c("MaxQuant Gene Names", "ppSTY ID 123"))
nrow(baseline_only)

# Unique to full model only
full_only <- anti_join(full_hits, baseline_hits,
                       by = c("MaxQuant Gene Names", "ppSTY ID 123"))
nrow(full_only)

# Show the overlap list
overlap %>% arrange(`MaxQuant Gene Names`)

# Show what is unique to each
cat("In baseline only:\n")
print(baseline_only)
cat("In full model only:\n")
print(full_only)

### VARIANCE CHECK ###

variance_check <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`, Genotype, Treatment) %>%
  summarise(
    mean_log2 = mean(log2_intensity, na.rm = TRUE),
    sd_log2 = sd(log2_intensity, na.rm = TRUE),
    .groups = "drop"
  )

#Improved variance plot
ggplot(variance_check, aes(x = mean_log2, y = sd_log2)) +
  geom_point(alpha = 0.2) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(
    title = "Mean vs SD",
    x = "Mean log2 intensity",
    y = "Standard deviation"
  )

### IMPROVED MODEL ### - ADDITIVE MODEL

#Count phosphosites per gene
site_counts <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`) %>%
  summarise(n_sites = n_distinct(`ppSTY ID 123`), .groups = "drop")

site_counts %>%
  arrange(n_sites)

#Keep only multi site genes
multi_site_genes <- site_counts %>%
  filter(n_sites > 1) %>%
  pull(`MaxQuant Gene Names`)

#Improved protein level additive model
full_model_protein <- d_keep_clean %>%
  group_by(protein_id_imac) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_intensity, Genotype, Treatment, `ppSTY ID 123`) %>%
      filter(
        !is.na(log2_intensity),
        !is.na(Genotype),
        !is.na(Treatment),
        !is.na(`ppSTY ID 123`)
      ) %>%
      mutate(
        Genotype = droplevels(factor(Genotype)),
        Treatment = droplevels(factor(Treatment)),
        `ppSTY ID 123` = droplevels(factor(`ppSTY ID 123`))
      )
    
    if (nlevels(dat$Genotype) < 2 ||
        nlevels(dat$Treatment) < 2 ||
        nlevels(dat$`ppSTY ID 123`) < 2) {
      return(tibble())
    }
    
    out <- tryCatch({
      broom::tidy(
        lm(log2_intensity ~ Genotype * Treatment + `ppSTY ID 123`, data = dat)
      )
    }, error = function(e) {
      tibble()
    })
    
    out
  }) %>%
  ungroup()
protein_genotype_hits <- full_model_protein %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

protein_treatment_hits <- full_model_protein %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

protein_interaction_hits <- full_model_protein %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

# Significant hits
protein_genotype_sig <- protein_genotype_hits %>%
  filter(FDR < 0.10)

protein_treatment_sig <- protein_treatment_hits %>%
  filter(FDR < 0.10)

protein_interaction_sig <- protein_interaction_hits %>%
  filter(FDR < 0.10)

nrow(protein_genotype_sig)
nrow(protein_treatment_sig)
nrow(protein_interaction_sig)

### Normalize phosphorylation by protein level — PER SAMPLE / PER ANIMAL ###

# Load protein report sheet
protein_raw <- read_excel(
  f,
  sheet = "protein report",
  na = "NA"
)

# Remove colon samples
protein_raw <- protein_raw[, !grepl("Colon", names(protein_raw))]

# Protein intensity columns
protein_intensity_cols <- grep("^Log2 intensity", names(protein_raw), value = TRUE)
protein_intensity_cols <- protein_intensity_cols[!grepl("Colon", protein_intensity_cols)]

# Make protein data long
protein_long <- pivot_longer(
  protein_raw,
  cols = all_of(protein_intensity_cols),
  names_to = "sample",
  values_to = "log2_protein"
)

# Match samples by the final numeric animal code in parentheses, not by the S number because IMAC and protein report use different S numbers. But the code in parantheses match.
d_keep_clean2 <- d_keep_clean %>%
  mutate(
    animal_id = sub(".*_\\(([^)]+)\\)$", "\\1", sample),
    protein_id_imac = sub(";.*", "", trimws(Proteins)),
    gene_imac = trimws(`MaxQuant Gene Names`),
    protein_name_imac = trimws(`Protein names`)
  )

#Create matching variables
protein_long2 <- protein_long %>%
  mutate(
    animal_id = sub(".*_\\(([^)]+)\\)$", "\\1", sample),
    protein_id_report = sub(";.*", "", trimws(Protein.Group)),
    gene_report = trimws(Genes),
    protein_name_report = trimws(Protein.Names)
  )

# Keep only needed columns
protein_long_small <- protein_long2 %>%
  select(
    animal_id,
    protein_id_report,
    log2_protein,
    Protein.Group,
    Genes,
    Protein.Names,
    protein_name_report,
    gene_report
  )

# Join phosphosite and protein data
d_keep_norm <- d_keep_clean2 %>%
  left_join(
    protein_long_small,
    by = c("animal_id" = "animal_id", "protein_id_imac" = "protein_id_report")
  ) %>%
  mutate(
    log2_phospho_norm = log2_intensity - log2_protein
  )

# Keep rows where normalization has succeeded
d_keep_norm_model <- d_keep_norm %>%
  filter(!is.na(log2_phospho_norm))

protein_meta_lookup <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  summarise(
    protein_group_report = first(Protein.Group),
    gene_imac = first(gene_imac),
    gene_report = first(gene_report),
    protein_name_imac = first(protein_name_imac),
    protein_name_report = first(protein_name_report),
    .groups = "drop"
  )

# Final identity columns for compact result tables
final_id_cols <- c(
  "protein_id_imac",
  "gene_report"
)

# QC identity columns for detailed checking
qc_id_cols <- c(
  "protein_id_imac",
  "gene_report"
)

#Counts
nrow(protein_genotype_hits %>% filter(FDR < 0.10))
nrow(protein_treatment_hits %>% filter(FDR < 0.10))
nrow(protein_interaction_hits %>% filter(FDR < 0.10))

# Top interaction proteins
protein_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  select(
    protein_id_imac,
    gene_report,
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  head(10)

# Non-normalized additive model: top 10 genotype hits
protein_genotype_top10_table <- protein_genotype_hits %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_genotype_top10_table

nrow(protein_genotype_sig)

# Non-normalized additive model: top 10 treatment hits
protein_treatment_top10_table <- protein_treatment_hits %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_treatment_top10_table

# Non-normalized additive model: top 10 interaction hits
protein_interaction_top10_table <- protein_interaction_hits %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_interaction_top10_table

#Check if Eif2b5 is present in the results
eif2b5_protein_genotype <- protein_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

eif2b5_protein_treatment <- protein_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

eif2b5_protein_interaction <- protein_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

#Check for Gsk3b
gsk3b_protein_genotype <- protein_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Gsk3b")

gsk3b_protein_treatment <- protein_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Gsk3b")

gsk3b_protein_interaction <- protein_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Gsk3b")

#Compare FDR thresholds 
nrow(protein_genotype_hits %>% filter(FDR < 0.05))
nrow(protein_genotype_hits %>% filter(FDR < 0.10))

nrow(protein_treatment_hits %>% filter(FDR < 0.05))
nrow(protein_treatment_hits %>% filter(FDR < 0.10))

nrow(protein_interaction_hits %>% filter(FDR < 0.05))
nrow(protein_interaction_hits %>% filter(FDR < 0.10))

#Check how many proteins have only one phosphosite because those proteins cant use the protein level additive model in a meaningful way
site_counts %>%
  filter(n_sites == 1) %>%
  nrow()

table(site_counts$n_sites)

### VOLCANO PLOTS — NON-NORMALIZED ADDITIVE MODEL ###
library(ggrepel)

# Create gene lookup for non-normalized additive model
additive_gene_lookup <- d_keep_clean %>%
  group_by(protein_id_imac) %>%
  summarise(
    gene_name = first(gene_imac),
    .groups = "drop"
  )

make_additive_volcano <- function(results, effect_name) {

  volcano_data <- results %>%
    left_join(additive_gene_lookup, by = "protein_id_imac") %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant, gene_name, NA)
    )

  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(
      aes(label = label),
      max.overlaps = 15,
      size = 3
    ) +
    labs(
      title = paste0("Volcano Plot: Non-Normalized Additive Model ", effect_name, " Effect"),
      x = "log2FC",
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal()
}

# Volcano plots for non-normalized additive model
make_additive_volcano(protein_genotype_hits, "Genotype")
make_additive_volcano(protein_treatment_hits, "Treatment")
make_additive_volcano(protein_interaction_hits, "Interaction")

### FULL APPENDIX TABLES — NON-NORMALIZED ADDITIVE MODEL ###

library(writexl)

# Gene lookup for protein names
additive_gene_lookup <- d_keep_clean %>%
  group_by(protein_id_imac) %>%
  summarise(
    gene_name = first(gene_imac),
    .groups = "drop"
  )

# Phosphosite summary per protein
additive_phospho_summary <- d_keep_clean %>%
  group_by(protein_id_imac) %>%
  summarise(
    Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
    .groups = "drop"
  )

# APPENDIX 5: Non-normalized additive model — genotype effect (all 115 hits)
additive_genotype_appendix <- protein_genotype_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

additive_genotype_appendix
write_xlsx(additive_genotype_appendix, 
           "Appendix5_additive_model_genotype_all115hits.xlsx")

# APPENDIX 6: Non-normalized additive model — treatment effect (all 1 hit)
additive_treatment_appendix <- protein_treatment_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

additive_treatment_appendix
write_xlsx(additive_treatment_appendix, 
           "Appendix6_additive_model_treatment_all1hit.xlsx")

# APPENDIX 7: Non-normalized additive model — interaction effect (all 3 hits)
additive_interaction_appendix <- protein_interaction_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

additive_interaction_appendix
write_xlsx(additive_interaction_appendix, 
           "Appendix7_additive_model_interaction_all3hits.xlsx")


### MIXED MODEL ###

# Install packages
#install.packages("broom.mixed")
#install.packages("lmerTest")

# Load mixed model packages
library(lme4)
library(lmerTest)
library(broom.mixed)
library(dplyr)

# Keep only proteins with at least 4 phosphosites
mixed_model_genes <- d_keep_clean %>%
  group_by(protein_id_imac) %>%
  summarise(n_sites = n_distinct(`ppSTY ID 123`), .groups = "drop") %>%
  filter(n_sites >= 4) %>%
  pull(protein_id_imac)

mixed_model_results <- suppressWarnings(
  d_keep_clean %>%
    filter(protein_id_imac %in% mixed_model_genes) %>%
    group_by(protein_id_imac) %>%
    group_modify(~ {
      dat <- .x %>% droplevels()
      
      if (n_distinct(dat$Genotype) < 2 || n_distinct(dat$Treatment) < 2) {
        return(tibble())
      }
      
      model <- lmer(
        log2_intensity ~ Genotype * Treatment + (1 | `ppSTY ID 123`),
        data = dat,
        REML = FALSE
      )
      
      broom.mixed::tidy(model, effects = "fixed")
    }) %>%
    ungroup()
)

#Look at genotype, treatment and interaction effect
mixed_genotype_hits <- mixed_model_results %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

mixed_treatment_hits <- mixed_model_results %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

mixed_interaction_hits <- mixed_model_results %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

#Count significant proteins 
nrow(mixed_genotype_hits %>% filter(FDR < 0.10))
nrow(mixed_treatment_hits %>% filter(FDR < 0.10))
nrow(mixed_interaction_hits %>% filter(FDR < 0.10))

# Top interaction hits
mixed_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  select(
    all_of(qc_id_cols),
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  head(10)

#Check EIF2B5
mixed_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

mixed_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

mixed_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

# Mixed model: top 10 interaction hits
mixed_interaction_top10_table <- mixed_interaction_hits %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

mixed_interaction_top10_table

# Mixed model: top 10 genotype hits
mixed_genotype_top10_table <- mixed_genotype_hits %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

mixed_genotype_top10_table

# Mixed model: top 10 treatment hits
mixed_treatment_top10_table <- mixed_treatment_hits %>%
  
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  
  filter(FDR < 0.10) %>%
  
  left_join(
    d_keep_clean %>%
      group_by(protein_id_imac) %>%
      summarise(
        Phosphosite = paste(sort(unique(phosphosite_label)), collapse = ";"),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  
  arrange(desc(abs_log2FC)) %>%
  
  slice_head(n = 10) %>%
  
  select(
    Gene = gene_name,
    Phosphosite,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

mixed_treatment_top10_table

interaction_top10_slide_mixed <- mixed_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_norm_model %>%
      group_by(protein_id_imac) %>%
      summarise(
        n_sites = n_distinct(`ppSTY ID 123`),
        Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  select(
    all_of(qc_id_cols),
    n_sites,
    Phosphosites,
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  head(10) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    N_sites = n_sites,
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )

# Volcano plots — non-normalized mixed model
make_mixed_volcano <- function(results, effect_name) {
  
  volcano_data <- results %>%
    left_join(additive_gene_lookup, by = "protein_id_imac") %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant, gene_name, NA)
    )
  
  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(
      aes(label = label),
      max.overlaps = 15,
      size = 3
    ) +
    labs(
      title = paste0("Volcano Plot: Non-Normalized Mixed Model ", effect_name, " Effect"),
      x = "log2FC",
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal()
}

make_mixed_volcano(mixed_genotype_hits, "Genotype")
make_mixed_volcano(mixed_treatment_hits, "Treatment")
make_mixed_volcano(mixed_interaction_hits, "Interaction")

### FULL APPENDIX TABLES — NON-NORMALIZED MIXED MODEL ###

library(writexl)

# APPENDIX 8: Non-normalized mixed model — genotype effect (all 85 hits)
mixed_genotype_appendix <- mixed_genotype_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

mixed_genotype_appendix
write_xlsx(mixed_genotype_appendix,
           "Appendix8_mixed_model_genotype_all85hits.xlsx")

# APPENDIX 9: Non-normalized mixed model — treatment effect (all 1 hit)
mixed_treatment_appendix <- mixed_treatment_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

mixed_treatment_appendix
write_xlsx(mixed_treatment_appendix,
           "Appendix9_mixed_model_treatment_all1hit.xlsx")

# APPENDIX 10: Non-normalized mixed model — interaction effect (all 23 hits)
mixed_interaction_appendix <- mixed_interaction_hits %>%
  filter(FDR < 0.10) %>%
  left_join(additive_gene_lookup, by = "protein_id_imac") %>%
  left_join(additive_phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_name,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

mixed_interaction_appendix
write_xlsx(mixed_interaction_appendix,
           "Appendix10_mixed_model_interaction_all23hits.xlsx")


#Summary models
model_summary <- data.frame(
  Model = c("Phosphosite", "Protein additive", "Mixed model"),
  Genotype = c(41, 156, 130),
  Treatment = c(0, 5, 6),
  Interaction = c(0, 18, 43)
)

model_summary

#Compare overlap between models
interaction_protein_additive <- protein_interaction_hits %>%
  filter(FDR < 0.10) %>%
  pull(protein_id_imac)

interaction_mixed <- mixed_interaction_hits %>%
  filter(FDR < 0.10) %>%
  pull(protein_id_imac)

# overlap
length(intersect(interaction_protein_additive, interaction_mixed))

# unique to mixed
length(setdiff(interaction_mixed, interaction_protein_additive))

#Compare EIF2B5 across models
eif2b5_compare_models_all <- bind_rows(
  full_genotype_hits %>%
    filter(`MaxQuant Gene Names` == "Eif2b5") %>%
    mutate(Model = "Full phosphosite", Effect = "Genotype"),
  
  full_treatment_hits %>%
    filter(`MaxQuant Gene Names` == "Eif2b5") %>%
    mutate(Model = "Full phosphosite", Effect = "Treatment"),
  
  full_interaction_hits %>%
    filter(`MaxQuant Gene Names` == "Eif2b5") %>%
    mutate(Model = "Full phosphosite", Effect = "Interaction"),
  
  protein_genotype_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Protein additive", Effect = "Genotype"),
  
  protein_treatment_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Protein additive", Effect = "Treatment"),
  
  protein_interaction_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Protein additive", Effect = "Interaction"),
  
  mixed_genotype_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Mixed model", Effect = "Genotype"),
  
  mixed_treatment_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Mixed model", Effect = "Treatment"),
  
  mixed_interaction_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(gene_report == "Eif2b5") %>%
    mutate(Model = "Mixed model", Effect = "Interaction")
) %>%
  select(Model, Effect, estimate, fold_change, p.value, FDR) %>%
  mutate(
    estimate = round(estimate, 3),
    fold_change = round(fold_change, 3),
    p.value = signif(p.value, 3),
    FDR = signif(FDR, 3)
  )

eif2b5_compare_models_all

### Histogram of raw p values ###

# Extract raw p-values from additive model
pvals_genotype <- protein_genotype_hits$p.value
pvals_treatment <- protein_treatment_hits$p.value
pvals_interaction <- protein_interaction_hits$p.value

#Plot histogram (genotype)
ggplot(data.frame(p = pvals_genotype), aes(x = p)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Histogram of raw p-values (Genotype effect)",
    x = "p-value",
    y = "Count"
  )

#Plot histogram (treatment)
ggplot(data.frame(p = pvals_treatment), aes(x = p)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Histogram of raw p-values (Treatment effect)",
    x = "p-value",
    y = "Count"
  )

#Plot histogram (interaction)
ggplot(data.frame(p = pvals_interaction), aes(x = p)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Histogram of raw p-values (Interaction effect)",
    x = "p-value",
    y = "Count"
  )

### CHECKING RESIDUALS ###

# Extract residuals from protein additive model
residuals_all <- d_keep_clean %>%
  group_by(`MaxQuant Gene Names`) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_intensity, Genotype, Treatment, `ppSTY ID 123`) %>%
      filter(
        !is.na(log2_intensity),
        !is.na(Genotype),
        !is.na(Treatment),
        !is.na(`ppSTY ID 123`)
      ) %>%
      mutate(
        Genotype = droplevels(factor(Genotype)),
        Treatment = droplevels(factor(Treatment)),
        `ppSTY ID 123` = droplevels(factor(`ppSTY ID 123`))
      )
    
    # skip proteins that cannot support the additive model
    if (nlevels(dat$Genotype) < 2 ||
        nlevels(dat$Treatment) < 2 ||
        nlevels(dat$`ppSTY ID 123`) < 2) {
      return(tibble())
    }
    
    out <- tryCatch({
      model <- lm(log2_intensity ~ Genotype * Treatment + `ppSTY ID 123`, data = dat)
      tibble(residuals = resid(model))
    }, error = function(e) {
      tibble()
    })
    
    out
  }) %>%
  ungroup()

# Histogram of residuals
ggplot(residuals_all, aes(x = residuals)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Distribution of residuals",
    x = "Residual",
    y = "Count"
  )

# Density plot of residuals
ggplot(residuals_all, aes(x = residuals)) +
  geom_density() +
  labs(
    title = "Density of residuals",
    x = "Residual",
    y = "Density"
  )

# QQ plot of residuals
ggplot(residuals_all, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(
    title = "QQ plot of residuals"
  )

#Before and after count
n_distinct(d_keep$`ppSTY ID 123`)
n_distinct(d_keep_clean$`ppSTY ID 123`)
#Removed 543 redundant phosphosites

d_keep %>%
  filter(`MaxQuant Gene Names` == "Cpne5") %>%
  count(`ppSTY ID 123`)

#Cpne5 before and after
d_keep_clean %>%
  filter(`MaxQuant Gene Names` == "Cpne5") %>%
  count(`ppSTY ID 123`)
#Before 4 Cpne5 phosphosites. After 1 phosphosite

#Plot proteins to see if they support additive model and to see their interaction effect
plot_protein_sites_box_colored("Eif2b5")
plot_protein_sites_box_colored("Gsk3b")
plot_protein_sites_box_colored("Cpne5")
plot_protein_sites_box_colored("Birc6")
plot_protein_sites_box_colored("Srrm1")
plot_protein_sites_box_colored("Atxn2")

nrow(protein_genotype_hits %>% filter(FDR < 0.10))
nrow(protein_treatment_hits %>% filter(FDR < 0.10))
nrow(protein_interaction_hits %>% filter(FDR < 0.10)) 

protein_interaction_hits %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC))

# NA checks
sum(is.na(d_keep_norm$log2_protein))
sum(is.na(d_keep_norm$log2_phospho_norm))

d_keep_norm %>%
  select(
    sample,
    animal_id,
    Proteins,
    protein_id_imac,
    `Protein names`,
    protein_name_imac,
    `MaxQuant Gene Names`,
    gene_imac,
    Protein.Group,
    Protein.Names,
    protein_name_report,
    Genes,
    gene_report,
    log2_intensity,
    log2_protein,
    log2_phospho_norm
  ) %>%
  head(20)

# Summary of matching quality
d_keep_norm %>%
  summarise(
    n_total = n(),
    n_missing_protein = sum(is.na(log2_protein)),
    prop_missing_protein = mean(is.na(log2_protein))
  )

# How many phosphosite measurements could/could not be matched to protein abundance?
matching_summary <- d_keep_norm %>%
  summarise(
    total_phosphosite_measurements = n(),
    matched_with_protein_abundance = sum(!is.na(log2_protein)),
    without_protein_abundance = sum(is.na(log2_protein)),
    percent_without_protein_abundance = round(mean(is.na(log2_protein)) * 100, 1)
  )

matching_summary

# Check which genes still fail to match
d_keep_norm %>%
  filter(is.na(log2_protein)) %>%
  count(`MaxQuant Gene Names`, sort = TRUE) %>%
  head(20)

# Show unique unmatched gene names (not counts)
d_keep_norm %>%
  filter(is.na(log2_protein)) %>%
  distinct(`MaxQuant Gene Names`) %>%
  head(30)

nrow(d_keep_norm)
nrow(d_keep_norm_model)

# How many proteins do still have multiple phosphosites after even normalization?
site_counts_norm <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  summarise(
    n_sites = n_distinct(`ppSTY ID 123`),
    .groups = "drop"
  )

head(site_counts_norm)
table(site_counts_norm$n_sites)

# Normalized protein level additive model
full_model_protein_norm <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_phospho_norm, Genotype, Treatment, `ppSTY ID 123`) %>%
      filter(
        !is.na(log2_phospho_norm),
        !is.na(Genotype),
        !is.na(Treatment),
        !is.na(`ppSTY ID 123`)
      ) %>%
      mutate(
        Genotype = droplevels(factor(Genotype)),
        Treatment = droplevels(factor(Treatment)),
        `ppSTY ID 123` = droplevels(factor(`ppSTY ID 123`))
      )
    
    if (nlevels(dat$Genotype) < 2 ||
        nlevels(dat$Treatment) < 2 ||
        nlevels(dat$`ppSTY ID 123`) < 2) {
      return(tibble())
    }
    
    out <- tryCatch({
      broom::tidy(
        lm(log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`, data = dat)
      )
    }, error = function(e) {
      tibble()
    })
    
    out
  }) %>%
  ungroup()

# Look if model ran
head(full_model_protein_norm)
dim(full_model_protein_norm)
unique(full_model_protein_norm$term)

#Genotype effect
protein_norm_genotype_hits <- full_model_protein_norm %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

#Treatment effect
protein_norm_treatment_hits <- full_model_protein_norm %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

#Interaction effect
protein_norm_interaction_hits <- full_model_protein_norm %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  ) %>%
  arrange(desc(abs_log2FC))

#Count the number of significant hits
nrow(protein_norm_genotype_hits %>% filter(FDR < 0.10))
nrow(protein_norm_treatment_hits %>% filter(FDR < 0.10))
nrow(protein_norm_interaction_hits %>% filter(FDR < 0.10))

#Top 10 genotype hits after normalization
protein_norm_genotype_top10 <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_norm_model %>%
      group_by(protein_id_imac) %>%
      summarise(
        n_sites = n_distinct(`ppSTY ID 123`),
        Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(FDR) %>%
  head(10) %>%
  select(
    all_of(qc_id_cols),
    n_sites,
    Phosphosites,
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )

protein_norm_genotype_top10

protein_norm_genotype_top10_qc <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(FDR) %>%
  head(10) %>%
  select(
    all_of(qc_id_cols),
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  )

protein_norm_genotype_top10_qc

#Top 10 treatment hits after normalization
protein_norm_treatment_top10 <- protein_norm_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_norm_model %>%
      group_by(protein_id_imac) %>%
      summarise(
        n_sites = n_distinct(`ppSTY ID 123`),
        Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(FDR) %>%
  head(10) %>%
  select(
    all_of(qc_id_cols),
    n_sites,
    Phosphosites,
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )

protein_norm_treatment_top10

#Top 10 interaction hits after normalization
protein_norm_interaction_top10 <- protein_norm_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_norm_model %>%
      group_by(protein_id_imac) %>%
      summarise(
        n_sites = n_distinct(`ppSTY ID 123`),
        Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
        .groups = "drop"
      ),
    by = "protein_id_imac"
  ) %>%
  arrange(FDR) %>%
  head(10) %>%
  select(
    all_of(qc_id_cols),
    n_sites,
    Phosphosites,
    estimate,
    fold_change,
    p.value,
    FDR,
    abs_log2FC
  ) %>%
  mutate(
    estimate = round(estimate, 2),
    fold_change = round(fold_change, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p.value = signif(p.value, 2),
    FDR = signif(FDR, 2)
  ) %>%
  rename(
    log2FC = estimate,
    Fold_change = fold_change,
    Abs_log2FC = abs_log2FC
  )

protein_norm_interaction_top10

#Check EIF2B5 and GSK3B
protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Eif2b5", "Gsk3b")) %>%
  select(
    protein_id_imac,
    gene_report,
    estimate,
    p.value,
    FDR,
    fold_change,
    abs_log2FC
  )

protein_norm_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Eif2b5", "Gsk3b"))

protein_norm_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Eif2b5", "Gsk3b"))

#EIF2B5 
# Before normalization
protein_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5") %>%
  select(
    protein_id_imac,
    gene_report,
    estimate,
    p.value,
    FDR,
    fold_change,
    abs_log2FC
  )

# After normalization
protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5") %>%
  select(
    protein_id_imac,
    gene_report,
    estimate,
    p.value,
    FDR,
    fold_change,
    abs_log2FC
  )

ggplot(d_keep_norm_model, aes(x = log2_phospho_norm)) +
  geom_histogram(bins = 50) +
  labs(title = "Distribution of normalized phospho signal")

ggplot(d_keep_norm, aes(x = log2_protein, y = log2_intensity)) +
  geom_point(alpha = 0.2) +
  labs(
    title = "Phosphorylation vs protein abundance",
    x = "Log2 protein abundance",
    y = "Log2 phosphosite intensity"
  )

#Check how many unmatched
d_keep_norm %>%
  filter(is.na(log2_protein)) %>%
  summarise(
    n_unmatched = n(),
    n_missing_gene = sum(is.na(`MaxQuant Gene Names`) | `MaxQuant Gene Names` == ""),
    prop_missing_gene = mean(is.na(`MaxQuant Gene Names`) | `MaxQuant Gene Names` == "")
  )

d_keep_norm %>%
  filter(is.na(log2_protein)) %>%
  count(`MaxQuant Gene Names`, sort = TRUE) %>%
  head(20)

setdiff(
  unique(d_keep_norm$protein_id_imac),
  unique(protein_long_small$protein_id_report)
) %>% head(20)

protein_long_small %>%
  filter(grepl("Calm", gene_report)) %>%
  distinct(gene_report) %>%
  arrange(gene_report)

d_keep_norm %>%
  filter(is.na(log2_protein)) %>%
  filter(grepl(";", `MaxQuant Gene Names`)) %>%
  summarise(n_multi_gene = n())

d_keep_norm %>%
  filter(!is.na(log2_protein)) %>%
  summarise(
    n_matched = n(),
    prop_matched = n() / nrow(d_keep_norm)
  )

### DUPLICATE CHECKS FOR PHOSPHOSITE DATA ONLY ###
d_long_check <- pivot_longer(
  d_norm,
  cols = all_of(intensity_cols),
  names_to = "sample",
  values_to = "log2_intensity"
)

d_long_check <- merge(d_long_check, sample_info, by = "sample")

d_long_check <- d_long_check %>%
  mutate(
    phosphosite_label = paste0(`Amino acid`, `Positions within proteins`)
  )

d_long_check <- d_long_check %>%
  mutate(
    protein_id_imac = sub(";.*", "", trimws(Proteins))
  )

sum(duplicated(d_long_check[, c("protein_id_imac", "ppSTY ID 123", "sample")]))

site_profiles_check <- d_keep %>%
  group_by(protein_id_imac, `ppSTY ID 123`) %>%
  summarise(
    profile = paste(round(log2_intensity, 5), collapse = "_"),
    .groups = "drop"
  )

site_profiles_check %>%
  count(protein_id_imac, profile, sort = TRUE) %>%
  filter(n > 1) %>%
  head(20)

site_profiles_check <- d_keep %>%
  group_by(`MaxQuant Gene Names`, `ppSTY ID 123`) %>%
  summarise(
    profile = paste(round(log2_intensity, 5), collapse = "_"),
    .groups = "drop"
  )

site_profiles_check %>%
  count(`MaxQuant Gene Names`, profile, sort = TRUE) %>%
  filter(n > 1) %>%
  head(20)

# COMPARING MODELS #

#Pick 1 protein that has over 1 phosphosite
site_counts_norm %>%
  arrange(desc(n_sites)) %>%
  head(20)

gene_test <- "Map1b"

#Extract all phosphosites across samples
dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == gene_test)

n_distinct(dat$`ppSTY ID 123`)

#Additive model
model_simple <- lm(
  log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
  data = dat
)

summary(model_simple)

#Model where phosphosites are allowed to move seperately
model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

summary(model_complex)

anova(model_simple, model_complex)

#Test for EIF2B5
gene_test <- "Eif2b5"

dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == gene_test)

n_distinct(dat$`ppSTY ID 123`)

#Simple model for EIF2B5
gene_test <- "Eif2b5"

dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == gene_test)

model_simple <- lm(
  log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
  data = dat
)

summary(model_simple)

model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

summary(model_complex)

model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

summary(model_complex)

model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

summary(model_complex)

anova(model_simple, model_complex)

#Test for GSK3B
gene_test <- "Gsk3b"

dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == gene_test)

n_distinct(dat$`ppSTY ID 123`)

#Test for Srrm1
gene_test <- "Srrm1"  

dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == gene_test)

n_distinct(dat$`ppSTY ID 123`)

#Fit additive model
model_simple <- lm(
  log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
  data = dat
)

summary(model_simple)

#Fit complex model
model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

summary(model_complex)

anova(model_simple, model_complex)

# Calculate residual error per protein
residuals_per_protein <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  group_modify(~ {
    dat <- .
    
    if (n_distinct(dat$Genotype) < 2 ||
        n_distinct(dat$Treatment) < 2 ||
        n_distinct(dat$`ppSTY ID 123`) < 2) {
      return(tibble())
    }
    
    model <- lm(
      log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
      data = dat
    )
    
    tibble(
      residual_se = sigma(model)   # THIS is the key number
    )
  }) %>%
  ungroup()

#Find "bad" proteins
residuals_per_protein %>%
  arrange(desc(residual_se)) %>%
  head(10)

#Pick Ncam1
dat <- d_keep_norm_model %>%
  filter(`MaxQuant Gene Names` == "Ncam1")

#Fit to additive model
model_simple <- lm(
  log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
  data = dat
)

#Fit complex model
model_complex <- lm(
  log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
  data = dat
)

#Compare models
anova(model_simple, model_complex)

# Create phosphosite summary per protein
phospho_summary <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  summarise(
    Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
    .groups = "drop"
  )

### SYSTEMATIC ANOVA COMPARISON — ADDITIVE VS PHOSPHOSITE-LEVEL MODEL — ALL PROTEINS ###

# Run for all proteins with 2+ phosphosites in normalized data
anova_comparison_results <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  filter(n_distinct(`ppSTY ID 123`) >= 2) %>%
  group_modify(~ {
    dat <- .x %>%
      filter(
        !is.na(log2_phospho_norm),
        !is.na(Genotype),
        !is.na(Treatment),
        !is.na(`ppSTY ID 123`)
      ) %>%
      mutate(
        Genotype       = droplevels(factor(Genotype)),
        Treatment      = droplevels(factor(Treatment)),
        `ppSTY ID 123` = droplevels(factor(`ppSTY ID 123`))
      )
    
    # Need at least 2 genotypes, 2 treatments, 2 phosphosites
    if (n_distinct(dat$Genotype)       < 2 ||
        n_distinct(dat$Treatment)      < 2 ||
        n_distinct(dat$`ppSTY ID 123`) < 2) {
      return(tibble())
    }
    
    tryCatch({
      model_additive <- lm(
        log2_phospho_norm ~ Genotype * Treatment + `ppSTY ID 123`,
        data = dat
      )
      
      model_phosphosite_level <- lm(
        log2_phospho_norm ~ Genotype * Treatment * `ppSTY ID 123`,
        data = dat
      )
      
      anova_result <- anova(model_additive, model_phosphosite_level)
      
      tibble(
        n_sites              = n_distinct(dat$`ppSTY ID 123`),
        p_anova              = anova_result$`Pr(>F)`[2],
        RSS_additive         = anova_result$RSS[1],
        RSS_phosphosite_level = anova_result$RSS[2]
      )
    }, error = function(e) {
      tibble()
    })
  }) %>%
  ungroup()

# Join gene names
anova_comparison_results <- anova_comparison_results %>%
  left_join(protein_meta_lookup, by = "protein_id_imac")

# Summary: how many proteins favour additive vs phosphosite-level model?
anova_summary <- anova_comparison_results %>%
  filter(!is.na(p_anova)) %>%
  summarise(
    n_proteins_tested               = n(),
    n_additive_not_rejected         = sum(p_anova >= 0.05),
    n_phosphosite_level_preferred   = sum(p_anova < 0.05),
    prop_additive                   = round(mean(p_anova >= 0.05) * 100, 1)
  )

anova_summary

# Histogram of ANOVA p-values across all proteins
ggplot(anova_comparison_results, aes(x = p_anova)) +
  geom_histogram(bins = 40, fill = "steelblue", color = "white") +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "red") +
  labs(
    title = "ANOVA comparison: additive vs phosphosite-level model",
    subtitle = "Red line = p = 0.05 threshold",
    x = "p-value (additive vs phosphosite-level model)",
    y = "Number of proteins"
  ) +
  theme_minimal()

# Which proteins significantly prefer the phosphosite-level model?
proteins_preferring_phosphosite_level <- anova_comparison_results %>%
  filter(p_anova < 0.05) %>%
  arrange(p_anova) %>%
  select(protein_id_imac, gene_report, n_sites, p_anova)

proteins_preferring_phosphosite_level

# Check overlap between 50 proteins preferring phosphosite-level model and 23 significant normalized additive model genotype hits

sig_genotype_proteins <- protein_norm_genotype_hits %>%
  filter(FDR < 0.10) %>%
  pull(protein_id_imac)

phosphosite_preferred_proteins <- proteins_preferring_phosphosite_level %>%
  pull(protein_id_imac)

# Overlap
overlap_hits <- intersect(sig_genotype_proteins, phosphosite_preferred_proteins)
length(overlap_hits)

# Which ones overlap?
anova_comparison_results %>%
  filter(protein_id_imac %in% overlap_hits) %>%
  select(protein_id_imac, gene_report, n_sites, p_anova) %>%
  arrange(p_anova)

### CANDIDATE PROTEIN ANALYSIS — Ser9 (GSK3β) and Ser540 (eIF2Bε) ONLY ###

# Step 1: get the normalized model statistics at protein level
candidate_protein_stats <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Eif2b5", "Gsk3b")) %>%
  select(
    gene_report,
    protein_id_imac,
    log2FC = estimate,
    fold_change,
    p_value = p.value,
    FDR
  )

# Step 2: get the specific phosphosite for each candidate
# GSK3β Ser9 and eIF2Bε Ser540 — pulled directly from normalized data
candidate_phosphosite_data <- d_keep_norm_model %>%
  filter(
    (gene_report == "Gsk3b"  & phosphosite_label == "S9") |
      (gene_report == "Eif2b5" & phosphosite_label == "S540")
  ) %>%
  distinct(gene_report, phosphosite_label)

# Step 3: build the clean candidate table
candidate_protein_table <- candidate_protein_stats %>%
  left_join(candidate_phosphosite_data, by = "gene_report") %>%
  mutate(
    Gene        = case_when(
      gene_report == "Gsk3b"  ~ "GSK3β",
      gene_report == "Eif2b5" ~ "eIF2Bε"
    ),
    Phosphosite = phosphosite_label,
    log2FC      = round(log2FC, 2),
    FC          = round(fold_change, 2),
    p_value     = signif(p_value, 2),
    FDR         = signif(FDR, 2)
  ) %>%
  select(Gene, Phosphosite, log2FC, FC, p_value, FDR)

candidate_protein_table

# Candidate proteins: GSK3B, EIF2B5, AKT1
candidate_table <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>% 
  filter(gene_report %in% c("Eif2b5", "Gsk3b", "Akt1")) %>%
  select(
    Gene = gene_report,
    Phosphosites,
    log2FC = estimate,
    Fold_change = fold_change,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    Fold_change = round(Fold_change, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2),
    Significant = ifelse(FDR < 0.10, "Yes", "No")
  )

candidate_table

#All 23 genotype hits after normalization - ADDITIVE MODEL
genotype_hits_ranked <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  select(
    Protein_ID = protein_id_imac,
    Gene = gene_report,
    log2FC = estimate,
    Fold_change = fold_change,
    p_value = p.value,
    FDR,
    Abs_log2FC = abs_log2FC
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    Fold_change = round(Fold_change, 2),
    Abs_log2FC = round(Abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

genotype_hits_ranked

# Install once if needed
install.packages("writexl")

library(writexl)

# Export genotype-significant normalized additive model hits
write_xlsx(
  genotype_hits_ranked,
  "genotype_significant_hits_normalized_additive_model.xlsx"
)

#Get list of 23 genotype hits genes after normalization (Additive Model)
genes <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  pull(gene_report) %>%
  unique()

genes

#23 genotype hits after normalization clean list (additive model)
cat(genes, sep = "\n")

#Check if normalized genotype hits have EIF2B5 and GSK3B
protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Eif2b5", "Gsk3b"))

#Top 5 normalized genotype hits
protein_norm_genotype_hits %>%
  arrange(desc(abs_log2FC)) %>%
  head(5)

#Effect of phosphorylation on significant phosphorylation hits - clean table
hit_summary <- data.frame(
  Effect = c("Genotype", "Treatment", "Interaction"),
  Before_norm = c(
    nrow(protein_genotype_hits %>% filter(FDR < 0.10)),
    nrow(protein_treatment_hits %>% filter(FDR < 0.10)),
    nrow(protein_interaction_hits %>% filter(FDR < 0.10))
  ),
  After_norm = c(
    nrow(protein_norm_genotype_hits %>% filter(FDR < 0.10)),
    nrow(protein_norm_treatment_hits %>% filter(FDR < 0.10)),
    nrow(protein_norm_interaction_hits %>% filter(FDR < 0.10))
  )
)

hit_summary

# BOXPLOTS (FINAL RESULTS) #

plot_protein_sites_box_corrected <- function(gene_name) {
  d_keep_norm_model %>%
    filter(gene_report == gene_name, !is.na(log2_phospho_norm)) %>%
    ggplot(aes(x = Group, y = log2_phospho_norm)) +
    geom_boxplot(outlier.shape = NA, fill = "lightgrey", alpha = 0.5) +
    geom_jitter(aes(color = phosphosite_label),
                width = 0.15, size = 3, alpha = 0.9) +
    labs(
      title = paste0(gene_name, " (protein-corrected)"),
      x = "Group",
      y = "Log2 phospho (corrected)"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Run plots
plot_protein_sites_box_corrected("Eif2b5")
plot_protein_sites_box_corrected("Gsk3b")
plot_protein_sites_box_corrected("Srrm1")

n_distinct(d_long$`ppSTY ID 123`)
n_distinct(d_keep$`ppSTY ID 123`)
n_distinct(d_keep_clean$`ppSTY ID 123`)

# Treatment and interaction effects after protein normalization
treatment_interaction_slide <- bind_rows(
  protein_norm_interaction_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(FDR < 0.10) %>%
    mutate(Effect = "Interaction"),
  
  protein_norm_treatment_hits %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(FDR < 0.10) %>%
    mutate(Effect = "Treatment")
) %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  arrange(Effect, FDR) %>%
  select(
    Effect,
    Gene = gene_report,
    Phosphosites,
    log2FC = estimate,
    Fold_change = fold_change,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    Fold_change = round(Fold_change, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

treatment_interaction_slide

### VOLCANO PLOTS — NORMALIZED ADDITIVE MODEL ###
install.packages("ggrepel")
library(ggrepel)

### IMPROVED NORMALIZED ADDITIVE MODEL VOLCANO FUNCTION ###

make_volcano <- function(results, effect_name, comparison_label) {
  
  volcano_data <- results %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    filter(!is.na(p.value), !is.na(FDR)) %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(
        significant,
        gene_report,
        NA
      )
    )
  
  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(
      aes(color = significant),
      alpha = 0.7,
      size = 2
    ) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(
      aes(label = label),
      max.overlaps = 15,
      size = 3
    ) +
    labs(
      title = paste0("Volcano Plot: Normalized Additive Model ", effect_name),
      x = comparison_label,
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal(base_size = 14)
}


# GENOTYPE EFFECT
make_volcano(
  protein_norm_genotype_hits,
  "Genotype effect",
  "log2FC VWM vs WT"
)

# TREATMENT EFFECT
make_volcano(
  protein_norm_treatment_hits,
  "Trazodone effect",
  "log2FC Trazodone vs Placebo"
)

# INTERACTION EFFECT
make_volcano(
  protein_norm_interaction_hits,
  "Interaction effect",
  "Interaction log2FC"
)


### FULL APPENDIX TABLES — NORMALIZED ADDITIVE MODEL ###

library(writexl)

# APPENDIX 11: Normalized additive model — genotype effect (all 23 hits)
norm_additive_genotype_appendix <- protein_norm_genotype_hits %>%
  filter(FDR < 0.10) %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_report,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

norm_additive_genotype_appendix
write_xlsx(norm_additive_genotype_appendix,
           "Appendix11_norm_additive_model_genotype_all23hits.xlsx")

# APPENDIX 12: Normalized additive model — treatment effect (1 hit: NEFH)
norm_additive_treatment_appendix <- protein_norm_treatment_hits %>%
  filter(FDR < 0.10) %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_report,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

norm_additive_treatment_appendix
write_xlsx(norm_additive_treatment_appendix,
           "Appendix12_norm_additive_model_treatment_all1hit.xlsx")

# APPENDIX 13: Normalized additive model — interaction effect (1 hit: NEFH)
norm_additive_interaction_appendix <- protein_norm_interaction_hits %>%
  filter(FDR < 0.10) %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_report,
    Phosphosites,
    log2FC,
    FC,
    p_value,
    FDR
  )

norm_additive_interaction_appendix
write_xlsx(norm_additive_interaction_appendix,
           "Appendix13_norm_additive_model_interaction_all1hit.xlsx")

# Verify counts match thesis text
cat("Normalized additive genotype hits:", 
    nrow(norm_additive_genotype_appendix), "\n")
cat("Normalized additive treatment hits:", 
    nrow(norm_additive_treatment_appendix), "\n")
cat("Normalized additive interaction hits:", 
    nrow(norm_additive_interaction_appendix), "\n")

### PLOTS TO COMPARE TO INTRO ###
### PLOTS TO COMPARE TO INTRO — GSK3B S9 ONLY ###

library(ggplot2)
library(dplyr)

# First check exact Gsk3b phosphosite labels
d_keep_norm_model %>%
  filter(gene_report == "Gsk3b") %>%
  distinct(gene_report, phosphosite_label, `ppSTY ID 123`)

# Extract GSK3β normalized additive model statistics
gsk3b_result <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Gsk3b") %>%
  select(estimate, fold_change, p.value, FDR)

gsk3b_subtitle <- paste0(
  "Genotype effect: log2FC = ",
  round(gsk3b_result$estimate, 2),
  ", p = ",
  signif(gsk3b_result$p.value, 2),
  ", FDR = ",
  signif(gsk3b_result$FDR, 2)
)

# Plot only Gsk3b Ser9
plot_gsk3b_s9 <- d_keep_norm_model %>%
  filter(
    gene_report == "Gsk3b",
    phosphosite_label == "S9",
    !is.na(log2_phospho_norm)
  ) %>%
  mutate(
    Group = factor(
      Group,
      levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone"),
      labels = c("WT\nplc", "WT\nTZ", "VWM\nplc", "VWM\nTZ")
    )
  ) %>%
  ggplot(aes(x = Group, y = log2_phospho_norm)) +
  geom_jitter(
    aes(shape = Genotype, color = Treatment),
    width = 0.08,
    size = 3,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.4,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.4,
    color = "black"
  ) +
  labs(
    title = "p-GSK3β(Ser9)/GSK3β",
    subtitle = gsk3b_subtitle,
    x = "",
    y = "rel. phosphorylation"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(size = 12),
    legend.position = "none"
  )

plot_gsk3b_s9

#Checking if the graph I made is correct
d_keep_norm_model %>%
  filter(
    gene_report == "Gsk3b",
    phosphosite_label == "S9"
  ) %>%
  count(Group)

#Check if samples were missing before normalization. 
d_keep_clean %>%
  filter(`MaxQuant Gene Names` == "Gsk3b") %>%
  count(phosphosite_label, Group)

#Finding which samples went missing
d_keep_clean %>%
  filter(
    `MaxQuant Gene Names` == "Gsk3b",
    phosphosite_label == "S9"
  ) %>%
  select(sample, Group) %>%
  mutate(stage = "before_norm")

d_keep_norm_model %>%
  filter(
    gene_report == "Gsk3b",
    phosphosite_label == "S9"
  ) %>%
  select(sample, Group) %>%
  mutate(stage = "after_norm")

#Check why the 2 samples disappeared
d_keep_norm %>%
  filter(
    phosphosite_label == "S9",
    sample %in% c(
      "Log2 intensity (S011) IMAC_WT_Placebo_(905532)",
      "Log2 intensity (S015) IMAC_VWM_Placebo_(916825)"
    )
  ) %>%
  select(
    sample,
    animal_id,
    protein_id_imac,
    gene_imac,
    log2_intensity,
    log2_protein,
    log2_phospho_norm
  )

### NORMALIZED MIXED MODEL ###

library(lme4)
library(lmerTest)
library(broom.mixed)
library(ggrepel)

# Keep only proteins with at least 4 phosphosites after normalization
mixed_model_genes_norm <- d_keep_norm_model %>%
  group_by(protein_id_imac) %>%
  summarise(n_sites = n_distinct(`ppSTY ID 123`), .groups = "drop") %>%
  filter(n_sites >= 4) %>%
  pull(protein_id_imac)

mixed_model_results_norm <- suppressWarnings(
  d_keep_norm_model %>%
    filter(protein_id_imac %in% mixed_model_genes_norm) %>%
    group_by(protein_id_imac) %>%
    group_modify(~ {
      dat <- .x %>% droplevels()
      
      if (n_distinct(dat$Genotype) < 2 || n_distinct(dat$Treatment) < 2) {
        return(tibble())
      }
      
      model <- lmer(
        log2_phospho_norm ~ Genotype * Treatment + (1 | `ppSTY ID 123`),
        data = dat,
        REML = FALSE
      )
      
      broom.mixed::tidy(model, effects = "fixed")
    }) %>%
    ungroup()
)

# Separate effects
mixed_norm_genotype_hits <- mixed_model_results_norm %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

mixed_norm_treatment_hits <- mixed_model_results_norm %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

mixed_norm_interaction_hits <- mixed_model_results_norm %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

make_mixed_norm_volcano <- function(results, effect_name) {
  
  volcano_data <- results %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant, gene_report, NA)
    )
  
  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_text_repel(
      aes(label = label),
      size = 3,
      max.overlaps = 20
    ) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
      title = paste0("Volcano Plot: Normalized Mixed Model ", effect_name, " Effect"),
      x = "log2FC",
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal()
}

make_mixed_norm_volcano(mixed_norm_genotype_hits, "Genotype")
make_mixed_norm_volcano(mixed_norm_treatment_hits, "Treatment")
make_mixed_norm_volcano(mixed_norm_interaction_hits, "Interaction")

### MODEL 3: NORMALIZED FULL PHOSPHOSITE-LEVEL MODEL ###

# Ensure d_keep_norm_model exists - if not, create it from d_keep_norm
if (!exists("d_keep_norm_model")) {
  if (!exists("d_keep_norm")) {
    stop("Please run the normalization section (lines 812-879) first to create d_keep_norm and d_keep_norm_model")
  }
  d_keep_norm_model <- d_keep_norm %>%
    filter(!is.na(log2_phospho_norm))
}

# Ensure protein_meta_lookup exists
if (!exists("protein_meta_lookup")) {
  protein_meta_lookup <- d_keep_norm_model %>%
    group_by(protein_id_imac) %>%
    summarise(
      protein_group_report = first(Protein.Group),
      gene_imac = first(gene_imac),
      gene_report = first(gene_report),
      protein_name_imac = first(protein_name_imac),
      protein_name_report = first(protein_name_report),
      .groups = "drop"
    )
}

full_fits_norm <- d_keep_norm_model %>%
  group_by(gene_report, `ppSTY ID 123`) %>%
  group_modify(~ {
    dat <- .x %>%
      select(log2_phospho_norm, Genotype, Treatment) %>%
      filter(
        !is.na(log2_phospho_norm),
        !is.na(Genotype),
        !is.na(Treatment)
      ) %>%
      mutate(
        Genotype = droplevels(factor(Genotype)),
        Treatment = droplevels(factor(Treatment))
      )
    
    if (nlevels(dat$Genotype) < 2 || nlevels(dat$Treatment) < 2) {
      return(tibble())
    }
    
    tryCatch({
      broom::tidy(lm(log2_phospho_norm ~ Genotype * Treatment, data = dat))
    }, error = function(e) {
      tibble()
    })
  }) %>%
  ungroup()

# Separate effects
full_norm_genotype_hits <- full_fits_norm %>%
  filter(term == "GenotypeVWM") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

full_norm_treatment_hits <- full_fits_norm %>%
  filter(term == "TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

full_norm_interaction_hits <- full_fits_norm %>%
  filter(term == "GenotypeVWM:TreatmentTrazodone") %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    fold_change = 2^estimate,
    abs_log2FC = abs(estimate)
  )

# Count significant hits — normalized phosphosite-level model
nrow(full_norm_genotype_hits %>% filter(FDR < 0.10))
nrow(full_norm_treatment_hits %>% filter(FDR < 0.10))
nrow(full_norm_interaction_hits %>% filter(FDR < 0.10))

### APPENDIX: Normalized phosphosite-level model — genotype effect (7 hits) ###

norm_phosphosite_genotype_appendix <- full_norm_genotype_hits %>%
  filter(FDR < 0.10) %>%
  left_join(
    d_keep_norm_model %>%
      distinct(gene_report, `ppSTY ID 123`, phosphosite_label),
    by = c("gene_report", "ppSTY ID 123")
  ) %>%
  arrange(desc(abs_log2FC)) %>%
  mutate(
    log2FC  = round(estimate, 2),
    FC      = round(fold_change, 2),
    p_value = signif(p.value, 2),
    FDR     = signif(FDR, 2)
  ) %>%
  select(
    Gene        = gene_report,
    Phosphosite = phosphosite_label,
    log2FC,
    FC,
    p_value,
    FDR
  )

norm_phosphosite_genotype_appendix

library(writexl)
write_xlsx(norm_phosphosite_genotype_appendix,
           "Appendix_norm_phosphosite_model_genotype_7hits.xlsx")

library(ggrepel)

make_full_norm_volcano <- function(results, effect_name) {
  
  volcano_data <- results %>%
    filter(!is.na(p.value), !is.na(estimate)) %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant & !is.na(gene_report),
                     gene_report,
                     "")
    )
  
  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_text_repel(
      aes(label = label),
      size = 3,
      max.overlaps = 20
    ) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
      title = paste0("Volcano Plot: ", effect_name),
      x = "log2FC",
      y = "-log10(p-value)"
    ) +
    theme_minimal()
}

make_full_norm_volcano(full_norm_genotype_hits, "Genotype")
make_full_norm_volcano(full_norm_treatment_hits, "Treatment")
make_full_norm_volcano(full_norm_interaction_hits, "Interaction")

### MODEL 4: ADDITIVE MODEL VOLCANO PLOTS (NORMALIZED AND NOT NORMALIZED) ###

library(ggrepel)
library(gridExtra)

# Volcano function for non normalized additive model (Model 4)
make_additive_volcano_v2 <- function(results, effect_name, normalized = FALSE) {

  volcano_data <- results %>%
    left_join(additive_gene_lookup, by = "protein_id_imac") %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant, gene_name, NA)
    )

  norm_label <- ifelse(normalized, "Normalized", "Not Normalized")

  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(
      aes(label = label),
      max.overlaps = 15,
      size = 3
    ) +
    labs(
      title = paste0("Model 4 ", norm_label, ": ", effect_name, " Effect"),
      x = "log2FC",
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal()
}

# Volcano function for normalized additive model (Model 4)
make_additive_norm_volcano <- function(results, effect_name) {

  volcano_data <- results %>%
    left_join(protein_meta_lookup, by = "protein_id_imac") %>%
    mutate(
      neg_log10_p = -log10(p.value),
      significant = FDR < 0.10,
      label = ifelse(significant, gene_report, NA)
    )

  ggplot(volcano_data, aes(x = estimate, y = neg_log10_p)) +
    geom_point(aes(color = significant), alpha = 0.7, size = 2) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_text_repel(
      aes(label = label),
      max.overlaps = 15,
      size = 3
    ) +
    labs(
      title = paste0("Model 4 Normalized: ", effect_name, " Effect"),
      x = "log2FC",
      y = "-log10(p-value)",
      color = "FDR < 0.10"
    ) +
    theme_minimal()
}

# Model 4 Not Normalized Volcano Plots (Genotype)
model4_not_norm_genotype <- make_additive_volcano_v2(protein_genotype_hits, "Genotype", normalized = FALSE)
model4_not_norm_genotype

# Model 4 Normalized Volcano Plots (Genotype)
model4_norm_genotype <- make_additive_norm_volcano(protein_norm_genotype_hits, "Genotype")
model4_norm_genotype

# Side by side comparison for slide 20
grid.arrange(model4_not_norm_genotype, model4_norm_genotype, ncol = 2)

### MODEL 4: TOP 10 GENOTYPE HITS TABLE (NORMALIZED) ###
### Columns: Gene, Phosphosite, FDR (ranked), log2FC, p_value ###

# Create phosphosite summary if not exists
if (!exists("phospho_summary")) {
  phospho_summary <- d_keep_norm_model %>%
    group_by(protein_id_imac) %>%
    summarise(
      Phosphosites = paste(sort(unique(phosphosite_label)), collapse = ", "),
      .groups = "drop"
    )
}

# Model 4 Normalized Top 10 Genotype Hits - ranked by FDR
model4_norm_genotype_top10_table <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(FDR) %>%
  head(10) %>%
  select(
    Gene = gene_report,
    Phosphosite = Phosphosites,
    FDR,
    log2FC = estimate,
    p_value = p.value
  ) %>%
  mutate(
    FDR = signif(FDR, 3),
    log2FC = round(log2FC, 2),
    p_value = signif(p_value, 3)
  )

model4_norm_genotype_top10_table

# Print formatted table
print("Model 4 Normalized Additive Model - Top 10 Genotype Hits (Ranked by FDR)")
print(model4_norm_genotype_top10_table)

### SLIDE 12: MODEL 2 (MIXED EFFECTS) vs MODEL 3 (PHOSPHOSITE-LEVEL) COMPARISON ###
### Side-by-side volcano plots for normalized data ###

library(gridExtra)

# Model 3: Normalized Phosphosite-Level Genotype Effect
model3_norm_volcano <- make_full_norm_volcano(full_norm_genotype_hits, "Normalized Phosphosite-Level Genotype Effect")

# Model 2: Normalized Mixed Model Genotype Effect
model2_norm_volcano <- make_mixed_norm_volcano(mixed_norm_genotype_hits, "Genotype")

# Side by side comparison for slide 12
grid.arrange(model3_norm_volcano, model2_norm_volcano, ncol = 2)

# Also create them separately for flexibility
model3_norm_volcano
model2_norm_volcano

# Top 10 normalized additive model genotype hits
# Same format as previous slide table

model4_norm_table <- protein_norm_genotype_hits %>%
  
  left_join(protein_meta_lookup,
            by = "protein_id_imac") %>%
  
  left_join(phospho_summary,
            by = "protein_id_imac") %>%
  
  filter(FDR < 0.10) %>%
  
  arrange(desc(abs_log2FC)) %>%
  
  slice_head(n = 10) %>%
  
  select(
    Gene = gene_report,
    Phosphosite = Phosphosites,
    Fold_change = fold_change,
    log2FC = estimate,
    p_value = p.value
  ) %>%
  
  mutate(
    Fold_change = round(Fold_change, 2),
    log2FC = round(log2FC, 2),
    p_value = signif(p_value, 2)
  )

model4_norm_table

#Candidate pathway phosphosites GSK3B S9 EIF2BE AKT3 S473
candidate_pathway_table <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report %in% c("Gsk3b", "Eif2b5", "Akt3")) %>%
  mutate(
    Phosphosite = case_when(
      gene_report == "Gsk3b" ~ "S9",
      gene_report == "Eif2b5" ~ "S540",
      gene_report == "Akt3" ~ "S473"
    )
  ) %>%
  select(
    Gene = gene_report,
    Phosphosite,
    log2FC = estimate,
    Fold_change = fold_change,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    Fold_change = round(Fold_change, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

candidate_pathway_table

# Function to plot phosphosite behavior for one protein
plot_additive_support <- function(gene_name) {
  d_keep_norm_model %>%
    filter(gene_report == gene_name, !is.na(log2_phospho_norm)) %>%
    ggplot(aes(x = Group, y = log2_phospho_norm)) +
    geom_boxplot(
      outlier.shape = NA,
      fill = "lightgrey",
      alpha = 0.5
    ) +
    geom_jitter(
      aes(color = phosphosite_label),
      width = 0.15,
      size = 3,
      alpha = 0.9
    ) +
    labs(
      title = paste0(gene_name, ": phosphosite behavior across groups"),
      x = "Group",
      y = "log2 phospho / protein",
      color = "Phosphosite"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
}

# Check candidate proteins
plot_additive_support("Cdk17")
plot_additive_support("Nefh")
plot_additive_support("Birc6")

### NEFH — improved visualization with phosphosite colors and significance bars ###

# Install once if needed
install.packages("ggpubr")

library(ggplot2)
library(dplyr)
library(ggpubr)

plot_nefh_improved <- d_keep_norm_model %>%
  
  filter(
    gene_report == "Nefh",
    !is.na(log2_phospho_norm)
  ) %>%
  
  mutate(
    Group = factor(
      Group,
      levels = c(
        "WT_Placebo",
        "WT_Trazodone",
        "VWM_Placebo",
        "VWM_Trazodone"
      ),
      labels = c(
        "WT\nplc",
        "WT\nTZ",
        "VWM\nplc",
        "VWM\nTZ"
      )
    )
  ) %>%
  
  ggplot(aes(x = Group, y = log2_phospho_norm)) +
  
  # individual phosphosite measurements
  geom_jitter(
    aes(
      color = phosphosite_label,
      shape = Genotype
    ),
    width = 0.15,
    size = 2.5,
    alpha = 0.8
  ) +
  
  # mean bar
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.5,
    color = "black"
  ) +
  
  # SEM bars
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.5,
    color = "black"
  ) +
  
  # significance comparisons
  stat_compare_means(
    comparisons = list(
      c("WT\nplc", "WT\nTZ"),
      c("VWM\nplc", "VWM\nTZ"),
      c("WT\nplc", "VWM\nplc"),
      c("WT\nTZ", "VWM\nTZ")
    ),
    method = "wilcox.test",
    label = "p.signif",
    size = 5
  ) +
  
  labs(
    title = "p-NEFH/NEFH",
    x = "",
    y = "log2 phospho / protein",
    color = "Phosphosite",
    shape = "Genotype"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    
    axis.text.x = element_text(
      size = 12
    ),
    
    legend.position = "right"
  )

plot_nefh_improved

### EIF2B5 S540 — scaled 0–1 plot ###

plot_eif2b5_s540_scaled <- d_keep_norm_model %>%
  filter(
    gene_report == "Eif2b5",
    phosphosite_label == "S540",
    !is.na(log2_phospho_norm)
  ) %>%
  mutate(
    rel_phospho =
      (log2_phospho_norm - min(log2_phospho_norm)) /
      (max(log2_phospho_norm) - min(log2_phospho_norm)),
    
    Group = factor(
      Group,
      levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone"),
      labels = c("WT\nplc", "WT\nTZ", "VWM\nplc", "VWM\nTZ")
    )
  ) %>%
  ggplot(aes(x = Group, y = rel_phospho)) +
  geom_jitter(
    aes(shape = Genotype, color = Treatment),
    width = 0.08,
    size = 3,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.4,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.4,
    color = "black"
  ) +
  labs(
    title = "p-EIF2Bε(Ser540)/EIF2Bε",
    x = "",
    y = "relative normalized signal"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "none"
  )

plot_eif2b5_s540_scaled

# Normalized additive model: top 10 genotype hits
protein_norm_genotype_top10_table <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_report,
    Phosphosite = Phosphosites,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_norm_genotype_top10_table

# Normalized additive model: top 10 treatment hits
protein_norm_treatment_top10_table <- protein_norm_treatment_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_report,
    Phosphosite = Phosphosites,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_norm_treatment_top10_table

# Normalized additive model: top 10 interaction hits
protein_norm_interaction_top10_table <- protein_norm_interaction_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  left_join(phospho_summary, by = "protein_id_imac") %>%
  filter(FDR < 0.10) %>%
  arrange(desc(abs_log2FC)) %>%
  slice_head(n = 10) %>%
  select(
    Gene = gene_report,
    Phosphosite = Phosphosites,
    log2FC = estimate,
    abs_log2FC,
    p_value = p.value,
    FDR
  ) %>%
  mutate(
    log2FC = round(log2FC, 2),
    abs_log2FC = round(abs_log2FC, 2),
    p_value = signif(p_value, 2),
    FDR = signif(FDR, 2)
  )

protein_norm_interaction_top10_table

### FINAL NEFH PLOT — only significant bar, y-axis starts at 0 ###

library(ggplot2)
library(dplyr)
library(ggpubr)

plot_nefh_final <- d_keep_norm_model %>%
  filter(
    gene_report == "Nefh",
    !is.na(log2_phospho_norm)
  ) %>%
  mutate(
    phospho_protein_ratio = 2^log2_phospho_norm,
    
    Group = factor(
      Group,
      levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone"),
      labels = c("WT plc", "WT TZ", "VWM plc", "VWM TZ")
    )
  ) %>%
  ggplot(aes(x = Group, y = phospho_protein_ratio)) +
  
  geom_jitter(
    aes(color = phosphosite_label, shape = Genotype),
    width = 0.15,
    size = 2.5,
    alpha = 0.8
  ) +
  
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.5,
    color = "black"
  ) +
  
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.5,
    color = "black"
  ) +
  
  stat_compare_means(
    comparisons = list(c("WT plc", "WT TZ")),
    method = "wilcox.test",
    label = "p.signif",
    size = 6,
    tip.length = 0.02,
    label.y = 1500
  ) +
  
  scale_y_continuous(
    limits = c(0, 1700),
    expand = expansion(mult = c(0, 0.03))
  ) +
  
  labs(
    title = "NEFH phosphosite/protein ratios across groups",
    x = "",
    y = "phosphorylation / protein signal intensity",
    color = "Phosphosite",
    shape = "Genotype"
  ) +
  
  guides(shape = "none") +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "right"
  )

plot_nefh_final

### FINAL EIF2B5 S540 PLOT — non-log scale with genotype significance ###

library(ggplot2)
library(dplyr)
library(ggpubr)

# Check EIF2B5 result in normalized additive model
eif2b5_result <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5") %>%
  select(gene_report, estimate, fold_change, p.value, FDR)

eif2b5_result

# Create significance label only if significant
eif2b5_sig_label <- ifelse(
  eif2b5_result$FDR < 0.001, "***",
  ifelse(eif2b5_result$FDR < 0.01, "**",
         ifelse(eif2b5_result$FDR < 0.10, "*", NA))
)

# Data for plot
eif2b5_plot_data <- d_keep_norm_model %>%
  filter(
    gene_report == "Eif2b5",
    phosphosite_label == "S540",
    !is.na(log2_phospho_norm)
  ) %>%
  mutate(
    phospho_protein_ratio = 2^log2_phospho_norm,
    Group = factor(
      Group,
      levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone"),
      labels = c("WT plc", "WT TZ", "VWM plc", "VWM TZ")
    )
  )

# Manual significance bar for genotype effect at baseline/placebo
eif2b5_sig_bar <- data.frame(
  group1 = "WT plc",
  group2 = "VWM plc",
  y.position = max(eif2b5_plot_data$phospho_protein_ratio, na.rm = TRUE) * 1.12,
  label = eif2b5_sig_label
)

# Final plot
plot_eif2b5_s540_final <- ggplot(
  eif2b5_plot_data,
  aes(x = Group, y = phospho_protein_ratio)
) +
  geom_jitter(
    aes(shape = Genotype, color = Treatment),
    width = 0.08,
    size = 3,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.5,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.5,
    color = "black"
  ) +
  stat_pvalue_manual(
    eif2b5_sig_bar,
    label = "label",
    tip.length = 0.02,
    size = 6
  ) +
  scale_y_continuous(
    limits = c(0, max(eif2b5_plot_data$phospho_protein_ratio, na.rm = TRUE) * 1.25),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    title = "p-EIF2Bε(Ser540)/EIF2Bε",
    x = "",
    y = "phosphorylation / protein signal intensity"
  ) +
  guides(shape = "none", color = "none") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 12)
  )

plot_eif2b5_s540_final

# Check exact EIF2B5 genotype statistics used for the plot

eif2b5_result <- protein_norm_genotype_hits %>%
  left_join(protein_meta_lookup, by = "protein_id_imac") %>%
  filter(gene_report == "Eif2b5")

eif2b5_result %>%
  select(
    estimate,
    fold_change,
    p.value,
    FDR
  )

### FINAL NEFH PLOT — phosphosite-reference corrected log2 scale ###

library(ggplot2)
library(dplyr)
library(ggpubr)

# 1. Prepare NEFH data
nefh_data <- d_keep_norm_model %>%
  filter(
    gene_report == "Nefh",
    !is.na(log2_phospho_norm)
  )

# 2. Calculate reference level for each phosphosite
# Reference = average WT placebo level of that phosphosite
nefh_reference <- nefh_data %>%
  filter(Group == "WT_Placebo") %>%
  group_by(phosphosite_label) %>%
  summarise(
    reference_log2 = mean(log2_phospho_norm, na.rm = TRUE),
    .groups = "drop"
  )

# 3. Subtract each phosphosite's own WT placebo reference level
nefh_plot_data <- nefh_data %>%
  left_join(nefh_reference, by = "phosphosite_label") %>%
  mutate(
    log2_corrected = log2_phospho_norm - reference_log2,
    
    Group = factor(
      Group,
      levels = c("WT_Placebo", "WT_Trazodone", "VWM_Placebo", "VWM_Trazodone"),
      labels = c("WT plc", "WT TZ", "VWM plc", "VWM TZ")
    )
  )

# 4. Check p-values before plotting
nefh_pairwise_tests <- compare_means(
  log2_corrected ~ Group,
  data = nefh_plot_data,
  comparisons = list(
    c("WT plc", "WT TZ"),
    c("VWM plc", "VWM TZ"),
    c("WT plc", "VWM plc"),
    c("WT TZ", "VWM TZ")
  ),
  method = "wilcox.test"
)

nefh_pairwise_tests

# 5. Plot only significant comparison labels
plot_nefh_corrected <- ggplot(
  nefh_plot_data,
  aes(x = Group, y = log2_corrected)
) +
  geom_jitter(
    aes(shape = Genotype),
    width = 0.15,
    size = 2.3,
    alpha = 0.6,
    color = "grey45"
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.35,
    linewidth = 0.5,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.18,
    linewidth = 0.5,
    color = "black"
  ) +
  stat_compare_means(
    comparisons = list(c("WT plc", "WT TZ")),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    size = 6,
    tip.length = 0.02
  ) +
  labs(
    title = "NEFH phosphosite/protein ratios across groups",
    x = "",
    y = "log2 phosphorylation/protein signal\nrelative to WT plc per phosphosite",
    shape = "Genotype"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "none"
  )

plot_nefh_corrected

### DOuwe's proportional-slope normalization QC plot ###

# Use original, non-log signals
prop_data <- d_keep_norm %>%
  filter(
    !is.na(log2_intensity),
    !is.na(log2_protein)
  ) %>%
  mutate(
    phospho_signal = 2^log2_intensity,
    protein_signal = 2^log2_protein
  )

# Fit line through zero for each protein + phosphosite:
# phospho_signal = slope * protein_signal
site_slopes <- prop_data %>%
  group_by(protein_id_imac, `ppSTY ID 123`, phosphosite_label) %>%
  summarise(
    slope = sum(protein_signal * phospho_signal, na.rm = TRUE) /
      sum(protein_signal^2, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  filter(!is.na(slope), slope > 0)

# Divide phosphorylation signal by fitted slope
prop_data_norm <- prop_data %>%
  left_join(
    site_slopes,
    by = c("protein_id_imac", "ppSTY ID 123", "phosphosite_label")
  ) %>%
  filter(!is.na(slope), slope > 0) %>%
  mutate(
    phospho_slope_normalized = phospho_signal / slope
  )

# Plot after slope normalization
plot_proportional_normalized <- ggplot(
  prop_data_norm,
  aes(x = protein_signal, y = phospho_slope_normalized)
) +
  geom_point(alpha = 0.08, size = 0.8) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 0.8,
    color = "red"
  ) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Phosphorylation vs protein abundance after slope normalization",
    x = "Protein abundance signal",
    y = "Slope-normalized phosphorylation signal"
  ) +
  theme_minimal(base_size = 14)

plot_proportional_normalized

### STANDARD FIGURE STYLE ###
poster_theme <- theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8),
    legend.position = "none"
  )

group_cols <- c(
  "WT plc" = "#E64B35",
  "WT TZ" = "#4DBBD5",
  "VWM plc" = "#E64B35",
  "VWM TZ" = "#4DBBD5"
)

group_shapes <- c(
  "WT plc" = 16,
  "WT TZ" = 16,
  "VWM plc" = 17,
  "VWM TZ" = 17
)

### EIF2B5 FINAL ALC-STYLE PLOT WITH ONLY SIGNIFICANT STARS ###

library(ggplot2)
library(dplyr)
library(ggpubr)

alc_colors <- c(
  "WT\nplc"  = "grey35",
  "WT\nTZ"   = "#7B7BFF",
  "VWM\nplc" = "grey45",
  "VWM\nTZ"  = "#2D2DFF"
)

alc_shapes <- c(
  "WT\nplc"  = 1,   # open circle
  "WT\nTZ"   = 16,  # filled circle
  "VWM\nplc" = 2,   # open triangle
  "VWM\nTZ"  = 17   # filled triangle
)

eif2b5_plot_data <- d_keep_norm_model %>%
  filter(
    gene_report == "Eif2b5",
    phosphosite_label == "S540",
    !is.na(log2_phospho_norm)
  ) %>%
  mutate(
    phospho_protein_ratio = 2^log2_phospho_norm,
    Group = factor(
      Group,
      levels = c(
        "WT_Placebo",
        "WT_Trazodone",
        "VWM_Placebo",
        "VWM_Trazodone"
      ),
      labels = c(
        "WT\nplc",
        "WT\nTZ",
        "VWM\nplc",
        "VWM\nTZ"
      )
    )
  )

eif2b5_stats <- compare_means(
  phospho_protein_ratio ~ Group,
  data = eif2b5_plot_data,
  comparisons = list(
    c("WT\nplc", "WT\nTZ"),
    c("WT\nplc", "VWM\nplc"),
    c("VWM\nplc", "VWM\nTZ")
  ),
  method = "wilcox.test"
) %>%
  filter(p < 0.05) %>%
  mutate(
    y.position = max(eif2b5_plot_data$phospho_protein_ratio, na.rm = TRUE) *
      seq(1.08, 1.22, length.out = n())
  )

plot_eif2b5_s540_final <- ggplot(
  eif2b5_plot_data,
  aes(x = Group, y = phospho_protein_ratio)
) +
  geom_jitter(
    aes(color = Group, shape = Group),
    width = 0.05,
    size = 3.5,
    stroke = 1.2,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.28,
    linewidth = 0.8,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.12,
    linewidth = 0.6,
    color = "black"
  ) +
  stat_pvalue_manual(
    eif2b5_stats,
    label = "p.signif",
    tip.length = 0.02,
    size = 7
  ) +
  scale_color_manual(values = alc_colors) +
  scale_shape_manual(values = alc_shapes) +
  labs(
    title = "p-EIF2Bε(Ser540)/EIF2Bε",
    x = "",
    y = "rel. phosphorylation"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 22,
      face = "plain"
    ),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 13),
    axis.line = element_line(linewidth = 0.9),
    axis.ticks = element_line(linewidth = 0.9),
    legend.position = "none"
  )

plot_eif2b5_s540_final

### STATISTICAL POWER ANALYSIS ###

install.packages("pwr")

library(pwr)

# Get median residual SE from the normalized additive model
median_sd <- residuals_per_protein %>%
  summarise(median_se = median(residual_se, na.rm = TRUE)) %>%
  pull(median_se)

median_sd

# Effect size based on GSK3β genotype log2FC (candidate protein)
effect_size_gsk3b <- 0.61
cohens_d_gsk3b <- effect_size_gsk3b / median_sd

# Current power at n = 2 (smallest group)
pwr.t.test(
  n = 2,
  d = cohens_d_gsk3b,
  sig.level = 0.05,
  type = "two.sample"
)

# Sample size needed for 80% power
pwr.t.test(
  d = cohens_d_gsk3b,
  sig.level = 0.05,
  power = 0.80,
  type = "two.sample"
)

# Also check for eIF2Bε
effect_size_eif2b5 <- 0.52
cohens_d_eif2b5 <- effect_size_eif2b5 / median_sd

pwr.t.test(
  d = cohens_d_eif2b5,
  sig.level = 0.05,
  power = 0.80,
  type = "two.sample"
)