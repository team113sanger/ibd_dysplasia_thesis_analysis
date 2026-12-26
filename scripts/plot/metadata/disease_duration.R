library(readr)
library(dplyr)
library(ggplot2)
library(stringr)
library(ggpubr)

sample_list <- read_tsv("metadata/sample_lists/all_one_ppat.list", show_col_types = FALSE)$sanger_dna_id
meta <- read_tsv("metadata/final_metadata_qc_pass.tsv") |>
            mutate(patient_id = str_remove(sanger_dna_id, "[a-z]$")) |> #keep to remove multiple lesions per patient
            filter(sanger_dna_id %in% sample_list) |>
            mutate(disease_duration_years = as.numeric(str_extract(disease_duration_to_first_dyaplastic_lesion, "\\d+")))

duration_stats <- meta |>
  group_by(group) |>
  summarise(
    n = n(),
    mean_duration = mean(disease_duration_years, na.rm = TRUE),
    median_duration = median(disease_duration_years, na.rm = TRUE),
    sd_duration = sd(disease_duration_years, na.rm = TRUE),
    min_duration = min(disease_duration_years, na.rm = TRUE),
    max_duration = max(disease_duration_years, na.rm = TRUE)
  )
duration_stats

# wilcox
wilcox_test <- wilcox.test(
  disease_duration_years ~ group,
  data = meta
)

p1 <- ggplot(meta, aes(x = group, y = disease_duration_years, fill = group)) +
        geom_boxplot(outlier.shape = 21, alpha = 0.6, outlier.fill = "black") +
        scale_fill_manual(values = c("Non-progressor" = "darkseagreen", 
                                      "Progressor" = "chocolate")) +
        # geom_jitter(width = 0.2, alpha = 0.6) +
        labs(
          x = NULL,
          y = "Disease Duration (years)"
        ) +
        theme_classic() +
        theme(legend.position = "none") +
        stat_compare_means(method = "wilcox.test", label.y = max(meta$disease_duration_years, na.rm = TRUE) * 1.05)


ggsave("plots/metadata/disease_duration.png", p1, width =4, height =4)

prog <- meta |>
  filter(group =="Progressor")
hist(prog$disease_duration_years)

nprog <- meta |>
  filter(group =="Non-progressor")
hist(nprog$disease_duration_years)

# KS test
ks_test <- ks.test(
  meta$disease_duration_years[meta$group == "Progressor"],
  meta$disease_duration_years[meta$group == "Non-progressor"]
)

ks_p <- signif(ks_test$p.value, 3)

p2 <- ggplot(meta, aes(x = disease_duration_years, color = group)) +
        stat_ecdf(size = 1) +
        theme_classic() +
        labs(colour = NULL, x = "Disease duration to dysplasia",
            y = "ECDF") +
        theme(legend.position = c(0.75, 0.3)) +
        annotate("text", 
           x = 2,
           y = 0.9, 
           label = paste0("KS p = ", ks_p),
           hjust = 0,
           size = 4)
ggsave("plots/metadata/disease_duration_cdf.png", p2, width = 4, height =4)

p3 <- ggplot(meta, aes(x = disease_duration_years, fill = group)) +
        geom_density(alpha = 0.4) +
        labs(y = "Density", fill = NULL, x = "Disease duration to dysplasia") +
        scale_fill_manual(values = c("Non-progressor" = "darkseagreen", 
                               "Progressor" = "chocolate")) +
        theme_classic() +
        theme(legend.position = c(0.75, 0.7))
ggsave("plots/metadata/disease_duration_density.png", p3, width = 4, height = 4)

