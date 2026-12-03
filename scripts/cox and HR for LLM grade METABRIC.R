library(tidyverse)
library(ggpubr)
library(reshape2)  
library(survival)
library(survminer)
library(broom)
library(writexl)

#data upload
whole_dataset <- read_csv("whole_data_to_start_METABRIC.csv")
whole_dataset$...1 <- NULL


#data filtering for breast cancer subtype and tumor grade
whole_dataset_BC_subtype <- whole_dataset %>% filter(ER_STATUS=="Positive",HER2_STATUS=="Negative")

whole_dataset_BC_subtype_dod <-  whole_dataset_BC_subtype %>% filter(!VITAL_STATUS == "Died of Other Causes")


# Selection of genes
genes <- c(
  "AURKA", "CCNB2", "CDCA5", "UBE2C",
  "APH1B", "BBOF1", "CYB5D1", "MKNK2"
)

# Survival endpoints
endpoints <- list(
  OS = c("OS_MONTHS", "OS_STATUS"),
  RFS = c("RFS_MONTHS", "RFS_STATUS")
)

# Function to perform univariable Cox regression
run_cox <- function(gene, endpoint, time_var, status_var, data) {
  
  # Select complete observations
  df <- data %>%
    select(all_of(c(time_var, status_var, gene))) %>%
    drop_na()
  
  # Cox proportional hazards model
  formula <- as.formula(
    paste0("Surv(", time_var, ", as.numeric(", status_var, ")) ~ ", gene)
  )
  
  fit <- coxph(formula, data = df)
  
  # Extract results
  result <- tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    transmute(
      Gene = gene,
      Survival = endpoint,
      HR = estimate,
      CI_95 = paste0(
        round(conf.low, 3), " - ",
        round(conf.high, 3)
      ),
      P_value = p.value,
      N = nrow(df),
      Events = sum(as.numeric(df[[status_var]]) == 1)
    )
  
  return(result)
}

# Run Cox regression for all genes and both endpoints
cox_results <- map_dfr(genes, function(gene) {
  
  map_dfr(names(endpoints), function(endpoint) {
    
    run_cox(
      gene = gene,
      endpoint = endpoint,
      time_var = endpoints[[endpoint]][1],
      status_var = endpoints[[endpoint]][2],
      data = whole_dataset_BC_subtype_dod
    )
    
  })
})

# Multiple testing correction (optional but recommended)
cox_results <- cox_results %>%
  group_by(Survival) %>%
  mutate(
    FDR = p.adjust(P_value, method = "BH")
  ) %>%
  ungroup()

# Format final table
cox_table <- cox_results %>%
  mutate(
    HR = round(HR, 3),
    P_value = signif(P_value, 3),
    FDR = signif(FDR, 3)
  ) %>%
  arrange(Survival, P_value)

# Display table
print(cox_table)

# Export table
write_xlsx(cox_table, "Cox_regression_OS_RFS_all_genes.xlsx")


#####################


whole_dataset_BC_subtype_dod_mut <- whole_dataset_BC_subtype_dod %>%
  mutate(
    NODES_GROUP = case_when(
      is.na(LYMPH_NODES_EXAMINED_POSITIVE) ~ NA_character_,
      as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) == 0 ~ "N0",
      as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) >= 1 &
        as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) <= 3 ~ "N1",
      as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) >= 4 &
        as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) <= 9 ~ "N2",
      as.numeric(as.character(LYMPH_NODES_EXAMINED_POSITIVE)) >= 10 ~ "N3",
      TRUE ~ NA_character_
    ),
    NODES_GROUP = factor(
      NODES_GROUP,
      levels = c("N0", "N1", "N2", "N3")
    )
  )


######## MULTIVARIATA ############



# ============================================================
# MULTIVARIATE COX REGRESSION - 8 GENES
# Dataset: whole_dataset_BC_subtype_dod_mut
# Endpoints: Overall Survival (OS) + Relapse-Free Survival (RFS)
# ============================================================

library(dplyr)
library(survival)

# 1. Definizione degli otto geni
genes <- c(
  "AURKA", "CCNB2", "CDCA5", "UBE2C",
  "APH1B", "BBOF1", "CYB5D1", "MKNK2"
)

# 2. Variabili cliniche
clinical_vars <- c(
  "AGE_AT_DIAGNOSIS",
  "TUMOR_STAGE",
  "TUMOR_SIZE",
  "NODES_GROUP",
  "GRADE",
  "CHEMOTHERAPY",
  "HORMONE_THERAPY",
  "RADIO_THERAPY"
)

# 3. Definizione degli endpoint
endpoints <- list(
  OS = list(
    time = "OS_MONTHS",
    status = "OS_STATUS",
    event = "OS_EVENT"
  ),
  RFS = list(
    time = "RFS_MONTHS",
    status = "RFS_STATUS",
    event = "RFS_EVENT"
  )
)

# 4. Controllo dei nomi delle colonne
required_vars <- c(
  genes,
  clinical_vars,
  unlist(lapply(endpoints, function(x) {
    c(x$time, x$status)
  }))
)

missing_vars <- setdiff(
  required_vars,
  names(whole_dataset_BC_subtype_dod_mut)
)

if (length(missing_vars) > 0) {
  stop(
    paste(
      "Colonne mancanti nel dataset:",
      paste(missing_vars, collapse = ", ")
    )
  )
}

# 5. Preparazione del dataset
data_cox <- whole_dataset_BC_subtype_dod_mut %>%
  mutate(
    # Variabili categoriche
    TUMOR_STAGE = factor(TUMOR_STAGE),
    NODES_GROUP = factor(
      NODES_GROUP,
      levels = c("N0", "N1", "N2", "N3")
    ),
    GRADE = factor(GRADE),
    CHEMOTHERAPY = factor(CHEMOTHERAPY),
    HORMONE_THERAPY = factor(HORMONE_THERAPY),
    RADIO_THERAPY = factor(RADIO_THERAPY),
    
    # Variabili temporali
    OS_MONTHS = as.numeric(as.character(OS_MONTHS)),
    RFS_MONTHS = as.numeric(as.character(RFS_MONTHS)),
    
    # Stati degli eventi
    OS_STATUS = as.character(OS_STATUS),
    RFS_STATUS = as.character(RFS_STATUS),
    
    OS_EVENT = case_when(
      OS_STATUS %in% c("1", "1:DECEASED") ~ 1,
      OS_STATUS %in% c("0", "0:LIVING") ~ 0,
      TRUE ~ NA_real_
    ),
    
    RFS_EVENT = case_when(
      RFS_STATUS %in% c("1", "1:RELAPSED") ~ 1,
      RFS_STATUS %in% c("0", "0:DISEASE FREE") ~ 0,
      TRUE ~ NA_real_
    )
  )

# 6. Controllo della codifica degli eventi
cat("\n========== OS STATUS ==========\n")
print(table(
  data_cox$OS_STATUS,
  data_cox$OS_EVENT,
  useNA = "ifany"
))

cat("\n========== RFS STATUS ==========\n")
print(table(
  data_cox$RFS_STATUS,
  data_cox$RFS_EVENT,
  useNA = "ifany"
))

# 7. Funzione per eseguire la regressione multivariata di Cox
run_cox_analysis <- function(data, time_var, event_var, genes,
                             clinical_vars, endpoint_name) {
  
  cox_results <- data.frame()
  cox_models <- list()
  ph_tests <- list()
  
  for (gene in genes) {
    
    cat("\n====================================\n")
    cat("Endpoint:", endpoint_name, "\n")
    cat("Gene:", gene, "\n")
    
    # Selezione delle variabili
    vars_model <- c(
      time_var,
      event_var,
      gene,
      clinical_vars
    )
    
    # Esclusione dei casi con dati mancanti
    data_gene <- data %>%
      select(all_of(vars_model)) %>%
      filter(complete.cases(.)) %>%
      filter(
        .data[[time_var]] > 0,
        .data[[event_var]] %in% c(0, 1)
      )
    
    # Controllo del numero di osservazioni
    if (nrow(data_gene) == 0) {
      warning(
        paste("Nessun dato disponibile per", gene, endpoint_name)
      )
      next
    }
    
    # Standardizzazione dell'espressione genica
    gene_sd <- sd(data_gene[[gene]])
    
    if (is.na(gene_sd) || gene_sd == 0) {
      warning(paste("Espressione costante per", gene))
      next
    }
    
    data_gene$gene_z <- as.numeric(
      scale(data_gene[[gene]])
    )
    
    # Formula del modello
    formula_cox <- as.formula(
      paste0(
        "Surv(", time_var, ", ", event_var, ") ~ gene_z + ",
        paste(clinical_vars, collapse = " + ")
      )
    )
    
    # Fit del modello
    model <- tryCatch(
      coxph(
        formula_cox,
        data = data_gene,
        ties = "efron",
        x = TRUE
      ),
      error = function(e) {
        warning(
          paste("Errore nel modello:", gene, endpoint_name,
                conditionMessage(e))
        )
        NULL
      }
    )
    
    if (is.null(model)) next
    
    # Salvataggio del modello
    cox_models[[gene]] <- model
    
    # Estrazione dei risultati
    model_summary <- summary(model)
    
    HR <- model_summary$coefficients[
      "gene_z", "exp(coef)"
    ]
    
    CI_low <- model_summary$conf.int[
      "gene_z", "lower .95"
    ]
    
    CI_high <- model_summary$conf.int[
      "gene_z", "upper .95"
    ]
    
    p_value <- model_summary$coefficients[
      "gene_z", "Pr(>|z|)"
    ]
    
    # Salvataggio dei risultati
    cox_results <- rbind(
      cox_results,
      data.frame(
        Endpoint = endpoint_name,
        Gene = gene,
        N = nrow(data_gene),
        Events = sum(data_gene[[event_var]] == 1),
        Adjusted_HR = HR,
        CI_95_lower = CI_low,
        CI_95_upper = CI_high,
        P_value = p_value
      )
    )
    
    # Test proportional hazards
    ph_tests[[gene]] <- tryCatch(
      cox.zph(model),
      error = function(e) {
        warning(
          paste("Errore PH test:", gene, endpoint_name)
        )
        NULL
      }
    )
  }
  
  # Correzione FDR
  if (nrow(cox_results) > 0) {
    
    cox_results$FDR <- p.adjust(
      cox_results$P_value,
      method = "BH"
    )
    
    # Arrotondamento
    cox_results <- cox_results %>%
      mutate(
        Adjusted_HR = round(Adjusted_HR, 3),
        CI_95_lower = round(CI_95_lower, 3),
        CI_95_upper = round(CI_95_upper, 3),
        P_value = signif(P_value, 3),
        FDR = signif(FDR, 3)
      )
  }
  
  return(
    list(
      results = cox_results,
      models = cox_models,
      ph_tests = ph_tests
    )
  )
}

# 8. Analisi Overall Survival (OS)
results_OS <- run_cox_analysis(
  data = data_cox,
  time_var = "OS_MONTHS",
  event_var = "OS_EVENT",
  genes = genes,
  clinical_vars = clinical_vars,
  endpoint_name = "OS"
)

# 9. Analisi Relapse-Free Survival (RFS)
results_RFS <- run_cox_analysis(
  data = data_cox,
  time_var = "RFS_MONTHS",
  event_var = "RFS_EVENT",
  genes = genes,
  clinical_vars = clinical_vars,
  endpoint_name = "RFS"
)

# 10. Estrazione delle tabelle finali
cox_results_OS <- results_OS$results
cox_results_RFS <- results_RFS$results

# 11. Visualizzazione dei risultati OS
cat("\n====================================\n")
cat("FINAL RESULTS - OVERALL SURVIVAL\n")
cat("====================================\n")

print(cox_results_OS)

# 12. Visualizzazione dei risultati RFS
cat("\n====================================\n")
cat("FINAL RESULTS - RELAPSE-FREE SURVIVAL\n")
cat("====================================\n")

print(cox_results_RFS)

# 13. Esportazione dei risultati OS
write_xlsx(
  cox_results_OS,
  "Multivariable_Cox_8_genes_OS_new.xlsx")

# 14. Esportazione dei risultati RFS
write_xlsx(
  cox_results_RFS,
  "Multivariable_Cox_8_genes_RFS_new.xlsx")

# 15. Controllo proportional hazards - OS
cat("\n====================================\n")
cat("PROPORTIONAL HAZARDS TEST - OS\n")
cat("====================================\n")

for (gene in names(results_OS$ph_tests)) {
  cat("\nGene:", gene, "\n")
  print(results_OS$ph_tests[[gene]])
}

# 16. Controllo proportional hazards - RFS
cat("\n====================================\n")
cat("PROPORTIONAL HAZARDS TEST - RFS\n")
cat("====================================\n")

for (gene in names(results_RFS$ph_tests)) {
  cat("\nGene:", gene, "\n")
  print(results_RFS$ph_tests[[gene]])
}

# 17. Salvataggio dei modelli
cox_models_OS <- results_OS$models
cox_models_RFS <- results_RFS$models

# 18. Salvataggio dei test PH
ph_tests_OS <- results_OS$ph_tests
ph_tests_RFS <- results_RFS$ph_tests

# ============================================================
# END OF ANALYSIS
# ============================================================



# ======================== FOREST PLOT =====================

# Combine OS and RFS results
forest_data <- bind_rows(cox_results_OS, cox_results_RFS) %>%
  mutate(
    Gene = factor(Gene, levels = rev(c(
      "AURKA", "CCNB2", "CDCA5", "UBE2C",
      "APH1B", "BBOF1", "CYB5D1", "MKNK2"
    ))),
    Endpoint = factor(Endpoint, levels = c("OS", "RFS")),
    Significance = case_when(
      FDR < 0.05 & Adjusted_HR > 1 ~ "Increased risk",
      FDR < 0.05 & Adjusted_HR < 1 ~ "Reduced risk",
      TRUE ~ "Not significant"
    )
  )



forest_data <- bind_rows(cox_results_OS, cox_results_RFS) %>%
  mutate(
    Gene = factor(
      Gene,
      levels = rev(c(
        "AURKA", "CCNB2", "CDCA5", "UBE2C",
        "APH1B", "BBOF1", "CYB5D1", "MKNK2"
      ))
    ),
    Endpoint = factor(Endpoint, levels = c("OS", "RFS")),
    Significance = case_when(
      FDR < 0.05 & Adjusted_HR > 1 ~ "Increased risk",
      FDR < 0.05 & Adjusted_HR < 1 ~ "Reduced risk",
      TRUE ~ "Not significant"
    )
  )

# Forest plot
p_forest <- ggplot(
  forest_data,
  aes(x = Adjusted_HR, y = Gene, color = Significance)
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.7
  ) +
  geom_errorbar(
    aes(
      xmin = CI_95_lower,
      xmax = CI_95_upper
    ),
    orientation = "y",
    width = 0.2,
    linewidth = 0.7
  ) +
  geom_point(size = 2.8) +
  
  facet_wrap(
    ~Endpoint,
    ncol = 2,
    labeller = as_labeller(c(
      OS = "Overall Survival",
      RFS = "Relapse-Free Survival"
    ))
  ) +
  
  # Scala logaritmica con limiti e tacche personalizzati
  scale_x_log10(
    breaks = c(0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6),
    labels = c("0.7", "0.8", "0.9", "1.0", "1.1",
               "1.2", "1.3", "1.4", "1.5", "1.6"),
    limits = c(0.7, 1.6),
    expand = expansion(mult = c(0, 0))
  ) +
  
  scale_color_manual(
    values = c(
      "Increased risk" = "#D73027",
      "Reduced risk" = "#1A9850",
      "Not significant" = "grey65"
    ),
    breaks = c(
      "Increased risk",
      "Reduced risk",
      "Not significant"
    )
  ) +
  
  labs(
    title = "Multivariable Cox Regression",
    x = "Adjusted Hazard Ratio (95% CI)",
    y = NULL,
    color = NULL
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "bottom",
    axis.text.x = element_text(
      color = "black"
    ),
    panel.spacing = unit(0.5, "cm")
  )

# Visualizzazione
print(p_forest)




################################################################################

################################################################################

#################### valutazione su ogni variabile clinica ####################



# Variabili cliniche
clinical_vars <- c(
  "AGE_AT_DIAGNOSIS", "TUMOR_STAGE", "TUMOR_SIZE",
  "NODES_GROUP", "GRADE", "CHEMOTHERAPY",
  "HORMONE_THERAPY", "RADIO_THERAPY"
)

# Modelli sequenziali
run_stepwise_cox <- function(gene) {
  
  vars <- c()
  results <- data.frame()
  
  for (i in 0:length(clinical_vars)) {
    
    vars_i <- if (i == 0) c() else clinical_vars[1:i]
    
    f <- as.formula(paste(
      "Surv(RFS_MONTHS, RFS_EVENT) ~",
      paste(c("gene_z", vars_i), collapse = " + ")
    ))
    
    dat <- data_cox %>%
      select(RFS_MONTHS, RFS_EVENT, all_of(c(gene, vars_i))) %>%
      filter(complete.cases(.), RFS_MONTHS > 0,
             RFS_EVENT %in% c(0, 1))
    
    dat$gene_z <- as.numeric(scale(dat[[gene]]))
    
    m <- coxph(f, data = dat, ties = "efron")
    s <- summary(m)
    
    results <- rbind(
      results,
      data.frame(
        Gene = gene,
        Model = ifelse(i == 0, "Univariate",
                       paste("+", clinical_vars[i])),
        N = nrow(dat),
        HR = s$coefficients["gene_z", "exp(coef)"],
        CI_low = s$conf.int["gene_z", "lower .95"],
        CI_high = s$conf.int["gene_z", "upper .95"],
        P = s$coefficients["gene_z", "Pr(>|z|)"]
      )
    )
  }
  
  results
}

# Analisi per tutti gli 8 geni
stepwise_results <- bind_rows(
  lapply(genes, run_stepwise_cox)
)

# Visualizza
stepwise_results %>%
  mutate(
    HR = round(HR, 3),
    CI_low = round(CI_low, 3),
    CI_high = round(CI_high, 3),
    P = signif(P, 3)
  ) %>%
  print()

# Esporta
write_xlsx(
  stepwise_results,
  "Stepwise_Cox_RFS_8_genes.xlsx")







