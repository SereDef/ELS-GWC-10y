library(verywise)
library(mice)
require(mediation)

# Setup =======================================================================

proj_dir <- "/gpfs/work2/0/einf1049/scratch/sdefina/PhD"

data_dir <- file.path(proj_dir, "data")
outp_dir <- file.path(proj_dir, "ELS-GWC-10y", "results")

ss_dir <- file.path(outp_dir, "ss")

pheno_file <- file.path(data_dir, "ELS_brain_sample_rev1.rds")

# ===================================================================
# STEP 1 : extract mean outcome among significant clusters

pre_dir <- file.path(outp_dir, "pre_confadj")
pos_dir <- file.path(outp_dir, "pos_confadj")

results_to_extract <- list(
  list(hemi='lh', measure='w_g.pct', term='prenatal_stress_z',  res_dir=pre_dir),
  list(hemi='rh', measure='w_g.pct', term='prenatal_stress_z',  res_dir=pre_dir),
  list(hemi='lh', measure='w_g.pct', term='postnatal_stress_z', res_dir=pos_dir),
  list(hemi='rh', measure='w_g.pct', term='postnatal_stress_z', res_dir=pos_dir)
)

means <- lapply(results_to_extract, function(p) {
  do.call(significant_cluster_stats,
          c(list(stat = "mean", ss_dir = ss_dir), p))
})

names(means) <- c("pre_lh", "pre_rh", "pos_lh", "pos_rh")

for (nm in names(means)) {
  df <- means[[nm]]
  if (is.null(df)) next
  cl <- df[, -1, drop = FALSE]
  cat("\n==", nm, "==\n")
  print(round(cor(cl), 2))
  # means[[nm]]$cluster_mean <- rowMeans(cl)
}
 
names(means) <- c("pre_lh", "pre_rh", "pos_lh", "pos_rh")

cl_means <- Filter(Negate(is.null), lapply(means, function(df) {
  if (is.null(df)) return(NULL)
  cl <- df[, grep("_cluster[0-9]+$", names(df)), drop = FALSE]
  data.frame(IDC = as.integer(sub("^sub-([0-9]+)_.*", "\\1", df$folder_id)),
             m   = rowMeans(cl))
}))

clusters <- Reduce(function(a, b) merge(a, b, by = "IDC", all = TRUE),
                   Map(function(d, nm) setNames(d, c("IDC", nm)),
                       cl_means, names(cl_means)))

write.csv(clusters, file.path(data_dir, 'avg_signif_clusters_rev1.csv'), row.names = FALSE)

# ==============================================================

# add to the mids (complete data, identical across imputations)
pheno <- readRDS(pheno_file)

add   <- clusters[match(pheno$data$IDC, clusters$IDC),
                  setdiff(names(clusters), "IDC"), drop = FALSE]
pheno <- mice::cbind(pheno, add)


# ==============================================================
# STEP 2 : mediation analysis 

mediation_analysis <- function(df, expo, mediator, outcome = 'intern_score_13') {
  
   # Check for NA/Inf
  if (any(is.na(df[, expo])) || any(is.infinite(df[, expo]))) {
    stop("NA or Inf found in exposure variable")
  }
  
  if (any(is.na(df[, outcome])) || any(is.infinite(df[, outcome]))) {
    stop("NA or Inf found in outcome variable")
  }
  
  if (any(is.na(df[, mediator])) || any(is.infinite(df[, mediator]))) {
    stop("NA or Inf found in mediator variable")
  }
  
  # Define covariates (same as main model) 
  covariate_names <- c('age', 'sex', 'ethnicity', 'prenatal_smoking', 'prenatal_alcohol')
  
  # Check for NA/Inf in covariates
  for (cov in covariate_names) {
    if (any(is.na(df[[cov]])) || any(is.infinite(df[[cov]]))) {
      stop(paste("NA or Inf found in covariate:", cov))
    }
  }
  # message(round(cor(df[c(mediator, expo)])[1,2], 2))
  
  covs <- paste(covariate_names, collapse='+')
  
  # A path -----------------------------------
  m.mod <- lm(as.formula(paste(mediator, '~', expo, '+', covs)), data = df)
  
  # B path -----------------------------------
  
  if (grepl('intern', outcome)) {
  
    # Make sure internalizing is positive for Gamma distribution (imputed using pmm, so it should...) 
    # Shift outcome so all values are positive
    df[, outcome] <- df[, outcome] + 1e-8
    df[df[, outcome] <= 0 , outcome] <- 1e-8
    
    y.mod <- glm(as.formula(paste(outcome, '~', mediator, '+', expo, '+', covs)), data = df, 
                 family = Gamma(link = "identity")) # Internalizing score is positive and right-skewed
  } else {
  
    y.mod <- lm(as.formula(paste(outcome, '~', mediator, '+', expo, '+', covs)), data = df) # Fat mass in more or less normally distributed
  }
  
  sd_y <- sd(df[, outcome], na.rm = TRUE) # standardize the estimates
  
  med <- mediation::mediate(m.mod, y.mod, treat = expo, mediator = mediator, sims = 1000)
  
  # Return point estimates and confidence intervals
  c(ACME = med$d0, ACME_lower = med$d0.ci[1], ACME_upper = med$d0.ci[2],
    ADE = med$z0, ADE_lower = med$z0.ci[1], ADE_upper = med$z0.ci[2],
    Total = med$tau.coef, Total_lower = med$tau.ci[1], Total_upper = med$tau.ci[2]) / sd_y
}

# Pooling function using Rubin's rules
pool_mediation_results <- function(med_results) {
  # Convert to data frame
  med_df <- do.call(rbind, med_results)
  
  # Function to pool each parameter
  pool_param <- function(param) {
    estimates <- med_df[, param]
    lowers <- med_df[, paste0(param, "_lower.2.5%")]
    uppers <- med_df[, paste0(param, "_upper.97.5%")]
    
    # Compute standard errors from CIs
    ses <- (uppers - lowers) / (2 * qnorm(0.975))
    
    # Rubin's rules
    m <- length(estimates)
    Q <- mean(estimates)
    U <- mean(ses^2)        # Within-imputation variance
    B <- var(estimates)     # Between-imputation variance
    T_var <- U + (1 + 1/m) * B
    se_pooled <- sqrt(T_var)
    
    # Degrees of freedom
    df <- (m - 1) * (1 + (U / ((1 + 1/m) * B)))^2
    
    # Confidence intervals
    t_crit <- qt(0.975, df)
    lower <- Q - t_crit * se_pooled
    upper <- Q + t_crit * se_pooled
    
    c(estimate = Q, se = se_pooled, lower = lower, upper = upper)
  }
  
  # Pool all parameters
  params <- c("ACME", "ADE", "Total")
  pooled <- lapply(params, pool_param)
  names(pooled) <- params
  pooled
}


run_mediation <- function(expo, outc, mediator) {

  med_results <- lapply(1:pheno$m, function(i) {
    dat <- complete(pheno, i)
    med_res <- mediation_analysis(df = dat, expo = expo, outcome = outc, mediator = mediator)
  })
  
  # Get pooled results
  do.call(rbind, pool_mediation_results(med_results))
}


sink(file.path(proj_dir, '5.mediation_results.txt'))

outc <- 'intern_score_13'

models <- list(
  list(expo = 'prenatal_stress_z',  mediator = 'pre_lh'),
  list(expo = 'postnatal_stress_z', mediator = 'pos_lh'),
  list(expo = 'postnatal_stress_z', mediator = 'pos_rh')
)  

for (m in models) {
  cat('\n\n', m$expo, ' -> ', m$mediator, ' -> ', outc, '\n', sep = '')
  print(run_mediation(expo = m$expo, outc = outc, mediator = m$mediator))
}

sink()


