require(QDECR)
require(bigstatsr)

# ===================================================================
# STEP 1 : extract mean outcome values among significant clusters

res_path <- '~/ELS_ICM/QDECR_results_040324'

# Note: Error: File '[...]_mgh_backend.bk' already exists. 
# I overwrite QDECR::reload

qdecr_load2 <- function(path, reload = FALSE) {
  if (!file.exists(path)) stop("Provided path does not exist.")
  if (dir.exists(path)) {
    # nc <- nchar(path)
    # end <- substring(path, nc, nc)
    # if (end == "/") path <- substring(path, 1, nc - 1)
    # path <- paste0(path, "/", basename(path), ".rds")
    # Once at it I simplify this
    rsdpath <- file.path(path, paste0(basename(path), ".rds"))
  }
  x <- readRDS(rsdpath)
  
  if (reload) {
  bk_name <- paste0(basename(path),"_mhg_reload_",format(Sys.Date(), '%d%m%y'))
  if (file.exists(file.path(path, bk_name))) file.remove(file.path(path, bk_name))
  x <- reload2(x, bk_name = file.path(path, bk_name))
  }
  
  x
}

reload2 <- function(vw, bk_name, verbose = TRUE) {
  vw$mgh <- QDECR:::qdecr_prep_mgh(vw$paths$dir_subj, vw$input$mgh_ids, vw$mask,
                           vw$input$hemi, vw$input$measure, vw$input$fwhmc, vw$input$target,
                           vw$input$n_cores, vw$paths$dir_tmp, vw$input$project,
                           backing = bk_name, # vw$paths$backing_mgh, 
                           verbose = verbose)
  vw
}

mean_sign_vert <- function(hemi, model, expo, outc = 'w_g.pct') {

  res <- qdecr_load2(file.path(res_path, paste(hemi, model, outc, sep ='.')), reload = TRUE)
  
  # Super-subject matrix
  ss <- res$mgh
  
  # load clusters 
  clust <- QDECR::load.mgh(gsub('voxel', 'ocn', res$stack$voxel.mgh[[expo]]))$x 
  
  # Significant (across all clusters) 
  sv <- which(clust > 0)
  
  message(hemi, expo)
  
  mean_sv <- bigstatsr::big_colstats(ss, ind.row = sv)$sum / length(sv)
  
  return(mean_sv) 
}

hemis <- c('lh', 'rh')
models <- c('prenatal_stress_conf_adjusted', 'postnatal_stress_conf_adjusted')
expos <- c('prenatal_stress_z', 'postnatal_stress_z')

# Get all combinations
means_to_extract <- expand.grid(hemi = hemis, model = models)
means_to_extract$expo <- rep(expos, each = 2)

mean_vert_data <- as.data.frame(do.call(mapply, c(mean_sign_vert, means_to_extract)))

names(mean_vert_data) <- paste(means_to_extract$hemi, means_to_extract$expo, 'mean', sep='_')

saveRDS(mean_vert_data, file='~/ELS_ICM/Data/mean_of_significant_vertices.rds')

# ==============================================================
# STEP 2 : mediation analysis 
library(mice)
require(miceadds)
require(mediation)

project_dir <- "~/ELS_ICM"
setwd(project_dir)

# sample <- readRDS(file.choose())
sample <- readRDS(file.path(project_dir, "Data/ELS_brain_sample.rds"))

# pren_domains <- c("pre_life_events","pre_contextual_risk","pre_parental_risk","pre_interpersonal_risk")
# post_domains <- c("post_life_events","post_contextual_risk","post_parental_risk","post_interpersonal_risk","post_direct_victimization")

# Compute sample z-scores 

imp_list <- mice::complete(sample, action = "all")

# Merge each imputed dataset with the extra columns and recalculate z scores for stress variables 
imp_list <- lapply(imp_list, function(dat) {
  prenatal_stress_z <- scale(dat$prenatal_stress)
  postnatal_stress_z <- scale(dat$postnatal_stress)
  cbind(dat, mean_vert_data, prenatal_stress_z, postnatal_stress_z)
})

# Convert back to a mids object
sample <- miceadds::datalist2mids(imp_list)


mediation_analysis <- function(df, expo, hemi = c('wb','lh','rh'), outcome = 'intern_score_13') {
  
  hemi = match.arg(hemi)
  
  if (hemi == 'wb') { # whole brain
    # Construct mean mediator across hemispheres
    mediator <- paste0(expo, '_mean')
    df[, mediator] <- rowMeans(df[, paste(c('lh','rh'), mediator, sep='_')], na.rm = TRUE)
    # grep(mediator, names(df))]) # make it explicit rather so that it is more robust
  } else {
    mediator <- paste(hemi, expo, 'mean', sep='_')
  }
  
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
  
  
  med <- mediation::mediate(m.mod, y.mod, treat = expo, mediator = mediator, sims = 100)
  
  # Return point estimates and confidence intervals
  c(ACME = med$d0, ACME_lower = med$d0.ci[1], ACME_upper = med$d0.ci[2],
    ADE = med$z0, ADE_lower = med$z0.ci[1], ADE_upper = med$z0.ci[2],
    Total = med$tau.coef, Total_lower = med$tau.ci[1], Total_upper = med$tau.ci[2])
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


run_mediation <- function(expo, outc, hemi) {

  med_results <- lapply(1:sample$m, function(i) {
    dat <- complete(sample, i)
    med_res <- mediation_analysis(df = dat, expo = expo, outcome = outc, hemi = hemi)
  })
  
  # Get pooled results
  pooled_results <- pool_mediation_results(med_results)
  
  results_df <- do.call(rbind, pooled_results)
  
  return(results_df)
}


sink(file.path(project_dir, 'mediation_results.txt'))

for (o in c('intern_score_13','tot_fat_percent_13')) { # 'intern_score_09','tot_fat_percent_09'
  
  hemi = 'wb' # lh, rh

  pre_med_results <- run_mediation(expo = 'prenatal_stress_z', outc = o, hemi = hemi)
  pos_med_results <- run_mediation(expo = 'postnatal_stress_z', outc = o, hemi = hemi)
  
  cat('\n\nPrenatal stress - ', o, ' (',hemi,')\n')
  print(pre_med_results)
  
  cat('\n\nPostnatal stress - ', o, ' (',hemi,')\n')
  print(pos_med_results)
}

sink()

