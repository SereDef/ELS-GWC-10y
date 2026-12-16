
library(verywise)

# Setup =======================================================================

proj_dir <- "/gpfs/work2/0/einf1049/scratch/sdefina/PhD"

frees_home <- "/home/genr/software/freesurfer/6.0.0/"

data_dir <- file.path(proj_dir, "data")
outp_dir <- file.path(proj_dir, "ELS-GWC-10y", "results")

pheno_file <- file.path(data_dir, "ELS_brain_sample_rev1.rds")

analysis_id <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID', unset = 1))
n_cores <- as.integer(Sys.getenv('SLURM_CPUS_PER_TASK', unset = 1))

# Model definition ============================================================

#   {stress}  the task's exposure variable, z-scored
#   {domains} all domains of the task's period, z-scored, summed
models <- c(
  basecov   = "age + sex",
  mutualadj = "{both_stress} + age + sex + {confounders}",
  miniadj   = "{stress} + age + sex",
  confadj   = "{stress} + age + sex + {confounders}",
  cthickadj = "{stress} + age + sex + {confounders} + mean_cortical_thickness_lh + mean_cortical_thickness_rh",
  euleradj  = "{stress} + age + sex + {confounders} + euler_lh + euler_rh",
  square    = "{stress} + {stress}_sq + age + sex",
  bySex     = "{stress} * sex + age",
  byAge     = "{stress} * age + sex",
  byEthn    = "{stress} * ethnicity + age + sex",
  domains   = "{domains} + age + sex"
)

# Helpers ======================================================================

get_domains <- function(period) {
  common_domains <- c("life_events", "contextual_risk",
                      "parental_risk", "interpersonal_risk")
  if (period == "pre") {
    paste(period, common_domains, sep = "_")
  } else {
    paste(period, c(common_domains, "direct_victimization"), sep = "_")
  }
}

block <- function(expo, model) {
  expand.grid(hemi  = c("lh", "rh"),
              outc  = c("w_g.pct"), # add "thickness", "area"
              expo  = expo,
              model = model,
              stringsAsFactors = FALSE)
}

expand_model_desc <- function(template, values) {
  for (nm in names(values)) {
    template <- gsub(paste0("{", nm, "}"), values[[nm]], template, fixed = TRUE)
  }
  if (grepl("\\{|\\}", template)) {
    stop("unfilled placeholder in template: ", template)
  }
  template
}

# add a label for the model folder
model_label <- function(expo, model) {
  if (!nzchar(expo)) return(model)
  period <- if (startsWith(expo, "pre")) "pre" else "pos"
  if (grepl("_stress$", expo)) {
    paste(period, model, sep = "_")
  } else {
    domain <- sub("^(pre|post)_", "", expo)
    initials <- paste(substr(strsplit(domain, "_")[[1]], 1, 1), collapse = "")
    paste(period, initials, sep = "_")
  }
}

# -- Parameter space ----------------------------------------------------------
# Three blocks: not every model applies to every exposure

# models with no single task exposure
no_expo <- c("basecov", "mutualadj")

param_grid <- rbind(
  # whole-exposure models, both arms
  block(expo  = c("prenatal_stress", "postnatal_stress"),
        model = names(models)[-c(1,2)]),
  # one model per individual domain, minimally adjusted
  block(expo  = c(get_domains("pre"), get_domains("post")),
        model = "miniadj"),
  # covariates only, once (no exposure term)
  block(expo = "", model = no_expo)
)

param_grid$label <- mapply(model_label, param_grid$expo, param_grid$model,
                           USE.NAMES = FALSE)

params <- param_grid[analysis_id, ]
attach(params)

# -- Formula ------------------------------------------------------------------
period <- if (startsWith(expo, "pre")) "pre" else "post"

values <- list(
  # hemi = hemi,
  both_stress = 'prenatal_stress_z + postnatal_stress_z',
  domains = paste(paste0(get_domains(period), "_z"), collapse = " + "),
  confounders = 'ethnicity + prenatal_smoking + prenatal_alcohol'
)
# {stress} is left undefined when the task has no exposure
if (nzchar(expo)) values$stress <- paste0(expo, "_z")

rhs  <- expand_model_desc(models[[model]], values)
form <- as.formula(paste0("vw_", outc, " ~ ", rhs))

analysis_dir <- file.path(outp_dir, label)

# Run =========================================================================

run_vw_lm(
  formula   = form,
  pheno     = pheno_file,
  subj_dir  = file.path(outp_dir, "ss"),
  outp_dir  = analysis_dir,
  hemi      = hemi,
  folder_id = "folders_f09",
  n_cores   = n_cores,
  FS_HOME   = frees_home,
  mtc       = "mcz",
  mcz_thr   = 30,           # p = 0.001
  cwp_thr   = 0.025,        # both hemispheres
  save_ss   = FALSE,
  verbose   = TRUE
)