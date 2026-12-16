
# =============================================================================
# Build the super-subject matrices once, for lh and rh w_g.pct, instead of
# letting all 52 array tasks each rebuild (and re-save)
# =============================================================================

library(verywise)

# Setup =======================================================================

proj_dir <- "/gpfs/work2/0/einf1049/scratch/sdefina/PhD"

subj_dir <- "/gpfs/work2/0/einf1049/data/mega_analysis/qdecr"

data_dir <- file.path(proj_dir, "data")
outp_dir <- file.path(proj_dir, "ELS-GWC-10y", "results")

pheno_file <- file.path(data_dir, "ELS_brain_sample_rev1.rds")

folder_ids <- readRDS(pheno_file)$data$folders_f09

hemis <- c("lh", "rh")

n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = 1))
hemi_n <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID', unset = 1))

# Build =======================================================================

ss <- build_supersubject(
    subj_dir     = subj_dir,
    folder_ids   = folder_ids,
    supsubj_dir  = file.path(outp_dir, "ss"),
    measure      = "w_g.pct",
    hemi         = hemis[hemi_n],
    n_cores      = n_cores,
    fs_template  = "fsaverage",
    error_cutoff = 20,
    save_rds     = TRUE,
    verbose      = TRUE
)


