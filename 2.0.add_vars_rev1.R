library(mice)
library(dplyr)

proj_dir <- "/gpfs/work2/0/einf1049/scratch/sdefina/PhD"

data_dir <- file.path(proj_dir, "data")

final_sample <- readRDS(file.path(data_dir, 'ELS_brain_sample.rds'))

# ---- Euler numbers: complete, identical across imputations ----
euler <- read.csv(file.path(data_dir, 'f09_freesurfer_v6_qa_surfaceholes.csv')) |>
  transmute(IDC = as.integer(sub("^sub-", "", idc)),
            euler_rh = F09_rh,
            euler_lh = F09_lh) |>
  filter(IDC %in% final_sample$data$IDC)

stopifnot(!anyDuplicated(euler$IDC))  # or the join will expand rows

stress_vars <- c("prenatal_stress", "postnatal_stress")
                     
common_domains <- c("life_events", "contextual_risk", "parental_risk", "interpersonal_risk")
pre_domains <-paste("pre", common_domains, sep = "_")
pos_domains <-paste("post", c(common_domains, "direct_victimization"), sep = "_")

to_z <- c(stress_vars, pre_domains, pos_domains)


long <- complete(final_sample, "long", include = TRUE) |>
  mutate(.impn = as.integer(as.character(.imp))) |>
  left_join(euler, by = "IDC")

# one set of constants for all imputations:
# average of the within-imputation means and SDs
cons <- long |>
  filter(.impn > 0) |>
  group_by(.impn) |>
  summarise(across(all_of(to_z), list(m = \(x) mean(x), s = \(x) sd(x))),
            .groups = "drop") |>
  select(-.impn) |>
  summarise(across(everything(), mean))

final_sample <- long |>
  mutate(across(all_of(to_z),
                \(x) (x - cons[[paste0(cur_column(), "_m")]]) /
                  cons[[paste0(cur_column(), "_s")]],
                .names = "{.col}_z")) |>
  mutate(across(all_of(paste0(stress_vars, "_z")), \(x) x^2, .names = "{.col}_sq")) |>
  select(-.impn) |>
  as.data.frame() |>
  as.mids()

sum(!final_sample$data$IDC %in% euler$IDC) # any missing Euler numbers?

# sanity
with(final_sample, lm(prenatal_stress_z ~ 1)) |> pool()   # mean ~0

summary(complete(final_sample, 1)[, c("euler_lh","euler_rh","prenatal_stress_z_sq")])

saveRDS(final_sample, file.path(data_dir, "ELS_brain_sample_rev1.rds"))
# income_once / m_education / p_education
