Sys.setenv(RETICULATE_PYTHON = path.expand("~/.virtualenvs/r-reticulate/bin/python"))
reticulate::use_virtualenv(path.expand("~/.virtualenvs/r-reticulate"), required = TRUE)

reticulate::py_config()

system('
module load 2025
module load Xvfb/21.1.18-GCCcore-14.2.0

Xvfb :99 -screen 0 1280x1024x24 &
export DISPLAY=:99
sleep 1')  # give Xvfb time to start

library(verywise)

# Arguments --------------------------------------------------------------------
proj_dir <- "/gpfs/work2/0/einf1049/scratch/sdefina/PhD"

frees_home <- "/home/genr/software/freesurfer/6.0.0/"

outp_dir <- file.path(proj_dir, "ELS-GWC-10y", "results")
plot_dir <- file.path(proj_dir, "ELS-GWC-10y", "plots")

fs_template <- "fsaverage"

# Explore ----------------------------------------------------------------------

explore_res <- function(model, measure, term='prenatal_stress_z', plot = TRUE) {
  stack <- 'stack2'
  
  res_dir <- file.path(outp_dir, model)
  
  # result summary
  coef <- lapply(list.files(res_dir, 
                            pattern = paste(measure, stack, 'coef.mgh$', sep='.'), 
                            full.names = TRUE), load.mgh)
  clust <- lapply(list.files(res_dir, 
                             pattern = paste(measure, stack, 'cache.*.ocn.mgh$', sep='.'),
                             full.names = TRUE), load.mgh)
  
  cat(cli::rule(left = paste('Left hemisphere', measure), right = model),'\n')
  print(tapply(coef[[1]], clust[[1]], summary)) # l
  cat(cli::rule(left = paste('Right hemisphere', measure), right = model),'\n')
  print(tapply(coef[[2]], clust[[2]], summary)) # r
  
  if (plot) {
    # interactive map
    plot_vw_map(
      res_dir   = res_dir,
      term      = term,
      measure   = measure,
      hemi      = 'both',
      surface   = 'inflated',
      threshold = 'cws',
      # roi_outline = roi_to_plot,
      title = paste(measure, '~', term), 
      fs_home = frees_home
    )
  }
  
  return(list(coef = coef, clust = clust))
}

pre <- explore_res('pre_confadj', 'w_g.pct', term='prenatal_stress_z')
pos <- explore_res('pos_confadj', 'w_g.pct', term='postnatal_stress_z')

# Plot -------------------------------------------------------------------------

plot_combined <- function(vrange = c(-0.50, 0.0), surf='inflated',cmap = NULL) {
  
  surf_name <- if (surf == 'inflated') 'infl' else 'pial'
  
  plots <- lapply(c('pre', 'pos'), function(period) {
    
    model <- paste0(period,'_confadj')
    term <- if (period == 'pre') 'prenatal_stress_z' else 'postnatal_stress_z'
    title <- if (period == 'pre') 'Prenatal stress' else 'Postnatal stress'
    
    plot_vw_map(
      res_dir   = file.path(outp_dir, model),
      term      = term,
      measure   = 'w_g.pct',
      hemi      = 'both',
      surface   = surf,
      threshold = 'cws',
      vmin = vrange[1], vmax = vrange[2],
      cmap = cmap,
      # roi_outline = roi_to_plot,
      title = title, 
      to_file = file.path(plot_dir, paste0(period,'Figure2.png')),
      fs_home = frees_home)
  })
  
  a_plot <- magick::image_read(plots[[1]])
  b_plot <- magick::image_read(plots[[2]])
  
  fig <- magick::image_append(c(a_plot, b_plot), stack = TRUE) # one under the other
  
  filename <- file.path(plot_dir, 'Figure2.png')
  
  # Save the final image
  magick::image_write(fig, filename)
}

plot_combined()

# ------------------------------------------------------------------------------

get_stress <- function(model, outp_dir, type='coef') {
  model_outp_dir <- file.path(outp_dir, model)
  
  ics = list.files(model_outp_dir, pattern=paste0('w_g.pct.stack2.',type), full.names = TRUE)
  ics
}

plot_coef_diff <- function(models = c('confadj','euleradj'), 
                           outp_file = NULL, title = NULL, mask = FALSE,
                           mode = 'plot', interactive = TRUE, limits = c(-10, 10)) {
  
  model1 <- models[1]
  model2 <- models[2]
  
  model1_stress <- get_stress(model1, outp_dir)
  model2_stress <- get_stress(model2, outp_dir)
  
  if (mode == 'plot') {
    
    if (interactive) { save_png <- NULL 
    } else {
      save_png <- file.path(plot_dir, outp_file)
    }
    
    if (mask) {
      masks <- get_stress(model1, outp_dir, 'cache')
      lh_mask <- load.mgh(masks[1]) != 0
      rh_mask <- load.mgh(masks[2]) != 0
    } else {
      lh_mask = NULL
      rh_mask = NULL
    }

    
    tdiff <- plot_vw_diff(lh_a = model1_stress[1], lh_b = model2_stress[1],
                          rh_a = model1_stress[2], rh_b = model2_stress[2],
                          label_a = model1, label_b = model2,
                          vmin = limits[1], vmax = limits[2],
                          lh_mask = lh_mask, 
                          rh_mask = rh_mask, 
                          fs_template = fs_template,
                          fs_home = frees_home,
                          title = title,
                          to_file = save_png,
                          surface = "infl")
  } else {
    cli::cli_rule(left=paste(model1, model2, sep='-'), right=measure)
    tdiff <- vw_diff(lh_a = model1_stress[1], lh_b = model2_stress[1],
                     rh_a = model1_stress[2], rh_b = model2_stress[2],
                     label_a = model1, label_b = model2, 
                     cutoffs = 0, digits=3)
  }
  return(tdiff)
}
plot_coef_diff(paste('pre', c('confadj','euleradj'), sep='_'), 
               interactive = FALSE, limits = c(-0.25, 0.25), mask = TRUE,
               outp_file = "preEuler-diff.png", title = "Prenatal stress coefficient difference (main - Eurler adjusted)")
plot_coef_diff(paste('pos', c('confadj','euleradj'), sep='_'), 
               interactive = FALSE, limits = c(-0.25, 0.25), mask = TRUE,
               outp_file = "posEuler-diff.png", title = "Postnatal stress coefficient difference (main - Eurler adjusted)")

plot_coef_diff(c('pre_confadj','pos_confadj'),
               interactive = FALSE, limits = c(-0.35, 0.35), 
               outp_file = "pre-pos.png", title = "Prenatal stress - postnatal stress coefficient")


plot_combined2 <- function(vrange = c(-0.50, 0.0), surf='inflated',cmap = NULL) {
  
  surf_name <- if (surf == 'inflated') 'infl' else 'pial'
  
  model <- 'mutualadj'
  figure_name <- 'mutualadj.png'
  
  plots <- lapply(c('pre', 'pos'), function(period) {

    term <- if (period == 'pre') 'prenatal_stress_z' else 'postnatal_stress_z'
    title <- if (period == 'pre') 'Prenatal stress' else 'Postnatal stress'
    
    plot_vw_map(
      res_dir   = file.path(outp_dir, model),
      term      = term,
      measure   = 'w_g.pct',
      hemi      = 'both',
      surface   = surf,
      threshold = 'cws',
      vmin = vrange[1], vmax = vrange[2],
      cmap = cmap,
      # roi_outline = roi_to_plot,
      title = title, 
      to_file = file.path(plot_dir, paste0(period,figure_name)),
      fs_home = frees_home)
  })
  
  a_plot <- magick::image_read(plots[[1]])
  b_plot <- magick::image_read(plots[[2]])
  
  fig <- magick::image_append(c(a_plot, b_plot), stack = TRUE) # one under the other
  
  filename <- file.path(plot_dir, figure_name)
  
  # Save the final image
  magick::image_write(fig, filename)
}

plot_combined2()

# Probe interaction ------------------------------------------------------------
# 
# library(ggplot2)
# library(patchwork)
# 
# ss_file <- file.path(data_dir, 'mega_ss')
# df_file <- file.path(data_dir, 'mega_pheno.rds')
# 
# df <- readRDS(df_file)
# data_list = imp2list(df)
# 
# verts <- list(area = list(lh = 27038, rh = 64825),
#               thickness = list(lh = 40009, rh = 5398))
# 
# plot_simple_slopes <- function(hemi, meas, model = 'ageint', term = 'att:age',
#                                x = 'age', z = 'att') {
#   
#   # Find the peak vertex
#   vi <- verts[[meas]][[hemi]]
#   
#   ss <- bigstatsr::big_attach(file.path(ss_file,
#                                         paste0(hemi, '.', meas,
#                                                '.fsaverage.supersubject.rds')))
#   
#   # Refit the model so I can use the vcov for prediciton 
#   model_template <- verywise:::precompile_model(
#     formula = as.formula(paste0('vw_',meas,
#                                 '~ att * age + sex + cohort + educm + psych_m + tobacco + age_m + (1 | idc) + (1 | site) + (1 | ethn)')), 
#     data_list = data_list, 
#     tmp_y = ss[, vi], measure = meas, weights = 'weights', REML = TRUE, verbose = TRUE)
#   
#   att_vals <- c(0, 3, 6, 9, 12)
#   att_labels <- c("0", "3 (mean)", "6 (+1SD)", "9", "12")
#   
#   att_colors <- c('0' = '#2472FC', 
#                   '3 (mean)' = '#3AA557', 
#                   '6 (+1SD)' = '#FFAA00', 
#                   '9' = '#F1610E', 
#                   '12' = '#880505')
#   
#   age_seq <- seq(min(data_list[[1]]$age, na.rm = TRUE),
#                  max(data_list[[1]]$age, na.rm = TRUE), length.out = 100)
#   
#   grid <- expand.grid(age = age_seq, att = att_vals)
#   
#   predict_avg_with_se <- function(fit, data, pred_grid) {
#     X_full <- model.matrix(delete.response(terms(fit)), data = data)
#     xbar   <- colMeans(X_full)
#     
#     b <- if (inherits(fit, "merMod")) lme4::fixef(fit) else coef(fit)
#     V <- as.matrix(vcov(fit))
#     
#     int_col <- term # grep(":", names(xbar), value = TRUE)  # e.g. "att:age" or "age:att"
#     
#     out <- t(sapply(seq_len(nrow(pred_grid)), function(i) {
#       xr <- xbar
#       xr["age"] <- pred_grid$age[i]
#       xr["att"] <- pred_grid$att[i]
#       if (length(int_col) > 0) xr[int_col] <- pred_grid$age[i] * pred_grid$att[i]
#       new_fit <- sum(xr * b)
#       se  <- sqrt(as.numeric(t(xr) %*% V %*% xr))
#       c(fit = new_fit, se = se)
#     }))
#     
#     cbind(grid, as.data.frame(out))
#   }
#   
#   preds_list <- lapply(seq_along(model_template), function(i) {
#     predict_avg_with_se(model_template[[i]], data_list[[i]], grid)
#   })
#   
#   n_obs <- nrow(data_list[[1]])
#   
#   pooled <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
#     ests <- sapply(preds_list, function(d) d$fit[i])
#     vars <- sapply(preds_list, function(d) d$se[i]^2)
#     p <- mice::pool.scalar(Q = ests, U = vars, n = n_obs, k = 1)
#     data.frame(grid[i, ], fit = p$qbar, se = sqrt(p$t), df = p$df)
#   }))
#   
#   pooled$att_level <- factor(att_labels[match(pooled$att, att_vals)], levels = att_labels)
#   pooled$lower <- pooled$fit - qt(0.975, pooled$df) * pooled$se
#   pooled$upper <- pooled$fit + qt(0.975, pooled$df) * pooled$se
#   
#   q1 <- quantile(ss[, vi], 0.15, na.rm = TRUE)
#   q3 <- quantile(ss[, vi], 0.85, na.rm = TRUE)
#   
#   p <- ggplot(pooled, aes(x = age, y = fit, color = att_level, fill = att_level)) +
#     geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.25, color = NA) +
#     geom_line(linewidth = 1) +
#     scale_color_manual(values = att_colors) +
#     scale_fill_manual(values = att_colors) +
#     labs(
#       x = "Age (years)",
#       y = paste("Predicted", meas, ' - vertex', vi, paste0('(',hemi,')')),
#       color = "ADHD score",
#       fill  = "ADHD score"
#     ) +
#     coord_cartesian(ylim = c(q1, q3)) +
#     theme_minimal()
#   
#   outp_file <- file.path(plot_dir, paste('simple.slopes',term,hemi,meas,'png', sep='.'))
#   ggsave(outp_file, 
#          plot = p, width = 8, height = 5, dpi = 400, device = ragg::agg_png)
#   
#   return(p)
# }
# 
# pa <- plot_simple_slopes('lh', 'area')
# pb <- plot_simple_slopes('rh', 'area')
# 
# pc <- plot_simple_slopes('lh', 'thickness')
# pd <- plot_simple_slopes('rh', 'thickness')
# 
# p_ex <- (pa + pb) / (pc + pd) +
#   plot_layout(guides = "collect") 
# 
# # p_ex
# 
# ggsave(file.path(plot_dir, paste('simple.slopes.att:age.png', sep='.')), 
#        plot = p_ex, width = 16, height = 10, dpi = 400, device = ragg::agg_png)
