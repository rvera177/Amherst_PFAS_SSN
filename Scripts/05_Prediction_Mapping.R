#ok we finished fitting the models in Script 04_PFAS_SSN_model_selection!!
#Now, moving on to plotting all the model fits onto the NHDV2-HR flowlines

# ---- 1. Setup and load objects from script 04 ----------------------------------
library(sf)
library(tidyverse)
library(SSN2)
library(patchwork)
library(wesanderson)
library(scales)

# Run from the project root (the folder that contains data/ and scripts/); all paths are relative to data/
if (basename(getwd()) != "data") setwd("data")
source("../scripts/00 PFAS naming.R")  # PFAS compounds, functional groups and column-naming rules

for (p in c("ggridges", "ggdist", "ggrepel")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Please install.packages('", p, "')")
}

# Use the objects already in the session, otherwise read what script 04 saved
for (nm in c("ssn_obj_list", "fit_model_ls_list", "best_models_list",
             "final_key_compounds_list", "diagnostics_plot_ls_list")) {
  if (!exists(nm)) assign(nm, readRDS(file.path("../outputs", paste0(nm, ".RDS"))))
}

out_dir <- "../figs/PFAS_maps_HR"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Knightly-removed sets go to figs/Knightly Removed Results folder so they don't get mixed with other models
event_dir <- function(ev) {
  d <- if (grepl("_noKnightly$", ev)) file.path(dirname(out_dir), "Knightly Removed Results", ev)
  else file.path(out_dir, ev)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}


# ---- 2.1. Compute AIC-weighted average predictions per compound -----
# For each compound: predict at each "preds" point from every
# retained model in its suite, weight each model's fitted value by
# its AIC_weight_i (already summing to 1 within a compound's set),
# and sum to get the model-averaged prediction.
join_key <- "reach_id"
# What variables were used in the models?
cat("\nVariables in first compound's first model:\n")
print(all.vars(fit_model_ls_list[[1]]$fit_model_ls[[1]][[1]]$formula))

# What variables are in preds?
cat("\nVariables in preds:\n")
print(names(ssn_obj_list[[1]]$preds_covariates_std))


weighted_preds_all_list <- fit_model_ls_list |>
  purrr::imap(function(ev, event_name) {
    
    fit_model_ls         <- ev$fit_model_ls
    best_PFAS_models     <- best_models_list[[event_name]]
    preds_covariates_std <- ssn_obj_list[[event_name]]$preds_covariates_std
    
    # Helper function to get weighted predictions for one compound
    get_weighted_preds <- function(compound) {
      mods    <- fit_model_ls[[compound]]
      weights <- best_PFAS_models[[compound]]$AIC_weight_i  # same row order as mods
      
      weighted_long <- purrr::map2_dfr(mods, weights, function(m, w) {
        SSN2::augment(m, newdata = "preds", pred.type = "preds") |>
          sf::st_drop_geometry() |>
          dplyr::transmute(pid = as.numeric(pid), weighted_pred = .fitted * w)
      })
      
      weighted_long |>
        dplyr::group_by(pid) |>
        dplyr::summarise(pred_val = sum(weighted_pred, na.rm = TRUE), .groups = "drop") |>
        dplyr::mutate(compound = compound)
    }
    
    key_compounds <- names(fit_model_ls)  # all compounds for this event
    
    weighted_preds_event <- purrr::map_dfr(key_compounds, get_weighted_preds)
    
    # Attach the join key (reach_id) from the prediction points
    pred_id_lookup <- preds_covariates_std |>
      sf::st_drop_geometry() |>
      dplyr::select(pid, dplyr::all_of(join_key)) |>
      dplyr::mutate(pid = as.numeric(pid))
    
    weighted_preds_event <- weighted_preds_event |>
      dplyr::left_join(pred_id_lookup, by = "pid") |>
      dplyr::mutate(event_name = event_name)
    weighted_preds_event
  })

# Combine all events
weighted_preds_all <- dplyr::bind_rows(weighted_preds_all_list)

# Wide format, with one column per compound, one row per join_key for each sampling event
weighted_preds_wide <- weighted_preds_all |>
  dplyr::select(-pid) |>
  tidyr::pivot_wider(
    names_from = compound, 
    values_from = pred_val,
    names_glue = "{compound}_pred",
    id_cols = c(event_name, dplyr::all_of(join_key))) |>
  dplyr::distinct(event_name, dplyr::across(dplyr::all_of(join_key)), .keep_all = TRUE)

cat("Weighted predictions wide format:", nrow(weighted_preds_wide), "rows\n")
head(weighted_preds_wide)

# ---- 2.2. Join weighted predictions onto edges per event ---------
edges_with_preds_list <- ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    ssn_obj_obspreds_std <- ssn_data$ssn_obj_obspreds_std
    
    # Get predictions for this event only
    event_preds <- weighted_preds_wide |>
      dplyr::filter(event_name == !!event_name) |>
      dplyr::select(-event_name)  # Remove event_name col for join
    
    if (nrow(event_preds) == 0) {
      cat("Event ", event_name, " — no predictions to join\n")
      return(NULL)
    }
    
    # Join predictions onto edges for this event
    edges_with_preds <- ssn_obj_obspreds_std$edges |>
      dplyr::left_join(event_preds, by = join_key)
    
    pred_cols_present <- grep("_pred$", names(edges_with_preds), value = TRUE)
    cat("Event ", event_name, " — pred columns joined:", length(pred_cols_present), "\n")
    
    edges_with_preds
  })

# Combine edges from all events
edges_with_preds <- dplyr::bind_rows(edges_with_preds_list)

pred_cols_present <- grep("_pred$", names(edges_with_preds), value = TRUE)
cat("\nTotal pred columns in combined edges:", length(pred_cols_present), "\n")

# ---- 2.3. Pre-compute shared scale_max per base_compound (always in ng/L) ----
# Takes the maximum 0.99 quantile across both raw and log1p versions so
# RAW_PFOA and LOG_PFOA maps are on an identical color scale.

shared_scale_max_list <- ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    fit_model_ls      <- fit_model_ls_list[[event_name]]$fit_model_ls
    best_PFAS_models  <- best_models_list[[event_name]]
    obs_covariates_s  <- ssn_data$obs_covariates_s
    
    # Get edges with predictions for this event
    edges_event <- edges_with_preds_list[[event_name]]
    
    if (is.null(edges_event)) {
      cat("Event ", event_name, " — no edges to process\n")
      return(list())
    }
    shared_scale_max <- list()
    
    for (compound in names(fit_model_ls)) {
      is_log1p      <- startsWith(compound, "log1p_")
      base_compound <- ifelse(is_log1p, sub("^log1p_", "", compound), compound)
      pred_col      <- paste0(compound, "_pred")
      
      if (!pred_col %in% names(edges_event)) next
      
      preds <- edges_event[[pred_col]]
      if (is_log1p) preds <- expm1(preds)   # back-transform to ng/L
      
      obs_vals <- obs_covariates_s[[base_compound]]
      vals <- c(preds, obs_vals)
      qval <- quantile(vals, 0.99, na.rm = TRUE)
      
      # Keep the larger of the two (raw vs log1p)
      if (is.null(shared_scale_max[[base_compound]])) {
        shared_scale_max[[base_compound]] <- qval
      } else {
        shared_scale_max[[base_compound]] <- max(shared_scale_max[[base_compound]], qval)
      }
    }
    
    cat("Event ", event_name, " — computed scale_max for ", 
        length(shared_scale_max), " compounds\n", sep = "")
    shared_scale_max
  })

# Example: access for event S3
cat("\nShared scale_max for S3:\n")
print(unlist(shared_scale_max_list[["S3"]]))

# ---- 3. Per-compound maps for each event --------

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    fit_model_ls      <- fit_model_ls_list[[event_name]]$fit_model_ls
    best_PFAS_models  <- best_models_list[[event_name]]
    obs_covariates_s  <- ssn_data$obs_covariates_s
    shared_scale_max  <- shared_scale_max_list[[event_name]]
    
    edges_event <- edges_with_preds_list[[event_name]]
    
    if (is.null(edges_event)) {
      cat("Event ", event_name, " — no edges to map\n")
      return(NULL)
    }
    
    # Create event-specific output directory
    out_dir_event <- file.path(out_dir, event_name)
    if (!dir.exists(out_dir_event)) dir.create(out_dir_event, showWarnings = FALSE)
    
    pal <- colorRampPalette(c("#012A4A", "#014F86",
                              wes_palette("Zissou1", type = "continuous"),
                              "#8B0000"))(256)
    
    # Get all response vars (both raw and log1p)
    all_response_vars <- c(
      names(fit_model_ls)[!startsWith(names(fit_model_ls), "log1p_")],
      names(fit_model_ls)[startsWith(names(fit_model_ls), "log1p_")]) |> unique()
    
    for (compound in all_response_vars) {
      pred_col <- paste0(compound, "_pred")
      
      # Skip if no prediction for this compound
      if (!pred_col %in% names(edges_event)) {
        next
      }
      
      # Scale detection and display setup -
      is_log1p      <- startsWith(compound, "log1p_")
      base_compound <- ifelse(is_log1p, sub("^log1p_", "", compound), compound)
      obs_col       <- base_compound
      prefix        <- ifelse(is_log1p, "LOG", "RAW")
      
      # Back-transform log1p predictions to ng/L for display
      plot_edges <- edges_event
      if (is_log1p) {
        plot_edges[[pred_col]] <- expm1(plot_edges[[pred_col]])
      }
      
      scale_min <- 0
      scale_max <- shared_scale_max[[base_compound]]
      
      if (is.na(scale_max)) {
        message("Skipping ", compound, " — no scale_max computed")
        next
      }
      
      best_model_info <- best_PFAS_models[[compound]] |> slice(1)
      pseudo_r2  <- best_model_info$pseudo_r2_final
      predictors <- best_model_info$predictor_var
      
      unit_txt    <- unit_of(base_compound)
      scale_label <- ifelse(is_log1p, paste0(unit_txt, "\n(back-transformed)"), unit_txt)
      
      subtitle <- paste0(
        "[", prefix, " model]  ",
        "R\u00b2 = ", round(pseudo_r2, 3),
        "\nPredictors: ", predictors)
      
      p <- ggplot() +
        geom_sf(data = plot_edges,
                aes(color = .data[[pred_col]]), linewidth = 1.5) +
        geom_sf(data = obs_covariates_s,
                aes(color = .data[[obs_col]]),
                shape = 21, fill = "white", size = 2, stroke = 2.5,
                show.legend = FALSE) +
        scale_color_gradientn(
          colors   = pal,
          limits   = c(scale_min, scale_max),
          oob      = scales::squish,
          na.value = "grey80",
          name     = scale_label) +
        guides(color = guide_colorbar(
          barwidth       = grid::unit(0.6, "cm"),
          barheight      = grid::unit(6,   "cm"),
          label.theme    = element_text(size = 12),
          title.theme    = element_text(size = 13, face = "bold"),
          title.position = "top")) +
        coord_sf(datum = sf::st_crs(4326)) +
        labs(title    = paste0("[", prefix, "] Predicted ", base_compound),
             subtitle = subtitle) +
        theme_classic() +
        theme(
          plot.title      = element_text(size = 18, face = "bold", hjust = 0.5),
          plot.subtitle   = element_text(size = 10, hjust = 0.5, face = "italic",
                                         margin = margin(b = 10)),
          legend.title    = element_text(size = 13, face = "bold"),
          legend.text     = element_text(size = 12),
          legend.position = "right",
          axis.text.x     = element_text(size = 9, angle = 45, hjust = 1),
          axis.text.y     = element_text(size = 9))
      
      full_path <- file.path(out_dir_event, paste0(prefix, "_", base_compound, "_HR_map.png"))
      ggsave(filename = full_path, plot = p, width = 8, height = 6, dpi = 300)
      
      if (file.exists(full_path)) {
        message("Saved: ", basename(full_path))
      } else {
        warning("File NOT found after save: ", full_path)
      }
    }
    
    cat("Event ", event_name, " — maps completed\n", sep = "")
    NULL
  })

# ---- 4. Obs vs Predicted scatter plots with R², AIC, RMSPE, Bias ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    best_PFAS_models    <- best_models_list[[event_name]]
    diagnostics_plot_ls <- diagnostics_plot_ls_list[[event_name]]
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    scale_comparison_df <- final_key_compounds_list[[event_name]]$scale_comparison_df
    
    out_dir_event <- file.path(out_dir, event_name)
    if (!dir.exists(out_dir_event)) dir.create(out_dir_event, showWarnings = FALSE)
    
    for (compound in final_key_compounds) {
      
      is_log1p      <- startsWith(compound, "log1p_")
      base_compound <- ifelse(is_log1p, sub("^log1p_", "", compound), compound)
      prefix        <- ifelse(is_log1p, "LOG", "RAW")
      
      obspreds_raw <- diagnostics_plot_ls[[compound]]
      if (is.null(obspreds_raw)) next
      
      # ---- Pull AIC for BOTH scales of this compound ----------------------
      aic_raw <- tryCatch(
        best_PFAS_models[[base_compound]] |>
          dplyr::slice(1) |> dplyr::pull(AIC),
        error = \(e) NA_real_)
      
      aic_log <- tryCatch(
        best_PFAS_models[[paste0("log1p_", base_compound)]] |>
          dplyr::slice(1) |> dplyr::pull(AIC),
        error = \(e) NA_real_)
      
      # Pull RMSPE and Bias
      scale_row <- scale_comparison_df |>
        dplyr::filter(compound == base_compound)
      
      if (nrow(scale_row) == 0) next
      
      rmspe_display <- if (is_log1p) {
        scale_row |> dplyr::pull(rmspe_log1p_ng_per_L)
      } else {
        scale_row |> dplyr::pull(rmspe_raw)
      }
      
      bias_display <- if (is_log1p) {
        scale_row |> dplyr::pull(bias_log1p)
      } else {
        scale_row |> dplyr::pull(bias_raw)
      }
      
      rmspe_label <- if (is_log1p) "RMSE = " else "LOOCV RMSPE = "
      
      #Get R² and n observations
      pseudo_r2 <- tryCatch(
        best_PFAS_models[[compound]] |> dplyr::slice(1) |> dplyr::pull(pseudo_r2_final),
        error = \(e) NA_real_)
      
      model_avg_df <- obspreds_raw$obspreds_df |>
        dplyr::filter(pred_type == "AIC-weighted predictions")
      
      n_obs <- nrow(model_avg_df)
      unit_txt <- unit_of(base_compound)
      
      #annotation with R², n, AIC, RMSPE, Bias
      annot_label <- paste0(
        "R\u00b2 = ",                     format(round(pseudo_r2, 3), nsmall = 3),     "\n",
        "n = ",                           n_obs,                                       "\n",
        "AIC\u2081\u209a = ",             format(round(aic_log, 1), nsmall = 1),       "\n",
        "AIC\u1d63\u2090\u1d67 = ",       format(round(aic_raw, 1), nsmall = 1),       "\n",
        rmspe_label, format(round(rmspe_display, 2), nsmall = 2), paste0(" ", unit_txt, "\n"),
        "Bias = ",   format(round(bias_display, 2), nsmall = 2),  paste0(" ", unit_txt)
        )
      
      # Back-transform if log1p 
      if (is_log1p) {
        model_avg_df <- model_avg_df |>
          dplyr::mutate(observations = expm1(observations),
                        predictions  = expm1(predictions))
      }
      
      p <- ggplot(model_avg_df, aes(x = predictions, y = observations)) +
        geom_point(size = 3, alpha = 0.6, color = "steelblue") +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                    color = "red", linewidth = 1) +
        annotate("text",
                 x = Inf, y = -Inf,
                 label  = annot_label,
                 hjust  = 1.1, vjust = -0.3,
                 size   = 3.5, fontface = "bold",
                 color  = "black",
                 lineheight = 1.4) +
        labs(title    = paste0("[", prefix, "] Observed vs Predicted: ", base_compound),
             subtitle = ifelse(is_log1p,
                               paste0("log\u2081p model \u2014 axes back-transformed to ", unit_txt),
                               "Raw (untransformed) model"),
             x = paste0("Predicted (", unit_txt, ")"),
             y = paste0("Observed (", unit_txt, ")")) +
        theme_minimal() +
        theme(
          plot.title    = element_text(size = 14, face = "bold",  hjust = 0.5),
          plot.subtitle = element_text(size = 10, face = "italic", hjust = 0.5),
          axis.title    = element_text(size = 12, face = "bold"),
          axis.text     = element_text(size = 11)
        ) +
        coord_fixed(ratio = 1)
      
      full_path <- file.path(out_dir_event,
                             paste0(prefix, "_", base_compound, "_obspred_scatter.png"))
      ggsave(filename = full_path, plot = p, width = 6, height = 6, dpi = 300)
      
      if (file.exists(full_path)) {
        message("Saved: ", basename(full_path))
      } else {
        warning("File NOT found: ", full_path)
      }
    }
    
    NULL
  })   

# ---- 5. Assess leverage and influence of extreme sites per event ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    fit_model_ls        <- fit_model_ls_list[[event_name]]$fit_model_ls
    diagnostics_plot_ls <- diagnostics_plot_ls_list[[event_name]]
    
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    
    cat("\n════ Event: ", event_name, " ════\n", sep = "")
    
    # Process each final key compound
    for (compound in final_key_compounds) {
      
      diagnostics <- diagnostics_plot_ls[[compound]]
      
      if (is.null(diagnostics)) {
        message("  No diagnostics for ", compound)
        next
      }
      
      obspreds_df <- diagnostics$obspreds_df |>
        dplyr::filter(pred_type == "AIC-weighted predictions")
      
      if (nrow(obspreds_df) == 0) {
        message("  No obs/pred data for ", compound)
        next
      }
      
      # Calculate Cook's Distance threshold
      n <- nrow(obspreds_df)
      cooksd_threshold <- 4 / n
      
      # Identify high-leverage points
      high_leverage <- obspreds_df |>
        dplyr::filter(.hat > 0.3) |>
        dplyr::arrange(desc(.hat)) |>
        dplyr::mutate(compound = compound, event = event_name)
      
      if (nrow(high_leverage) > 0) {
        cat("\n  ", compound, " — High leverage points (.hat > 0.3):\n", sep = "")
        print(high_leverage |> 
                dplyr::select(pid, site_id, observations, predictions, .hat, .cooksd) |>
                head(10))
      }
    }
    
    NULL
  })


# ---- 6.1 Model Performance by Group (with R² and CV-RMSPE) ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    best_PFAS_models    <- best_models_list[[event_name]]
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    scale_comparison_df <- final_key_compounds_list[[event_name]]$scale_comparison_df
    
    out_dir_event <- file.path(out_dir, event_name)
    if (!dir.exists(out_dir_event)) dir.create(out_dir_event, showWarnings = FALSE)
    
    # Build performance_df
    performance_df <- purrr::map_dfr(
      final_key_compounds,
      function(cmp) {
        best_row <- best_PFAS_models[[cmp]] |> dplyr::slice(1)
        is_log1p      <- startsWith(cmp, "log1p_")
        base_compound <- ifelse(is_log1p, sub("^log1p_", "", cmp), cmp)
        
        data.frame(
          compound     = base_compound,
          response_var = cmp,
          better_scale = ifelse(is_log1p, "log1p", "raw"),
          pseudo_r2    = best_row$pseudo_r2_final,
          AIC          = best_row$AIC,
          stringsAsFactors = FALSE)
      }
    ) |>
      dplyr::left_join(pfas_family_lookup, by = "compound") |>
      dplyr::left_join(
        # join on compound only: scale_comparison_df$better_scale is the value BEFORE the
        # "within 5% -> raw" rule, so joining on it silently gave NA CV-RMSPE for those compounds
        scale_comparison_df |>
          dplyr::select(compound, rmspe_raw, rmspe_log1p_ng_per_L, cv_rmspe_raw, cv_rmspe_log1p),
        by = "compound") |>
      dplyr::mutate(
        cv_rmspe_final = ifelse(better_scale == "log1p", cv_rmspe_log1p, cv_rmspe_raw))
    
    # Order by R²
    compound_order <- performance_df |>
      dplyr::arrange(pseudo_r2) |> dplyr::pull(compound)
    
    performance_df <- performance_df |>
      dplyr::mutate(compound = factor(compound, levels = compound_order))
    
    # R² panel
    r2_panel <- ggplot(performance_df, aes(x = compound, y = pseudo_r2,
                                           color = family, shape = better_scale)) +
      geom_point(size = 3.5) +
      coord_flip() +
      scale_color_brewer(palette = "Set1") +
      labs(x = NULL, y = "Pseudo R² (REML refit)") +
      theme_bw(base_size = 11) +
      theme(legend.position = "none")
    
    # CV-RMSPE panel
    cv_rmspe_panel <- ggplot(performance_df, aes(x = compound, y = cv_rmspe_final,
                                                 color = family, shape = better_scale)) +
      geom_point(size = 3.5) +
      coord_flip() +
      scale_color_brewer(palette = "Set1") +
      scale_y_continuous(labels = scales::percent) +
      labs(x = NULL, y = "CV-RMSPE\n(error as % of mean)") +
      theme_bw(base_size = 11) +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    
    # Combine
    combined_perf <- r2_panel + cv_rmspe_panel +
      patchwork::plot_layout(guides = "collect") +
      patchwork::plot_annotation(
        title = paste0("[", event_name, "] Model fit and normalized error"))
    
    full_path <- file.path(out_dir_event, "ModelPerformance_R2_CVRMSPE.png")
    ggsave(combined_perf, filename = full_path, width = 11, height = 9, dpi = 300)
    message("Saved: ", basename(full_path))
    NULL
  })


# ---- 6.2 Ridge Plot ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    diagnostics_plot_ls <- diagnostics_plot_ls_list[[event_name]]
    out_dir_event <- file.path(out_dir, event_name)
    
    # Build obs/pred data
    obspred_dist_df <- purrr::map_dfr(
      final_key_compounds,
      function(cmp) {
        dat <- diagnostics_plot_ls[[cmp]]
        if (is.null(dat)) return(NULL)
        dat <- dat$obspreds_df |> dplyr::filter(pred_type == "AIC-weighted predictions")
        is_log1p <- startsWith(cmp, "log1p_")
        base_compound <- ifelse(is_log1p, sub("^log1p_", "", cmp), cmp)
        if (is_log1p) {
          dat <- dat |> dplyr::mutate(observations = expm1(observations),
                                      predictions  = expm1(predictions))
        }
        dplyr::bind_rows(
          data.frame(compound = base_compound, value = dat$observations, type = "Observed"),
          data.frame(compound = base_compound, value = dat$predictions, type = "Predicted"))
      }
    ) |>
      dplyr::left_join(pfas_family_lookup, by = "compound") |>
      dplyr::mutate(value = pmax(value, 0))
    
    if (nrow(obspred_dist_df) == 0) return(NULL)
    
    ridge_plot <- ggplot(obspred_dist_df, aes(x = value + 0.001, y = compound, fill = type, color = type)) +
      ggridges::geom_density_ridges(alpha = 0.45, scale = 0.85, rel_min_height = 0.005, linewidth = 0.3) +
      scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                    breaks = c(0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000)) +
      scale_fill_manual(values = c("Observed" = "#2166AC", "Predicted" = "#D6604D"), name = NULL) +
      scale_color_manual(values = c("Observed" = "#2166AC", "Predicted" = "#D6604D"), name = NULL) +
      labs(x = "Concentration (ng/L, log scale)", y = NULL,
           caption = "HI is unitless; CAT is in toxicity (\u00d710\u2076); all other values are ng/L",
           title = paste0("[", event_name, "] Observed vs predicted distributions")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "top", axis.text.y = element_text(size = 8),
            panel.grid.minor = element_blank())
    
    full_path <- file.path(out_dir_event, "RidgePlot_ObsPred.png")
    ggsave(ridge_plot, filename = full_path, width = 10, height = 12, dpi = 300)
    message("Saved: ", basename(full_path))
    NULL
  })


# ---- 6.3 Raincloud Plots (by family) ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    diagnostics_plot_ls <- diagnostics_plot_ls_list[[event_name]]
    out_dir_event <- file.path(out_dir, event_name)
    
    # Build data
    obspred_dist_df <- purrr::map_dfr(
      final_key_compounds,
      function(cmp) {
        dat <- diagnostics_plot_ls[[cmp]]
        if (is.null(dat)) return(NULL)
        dat <- dat$obspreds_df |> dplyr::filter(pred_type == "AIC-weighted predictions")
        is_log1p <- startsWith(cmp, "log1p_")
        base_compound <- ifelse(is_log1p, sub("^log1p_", "", cmp), cmp)
        if (is_log1p) {
          dat <- dat |> dplyr::mutate(observations = expm1(observations),
                                      predictions  = expm1(predictions))
        }
        dplyr::bind_rows(
          data.frame(compound = base_compound, value = dat$observations, type = "Observed"),
          data.frame(compound = base_compound, value = dat$predictions, type = "Predicted"))
      }
    ) |>
      dplyr::left_join(pfas_family_lookup, by = "compound") |>
      dplyr::mutate(value = pmax(value, 0.001))
    
    if (nrow(obspred_dist_df) == 0) return(NULL)
    
    families <- unique(obspred_dist_df$family)
    families <- families[!is.na(families)]
    
    for (fam in families) {
      fam_data <- obspred_dist_df |> dplyr::filter(family == fam)
      
      raincloud_plot <- ggplot(fam_data, aes(x = value + 0.001, y = compound, fill = type, color = type)) +
        ggdist::stat_halfeye(aes(slab_alpha = after_stat(pdf)), adjust = 0.7, width = 0.6,
                             point_color = NA, .width = 0, justification = -0.2) +
        geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.4,
                     position = position_nudge(y = -0.15)) +
        ggdist::stat_dots(side = "left", dotsize = 0.5, justification = 1.1,
                          binwidth = 0.05, position = position_nudge(y = -0.15)) +
        scale_x_log10(breaks = c(0.002, 0.01, 0.1, 1, 10, 100),
                      labels = c("ND", "0.01", "0.1", "1", "10", "100")) +
        scale_fill_manual(values = c("Observed" = "#2166AC", "Predicted" = "#D6604D")) +
        scale_color_manual(values = c("Observed" = "#2166AC", "Predicted" = "#D6604D")) +
        coord_flip() +
        labs(x = if (fam == "Toxicity index") "Value (HI unitless; CAT in toxic units \u00d710\u2076; log scale)"
             else "Concentration (ng/L, log scale)", y = NULL,
             title = paste0("[", event_name, "] ", fam),
             fill = NULL, color = NULL) +
        theme_bw(base_size = 12) +
        theme(legend.position = "top")
      
      full_path <- file.path(out_dir_event, paste0("Raincloud_", gsub(" ", "_", fam), ".png"))
      ggsave(raincloud_plot, filename = full_path, width = 8, height = 6, dpi = 300)
      message("  Saved: ", basename(full_path))
    }
    NULL
  })


# ---- 6.4 PCA Biplot ----

ssn_obj_list |>
  purrr::imap(function(ssn_data, event_name) {
    
    best_PFAS_models    <- best_models_list[[event_name]]
    final_key_compounds <- final_key_compounds_list[[event_name]]$final_key_compounds
    out_dir_event <- file.path(out_dir, event_name)
    
    # Build importance matrix
    rel_imp_ls <- purrr::map_dfr(final_key_compounds, function(cmp) {
      best_PFAS_models[[cmp]] |>
        dplyr::transmute(response_var = cmp, w = AIC_weight_i,
                         covariate = strsplit(predictor_var, " + ", fixed = TRUE)) |>
        tidyr::unnest(covariate) |>
        dplyr::group_by(response_var, covariate) |>
        dplyr::summarise(rel_imp = sum(w), .groups = "drop")
    })
    
    if (nrow(rel_imp_ls) == 0) return(NULL)
    
    rel_imp_matrix <- rel_imp_ls |>
      tidyr::pivot_wider(names_from = covariate, values_from = rel_imp, values_fill = 0) |>
      tibble::column_to_rownames("response_var") |> as.matrix()
    
    # A covariate with identical weight in every model (or never varying) carries no information for the PCA
    const_cols <- colnames(rel_imp_matrix)[apply(rel_imp_matrix, 2, sd) == 0]
    if (length(const_cols) > 0)
      message("  [", event_name, "] PCA: dropping constant covariate(s): ", paste(const_cols, collapse = ", "))
    rel_imp_matrix <- rel_imp_matrix[, apply(rel_imp_matrix, 2, sd) > 0, drop = FALSE]
    if (ncol(rel_imp_matrix) < 2 || nrow(rel_imp_matrix) < 3) return(NULL)   # not enough left for a biplot
    
    pca_res <- prcomp(rel_imp_matrix, scale. = FALSE)   # weights already share a 0-1 scale; scaling inflates covariates used by only one compound
    scores <- as.data.frame(pca_res$x) |>
      tibble::rownames_to_column("response_var") |>
      dplyr::mutate(compound = sub("^log1p_", "", response_var)) |>
      dplyr::left_join(pfas_family_lookup, by = "compound")
    
    loadings <- as.data.frame(pca_res$rotation) |> tibble::rownames_to_column("covariate")
    loadings <- loadings |>
      dplyr::mutate(len = sqrt(PC1^2 + PC2^2)) |>
      dplyr::slice_max(len, n = 10) |>  # keep only the label for the 10 most influential covariates
      dplyr::mutate(label = stringr::str_wrap(purrr::map_chr(covariate, pretty_cov), 22))
    
    arrow_scale <- min(
      (max(scores$PC1) - min(scores$PC1)) / (max(loadings$PC1) - min(loadings$PC1)),
      (max(scores$PC2) - min(scores$PC2)) / (max(loadings$PC2) - min(loadings$PC2))) * 0.8
    
    var_explained <- summary(pca_res)$importance[2, 1:2] * 100
    
    biplot_p <- ggplot() +
      geom_hline(yintercept = 0, color = "grey85") +
      geom_vline(xintercept = 0, color = "grey85") +
      geom_segment(data = loadings,
                   aes(x = 0, y = 0, xend = PC1 * arrow_scale, yend = PC2 * arrow_scale),
                   arrow = arrow(length = unit(0.2, "cm")), color = "grey40") +
      ggrepel::geom_text_repel(data = loadings, max.overlaps = Inf, box.padding = 0.5,
                               aes(PC1 * arrow_scale, PC2 * arrow_scale, label = label),
                               color = "grey30", size = 2.8, lineheight = 0.9) +
      geom_point(data = scores, aes(PC1, PC2, color = family), size = 3, position = position_jitter(width = 0.05, height = 0.05, seed = 1)) +
      ggrepel::geom_text_repel(data = scores, aes(PC1, PC2, label = compound, color = family), max.overlaps = Inf,
                               size = 3, show.legend = FALSE) +
      scale_color_brewer(palette = "Paired") +
      labs(x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
           y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
           color = "PFAS family",
           title = paste0("[", event_name, "] Covariate importance")) +
      theme_bw(base_size = 11) +
      coord_equal()
    
    full_path <- file.path(out_dir_event, "PCA_Biplot.png")
    ggsave(biplot_p, filename = full_path, width = 8, height = 7, dpi = 300)
    message("Saved: ", basename(full_path))
    NULL
  })

# ---- 7. Multipanel map figures as a patchwork ---------------------------------------
library(ggspatial)   # for the north arrow + scale bar

panel_events <- names(ssn_obj_list)   
panel_cap    <- c(PFAS40 = NA_real_)   #colour-scale caps in plot , for example c(PFAS40 = 60); NA = shared max
event_labels <- c(S1 = "Spatial 1", S3 = "Spatial 3", S4 = "Spatial 4", Sall = "All sampling events",
                  #versions with Knightly site removed
                  S3_noKnightly = "Spatial 3, Knightly removed", S4_noKnightly = "Spatial 4, Knightly removed",
                  Sall_noKnightly = "All sampling events, Knightly removed")

pal <- colorRampPalette(c("#012A4A", "#014F86", wes_palette("Zissou1", type = "continuous"), "#8B0000"))(256)
log_above <- 100 # compounds whose colour-scale maximum exceeds this get a log colour scale in the patchwork plot so we can see variation better
share_groups <- list(c("PFOA", "PFOS"))   # compounds that share colour-bar limits; the larger maximum wins

panel_smax <- function(base, ev) {
  grp   <- Filter(\(g) base %in% g, share_groups)
  bases <- if (length(grp)) grp[[1]] else base
  vals  <- vapply(bases, function(b) {
    cap <- unname(panel_cap[b])
    if (length(cap) == 1 && !is.na(cap)) return(cap)
    v <- shared_scale_max_list[[ev]][[b]]
    if (is.null(v)) NA_real_ else unname(v)
  }, numeric(1))
  max(vals, na.rm = TRUE)
}

make_scatter <- function(resp, event_name, use_log, brks, small = TRUE) {
  df <- diagnostics_plot_ls_list[[event_name]][[resp]]$obspreds_df |>
    dplyr::filter(pred_type == "AIC-weighted predictions")
  if (startsWith(resp, "log1p_"))
    df <- dplyr::mutate(df, observations = expm1(observations), predictions = expm1(predictions))
  lim <- max(df$observations, df$predictions, na.rm = TRUE)
  sc  <- function(...) if (use_log)
    scale_x_continuous(limits = c(0, lim), breaks = brks[brks <= lim],
                       transform = scales::pseudo_log_trans(sigma = 1, base = 10))
  else scale_x_continuous(limits = c(0, lim))
  sy  <- if (use_log)
    scale_y_continuous(limits = c(0, lim), breaks = brks[brks <= lim],
                       transform = scales::pseudo_log_trans(sigma = 1, base = 10))
  else scale_y_continuous(limits = c(0, lim))
  ggplot(df, aes(predictions, observations)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
    geom_point(size = if (small) 0.9 else 1.6, alpha = 0.7, color = "steelblue") +
    sc() + sy + coord_fixed() +
    labs(x = "Predicted", y = "Observed") +
    theme_minimal(base_size = 7) +
    theme(plot.background  = element_rect(fill = "white", color = "grey70", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          axis.title       = element_text(size = 6),
          plot.margin      = margin(2, 3, 2, 2))
}

make_panel <- function(base, event_name, big = FALSE, with_scatter = FALSE) {
  resp <- intersect(c(base, paste0("log1p_", base)),
                    final_key_compounds_list[[event_name]]$final_key_compounds)[1]   # the better scale
  if (is.na(resp)) return(NULL)                                  # no retained model in this set
  pred_col <- paste0(resp, "_pred")
  edges    <- edges_with_preds_list[[event_name]]
  if (startsWith(resp, "log1p_")) edges[[pred_col]] <- expm1(edges[[pred_col]])   # back-transform
  obs <- ssn_obj_list[[event_name]]$obs_covariates_s |>
    dplyr::group_by(locID) |>                                    # repeat visits share a location: plot the site mean
    dplyr::summarise(value = mean(.data[[base]], na.rm = TRUE), .groups = "drop")
  info <- best_models_list[[event_name]][[resp]] |> dplyr::slice(1)
  cap  <- unname(panel_cap[base])
  smax <- panel_smax(base, event_name)
  use_log <- smax > log_above
  brks    <- c(0, 1, 10, 100, 1000)
  brks    <- brks[brks <= smax]
  
  p <- ggplot() +
    geom_sf(data = edges, aes(color = .data[[pred_col]]), linewidth = if (big) 1.3 else 1) +
    geom_sf(data = obs, aes(color = value), shape = 21, fill = "white",
            size = if (big) 2.2 else 1.6, stroke = if (big) 2 else 1.4, show.legend = FALSE) +
    scale_color_gradientn(colors = pal, limits = c(0, smax), oob = scales::squish,
                          na.value = "grey80",
                          name = paste0(stringr::str_wrap(unit_of(base), 12),
                                        if (use_log) "\n(log scale)" else ""),
                          transform = if (use_log) scales::pseudo_log_trans(sigma = 1, base = 10) else "identity",
                          breaks = if (use_log) brks else waiver()) +
    guides(color = guide_colorbar(barwidth = grid::unit(0.4, "cm"),
                                  barheight = grid::unit(if (big) 7 else 3.5, "cm"),
                                  title.position = "top")) +
    labs(title = base, subtitle = paste0("R\u00b2 = ", format(round(info$pseudo_r2_final, 2), nsmall = 2))) +
    theme_void(base_size = 11) +
    theme(plot.title    = element_text(face = "bold", hjust = 0.5, size = if (big) 15 else 12),
          plot.subtitle = element_text(hjust = 0.5, size = 9),
          legend.title  = element_text(face = "bold", size = 9),
          legend.text   = element_text(size = 8))
  if (with_scatter) {
    sc <- make_scatter(resp, event_name, use_log, brks, small = !big)
    bb <- sf::st_bbox(edges)
    w  <- as.numeric(bb["xmax"] - bb["xmin"]);  h <- as.numeric(bb["ymax"] - bb["ymin"])
    p  <- p + annotation_custom(ggplot2::ggplotGrob(sc),
                                xmin = as.numeric(bb["xmin"]) + 0.48 * w, xmax = as.numeric(bb["xmax"]),
                                ymin = as.numeric(bb["ymin"]),            ymax = as.numeric(bb["ymin"]) + 0.45 * h)
  }
  if (big) p <- p +
    annotation_north_arrow(location = "tl", style = north_arrow_minimal(text_size = 8),
                           height = unit(0.8, "cm"), width = unit(0.8, "cm")) +
    annotation_scale(location = "bl", width_hint = 0.3, text_size = 8)
  list(plot = p, predictors = paste0("**", base, ":** ", pretty_cov(info$predictor_var)))
}

fig_specs <- list(
  PFAS40_CAT_HI           = list(keys = c("PFAS40", "CAT", "HI"),
                                 w = 14, h = 8,
                                 layout = \(p) p$PFAS40 + (p$CAT / p$HI) + plot_layout(widths = c(2, 1))),
  PFAS40_PFOA_PFOS        = list(keys = c("PFAS40", "PFOA", "PFOS"),
                                 w = 14, h = 8,
                                 layout = \(p) p$PFAS40 + (p$PFOA / p$PFOS) + plot_layout(widths = c(2, 1))),
  PFAS40_CAT_HI_PFOA_PFOS = list(keys = c("PFAS40", "CAT", "HI", "PFOA", "PFOS"),
                                 w = 15, h = 9,
                                 layout = \(p) p$PFAS40 + ((p$CAT | p$HI) / (p$PFOA | p$PFOS)) +
                                   plot_layout(widths = c(1.2, 1)))
)
for (ev in panel_events) {
  if (is.null(edges_with_preds_list[[ev]])) next
  ev_lab <- if (ev %in% names(event_labels)) event_labels[[ev]] else ev
  n_obs  <- nrow(ssn_obj_list[[ev]]$obs_covariates_s)
  out_dir_event <- file.path(out_dir, ev)
  if (!dir.exists(out_dir_event)) dir.create(out_dir_event, showWarnings = FALSE)
  
  for (with_sc in c(FALSE, TRUE)) {
    panels <- purrr::set_names(c("PFAS40", "CAT", "HI", "PFOA", "PFOS")) |>
      purrr::map(\(b) make_panel(b, ev, big = (b == "PFAS40"), with_scatter = with_sc))
    sfx <- if (with_sc) "_scatter" else ""
    
    for (nm in names(fig_specs)) {
      spec <- fig_specs[[nm]]
      if (any(vapply(panels[spec$keys], is.null, logical(1)))) {
        message("Skipping ", nm, sfx, " for ", ev, ": a compound has no retained model"); next
      }
      p_list <- purrr::map(panels[spec$keys], "plot")
      preds  <- purrr::map_chr(panels[spec$keys], "predictors")
      fig <- spec$layout(p_list) +
        plot_annotation(
          title    = "Predicted PFAS \u2014 Mill River watershed",
          subtitle = paste0(ev_lab, " (", n_obs, " samples) \u00b7 tailup exponential SSN model"),
          caption  = paste0(
            "Circles = observed (site mean across events); stream colour = model-averaged prediction, ",
            "back-transformed where a log1p model was selected.",
            if (with_sc) " Insets: observed vs AIC-weighted predicted (dashed = 1:1)." else "",
            "<br>Top-ranked model predictors:<br>",
            paste(preds, collapse = "<br>")),
          theme = theme(plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
                        plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40"),
                        plot.caption  = ggtext::element_markdown(size = 8, hjust = 0, lineheight = 1.2)))
      ggsave(file.path(out_dir_event, paste0("Multipanel_", nm, sfx, "_", ev, ".png")),
             fig, width = spec$w, height = spec$h, dpi = 400)
      message("Saved: Multipanel_", nm, sfx, "_", ev, ".png")
    }
  }
}


# ---- 8. Supplement: top-ranked models and near misses (ML AIC from the selection step) ----
# The retained covariate set in the main text is every model within 2 AIC units of the best. This table and
# figure also show models that just missed that cutoff, so readers can see how decisive each choice was.
# AIC is only compared within one event and response variable, and every model there was fit by ML
# to the same data with the same random terms, so the comparison is valid.
near_miss_delta  <- 4    # show models within this many AIC units of the best
max_models_shown <- 10   # per compound
si_compounds     <- c("PFAS40", "CAT", "HI", "PFOA", "PFOS")
si_fig_dir       <- "../figs/SI_model_selection"
si_table_dir     <- "../outputs/SI_tables"
dir.create(si_fig_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(si_table_dir, showWarnings = FALSE, recursive = TRUE)

near_miss_tbl <- purrr::imap_dfr(ssn_obj_list, function(ssn_data, ev) {
  fits_all <- readRDS(file.path("../outputs", paste0(ev, "_PFAS_ssn_fits_all.RDS")))
  fits_all |>
    dplyr::filter(response_var %in% final_key_compounds_list[[ev]]$final_key_compounds,
                  !is.na(AIC)) |>
    dplyr::group_by(response_var) |>
    dplyr::arrange(AIC, .by_group = TRUE) |>
    dplyr::mutate(delta_AIC      = AIC - min(AIC),
                  AIC_weight_all = exp(-0.5 * delta_AIC) / sum(exp(-0.5 * delta_AIC)),
                  model_rank     = dplyr::row_number(),
                  status         = ifelse(delta_AIC < 2, "retained (\u0394AIC < 2)", "near miss")) |>
    dplyr::filter(delta_AIC <= near_miss_delta,
                  delta_AIC < 2 | dplyr::row_number() <= max_models_shown) |>
    dplyr::ungroup() |>
    dplyr::transmute(
      event         = ev,
      compound      = sub("^log1p_", "", response_var),
      scale         = ifelse(startsWith(response_var, "log1p_"), "log1p", "raw"),
      model_rank,
      predictors    = purrr::map_chr(predictor_var, pretty_cov),
      predictor_var,
      AIC           = round(AIC, 2),
      delta_AIC     = round(delta_AIC, 2),
      AIC_weight_all = round(AIC_weight_all, 3),   # weight among ALL fitted formulas, not just the retained set
      pseudo_r2_ML  = round(pseudo.r.squared, 3),  # ML value; near misses were not refit by REML
      status)
})
readr::write_csv(near_miss_tbl, file.path(si_table_dir, "SI_near_miss_models.csv"))

for (ev in unique(near_miss_tbl$event)) {
  d <- near_miss_tbl |>
    dplyr::filter(event == ev, compound %in% si_compounds) |>
    dplyr::mutate(compound = factor(compound, levels = si_compounds),
                  label    = paste0(model_rank, ". ", stringr::str_wrap(predictors, 48))) |>
    dplyr::arrange(compound, dplyr::desc(model_rank))
  if (nrow(d) == 0) next
  d$label_f <- factor(d$label, levels = unique(d$label))   # rank 1 ends up at the top of each panel
  d$status  <- factor(d$status, levels = c("retained (\u0394AIC < 2)", "near miss"))   # legend order
  d$key <- factor(paste(d$compound, d$label, sep = "|"), levels = unique(paste(d$compound, d$label, sep = "|")))
  n_panels  <- dplyr::n_distinct(d$compound)
  
  p <- ggplot(d, aes(delta_AIC, key, color = status)) +
    geom_vline(xintercept = 2, linetype = "dashed", color = "grey50") +
    geom_segment(aes(x = 0, xend = delta_AIC, yend = key), linewidth = 0.4, alpha = 0.5) +
    geom_point(size = 2.8) +
    scale_x_continuous(limits = c(0, near_miss_delta), breaks = 0:near_miss_delta,
                       expand = expansion(mult = c(0.02, 0.05))) +
    scale_color_manual(values = c("retained (\u0394AIC < 2)" = "#2166AC", "near miss" = "#D6604D"), name = NULL) +
    facet_grid(compound ~ ., scales = "free_y", space = "free_y") +
    scale_y_discrete(labels = \(x) sub("^[^|]*\\|", "", x)) +
    labs(x = "\u0394AIC from the best model (ML)", y = NULL,
         title = paste0("[", ev, "] Top-ranked models and near misses"),
         caption = paste0("Dashed line = retention cutoff (\u0394AIC = 2). Models within \u0394AIC \u2264 ",
                          near_miss_delta, ", at most ", max_models_shown, " per compound.")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 7, lineheight = 0.9),
          strip.text.y = element_text(angle = 0, face = "bold"),
          theme(plot.title.position = "plot", plot.caption.position = "plot"))
  
  ggsave(file.path(si_fig_dir, paste0("SI_near_miss_models_", ev, ".png")),
         p, width = 10, height = 0.42 * nrow(d) + 0.5 * n_panels + 1.5, dpi = 300)
  message("Saved: SI_near_miss_models_", ev, ".png")
}



