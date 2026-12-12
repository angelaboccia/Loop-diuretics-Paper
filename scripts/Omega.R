# You need to run 'Cases selection and Descriptive analysis.R' script before running this script

# Package setup -----
library(PVomega)

# Omega analysis -----
## Helpers -----
run_omega_by_availability <- function(drug1_selected, drug2_selected,
                                      reac_selected, temp_drug, temp_reac,
                                      restrictions, availability_year,
                                      demo = Demo) {
  
  out <- data.table::data.table()
  demo_year <- data.table::copy(demo)[, year := as.numeric(substr(init_fda_dt, 1, 4))]
  
  year_pids <- unique(demo_year[year >= availability_year, primaryid])
  
  for (n in seq_along(restrictions)) {
    t <- restrictions[n]
    t_name <- names(t)
    t_pids <- unlist(t)
    
    df <- DiAna::omega_analysis(
      drug1_selected = lapply(drug1_selected, unlist),
      drug2_selected = lapply(drug2_selected, unlist),
      reac_selected = lapply(reac_selected, unlist),
      temp_drug = temp_drug,
      temp_reac = temp_reac,
      restriction = intersect(t_pids, year_pids),
      minimum_cases = 3
    )[, `:=`(nested = t_name, start_year = availability_year)]
    
    out <- data.table::rbindlist(list(out, df), fill = TRUE)
  }
  
  alpha_bonf <- .05 / (length(drug1_selected) * length(drug2_selected) * length(reac_selected))
  out[, omega_lower := log2(stats::qgamma(alpha_bonf / 2, shape = n111 + .5, rate = E111 + .5))]
  out[, omega_upper := log2(stats::qgamma(1 - alpha_bonf / 2, shape = n111 + .5, rate = E111 + .5))]
  out[, label_omega := paste0(round(omega, 2), " (", round(omega_lower, 2), "; ", round(omega_upper, 2), ") [", n111, "]")]
  out[, omega_signal := factor(ifelse(n111 < 3, "not enough cases", ifelse(omega_lower > 0, "SDR", "no SDR")),
                               levels = c("not enough cases", "no SDR", "SDR"), ordered = TRUE)]
  return(out)
}

render_forest_omega <- function(
    omega_df,
    row = "event",
    levs_row = c("Cardiac Arrhythmias", "Acute renal failure", "Syncope"),
    nested = "nested",
    show_legend = TRUE,
    custom_threshold = 0,
    text_size_legend = 15,
    text_size_axis = 15,
    text_size_strip = 15,
    dodge = .5,
    nested_colors = c("#F8766D", "#00BFC4"),
    legend_position = "right",
    point_size = 8,
    max_cases = NA,
    xcoord_lims = c(-1, 1),
    main = "Forest plot for Omega"
) {
  
  omega_df <- data.table::copy(omega_df)
  
  omega_df[, median := omega]
  omega_df[, lower  := omega_lower]
  omega_df[, upper  := omega_upper]
  
  vals <- omega_df[[nested]]
  
  omega_df[, nested_plot :=
             factor(
               vals,
               levels = c("Full dataset", "Cardiac failure Indication")
             )
  ]
  
  omega_df[[row]] <- factor(omega_df[[row]], levels = rev(levs_row))
  
  omega_df[, Significance :=
             factor(
               data.table::fifelse(
                 !is.na(lower) & lower > custom_threshold & n111 >= 3,
                 "Significance",
                 "Not significant"
               ),
               levels = c("Significance", "Not significant")
             )
  ]
  
  if (is.na(max_cases)) {
    max_cases <- max(c(1, omega_df$n111), na.rm = TRUE)
  }
  
  p <- ggplot2::ggplot(
    omega_df,
    ggplot2::aes(
      x = median,
      xmin = lower,
      xmax = upper,
      y = .data[[row]]
    )
  ) +
    
    ggplot2::geom_linerange(
      ggplot2::aes(
        group = nested_plot,
        colour = nested_plot
      ),
      position = ggplot2::position_dodge(dodge),
      linewidth = 1,
      show.legend = FALSE
    ) +
    
    ggplot2::geom_point(
      ggplot2::aes(
        group = nested_plot,
        shape = nested_plot,
        fill = nested_plot,
        size = n111,
        stroke = Significance
      ),
      colour = "black",
      position = ggplot2::position_dodge(dodge)
    ) +
    
    ggplot2::geom_vline(
      xintercept = custom_threshold,
      linetype = "dashed",
      linewidth = 1
    ) +
    
    ggplot2::scale_shape_manual(
      values = c(
        "Full dataset" = 21,
        "Cardiac failure Indication" = 24
      )
    ) +
    
    ggplot2::scale_fill_manual(
      values = nested_colors,
      drop = FALSE
    ) +
    
    ggplot2::scale_colour_manual(
      values = nested_colors,
      drop = FALSE
    ) +
    
    ggplot2::scale_size_continuous(
      range = c(2.5, 5.5),
      guide = "none"
    ) +
    
    ggplot2::scale_discrete_manual(
      aesthetics = "stroke",
      values = c(
        "Significance" = 1.5,
        "Not significant" = 0
      ),
      guide = "none"
    ) +
    
    ggplot2::scale_size_area(
      max_size = point_size,
      limits = c(0, max_cases),
      guide = "none"
    ) +
    
    ggplot2::scale_y_discrete(
      drop = FALSE
    ) +
    
    ggplot2::labs(
      x = expression(Omega),
      y = "",
      colour = NULL,
      fill = NULL,
      shape = NULL,
      stroke = NULL,
      title = main
    ) +
    
    ggplot2::guides(
      colour = "none",
      shape = "none",
      fill = ggplot2::guide_legend(
        override.aes = list(
          shape = c(21, 24),
          size = 5,
          colour = "black",
          stroke = 0
        )
      ),
      stroke = "none"
    ) +
    
    ggplot2::theme_bw(base_size = 15) +
    
    ggplot2::theme(
      text = ggplot2::element_text(size = 17, face = "bold"),
      axis.text = ggplot2::element_text(size = text_size_axis, face = "bold"),
      axis.text.y = ggplot2::element_text(angle = 45, hjust = .5, vjust = .5, size = 14),
      axis.title = ggplot2::element_text(size = text_size_axis, face = "bold"),
      axis.title.x = ggplot2::element_text(size = 18, face = "bold"),
      plot.title = ggplot2::element_text(size = 17, face = "bold", hjust = 0.5),
      strip.text = ggplot2::element_text(size = text_size_strip, face = "bold"),
      legend.title = ggplot2::element_text(size = 17, face = "bold"),
      legend.text = ggplot2::element_text(size = text_size_legend, face = "bold"),
      axis.text.x = ggplot2::element_text(size = 16, face = "bold"),
      legend.position = if (show_legend) legend_position else "none",
      panel.spacing.x = grid::unit(8, "mm")
    )
  
  if (all(!is.na(xcoord_lims))) {
    p <- p +
      ggplot2::scale_x_continuous(breaks = seq(-1, 1, by = 0.5)) +
      ggplot2::coord_cartesian(xlim = xcoord_lims, expand = FALSE)
  }
  
  g <- ggplot2::ggplotGrob(p)
  
  axis_cols <- unique(g$layout$l[grepl("^axis-l", g$layout$name)])
  axis_cols <- min(axis_cols)
  g$widths[axis_cols] <- grid::unit(38, "mm")
  
  return(p)
}

## Indication -----
Indi_diur <- copy(Indi)
indi <- "cardiac failure"
Indi_diur[indi_pt %in% indi_pt_selected, indi_pt := indi]

setDT(Indi_diur)

## Reactions -----
reac1 <- "Cardiac Arrhythmias"
reac2 <- "Acute renal failure"
reac3 <- "Syncope"

Reac_diur <- copy(Reac)
Reac_diur[pt %in% event_arr_final, pt := reac1]   # AR
Reac_diur[pt %in% event_ren_final, pt := reac2]   # REN
Reac_diur[pt %in% event_syn_final, pt := reac3]   # SYN

### Reaction manipulation -----
Reac_temp <- copy(Reac_diur)
reac_selected <- list(
  "Cardiac Arrhythmias" = as.list("Cardiac Arrhythmias"),
  "Acute renal failure" = as.list("Acute renal failure"),
  "Syncope" = as.list("Syncope"))

## Drugs -----
Drug_temp <- copy(Drug_GDMT_source)
Drug_temp[substance %in% diuretics,      substance := "Diuretics"]
Drug_temp[substance %in% ace_inhibitors, substance := "ACEi"]
Drug_temp[substance %in% arb,            substance := "ARB"]
Drug_temp[substance %in% arni,           substance := "ARNI"]
Drug_temp[substance %in% beta_blockers,  substance := "Beta-blockers"]
Drug_temp[substance %in% mra,            substance := "MRA"]
Drug_temp[substance %in% sglt,           substance := "SGLT-2"]

drug_selected_diur <- list("Diuretics" = as.list("Diuretics"))
drug_selected_ace  <- list("ACEi" = as.list("ACEi"))
drug_selected_arb  <- list("ARB" = as.list("ARB"))
drug_selected_arni <- list("ARNI" = as.list("ARNI"))
drug_selected_beta <- list("Beta-blockers" = as.list("Beta-blockers"))
drug_selected_mra  <- list("MRA" = as.list("MRA"))
drug_selected_sglt <- list("SGLT-2" = as.list("SGLT-2"))

## Restrictions -----
restrictions <- list(
  "Full dataset" = as.list(Demo$primaryid),
  "Cardiac failure Indication" = as.list(pids_indi)
)

## Omegas -----
### Compute Omegas -----
# ACE + Diur
omega_df_ace_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_ace, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 1981, demo = Demo)

path <- paste0(here::here(), "/projects/Diuretici paper/")
writexl::write_xlsx(omega_df_ace_diur, paste0("Omega_ace_diur.xlsx"))

# ARNi + Diur
omega_df_arni_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_arni, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 2015, demo = Demo)

writexl::write_xlsx(omega_df_arni_diur, paste0("Omega_arni_diur.xlsx"))

# ARB + Diur
omega_df_arb_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_arb, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 1996, demo = Demo)

writexl::write_xlsx(omega_df_arb_diur, paste0("Omega_arb_diur.xlsx"))

# Beta-blockers + Diur
omega_df_beta_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_beta, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 1978, demo = Demo)

writexl::write_xlsx(omega_df_beta_diur, paste0("Omega_beta_diur.xlsx"))

# MRA + Diur
omega_df_mra_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_mra, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 1966, demo = Demo)

writexl::write_xlsx(omega_df_mra_diur, paste0("Omega_mra_diur.xlsx"))

# SGLT-2 + Diur
omega_df_sglt_diur <- run_omega_by_availability(
  drug_selected_diur, drug_selected_sglt, reac_selected,
  Drug_temp, Reac_temp, restrictions,
  availability_year = 2013, demo = Demo)

writexl::write_xlsx(omega_df_sglt_diur, paste0("Omega_sglt_diur.xlsx"))

# All df in one .xlsx file, one per sheet
all_omega_dfs <- list("ACEi + Diuretics" = omega_df_ace_diur,
                      "ARNi + Diuretics" = omega_df_arni_diur,
                      "ARB + Diuretics" = omega_df_arb_diur,
                      "Beta-blockers + Diuretics" = omega_df_beta_diur,
                      "MRA + Diuretics" = omega_df_mra_diur,
                      "SGLT-2 + Diuretics" = omega_df_sglt_diur )

writexl::write_xlsx(all_omega_dfs, paste0("Omega_all.xlsx"))

## Plots -----
### Load Omega results -----
all_omega_dfs <- lapply(readxl::excel_sheets("results/omega/Omega_all.xlsx"),
                        function(x) data.table::as.data.table(readxl::read_excel("results/omega/Omega_all.xlsx", sheet = x)))
names(all_omega_dfs) <- readxl::excel_sheets("results/omega/Omega_all.xlsx")

omega_df_ace_diur  <- all_omega_dfs[["ACEi + Diuretics"]]
omega_df_arb_diur  <- all_omega_dfs[["ARB + Diuretics"]]
omega_df_arni_diur <- all_omega_dfs[["ARNi + Diuretics"]]
omega_df_beta_diur <- all_omega_dfs[["Beta-blockers + Diuretics"]]
omega_df_mra_diur  <- all_omega_dfs[["MRA + Diuretics"]]
omega_df_sglt_diur <- all_omega_dfs[["SGLT-2 + Diuretics"]]

### Compute plots -----
# Common point size scale across all combinations
all_omega_df <- data.table::rbindlist(all_omega_dfs, fill = TRUE)
max_cases <- max(c(1, all_omega_df$n111), na.rm = TRUE)
# Common x-axis limits across all combinations
xcoord_lims <- c(-1, 1)

# ACE + Diur
p_omega_ace <- render_forest_omega(
  omega_df_ace_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + ACEi")

# ARNi + Diur
p_omega_arni <- render_forest_omega(
  omega_df_arni_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + ARNI")

# ARB + Diur
p_omega_arb <- render_forest_omega(
  omega_df_arb_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + ARB")

# Beta-blockers + Diur
p_omega_beta <- render_forest_omega(
  omega_df_beta_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + Beta-blockers")

# MRA + Diur
p_omega_mra <- render_forest_omega(
  omega_df_mra_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + MRA")

# SGLT-2 + Diur
p_omega_sglt <- render_forest_omega(
  omega_df_sglt_diur,
  max_cases = max_cases,
  xcoord_lims = xcoord_lims,
  main = "Diuretics + SGLT-2")

### Save plots -----
# Single plots
plots <- list(ace = p_omega_ace, arb = p_omega_arb,
              arni = p_omega_arni, beta = p_omega_beta,
              mra = p_omega_mra, sglt = p_omega_sglt)

invisible(mapply(function(p, n) ggplot2::ggsave(paste0("results/omega/plots/Omega_", n, ".png"), 
                                                p, width = 12, height = 8, dpi = 300), plots, names(plots)))

# Combined plot
p_omega_all <- patchwork::wrap_plots(plots, ncol = 3, nrow = 2, guides = "collect", axes = "collect_y") & 
  ggplot2::theme(legend.position = "bottom", plot.margin = ggplot2::margin(5, 12, 5, 12, unit = "mm"))

ggplot2::ggsave("results/omega/plots/Omega_all.png", p_omega_all, width = 18, height = 10, dpi = 300)

# -----
