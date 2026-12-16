# Figure 2 and Figures S1-S6 from the simulation summaries in results/.
# From the repository root, run Rscript R/figures.R or source("R/figures.R").
# Each figure group is run separately; PDFs are saved in output/figures/.

source("R/setup.R")

fig_dir <- output_dir("figures")
writeLines(capture.output(sessionInfo()), file.path(fig_dir, "sessionInfo.txt"))
resdir <- file.path(FIRTH_ROOT, "results")

# Common graphical conventions for the main and supplementary figures.
paper_theme <- function() {
  theme_bw(base_size = 9, base_family = "serif") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = NA),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0))
}

part("Figure 2", {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(patchwork)
  })

  cs <- read.csv(file.path(resdir, "main", "coef_summary.csv"),
                 stringsAsFactors = FALSE) %>%
    filter(subset == "all", estimator %in% c("Firth", "Jeffreys"), link != "logit")

  links <- c(probit = "Probit", cloglog = "Compl. log-log", loglog = "Log-log", cauchit = "Cauchit")

  # Largest |bias| / MC s.e. and mean RMSE over coefficients in each setting.
  per_setting <- cs %>%
    group_by(link, n, p, design, estimator) %>%
    summarise(z = max(abs(bias / bias_mcse)), rmse = mean(rmse), .groups = "drop")

  # Top row: worst case over p and design.
  top <- per_setting %>%
    group_by(link, n, estimator) %>% summarise(z = max(z), .groups = "drop") %>%
    mutate(link = factor(links[link], links))

  # Bottom row: median and range of RMSE ratios over p and design.
  bot <- per_setting %>%
    select(link, n, p, design, estimator, rmse) %>%
    tidyr::pivot_wider(names_from = estimator, values_from = rmse) %>%
    mutate(r = Firth / Jeffreys) %>%
    group_by(link, n) %>%
    summarise(med = median(r), lo = min(r), hi = max(r), .groups = "drop") %>%
    mutate(link = factor(links[link], links))

  cols <- c(Firth = "#257de0", Jeffreys = "#f47230")
  th <- paper_theme()
  xs <- scale_x_log10(breaks = c(30, 50, 100, 200, 500))

  g1 <- ggplot(top, aes(n, z, colour = estimator, linetype = estimator, shape = estimator)) +
    geom_hline(yintercept = 2, colour = "grey55", linetype = "dotted", linewidth = 0.4) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.4) +
    facet_wrap(~ link, nrow = 1) +
    xs +
    scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 20), limits = c(0.3, 40)) +
    scale_colour_manual(values = cols) +
    scale_linetype_manual(values = c(Firth = "solid", Jeffreys = "dashed")) +
    scale_shape_manual(values = c(Firth = 16, Jeffreys = 15)) +
    labs(x = NULL, y = "Largest |bias| / MC s.e.", colour = NULL, linetype = NULL, shape = NULL) +
    th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  g2 <- ggplot(bot, aes(n)) +
    geom_hline(yintercept = 1, colour = "grey55", linetype = "dotted", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = cols[["Firth"]], alpha = 0.18) +
    geom_line(aes(y = med), colour = cols[["Firth"]], linewidth = 0.6) +
    geom_point(aes(y = med), colour = cols[["Firth"]], size = 1.4) +
    facet_wrap(~ link, nrow = 1) +
    xs +
    labs(x = expression(italic(n)), y = "RMSE ratio, Firth / Jeffreys") +
    th + theme(strip.text = element_blank(), strip.background = element_blank())

  ggsave(file.path(fig_dir, "fig_sim.pdf"),
         g1 / g2 + plot_layout(heights = c(1, 1)),
         width = 7.2, height = 4.4, device = cairo_pdf)
})

part("Figures S1-S6", {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
  })

  link_levels <- c("logit", "probit", "cloglog", "loglog", "cauchit")
  link_labels <- c("Logit", "Probit", "'Compl. log-log'", "'Log-log'", "Cauchit")
  est_levels  <- c("ML", "Firth", "Jeffreys")
  cols   <- c(ML = "#00b894", Firth = "#257de0", Jeffreys = "#f47230")
  ltys   <- c(ML = "dotted",  Firth = "solid",   Jeffreys = "dashed")
  shapes <- c(ML = 17,        Firth = 16,        Jeffreys = 15)

  theme_paper <- paper_theme()
  est_scales <- list(
    scale_colour_manual(values = cols),
    scale_fill_manual(values = cols),
    scale_linetype_manual(values = ltys),
    scale_shape_manual(values = shapes)
  )

  read_summary <- function(study, filename) {
    x <- read.csv(file.path(resdir, study, filename), stringsAsFactors = FALSE)
    x$study <- study
    x
  }
  studies <- c("main", "rare", "bias_n")
  cs <- bind_rows(lapply(studies, read_summary, filename = "coef_summary.csv"))
  ss <- bind_rows(lapply(studies, read_summary, filename = "setting_summary.csv"))

  coef_lab <- function(x) factor(x, c("(Intercept)", "d1", "d2", "d3", "d4"),
                                 c("beta[0]", "beta[1]", "beta[2]", "beta[3]", "beta[4]"))

  # Firth and Jeffreys on all data sets, ML on data sets without separation.
  # Logit: Firth and Jeffreys coincide, so the Jeffreys line is dropped.
  cd <- cs %>%
    filter((estimator %in% c("Firth", "Jeffreys") & subset == "all") |
           (estimator == "ML" & subset == "nonseparated")) %>%
    filter(!(link == "logit" & estimator == "Jeffreys")) %>%
    mutate(link = factor(link, link_levels, link_labels), coef = coef_lab(coef),
           estimator = factor(estimator, est_levels), mse = rmse^2)

  grid_plot <- function(dd, ylab, hline) {
    dd$estimator <- droplevels(dd$estimator)
    ggplot(dd, aes(n, y, colour = estimator, fill = estimator, linetype = estimator, shape = estimator)) +
      geom_hline(yintercept = hline, colour = "grey55", linewidth = 0.3) +
      geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) +
      geom_line(linewidth = 0.5) +
      geom_point(size = 0.9) +
      facet_grid(link ~ coef, scales = "free_y", labeller = label_parsed) +
      scale_x_log10(breaks = c(30, 100, 500)) +
      est_scales +
      labs(x = expression(italic(n)), y = ylab, colour = NULL, fill = NULL, linetype = NULL, shape = NULL) +
      theme_paper
  }

  schemes <- expand.grid(p = c(3, 5), design = c("high", "low"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(schemes))) {
    pp <- schemes$p[i]
    des <- schemes$design[i]
    base <- filter(cd, study == "main", p == pp, design == des)
    w <- if (pp == 3) 6.3 else 9
    h <- 7.6
    # Absolute bias, all three estimators; the band |bias +/- 2 MC s.e.| is folded at zero.
    b <- base %>% mutate(l0 = bias - 2 * bias_mcse, h0 = bias + 2 * bias_mcse, y = abs(bias),
                         lo = ifelse(l0 <= 0 & h0 >= 0, 0, pmin(abs(l0), abs(h0))), hi = pmax(abs(l0), abs(h0)))
    ggsave(file.path(fig_dir, sprintf("absbias_p%d_%s.pdf", pp, des)),
           grid_plot(b, "Absolute bias", 0),
           width = w, height = h, device = cairo_pdf)
    # Mean squared error, Firth and Jeffreys.
    m <- base %>% filter(estimator != "ML") %>%
      mutate(y = mse, lo = pmax(mse - 2 * mse_mcse, 0), hi = mse + 2 * mse_mcse)
    ggsave(file.path(fig_dir, sprintf("mse_p%d_%s.pdf", pp, des)),
           grid_plot(m, "Mean squared error", 0),
           width = w, height = h, device = cairo_pdf)
    # Wald coverage, Firth and Jeffreys.
    c95 <- base %>% filter(estimator != "ML") %>%
      mutate(y = 100 * wald_cov, lo = 100 * (wald_cov - 2 * wald_cov_mcse), hi = 100 * pmin(wald_cov + 2 * wald_cov_mcse, 1))
    ggsave(file.path(fig_dir, sprintf("wald_p%d_%s.pdf", pp, des)),
           grid_plot(c95, "Coverage of 95% Wald intervals (%)", 95),
           width = w, height = h, device = cairo_pdf)
  }

  # Mean fitted probability minus observed proportion of events, every scheme.
  scheme_lab <- function(study, p, design) {
    ifelse(study == "main", sprintf("Main, %d coef., %s sep.", p, design),
    ifelse(study == "bias_n", "Bias study",
           sprintf("Rare events, %s%%", sub("rate", "", design))))
  }
  cal <- bind_rows(
    ss %>% transmute(study, link, n, p, design, estimator = "ML", y = cal_ML_nonsep, se = NA_real_),
    ss %>% transmute(study, link, n, p, design, estimator = "Firth", y = cal_Firth, se = cal_Firth_mcse),
    ss %>% filter(link != "logit") %>% transmute(study, link, n, p, design, estimator = "Jeffreys", y = cal_Jeffreys, se = cal_Jeffreys_mcse)) %>%
    mutate(scheme = scheme_lab(study, p, design), link = factor(link, link_levels, link_labels),
           estimator = factor(estimator, est_levels), y = 100 * y,
           lo = ifelse(is.na(se), y, y - 200 * se), hi = ifelse(is.na(se), y, y + 200 * se))
  cal$scheme <- factor(cal$scheme, c("Main, 3 coef., low sep.", "Main, 5 coef., low sep.",
                                     "Main, 3 coef., high sep.", "Main, 5 coef., high sep.",
                                     "Bias study", "Rare events, 5%", "Rare events, 2%"))
  g <- ggplot(cal, aes(n, y, colour = estimator, fill = estimator, linetype = estimator, shape = estimator)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 0.8) +
    facet_grid(scheme ~ link, scales = "free_y",
               labeller = labeller(link = label_parsed, scheme = label_wrap_gen(16))) +
    scale_x_log10(breaks = c(30, 100, 500)) +
    est_scales +
    labs(x = expression(italic(n)), y = "Mean fitted probability minus observed proportion (percentage points)",
         colour = NULL, fill = NULL, linetype = NULL, shape = NULL) +
    theme_paper + theme(strip.text.y = element_text(size = 7))
  ggsave(file.path(fig_dir, "fitted_all.pdf"), g, width = 7.5, height = 9, device = cairo_pdf)

  # Rare-event study: beta_1 by separation status.
  rs <- cs %>% filter(study == "rare", coef == "d1", estimator %in% c("Firth", "Jeffreys"),
                      subset %in% c("separated", "nonseparated"), N >= 10) %>%
    filter(!(link == "logit" & estimator == "Jeffreys")) %>%
    mutate(link = factor(link, link_levels, link_labels),
           subset = factor(subset, c("separated", "nonseparated"), c("Separated", "Not separated")),
           rate = factor(design, c("rate2", "rate5"), c("'Event rate 2%'", "'Event rate 5%'")),
           estimator = factor(estimator, c("Firth", "Jeffreys")))
  sub_cols <- c("Separated" = "#7b4fcf", "Not separated" = "#4d4d4d")
  rare_plot <- function(dd, yv, ylab, hline) {
    ggplot(dd, aes(n, .data[[yv]], colour = subset, linetype = estimator, shape = estimator,
                   group = interaction(subset, estimator))) +
      geom_hline(yintercept = hline, colour = "grey55", linewidth = 0.3) +
      geom_line(linewidth = 0.5) +
      geom_point(size = 0.9) +
      facet_grid(link ~ rate, scales = "free_y", labeller = label_parsed) +
      scale_x_log10(breaks = c(30, 100, 500)) +
      scale_colour_manual(values = sub_cols) +
      scale_linetype_manual(values = c(Firth = "solid", Jeffreys = "dashed")) +
      scale_shape_manual(values = c(Firth = 16, Jeffreys = 15)) +
      labs(x = expression(italic(n)), y = ylab, colour = NULL, linetype = NULL, shape = NULL) +
      theme_paper
  }
  ggsave(file.path(fig_dir, "rare_sep_bias.pdf"), rare_plot(rs, "bias", expression("Bias of " * hat(beta)[1]), 0), width = 6.3, height = 7.2, device = cairo_pdf)
  ggsave(file.path(fig_dir, "rare_sep_wald.pdf"), rare_plot(mutate(rs, cov = 100 * wald_cov), "cov",
         expression("Coverage of 95% Wald interval for " * beta[1] * " (%)"), 95), width = 6.3, height = 7.2, device = cairo_pdf)
})
