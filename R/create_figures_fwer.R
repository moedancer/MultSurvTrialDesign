require(ggplot2)
require(ggpubr)

# To analyse non-default recruitment rates, set either
#  override_r_PFS <- 33 / 64
#  override_r_OS <- 46 / 64
# or
#  override_r_PFS <- 17 / 64
#  override_r_OS <- 30 / 64

override_r_PFS <- NA
override_r_OS <- NA

file_name_string <- "closed_testing_fwer"
if (!is.na(override_r_PFS) & !is.na(override_r_OS)) {
  file_name_string <- paste0(
    file_name_string,
    "_",
    override_r_PFS * 64,
    "_",
    override_r_OS * 64
  )
}

# Use data from toy calculations if desired, otherwise use data from full simulation
if (!exists("use_toy_data")) {
  load(paste0("results/data/", file_name_string, ".Rda"))
} else if (!use_toy_data) {
  load(paste0("results/data/", file_name_string, ".Rda"))
} else {
  load(paste0("results/data/toy_calculations/", file_name_string, ".Rda"))
}
power_metrics <- unlist(power_metrics, recursive = FALSE)

power_metrics <- lapply(power_metrics, function(mat) {
  mat[which(mat == "YES")] <- "1"
  mat[which(mat == "NO")] <- "0"
  mat
})

power_metrics <- lapply(power_metrics, function(mat) apply(mat, 2, as.numeric))

strategies <- c(
  "BON",
  "REC/LAST",
  "REC/FIRST",
  "EX/LAST",
  "EX/FIRST",
  "BON/GS",
  "REC/GS/LAST",
  "REC/GS/FIRST",
  "EX/GS/LAST",
  "EX/GS/FIRST",
  "OS"
)

power_metrics <- lapply(power_metrics, as.data.frame)
power_metrics <- lapply(power_metrics, FUN = function(x) {
  x$Strategy <- strategies
  rownames(x) <- NULL
  return(x)
})

# Define set of strategies to be displayed in the main manuscript plot
strategy_subset <- c("BON", "EX/LAST", "EX/GS/LAST", "OS")
num_strategies <- length(strategy_subset)
# Set y-axis for main plot
y_axis_low <- 0.0215
y_axis_high <- 0.0285

# Compute bounds for confidence interval
# Use number of runs from toy calculations if desired, otherwise use number of runs from full simulation
alpha <- 0.025
if (exists("use_toy_data")) {
  if (use_toy_data) {
    if (exists("sim_num")) {
      runs <- sim_num
    }
  } else {
    runs <- 100000
  }
} else {
  runs <- 100000
}
lb <- alpha - qnorm(0.975) * sqrt(alpha * (1 - alpha) / runs)
ub <- alpha + qnorm(0.975) * sqrt(alpha * (1 - alpha) / runs)

save_file_string <- "fwer_restr"
if (!is.na(override_r_PFS) & !is.na(override_r_OS)) {
  save_file_string <- paste0(
    save_file_string,
    "_PFS",
    override_r_PFS * 64,
    "_OS",
    override_r_OS * 64
  )
}
# Save as toy plot and adapt y-axis if data from toy simulations is used
if (exists("use_toy_data")) {
  if (use_toy_data) {
    save_file_string <- paste0("toy_plots/", save_file_string)
    y_axis_low <- 0
    y_axis_high <- 0.05
  }
}

preferred_symbols <- c(15, 16, 3, 4, 17, 18, 1, 2)

### CHOOSE SUBSET OF ALL COMBINATIONS FOR PLOT IN MAIN MANUSCRIPT
plot_list <- list()
for (i in 1:4) {
  save_file_string_scenario <- paste0(
    save_file_string,
    "_scenario",
    i
  )

  power_metrics_matrix <- do.call(rbind, power_metrics)
  plot_matrix <- power_metrics_matrix[
    which(
      power_metrics_matrix$scenario == i &
        power_metrics_matrix$Strategy %in% strategy_subset
    ),
  ]
  plot_matrix$n <- plot_matrix$recruitment_rate * 32 * 2
  plot_matrix$Frailty <- factor(plot_matrix$frailty, labels = c("No", "Yes"))

  fwer_plot <-
    ggplot(
      data = plot_matrix,
      aes(x = n, y = Rej_One, linetype = Frailty, shape = Strategy)
    ) +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    scale_shape_manual(values = preferred_symbols[1:num_strategies]) +
    ylim(y_axis_low, y_axis_high) +
    geom_hline(yintercept = 0.025) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = lb,
      ymax = ub,
      alpha = 0.15
    ) +
    ylab("FWER") +
    theme(text = element_text(size = 15))
  ggsave(
    paste0("results/plots/", save_file_string_scenario, ".pdf"),
    fwer_plot,
    device = "pdf",
    width = 9,
    height = 6
  )
  plot_list[[i]] <- fwer_plot
}

overall_fwer_plot <- do.call(
  ggarrange,
  c(plot_list, common.legend = TRUE, legend = "right")
)
ggsave(
  paste0("results/plots/", save_file_string, ".pdf"),
  overall_fwer_plot,
  device = "pdf",
  width = 12,
  height = 6
)

# Define set of further strategies to be displayed in Supplementary Material
strategy_subset <- c(
  "REC/FIRST",
  "REC/LAST",
  "EX/FIRST",
  "BON/GS",
  "REC/GS/LAST",
  "REC/GS/FIRST",
  "EX/GS/FIRST"
)
num_strategies <- length(strategy_subset)
# Set y-axis for main plot
y_axis_low <- 0.02
y_axis_high <- 0.03

save_file_string <- "fwer_remaining"
if (!is.na(override_r_PFS) & !is.na(override_r_OS)) {
  save_file_string <- paste0(
    save_file_string,
    "_PFS",
    override_r_PFS * 64,
    "_OS",
    override_r_OS * 64
  )
}
# Save as toy plot and adapt y-axis if data from toy simulations is used
if (exists("use_toy_data")) {
  if (use_toy_data) {
    save_file_string <- paste0("toy_plots/", save_file_string)
    y_axis_low <- 0
    y_axis_high <- 0.05
  }
}

### SHOW REMAINING METHODS IN PLOT IN SUPPLEMENT
plot_list <- list()
for (i in 1:4) {
  save_file_string_scenario <- paste0(
    save_file_string,
    "_scenario",
    i
  )

  strategy_subset <- c(
    "REC/FIRST",
    "REC/LAST",
    "EX/FIRST",
    "BON/GS",
    "REC/GS/LAST",
    "REC/GS/FIRST",
    "EX/GS/FIRST"
  )
  num_strategies <- length(strategy_subset)

  power_metrics_matrix <- do.call(rbind, power_metrics)
  plot_matrix <- power_metrics_matrix[
    which(
      power_metrics_matrix$scenario == i &
        power_metrics_matrix$Strategy %in% strategy_subset
    ),
  ]
  plot_matrix$n <- plot_matrix$recruitment_rate * 32 * 2
  plot_matrix$Frailty <- factor(plot_matrix$frailty, labels = c("No", "Yes"))

  fwer_plot <-
    ggplot(
      data = plot_matrix,
      aes(x = n, y = Rej_One, linetype = Frailty, shape = Strategy)
    ) +
    geom_line(linewidth = 1) +
    geom_point(size = 3) +
    scale_shape_manual(values = preferred_symbols[1:num_strategies]) +
    ylim(y_axis_low, y_axis_high) +
    geom_hline(yintercept = 0.025) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = lb,
      ymax = ub,
      alpha = 0.15
    ) +
    ylab("FWER") +
    theme(text = element_text(size = 15))
  ggsave(
    paste0("results/plots/", save_file_string_scenario, ".pdf"),
    fwer_plot,
    device = "pdf",
    width = 9,
    height = 6
  )
  plot_list[[i]] <- fwer_plot
}

overall_fwer_plot <- do.call(
  ggarrange,
  c(plot_list, common.legend = TRUE, legend = "right")
)
ggsave(
  paste0("results/plots/", save_file_string, ".pdf"),
  overall_fwer_plot,
  device = "pdf",
  width = 12,
  height = 6
)
