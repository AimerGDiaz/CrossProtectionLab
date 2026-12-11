# Match group/treatment means; individual plant IDs are unavailable.
cor_group_map <- data.frame(QPCR_Group = c("TAs", "Group_KTL", "WDF", "JJ", "ER", "MSG"),
                            FW_Group = as.character(0:5))
cor_fw <- read.csv("Data2026/FW_measurements_long.csv")
cor_wide <- read.csv("Data2026/qPCR/Whole_class_PP2A_relative_expression.csv")
cor_pairs <- do.call(rbind, lapply(seq_len(nrow(cor_group_map)), function(i) {
  g <- cor_group_map$QPCR_Group[i]
  fw <- subset(cor_fw, as.character(Group) == cor_group_map$FW_Group[i])
  reference <- mean(subset(fw, Construct == "Mock")$FW.g.)
  stopifnot(is.finite(reference), reference > 0)
  do.call(rbind, lapply(c("AS9", "Blue", "Green"), function(treatment) {
    weights <- subset(fw, Construct == treatment)$FW.g. / reference
    expression <- cor_wide[[g]][toupper(cor_wide$Sample) == toupper(treatment)]
    expression <- expression[!is.na(expression)]
    stopifnot(length(weights) > 0, length(expression) >= 1,
              all(is.finite(weights)), all(is.finite(expression)))
    data.frame(Group = g, FW_Group = cor_group_map$FW_Group[i], Construct = treatment,
      n_FW = length(weights), n_qPCR = length(expression),
      n_qPCR_missing = 2 - length(expression),
      Relative_FW = mean(weights), SD_FW = sd(weights),
      Relative_Expression = mean(expression), SD_Expression = sd(expression))
  }))
}))
cor_pairs$Group <- factor(cor_pairs$Group, levels = cor_group_map$QPCR_Group)
stopifnot(nrow(cor_pairs) == 18, all(table(cor_pairs$Group) == 3),
          !anyDuplicated(cor_pairs[c("Group", "Construct")]),
          all(cor_pairs$Relative_Expression > 0))
# Average raw biological-sample expression first, then transform the mean.
# Positive expression uses log2; zero observations are positioned at 0 only for display.
cor_pairs$Log2_Mean_Expression <- log2(cor_pairs$Relative_Expression)

# Descriptive pooled Spearman rho; account for the six groups in inference.
cor_rho <- cor(cor_pairs$Relative_Expression, cor_pairs$Relative_FW, method = "spearman")
cor_xrank <- rank(cor_pairs$Relative_Expression, ties.method = "average")
cor_yrank <- rank(cor_pairs$Relative_FW, ties.method = "average")
cor_xcenter <- cor_xrank - ave(cor_xrank, cor_pairs$Group)
cor_ycenter <- cor_yrank - ave(cor_yrank, cor_pairs$Group)
cor_rank_r <- cor(cor_xcenter, cor_ycenter)
cor_indices <- split(seq_len(nrow(cor_pairs)), cor_pairs$Group)
# Enumerate all (3!)^6 = 46,656 permutations within the six groups.
cor_permutations <- rbind(c(1,2,3), c(1,3,2), c(2,1,3),
                          c(2,3,1), c(3,1,2), c(3,2,1))
cor_scores <- sapply(cor_indices, function(index) {
  apply(cor_permutations, 1, function(order) {
    sum(cor_xcenter[index[order]] * cor_ycenter[index])
  })
})
cor_grid <- expand.grid(rep(list(seq_len(6)), length(cor_indices)))
cor_null <- rowSums(sapply(seq_along(cor_indices), function(j) {
  cor_scores[cor_grid[[j]], j]
}))
cor_observed <- sum(cor_xcenter * cor_ycenter)
cor_results <- data.frame(n_treatment_means = nrow(cor_pairs), n_groups = 6,
  Pooled_Spearman_rho = cor_rho, Group_adjusted_rank_r = cor_rank_r,
  Exact_within_group_p = mean(abs(cor_null) >= abs(cor_observed) - 1e-10),
  Permutations = length(cor_null))

# Fit common slopes with separate group intercepts. Show the fitted line
# averaged equally over groups, with pointwise group-bootstrap confidence bands.
cor_boot_B <- 1999L
set.seed(2026)
cor_boot_draws <- replicate(cor_boot_B, sample(seq_along(cor_indices), replace = TRUE))
fit_cor_trend <- function(column) {
  x <- cor_pairs[[column]]
  y <- cor_pairs$Relative_FW
  d <- data.frame(x = x, y = y, Group = cor_pairs$Group)
  model <- lm(y ~ Group + x, data = d)
  slope <- unname(coef(model)["x"])
  grid <- seq(min(x), max(x), length.out = 200)
  boot <- apply(cor_boot_draws, 2, function(draw) {
    indices <- unlist(cor_indices[draw], use.names = FALSE)
    xb <- x[indices]; yb <- y[indices]
    block <- rep(seq_along(draw), each = 3)
    xc <- xb - ave(xb, block); yc <- yb - ave(yb, block)
    b <- sum(xc * yc) / sum(xc^2)
    c(intercept = mean(yb) - b * mean(xb), slope = b)
  })
  prediction <- outer(grid, boot["slope", ]) +
    matrix(boot["intercept", ], nrow = length(grid), ncol = cor_boot_B, byrow = TRUE)
  interval <- t(apply(prediction, 1, quantile, probs = c(0.025, 0.975)))
  list(model = model, grid = grid, fit = mean(y) + slope * (grid - mean(x)),
    lower = interval[,1], upper = interval[,2],
    slope = slope, slope_CI = quantile(boot["slope", ], c(0.025,0.975)))
}
cor_trends <- list(Log2_mean_expression = fit_cor_trend("Log2_Mean_Expression"))
cor_slopes <- do.call(rbind, lapply(names(cor_trends), function(name) {
  fit <- cor_trends[[name]]
  data.frame(Scale = name, Slope = fit$slope,
    Bootstrap_lower = fit$slope_CI[1], Bootstrap_upper = fit$slope_CI[2], row.names = NULL)
}))
# Display every observed qPCR biological replicate, including Mock.
# FW coordinates are group-treatment means, not paired individual plants.
cor_plot_data <- do.call(rbind, lapply(seq_len(nrow(cor_group_map)), function(i) {
  g <- cor_group_map$QPCR_Group[i]
  fw <- subset(cor_fw, as.character(Group) == cor_group_map$FW_Group[i])
  reference <- mean(subset(fw, Construct == "Mock")$FW.g.)
  do.call(rbind, lapply(c("Mock", "AS9", "Blue", "Green"), function(treatment) {
    values <- cor_wide[[g]][toupper(cor_wide$Sample) == toupper(treatment)]
    reps <- cor_wide$Bio_Replicate[toupper(cor_wide$Sample) == toupper(treatment)]
    keep <- is.finite(values)
    if (!any(keep)) return(NULL)
    weights <- subset(fw, Construct == treatment)$FW.g. / reference
    data.frame(Group = g, Construct = treatment, Bio_Replicate = reps[keep],
      Relative_Expression = values[keep], Relative_FW = mean(weights),
      SD_FW = sd(weights), n_FW = length(weights))
  }))
}))
cor_plot_data$Group <- factor(cor_plot_data$Group, levels = cor_group_map$QPCR_Group)
cor_plot_data$Log2_Expression <- 0
cor_positive <- cor_plot_data$Relative_Expression > 0
cor_plot_data$Log2_Expression[cor_positive] <-
  log2(cor_plot_data$Relative_Expression[cor_positive])
cor_plot_data$Plot_X <- cor_plot_data$Log2_Expression
# Display-only exclusion requested by the user; source values and fitting
# data remain unchanged (the excluded record is a Mock observation).
cor_plot_excluded <- subset(cor_plot_data, Plot_X < -5)
cor_plot_data <- subset(cor_plot_data, Plot_X >= -5)
stopifnot(nrow(cor_plot_excluded) == 1,
          cor_plot_excluded$Group == "TAs",
          cor_plot_excluded$Construct == "Mock",
          cor_plot_excluded$Bio_Replicate == 2,
          nrow(cor_plot_data) == 43,
          sum(cor_plot_data$Construct == "Mock") == 8,
          sum(cor_plot_data$Relative_Expression == 0) == 3,
          all(is.finite(cor_plot_data$Plot_X)),
          !anyDuplicated(cor_plot_data[c("Group", "Construct", "Bio_Replicate")]))
plot_fw_qpcr_correlation <- function() {
  par(mar = c(5.5,5,4,1), oma = c(4,0,0,0))
  colors <- c(Mock = "#E69F00", AS9 = "#fecf92", Blue = "#336B87", Green = "#768966")
  shapes <- c(21:25, 8)
  fit <- cor_trends$Log2_mean_expression
  d <- cor_plot_data
  yrange <- range(0, d$Relative_FW, fit$lower, fit$upper)
  plot(d$Plot_X, d$Relative_FW, type = "n", ylim = yrange,
    xlab = "log2(TuMV CP relative to PP2A)",
    ylab = "Group-treatment mean relative FW (within-group Mock = 1)",
    main = "All qPCR biological replicates, including Mock")
  polygon(c(fit$grid, rev(fit$grid)), c(fit$lower, rev(fit$upper)),
    col = adjustcolor("#336B87", alpha.f = 0.18), border = NA)
  lines(fit$grid, fit$fit, col = "#244D63", lwd = 2)
  points(d$Plot_X, d$Relative_FW, pch = shapes[as.integer(d$Group)],
    col = colors[d$Construct], bg = colors[d$Construct], cex = 1.3)
  legend("topleft", legend = names(colors), pch = 16, col = colors,
         bty = "n", ncol = 4, cex = 0.75)
  legend("topright", legend = levels(d$Group), pch = shapes, bty = "n", cex = 0.75)
  mtext(c("43 qPCR observations; each point is a biological replicate; FW coordinates are treatment means",
    "Trend/95% band: 18 infected-treatment means; no SD bars or jitter; identical points may overlap"),
    side = 1, outer = TRUE, line = c(1,2), cex = 0.65)
}
dir.create("Results/FW_qPCR_Correlation", recursive = TRUE, showWarnings = FALSE)
write.csv(cor_group_map, "Results/FW_qPCR_Correlation/Group_mapping.csv", row.names = FALSE)
write.csv(cor_pairs, "Results/FW_qPCR_Correlation/Matched_treatment_means.csv", row.names = FALSE)
write.csv(cor_plot_data, "Results/FW_qPCR_Correlation/All_biological_replicates_for_plot.csv", row.names = FALSE)
write.csv(cor_plot_excluded, "Results/FW_qPCR_Correlation/Plot_only_exclusions.csv", row.names = FALSE)
write.csv(cor_results, "Results/FW_qPCR_Correlation/Spearman_tests.csv", row.names = FALSE)
write.csv(cor_slopes, "Results/FW_qPCR_Correlation/Trend_slopes.csv", row.names = FALSE)
dir.create("Figures", showWarnings = FALSE)
png("Figures/FW_vs_PP2A_expression.png", width = 1800, height = 1500, res = 200)
plot_fw_qpcr_correlation(); dev.off()
pdf("Figures/FW_vs_PP2A_expression.pdf", width = 9, height = 7.5)
plot_fw_qpcr_correlation(); dev.off()
print(cor_results)
print(cor_slopes)
