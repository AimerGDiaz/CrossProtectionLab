# Run from the repository root. Technical wells are not independent replicates.
qpcr_raw <- read.csv("Data2026/qPCR/group6_ReInterpreted.csv",
                     check.names = FALSE, na.strings = c("", "N/A", "NaN"))
qpcr_raw$Cq <- as.numeric(qpcr_raw$Cq)
qpcr_raw$Construct <- trimws(qpcr_raw[["Biological Set Name"]])
qpcr_raw$Replicate <- as.character(qpcr_raw$Sample)
# Explicit plate-layout interpretation: B01/B02 = Green 1; B03/B04 = Green 2.
# This matches the column pairs of F01/F02 and F03/F04 (TuMV CP).
green_reference <- qpcr_raw$Construct == "Green" & qpcr_raw$Target == "PP2A"
qpcr_raw$Replicate[green_reference & qpcr_raw$Well %in% c("B01", "B02")] <- "1"
qpcr_raw$Replicate[green_reference & qpcr_raw$Well %in% c("B03", "B04")] <- "2"
qpcr_ntc <- subset(qpcr_raw, Construct == "NTC")
qpcr_wells <- subset(qpcr_raw, Construct != "NTC")
stopifnot(all(is.finite(qpcr_wells$Cq)),
          all(qpcr_wells$Replicate %in% c("1", "2")),
          all(qpcr_wells$Construct %in% c("Mock", "AS9", "Blue", "Green")),
          all(qpcr_wells$Target %in% c("PP2A", "TuMV CP")))

# Average raw Cq wells, not the repeated instrument Cq Mean column.
qpcr_qc <- do.call(rbind, lapply(split(qpcr_wells,
  interaction(qpcr_wells$Construct, qpcr_wells$Replicate,
              qpcr_wells$Target, drop = TRUE)), function(x) {
    data.frame(Construct = x$Construct[1], Replicate = x$Replicate[1],
               Target = x$Target[1], n_technical = nrow(x),
               Mean_Cq = mean(x$Cq), SD_Cq = sd(x$Cq),
               Range_Cq = diff(range(x$Cq)))
  }))
rownames(qpcr_qc) <- NULL
qpcr_reference <- subset(qpcr_qc, Target == "PP2A")
qpcr_target <- subset(qpcr_qc, Target == "TuMV CP")
qpcr_data <- merge(qpcr_target, qpcr_reference,
                   by = c("Construct", "Replicate"), suffixes = c("_CP", "_PP2A"))
stopifnot(nrow(qpcr_data) == 8,
          !anyDuplicated(qpcr_data[c("Construct", "Replicate")]))
qpcr_data$Construct <- factor(qpcr_data$Construct,
                              levels = c("Mock", "AS9", "Blue", "Green"))
qpcr_data$Delta_Cq <- qpcr_data$Mean_Cq_CP - qpcr_data$Mean_Cq_PP2A
# Calibrate to the mean Delta Cq of AS9; change this label if required.
# Mock is unsuitable as a reliable viral calibrator pending low-signal QC.
qpcr_calibrator <- "AS9"
qpcr_calibrator_mean <- mean(qpcr_data$Delta_Cq[
  qpcr_data$Construct == qpcr_calibrator])
stopifnot(is.finite(qpcr_calibrator_mean))
qpcr_data$Calibrator <- qpcr_calibrator
qpcr_data$Calibrator_Mean_Delta_Cq <- qpcr_calibrator_mean
qpcr_data$Delta_Delta_Cq <- qpcr_data$Delta_Cq - qpcr_calibrator_mean
qpcr_data$Fold_Change <- 2^(-qpcr_data$Delta_Delta_Cq)
qpcr_data$Log2_Fold_Change <- -qpcr_data$Delta_Delta_Cq
# AS9 geometric mean fold change = 1 (individual samples retain variation).

# Check reference-gene Cq and both expression scales before inference.
# Median-centred Levene is degenerate with n=2 per treatment: each pair
# has identical absolute deviations. Use Bartlett, conditional on normality,
# and inspect the residual plots; neither diagnostic validates n=2 groups.
qpcr_models <- list(
  PP2A_Cq = lm(Mean_Cq_PP2A ~ Construct, data = qpcr_data),
  Fold_change = lm(Fold_Change ~ Construct, data = qpcr_data),
  Log2_fold_change = lm(Log2_Fold_Change ~ Construct, data = qpcr_data))
qpcr_diagnostics <- do.call(rbind, lapply(names(qpcr_models), function(name) {
  model <- qpcr_models[[name]]
  normality <- shapiro.test(residuals(model))
  variance <- bartlett.test(model.response(model.frame(model)), qpcr_data$Construct)
  data.frame(Scale = name, Shapiro_W = unname(normality$statistic),
             Shapiro_p = normality$p.value,
             Bartlett_K2 = unname(variance$statistic), Bartlett_p = variance$p.value)
}))

# Preselected inference scale: log2(2^-Delta_Delta_Cq) = -Delta_Delta_Cq.
# Do not choose the scale based on which produces treatment significance.
qpcr_check <- subset(qpcr_diagnostics, Scale == "Log2_fold_change")
qpcr_anova <- NULL
qpcr_posthoc <- NULL
if (qpcr_check$Shapiro_p >= 0.05 && qpcr_check$Bartlett_p >= 0.05) {
  qpcr_method <- "Exploratory one-way ANOVA on -Delta Delta Cq, followed by Tukey HSD"
  qpcr_anova <- aov(Log2_Fold_Change ~ Construct, data = qpcr_data)
  qpcr_test <- summary(qpcr_anova)
  qpcr_posthoc <- as.data.frame(TukeyHSD(qpcr_anova)$Construct)
  qpcr_posthoc$Comparison <- rownames(qpcr_posthoc)
  rownames(qpcr_posthoc) <- NULL
} else if (qpcr_check$Shapiro_p >= 0.05) {
  qpcr_method <- "Exploratory Welch ANOVA on -Delta Delta Cq, followed by Holm-adjusted Welch t-tests"
  qpcr_test <- oneway.test(Log2_Fold_Change ~ Construct, data = qpcr_data,
                          var.equal = FALSE)
  qpcr_posthoc <- pairwise.t.test(qpcr_data$Log2_Fold_Change, qpcr_data$Construct,
                                 pool.sd = FALSE, p.adjust.method = "holm")
} else {
  qpcr_method <- "Normality check failed: exploratory Kruskal-Wallis and Dunn-Holm comparisons"
  qpcr_test <- kruskal.test(Log2_Fold_Change ~ Construct, data = qpcr_data)
  qpcr_posthoc <- as.data.frame(rstatix::dunn_test(qpcr_data,
    Log2_Fold_Change ~ Construct, p.adjust.method = "holm"))
}

dir.create("Results/qPCR_Group6", recursive = TRUE, showWarnings = FALSE)
write.csv(qpcr_qc, "Results/qPCR_Group6/Technical_replicate_QC.csv", row.names = FALSE)
write.csv(qpcr_ntc, "Results/qPCR_Group6/NTC_QC.csv", row.names = FALSE)
write.csv(qpcr_data, "Results/qPCR_Group6/Normalized_expression.csv", row.names = FALSE)
write.csv(qpcr_diagnostics, "Results/qPCR_Group6/Assumption_checks.csv", row.names = FALSE)
capture.output(cat(qpcr_method, "\n"), print(qpcr_test), print(qpcr_posthoc),
               file = "Results/qPCR_Group6/Statistical_tests.txt")

dir.create("Figures", showWarnings = FALSE)
png("Figures/qPCR_Group6_Diagnostics.png", width = 1800, height = 1800, res = 180)
par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))
for (name in names(qpcr_models)) {
  model <- qpcr_models[[name]]
  qqnorm(residuals(model), main = paste(name, "Q-Q")); qqline(residuals(model))
  plot(fitted(model), residuals(model), xlab = "Fitted value", ylab = "Residual",
       main = paste(name, "residuals")); abline(h = 0, lty = 2)
}
dev.off()

qpcr_plot <- ggplot2::ggplot(qpcr_data,
  ggplot2::aes(Construct, Log2_Fold_Change, fill = Construct)) +
  ggplot2::stat_summary(fun = mean, geom = "bar", width = 0.7) +
  ggplot2::stat_summary(fun.data = ggpubr::mean_sd, geom = "errorbar", width = 0.2) +
  ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08,
    height = 0, seed = 2026), size = 2.5) +
  ggplot2::scale_fill_manual(values = c(Mock = "#FA9EB4", AS9 = "#fecf92",
                                       Blue = "#336B87", Green = "#768966")) +
  ggplot2::theme_bw(base_size = 16) +
  ggplot2::theme(legend.position = "none") +
  ggplot2::labs(title = "Group 6: PP2A-normalized TuMV CP RNA",
    subtitle = paste("Mean +/- SD; calibrator:", qpcr_calibrator),
    x = NULL, y = "log2(fold change vs AS9) = -Delta Delta Cq")
ggplot2::ggsave("Figures/qPCR_Group6_Expression.png", qpcr_plot,
                width = 8, height = 6, dpi = 300)
ggplot2::ggsave("Figures/qPCR_Group6_Expression.pdf", qpcr_plot,
                width = 8, height = 6)
print(qpcr_diagnostics)
cat(qpcr_method, "\n")
print(qpcr_test)
print(qpcr_posthoc)
