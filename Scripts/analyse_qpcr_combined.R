# Run from repository root. Biological samples, not wells, are replicates.
read_qpcr <- function(path, group) {
  x <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                na.strings = c("", "N/A", "NaN"))
  treatment <- if ("Treatment" %in% names(x)) "Treatment" else "Biological Set Name"
  x$Construct <- trimws(x[[treatment]])
  x <- x[!is.na(x$Well) & nzchar(x$Well) & !is.na(x$Construct), ]
  x$Replicate <- as.character(x$Sample)
  if (group == "Group6") {
    # Explicit interpretation of missing Green PP2A sample labels.
    green <- x$Construct == "Green" & x$Target == "PP2A"
    x$Replicate[green & x$Well %in% c("B01", "B02")] <- "1"
    x$Replicate[green & x$Well %in% c("B03", "B04")] <- "2"
  }
  data.frame(Group = group, Well = x$Well, Construct = x$Construct,
             Replicate = x$Replicate, Target = x$Target,
             Cq = as.numeric(x$Cq))
}
qpcr_raw <- rbind(
  read_qpcr("Data2026/qPCR/group6_ReInterpreted.csv", "Group6"),
  read_qpcr("Data2026/qPCR/KTL_qPCR.csv", "KTL"))
qpcr_ntc <- subset(qpcr_raw, Construct == "NTC")
qpcr_wells <- subset(qpcr_raw, Construct != "NTC")
stopifnot(all(qpcr_wells$Construct %in% c("Mock", "AS9", "Blue", "Green")),
          all(qpcr_wells$Target %in% c("PP2A", "TuMV CP")),
          all(qpcr_wells$Replicate %in% c("1", "2")))
qpcr_qc <- do.call(rbind, lapply(split(qpcr_wells,
  interaction(qpcr_wells$Group, qpcr_wells$Construct,
              qpcr_wells$Replicate, qpcr_wells$Target, drop = TRUE)), function(x) {
    values <- x$Cq[is.finite(x$Cq)]
    data.frame(Group = x$Group[1], Construct = x$Construct[1],
      Replicate = x$Replicate[1], Target = x$Target[1],
      n_wells = nrow(x), n_detected = length(values),
      Mean_Cq = if (length(values)) mean(values) else NA_real_,
      SD_Cq = sd(values),
      Range_Cq = if (length(values)) diff(range(values)) else NA_real_,
      QC = if (!length(values)) "No detected Cq" else if (length(values) == 1)
        "Single detected well" else if (diff(range(values)) > 1)
        "Technical range > 1 Cq: review" else "")
  }))
rownames(qpcr_qc) <- NULL
qpcr_data <- merge(subset(qpcr_qc, Target == "TuMV CP"),
  subset(qpcr_qc, Target == "PP2A"),
  by = c("Group", "Construct", "Replicate"), suffixes = c("_CP", "_PP2A"))
stopifnot(nrow(qpcr_data) == 16,
          !anyDuplicated(qpcr_data[c("Group", "Construct", "Replicate")]),
          all(is.finite(qpcr_data$Mean_Cq_CP)),
          all(is.finite(qpcr_data$Mean_Cq_PP2A)))
qpcr_data$Construct <- factor(qpcr_data$Construct,
                              levels = c("Mock", "AS9", "Blue", "Green"))
qpcr_data$Group <- factor(qpcr_data$Group)
qpcr_data$Delta_Cq <- qpcr_data$Mean_Cq_CP - qpcr_data$Mean_Cq_PP2A
qpcr_data$Relative_Expression <- 2^(-qpcr_data$Delta_Cq)
qpcr_data$Log2_Expression <- -qpcr_data$Delta_Cq

# Diagnose models with Group as a block before treatment inference.
qpcr_models <- list(
  PP2A_Cq = lm(Mean_Cq_PP2A ~ Group + Construct, data = qpcr_data),
  Relative_expression = lm(Relative_Expression ~ Group + Construct, data = qpcr_data),
  Log2_expression = lm(Log2_Expression ~ Group + Construct, data = qpcr_data))
qpcr_diagnostics <- do.call(rbind, lapply(names(qpcr_models), function(name) {
  model <- qpcr_models[[name]]
  normality <- shapiro.test(residuals(model))
  variance <- car::leveneTest(residuals(model), qpcr_data$Construct, center = median)
  data.frame(Scale = name, Shapiro_W = unname(normality$statistic),
    Shapiro_p = normality$p.value, Levene_F = variance[1, "F value"],
    Levene_p = variance[1, "Pr(>F)"])
}))
qpcr_model <- qpcr_models$Log2_expression
qpcr_check <- subset(qpcr_diagnostics, Scale == "Log2_expression")
qpcr_anova <- NULL
if (qpcr_check$Shapiro_p >= 0.05 && qpcr_check$Levene_p >= 0.05) {
  qpcr_method <- "Exploratory ANOVA on -Delta Cq, adjusted for Group; Tukey comparisons"
  qpcr_anova <- anova(update(qpcr_model, . ~ Group), qpcr_model)
  qpcr_test <- qpcr_anova
  qpcr_emmeans <- emmeans::emmeans(qpcr_model, ~ Construct)
  qpcr_posthoc <- as.data.frame(emmeans::contrast(qpcr_emmeans, "pairwise",
                                                adjust = "tukey"))
} else {
  # Rank-based group-adjusted alternative: stratified permutation, preserving
  # the treatment allocation counts within each Group. Assumes exchangeability
  # under the null; not a remedy for failed assay QC or dependent samples.
  qpcr_method <- "Exploratory within-Group permutation tests; Holm pairwise adjustment"
  set.seed(2026)
  qpcr_test <- coin::independence_test(Log2_Expression ~ Construct | Group,
    data = qpcr_data, distribution = coin::approximate(nresample = 9999))
  pairs <- combn(levels(qpcr_data$Construct), 2, simplify = FALSE)
  set.seed(2026)
  qpcr_posthoc <- do.call(rbind, lapply(pairs, function(pair) {
    d <- droplevels(subset(qpcr_data, Construct %in% pair))
    test <- coin::independence_test(Log2_Expression ~ Construct | Group,
      data = d, distribution = coin::approximate(nresample = 9999))
    data.frame(contrast = paste(pair, collapse = " - "),
               p.value = coin::pvalue(test))
  }))
  qpcr_posthoc$p.value <- p.adjust(qpcr_posthoc$p.value, method = "holm")
}
# All six comparisons (including Mock) define a single adjustment family.
qpcr_letters <- multcompView::multcompLetters(setNames(qpcr_posthoc$p.value,
  gsub(" - ", "-", qpcr_posthoc$contrast, fixed = TRUE)))$Letters
qpcr_summary <- do.call(rbind, lapply(levels(qpcr_data$Construct), function(treatment) {
  values <- subset(qpcr_data, Construct == treatment)$Log2_Expression
  data.frame(Construct = treatment, n_biological = length(values),
    Mean_log2_expression = mean(values), SD_log2_expression = sd(values),
    Geometric_mean_expression = 2^mean(values), Letters = unname(qpcr_letters[treatment]))
}))

dir.create("Results/qPCR_Combined", recursive = TRUE, showWarnings = FALSE)
for (item in c("qpcr_qc", "qpcr_ntc", "qpcr_data", "qpcr_diagnostics",
               "qpcr_posthoc", "qpcr_summary")) {
  write.csv(get(item), paste0("Results/qPCR_Combined/", item, ".csv"), row.names = FALSE)
}
capture.output(cat(qpcr_method, "\n"), print(qpcr_test), print(qpcr_posthoc),
               file = "Results/qPCR_Combined/Statistical_tests.txt")

# Mock is retained in QC/statistics, but excluded from the expression plot.
qpcr_visible <- droplevels(subset(qpcr_data, Construct != "Mock"))
dir.create("Figures", showWarnings = FALSE)
# Visualize PP2A-normalized relative expression on its original scale.
qpcr_relative_summary <- do.call(rbind, lapply(levels(qpcr_visible$Construct), function(treatment) {
  values <- subset(qpcr_visible, Construct == treatment)$Relative_Expression
  data.frame(Construct = treatment, Mean = mean(values), SD = sd(values),
    Letters = unname(qpcr_letters[treatment]),
    label_y = max(max(values), mean(values) + sd(values)))
}))
qpcr_relative_summary$label_y <- qpcr_relative_summary$label_y +
  0.06 * max(qpcr_relative_summary$label_y)
qpcr_relative_plot <- ggplot2::ggplot(qpcr_visible,
  ggplot2::aes(Construct, Relative_Expression, fill = Construct)) +
  ggplot2::stat_summary(fun = mean, geom = "bar", width = 0.7) +
  ggplot2::stat_summary(fun.data = ggpubr::mean_sd, geom = "errorbar", width = 0.2) +
  ggplot2::geom_point(ggplot2::aes(shape = Group),
    position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 2026), size = 3) +
  ggplot2::geom_text(data = qpcr_relative_summary,
    ggplot2::aes(Construct, label_y, label = Letters), inherit.aes = FALSE, size = 6) +
  ggplot2::scale_fill_manual(values = c(AS9 = "#fecf92", Blue = "#336B87", Green = "#768966")) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
  ggplot2::theme_bw(base_size = 16) + ggplot2::guides(fill = "none") +
  ggplot2::labs(title = "PP2A-normalized TuMV CP expression",
    subtitle = "Group 6 and KTL; mean +/- SD",
    x = NULL, y = "Relative expression (2^-Delta Cq)")
# The letters are from the existing group-adjusted log-scale analysis:
# -Delta Cq and -Delta Cq differ only by a common additive constant.
ggplot2::ggsave("Figures/qPCR_Combined_RelativeExpression.png", qpcr_relative_plot,
                width = 8, height = 6, dpi = 300)
ggplot2::ggsave("Figures/qPCR_Combined_RelativeExpression.pdf", qpcr_relative_plot,
                width = 8, height = 6)
write.csv(qpcr_relative_summary, "Results/qPCR_Combined/Relative_expression_summary.csv",
          row.names = FALSE)
png("Figures/qPCR_Combined_Diagnostics.png", width = 1800, height = 1800, res = 180)
par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))
for (name in names(qpcr_models)) {
  model <- qpcr_models[[name]]
  qqnorm(residuals(model), main = paste(name, "Q-Q")); qqline(residuals(model))
  plot(fitted(model), residuals(model), xlab = "Fitted value", ylab = "Residual",
       main = paste(name, "residuals")); abline(h = 0, lty = 2)
}
dev.off()
print(qpcr_diagnostics)
cat(qpcr_method, "\n")
print(qpcr_test)
print(qpcr_posthoc)
print(qpcr_summary)
