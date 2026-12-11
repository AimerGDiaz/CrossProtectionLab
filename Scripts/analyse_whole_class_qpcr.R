# Supplied PP2A-normalized expression table; no Cq values are reconstructed.
class_wide <- read.csv("Data2026/qPCR/Whole_class_PP2A_relative_expression.csv",
                       na.strings = c("", "NA"))
class_groups <- c("JJ", "Group_KTL", "ER", "MSG", "WDF", "TAs")
stopifnot(nrow(class_wide) == 8, identical(names(class_wide)[3:8], class_groups))
class_data <- do.call(rbind, lapply(class_groups, function(g) {
  data.frame(Group = g, Bio_Replicate = class_wide$Bio_Replicate,
    Construct = c(BLUE = "Blue", GREEN = "Green", AS9 = "AS9", Mock = "Mock")[class_wide$Sample],
    Relative_Expression = class_wide[[g]], row.names = NULL)
}))
class_data$Group <- factor(class_data$Group, levels = class_groups)
class_data$Construct <- factor(class_data$Construct,
                               levels = c("Mock", "AS9", "Blue", "Green"))
class_input <- class_data
class_missing <- subset(class_input, is.na(Relative_Expression))
class_data <- subset(class_input, !is.na(Relative_Expression))
stopifnot(nrow(class_input) == 48, nrow(class_data) == 44,
  nrow(class_missing) == 4,
  all(class_missing$Group %in% c("MSG", "WDF")),
  all(class_missing$Construct %in% c("Mock", "AS9")), !anyNA(class_data),
  all(is.finite(class_data$Relative_Expression)), all(class_data$Relative_Expression >= 0),
  !anyDuplicated(class_data[c("Group", "Construct", "Bio_Replicate")]),
  all(table(class_data$Group, class_data$Construct) %in% 0:2))
class_zero <- subset(class_data, Relative_Expression == 0)
class_positive <- subset(class_data, Relative_Expression > 0)
class_positive$Log2_Expression <- log2(class_positive$Relative_Expression)
class_models <- list(
  All_values = lm(Relative_Expression ~ Construct, data = class_data),
  Log2_positive_only = lm(Log2_Expression ~ Construct, data = class_positive))
class_diagnostics <- do.call(rbind, lapply(names(class_models), function(name) {
  model <- class_models[[name]]
  residual <- residuals(model)
  treatment <- model.frame(model)$Construct
  deviation <- abs(residual - ave(residual, treatment, FUN = median))
  levene <- anova(lm(deviation ~ treatment))
  normality <- shapiro.test(residual)
  data.frame(Scale = name, n = nobs(model), Shapiro_W = unname(normality$statistic),
    Shapiro_p = normality$p.value, Levene_F = levene[1, "F value"],
    Levene_p = levene[1, "Pr(>F)"])
}))

# Pool all groups by treatment; Group is not a block or model term.
# Retain all 44 observed values, including zeros and ties; omit missing values.
class_kw <- kruskal.test(Relative_Expression ~ Construct, data = class_data)
class_omnibus <- data.frame(Method = "Pooled Kruskal-Wallis",
  n = nrow(class_data), H = unname(class_kw$statistic),
  df = unname(class_kw$parameter), p = class_kw$p.value)
# Two-sided Dunn comparisons use ranks across all four treatments and a tie
# correction. This is not a collection of pairwise Wilcoxon tests.
class_rank <- rank(class_data$Relative_Expression, ties.method = "average")
class_N <- nrow(class_data)
class_ties <- as.numeric(table(class_data$Relative_Expression))
class_rank_variance <- class_N * (class_N + 1) / 12 -
  sum(class_ties^3 - class_ties) / (12 * (class_N - 1))
class_mean_rank <- tapply(class_rank, class_data$Construct, mean)
class_n <- table(class_data$Construct)
class_posthoc <- do.call(rbind, lapply(combn(levels(class_data$Construct), 2,
                                           simplify = FALSE), function(pair) {
  se <- sqrt(class_rank_variance * (1 / class_n[pair[1]] + 1 / class_n[pair[2]]))
  z <- unname((class_mean_rank[pair[1]] - class_mean_rank[pair[2]]) / se)
  data.frame(group1 = pair[1], group2 = pair[2],
    n1 = unname(class_n[pair[1]]), n2 = unname(class_n[pair[2]]),
    Z = z, p = 2 * pnorm(-abs(z)))
}))
class_posthoc$p_Holm <- p.adjust(class_posthoc$p, method = "holm")
# Compact letters from maximal cliques of pairs without a detected difference.
class_treatments <- levels(class_data$Construct)
class_nonsig <- matrix(TRUE, 4, 4, dimnames = list(class_treatments, class_treatments))
for (i in seq_len(nrow(class_posthoc))) {
  pair <- class_posthoc[i, ]
  class_nonsig[pair$group1, pair$group2] <- class_nonsig[pair$group2, pair$group1] <-
    pair$p_Holm >= 0.05
}
class_cliques <- Filter(function(s) all(class_nonsig[s, s]),
  unlist(lapply(1:4, function(k) combn(class_treatments, k, simplify = FALSE)), recursive = FALSE))
class_cliques <- Filter(function(s) !any(vapply(class_cliques,
  function(t) length(t) > length(s) && all(s %in% t), logical(1))), class_cliques)
class_cliques <- class_cliques[order(vapply(class_cliques,
  function(s) min(match(s, class_treatments)), numeric(1)))]
class_letters <- setNames(vapply(class_treatments, function(t) {
  paste(letters[which(vapply(class_cliques, function(s) t %in% s, logical(1)))], collapse = "")
}, character(1)), class_treatments)
class_summary <- do.call(rbind, lapply(class_treatments, function(t) {
  v <- subset(class_data, Construct == t)$Relative_Expression
  positive <- v[v > 0]
  data.frame(Construct = t, n = length(v), zeros = sum(v == 0),
    Mean = mean(v), SD = sd(v), Median = median(v), IQR = IQR(v),
    Mean_log2_positive = mean(log2(positive)), SD_log2_positive = sd(log2(positive)),
    Letters = class_letters[t], row.names = NULL)
}))
print(class_wide)
print(class_diagnostics)
print(class_omnibus)
print(class_posthoc)
print(class_summary)

plot_class_qpcr <- function(log_scale = FALSE) {
  d <- if (log_scale) class_positive else class_data
  values <- if (log_scale) d$Log2_Expression else d$Relative_Expression
  means <- tapply(values, d$Construct, mean)
  sds <- tapply(values, d$Construct, sd)
  colors <- c(Mock = "grey65", AS9 = "#fecf92", Blue = "#336B87", Green = "#768966")
  span <- diff(range(c(0, values, means - sds, means + sds)))
  label_y <- vapply(class_treatments, function(t) {
    max(values[d$Construct == t], means[t] + sds[t]) + 0.07 * span
  }, numeric(1))
  par(mar = c(6, 5, 4, 2), xpd = FALSE)
  centers <- barplot(means, col = colors[names(means)], border = NA,
    ylim = c(min(0, values, means - sds) - 0.05 * span, max(label_y) + 0.1 * span),
    ylab = if (log_scale) "log2(relative expression) = -Delta Cq" else "Relative expression (2^-Delta Cq)",
    main = "Whole-class PP2A-normalized TuMV CP RNA",
    sub = if (log_scale) "41 positive values; three zeros omitted only from this view" else "44 observed values; four entries missing; mean +/- SD")
  arrows(centers, means - sds, centers, means + sds, angle = 90, code = 3, length = 0.06)
  set.seed(2026)
  points(centers[as.integer(d$Construct)] + runif(nrow(d), -0.13, 0.13), values,
    pch = 14 + as.integer(d$Group), cex = 1.1)
  text(centers, label_y, class_letters[names(means)], cex = 1.3)
  legend("topleft", inset = 0.015, legend = class_groups, pch = 15:20,
         bty = "n", ncol = 3, cex = 0.8)
}
dir.create("Results/qPCR_WholeClass", recursive = TRUE, showWarnings = FALSE)
for (object in c("class_input", "class_missing", "class_data", "class_zero", "class_diagnostics", "class_omnibus",
                 "class_posthoc", "class_summary")) {
  write.csv(get(object), paste0("Results/qPCR_WholeClass/", object, ".csv"), row.names = FALSE)
}
dir.create("Figures", showWarnings = FALSE)
for (log_scale in c(FALSE, TRUE)) {
  stem <- paste0("Figures/qPCR_WholeClass_", if (log_scale) "Log2" else "RelativeExpression")
  png(paste0(stem, ".png"), width = 2000, height = 1500, res = 200)
  plot_class_qpcr(log_scale)
  dev.off()
  pdf(paste0(stem, ".pdf"), width = 10, height = 7.5)
  plot_class_qpcr(log_scale)
  dev.off()
}
