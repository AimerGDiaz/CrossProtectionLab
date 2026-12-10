Viral cross-protection and the growth-defense trade-off in *Nicotiana
benthamiana*
================

<!-- VirusSilencing  Folder -->

# Introduction

Plant viruses alter host development and fitness, with consequences for
crop productivity. As obligate intracellular parasites, they depend on
host cells for replication and spread. Plants counter infection through
antiviral defenses, but deploying these responses can divert resources
from growth and reproduction. The resulting **growth-defense trade-off**
makes disease outcome a balance between limiting infection and
maintaining plant performance \[[1](#ref-karasov2017mechanisms)\].
Reduced growth in an infected plant can therefore reflect both viral
damage and the costs of host responses.

Managing viral disease requires strategies that prevent infection or
reduce its consequences. Genetic resistance is valuable, but viral
evolution can compromise its durability; direct curative options for
infected crops are limited \[[2](#ref-nicaise2014crop)\]. **Mild-strain
cross-protection** provides another approach: an initial infection with
an attenuated strain can protect a plant against damage caused by a
subsequent, more virulent strain of the same virus. Its effectiveness
depends on the virus-host combination and on the establishment of the
protector before challenge. Several mechanisms may contribute, including
RNA-mediated defenses and interference between viral strains, rather
than a single mechanism explaining every case
\[[3](#ref-zhou2012strategies)\].

Cross-protection also poses a growth-defense question. The protector
must establish an infection to provide a potential benefit, yet that
infection may itself reduce plant growth. The relevant outcome is
therefore whether the initial mild infection preserves plant performance
after challenge sufficiently to offset its own cost. This practical
addresses that question in the *Nicotiana benthamiana* / Turnip mosaic
virus (**TuMV**) pathosystem.

## Experimental system and viral constructs

<div style="text-align: center;">

<figure>
<img src="TuMVCosntructs.png"
style="width: 100%;
height: auto">
<figcaption style="margin-top: 10px;">
<strong>Genome organization of the TuMV-GFP and TuMV-GFP-AS9
constructs.</strong> Both constructs encode free GFP within the viral
polyprotein. The AS9 construct (bottom) carries an HC-Pro substitution
replacing EDR with AAA, while retaining the overall genome organization
of TuMV-GFP (top).
</figcaption>
</figure>

<a name="Polyprotein"></a>

</div>

TuMV is a positive-sense single-stranded RNA potyvirus that infects
cultivated and wild Brassicaceae. Its infection cycle depends on
interactions between viral proteins and host factors involved in
replication, movement and defense \[[4](#ref-wu2024turnip)\]. In this
practical, *N. benthamiana* provides an experimental host, and TuMV
constructs expressing free green fluorescent protein (**GFP**) allow
infection-associated fluorescence to be observed in plant tissues.

The comparison focuses on HC-Pro, a viral protein that suppresses
antiviral RNA silencing. Its role places it at the interface between
viral infection and host defense. Work on TuMV has also shown that
HC-Pro is targeted by antiviral selective autophagy, illustrating how
viral counterdefenses and host responses interact to shape infection
\[[5](#ref-hafren2018turnip)\]. This background motivates the use of a
modified HC-Pro construct to explore attenuation and protection.

The practical uses **TuMV-GFP (TuGFP)**, a wild-type-like construct
associated with clear systemic symptoms, and **TuMV-GFP-AS9 (AS9)**, an
attenuated derivative. As described in the laboratory handout, AS9
carries an alanine-scanning substitution in HC-Pro, replacing EDR with
AAA. It produces milder symptoms while retaining systemic infection
capacity, making it a candidate protector. Its protective effect against
a later TuGFP challenge remains the experimental question.

## Motivation and experimental question

**Does prior infection with AS9 reduce the disease and growth loss
associated with a subsequent TuGFP challenge?** Comparing sequential
infection with each construct alone will distinguish the growth cost of
the candidate protector from the outcome of the challenge treatment.

| Treatment             | Purpose                                                     |
|:----------------------|:------------------------------------------------------------|
| Non-viral free GFP    | Control for agroinfiltration and reporter expression        |
| TuGFP                 | Disease reference without prior AS9 infection               |
| AS9                   | Growth and disease effects of the candidate protector alone |
| AS9 followed by TuGFP | Test of protection against the subsequent challenge         |

## Representative plants under normal light

<figure>
<img src="Data2026/RepresentativePlants.jpg" alt="Representative plants under normal light, from left to right: orange-tagged Mock, green-tagged, pink-tagged AS9, and blue-tagged plants." width="100%">
<figcaption>
<strong>Normal-light overview of the treatments.</strong> From left to
right: Mock (orange tag), Green (green tag), AS9 (pink tag), and Blue
(blue tag). The two colour-coded challenge treatments are visibly
smaller in this representative photograph.
</figcaption>
</figure>

## UV overview and blue- and green-tagged plants

<figure>
<img src="Data2026/RepresentativePlantsUV.jpg" alt="UV overview with Mock and AS9 plants above and green- and blue-tagged plants below." width="75%">
<figcaption>
<strong>The treatments under UV illumination.</strong> Mock and AS9 are
shown above; the green-tagged plant is at the lower left and the
blue-tagged plant at the lower right.
</figcaption>
</figure>

|                                                                Blue-tagged plant under UV                                                                 |                                                                       Green-tagged plant under UV                                                                       |
|:---------------------------------------------------------------------------------------------------------------------------------------------------------:|:-----------------------------------------------------------------------------------------------------------------------------------------------------------------------:|
| <img src="Data2026/Blue.jpg" alt="UV close-up of the blue-tagged plant, with patchy green fluorescence on leaves against a red background." width="100%"> | <img src="Data2026/Green.jpg" alt="UV close-up of the green-tagged plant, with green fluorescence in younger tissue and a predominantly red larger leaf." width="100%"> |

These close-ups focus on the leaf fluorescence of the blue- and
green-tagged plants. They provide qualitative visual context;
fluorescence intensity is not quantified from these photographs, and the
colour labels do not establish the identities of the two challenge
treatments.

The experimental design allows 7 days between the initial AS9 or control
inoculation and the TuGFP challenge, giving the mild strain time to
establish. Three complementary measurements will connect infection to
plant performance: GFP fluorescence as a reporter of infection and
spread, relative shoot fresh weight as a measure of growth impact, and
RT-qPCR targeting TuMV coat-protein RNA, normalized to PP2A, to estimate
relative viral accumulation.

We hypothesize that AS9 pre-infection will preserve biomass after TuGFP
challenge compared with TuGFP infection alone, while AS9 alone will
impose a smaller growth cost. Assessing biomass alongside fluorescence
and viral RNA will help determine whether reduced disease accompanies
reduced accumulation. These outcomes need not change proportionally, so
fluorescence should be interpreted as an infection reporter rather than
a direct measure of symptom severity.

# Relative fresh weight

All 96 individual plant measurements are analysed by construct,
irrespective of Group: 24 Mock, 24 AS9, 28 Blue and 20 Green plants.
This analysis treats each measured plant as independent and does not
model group effects. Relative fresh weight is divided by the mean fresh
weight of all Mock plants and is dimensionless. Green and Blue retain
their recorded labels because their construct identities have not yet
been confirmed. Provisional measurements and questions in the source
workbook remain unresolved.

``` r
TuMV_FW <- read.csv("Data2026/FW_measurements_long.csv")
TuMV_FW$Construct <- factor(TuMV_FW$Construct,
                            levels = c("Mock", "AS9", "Blue", "Green"))
TuMV_FW$Group <- factor(TuMV_FW$Group)
stopifnot(!anyNA(TuMV_FW), all(is.finite(TuMV_FW$FW.g.)),
          all(TuMV_FW$FW.g. > 0))

mock_mean <- mean(subset(TuMV_FW, Construct == "Mock")$FW.g.)
TuMV_FW$Relative_Weight <- TuMV_FW$FW.g. / mock_mean

fw_summary <- do.call(rbind, lapply(levels(TuMV_FW$Construct), function(x) {
  values <- subset(TuMV_FW, Construct == x)$Relative_Weight
  summary <- ggpubr::mean_sd(values)
  data.frame(Construct = x, n_plants = length(values),
             Mean = summary$y, SD = summary$ymax - summary$y)
}))
knitr::kable(fw_summary, digits = 3,
             caption = "Relative fresh weight: mean and SD across individual plants.")
```

| Construct | n_plants |  Mean |    SD |
|:----------|---------:|------:|------:|
| Mock      |       24 | 1.000 | 0.480 |
| AS9       |       24 | 0.752 | 0.316 |
| Blue      |       28 | 0.207 | 0.156 |
| Green     |       20 | 0.052 | 0.022 |

Relative fresh weight: mean and SD across individual plants.

## Normality and variance checks

Shapiro–Wilk tests assess model residual normality, and median-centred
Levene tests assess variance differences among constructs. Both the
untransformed and log-transformed diagnostic models compare constructs
using all individual plant measurements, without a Group term. A p-value
below 0.05 indicates evidence against the assumption being tested; a
non-significant result does not prove that an assumption holds. The
table shows whether log transformation improves these diagnostics.
Statistical comparisons below use the non-parametric Kruskal–Wallis and
Dunn tests on untransformed fresh weights; the diagnostic models do not
supply their p-values or significance letters. The plots remain on the
original relative-weight scale, with mean ± SD shown as descriptive
summaries.

``` r
fw_raw_diagnostic <- lm(Relative_Weight ~ Construct, data = TuMV_FW)
fw_log_diagnostic <- lm(log(Relative_Weight) ~ Construct, data = TuMV_FW)
fw_diagnostics <- do.call(rbind, lapply(
  list(Untransformed = fw_raw_diagnostic, Log = fw_log_diagnostic), function(model) {
    normality <- shapiro.test(residuals(model))
    variance <- car::leveneTest(residuals(model), TuMV_FW$Construct,
                                center = median)
    data.frame(Shapiro_W = unname(normality$statistic),
               Shapiro_p = normality$p.value,
               Levene_F = variance[1, "F value"],
               Levene_p = variance[1, "Pr(>F)"])
  }))
fw_diagnostics_display <- fw_diagnostics
fw_diagnostics_display$Shapiro_p <- format.pval(fw_diagnostics$Shapiro_p,
                                               digits = 3, eps = 0.0001)
fw_diagnostics_display$Levene_p <- format.pval(fw_diagnostics$Levene_p,
                                              digits = 3, eps = 0.0001)
knitr::kable(fw_diagnostics_display, digits = 4, row.names = TRUE)
```

|               | Shapiro_W | Shapiro_p | Levene_F | Levene_p |
|:--------------|----------:|:----------|---------:|:---------|
| Untransformed |    0.8597 | \< 1e-04  |  13.8449 | \<1e-04  |
| Log           |    0.9355 | 0.000144  |   0.7138 | 0.546    |

Log transformation removes the detected variance difference (Levene p =
0.546 ), but residuals still depart from normality (Shapiro–Wilk p =
0.000144

## Kruskal–Wallis and Dunn post-hoc comparisons

The global Kruskal–Wallis test compares all individual plants by
Construct, irrespective of Group. Each group is also analysed separately
using the same procedure. Two-sided Dunn tests compare all six treatment
pairs, with Holm adjustment within each analysis at α = 0.05. Adjustment
is applied separately to the global analysis and to each group’s six
comparisons; the per-group analyses are exploratory rather than one
jointly corrected family across all groups.

These rank tests assess distributional differences. A difference can be
interpreted as a location or median shift when distribution shapes are
comparable. They retain the assumption of independent observations. Mean
± SD bars remain descriptive; significance letters come from the rank
tests, not comparisons of the plotted means. Each per-group plot is
normalized to its own Mock mean; this positive rescaling does not change
the ranks or test results.

``` r
knitr::kable(fw_tests, digits = 3,
             caption = "Kruskal–Wallis tests: global and within each group.")
```

| Analysis           |      H |  df | p       |
|:-------------------|-------:|----:|:--------|
| Global             | 73.006 |   3 | \<1e-04 |
| Group 0 — Teachers | 12.001 |   3 | 0.00738 |
| Group 1 — KLT      | 14.050 |   3 | 0.00284 |
| Group 2 — WDF      | 11.669 |   3 | 0.00861 |
| Group 3 — JS       | 12.835 |   3 | 0.00501 |
| Group 4 — ER       | 12.078 |   3 | 0.00712 |
| Group 5 — MSG      | 13.549 |   3 | 0.00359 |

Kruskal–Wallis tests: global and within each group.

``` r
knitr::kable(fw_letter_comparison,
             caption = "Dunn–Holm letters, compared only within each row.")
```

| Analysis           | Mock | AS9 | Blue | Green |
|:-------------------|:-----|:----|:-----|:------|
| Global             | a    | a   | b    | c     |
| Group 0 — Teachers | a    | a   | ab   | b     |
| Group 1 — KLT      | a    | ab  | b    | b     |
| Group 2 — WDF      | ab   | a   | ab   | b     |
| Group 3 — JS       | a    | a   | ab   | b     |
| Group 4 — ER       | ab   | a   | ab   | b     |
| Group 5 — MSG      | a    | ab  | b    | b     |

Dunn–Holm letters, compared only within each row.

``` r
knitr::kable(posthoc_table(fw_global), digits = 3,
             caption = "Global two-sided Dunn comparisons with Holm adjustment.")
```

| group1 | group2 |  n1 |  n2 | statistic | p        | p.adj    |
|:-------|:-------|----:|----:|----------:|:---------|:---------|
| Mock   | AS9    |  24 |  24 |    -1.031 | 0.30245  | 0.302449 |
| Mock   | Blue   |  24 |  28 |    -5.061 | \< 1e-04 | \< 1e-04 |
| Mock   | Green  |  24 |  20 |    -7.524 | \< 1e-04 | \< 1e-04 |
| AS9    | Blue   |  24 |  28 |    -3.990 | \< 1e-04 | 0.000198 |
| AS9    | Green  |  24 |  20 |    -6.541 | \< 1e-04 | \< 1e-04 |
| Blue   | Green  |  28 |  20 |    -2.973 | 0.00295  | 0.005902 |

Global two-sided Dunn comparisons with Holm adjustment.

``` r
knitr::kable(fw_global$summary[, 1:7], digits = 3,
             caption = "Global relative fresh weight: descriptive statistics and Dunn–Holm letters.")
```

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |       24 | 1.000 | 0.480 |  0.936 | 0.549 | a       |
| AS9       |       24 | 0.752 | 0.316 |  0.690 | 0.334 | a       |
| Blue      |       28 | 0.207 | 0.156 |  0.192 | 0.105 | b       |
| Green     |       20 | 0.052 | 0.022 |  0.049 | 0.027 | c       |

Global relative fresh weight: descriptive statistics and Dunn–Holm
letters.

Constructs sharing a letter have no statistically detected difference
under Dunn’s test with Holm adjustment. Constructs with no letter in
common differ at adjusted p \< 0.05. Shared letters do not establish
equivalence. Letters apply within an analysis only; different
significance patterns across groups do not themselves establish a Group
× Construct interaction.

## Global mean ± SD plot

The bar widths, narrow error bars and `theme_bw()` follow the
[single-gene bar plots in
TRoV_VT_Supplements](https://github.com/AimerGDiaz/TRoV_VT_Supplements/blob/main/Readme.Rmd).
Each point is one plant; bars and error bars use `ggpubr::mean_sd`.
Median and IQR are also reported in the tables to accompany the
rank-based inference.

<img src="Figures/Relative_Fresh_Weight.png" alt="Global relative fresh weight with Dunn–Holm significance letters" width="100%">

## Per-group analysis

Every plant is retained within its original group. Each plot shows mean
± SD relative to that group’s Mock mean, with its own Dunn–Holm letters.
Sample counts are given in Mock / AS9 / Blue / Green order. Panels use
their own y-axis ranges. Small sample sizes (3–5 plants per construct
per group) limit precision and power; absence of significance does not
imply absence of an effect.

# Combined RT-qPCR analysis of Group 6 and KTL

## Technical replicate checks and PP2A normalization

The analysis combines `Data2026/qPCR/group6_ReInterpreted.csv` and
`Data2026/qPCR/KTL_qPCR.csv`. Technical wells are averaged within each
Group × Treatment × Biological sample × Target combination before
pairing TuMV CP with PP2A. Sample numbers are unique within each group
and treatment; identical numbers across groups are not treated as the
same plant.

ΔCq = mean Cq(CP) − mean Cq(PP2A). Relative expression = 2^−ΔCq, and
log2(relative expression) = −ΔCq. PP2A is the reference gene; no
treatment calibrator is used. This calculation assumes comparable
amplification efficiencies close to 100%; the export does not establish
those efficiencies. See the [MIQE guidance on qPCR
normalization](https://academic.oup.com/clinchem/article/71/6/634/8119148).

Each treatment has two biological samples from each group (four
combined). Missing Cq values are recorded as non-detections, with no
numerical imputation. A mean based on one detected well is flagged; only
samples with at least one detected CP and PP2A well enter the normalized
analysis; excluded samples are saved in
`Results/qPCR_Combined/qpcr_excluded.csv`. Technical ranges above 1 Cq
are flagged for review rather than automatically removed. KTL includes
several such pairs and several single detected wells, so its
contribution requires assay-quality review. Group 6 AS9 sample 2 has one
CP well. Missing Group 6 Green PP2A sample labels are explicitly
interpreted from the plate layout: B01/B02 = sample 1 and B03/B04 =
sample 2, paired with F01/F02 and F03/F04. This interpretation needs
confirmation from the sample sheet.

Group 6 CP NTC amplifies at Cq 30.62; KTL NTCs have no reported Cq. Mock
amplification, especially near the NTC signal, cannot establish genuine
viral RNA without melt-curve and contamination checks. NTCs are excluded
from normalization and treatment tests. Mock remains in the QC tables
and in the statistical comparison family but is excluded from the
expression visualizations. Blue and Green remain colour labels pending
confirmation of the challenge-treatment identities.

``` r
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
# Retain incomplete sample records for QC, but do not impute reference Cq.
qpcr_excluded <- subset(qpcr_data,
  !is.finite(Mean_Cq_CP) | !is.finite(Mean_Cq_PP2A))
qpcr_excluded$Reason <- ifelse(!is.finite(qpcr_excluded$Mean_Cq_PP2A),
  "No detected PP2A Cq; cannot normalize", "No detected CP Cq; cannot normalize")
qpcr_data <- subset(qpcr_data, is.finite(Mean_Cq_CP) & is.finite(Mean_Cq_PP2A))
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
#qpcr_model <- qpcr_models$Log2_expression
qpcr_model <- qpcr_models$Relative_expression
qpcr_check <- subset(qpcr_diagnostics, Scale == "Relative_expression")
qpcr_anova <- NULL
#if (qpcr_check$Levene_p >= 0.05 & qpcr_check$Shapiro_p >= 0.05) {  
if (qpcr_check$Levene_p >= 0.05) {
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
for (item in c("qpcr_qc", "qpcr_ntc", "qpcr_excluded", "qpcr_data", "qpcr_diagnostics",
               "qpcr_posthoc", "qpcr_summary")) {
  write.csv(get(item), paste0("Results/qPCR_Combined/", item, ".csv"), row.names = FALSE)
}
capture.output(cat(qpcr_method, "\n"), print(qpcr_test), print(qpcr_posthoc),
               file = "Results/qPCR_Combined/Statistical_tests.txt")


# Visualize PP2A-normalized relative expression on the log2 scale.
qpcr_relative_summary <- do.call(rbind, lapply(levels(qpcr_data$Construct), function(treatment) {
  values <- subset(qpcr_data, Construct == treatment)$Log2_Expression
  data.frame(Construct = treatment, Mean = mean(values), SD = sd(values),
    Letters = unname(qpcr_letters[treatment]),
    label_y = max(max(values), mean(values) + sd(values)))
}))
qpcr_relative_summary$label_y <- qpcr_relative_summary$label_y +
  0.06 * diff(range(qpcr_data$Log2_Expression))
qpcr_relative_plot <- ggplot2::ggplot(qpcr_data,
  ggplot2::aes(Construct, Log2_Expression, fill = Construct)) +
  ggplot2::stat_summary(fun = mean, geom = "bar", width = 0.7) +
  ggplot2::stat_summary(fun.data = ggpubr::mean_sd, geom = "errorbar", width = 0.2) +
  ggplot2::geom_point(ggplot2::aes(shape = Group),
    position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 2026), size = 3) +
  ggplot2::geom_text(data = qpcr_relative_summary,
    ggplot2::aes(Construct, label_y, label = Letters), inherit.aes = FALSE, size = 6) +
  ggplot2::scale_fill_manual(values = c("Mock" = "#FA9EB4",AS9 = "#fecf92", Blue = "#336B87", Green = "#768966")) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
  ggplot2::theme_bw(base_size = 16) + ggplot2::guides(fill = "none") +
  ggplot2::labs(title = "PP2A-normalized TuMV CP expression",
    subtitle = "Group 6 and KTL; mean +/- SD",
    x = NULL, y = "log2(relative expression) = -Delta Cq")
# Letters retain the currently configured group-adjusted ANOVA and Tukey comparisons.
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
```

## Normality and variance checks before ANOVA

Models include Group as a block: response ~ Group + Construct.
Shapiro–Wilk tests assess model residual normality on the original
relative-expression and log2(relative-expression) scales. Median-centred
Levene tests assess residual variance differences among treatments;
there are four samples per treatment. PP2A Cq is also inspected as a
reference-gene diagnostic. These tests have limited power and do not
establish reference-gene stability, sample independence or assay
validity. [ANOVA assumption
checks](https://www.itl.nist.gov/div898/handbook/pri/section2/pri245.htm)
also require inspection of the residual plots.

``` r
knitr::kable(qpcr_diagnostics, digits = 4,
  caption = "Group-adjusted residual normality and variance checks.")
```

| Scale               | Shapiro_W | Shapiro_p | Levene_F | Levene_p |
|:--------------------|----------:|----------:|---------:|---------:|
| PP2A_Cq             |    0.9538 |    0.5513 |   6.8068 |   0.0062 |
| Relative_expression |    0.7752 |    0.0013 |   2.1477 |   0.1474 |
| Log2_expression     |    0.9747 |    0.9080 |   1.8994 |   0.1836 |

Group-adjusted residual normality and variance checks.

<!--<img src="Figures/qPCR_Combined_Diagnostics.png" alt="Residual Q-Q and fitted-value diagnostics for the combined Group 6 and KTL models" width="100%"> -->

## Group-adjusted comparisons and significance letters

Inference uses log2(relative expression) = −ΔCq. The normality and
variance checks below are applied to the PP2A-normalized expression data
before selecting a test; no treatment calibrator is involved. If
Shapiro–Wilk and Levene p-values are both at least 0.05, treatment
effects are tested by comparing the Group-only model with Group +
Construct, followed by Tukey-adjusted estimated marginal mean
comparisons. Otherwise, the code reports a within-Group permutation test
and Holm-adjusted pairwise permutation tests; this alternative requires
exchangeability within groups under the null. The additive ANOVA assumes
a common treatment effect across groups and does not model a Group ×
Construct interaction. All results remain exploratory pending
confirmation of independent biological samples, the Green reference-well
pairing and assay QC.

``` r
cat(qpcr_method, "\n")
```

    ## Exploratory ANOVA on -Delta Cq, adjusted for Group; Tukey comparisons

``` r
print(qpcr_test)
```

    ## Analysis of Variance Table
    ## 
    ## Model 1: Relative_Expression ~ Group
    ## Model 2: Relative_Expression ~ Group + Construct
    ##   Res.Df      RSS Df Sum of Sq      F    Pr(>F)    
    ## 1     14 16312709                                  
    ## 2     11  3548109  3  12764601 13.191 0.0005787 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
knitr::kable(qpcr_posthoc, digits = 4,
  caption = "All six adjusted comparisons, including Mock.")
```

| contrast     |   estimate |       SE |  df | t.ratio | p.value |
|:-------------|-----------:|---------:|----:|--------:|--------:|
| Mock - AS9   |    -2.5506 | 401.5939 |  11 | -0.0064 |  1.0000 |
| Mock - Blue  |  -259.3618 | 401.5939 |  11 | -0.6458 |  0.9148 |
| Mock - Green | -2135.6339 | 401.5939 |  11 | -5.3179 |  0.0012 |
| AS9 - Blue   |  -256.8112 | 401.5939 |  11 | -0.6395 |  0.9170 |
| AS9 - Green  | -2133.0833 | 401.5939 |  11 | -5.3115 |  0.0012 |
| Blue - Green | -1876.2721 | 401.5939 |  11 | -4.6721 |  0.0032 |

All six adjusted comparisons, including Mock.

``` r
knitr::kable(qpcr_summary, digits = 3,
  caption = "Pooled descriptive statistics and significance letters.")
```

| Construct | n_biological | Mean_log2_expression | SD_log2_expression | Geometric_mean_expression | Letters |
|:----------|-------------:|---------------------:|-------------------:|--------------------------:|:--------|
| Mock      |            4 |               -1.041 |              3.583 |                     0.486 | a       |
| AS9       |            4 |                1.608 |              1.715 |                     3.048 | a       |
| Blue      |            4 |                7.452 |              1.829 |                   175.052 | a       |
| Green     |            4 |               10.942 |              0.651 |                  1966.786 | b       |

Pooled descriptive statistics and significance letters.

### Relative expression normalized to PP2A

<img src="Figures/qPCR_Combined_RelativeExpression.png" alt="Log2 PP2A-normalized TuMV CP relative expression, with significance letters and individual Group 6 and KTL samples" width="100%">

Relative expression = 2^−ΔCq, where ΔCq = mean Cq(CP) − mean Cq(PP2A).
Bars show mean ± SD of log2(relative expression) = −ΔCq; each point is
one biological sample, with shape identifying Group 6 or KTL. The
significance letters retain the currently configured group-adjusted
analysis of untransformed relative expression; only the plotted values
are log2-transformed. Treatments sharing a letter have no statistically
detected difference at adjusted p \< 0.05; shared letters do not
establish equivalence. All six treatment pairs, including Mock, form the
adjustment family, with the treatment selection shown in the plot.

``` r
knitr::kable(qpcr_relative_summary[, c("Construct", "Mean", "SD", "Letters")],
  digits = 3, caption = "Log2 relative expression (-Delta Cq): mean and SD.")
```

| Construct |   Mean |    SD | Letters |
|:----------|-------:|------:|:--------|
| Mock      | -1.041 | 3.583 | a       |
| AS9       |  1.608 | 1.715 | a       |
| Blue      |  7.452 | 1.829 | a       |
| Green     | 10.942 | 0.651 | b       |

Log2 relative expression (-Delta Cq): mean and SD.

CP measurements capture total TuMV RNA and cannot distinguish AS9 from
TuGFP. The colour-labelled comparisons alone therefore do not establish
cross-protection. Combined tables and statistical output are saved in
`Results/qPCR_Combined/`.

# References

<div id="refs" class="references csl-bib-body">

<div id="ref-karasov2017mechanisms" class="csl-entry">

1\. Karasov TL, Chae E, Herman JJ, Bergelson J. Mechanisms to mitigate
the trade-off between growth and defense. The Plant Cell.
2017;29:666–80.

</div>

<div id="ref-nicaise2014crop" class="csl-entry">

2\. Nicaise V. Crop immunity against viruses: Outcomes and future
challenges. Frontiers in Plant Science. 2014;5:660.
<https://doi.org/10.3389/fpls.2014.00660>.

</div>

<div id="ref-zhou2012strategies" class="csl-entry">

3\. Zhou C, Zhou Y. Strategies for viral cross protection in plants. In:
Antiviral resistance in plants: Methods and protocols. Humana Press;
2012. p. 69–81. <https://doi.org/10.1007/978-1-61779-882-5_5>.

</div>

<div id="ref-wu2024turnip" class="csl-entry">

4\. Wu G, Fang X, Yu T, Chen J, Yan F. Turnip mosaic virus pathogenesis
and host resistance mechanisms in Brassica. Horticultural Plant Journal.
2024;10:947–60. <https://doi.org/10.1016/j.hpj.2024.03.001>.

</div>

<div id="ref-hafren2018turnip" class="csl-entry">

5\. Hafrén A, Üstün S, Hochmuth A, Svenning S, Johansen T, Hofius D.
Turnip mosaic virus counteracts selective autophagy of the viral
silencing suppressor HCpro. Plant physiology. 2018;176:649–62.

</div>

</div>
