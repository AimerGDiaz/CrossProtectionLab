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

## Representative plants under normal light and UV

<figure>
<img src="Data2026/RepresentativePlantsUVLong.png" alt="Combined normal-light (top) and UV (bottom) views of representative Mock, Green, AS9 and Blue plants, from left to right." width="100%">
<figcaption>
<strong>Representative plants under normal light (top) and UV
illumination (bottom).</strong> From left to right: Mock (orange tag),
Green (green tag), AS9 (pink tag), and Blue (blue tag). Normal light
shows differences in plant size, while UV reveals the fluorescence
pattern. These images provide qualitative context; fluorescence
intensity is not quantified.
</figcaption>
</figure>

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

<img src="Figures/Relative_Fresh_Weight.png" alt="Global relative fresh weight with Dunn–Holm significance letters" width="100%">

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
comparisons.

These rank tests assess distributional differences. A difference can be
interpreted as a location or median shift when distribution shapes are
comparable. They retain the assumption of independent observations.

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

<!--## Per-group analysis
&#10;Every plant is retained within its original group. Each plot shows mean ± SD relative to that group's Mock mean, with its own Dunn–Holm letters. Sample counts are given in Mock / AS9 / Blue / Green order. Panels use their own y-axis ranges. Small sample sizes (3–5 plants per construct per group) limit precision and power; absence of significance does not imply absence of an effect.
-->
<!--# Combined RT-qPCR analysis of Group 6 and KTL
&#10;## Technical replicate checks and PP2A normalization
&#10;The analysis combines `Data2026/qPCR/group6_ReInterpreted.csv` and `Data2026/qPCR/KTL_qPCR.csv`. Technical wells are averaged within each Group × Treatment × Biological sample × Target combination before pairing TuMV CP with PP2A. Sample numbers are unique within each group and treatment; identical numbers across groups are not treated as the same plant.
&#10;ΔCq = mean Cq(CP) − mean Cq(PP2A). Relative expression = 2^−ΔCq, and log2(relative expression) = −ΔCq. PP2A is the reference gene; no treatment calibrator is used. This calculation assumes comparable amplification efficiencies close to 100%; the export does not establish those efficiencies. See the [MIQE guidance on qPCR normalization](https://academic.oup.com/clinchem/article/71/6/634/8119148).
&#10;Each treatment has two biological samples from each group (four combined). Missing Cq values are recorded as non-detections, with no numerical imputation. A mean based on one detected well is flagged; only samples with at least one detected CP and PP2A well enter the normalized analysis; excluded samples are saved in `Results/qPCR_Combined/qpcr_excluded.csv`. Technical ranges above 1 Cq are flagged for review rather than automatically removed. KTL includes several such pairs and several single detected wells, so its contribution requires assay-quality review. Group 6 AS9 sample 2 has one CP well. Missing Group 6 Green PP2A sample labels are explicitly interpreted from the plate layout: B01/B02 = sample 1 and B03/B04 = sample 2, paired with F01/F02 and F03/F04. This interpretation needs confirmation from the sample sheet.
&#10;Group 6 CP NTC amplifies at Cq 30.62; KTL NTCs have no reported Cq. Mock amplification, especially near the NTC signal, cannot establish genuine viral RNA without melt-curve and contamination checks. NTCs are excluded from normalization and treatment tests. Mock remains in the QC tables and in the statistical comparison family but is excluded from the expression visualizations. Blue and Green remain colour labels pending confirmation of the challenge-treatment identities.
&#10;
&#10;
## Normality and variance checks before ANOVA
&#10;Models include Group as a block: response ~ Group + Construct. Shapiro–Wilk tests assess model residual normality on the original relative-expression and log2(relative-expression) scales. Median-centred Levene tests assess residual variance differences among treatments; there are four samples per treatment. PP2A Cq is also inspected as a reference-gene diagnostic. These tests have limited power and do not establish reference-gene stability, sample independence or assay validity. [ANOVA assumption checks](https://www.itl.nist.gov/div898/handbook/pri/section2/pri245.htm) also require inspection of the residual plots.
&#10;
```r
knitr::kable(qpcr_diagnostics, digits = 4,
  caption = "Group-adjusted residual normality and variance checks.")
```
&#10;
&#10;Table: Group-adjusted residual normality and variance checks.
&#10;|Scale               | Shapiro_W| Shapiro_p| Levene_F| Levene_p|
|:-------------------|---------:|---------:|--------:|--------:|
|PP2A_Cq             |    0.9538|    0.5513|   6.8068|   0.0062|
|Relative_expression |    0.7752|    0.0013|   2.1477|   0.1474|
|Log2_expression     |    0.9747|    0.9080|   1.8994|   0.1836|
&#10;<img src="Figures/qPCR_Combined_Diagnostics.png" alt="Residual Q-Q and fitted-value diagnostics for the combined Group 6 and KTL models" width="100%"> 
&#10;## Group-adjusted comparisons and significance letters
&#10;
&#10;### Relative expression normalized to PP2A
&#10;<img src="Figures/qPCR_Combined_RelativeExpression.png" alt="Log2 PP2A-normalized TuMV CP relative expression, with significance letters and individual Group 6 and KTL samples" width="100%">
&#10;Relative expression = 2^−ΔCq, where ΔCq = mean Cq(CP) − mean Cq(PP2A). Bars show mean ± SD of log2(relative expression) = −ΔCq; each point is one biological sample, with shape identifying Group 6 or KTL. The significance letters retain the currently configured group-adjusted analysis of untransformed relative expression; only the plotted values are log2-transformed. Treatments sharing a letter have no statistically detected difference at adjusted p < 0.05; shared letters do not establish equivalence. All six treatment pairs, including Mock, form the adjustment family, with the treatment selection shown in the plot.
&#10;
```r
knitr::kable(qpcr_relative_summary[, c("Construct", "Mean", "SD", "Letters")],
  digits = 3, caption = "Log2 relative expression (-Delta Cq): mean and SD.")
```
&#10;
&#10;Table: Log2 relative expression (-Delta Cq): mean and SD.
&#10;|Construct |   Mean|    SD|Letters |
|:---------|------:|-----:|:-------|
|Mock      | -1.041| 3.583|a       |
|AS9       |  1.608| 1.715|a       |
|Blue      |  7.452| 1.829|a       |
|Green     | 10.942| 0.651|b       |
&#10;CP measurements capture total TuMV RNA and cannot distinguish AS9 from TuGFP. The colour-labelled comparisons alone therefore do not establish cross-protection. Combined tables and statistical output are saved in `Results/qPCR_Combined/`.
&#10;-->

# Whole-class RT-qPCR analysis

Relative expression is calculated as 2^−ΔCq, where ΔCq = Cq(TuMV CP) −
Cq(PP2A). We compare four treatments using results from all six groups:
9 Mock, 11 AS9, 12 Blue and 12 Green samples. Four missing values are
excluded; three reported zeros are retained.

## Data preparation

``` r
knitr::kable(class_wide, digits = 2,
  caption = "TuMV CP expression relative to PP2A.")
```

| Bio_Replicate | Sample |      JJ | Group_KTL |      ER |     MSG |     WDF |     TAs |
|--------------:|:-------|--------:|----------:|--------:|--------:|--------:|--------:|
|             1 | BLUE   |  504.95 |    413.62 |  792.35 | 2329.35 |   75.32 |  404.77 |
|             2 | BLUE   |    2.27 |    146.34 |  261.38 |  782.48 |  233.13 |  200.94 |
|             1 | GREEN  | 2105.58 |   1392.87 | 1337.20 | 1032.12 |  982.29 | 1496.28 |
|             2 | GREEN  | 5113.16 |   3734.93 |  861.08 |  794.86 | 1752.26 | 1923.25 |
|             1 | AS9    |    0.24 |      1.39 |    0.26 |    0.42 |   11.43 |    6.51 |
|             2 | AS9    |    9.09 |      0.90 |    0.00 |    0.57 |      NA |   10.62 |
|             1 | Mock   |    0.00 |      7.67 |    1.28 |      NA |    0.51 |    0.27 |
|             2 | Mock   |    0.00 |      1.25 |    5.31 |      NA |      NA |    0.02 |

TuMV CP expression relative to PP2A.

``` r
knitr::kable(class_summary[, c("Construct", "n", "Mean", "SD", "Letters")], digits = 3,
  caption = "Relative expression: sample counts and summary statistics.")
```

| Construct |   n |     Mean |       SD | Letters |
|:----------|----:|---------:|---------:|:--------|
| Mock      |   9 |    1.812 |    2.761 | a       |
| AS9       |  11 |    3.766 |    4.645 | a       |
| Blue      |  12 |  512.242 |  625.031 | b       |
| Green     |  12 | 1877.157 | 1292.733 | c       |

Relative expression: sample counts and summary statistics.

## Relative expression plot

Bars show mean ± SD, and each point is one biological sample. Letters
come from the unadjusted Dunn tests: treatments with no letter in common
differ at p \< 0.05.

``` r
# Use the same plotting style as the fresh-weight analysis.
plot_qpcr <- function(data, value, title, y_label) {
  data$Expression <- data[[value]]
  labels <- do.call(rbind, lapply(levels(data$Construct), function(treatment) {
    values <- subset(data, Construct == treatment)$Expression
    data.frame(Construct = treatment, Letters = class_letters[treatment],
      label_y = max(max(values), mean(values) + sd(values)) +
        0.08 * diff(range(c(0, data$Expression))))
  }))
  ggplot(data, aes(Construct, Expression, fill = Construct)) +
    stat_summary(fun.data = ggpubr::mean_sd, geom = "bar", width = 0.7) +
    stat_summary(fun.data = ggpubr::mean_sd, geom = "errorbar",
                 width = 0.2, linewidth = 0.6) +
    geom_point(position = position_jitter(width = 0.10, height = 0, seed = 2026),
               size = 2.3, alpha = 0.65, colour = "grey20") +
    geom_text(data = labels, aes(Construct, label_y, label = Letters),
              inherit.aes = FALSE, vjust = 0, size = 7) +
    scale_fill_manual(values = c(Mock = "#FA9EB4", AS9 = "#fecf92",
                                 Blue = "#336B87", Green = "#768966")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_bw(base_size = 19, base_family = "DejaVu Sans") +
    theme(legend.position = "none", plot.title = element_text(face = "bold"),
          plot.margin = margin(15, 20, 20, 25)) +
    labs(title = title, x = NULL, y = y_label)
}
class_expression_plot <- plot_qpcr(class_data, "Relative_Expression",
  "TuMV CP relative to PP2A", "Relative expression (mean ± SD)")
class_expression_plot
```

<img src="Readme_files/figure-gfm/qpcr-expression-plot-1.png" width="100%" />

## Log2 expression plot

The log2 view shows the 41 positive values. The three zeros remain in
the statistical tests but cannot be shown on a log2 scale. Both plots
use the same significance letters.

``` r
class_log2_plot <- plot_qpcr(class_positive, "Log2_Expression",
  "Log2 relative expression", "log2(TuMV CP relative to PP2A)")
class_log2_plot
```

<img src="Readme_files/figure-gfm/qpcr-log2-plot-1.png" width="100%" />

## Normality and variance checks

We use Shapiro–Wilk and Levene tests to check normality and equal
variance. We check the original expression values and their log2
transformation. Zero values are excluded only from the log2 check.
Normality is still rejected after transformation, so we use
Kruskal–Wallis.

## Kruskal–Wallis and Dunn tests

We compare Mock, AS9, Blue and Green using Kruskal–Wallis, followed by
Dunn tests for each treatment pair. All 44 available observations are
included, including zeros; missing values are left out.

``` r
knitr::kable(class_diagnostics, digits = 4,
  caption = "Normality and variance checks.")
```

| Scale              |   n | Shapiro_W | Shapiro_p | Levene_F | Levene_p |
|:-------------------|----:|----------:|----------:|---------:|---------:|
| All_values         |  44 |    0.6643 |    0.0000 |   4.1292 |   0.0122 |
| Log2_positive_only |  41 |    0.9314 |    0.0161 |   2.0651 |   0.1216 |

Normality and variance checks.

``` r
knitr::kable(class_omnibus, digits = 4,
  caption = "Kruskal-Wallis test.")
```

| Test           |   n |       H |  df |   p |
|:---------------|----:|--------:|----:|----:|
| Kruskal-Wallis |  44 | 34.9444 |   3 |   0 |

Kruskal-Wallis test.

``` r
knitr::kable(class_posthoc, digits = 4,
  caption = "Dunn tests (unadjusted p-values).")
```

| group1 | group2 |  n1 |  n2 | statistic |      p |
|:-------|:-------|----:|----:|----------:|-------:|
| Mock   | AS9    |   9 |  11 |    0.4969 | 0.6192 |
| Mock   | Blue   |   9 |  12 |    3.1096 | 0.0019 |
| Mock   | Green  |   9 |  12 |    5.0225 | 0.0000 |
| AS9    | Blue   |  11 |  12 |    2.7499 | 0.0060 |
| AS9    | Green  |  11 |  12 |    4.7706 | 0.0000 |
| Blue   | Green  |  12 |  12 |    2.0661 | 0.0388 |

Dunn tests (unadjusted p-values).

## Relative fresh weight and PP2A-normalized viral RNA Correlation

<img src="Figures/FW_vs_PP2A_expression.png" alt="All 43 displayed qPCR biological observations including Mock, with positive expression log2-transformed and zero expression displayed at x = 0, with the infected-treatment trend and confidence band; no SD bars or jitter" width="100%">

The displayed Spearman rho is calculated from the 18 infected-treatment
means. Orange identifies Mock; other colors identify infected treatments
and symbols identify groups; each point is a qPCR biological replicate.
The line is a simple linear regression fitted to the 18
infected-treatment means. The shaded area is its standard 95% confidence
band. The band shows uncertainty in the fitted mean, not the spread of
individual plants. Mock observations and zero-valued records are
displayed, but Mock does not contribute to the trend or tests.

# Conclusion

Taken together, the results support a protective effect of prior AS9
infection: immunized plants show lower viral accumulation and less
fresh-weight loss than plants challenged without prior immunization. The
negative association between viral RNA and relative fresh weight is
consistent with the growth–defense trade-off: effective protection helps
plants limit infection while preserving growth. Which allow us to
conclude, blue labelled plants were AS9 pre-inoculated plants.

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
