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

# Whole-class RT-qPCR analysis

This separate analysis uses the supplied PP2A-normalized expression
table for **JJ, Group_KTL, ER, MSG, WDF and TAs**, saved in
`Data2026/qPCR/Whole_class_PP2A_relative_expression.csv`. The updated
table has 48 sample positions: 44 observed values and four missing
entries (both MSG Mock replicates, WDF AS9 replicate 2 and WDF Mock
replicate 2). There are 11 AS9, 12 Blue, 12 Green and 9 Mock
observations. Values are used as supplied relative expression (2^−ΔCq),
without reconstructing Cq values or applying a treatment calibrator.
This whole-class section includes MSG as requested and does not change
the earlier Group 6/KTL analysis; the all-group correlation below uses
this updated table.

Three reported values are zero: both JJ Mock replicates and ER AS9
replicate 2. They remain zero in the full dataset and primary rank
analysis. Their status as rounded low expression, non-detection or true
zero cannot be determined from this processed table. They are omitted
only from the log2 visualization and its diagnostic model; no
pseudocount is added. The updated values include Group_KTL Blue
replicate 2 = 146.34, TAs Green replicate 2 = 1923.25, and MSG AS9
replicates = 0.42 and 0.57. The four blank MSG/WDF entries are missing,
excluded from tests and plots, and saved separately in
`Results/qPCR_WholeClass/class_missing.csv`; they are not replaced with
zeros. The raw-data QC caveats above still apply.

## Data preparation and whole-class analysis code

``` r
knitr::kable(class_wide, digits = 2,
  caption = "Supplied whole-class TuMV CP expression relative to PP2A.")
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

Supplied whole-class TuMV CP expression relative to PP2A.

``` r
knitr::kable(class_summary, digits = 3,
  caption = "Whole-class descriptive statistics; log2 summaries include positive values only.")
```

| Construct |   n | zeros |     Mean |       SD |   Median |     IQR | Mean_log2_positive | SD_log2_positive | Letters |
|:----------|----:|------:|---------:|---------:|---------:|--------:|-------------------:|-----------------:|:--------|
| Mock      |   9 |     2 |    1.812 |    2.761 |    0.510 |   1.260 |             -0.354 |            2.891 | a       |
| AS9       |  11 |     1 |    3.766 |    4.645 |    0.900 |   7.460 |              0.707 |            2.283 | a       |
| Blue      |  12 |     0 |  512.242 |  625.031 |  333.075 | 387.043 |              7.910 |            2.478 | b       |
| Green     |  12 |     0 | 1877.157 | 1292.733 | 1444.575 | 949.170 |             10.635 |            0.819 | b       |

Whole-class descriptive statistics; log2 summaries include positive
values only.

## Normality checks and comparisons across treatments

Diagnostic models compare treatments only (response ~ Construct),
pooling all laboratory groups. Shapiro–Wilk tests assess residual
normality and median-centred Levene tests assess residual variance
differences among treatments. The raw expression model includes all 44
observed values; the log2 diagnostic includes only 41 positive values. A
satisfactory diagnostic on the positive subset does not validate
excluding zero-valued samples from the primary analysis.

The primary comparison pools all laboratory groups and retains all 44
observed values, including the three zeros. A Kruskal–Wallis test
compares relative expression among Mock, AS9, Blue and Green, followed
by two-sided Dunn comparisons with Holm adjustment across all six pairs.
Dunn tests use ranks across all four treatments and a correction for
ties. Group is not included as a block or model term; group identities
remain descriptive point symbols only. Missing observations are omitted
without imputation. These rank tests assume independent biological
samples and assess distributional differences; a median-shift
interpretation additionally requires comparable distribution shapes.

``` r
knitr::kable(class_diagnostics, digits = 4,
  caption = "Whole-class residual normality and variance diagnostics.")
```

| Scale              |   n | Shapiro_W | Shapiro_p | Levene_F | Levene_p |
|:-------------------|----:|----------:|----------:|---------:|---------:|
| All_values         |  44 |    0.6643 |    0.0000 |   4.1292 |   0.0122 |
| Log2_positive_only |  41 |    0.9314 |    0.0161 |   2.0651 |   0.1216 |

Whole-class residual normality and variance diagnostics.

``` r
knitr::kable(class_omnibus, digits = 4,
  caption = "Pooled Kruskal-Wallis test on all 44 observed expression values.")
```

| Method                |   n |       H |  df |   p |
|:----------------------|----:|--------:|----:|----:|
| Pooled Kruskal-Wallis |  44 | 34.9444 |   3 |   0 |

Pooled Kruskal-Wallis test on all 44 observed expression values.

``` r
knitr::kable(class_posthoc, digits = 4,
  caption = "Pooled Dunn comparisons with tie correction and Holm-adjusted p-values.")
```

| group1 | group2 |  n1 |  n2 |       Z |      p | p_Holm |
|:-------|:-------|----:|----:|--------:|-------:|-------:|
| Mock   | AS9    |   9 |  11 | -0.4969 | 0.6192 | 0.6192 |
| Mock   | Blue   |   9 |  12 | -3.1096 | 0.0019 | 0.0075 |
| Mock   | Green  |   9 |  12 | -5.0225 | 0.0000 | 0.0000 |
| AS9    | Blue   |  11 |  12 | -2.7499 | 0.0060 | 0.0179 |
| AS9    | Green  |  11 |  12 | -4.7706 | 0.0000 | 0.0000 |
| Blue   | Green  |  12 |  12 | -2.0661 | 0.0388 | 0.0776 |

Pooled Dunn comparisons with tie correction and Holm-adjusted p-values.

## Whole-class expression plots

<img src="Figures/qPCR_WholeClass_RelativeExpression.png" alt="Whole-class PP2A-normalized expression for all 44 observed values, with group-specific symbols and significance letters" width="100%">

The original-scale plot includes all 44 observed values, including the
three zeros. Bars show arithmetic mean ± SD, and each point represents
one biological sample. Point symbols identify the six groups. Letters
come from the pooled Dunn comparisons with Holm adjustment following
Kruskal–Wallis, rather than a parametric test of the plotted means.
Treatments sharing a letter have no statistically detected difference at
adjusted p \< 0.05; shared letters do not establish equivalence.

<img src="Figures/qPCR_WholeClass_Log2.png" alt="Log2 view of 41 positive whole-class expression values; three zero-valued observations are omitted from this visualization only" width="100%">

The log2 view shows mean ± SD of log2(relative expression) for positive
values: 7 Mock, 10 AS9, 12 Blue and 12 Green observations. Its letters
still describe the primary analysis of all 44 observed values, including
the three zeros. This view cannot display the zero-valued observations
and should be read alongside the full-data plot and table. Results are
saved in `Results/qPCR_WholeClass/`.

# Relative fresh weight and PP2A-normalized viral RNA

This analysis uses all six groups from the updated whole-class
expression table. The mappings to fresh-weight groups are TAs → 0
(Teachers), Group_KTL → 1 (KLT), WDF → 2, JJ → 3 (JS), ER → 4, and MSG →
5. The plot displays **43 qPCR biological observations, including eight
Mock observations**. The four missing values are omitted without
imputation. TAs Mock replicate 2 (relative expression 0.02; log2 =
−5.644) is excluded from this plot only at the requested cutoff below
−5; its original value remains unchanged and is recorded in
`Results/FW_qPCR_Correlation/Plot_only_exclusions.csv`. Positive
expression is plotted as **log2(relative expression)**. At the requested
display positions, the three zero-expression observations are placed at
x = 0 without individual labels; this is a plotting convention because
log2(0) is undefined. Stored expression values remain unchanged, and no
pseudocount is added.

Fresh weight is divided by the corresponding group’s mean Mock fresh
weight. Individual plants cannot be paired across the fresh-weight and
qPCR files. Consequently, each qPCR biological replicate is plotted
against its group’s treatment mean fresh weight: points share a
fresh-weight coordinate when they share a group and treatment. These are
not 43 matched plant pairs. Biological replicate identifiers are
retained in the plot-data table; identical coordinates may overlap. No
SD bars or jitter are drawn.

The trend, confidence band and correlation tests continue to use 18
group-by-treatment means for AS9, Blue and Green, so displaying
individual qPCR replicates does not artificially increase the
statistical sample size. Each mean uses all available qPCR replicates,
with WDF AS9 based on one available observation. Mock is shown as
context but is excluded from fitting and testing because its low-level
CP signal is unreliable. The trend uses log2(mean relative expression),
calculated after averaging the raw expression values; this is different
from averaging log2-transformed observations.

The descriptive pooled Spearman coefficient summarizes the rank
association across these 18 means. A second rank correlation removes
group means from both sets of ranks. Its exact two-sided test enumerates
all (3!)^6 = 46,656 permutations of expression among treatments within
groups. It assumes exchangeability within each group under the null and
does not separate viral accumulation from other treatment effects. The
display positions assigned to zero-expression observations do not enter
these rank-based tests.

## Correlation and trend code

<img src="Figures/FW_vs_PP2A_expression.png" alt="All 43 displayed qPCR biological observations including Mock, with positive expression log2-transformed and zero expression displayed at x = 0, with the infected-treatment trend and confidence band; no SD bars or jitter" width="100%">

Orange identifies Mock; other colors identify infected treatments and
symbols identify groups; each point is a qPCR biological replicate. The
line shows a common regression slope with separate group intercepts,
averaged equally over groups. The shaded region is a pointwise 95%
confidence band from 1,999 bootstrap resamples of whole groups,
preserving the three infected-treatment means together. It describes
uncertainty in that trend, not dispersion or a prediction interval for
individual qPCR replicates or plants. Mock observations and zero-valued
records are displayed, but Mock does not contribute to the trend or
tests.

With only six groups and no individual-plant pairing, the intervals and
trends remain exploratory. They do not model measurement error in
expression means or establish a within-plant association or causation.
Treatment effects, shared Mock normalization and source qPCR QC can
influence the association. Existing analyses above are unchanged. Plot
records, mappings, coefficients and trend summaries are saved in
`Results/FW_qPCR_Correlation/`.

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
