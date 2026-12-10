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

### Group 0 — Teachers

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 1.033 |  0.676 | 1.069 | a       |
| AS9       |        4 | 0.681 | 0.237 |  0.790 | 0.141 | a       |
| Blue      |        4 | 0.130 | 0.058 |  0.153 | 0.039 | ab      |
| Green     |        4 | 0.052 | 0.017 |  0.048 | 0.016 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p       | p.adj  |
|:-------|:-------|----:|----:|----------:|:--------|:-------|
| Mock   | AS9    |   4 |   4 |    -0.149 | 0.88184 | 0.8818 |
| Mock   | Blue   |   4 |   4 |    -2.044 | 0.04098 | 0.1639 |
| Mock   | Green  |   4 |   4 |    -2.861 | 0.00422 | 0.0253 |
| AS9    | Blue   |   4 |   4 |    -1.895 | 0.05809 | 0.1743 |
| AS9    | Green  |   4 |   4 |    -2.713 | 0.00668 | 0.0334 |
| Blue   | Green  |   4 |   4 |    -0.817 | 0.41366 | 0.8273 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_0.png" alt="Group 0 — Teachers: relative fresh weight with Dunn–Holm significance letters" width="100%">

### Group 1 — KLT

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 0.214 |  1.084 | 0.120 | a       |
| AS9       |        4 | 0.344 | 0.050 |  0.329 | 0.046 | ab      |
| Blue      |        5 | 0.119 | 0.033 |  0.125 | 0.016 | b       |
| Green     |        3 | 0.034 | 0.005 |  0.031 | 0.004 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p        | p.adj   |
|:-------|:-------|----:|----:|----------:|:---------|:--------|
| Mock   | AS9    |   4 |   4 |    -1.189 | 0.234419 | 0.47558 |
| Mock   | Blue   |   4 |   5 |    -2.663 | 0.007735 | 0.03868 |
| Mock   | Green  |   4 |   3 |    -3.440 | 0.000581 | 0.00349 |
| AS9    | Blue   |   4 |   5 |    -1.410 | 0.158527 | 0.47558 |
| AS9    | Green  |   4 |   3 |    -2.339 | 0.019320 | 0.07728 |
| Blue   | Green  |   5 |   3 |    -1.151 | 0.249611 | 0.47558 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_1.png" alt="Group 1 — KLT: relative fresh weight with Dunn–Holm significance letters" width="100%">

### Group 2 — WDF

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 0.286 |  0.944 | 0.230 | ab      |
| AS9       |        4 | 1.196 | 0.279 |  1.101 | 0.300 | a       |
| Blue      |        5 | 0.458 | 0.421 |  0.266 | 0.056 | ab      |
| Green     |        4 | 0.054 | 0.023 |  0.044 | 0.018 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p       | p.adj   |
|:-------|:-------|----:|----:|----------:|:--------|:--------|
| Mock   | AS9    |   4 |   4 |     0.701 | 0.48357 | 0.65934 |
| Mock   | Blue   |   4 |   5 |    -0.975 | 0.32967 | 0.65934 |
| Mock   | Green  |   4 |   4 |    -2.522 | 0.01167 | 0.05834 |
| AS9    | Blue   |   4 |   5 |    -1.713 | 0.08667 | 0.34667 |
| AS9    | Green  |   4 |   4 |    -3.223 | 0.00127 | 0.00762 |
| Blue   | Green  |   5 |   4 |    -1.684 | 0.09224 | 0.34667 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_2.png" alt="Group 2 — WDF: relative fresh weight with Dunn–Holm significance letters" width="100%">

### Group 3 — JS

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 0.383 |  0.944 | 0.471 | a       |
| AS9       |        4 | 0.804 | 0.337 |  0.720 | 0.402 | a       |
| Blue      |        5 | 0.197 | 0.040 |  0.198 | 0.037 | ab      |
| Green     |        3 | 0.041 | 0.008 |  0.037 | 0.007 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p       | p.adj  |
|:-------|:-------|----:|----:|----------:|:--------|:-------|
| Mock   | AS9    |   4 |   4 |    -0.446 | 0.65567 | 0.6557 |
| Mock   | Blue   |   4 |   5 |    -2.272 | 0.02310 | 0.0924 |
| Mock   | Green  |   4 |   3 |    -3.096 | 0.00196 | 0.0118 |
| AS9    | Blue   |   4 |   5 |    -1.802 | 0.07159 | 0.2148 |
| AS9    | Green  |   4 |   3 |    -2.683 | 0.00729 | 0.0364 |
| Blue   | Green  |   5 |   3 |    -1.151 | 0.24961 | 0.4992 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_3.png" alt="Group 3 — JS: relative fresh weight with Dunn–Holm significance letters" width="100%">

### Group 4 — ER

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 0.181 |  1.064 | 0.107 | ab      |
| AS9       |        4 | 1.240 | 0.270 |  1.131 | 0.214 | a       |
| Blue      |        4 | 0.222 | 0.125 |  0.179 | 0.082 | ab      |
| Green     |        3 | 0.094 | 0.021 |  0.086 | 0.019 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p       | p.adj  |
|:-------|:-------|----:|----:|----------:|:--------|:-------|
| Mock   | AS9    |   4 |   4 |     0.712 | 0.47637 | 0.6101 |
| Mock   | Blue   |   4 |   4 |    -1.543 | 0.12283 | 0.3685 |
| Mock   | Green  |   4 |   3 |    -2.454 | 0.01412 | 0.0706 |
| AS9    | Blue   |   4 |   4 |    -2.255 | 0.02412 | 0.0965 |
| AS9    | Green  |   4 |   3 |    -3.113 | 0.00185 | 0.0111 |
| Blue   | Green  |   4 |   3 |    -1.026 | 0.30507 | 0.6101 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_4.png" alt="Group 4 — ER: relative fresh weight with Dunn–Holm significance letters" width="100%">

### Group 5 — MSG

| Construct | n_plants |  Mean |    SD | Median |   IQR | Letters |
|:----------|---------:|------:|------:|-------:|------:|:--------|
| Mock      |        4 | 1.000 | 0.203 |  1.038 | 0.145 | a       |
| AS9       |        4 | 0.640 | 0.072 |  0.644 | 0.088 | ab      |
| Blue      |        5 | 0.169 | 0.060 |  0.164 | 0.038 | b       |
| Green     |        3 | 0.072 | 0.037 |  0.057 | 0.035 | b       |

Relative fresh weight and Dunn–Holm letters.

| group1 | group2 |  n1 |  n2 | statistic | p       | p.adj   |
|:-------|:-------|----:|----:|----------:|:--------|:--------|
| Mock   | AS9    |   4 |   4 |    -1.115 | 0.26496 | 0.52993 |
| Mock   | Blue   |   4 |   5 |    -2.687 | 0.00721 | 0.03606 |
| Mock   | Green  |   4 |   3 |    -3.314 | 0.00092 | 0.00552 |
| AS9    | Blue   |   4 |   5 |    -1.512 | 0.13056 | 0.39169 |
| AS9    | Green  |   4 |   3 |    -2.282 | 0.02249 | 0.08997 |
| Blue   | Green  |   5 |   3 |    -0.998 | 0.31838 | 0.52993 |

Two-sided Dunn comparisons with Holm adjustment.

<img src="Figures/Relative_Fresh_Weight_Group_5.png" alt="Group 5 — MSG: relative fresh weight with Dunn–Holm significance letters" width="100%">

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
