# Physical Activity and Systolic Blood Pressure Among US Young Adults, NHANES 2009-2012

## 1. Introduction

High blood pressure is a leading modifiable risk factor for
cardiovascular disease, and it is often thought of as a problem of
middle and older age. Under current guidelines, however, up to 40% of
young adults may have elevated blood pressure, and blood pressure in
young adulthood predicts later cardiovascular events ([Williamson et al.
2022](#ref-Williamson2022)). Increasing physical activity is a standard
first-line lifestyle recommendation for lowering blood pressure
([Cornelissen and Smart 2013](#ref-Cornelissen2013)), so whether
activity is related to blood pressure in this age group is a practical
question. This project asks it using the National Health and Nutrition
Examination Survey (NHANES), a program of the National Center for Health
Statistics that pairs household interviews with standardized physical
examinations, including blood pressure measurement, for a sample of the
civilian, non-institutionalized US population. The data are the 2009 to
2012 survey cycles, as distributed in the R package `NHANES`.

Prior work on this question comes mostly from trials. Cornelissen and
Smart ([2013](#ref-Cornelissen2013)) pooled 93 randomized trials of
exercise training in adults without cardiovascular disease (5,223
participants) and found that endurance training lowered systolic
pressure by 3.5 mm Hg on average. The reduction was 8.3 mm Hg in
hypertensive participants but only 0.75 mm Hg, with a confidence
interval that included zero, in participants with normal pressure, so
the benefit appears concentrated in those with the highest pressure.
Evidence in young adults specifically is thin. Williamson et al.
([2022](#ref-Williamson2022)) reported what they described as the first
trial of aerobic exercise for blood pressure in young adults,
randomizing 203 physically inactive 18 to 35 year olds with high-normal
or elevated blood pressure in Oxford, UK, to a 16-week aerobic training
program or a control group. They concluded that their results do not
support relying on aerobic exercise alone to control blood pressure at
this age.

Both studies tested structured exercise programs in selected volunteers,
which leaves open how everyday activity relates to blood pressure among
young adults in the general population, where blood pressure varies
widely and activity ranges from none to daily vigorous exercise. A
national sample can address this, although it cannot show that activity
causes lower pressure. Activity is correlated with age, sex, smoking,
education, and income, all of which also relate to blood pressure, so
the analysis adjusts for these. Based on the above, the research
question is as follows: Is physical activity associated with systolic
blood pressure among US adults aged 19 to 40?

## 2. Methods

NHANES is run by the National Center for Health Statistics at the CDC.
The data were obtained from version 2.1.4 of the R package `NHANES`,
which holds 77 variables for 10,000 participants, 5,000 from each of the
2009 to 2010 and 2011 to 2012 cycles. These rows were resampled from the
original `NHANESraw` data (20,293 participants). Systolic blood pressure
(`BPSysAve`) is the combined reading from the examination, in mm Hg.
Physical activity comes from the questionnaire: `PhysActive` records
whether the participant does moderate or vigorous sports, fitness, or
recreational activities (yes or no), and `PhysActiveDays` records the
number of days per week they do so.

``` r

library(tidyverse)
library(NHANES)
data(NHANES)
```

``` r

adults <- NHANES |> filter(Age >= 19, Age <= 40)

dat <- adults |>
  filter(!is.na(BPSysAve)) |>
  transmute(
    ID, SurveyYr, Age,
    sex = Gender,
    race = Race1,
    bp_sys = BPSysAve,
    bmi = BMI,
    phys_active = PhysActive,
    # days per week is blank for most people who report no activity: set those to 0
    active_days = case_when(
      PhysActive == "No" & is.na(PhysActiveDays) ~ 0,
      TRUE                                       ~ as.numeric(PhysActiveDays)
    ),
    smoker = Smoke100,
    education = case_when(
      is.na(Education) ~ NA_character_,
      str_detect(Education, regex("8th|9|high\\s*school", ignore_case = TRUE)) ~ "High school or less",
      str_detect(Education, regex("some", ignore_case = TRUE)) ~ "Some college",
      str_detect(Education, regex("college\\s*grad", ignore_case = TRUE)) ~ "College graduate"
    ),
    income = cut(HHIncomeMid, breaks = c(-Inf, 25000, 55000, 99999, Inf),
                 labels = c("<$25k", "$25-55k", "$55-100k", "$100k+"))
  ) |>
  mutate(education = factor(education, levels = c("High school or less",
                                                  "Some college", "College graduate")))

adj <- c("Age", "sex", "race", "smoker", "education", "income")

# People who said "No" to PhysActive but still report active days
n_conflict <- sum(dat$phys_active == "No" & dat$active_days > 0, na.rm = TRUE)

# Primary analysis: complete cases
cc <- dat |> drop_na(phys_active, all_of(adj))

# Sensitivity analysis: missing responses kept as their own category
dat_sens <- dat |>
  mutate(across(c(phys_active, smoker, education, income),
                \(x) fct_na_value_to_level(x, level = "Missing")))
```

Preprocessing (code above) keeps the 2,983 participants aged 19 to 40
and the 2,850 of them with a measured systolic blood pressure.
`PhysActiveDays` is blank for most participants who report no activity,
so it is set to 0 for them, which keeps them in the dose-response
analysis. The two activity variables do not always agree, however: 227
participants answered no to `PhysActive` but still reported one or more
active days, and they keep the days they reported. Covariates are age in
years, sex, race/ethnicity (the five-category `Race1`, since the
six-category version exists only for 2011 to 2012), smoking (at least
100 cigarettes in a lifetime), education (collapsed to high school or
less, some college, and college graduate), and household income
(collapsed from the survey’s bands to four groups). Education and
smoking are recorded only for participants aged 20 and older, so
19-year-olds have missing values for both. Activity status is recorded
for every participant in this age range with a measured blood pressure,
so missing responses arise only in the covariates, and they are handled
in two ways. The primary analysis uses complete cases, which leaves
2,495 participants, and the sensitivity analysis keeps everyone by
coding missing covariate values as their own “Missing” category.

The exploratory analysis tabulates participant characteristics by
activity status, shows the distribution of systolic pressure by activity
status and by days of activity, and tabulates missingness by variable
and by age. The primary model is a linear regression of systolic blood
pressure on activity status (yes or no), adjusted for age, sex,
race/ethnicity, smoking, education, and income, and its coefficient is
the adjusted mean difference in mm Hg between active and inactive
participants. A second model replaces the indicator with days of
activity per week (0 to 7) as a linear term, and a version with days as
categories checks the linearity assumption. A secondary model adds body
mass index, which is likely on the causal path from activity to blood
pressure, so its coefficient is read as the association not explained by
body size. Sensitivity analyses refit the primary model with the
missing-category data and add a sex-by-activity interaction. Residual
plots check the model assumptions, and results are reported as
associations with 95% confidence intervals.

## 3. Results

``` r

pct <- \(x) round(100 * mean(x, na.rm = TRUE), 1)
summ <- dat |>
  group_by(`Physical activity` = fct_na_value_to_level(phys_active, "Missing")) |>
  summarise(
    N = n(),
    `Age, median (IQR)` = sprintf("%g (%g-%g)", median(Age),
                                  quantile(Age, .25), quantile(Age, .75)),
    `Female (%)` = pct(sex == "female"),
    `Smoked 100+ cigarettes (%)` = pct(smoker == "Yes"),
    `College graduate (%)` = pct(education == "College graduate"),
    `BMI, mean` = round(mean(bmi, na.rm = TRUE), 1),
    `Systolic BP, mean (SD)` = sprintf("%.1f (%.1f)", mean(bp_sys), sd(bp_sys))
  )
knitr::kable(summ)
```

| Physical activity | N | Age, median (IQR) | Female (%) | Smoked 100+ cigarettes (%) | College graduate (%) | BMI, mean | Systolic BP, mean (SD) |
|:---|---:|:---|---:|---:|---:|---:|:---|
| No | 1116 | 30 (25-36) | 54.6 | 43.2 | 13.8 | 29.0 | 113.4 (12.8) |
| Yes | 1734 | 29 (24-35) | 45.3 | 37.6 | 36.3 | 27.7 | 115.0 (12.2) |

Table 1: Characteristics of participants aged 19 to 40 with a measured
blood pressure, by physical activity status.

``` r

miss <- dat |>
  summarise(across(c(phys_active, active_days, smoker, education, income, bmi),
                   \(x) round(100 * mean(is.na(x)), 1)))
grp <- dat |>
  group_by(phys_active) |>
  summarise(n = n(), m = round(mean(bp_sys), 1))
n_active <- grp$n[grp$phys_active == "Yes"]
fem   <- setNames(summ$`Female (%)`, summ$`Physical activity`)
coll  <- setNames(summ$`College graduate (%)`, summ$`Physical activity`)
smk   <- setNames(summ$`Smoked 100+ cigarettes (%)`, summ$`Physical activity`)
```

Of the 2,850 participants with a measured blood pressure, 1,734 (60.8%)
reported moderate or vigorous recreational activity
([Table 1](#tbl-summary)), and 2,495 had complete covariate data for the
primary analysis. Income was missing for 8.3%, education for 4.7%, and
smoking for 4.5%, the last two mainly because 19-year-olds were not
asked those questions. Active participants were less often female (45.3%
vs. 54.6%), more often college graduates (36.3% vs. 13.8%), and less
often smokers (37.6% vs. 43.2%) ([Table 1](#tbl-summary)). Unadjusted
mean systolic pressure was 115 mm Hg in active and 113.4 mm Hg in
inactive participants ([Figure 1](#fig-bp)). Mean pressure did not rise
or fall steadily with days of activity per week, and the intervals were
wide at higher day counts, where there were fewer participants
([Figure 2](#fig-days)).

``` r

dat |>
  drop_na(phys_active) |>
  ggplot(aes(phys_active, bp_sys)) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 0.7) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "firebrick") +
  labs(x = "Moderate or vigorous recreational activity",
       y = "Systolic blood pressure (mm Hg)") +
  theme_minimal()
```

![](NHANES_files/figure-html/fig-bp-1.png)

Figure 1: Systolic blood pressure by physical activity status. Boxes
show medians and quartiles.

``` r

dat |>
  drop_na(active_days) |>
  group_by(active_days) |>
  summarise(n = n(), m = mean(bp_sys), se = sd(bp_sys) / sqrt(n)) |>
  ggplot(aes(active_days, m)) +
  geom_pointrange(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = "Days of moderate or vigorous activity per week",
       y = "Mean systolic blood pressure (mm Hg)") +
  theme_minimal()
```

![](NHANES_files/figure-html/fig-days-1.png)

Figure 2: Mean systolic blood pressure by days of activity per week,
with 95% confidence intervals.

``` r

rhs <- "Age + sex + race + smoker + education + income"
f <- \(lhs_rest, extra = rhs) as.formula(paste("bp_sys ~", lhs_rest, "+", extra))

cc_days <- cc |> drop_na(active_days)
cc_bmi  <- cc |> drop_na(bmi)

m_main     <- lm(f("phys_active"), data = cc)
m_days     <- lm(f("active_days"), data = cc_days)
m_days_cat <- lm(f("factor(active_days)"), data = cc_days)
m_bmi      <- lm(f("phys_active + bmi"), data = cc_bmi)
m_sens     <- lm(f("phys_active"), data = dat_sens)
m_int      <- lm(f("phys_active * sex", "Age + race + smoker + education + income"), data = cc)

p_nonlin <- anova(m_days, m_days_cat)$`Pr(>F)`[2]
p_int    <- anova(m_main, m_int)$`Pr(>F)`[2]

# Coefficient, 95% CI and sample size for one term of a model
coef_row <- \(label, m, term) {
  ci <- confint(m)[term, ]
  tibble(Analysis = label, N = nobs(m), est = unname(coef(m)[term]),
         lo = ci[[1]], hi = ci[[2]],
         p = summary(m)$coefficients[term, "Pr(>|t|)"])
}

by_sex <- map(levels(cc$sex), \(s)
  coef_row(paste(str_to_title(s), "only"),
      lm(f("phys_active", "Age + race + smoker + education + income"),
         data = filter(cc, sex == s)),
      "phys_activeYes")) |>
  set_names(levels(cc$sex))

est <- list(
  main = coef_row("Primary: active vs. inactive", m_main, "phys_activeYes"),
  days = coef_row("Per additional active day per week", m_days, "active_days"),
  bmi  = coef_row("Adding BMI", m_bmi, "phys_activeYes"),
  sens = coef_row("Missing covariates kept as a category", m_sens, "phys_activeYes")
)

# Text helper: "1.2 mm Hg lower (95% CI -2.3 to -0.1)"
d <- \(x) sprintf("%.1f mm Hg %s (95%% CI %.1f to %.1f)", abs(x$est),
                  if_else(x$est < 0, "lower", "higher"), x$lo, x$hi)
```

``` r

list_rbind(c(est, by_sex)) |>
  mutate(`Difference (95% CI)` = sprintf("%.1f (%.1f to %.1f)", est, lo, hi),
         `P` = format.pval(p, digits = 2, eps = 0.001)) |>
  select(Analysis, N, `Difference (95% CI)`, `P`) |>
  knitr::kable()
```

| Analysis                              |    N | Difference (95% CI) | P       |
|:--------------------------------------|-----:|:--------------------|:--------|
| Primary: active vs. inactive          | 2495 | 1.2 (0.2 to 2.2)    | 0.0190  |
| Per additional active day per week    | 2086 | 0.1 (-0.1 to 0.3)   | 0.4220  |
| Adding BMI                            | 2486 | 1.6 (0.7 to 2.6)    | \<0.001 |
| Missing covariates kept as a category | 2850 | 1.4 (0.5 to 2.3)    | 0.0027  |
| Female only                           | 1232 | 1.1 (-0.2 to 2.5)   | 0.1025  |
| Male only                             | 1263 | 1.2 (-0.3 to 2.6)   | 0.1211  |

Table 2: Adjusted difference in systolic blood pressure (mm Hg)
associated with physical activity. All models adjust for age, sex,
race/ethnicity, smoking, education, and income (sex is not adjusted for
in the sex-specific rows). P is the p-value for the activity
coefficient.

After adjustment for age, sex, race/ethnicity, smoking, education, and
income, active participants had systolic pressure 1.2 mm Hg higher (95%
CI 0.2 to 2.2) than inactive participants ([Table 2](#tbl-models)). Each
additional active day per week was associated with a difference of 0.1
mm Hg higher (95% CI -0.1 to 0.3), and a test of the linear day term
against separate effects for each day (not shown in the table) gave p =
0.023. Adding BMI, which is on the likely causal path, gave a difference
of 1.6 mm Hg higher (95% CI 0.7 to 2.6). Keeping participants with
missing responses (n = 2,850) gave 1.4 mm Hg higher (95% CI 0.5 to 2.3).
The difference was 1.1 mm Hg higher (95% CI -0.2 to 2.5) in women and
1.2 mm Hg higher (95% CI -0.3 to 2.6) in men, with an interaction
p-value of 0.87 (also not shown in the table).

``` r

tibble(fitted = fitted(m_main), resid = resid(m_main)) |>
  ggplot(aes(fitted, resid)) +
  geom_point(alpha = 0.2, size = 0.7) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_smooth(se = FALSE, colour = "firebrick") +
  labs(x = "Fitted systolic blood pressure (mm Hg)", y = "Residual (mm Hg)") +
  theme_minimal()
```

![](NHANES_files/figure-html/fig-resid-1.png)

Figure 3: Residuals against fitted values for the primary model.

Residuals were centered on zero with roughly constant spread across
fitted values, apart from a small number of large positive residuals
that reflect the right skew of blood pressure ([Figure 3](#fig-resid)).

## 4. Discussion

Physical activity was not associated with lower systolic blood pressure
among US adults aged 19 to 40. After adjustment, participants who
reported moderate or vigorous recreational activity had systolic
pressure 1.2 mm Hg higher (95% CI 0.2 to 2.2) than inactive
participants, and each additional active day per week was associated
with a difference of 0.1 mm Hg higher (95% CI -0.1 to 0.3)
([Table 2](#tbl-models)). The estimates were similar in women and men
(interaction p = 0.87) and when participants with missing covariates
were kept (1.4 mm Hg higher (95% CI 0.5 to 2.3)). The difference is
small, about a tenth of the standard deviation of systolic pressure, and
its lower confidence limit is close to zero, so it is not strong
evidence that activity raises pressure. This fits the trial evidence
from previous studies. Cornelissen and Smart
([2013](#ref-Cornelissen2013)) found almost no reduction in participants
with normal pressure (0.75 mm Hg, with an interval that included zero),
and the mean systolic pressure here was about 114 mm Hg. Williamson et
al. ([2022](#ref-Williamson2022)) likewise concluded that aerobic
exercise alone should not be relied on to control blood pressure in
young adults.

The positive direction should be interpreted cautiously. Inactive
participants had a higher mean BMI (29.0 vs. 27.7 kg/m²), and adding BMI
did not weaken the association (1.6 mm Hg higher (95% CI 0.7 to 2.6)),
so lower body weight among active people does not explain it. However,
BMI cannot separate muscle from fat, and body composition, diet,
alcohol, sodium intake, and sleep were not measured, so residual
confounding is possible in either direction. Self-reported recreational
activity may also reflect who plays sports or trains regularly, which
differs from the supervised aerobic programs tested in trials.

There are multiple limitations to this analysis. The design is
cross-sectional, so the estimates are associations, and reverse
causation is possible, for example if people with higher pressure are
advised to limit exertion. Activity is a self-report that does not
capture intensity, duration, or activity at work, and the two activity
variables disagree for 227 participants who answered no but reported
active days, which adds measurement error that would typically pull
estimates toward zero. Blood pressure comes from a single examination,
and there is no information on outside factors that may reduce
hypertension, such as antihypertensive medication or pregnancy. The
complete-case analysis dropped 355 of 2,850 participants, because of
missing covariate responses, although the sensitivity analysis that kept
them gave a similar result. Most importantly, the `NHANES` package is a
resampled version of the data, and this analysis does not use the survey
weights or the clustered design. The NHANES documentation warns that
ignoring them can overstate significance, which matters here because the
primary interval only just excludes zero, so the finding is fragile. The
activity results are also one of several models and were not adjusted
for multiple comparisons.

Future analyses should consider using `NHANESraw` with the survey
weights, strata, and primary sampling units, which would allow
population-level estimates and valid standard errors. Combining more
survey cycles would add power, and NHANES cycles with objective
measurements would replace self-reported activity. Separating aerobic
from resistance activity, and examining people with higher baseline
pressure where trials find larger effects, would test whether an effect
is hidden in subgroups. Longitudinal data would be needed to address
direction of effect.

In conclusion, among US adults aged 19 to 40 in NHANES 2009 to 2012,
recreational physical activity was not associated with lower systolic
blood pressure, and active participants had slightly higher pressure
with no dose-response pattern. The finding agrees with trials suggesting
limited blood pressure benefit from exercise in young adults with normal
pressure, but the cross-sectional design and unweighted data mean it
should be read as a description of this sample and not as evidence that
activity raises blood pressure.

## References

Cornelissen, Veronique A., and Neil A. Smart. 2013. “Exercise Training
for Blood Pressure: A Systematic Review and Meta-Analysis.” *Journal of
the American Heart Association* (England) 2 (1): e004473.
<https://doi.org/10.1161/JAHA.112.004473>.

Williamson, Wilby, Adam James Lewandowski, Odaro John Huckstep, et al.
2022. “Effect of Moderate to High Intensity Aerobic Exercise on Blood
Pressure in Young Adults: The TEPHRA Open, Two-Arm, Parallel Superiority
Randomized Clinical Trial.” *EClinicalMedicine* (England) 48 (June):
101445. <https://doi.org/10.1016/j.eclinm.2022.101445>.
