# Etiologic Agents and the Size of US Waterborne Disease Outbreaks, 1971-2023

## 1. Introduction

Drinking water treatment is one of the major public health achievements
of the twentieth century, yet waterborne disease outbreaks still occur
in the United States through drinking water, recreational water, and
building water systems. When an outbreak is investigated, health
departments report the suspected or confirmed etiologic agent, the
setting and type of water exposure, and the number of people who became
ill or died, and the CDC compiles these reports into a national record.
This project uses that record for 1971 to 2023 to ask how the type of
etiologic agent relates to the size and severity of a waterborne
outbreak.

The most direct prior work is Craun et al. ([2010](#ref-Craun2010)), who
analyzed the 833 outbreaks, 577,991 illnesses, and 106 deaths reported
to the national Waterborne Disease and Outbreak Surveillance System from
1971 to 2006. They found fewer outbreaks over time, a growing share in
individual water systems and from premise plumbing deficiencies, and the
rising importance of *Legionella* after it was added to the system in
2001. Agent, water system, and time period are therefore intertwined, so
water exposure and decade are covariates here. Deaths were also rare
relative to illnesses, so deaths per outbreak will be sparse. Collier et
al. ([2021](#ref-Collier2021)) took a complementary approach and
estimated about 7.15 million waterborne illnesses, 118,000
hospitalizations, and 6,630 deaths per year in the US, with most
hospitalizations and deaths from biofilm-associated pathogens such as
*Legionella*, nontuberculous mycobacteria, and *Pseudomonas*. Their
estimate covers all waterborne illness, not only reported outbreaks, so
it leaves open whether the same agents drive the largest or deadliest
reported outbreaks.

Knowing whether some agents produce larger or deadlier outbreaks helps
prioritize prevention and response resources. Reported outbreaks are
only a fraction of waterborne illness, the agent is often unknown, and
outbreak size also depends on the water system, setting, region, and
era, so a comparison of agents has to account for these factors. The
research question is therefore: How does the type of etiologic agent
relate to the number of illnesses and deaths in a reported US waterborne
disease outbreak?

## 2. Methods

The data are the National Outbreak Reporting System (NORS) Public Data
from the CDC, and is served through the Socrata Open Data API. They were
obtained as the `waterborne` dataset in the course package
`finalproject`. The download is a list of 66,713 outbreak records from
1971 to 2023 covering all modes of transmission. Fields that do not
apply to a record, such as food vehicle for a water outbreak, are absent
from it, so combining the list into a table creates missing values.

``` r

library(tidyverse)
data(waterborne, package = "finalproject")
wb_raw <- bind_rows(waterborne)
```

``` r

# Map each reported agent to a broad category
classify_agent <- function(x) {
  case_when(
    is.na(x) | str_detect(x, regex("^unknown", ignore_case = TRUE)) ~ "Unknown",
    str_detect(x, regex("norovirus|hepatitis|rotavirus|adenovirus|enterovirus|astrovirus|sapovirus|other - virus",
                        ignore_case = TRUE)) ~ "Virus",
    str_detect(x, regex("cryptosporidium|giardia|cyclospora|naegleria|entamoeba|toxoplasma|acanthamoeba|schistosom|blastocystis|endolimax",
                        ignore_case = TRUE)) ~ "Parasite",
    str_detect(x, regex("legionella", ignore_case = TRUE)) ~ "Legionella",
    str_detect(x, regex("salmonella|shigella|escherichia|campylobacter|vibrio|yersinia|clostridium|staphylococcus|bacillus|pseudomonas|mycobacter|leptospira|aeromonas|plesiomonas|helicobacter|pantoea|providencia|streptococcus|other - bacterium",
                        ignore_case = TRUE)) ~ "Other bacteria",
    TRUE ~ "Chemical/toxin/other"
  )
}

# One category per outbreak; mixed if agents span more than one category
group_outbreak <- function(e) {
  if (is.na(e)) return("Unknown")
  g <- unique(classify_agent(str_split_1(e, ";")))
  if (length(g) > 1) g <- setdiff(g, "Unknown")   # ignore unknown components
  if (length(g) == 1) g else "Mixed"
}

region_lookup <- tibble(state = state.name, region = as.character(state.region))

wb <- wb_raw |>
  rename(id = `:id`) |>
  select(-starts_with(":")) |>
  filter(primary_mode == "Water") |>
  mutate(
    across(c(year, month, illnesses, deaths, hospitalizations), as.numeric),
    date   = make_date(year, month, 1),
    decade = factor(floor(year / 10) * 10),
    agent_group = factor(map_chr(etiology, group_outbreak),
                         levels = c("Unknown", "Virus", "Parasite", "Legionella",
                                    "Other bacteria", "Chemical/toxin/other", "Mixed")),
    status_group = case_when(
      is.na(etiology_status)                 ~ "None reported",
      str_detect(etiology_status, "Suspected") ~ "Any suspected",
      TRUE                                   ~ "All confirmed"
    ),
    exposure = if_else(str_detect(water_exposure, ";"), "Multiple", water_exposure),
    setting_group = case_when(
      is.na(setting) | setting %in% c("Unknown", "Other") ~ "Unknown/other",
      str_detect(setting, ";") ~ "Multiple",
      str_detect(setting, regex("hospital|nursing|assisted living|healthcare", ignore_case = TRUE)) ~ "Healthcare",
      str_detect(setting, regex("hotel|resort|casino", ignore_case = TRUE)) ~ "Lodging",
      str_detect(setting, regex("home|residen|apartment|subdivision|trailer|shelter", ignore_case = TRUE)) ~ "Residential",
      setting %in% c("Community/municipality", "Native American Reservation") ~ "Community",
      str_detect(setting, regex("camp|park|beach|outdoor area|wilderness|forest|recreation|fee-based|zoo|festival|ship|backcountry",
                                ignore_case = TRUE)) ~ "Recreation/outdoor",
      TRUE ~ "Other facility"
    ),
    any_death = deaths > 0
  ) |>
  left_join(region_lookup, by = "state") |>
  mutate(region = replace_na(region, "Other/multistate"))
```

Preprocessing (code above) combines the list into a table, keeps the
3106 outbreaks whose primary mode is water, and converts counts and
dates from text to numbers. State is mapped to US census region, with
non-state locations grouped as “Other/multistate”. Several fields can
hold multiple semicolon-separated values, for example when an outbreak
has several agents or water types. Outbreaks with more than one water
exposure are labeled “Multiple”, and each listed agent is assigned to a
broad category: virus, parasite, *Legionella*, other bacteria, or
chemical/toxin/other. Outbreaks with agents in more than one category
are labeled “Mixed”, and those with a missing or unknown etiology form
an “Unknown” category and are kept. The 95 raw setting labels are
collapsed into eight groups: healthcare, lodging, residential,
community, recreation/outdoor, other facility, unknown/other, and
multiple. Models use complete cases, and missingness is tabulated by
etiology group to check for patterns.

The exploratory analysis summarizes outbreaks over time, missingness,
and the distributions of illnesses and deaths (on a log scale) by
etiology group, and cross-tabulates etiology with water exposure,
setting, region, and decade. Illnesses per outbreak are extremely
right-skewed (one 1993 outbreak reported 403,000 illnesses), so the
primary model is a linear regression of log illnesses, which estimates
ratios of geometric mean outbreak size between agent groups. Deaths are
rare, so the outcome is whether an outbreak had any death, modeled with
bias-reduced logistic regression, which stays stable when some agent
groups have very few deaths. Both models use etiology group as the
exposure, with other bacteria as the reference group, and water
exposure, setting group, region, and decade as covariates. Sensitivity
analyses refit the models on confirmed etiologies only and on
drinking-water outbreaks only, which matches the scope of Craun et al.
([2010](#ref-Craun2010)), and check the illnesses result with a negative
binomial model that excludes the 1993 outbreak. In the sensitivity
analyses for deaths, *Legionella* is compared with all other agents
combined. Results are reported as associations with 95% confidence
intervals.

## 3. Results

``` r

summ <- wb |>
  group_by(agent_group) |>
  summarise(
    Outbreaks = n(),
    `Median illnesses (IQR)` = sprintf("%g (%g-%g)", median(illnesses),
                                       quantile(illnesses, .25), quantile(illnesses, .75)),
    `Total illnesses` = format(sum(illnesses), big.mark = ","),
    `Outbreaks with a death` = sum(any_death, na.rm = TRUE),
    `% with a death` = round(100 * mean(any_death, na.rm = TRUE), 1),
    `Total deaths` = sum(deaths, na.rm = TRUE),
    `Death data missing (%)` = round(100 * mean(is.na(deaths)), 1)
  ) |>
  arrange(desc(Outbreaks)) |>
  rename(`Agent group` = agent_group)
knitr::kable(summ)
```

| Agent group | Outbreaks | Median illnesses (IQR) | Total illnesses | Outbreaks with a death | % with a death | Total deaths | Death data missing (%) |
|:---|---:|:---|:---|---:|---:|---:|---:|
| Legionella | 935 | 3 (2-5) | 6,676 | 264 | 29.9 | 555 | 5.7 |
| Parasite | 650 | 13 (5-39.75) | 488,527 | 3 | 0.5 | 54 | 6.8 |
| Other bacteria | 560 | 11 (5-33) | 35,600 | 11 | 2.5 | 33 | 21.8 |
| Unknown | 521 | 30 (10-79) | 89,132 | 1 | 0.2 | 1 | 9.6 |
| Chemical/toxin/other | 226 | 9 (4-20) | 8,908 | 3 | 1.4 | 4 | 5.8 |
| Virus | 171 | 35 (14-80) | 21,954 | 1 | 0.7 | 1 | 11.7 |
| Mixed | 43 | 15 (6.5-49.5) | 3,796 | 1 | 2.4 | 2 | 2.3 |

Table 1: Waterborne outbreaks by etiologic agent group, 1971-2023.

Of the 3,106 waterborne outbreaks, *Legionella* accounted for the most
(935), followed by parasites (650), other bacteria (560), and unknown
etiology (521) ([Table 1](#tbl-summary)). The mix of agents changed
sharply over time ([Figure 1](#fig-decade)). Reported outbreaks rose
from 296 in the 1970s to 1,037 in the 2010s, *Legionella* outbreaks rose
from 20 to 509, and the share with unknown etiology fell. Death status
was missing for 303 outbreaks (9.8%), most often for other bacteria
(21.8%).

``` r

wb |>
  count(decade, agent_group) |>
  group_by(decade) |>
  mutate(p = n / sum(n)) |>
  ggplot(aes(decade, p, fill = agent_group)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Decade", y = "Share of outbreaks", fill = "Agent group") +
  theme_minimal()
```

![](waterborne_files/figure-html/fig-decade-1.png)

Figure 1: Share of waterborne outbreaks by agent group and decade.

Outbreaks were typically small (median 9 illnesses, IQR 3 to 31) but
extremely skewed. The 1993 *Cryptosporidium* outbreak in Wisconsin
reported 403,000 illnesses and 50 deaths, which is 62% of all 654,593
illnesses in the data. *Legionella* outbreaks were the smallest (median
3, IQR 2 to 5), while viral (median 35) and unknown-etiology (median 30)
outbreaks were the largest ([Figure 2](#fig-illnesses)).

``` r

wb |>
  mutate(agent_group = fct_reorder(agent_group, illnesses, median)) |>
  ggplot(aes(agent_group, illnesses)) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 0.7) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "firebrick") +
  scale_y_log10(labels = scales::comma) +
  coord_flip() +
  labs(x = NULL, y = "Illnesses per outbreak") +
  theme_minimal()
```

![](waterborne_files/figure-html/fig-illnesses-1.png)

Figure 2: Illnesses per outbreak by agent group (log scale). Boxes show
medians and quartiles.

``` r

library(brglm2)

d <- wb |> mutate(agent_group = relevel(agent_group, ref = "Other bacteria"))
rhs <- ~ agent_group + exposure + setting_group + region + decade

m_ill   <- lm(update(rhs, log(illnesses) ~ .), data = d)
m_death <- glm(update(rhs, any_death ~ .), data = d, family = binomial,
               method = "brglmFit", type = "MPL_Jeffreys")

# Ratio of geometric means (illnesses) and odds ratios (deaths), 95% Wald CIs
agent_est <- function(m, outcome) {
  co <- summary(m)$coefficients
  co <- co[grepl("^agent_group", rownames(co)), , drop = FALSE]
  tibble(outcome = outcome, group = sub("^agent_group", "", rownames(co)),
         est = exp(co[, "Estimate"]),
         lo  = exp(co[, "Estimate"] - 1.96 * co[, "Std. Error"]),
         hi  = exp(co[, "Estimate"] + 1.96 * co[, "Std. Error"]))
}
est <- bind_rows(agent_est(m_ill, "Illnesses: ratio of geometric means"),
                 agent_est(m_death, "Any death: odds ratio"))
fmt <- function(g, o) {
  r <- est |> filter(group == g, outcome == o)
  sprintf("%.2f (95%% CI %.2f to %.2f)", r$est, r$lo, r$hi)
}
o_ill <- "Illnesses: ratio of geometric means"
o_dth <- "Any death: odds ratio"

# Negative binomial check, excluding the 1993 outbreak
m_nb <- MASS::glm.nb(update(rhs, illnesses ~ .), data = filter(d, illnesses < 4e5),
                     control = glm.control(maxit = 500))
nb <- exp(coef(m_nb))
```

After adjustment for water exposure, setting, region, and decade, the
geometric mean size of a *Legionella* outbreak was 0.47 (95% CI 0.40 to
0.56) times that of an outbreak caused by other bacteria
([Figure 3](#fig-forest)). Viral outbreaks were larger than those of
other bacteria, with a ratio of 2.29 (95% CI 1.85 to 2.84). Mixed-agent
and parasitic outbreaks were also larger, with ratios of 1.82 (95% CI
1.24 to 2.69) and 1.17 (95% CI 1.01 to 1.36). A negative binomial model
excluding the 1993 outbreak gave the same ordering, with rate ratios of
0.46 for *Legionella* and 2.2 for viruses.

Deaths were concentrated in one agent. Across the 2,803 outbreaks with
known death status, 284 (10.1%) had at least one death, and 555 of the
650 reported deaths (85%) were in *Legionella* outbreaks. Overall, 264
of 882 *Legionella* outbreaks with known status (29.9%) had a death,
compared with 0.2% to 2.5% for every other group
([Table 1](#tbl-summary)). The only large non-*Legionella* death count
came from the 1993 *Cryptosporidium* outbreak (50 of the 54 parasite
deaths). After adjustment, the odds ratio for a death in a *Legionella*
outbreak, relative to other bacteria, was 39.79 (95% CI 16.37 to 96.70).
The odds were lower than for other bacteria in outbreaks of unknown
etiology (OR 0.07 (95% CI 0.01 to 0.35)) and parasites (OR 0.23 (95% CI
0.07 to 0.75)). Estimates for viruses, chemicals/toxins, and mixed
outbreaks were imprecise because they had so few deaths.

``` r

est |>
  mutate(outcome = factor(outcome, levels = c(o_ill, o_dth)),
         group = factor(group, levels = rev(c("Legionella", "Parasite", "Virus", "Unknown",
                                              "Chemical/toxin/other", "Mixed")))) |>
  ggplot(aes(est, group)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  scale_x_log10() +
  facet_wrap(~outcome, scales = "free_x") +
  labs(x = "Estimate relative to other bacteria", y = NULL) +
  theme_minimal()
```

![](waterborne_files/figure-html/fig-forest-1.png)

Figure 3: Adjusted associations of agent group with outbreak size and
any death, relative to other bacteria (log scale, 95% CI).

The main findings held in the sensitivity analyses
([Table 2](#tbl-sens)). In confirmed-etiology and drinking-water-only
outbreaks, *Legionella* outbreaks remained smaller and far more often
fatal than other outbreaks. The larger size of viral outbreaks held
among confirmed etiologies but weakened in drinking-water outbreaks,
where the confidence interval included 1.

``` r

sens <- function(dat, label) {
  dat <- dat |> mutate(across(c(agent_group, exposure, setting_group, region, decade),
                              \(x) droplevels(factor(x))))
  covs <- c("exposure", "setting_group", "region", "decade")
  covs <- covs[sapply(dat[covs], nlevels) >= 2]
  m  <- lm(reformulate(c("agent_group", covs), response = "log(illnesses)"), data = dat)
  co <- summary(m)$coefficients
  g  <- function(term) {
    b <- co[term, "Estimate"]; s <- co[term, "Std. Error"]
    sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s))
  }
  dd <- dat |> filter(!is.na(deaths)) |>
    mutate(legionella = agent_group == "Legionella",
           across(all_of(covs), droplevels))
  covs_d <- covs[sapply(dd[covs], nlevels) >= 2]
  md <- glm(reformulate(c("legionella", covs_d), response = "any_death"),
            data = dd, family = binomial)
  cd <- summary(md)$coefficients["legionellaTRUE", ]
  tibble(Analysis = label, Outbreaks = nrow(dat),
         `Legionella (illnesses)` = g("agent_groupLegionella"),
         `Virus (illnesses)` = g("agent_groupVirus"),
         `Legionella vs. all others (OR, any death)` =
           sprintf("%.0f (%.0f-%.0f)", exp(cd[1]), exp(cd[1] - 1.96 * cd[2]), exp(cd[1] + 1.96 * cd[2])))
}
bind_rows(
  sens(d, "All waterborne outbreaks"),
  sens(filter(d, status_group == "All confirmed"), "Confirmed etiology only"),
  sens(filter(d, exposure == "Drinking water"), "Drinking water only")
) |> knitr::kable()
```

| Analysis | Outbreaks | Legionella (illnesses) | Virus (illnesses) | Legionella vs. all others (OR, any death) |
|:---|---:|:---|:---|:---|
| All waterborne outbreaks | 3106 | 0.47 (0.40-0.56) | 2.29 (1.85-2.84) | 131 (56-307) |
| Confirmed etiology only | 2180 | 0.40 (0.33-0.48) | 2.24 (1.78-2.82) | 102 (41-253) |
| Drinking water only | 1256 | 0.24 (0.17-0.33) | 1.34 (0.95-1.89) | 33 (11-102) |

Table 2: Sensitivity analyses. Illnesses columns give ratios of
geometric means relative to other bacteria; the last column compares
Legionella with all other agents combined.

## 4. Discussion

The type of etiologic agent was strongly associated with both the size
and the severity of waterborne outbreaks, and the two outcomes pointed
in different directions. *Legionella* outbreaks were the smallest in the
data but by far the deadliest, accounting for 85% of all deaths, while
viral and unknown-etiology outbreaks were the largest and almost never
fatal. This fits the burden estimates of Collier et al.
([2021](#ref-Collier2021)), who found that biofilm-associated pathogens,
including *Legionella*, cause most of the hospitalizations and deaths
from waterborne disease. It also extends them, because the outbreak
record shows that these deaths occur in small clusters and not in large,
visible events. A plausible reason for this could be that *Legionella*
mainly harms people who are already vulnerable, with 39% of the
*Legionella* outbreaks coming from healthcare settings. Larger outbreaks
are more likely to come from a contaminated supply shared by many
people, which could explain why the agents that spread that way produce
more illnesses per outbreak. They also show how much the outbreak total
depends on rare events, as a single 1993 *Cryptosporidium* outbreak
makes up 62% of all reported illnesses.

Several results suggest that surveillance, and not only biology, shapes
these patterns. Nearly all *Legionella* outbreaks reported before 2000
involved a death (92% to 100% by decade), compared with 19% to 29%
since, and 81% of all *Legionella* outbreaks were reported from 2010
onward. Craun et al. ([2010](#ref-Craun2010)) noted that *Legionella*
was added to the national surveillance system in 2001, so the early
outbreaks were probably recognized because people died, and later
reporting captured many milder clusters. The larger size of viral
outbreaks relative to other bacteria also weakened to a non-significant
ratio of 1.34 when only drinking-water outbreaks were analyzed.
Outbreaks of unknown etiology were also large, but 58% of them were from
the 1970s and 1980s, when testing was more limited and agents were less
often identified.

Several limitations apply. The data come from voluntary reports by
health departments, so they capture only outbreaks that were noticed,
investigated, and reported, and reporting practices changed over the 53
years covered. Adjusting for decade only partly handles this, because
the effect of agent on outbreak size and deaths may itself have changed
over time. Outbreak size also depends on how many people were exposed,
and the data have no information on population served or water system
size. Death status was missing for 9.8% of outbreaks, and for 21.8% of
other-bacteria outbreaks, which is the reference group in the models, so
complete-case results could be biased if missing deaths are not random.
Outside *Legionella*, there were only one to eleven outbreaks with a
death per group, so those estimates are imprecise. Grouping many agent
labels into seven categories involved judgment, and the “unknown” and
“mixed” groups combine very different situations. The sample also
includes recreational water outbreaks, unlike the earlier drinking-water
work, although the drinking-water analysis gave the same conclusions for
*Legionella*. Finally, the analysis is observational and describes
outbreaks and not individual people, so the estimates are associations
and not effects of an agent.

Future work could address several of these gaps. Restricting the
analysis to recent years, when reporting is more consistent, or adding
an agent-by-decade interaction would show whether the *Legionella*
pattern is stable. Hospitalizations are recorded in the data and might
be a less sparse measure of severity than deaths, if enough outbreaks
report it. Multiple imputation could test how much the missing death
data matter, models with state-level random effects could account for
differences in reporting between jurisdictions, and a finer agent
grouping (for example, *Cryptosporidium* versus *Giardia*) could
separate agents that were combined here. Linking outbreaks to water
system data would allow adjustment for the number of people exposed.

In conclusion, among reported US waterborne outbreaks from 1971 to 2023,
the agent behind an outbreak was strongly related to its size and
severity. *Legionella* outbreaks were small but responsible for most
deaths, while viral outbreaks were larger and rarely fatal. Because the
reporting of these outbreaks has changed over time, the findings are
best read as patterns in the reported record. They suggest that
prevention and surveillance aimed only at large outbreaks would miss the
agent responsible for most deaths.

## References

Collier, Sarah A., Li Deng, Elizabeth A. Adam, et al. 2021. “Estimate of
Burden and Direct Healthcare Cost of Infectious Waterborne Disease in
the United States.” *Emerging Infectious Diseases* (United States) 27
(1): 140–49. <https://doi.org/10.3201/eid2701.190676>.

Craun, Gunther F., Joan M. Brunkard, Jonathan S. Yoder, et al. 2010.
“Causes of Outbreaks Associated with Drinking Water in the United States
from 1971 to 2006.” *Clinical Microbiology Reviews* (United States) 23
(3): 507–28. <https://doi.org/10.1128/CMR.00077-09>.
