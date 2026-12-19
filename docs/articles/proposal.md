# Final Project Proposal

**To:** BST260 Teaching Team, Fall 2026

**From:** Emily Zhang, GitHub: emilyz04

**Re:** Proposal for the final project

## Vignette 1: Waterborne

**Research question.** How does the type of etiologic agent relate to
the number of illnesses and deaths in a US waterborne disease outbreak?

**Related/previous work.** “Causes of outbreaks associated with drinking
water in the United States from 1971 to 2006” ([Craun et al.
2010](#ref-Craun2010)).

**Unit of analysis and population.** The unit is a single reported
outbreak. The population is waterborne disease outbreaks reported to CDC
in the US, from 1971-2023.

**Exposure.** I will group the many distinct etiology values into a few
broader categories, keeping missing or unknown etiology as its own
category. I will explore different grouping criteria and etiology
statuses.

**Outcome.** The outcome is illnesses and deaths, both of which are
continuous.

**Confounders.** I will adjust for water exposure, type, setting,
region, and decade, chosen because they affect both which agents occur
and how many people are exposed or reported.

## Vignette 2: NHANES

**Research question.** Is physical activity associated with systolic
blood pressure among US young adults?

**Related/previous work.** “Effect of moderate to high intensity aerobic
exercise on blood pressure in young adults: The TEPHRA open, two-arm,
parallel superiority randomized clinical trial.” ([Williamson et al.
2022](#ref-Williamson2022))

**Unit of analysis and population.** The unit is a survey participant.
The population is civilian, non-institutionalized US adults aged 19-40.

**Exposure.** The exposure is PhysActive (yes/no) and PhysActiveDays
(0-7), with missing responses excluded in the primary analysis but
included in the sensitivity analysis.

**Outcome.** The outcome is BPSysAve, average systolic blood pressure in
mm Hg, a continuous variable.

**Confounders.** I will adjust for age, sex, race/ethnicity, smoking,
education, and income, and will consider BMI in a secondary model
because it is likely on the causal pathway.

Craun, Gunther F., Joan M. Brunkard, Jonathan S. Yoder, et al. 2010.
“Causes of Outbreaks Associated with Drinking Water in the United States
from 1971 to 2006.” *Clinical Microbiology Reviews* (United States) 23
(3): 507–28. <https://doi.org/10.1128/CMR.00077-09>.

Williamson, Wilby, Adam James Lewandowski, Odaro John Huckstep, et al.
2022. “Effect of Moderate to High Intensity Aerobic Exercise on Blood
Pressure in Young Adults: The TEPHRA Open, Two-Arm, Parallel Superiority
Randomized Clinical Trial.” *EClinicalMedicine* (England) 48 (June):
101445. <https://doi.org/10.1016/j.eclinm.2022.101445>.
