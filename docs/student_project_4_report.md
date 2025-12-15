# Student Project 4 — Nonparametric Analysis for Tmax Endpoints

- Dataset: **PJ2017_3_16**
- Generated: **2025-12-14T22:40:38.008**

## Task 1 — Tmax data exploration
- Rows: **64**; Subjects: **32**
- Missing Tmax: **0** (0.0%)
- Unique observed Tmax values (proxy for sampling times / discrete constraints):
  - `[0.25, 0.5, 1.0, 1.5, 2.0, 4.02]`

## Task 2 — Visualizations
Saved figures:
- `figures/tmax_hist_by_formulation.png`
- `figures/tmax_boxplot.png`
- `figures/tmax_paired_scatter.png`
- `figures/tmax_within_subject_diffs.png`

## Task 3 — Descriptive analysis
### By formulation (all observations)

| Formulation | n | Median | Q1 | Q3 | IQR | Min | Max |
|---|---:|---:|---:|---:|---:|---:|---:|
| R | 32 | 1 | 0.5 | 1 | 0.5 | 0.25 | 4.02 |
| T | 32 | 1 | 0.5 | 1.125 | 0.625 | 0.25 | 2 |

### Within-subject (paired median per subject)
- Paired subjects with both R and T medians: **32**
- Median ΔTmax (T − R): **0.0**
- IQR ΔTmax (T − R): **-0.5** to **0.5**
- Range ΔTmax (T − R): **-2.0199999999999996** to **1.25**
- Identical Tmax (Δ=0): **6** subjects (**18.75%**)

## Task 4 — Comparison with traditional AUC/Cmax analysis
- Standard ABE results (AUC/Cmax) are printed in the outputs file.
- Tmax is summarized with **medians and paired differences**, not log-scale GMR/TOST.

## Task 5 — Interpretation & clinical relevance

### Statistical Interpretation
- **Key findings:**
  - No missing Tmax data (0% missing), across 64 rows and 32 subjects.
  - The Tmax distribution is **discrete** with only **6 unique observed values**: `0.25, 0.5, 1.0, 1.5, 2.0, 4.02` (hrs).
  - Both formulations (Test vs Reference) have **very similar medians** (1.0 hrs) and IQRs.
  - Subject-level paired Tmax medians (T − R) yield a **median difference = 0.0 hrs**, with a range of **−2.02 to +1.25 hrs**.
  - **6 subjects (18.75%)** showed identical Tmax between Test and Reference formulations.
### Distribution Characteristics
  - Tmax is **discrete and tied** due to sampling schedule, with a **coarse grid** of sampling times.
  - The most frequent Tmax values are clustered around **0.5 hrs and 1.0 hrs**, reflecting sampling design.
### Reliability of Tmax Measurements
  - Tmax is **not a precise continuous measure**; its discreteness means values are constrained by the sampling grid.
  - Tmax variability within individuals is typically **small**, but **ties and the grid** limit finer distinctions.
### Limitations of Tmax Analysis
  - Small true differences in Tmax may be masked by **discrete values** (e.g., 0.5 → 1.0 hrs).
  - Geometric means and log-normal assumptions are **inappropriate for Tmax**; use medians and IQR instead.
### Clinical Relevance
- **Observed Tmax differences**:
  - Median ΔTmax (T − R) = **0.0 hrs** (no significant shift), and the IQR range is within **±0.5 hrs**.
  - **Median differences are not likely clinically relevant**, unless there are **critical timing windows** for drug effects.
- The **small observed shifts** in Tmax suggest **absorption rates are similar** for the Test and Reference formulations.
- Clinical importance would depend on whether **small timing differences** impact therapeutic effect (e.g., for fast-acting drugs).
### Study Design Implications
- The **sampling schedule** can impact Tmax measurement precision; adding **more frequent early sampling** would resolve finer differences.
- There’s a **trade-off between precision and burden**: more samples could improve precision but increase participant burden and study costs.
### Conclusion
- Tmax is **not a primary endpoint** for BE, but its analysis provides insight into **absorption rate** and **timing**.
- Given the observed results, **no clinically significant differences** were found in Tmax between the formulations.



