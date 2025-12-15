# Nonparametric Analysis and Clinical Interpretation of Tmax Endpoints  
### Pumas Bioequivalence Course — Student Project 4

![Julia](https://img.shields.io/badge/Julia-1.11+-informational)
![Pumas](https://img.shields.io/badge/Pumas-Bioequivalence-blue)
![DataFrames.jl](https://img.shields.io/badge/DataFrames.jl-used-brightgreen)
![StatsPlots](https://img.shields.io/badge/StatsPlots-visualization-yellow)
![Nonparametric](https://img.shields.io/badge/Analysis-Nonparametric-orange)
![License](https://img.shields.io/badge/License-CC%20BY--SA%204.0-lightgrey)

This repository contains **Student Project 4** from the *Pumas Bioequivalence Course*, focusing on the **nonparametric analysis and clinical interpretation of Tmax (time to maximum concentration) endpoints** in bioequivalence studies.

![Banner](banner.png)

---

## 📘 Project Overview

Tmax is a **secondary pharmacokinetic endpoint** that reflects **absorption rate**, not exposure extent. Unlike AUC or Cmax, Tmax often exhibits:

- Discrete, sampling-time–limited values
- Tied observations
- Non-log-normal distributions

This project explores **why traditional parametric bioequivalence methods are not appropriate for Tmax**, and how **descriptive and nonparametric approaches** should be applied instead.

---

## 🎯 Learning Objectives

- Understand the statistical characteristics of Tmax
- Analyze secondary endpoints beyond AUC and Cmax
- Apply nonparametric and descriptive statistics
- Interpret Tmax differences in a **clinical and regulatory context**
- Connect statistical findings to **absorption rate and patient relevance**

---

## 🧪 Dataset Analyzed

| Dataset | Design | Endpoint |
|-------|------|---------|
| PJ2017_3_16 | 2×2 crossover | Tmax |

Data were loaded from **PharmaDatasets.jl**.

---

## 🔬 Analyses Performed

### Task 1 — Tmax Data Exploration
- Sampling-time constraints
- Frequency of tied values
- Missingness and range assessment

### Task 2 — Visualization
- Discrete histograms by formulation
- Boxplots (Test vs Reference)
- Paired subject plots
- Within-subject difference distributions

### Task 3 — Descriptive Analysis
- Median, IQR, and range by formulation
- Proportion of identical Tmax values
- Within-subject variability assessment

### Task 4 — Comparison with Traditional Analysis
- Standard ABE for AUC/Cmax (when available)
- Discussion of why GMR/TOST is inappropriate for Tmax
- Optional Wilcoxon signed-rank test (nonparametric)

### Task 5 — Clinical Interpretation
- Absorption rate implications
- Clinical relevance of observed Tmax differences
- Study design and sampling schedule considerations
- Regulatory perspective on secondary endpoints

---

## 📈 Figures

All generated plots are available in:
## 📈 Figures

All figures are stored in the `figures/` directory.

They illustrate:

- Discrete Tmax distributions driven by the sampling schedule  
- Within-subject variability in Tmax  
- Paired Test vs Reference Tmax comparisons  

These visualizations support the nonparametric and descriptive interpretation of Tmax.

---

## 📄 Reports & Documentation

- 📘 **Project questions & clinical interpretation**  
  `docs/student_project_4_questions.md`

- 📝 **Full analysis report (Markdown)**  
  `docs/student_project_4_report.md`

- 📊 **Execution outputs (console logs)**  
  `outputs/student_project_4_outputs.txt`

---

## ▶️ How to Run

Run the full analysis pipeline from the project root:

```bash
julia --project=. scripts/student_project_4_tmax_nonparametric.jl
````
---
This will:

- Load the **PJ2017_3_16** dataset
- Generate figures in `figures/`
- Write execution outputs to `outputs/`
- Produce the Markdown report in `docs/`

---

## 🧠 Key Takeaways

- **Tmax is a secondary endpoint** and should be interpreted descriptively rather than through strict bioequivalence testing
- **Nonparametric, median-based approaches** are more appropriate than log-scale or geometric mean methods
- **Sampling design strongly limits Tmax precision** due to discrete observation times and tied values
- **Clinical relevance outweighs strict statistical equivalence** when interpreting Tmax differences

----

## 🔗 Related Repositories

- **Project 2 — Reference Scaling & Narrow Therapeutic Index Drugs**  
  https://github.com/camontefusco/pumas-bioequivalence-course-project-reference-scaling-and-narrow-therapeutic-index-drugs
  
---

## 🧑‍🎓 Author

**Carlos Victor Montefusco Pereira**  
Pumas Bioequivalence Course

---

## Acknowledgments
** to PumasAI, Dr. Vijay Ivaturi, Dr. Yoni Nazarathy
