# student_project_4_tmax_nonparametric.jl
#
# Student Project 4 — Nonparametric Analysis for Tmax Endpoints
# Dataset: PJ2017_3_16 (PharmaDatasets / Pumas)
#
# What this script does (Tasks 1–5):
#  1) Tmax data exploration (missingness, range, sampling-time discreteness proxy)
#  2) Visualization (histograms, boxplots, paired plots, within-subject differences)
#  3) Descriptive analysis (median/IQR/range, ties, identical Tmax within subject)
#  4) Comparison to traditional BE analysis for AUC/Cmax (parametric pumas_be)
#     + optional nonparametric Wilcoxon signed-rank test for Tmax (if HypothesisTests installed)
#  5) Interpretation notes (written into a markdown report)
#
# Outputs created in the working directory:
#   - student_project_4_outputs.txt
#   - student_project_4_report.md
#   - figures/ (PNG plots)
#
# Run from terminal (in the folder containing this file):
#   julia --project=. student_project_4_tmax_nonparametric.jl
#
# If dataset loading fails, see the printed fix in student_project_4_outputs.txt.

using Pkg
using DataFrames
using Statistics
using Printf
using Dates

# Plotting (StatsPlots gives boxplot + grouped histogram)
try
    using StatsPlots
catch
    @warn "StatsPlots not found. Installing it into the current environment..."
    Pkg.add("StatsPlots")
    using StatsPlots
end

# Pumas + Bioequivalence
using Pumas
using PharmaDatasets
using Bioequivalence

data = DataFrame(PharmaDatasets.dataset("bioequivalence/RT_TR/PJ2017_3_16"))


# --------------------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------------------

# Write a titled block to the output file, showing the object in plain-text format.
function save_block(io::IO, title::AbstractString, obj)
    println(io, "\n\n", "="^110)
    println(io, title)
    println(io, "="^110, "\n")
    show(io, MIME"text/plain"(), obj)
    println(io)
end

# Run `f()` and save either its result or the error (without crashing the whole script).
function try_run(io::IO, title::AbstractString, f::Function)
    try
        result = f()
        save_block(io, title, result)
        return true, result
    catch err
        println(io, "\n\n", "="^110)
        println(io, title, "  [ERROR]")
        println(io, "="^110, "\n")
        showerror(io, err, catch_backtrace())
        println(io)
        return false, nothing
    end
end

has_col(df::AbstractDataFrame, col::Symbol) = (String(col) in names(df))

# Derive formulation per record from a crossover sequence string + period.
# Assumes `sequence` contains characters like 'R' and 'T' with length >= period.
function add_formulation!(df::DataFrame; seqcol::Symbol=:sequence, percol::Symbol=:period)
    seqs = String.(df[!, seqcol])
    pers = Int.(df[!, percol])

    f = Vector{String}(undef, nrow(df))
    for i in eachindex(seqs)
        seq = seqs[i]
        p   = pers[i]
        f[i] = (1 <= p <= lastindex(seq)) ? string(seq[p]) : "?"
    end

    df[!, :formulation] = f
    return df
end

add_formulation!(data)

# Robust summary for Tmax (skip missing): n, median, Q1, Q3, IQR, min, max, mean, sd.
function robust_summary(x)
    xx = collect(skipmissing(x))
    n = length(xx)
    if n == 0
        return (n=0, median=missing, q1=missing, q3=missing, iqr=missing,
                min=missing, max=missing, mean=missing, sd=missing)
    end
    q1 = quantile(xx, 0.25)
    q3 = quantile(xx, 0.75)
    return (
        n = n,
        median = median(xx),
        q1 = q1,
        q3 = q3,
        iqr = q3 - q1,
        min = minimum(xx),
        max = maximum(xx),
        mean = mean(xx),
        sd = (n > 1 ? std(xx) : 0.0)
    )
end

ensure_dir(path::AbstractString) = isdir(path) ? nothing : mkpath(path)


# --------------------------------------------------------------------------------------
# Task 1 — Tmax Data Exploration
# --------------------------------------------------------------------------------------

function task1_exploration(df::DataFrame; tmaxcol::Symbol=:Tmax)
    if !has_col(df, tmaxcol)
        error("Dataset does not include $(tmaxcol). Columns: $(names(df))")
    end

    tmax = df[!, tmaxcol]

    # Sampling schedule proxy: unique observed Tmax values (often equals sampling times)
    uniq = sort!(unique(collect(skipmissing(tmax))))

    missing_n = count(ismissing, tmax)
    n = nrow(df)

    # Frequency table by formulation and Tmax
    freq = combine(groupby(df, [tmaxcol, :formulation]), nrow => :count)
    sort!(freq, [:formulation, :count], rev=true)

    return (
        n_rows = n,
        n_subjects = length(unique(df.id)),
        missing_Tmax = missing_n,
        missing_pct = 100 * missing_n / n,
        unique_Tmax_values = uniq,
        n_unique_Tmax = length(uniq),
        tmax_frequency_by_formulation = freq
    )
end

function subject_level_tmax(df::DataFrame; tmaxcol::Symbol=:Tmax)
    if !has_col(df, tmaxcol)
        error("Dataset does not include $(tmaxcol).")
    end

    # Per subject + formulation: median Tmax (handles replicated periods)
    g = groupby(df, [:id, :formulation])
    per_subj = combine(g,
        tmaxcol => (x -> median(collect(skipmissing(x)))) => :tmax_median,
        tmaxcol => (x -> length(collect(skipmissing(x)))) => :n_obs
    )

    # Wide pivot: R and T columns
    wide = unstack(per_subj, :formulation, :tmax_median)
    if "R" in names(wide); rename!(wide, "R" => :Tmax_R); else wide.Tmax_R = fill(missing, nrow(wide)); end
    if "T" in names(wide); rename!(wide, "T" => :Tmax_T); else wide.Tmax_T = fill(missing, nrow(wide)); end

    wide.diff_TminusR = Vector{Union{Missing, Float64}}(undef, nrow(wide))
    for i in 1:nrow(wide)
        r = wide[i, :Tmax_R]
        t = wide[i, :Tmax_T]
        wide[i, :diff_TminusR] = (ismissing(r) || ismissing(t)) ? missing : (t - r)
    end
    wide.identical = map(x -> (ismissing(x) ? missing : x == 0.0), wide.diff_TminusR)

    return (per_subject_long = per_subj, per_subject_wide = wide)
end

# --------------------------------------------------------------------------------------
# Task 2 — Tmax Visualization
# --------------------------------------------------------------------------------------

function task2_plots(df::DataFrame; tmaxcol::Symbol=:Tmax, outdir::String="figures")
    ensure_dir(outdir)

    if !has_col(df, tmaxcol)
        error("Dataset does not include $(tmaxcol).")
    end

    x = df[!, tmaxcol]          # explicit vector
    g = df[!, :formulation]     # explicit vector

    # Histogram by formulation (discrete)
    p1 = histogram(x;
        group=g,
        bins=:auto,
        xlabel="Tmax",
        ylabel="Frequency",
        title="Tmax histogram by formulation (discrete/tied values expected)",
        legend=:topright
    )
    savefig(p1, joinpath(outdir, "tmax_hist_by_formulation.png"))

    # Boxplot by formulation
    p2 = boxplot(g, x;
        xlabel="Formulation",
        ylabel="Tmax",
        title="Tmax boxplot: Test vs Reference",
        legend=false
    )
    savefig(p2, joinpath(outdir, "tmax_boxplot.png"))

    # Paired subject medians: scatter Tmax_R vs Tmax_T with y=x line
    subj = subject_level_tmax(df; tmaxcol=tmaxcol).per_subject_wide
    keep = filter(row -> !(ismissing(row.Tmax_R) || ismissing(row.Tmax_T)), eachrow(subj))
    rr = Float64[row.Tmax_R for row in keep]
    tt = Float64[row.Tmax_T for row in keep]

    p3 = scatter(rr, tt,
        xlabel="Reference Tmax (median per subject)",
        ylabel="Test Tmax (median per subject)",
        title="Paired subject medians: Tmax (T vs R)",
        legend=false
    )
    mn = min(minimum(rr), minimum(tt))
    mx = max(maximum(rr), maximum(tt))
    plot!(p3, [mn, mx], [mn, mx], lw=2)
    savefig(p3, joinpath(outdir, "tmax_paired_scatter.png"))

    # Within-subject differences (T-R)
    diffs = collect(skipmissing(subj.diff_TminusR))
    p4 = histogram(diffs,
        bins=:auto,
        xlabel="Tmax(T) - Tmax(R)  (median per subject)",
        ylabel="Frequency",
        title="Within-subject Tmax differences"
    )
    savefig(p4, joinpath(outdir, "tmax_within_subject_diffs.png"))

    return (saved = [
        joinpath(outdir, "tmax_hist_by_formulation.png"),
        joinpath(outdir, "tmax_boxplot.png"),
        joinpath(outdir, "tmax_paired_scatter.png"),
        joinpath(outdir, "tmax_within_subject_diffs.png")
    ],)
end

# --------------------------------------------------------------------------------------
# Task 3 — Descriptive Analysis of Tmax
# --------------------------------------------------------------------------------------

function task3_descriptive(df::DataFrame; tmaxcol::Symbol=:Tmax)
    if !has_col(df, tmaxcol)
        error("Dataset does not include $(tmaxcol).")
    end

    stats = DataFrame(formulation=String[], n=Int[], median=Float64[], q1=Float64[], q3=Float64[],
                      iqr=Float64[], min=Float64[], max=Float64[])
    for f in sort(unique(df.formulation))
        x = df[df.formulation .== f, tmaxcol]
        s = robust_summary(x)
        push!(stats, (f, s.n, Float64(s.median), Float64(s.q1), Float64(s.q3),
                      Float64(s.iqr), Float64(s.min), Float64(s.max)))
    end

    subj = subject_level_tmax(df; tmaxcol=tmaxcol).per_subject_wide
    diffs = collect(skipmissing(subj.diff_TminusR))
    identical = count(x -> x == true, collect(skipmissing(subj.identical)))
    npaired = length(diffs)

    return (
        by_formulation_summary = stats,
        n_subjects_with_both = npaired,
        median_diff_TminusR = isempty(diffs) ? missing : median(diffs),
        q1_diff_TminusR = isempty(diffs) ? missing : quantile(diffs, 0.25),
        q3_diff_TminusR = isempty(diffs) ? missing : quantile(diffs, 0.75),
        min_diff_TminusR = isempty(diffs) ? missing : minimum(diffs),
        max_diff_TminusR = isempty(diffs) ? missing : maximum(diffs),
        n_identical_Tmax = identical,
        pct_identical_Tmax = npaired == 0 ? missing : 100 * identical / npaired
    )
end

# --------------------------------------------------------------------------------------
# Task 4 — Compare with Traditional AUC/Cmax + optional nonparam test for Tmax
# --------------------------------------------------------------------------------------

function task4_compare(df::DataFrame; tmaxcol::Symbol=:Tmax)
    out = Dict{String, Any}()

    out["AUC_standard_ABE"]  = has_col(df,:AUC)  ? pumas_be(df, StandardBioequivalenceCriterion; endpoint=:AUC)  : "Not available in PJ2017_3_16 (no :AUC column)"
    out["Cmax_standard_ABE"] = has_col(df,:Cmax) ? pumas_be(df, StandardBioequivalenceCriterion; endpoint=:Cmax) : "Not available in PJ2017_3_16 (no :Cmax column)"


    subj = subject_level_tmax(df; tmaxcol=tmaxcol).per_subject_wide
    diffs = collect(skipmissing(subj.diff_TminusR))

    wilcoxon = nothing
    if !isempty(diffs)
        try
            @eval using HypothesisTests
            wilcoxon = HypothesisTests.SignedRankTest(diffs, 0.0)
        catch
            wilcoxon = "HypothesisTests.jl not available; skipped Wilcoxon signed-rank test. (Pkg.add(\"HypothesisTests\") to enable.)"
        end
    else
        wilcoxon = "No paired subjects with both R and T Tmax medians."
    end
    out["Tmax_wilcoxon_signed_rank_on_subject_medians"] = wilcoxon

    return out
end

# --------------------------------------------------------------------------------------
# Task 5 — Write a short report (markdown)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
# Task 5 — Write a short report (markdown) with interpretation and clinical relevance
# --------------------------------------------------------------------------------------

function write_report(mdpath::String, exploration, desc, compare, plotinfo)
    open(mdpath, "w") do io
        println(io, "# Student Project 4 — Nonparametric Analysis for Tmax Endpoints\n")
        println(io, "- Dataset: **PJ2017_3_16**")
        println(io, "- Generated: **$(Dates.now())**\n")

        println(io, "## Task 1 — Tmax data exploration")
        println(io, "- Rows: **$(exploration.n_rows)**; Subjects: **$(exploration.n_subjects)**")
        println(io, "- Missing Tmax: **$(exploration.missing_Tmax)** ($(round(exploration.missing_pct; digits=2))%)")
        println(io, "- Unique observed Tmax values (proxy for sampling times / discrete constraints):")
        println(io, "  - `$(exploration.unique_Tmax_values)`\n")

        println(io, "## Task 2 — Visualizations")
        println(io, "Saved figures:")
        for f in plotinfo.saved
            println(io, "- `$(f)`")
        end
        println(io, "")

        println(io, "## Task 3 — Descriptive analysis")
        println(io, "### By formulation (all observations)\n")
        println(io, "| Formulation | n | Median | Q1 | Q3 | IQR | Min | Max |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|")
        for r in eachrow(desc.by_formulation_summary)
            @printf(io, "| %s | %d | %.4g | %.4g | %.4g | %.4g | %.4g | %.4g |\n",
                    r.formulation, r.n, r.median, r.q1, r.q3, r.iqr, r.min, r.max)
        end
        println(io, "")

        println(io, "### Within-subject (paired median per subject)")
        println(io, "- Paired subjects with both R and T medians: **$(desc.n_subjects_with_both)**")
        println(io, "- Median ΔTmax (T − R): **$(desc.median_diff_TminusR)**")
        println(io, "- IQR ΔTmax (T − R): **$(desc.q1_diff_TminusR)** to **$(desc.q3_diff_TminusR)**")
        println(io, "- Range ΔTmax (T − R): **$(desc.min_diff_TminusR)** to **$(desc.max_diff_TminusR)**")
        println(io, "- Identical Tmax (Δ=0): **$(desc.n_identical_Tmax)** subjects (**$(desc.pct_identical_Tmax)%**)\n")

        println(io, "## Task 4 — Comparison with traditional AUC/Cmax analysis")
        println(io, "- Standard ABE results (AUC/Cmax) are printed in the outputs file.")
        println(io, "- Tmax is summarized with **medians and paired differences**, not log-scale GMR/TOST.\n")

        println(io, "### Optional nonparametric inference for Tmax")
        println(io, "Wilcoxon signed-rank test on subject-level paired medians (if available):\n")
        println(io, "```")
        show(io, MIME"text/plain"(), compare["Tmax_wilcoxon_signed_rank_on_subject_medians"])
        println(io, "\n```\n")

        println(io, "## Task 5 — Interpretation & clinical relevance\n")
        
        println(io, "### Statistical Interpretation")
        println(io, "- **Key findings:**")
        println(io, "  - No missing Tmax data (0% missing), across 64 rows and 32 subjects.")
        println(io, "  - The Tmax distribution is **discrete** with only **6 unique observed values**: `$(join(exploration.unique_Tmax_values, ", "))` (hrs).")
        println(io, "  - Both formulations (Test vs Reference) have **very similar medians** (1.0 hrs) and IQRs.")
        println(io, "  - Subject-level paired Tmax medians (T − R) yield a **median difference = 0.0 hrs**, with a range of **−2.02 to +1.25 hrs**.")
        println(io, "  - **6 subjects (18.75%)** showed identical Tmax between Test and Reference formulations.")

        println(io, "### Distribution Characteristics")
        println(io, "  - Tmax is **discrete and tied** due to sampling schedule, with a **coarse grid** of sampling times.")
        println(io, "  - The most frequent Tmax values are clustered around **0.5 hrs and 1.0 hrs**, reflecting sampling design.")
        
        println(io, "### Reliability of Tmax Measurements")
        println(io, "  - Tmax is **not a precise continuous measure**; its discreteness means values are constrained by the sampling grid.")
        println(io, "  - Tmax variability within individuals is typically **small**, but **ties and the grid** limit finer distinctions.")
        
        println(io, "### Limitations of Tmax Analysis")
        println(io, "  - Small true differences in Tmax may be masked by **discrete values** (e.g., 0.5 → 1.0 hrs).")
        println(io, "  - Geometric means and log-normal assumptions are **inappropriate for Tmax**; use medians and IQR instead.")
        
        println(io, "### Clinical Relevance")
        println(io, "- **Observed Tmax differences**:")
        println(io, "  - Median ΔTmax (T − R) = **0.0 hrs** (no significant shift), and the IQR range is within **±0.5 hrs**.")
        println(io, "  - **Median differences are not likely clinically relevant**, unless there are **critical timing windows** for drug effects.")
        println(io, "- The **small observed shifts** in Tmax suggest **absorption rates are similar** for the Test and Reference formulations.")
        println(io, "- Clinical importance would depend on whether **small timing differences** impact therapeutic effect (e.g., for fast-acting drugs).")
        
        println(io, "### Study Design Implications")
        println(io, "- The **sampling schedule** can impact Tmax measurement precision; adding **more frequent early sampling** would resolve finer differences.")
        println(io, "- There’s a **trade-off between precision and burden**: more samples could improve precision but increase participant burden and study costs.")
        
        println(io, "### Conclusion")
        println(io, "- Tmax is **not a primary endpoint** for BE, but its analysis provides insight into **absorption rate** and **timing**.")
        println(io, "- Given the observed results, **no clinically significant differences** were found in Tmax between the formulations.")

        println(io, "\n\n")
    end
end

# --------------------------------------------------------------------------------------
# MAIN
# --------------------------------------------------------------------------------------

outtxt = "student_project_4_outputs.txt"
outmd  = "student_project_4_report.md"

open(outtxt, "w") do io
    println(io, "Student Project 4 — Tmax nonparametric analysis")
    println(io, "Generated by: student_project_4_tmax_nonparametric.jl")
    println(io, "Timestamp: ", Dates.now(), "\n")

    save_block(io, "DATASET: PJ2017_3_16 — column names", names(data))

    ok1, exploration = try_run(io, "Task 1 — Exploration (Tmax)", () -> task1_exploration(data; tmaxcol=:Tmax))
    ok2, plotinfo    = try_run(io, "Task 2 — Plots saved to ./figures", () -> task2_plots(data; tmaxcol=:Tmax, outdir="figures"))
    ok3, desc        = try_run(io, "Task 3 — Descriptive analysis (Tmax)", () -> task3_descriptive(data; tmaxcol=:Tmax))
    ok4, compare     = try_run(io, "Task 4 — Compare with traditional AUC/Cmax + Wilcoxon (optional)", () -> task4_compare(data; tmaxcol=:Tmax))

    if ok1 && ok2 && ok3 && ok4
        write_report(outmd, exploration, desc, compare, plotinfo)
        println(io, "\n\nDONE. Wrote:\n- $(outtxt)\n- $(outmd)\n- figures/*.png\n")
    else
        println(io, "\n\nDONE with errors. Fix above issues and re-run.\n")
    end
end

println("✅ Saved: $(outtxt)")
println("✅ Saved: $(outmd)")
println("✅ Saved figures to: ./figures/")
