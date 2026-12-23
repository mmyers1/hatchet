# 2026-12-23 — plot_cn_1d2d: NaN RD-to-copy-number scale (γ) when no bin is balanced across all clones

## Summary

`hatchet run` for `osteo/results/remixt-h2/IID_H134732` (`plot_all_solutions=True`) aborted with `ValueError: Axis limits cannot be NaN or Inf` at `plot_genome` → `set_ylim([minFCN - 0.1, maxFCN + 0.1])` while plotting `results.tetraploid.n6.bbc.ucn.tsv`.

The cause is in `compute_gamma`. It required every tumor clone, **including clones with u = 0 in the sample**, to share one balanced state, and it tried only two candidate states. For n ≥ 6 no bin met this, so γ = mean(∅) = NaN. The fix restricts the balance condition to clones present in the sample, tries all four balanced states, and falls back to all bins with RD > 0 (with a warning) if needed. All γ values are now finite for n2–n9 of IID_H134732. Because γ only scales the plots, HATCHet solutions and result tables are unaffected.

## Requests

1. "plotting bug: ValueError: Axis limits cannot be NaN or Inf in /data1/shahs3/users/myersm2/repos/osteo/results/remixt-h2/IID_H134732"
2. Decision (asked during planning): change the balance condition to present clones always, not just as a fallback. Accepted: existing n2–n5 plots may shift.

## Method

**Quantity.** For one sample with normal admixture u_0 and tumor clones i = 1..K with proportions u_i and allele-specific states (A_ib, B_ib) in bin b, the model's fractional copy number is

  fcn_b = 2·u_0 + Σ_{i=1..K} u_i·(A_ib + B_ib).

Up to a sample-specific constant γ, this is the expected read-depth ratio: fcn_b ≈ γ·RD_b. The 1D and 2D plots draw RD_b·γ against the expected-value bars, so γ only sets the scale of the FCN axis.

**Previous estimator.** γ = mean_{b∈S}(fcn_b / RD_b), with S = {b : RD_b > 0 and A_ib|B_ib = s for all i = 1..K}. Here s is the most common state among {1|1, 2|2, 3|3, 4|4} in the clone with the largest u (or the second most common if the first gives an empty S). If both are empty, γ = mean(∅) = NaN.

**New estimator** (`compute_gamma`, [plot_cn_1d2d.py](../../src/hatchet/utils/plot_cn_1d2d.py)):
- P = {i : round(u_i, 6) > 0}: clones present in the sample. The 6-decimal rounding matches the `props` rounding used for the expected-value bars.
- S(s) = {b : RD_b > 0 and A_ib|B_ib = s for all i ∈ P}. Candidates s are taken in decreasing prevalence in the largest clone, all four states, and the first non-empty S(s) is used. If P = ∅, S(s) contains every bin with RD > 0, and fcn_b = 2.
- If every S(s) is empty, S = {b : RD_b > 0}, which is valid because fcn_b = γ·RD_b holds for every bin under the model. A `WARN` names the sample and the bin count.
- γ = mean_{b∈S}(fcn_b / RD_b), the same estimator as before.

Clones with u_i = 0 add nothing to fcn_b. So every bin in the old S also appears in the new S(s) with the same fcn_b: the estimand is unchanged and the bin set is a superset. The masks are now vectorized pandas boolean masks instead of a per-row list comprehension. The return signature `(n_clones, gamma)` is unchanged, and the callers `plot_genome` and `plot_clusters` are untouched.

## Results

**Diagnosis on IID_H134732.**
- RD has no non-finite values and none ≤ 0.
- Bins balanced across *all* clones: 0 in every sample for n6–n9.
- Bins balanced across *present* clones: 82–924 per sample (e.g. n6 T6 has 737 bins at 2|2).

**Old vs. new γ** (full table: `/tmp/claude-164077095/s/352719363068/scratchpad/gamma_compare.txt`; no sample needed the all-bins fallback):

| sol | T6 old → new | T7 old → new | T8 old → new | T10 old → new |
|---|---|---|---|---|
| n2 | 2.219 → 2.219 | 2.185 → 2.185 | 2.785 → 2.785 | 2.185 → 2.185 |
| n3 | 2.179 → 2.154 | 2.217 → 2.181 | 2.772 → 2.772 | 2.255 → 2.238 |
| n4 | 2.327 → 2.155 | 2.299 → 2.184 | 2.685 → 2.685 | 2.276 → 2.175 |
| n5 | 2.327 → 2.166 | 2.299 → 2.201 | 2.685 → 2.685 | 2.276 → 2.175 |
| n6 | NaN → 2.163 | NaN → 2.130 | NaN → 2.685 | NaN → 2.131 |
| n7 | NaN → 2.151 | NaN → 2.130 | NaN → 2.685 | NaN → 2.131 |
| n8 | NaN → 2.151 | NaN → 2.130 | NaN → 2.685 | NaN → 2.131 |
| n9 | NaN → 2.163 | NaN → 2.130 | NaN → 2.685 | NaN → 2.131 |

n2 T4 and T5 (no tumor clone present in that solution) change from 1.980 to 2.007 and from 2.009 to 2.008.

**Interpretation.** n4/n5 change by −4% to −7% for T6/T7/T10. The old estimate used only 82 bins balanced across all clones (about 1.4% of bins), and those bins have systematically lower RD than the other bins with the same fcn. The new γ (e.g. n4 T6 = 2.155) is close to the median of fcn/RD over all bins (2.137), while the old γ was 2.327. So the new estimate represents the genome-wide scale better. This is a change to plots only.

**Smoke plot.** `hatchet plot-cn-1d2d` on n6 (`--bysample --centromeres`) wrote all 8 PNGs to `/tmp/claude-164077095/s/352719363068/scratchpad/n6_plots`. On visual check (T6 1D and 2D), the FCN scatter is centered on the expected-value bars, e.g. about 2.0 on chr4 and chr13.

**Tests.** `pytest tests/test_plot_cn_1d2d.py tests/test_plot_bins_1d2d.py`: 11 passed. The 3 new tests failed before the fix: γ = NaN twice, and the same `ValueError` in the end-to-end test.

## Progress

- [x] Reproduce and root-cause on the real data
- [x] Failing tests (red), then fix (green)
- [x] Real-data check of γ (n2–n9) and smoke plot (n6)
- [x] Searched other osteo runs for the same error: IID_H196046 is also affected, and the fix gives finite γ for it
- [ ] User: regenerate IID_H134732 `summary/1d2d/tetraploid_n{6..9}` and IID_H196046 `summary/1d2d` (+ `diploid_n{3..7}`) (commands below)

## Updates (exhaustive)

1. `src/hatchet/utils/plot_cn_1d2d.py`, `compute_gamma` (fixes the crash):
   - The balance condition now covers only present clones (u > 0). Reason: absent clones don't affect fcn, and requiring them to be balanced is what emptied the bin set.
   - All four balanced states are tried, ordered by prevalence. Before, only two were tried.
   - An all-bins fallback with a `WARN` guarantees a finite γ whenever any bin has RD > 0, so the axis limits can never be NaN for this reason again.
   - Vectorized masks replace the O(bins × clones) Python loop.
   - Added a docstring defining the estimator.
2. `tests/test_plot_cn_1d2d.py` (regression coverage). Builds a 2-clone table with RD = fcn / γ_true (γ_true = 2) and adds three tests:
   - `test_compute_gamma_ignores_absent_clones`: the absent clone is never balanced; expects γ = γ_true and no warning.
   - `test_compute_gamma_falls_back_to_all_bins`: no bin is balanced among the present clones; expects γ = γ_true and the warning.
   - `test_plot_cn_1d2d_absent_clone_end_to_end`: `main(... --bysample --centromeres)` writes 1D and 2D PNGs for both samples.

## Observed, not changed

- In the n6 2D plots, the state labels overlap heavily when there are many clones. This predates the fix and is cosmetic.
- In run.py, one solution's plotting failure aborts the loop over all remaining solutions. With finite γ this path no longer fails, so the loop was left as is.

## Sandbox / access-limited tasks

None. All reads were inside the session's allowed directories. Writes went only to this repo and the scratchpad.

## Commands for you

Regenerate the blank (n6) and missing (n7–n9) per-solution plots. Each is a single process taking about a minute; use an interactive node if you prefer:

```
source /home/myersm2/miniforge3/bin/activate hatchet
cd /data1/shahs3/users/myersm2/repos/osteo/results/remixt-h2/IID_H134732
hatchet plot-cn-1d2d results/results.tetraploid.n6.bbc.ucn.tsv --outdir summary/1d2d/tetraploid_n6 --bysample --centromeres
mkdir -p summary/1d2d/tetraploid_n7 summary/1d2d/tetraploid_n8 summary/1d2d/tetraploid_n9
hatchet plot-cn-1d2d results/results.tetraploid.n7.bbc.ucn.tsv --outdir summary/1d2d/tetraploid_n7 --bysample --centromeres
hatchet plot-cn-1d2d results/results.tetraploid.n8.bbc.ucn.tsv --outdir summary/1d2d/tetraploid_n8 --bysample --centromeres
hatchet plot-cn-1d2d results/results.tetraploid.n9.bbc.ucn.tsv --outdir summary/1d2d/tetraploid_n9 --bysample --centromeres
```

Optionally regenerate n2–n5 and the top-level `summary/1d2d` (best) so all plots use the new γ.

**Other affected sample.** `grep -l "Axis limits cannot be NaN"` over `remixt-h2/*/hatchet.log` and `hatchet2/*/hatchet.log` found one more: **IID_H196046** (remixt-h2).
- It failed on `best.bbc.ucn` itself, so `summary/1d2d` has only blank 2D plots and no per-solution plots exist.
- Old γ was NaN for 9 of 12 sample×solution pairs.
- New γ is finite for all of them, with no fallback: T01 ≈ 2.05, T02 ≈ 2.97–3.03.
- Its config has `plot_all_solutions=True` and no `reference_version`, so the default hg19 applies. Regenerate with:

```
cd /data1/shahs3/users/myersm2/repos/osteo/results/remixt-h2/IID_H196046
hatchet plot-cn-1d2d results/best.bbc.ucn --outdir summary/1d2d --bysample --centromeres
mkdir -p summary/1d2d/diploid_n3 summary/1d2d/diploid_n4 summary/1d2d/diploid_n5 summary/1d2d/diploid_n6 summary/1d2d/diploid_n7
hatchet plot-cn-1d2d results/results.diploid.n3.bbc.ucn.tsv --outdir summary/1d2d/diploid_n3 --bysample --centromeres
hatchet plot-cn-1d2d results/results.diploid.n4.bbc.ucn.tsv --outdir summary/1d2d/diploid_n4 --bysample --centromeres
hatchet plot-cn-1d2d results/results.diploid.n5.bbc.ucn.tsv --outdir summary/1d2d/diploid_n5 --bysample --centromeres
hatchet plot-cn-1d2d results/results.diploid.n6.bbc.ucn.tsv --outdir summary/1d2d/diploid_n6 --bysample --centromeres
hatchet plot-cn-1d2d results/results.diploid.n7.bbc.ucn.tsv --outdir summary/1d2d/diploid_n7 --bysample --centromeres
```

**Verification:** each `tetraploid_nK` directory holds `1D_<sample>.png` and `2D_<sample>.png` for all 4 samples, and the FCN scatter in each sits on the black expected-value bars.

## Draft commit message

```
Fix NaN gamma in plot_cn_1d2d when no bin is balanced across all clones (ai)

compute_gamma scales RD to fractional copy number using bins where every
tumor clone shares one balanced state. Clones absent from the sample
(u = 0) were included in that check, and only two states were tried, so
solutions with many clones had no qualifying bins: gamma = mean([]) =
NaN and plot_genome raised "Axis limits cannot be NaN or Inf".

Require balance only among clones present in the sample (they alone
determine fcn), try all four balanced states by prevalence, and fall back
to all bins with RD > 0 with a warning. Add regression tests.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
