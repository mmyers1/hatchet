# Per-Cluster Exemption From the Maximum Copy Number (`--cmax-exempt`, `--focalmax`)

## Status

- Overall: implemented and tested in both solvers. You ran the native build and the licensed test command on
  2026-12-23 and reported that the build worked and the tests passed, and then reinstalled hatchet. Still open: a
  real-data run.
- Last updated: 2026-12-23
- Branch `osteo`, nothing committed.
- Approved plan: `/home/myersm2/.claude/plans/add-support-in-compute-cn-gleaming-flask-of-92dd92c3-298b-4180-8fe7-4791b0d94e91.md`

## Goal

`hatchet compute-cn` caps the total copy number `cA + cB` of every tumor clone in every cluster at one global value
(`-eD/--diploidcmax`, default 6; `-eT/--tetraploidcmax`, default 12; native `-e`; Python `cn_max`). Focal high-level
amplifications are truncated at that cap. Raising it globally enlarges the search space of every cluster.

This change lets a listed subset of clusters exceed the cap, optionally bounded by a higher focal maximum, while every
other cluster keeps the cap.

Decisions confirmed with you:
- Without a focal maximum, an exempt cluster gets a data-derived bound (the rule the solver already uses for the
  global cap when it is 0).
- The focal maximum is a single flag, `--focalmax`, used by both the diploid and the tetraploid run. You first chose
  a pair of flags mirroring `-eD/-eT` and then changed to the single flag when reviewing the plan.

## Method

For cluster `s`, with `cmax` the cap of the current run (explicit, or inferred as before when 0) and `F[s][p]` the
scaled fractional total copy number of the cluster in sample `p` (read-depth ratio times the scaling factor gamma):

| Cluster | Bound `cap_s` on `cA + cB` of each tumor clone |
|---|---|
| not exempt | `cmax` (unchanged) |
| exempt, `--focalmax f` given | `max(cmax, f)` |
| exempt, no `--focalmax` (or 0) | `max(cmax, ceil(max_p F[s][p]))` |

`cap_s` replaces `cmax` for that cluster everywhere the model used it:
- the row `cA + cB <= cap_s` and the variable upper bounds of `cA`, `cB`, `fA`, `fB`
- the amp-del big-M coefficient (`c <= cap_s·ad + base·(1 − ad)`)
- the sample-clonal big-M coefficient and the slot-state bounds of `--cnstates`
- the first hot start
- fixed-matrix and sample-clonal validation

A clonal (`-c`) cluster keeps `max(clonal total, cap_s)` as before; its copy numbers are fixed, so exempting it has no
effect.

Bit width is now per cluster: `bits(s) = floor(log2(upper_s)) + 1`, where `upper_s` is the cluster's upper bound
(`cap_s`, or the clonal total if larger). Before, one global `M = floor(log2(cmax)) + 1` served every cluster. In the
exact ILP each extra bit of one cluster adds `2n` binaries, `2nk` continuous products and `6nk` rows (`n` clones
including normal, `k` samples). Coordinate-descent steps have no bits and only get wider bounds.

Interface:
- `hatchet compute-cn --cmax-exempt CLUSTERS [--focalmax INT]`; ini keys `cmaxexempt`, `focalmax` in `[compute_cn]`.
- Native `solve --cmax-exempt CLUSTERS [--focalmax INT]`, forwarded unchanged by the driver for both runs.
- Errors: empty list, ID not in the SEG file, `--focalmax` without `--cmax-exempt`, negative `--focalmax`, repeated
  native option.
- A run whose explicit cap is already at or above `--focalmax` only prints a warning; the exempt clusters keep that
  run's cap there.

Caveats (also in the docs):
- The data-derived bound can still truncate. A clone's copy number exceeds the fractional value when purity < 1 or the
  amplification is subclonal, so such cases need an explicit `--focalmax`.
- One `--focalmax` serves both runs and fractional copy numbers roughly double under tetraploid scaling. A value sized
  for the diploid run can truncate the same amplification in the tetraploid run and penalize that solution, which
  would bias ploidy selection. Choose the value for the tetraploid scale.

## Results

Environment: `hatchet-test`, `PYTHONPATH=src`, `HATCHET_TEST_MIP_SOLVER=cbc`,
`HATCHET_TEST_CPP_SOLVER=build-native/solve`.

- `tests/test_cmax_exempt.py` (new, 35 tests): 26 passed, 9 skipped. The 9 skipped are native solves that need the
  Gurobi licence.
  - Pyomo solves ran with CBC. One 90%-pure sample, one tumor clone, cluster 2 with true state (9, 1) and `cmax = 6`:

    | Bound of cluster 2 | Inferred total | Objective |
    |---|---|---|
    | 6 (not exempt) | 6 | 7.2 |
    | 8 | 8 | 3.6 |
    | 10 | 10 | 0 |

    The objective is `2 · 0.9 · (10 − total)`: cluster weight 2, tumor proportion 0.9. Results are the same with
    amp-del on, which exercises the amp-del big-M coefficient. The clonal cluster stays (1, 1).
  - Model structure (both Pyomo classes, n = 3, k = 2): raising one cluster's bound from 6 to 20 (3 → 5 bits) adds
    exactly `2·2·n·(1 + k) = 36` variables and `6·2·n·k = 72` rows to the exact ILP, and nothing to a
    coordinate-descent C-step. A per-cluster bound equal to the global one gives an identical model size.
  - Native rejection paths ran against the rebuilt `build-native/solve`: unknown ID, `--focalmax` without
    `--cmax-exempt`, empty list, negative `--focalmax`, repeated option.
- C++ validator drivers (compiled by pytest): the new `cmax-exempt` scenario passes for the fixed-matrix and
  sample-clonal drivers; values above the cluster's own bound and values in non-exempt clusters are still rejected.
- Regression set (`test_cmax_exempt`, `test_ampdel_exempt`, `test_cnstates_limits`, `test_fixed_matrix`,
  `test_sample_clonal`, `test_solver`, `test_config`): 253 passed, 41 skipped, 31 failed.
  - The same tests on a `git archive HEAD` copy with the previous solver binary: 225 passed, 32 skipped, 31 failed.
    The two sets of failing test IDs are identical (checked with `diff`).
  - A sample of the 31 (8 tests) all report a Gurobi licence error. I did not read the output of the other 23.
- Against the `HEAD` copy, `tests/test_cmax_exempt.py` fails at import (`resolve_cluster_cn_max` does not exist).
  The tests were written before the implementation but first ran after the Python changes, so no per-test failure was
  observed beforehand.
- Native build: `cmake --build build-native -j 4` succeeds; `solve -h` lists `--cmax-exempt` and `--focalmax`.
- Your licensed run (2026-12-23) of step 1 under "Your next steps": the build worked and the tests passed, as you
  reported; I did not see the output or the counts. That command covers the 9 native solves of
  `tests/test_cmax_exempt.py` (cluster 2 totals 6, 10 and 8 in modes 0, 1 and 2), which are the tests of the native
  per-cluster bounds and bit widths, and the native and Gurobi tests that fail in the sandbox for lack of a licence.
- No plotting or post-processing code under `src/hatchet/utils` or `src/hatchet/bin` refers to the cap (grep for
  `cmax`, `max_cn`, `diploidcmax`, `tetraploidcmax`). I did not check whether plot color palettes cover states above
  the old cap.

## Progress

- [x] Tests written (`tests/test_cmax_exempt.py`, two C++ driver scenarios, one test each in `test_fixed_matrix.py`
  and `test_sample_clonal.py`)
- [x] Python/Pyomo solver, validators, `solve()`, driver, ini files
- [x] Native solver (argparse, `solve.cpp`, model, worker, coordinate descent, validators)
- [x] Docs
- [x] Verification without a licence
- [x] Native build and licensed tests (your run, 2026-12-23)
- [x] Reinstall (your run, 2026-12-23)
- [ ] Your run: real data

## Your next steps

1. Done 2026-12-23 (build worked, tests passed). Native solve tests, on a node that reaches the licence server:

   ```
   cd /data1/shahs3/users/myersm2/repos/hatchet
   module load gurobi
   cmake --build build-native -j 4
   HATCHET_TEST_CPP_SOLVER=/data1/shahs3/users/myersm2/repos/hatchet/build-native/solve PYTHONPATH=/data1/shahs3/users/myersm2/repos/hatchet/src conda run -n hatchet-test python -m pytest tests/test_cmax_exempt.py tests/test_ampdel_exempt.py tests/test_cnstates_limits.py tests/test_fixed_matrix.py tests/test_sample_clonal.py tests/test_solver.py -q
   ```

   Expected: everything passes, including the 9
   `test_native_solver_lets_only_exempt_cluster_exceed_the_global_bound[...]` cases (totals 6, 10 and 8 for cluster 2
   in modes 0, 1 and 2). If one fails, send me its `-x -vv` output. These are the only tests of the native
   per-cluster bit widths in the exact ILP.
2. Done 2026-12-23. Reinstall in the env your pipeline uses, so that `hatchet compute-cn` and the packaged `solve`
   pick up the change:

   ```
   pip install .
   ```
3. Real data: add `--cmax-exempt <IDs> --focalmax N` to a current compute-cn command and compare with the existing
   result. Check that the objective at each clone count is not higher, that the exempt clusters' totals exceed the old
   cap only where expected, that no other cluster exceeds its run's cap, and whether the selected ploidy or clone
   count changed. The run log prints `Maximum copy number of exempt cluster <ID>: <bound>` for each exempt cluster.

## Summary

- `compute-cn --cmax-exempt 3,17 --focalmax 30` lets clusters 3 and 17 reach a total copy number of 30 while every
  other cluster keeps `--diploidcmax` / `--tetraploidcmax`. Without `--focalmax`, each exempt cluster is bounded by
  the ceiling of its own largest fractional copy number.
- It works in the Pyomo and native solvers and in every solving mode, and the validators for `--fixed-matrix` and
  sample-clonal input use each cluster's own bound.
- Models of runs without exemptions are unchanged in size, with one exception: a clonal cluster whose fixed total
  exceeds the cap now gets the bits its total needs. Before, an allele value above `2^M − 1` could not be encoded in
  the exact ILP.
- Native solves with an exemption pass in all three modes on the test instance (your licensed run). Not yet shown:
  behaviour on real data.

## Updates made (exhaustive, with reasons)

### Python

1. `src/hatchet/utils/solve/ilp_subset.py` (`ILPSubset` and `ILPSubsetSplit`):
   - New `cluster_cn_max` argument (cluster ID → bound), stored and carried through both `__copy__` methods, because
     coordinate descent builds its C-step and U-step models by copying.
   - `copy_number_upper_bound(cluster_id)` now reads `cluster_cn_max` before `cn_max`. It is the single rule for a
     cluster's bound.
   - New `bits(cluster_id)`; `M` is the maximum over clusters. Bit and product variables and their rows are built for
     the first `bits` of each cluster only. Loop order is unchanged, so models without exemptions are built in the
     same order as before.
   - `fA/fB` bounds, the amp-del big-M, the sample-clonal big-M and `first_hot_start` use the cluster's bound instead
     of `cn_max`.
   - Removed the local `cn_max` and `copy_numbers` variables of `create_model`, which became unused.
2. `src/hatchet/utils/solve/__init__.py`:
   - New `resolve_cluster_cn_max(cn_max, cmax_exempt, focal_max, fractions)` implementing the table in Method. Labels
     are matched as strings, as for `ampdel_exempt`, because the SEG `#ID` column is numeric.
   - `solve(..., cmax_exempt=None, focal_max=None)` resolves the bounds after `cn_max` is known and the read-depth
     ratios are scaled, logs them, and passes them to both validators and all 8 model constructions.
3. `src/hatchet/utils/solve/cd.py`: `CoordinateDescent` and `CoordinateDescentSplit` forward `cluster_cn_max`.
4. `src/hatchet/utils/fixed_matrix.py`, `src/hatchet/utils/sample_clonal.py`: the validators take `cluster_cn_max`
   and check each cluster against its own bound, so fixed or required states above the global cap are accepted only
   where the model allows them.
5. `src/hatchet/bin/HATCHet.py`:
   - New `--cmax-exempt` and `--focalmax` arguments with defaults from the config.
   - Parsing (de-duplicated list, `str()` first because the ini reader turns one numeric value into an int; 0 means
     unset for `--focalmax`), the errors listed in Method, and the per-run warning.
   - SEG-ID check in `main()` before any solving.
   - Forwarding in `makeBaseCMD` (native) and `execute_python` (Pyomo).
6. `src/hatchet/hatchet.ini`, `script/hatchet.ini`: `cmaxexempt =` and `focalmax =`, so the ini file and the
   `HATCHET_COMPUTE_CN_*` environment overrides work like the other options.

### Native solver

7. `src/argparse.{h,cpp}`: `--cmax-exempt` (a `StringSet`) and `--focalmax` (int, 0 = inferred), with usage, help,
   `toString`, and the errors. Pattern copied from `--ampdel-exempt`.
8. `src/solve.cpp`: new `getCmax()` builds the per-segment bound array (and rejects unknown IDs); the bound of each
   exempt cluster is logged; the array replaces the scalar in every call.
9. `src/ilp-min.{h,cpp}`:
   - `_cmax` is a `const IntArray&` (per segment), stored by reference like `_cnstates`.
   - `upperCN(s)` reads `_cmax[s]`; new `bits(s)` and `maxBits()`; `_M` is the maximum, used only to size containers.
   - Every loop over bits is bounded by `bits(s)`; variables for unused bits are not created.
   - `fixC` assertion, `fA/fB` bounds, amp-del big-M, sample-clonal big-M and the static `firstHotStart` use the
     segment's bound.
10. `src/worker.{h,cpp}`, `src/coordinate_descent.{h,cpp}`: carry the array to the per-seed models.
11. `src/fixed_matrix.{h,cpp}`, `src/sample_clonal.{h,cpp}`: the validators take the array; the sample-clonal error
    message reports the cluster's own bound.

### Docs and tests

12. `docs/source/doc_compute_cn.md`: two table rows; a section with the bound rule, the three caveats, the INI keys,
    and the model-size impact; the fixed-matrix and sample-clonal bound notes mention `--cmax-exempt`.
13. `tests/test_cmax_exempt.py` (new): model structure, hot start, `resolve_cluster_cn_max`, both validators,
    `solve()`, CLI and config, the warning, SEG check, `makeBaseCMD`, CBC solves, native rejections, native solves,
    docs and ini.
14. `tests/fixed_matrix_cpp_test.cpp`, `tests/sample_clonal_cpp_test.cpp`: adapted to the array signature; new
    `cmax-exempt` scenario.
15. `tests/test_fixed_matrix.py`, `tests/test_sample_clonal.py`: one native-validator test each for that scenario.
16. This log.

## Rulings / decisions made during implementation

- Cluster-list flag name `--cmax-exempt`, after `--ampdel-exempt` and `--cnstates-exempt` and the existing `cmax`
  option names. Stated in the plan question; not separately confirmed.
- `--focalmax` at or below a run's cap is a warning, not an error. With defaults 6 and 12 and one flag, a value
  between them is meaningful for the diploid run only. In that run pair the exempt clusters keep the cap in the
  tetraploid run; they do not fall back to the data-derived bound.
- `--focalmax 0` means unset (data-derived), matching `-eD 0` / `-eT 0`.
- Python keeps the scalar `cn_max` plus an override map; C++ replaces the scalar with a per-segment array. This is the
  same split as for `--cnstates` (2026-10-25 log): the Pyomo classes are keyed by cluster ID and callers pass `cn_max`.
- Work is in the current checkout on `osteo`, as for the earlier features. Nothing is committed.

## Tasks prevented by sandbox-limited file access

- Gurobi solves (Pyomo `gurobi` and the native solver) cannot run: `module load gurobi` has no effect in the sandbox
  and the licence server is unreachable. Workarounds: Pyomo solves ran with CBC; native argument and validator paths,
  which run before Gurobi starts, were tested directly; the 9 native solve tests are left to you.
- `pyflakes` / `flake8` are not installed in `hatchet-test`. Workaround: a 120-column check with `awk` and a grep for
  leftover uses of the removed local variables.
- Entries such as `.bashrc`, `.gitconfig`, `.idea`, `.mcp.json` show as untracked in `git status`. They are sandbox
  placeholders, not files of this change; do not add them.

## Draft commit message

```
Add per-cluster exemption from the maximum copy number (ai)

compute-cn --cmax-exempt CLUSTERS lets the listed clusters exceed
-eD/--diploidcmax and -eT/--tetraploidcmax, e.g. for focal high-level
amplifications. An exempt cluster is bounded by max(cmax, --focalmax)
when --focalmax is given, and otherwise by max(cmax, ceil of its largest
scaled fractional copy number). Every other cluster keeps the cap.

- Both solvers: the cluster's own bound replaces cmax in the A+B limit,
  variable bounds, amp-del and sample-clonal big-M coefficients, hot
  starts, and fixed-matrix / sample-clonal validation.
- Copy-number bit width is now per cluster, so clusters that are not
  exempt keep their variables and constraints. A clonal cluster whose
  total exceeds the cap gets the bits its total needs.
- ini keys cmaxexempt and focalmax; docs and tests added.

Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>
```
