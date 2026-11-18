# 2026-11-18 — 1D/2D plots: chrX support and reference-matched centromere shading

## Summary

- `hatchet plot-bins-1d2d` and `hatchet plot-cn-1d2d` crashed on any non-numeric chromosome, e.g. chrX in the
  RemixT-derived `remixt-test/bulk.bbc` (`ValueError: invalid literal for int() with base 10: 'X'`). Both drew a
  hardcoded chr1–chr22 genome axis. The axis is now built from the chromosomes present (1–22, X, Y, M/MT, others).
- `--centromeres` used to shade the *last* gap between bins on each chromosome. It now fuzzy-matches the bundled
  hg19/hg38 centromeres: it shades the largest data gap that overlaps the reference centromere widened by a tolerance
  (default 1 Mb). On the RemixT data, all 23 chromosomes match a gap overlapping the hg19 centromere.
- Shared logic lives in a new plotting-free module `src/hatchet/utils/genome_layout.py`.
- Two small pre-existing defects in `plot-bins-1d2d` were fixed along the way (optional `-s` crashed when omitted; a
  stray full-figure axes overlapped the 1D panels in matplotlib ≥ 3.6).

## Requests

1. > plot-bins-1d2d fails on the X chromosome, add support for it
2. > apply the same fix to plot_cn_1d2d, and fix the centromeres argument so that it shades the largest gap on each
   > chromosome
3. (sent while step 2 was in progress) > use a fuzzy matching between the reference centromeres and the largest
   > overlapping gap in the data

## Method

1. Root cause (systematic-debugging): `plot_1d` / `generate_1D2D_plots` built `chr_ends` from `chr1..chr22` only;
   offsets were looked up with `int(name[3:]) - 1`; tick labels were hardcoded; the `plot-bins-1d2d --centromeres`
   sort used `int(x[3:])`. Reproduced with a 3-bin table before changing code; failing tests written first for both
   commands (`ValueError: ... 'X'`).
2. Layout: `chromosome_sort_key` + `chromosome_layout(bbc)` → `(chromosomes, offsets, chr_ends)`; each chromosome's
   width is its largest END (same as before). Both plot modules use it for x positions, boundaries and tick labels.
3. Centromeres, step 2 (superseded): largest gap between consecutive bins. Checked against
   `src/hatchet/data/hg19.centromeres.txt` on the RemixT data: 19/23 overlapped the reference. Misses:
   - chr7: a 6.4 Mb run (19.93–26.33 Mb) of RemixT-masked segments (`*_likelihood_mask == 0`, verified in the raw
     `cn` table), dropped by cluster-bins by default, was larger than the 3 Mb centromere gap.
   - chr13/14/15 (acrocentric): the centromere lies before the first bin, so it is not a between-bin gap.
4. Centromeres, step 3 (final): `load_centromeres(ref_version)` reads the bundled UCSC `acen` bands (same files as
   combine-counts) and merges each chromosome's bands. `find_centromeres(bbc, reference, tolerance)`:
   - candidate gaps: between consecutive bins (from the furthest END so far to the next START, so overlapping bins
     never form a gap) and from position 0 to the first bin (needed for acrocentric chromosomes);
   - bins deduplicated across samples; chromosome names matched ignoring a `chr` prefix;
   - keep gaps overlapping `[ref_start - tolerance, ref_end + tolerance]`; shade the largest (ties → leftmost);
   - no matching gap, or chromosome not in the reference → not shaded, and the plot command logs a WARN line
     listing those chromosomes. (Falling back to the reference interval was rejected: for partial-chromosome data the
     rectangle could land inside a neighboring chromosome's x range.)
   - New CLI options on both commands: `-V/--refversion {hg19,hg38}` and `--centromere_tolerance` (bp, ≥ 0), with
     defaults in `hatchet.ini`. `hatchet run` passes `-V` from `[genotype_snps] reference_version` when set.

## Results

- Tests (`hatchet-test`, `PYTHONPATH=src`): **34 passed** —
  `tests/test_genome_layout.py` (8), `tests/test_plot_bins_1d2d.py` (4), `tests/test_plot_cn_1d2d.py` (4),
  `tests/test_remixt_input.py` (16), `tests/test_steps_vw.py::test_cluster_bins` and `::test_cluster_bins_singleton`.
- Real data (`remixt-test/bulk.bbc`, `-V hg19`): 23/23 chromosomes matched, all overlapping the reference directly.
  chr7 → 58.05–61.05 Mb (reference 58.0–61.7); chr13/14/15/22 → region before the first bin (0–19.0, 0–19.0,
  0–20.0, 0–16.05 Mb); chr1/9/16 → their large heterochromatin-adjacent gaps (21.0, 18.2, 11.2 Mb).
  Plot rendered in about 7 s; shading visually at the expected positions; chrX labeled after chr22.
- `plot-cn-1d2d` on `tests/data/fw/best.bbc.ucn` (chr22 only): points identical to the pre-change render; the
  21 empty `chr1`–`chr21` tick labels previously stacked at x = 0 are gone.
- For numeric-only inputs containing all of chr1–22, point positions, boundaries and tick positions are unchanged.
- All rendered plots were written to the session scratchpad only, not to `remixt-test/`.

## Progress

- [x] plot-bins-1d2d chrX support (+ optional `-s`, stray axes)
- [x] plot-cn-1d2d chrX support
- [x] `--centromeres`: reference-matched largest overlapping gap, with tolerance; both commands; `hatchet run`
- [x] Docs (`doc_plot_bins_1d2d.md`, `doc_plot_cn_1d2d.md`) and config
- [x] Verified on real RemixT output
- [ ] Your run of the commands below

## Updates (exhaustive)

1. `src/hatchet/utils/genome_layout.py` (new): `chromosome_sort_key`, `chromosome_layout`, `load_centromeres`,
   `find_centromeres`. Reason: one implementation shared by both plot commands, with no matplotlib import so neither
   plot module imports the other (each sets a different global seaborn style at import).
2. `src/hatchet/utils/plot_bins_1d2d.py`:
   a. `plot_track(bb, layout, ...)` replaces `plot_track(bb, chr_ends, ...)`; vectorized offset lookup; tick
      labels/locations from the layout; centromere rectangles use each chromosome's own offset. Reason: root-cause fix
      for chrX; also fixes the old centromere loop, which indexed offsets by the sample's chromosome enumeration and
      was misaligned when a chromosome was absent.
   b. `plot_1d(..., ref_version, centromere_tolerance)`: centromeres from `find_centromeres` only when
      `--centromeres` is set; WARN log lists unmatched chromosomes. Reason: requests 2 and 3; avoids reading the
      reference file when shading is off.
   c. `main`: `seg = ... if segf is not None else None`. Reason: `-s` is optional but omitting it raised
      `UnboundLocalError`.
   d. `plot_1d`: removed `plt.title(s)` before `plt.subplot(211)`. Reason: created a third full-figure axes under both
      panels in matplotlib 3.9.4 (confirmed: 3 axes vs 2); panels already get the title via `plot_track`.
3. `src/hatchet/utils/plot_cn_1d2d.py`:
   a. `generate_1D2D_plots(..., ref_version, centromere_tolerance)` uses `chromosome_layout` and (when
      `--centromeres`) `find_centromeres` + WARN log. Reason: requests 2 and 3.
   b. `plot_genome(big_bbc, mapping, layout, chr2centro, chromosomes=None, ...)`: `layout` replaces `chr_ends`;
      default `chromosomes` is the layout order (was a lexicographic sort with a warning comment); offsets via dict
      lookup; tick labels from the layout. Reason: root-cause fix for chrX.
4. `src/hatchet/utils/ArgParsing.py` (`parse_plot_bins_1d2d_args`, `parse_plot_cn_1d2d_args`): `-V/--refversion`
   (choices hg19/hg38), `--centromere_tolerance` (int, validated ≥ 0), updated `--centromeres` help, 2 new keys in
   the returned dicts. Reason: request 3 needs a reference version and a fuzziness parameter.
5. `src/hatchet/hatchet.ini` `[plot_bins_1d2d]`, `[plot_cn_1d2d]`: `refversion = hg19`,
   `centromere_tolerance = 1000000`. Reason: CLI defaults; hg19 matches the RemixT example data (GRCh37 naming).
   With the 1 Mb tolerance, hg19 vs hg38 centromere differences rarely change which gap is chosen.
6. `src/hatchet/utils/run.py`: `_plot_refversion_args()` adds `-V <reference_version>` to the three
   plot-bins-1d2d / plot-cn-1d2d calls when `[genotype_snps] reference_version` is hg19/hg38 (returns `[]` if the key
   is absent). Reason: `hatchet run` always passes `--centromeres`, so it should match the run's reference.
7. `docs/source/doc_plot_bins_1d2d.md`, `docs/source/doc_plot_cn_1d2d.md`: documented the new `--centromeres`
   behavior, `-V/--refversion`, `--centromere_tolerance`.
8. Tests (new): `tests/test_genome_layout.py` (layout order/offsets; largest overlapping gap beats a larger distant
   gap; tolerance; acrocentric leading region; name matching and omissions; furthest-END gaps; hg19/hg38 loading),
   `tests/test_plot_bins_1d2d.py` and `tests/test_plot_cn_1d2d.py` (end-to-end with chrX, Mb-scale bins at the real
   chr1/chrX centromeres, `-V hg38`, `--bysample`, unmatched-chromosome warning, negative tolerance rejected).
   Minimal size: 6 bins × 2 samples.
9. This log.

## Observed, not changed

- `--centers` in `plot-bins-1d2d` without `-s` still fails inside `plot_2d`; the parser does not enforce the
  documented requirement.
- The region after the last bin is not a candidate gap (chromosome lengths are not known from the table).
- On RemixT input, masked/undefined segments dropped by cluster-bins create gaps (e.g. chr7 19.93–26.33 Mb). They no
  longer affect centromere shading but remain visible as empty stretches in the plots.

## Sandbox / access-limited tasks

- None. All files read were inside the repository; plots were written to the session scratchpad.
- No expensive commands or slurm jobs were run.

## Commands for you

Re-run the plots on the RemixT output (overwrites `remixt-test/plots/1d2d`):

```bash
conda run -n hatchet-test env PYTHONPATH=src python -m hatchet plot-bins-1d2d \
  -b /data1/shahs3/users/myersm2/repos/hatchet/remixt-test/bulk.bbc \
  -s /data1/shahs3/users/myersm2/repos/hatchet/remixt-test/bulk.seg \
  -O /data1/shahs3/users/myersm2/repos/hatchet/remixt-test/plots/1d2d \
  --centromeres -V hg19
```

After compute-cn on the RemixT clusters (`$OUT/results/best.bbc.ucn`):

```bash
conda run -n hatchet-test env PYTHONPATH=src python -m hatchet plot-cn-1d2d \
  $OUT/results/best.bbc.ucn -O $OUT/results/1d2d --bysample --centromeres -V hg19
```

Verify: chrX is the last labeled chromosome; no "not shaded" warning in the log (or only for chromosomes you expect);
grey shading at each chromosome's centromere, including the start of chr13/14/15/22.

## Draft commit message

```
Support chrX in 1D plots; match centromere shading to reference (ai)

plot-bins-1d2d and plot-cn-1d2d laid out the genome as a hardcoded
chr1-chr22 axis and parsed chromosome names with int(name[3:]), so any
table containing chrX failed with "invalid literal for int()". Build
the genome-wide layout from the chromosomes present instead (1-22, X,
Y, M/MT, then others) in a new hatchet.utils.genome_layout module.

--centromeres now shades, on each chromosome, the largest gap between
bins (or before the first bin) that overlaps the bundled hg19/hg38
centromere widened by a tolerance, instead of the last gap. Adds
-V/--refversion and --centromere_tolerance to both commands; hatchet
run passes the configured reference version. Unmatched chromosomes are
reported in a warning.

Also in plot-bins-1d2d:
- make -s/--seg actually optional (seg was unbound when omitted)
- drop a plt.title() call that created a stray full-figure axes under
  the 1D panels with matplotlib >= 3.6

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
```
