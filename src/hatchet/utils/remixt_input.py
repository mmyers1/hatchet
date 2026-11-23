"""
Read RemixT segment tables into a HATCHet BB-format table for ``hatchet cluster-bins``.

The input is a directory of RemixT ``.h5`` files, one per tumor sample. The sample name is the file stem. From each file
only the table under the ``cn`` key is used. All samples must share the same segmentation (as in a multi-sample RemixT
run).

Each kept segment becomes one HATCHet bin, with these columns:

- ``ALPHA = allele_b_readcount`` and ``BETA = allele_a_readcount``. HATCHet defines ``BAF = ALPHA / (ALPHA + BETA)``,
  so ``BAF = allele_b_readcount / (allele_a_readcount + allele_b_readcount)``.
- If a segment's mean BAF across samples is > 0.5, ALPHA and BETA are swapped and ``BAF = 1 - BAF`` in every sample.
  This is the convention ``combine-counts`` uses, and it keeps the allelic relationships between samples.
- ``RD = total_depth / D``, where ``D = sum(total_depth * length) / sum(length)`` over the sample's kept autosomal
  segments, so the length-weighted mean RD over kept autosomes is 1 (see ``remixt_tables_to_bb`` for why this matches
  HATCHet2's RD).
- ``#SNPS = num_hap_blocks``. RemixT does not report SNP counts, so the haplotype block count stands in for it.
- ``COV = (allele_a_readcount + allele_b_readcount) / num_hap_blocks``. This is informational only.

A segment is dropped from every sample if, in any sample:

- it has no allelic reads, or a non-finite or non-positive ``total_depth`` (BAF or RD would be undefined; RemixT
  writes ``inf`` or ``NaN`` where the effective length is 0), or
- RemixT excluded it from its likelihood (``total_likelihood_mask == 0`` or ``allele_likelihood_mask == 0``), unless
  ``keep_masked`` is set.
"""
import os
from glob import glob

import numpy as np
import pandas as pd

import hatchet.utils.Supporting as sp

CN_KEY = 'cn'
COORD_COLUMNS = ['chromosome', 'start', 'end']
COUNT_COLUMNS = ['length', 'total_depth', 'allele_a_readcount', 'allele_b_readcount', 'num_hap_blocks']
MASK_COLUMNS = ['total_likelihood_mask', 'allele_likelihood_mask']
BB_COLUMNS = ['#CHR', 'START', 'END', 'SAMPLE', 'RD', '#SNPS', 'COV', 'ALPHA', 'BETA', 'BAF']


def list_remixt_files(dirpath):
    """Return {sample: path} for the ``*.h5`` files in ``dirpath``, sorted by sample name."""
    if not os.path.isdir(dirpath):
        raise ValueError(f'RemixT input directory does not exist: {dirpath}')
    paths = sorted(glob(os.path.join(dirpath, '*.h5')))
    if len(paths) == 0:
        raise ValueError(f'No RemixT .h5 files found in {dirpath}')
    return {os.path.splitext(os.path.basename(p))[0]: p for p in paths}


def _require_pytables():
    try:
        import tables  # noqa: F401
    except ImportError as e:
        raise ImportError(
            'Reading RemixT .h5 files requires PyTables. Install it with '
            '`conda install -c conda-forge pytables` or `pip install "hatchet[remixt]"`.'
        ) from e


def read_remixt_cn(path):
    """Read the ``cn`` table from one RemixT .h5 file."""
    _require_pytables()
    with pd.HDFStore(path, mode='r') as store:
        if f'/{CN_KEY}' not in store.keys():
            raise ValueError(f'RemixT file {path} has no "{CN_KEY}" table')
        return store[CN_KEY]


def read_remixt_dir(dirpath, subset=None, keep_masked=False):
    """
    Read a directory of RemixT .h5 files into a BB-format DataFrame (see the module docstring).

    Args:
        dirpath: directory with one RemixT .h5 file per sample.
        subset: optional list of sample names (file stems) to use. Other samples are not read, so they cannot
            affect filtering or normalization.
        keep_masked: if True, keep segments that RemixT excluded from its likelihood.
    """
    files = list_remixt_files(dirpath)
    if subset is not None:
        missing = [s for s in subset if s not in files]
        if missing:
            raise ValueError(f'Samples {missing} in the subset have no .h5 file in {dirpath}. Found: {list(files)}')
        files = {s: p for s, p in files.items() if s in subset}

    cn_tables = {}
    for sample, path in files.items():
        sp.log(msg=f'# Reading RemixT table "{CN_KEY}" for sample {sample} from {path}\n', level='INFO')
        cn_tables[sample] = read_remixt_cn(path)
    return remixt_tables_to_bb(cn_tables, keep_masked=keep_masked)


def _is_autosome(name):
    """True for numbered chromosomes ('1', 'chr22', ...); False for X, Y, M and other contigs."""
    name = str(name)
    if name.startswith('chr'):
        name = name[3:]
    return name.isdigit()


def _canonical_cn(sample, cn, keep_masked):
    """Check the columns of one sample's cn table and sort it by chromosome and start."""
    required = COORD_COLUMNS + COUNT_COLUMNS + ([] if keep_masked else MASK_COLUMNS)
    missing = [c for c in required if c not in cn.columns]
    if missing:
        hint = ' (use --remixt_keep_masked if this RemixT version has no likelihood masks)' if not keep_masked else ''
        raise ValueError(f'RemixT cn table for sample {sample} is missing columns {missing}{hint}')

    cn = cn.copy()
    cn['chromosome'] = cn['chromosome'].astype(str)
    cn = cn.sort_values(['chromosome', 'start', 'end']).reset_index(drop=True)
    if cn.duplicated(COORD_COLUMNS).any():
        raise ValueError(f'RemixT cn table for sample {sample} has duplicated segments')
    return cn


def remixt_tables_to_bb(cn_tables, keep_masked=False):
    """
    Convert RemixT cn tables into a BB-format DataFrame.

    RD is derived from RemixT's ``total_depth``:

        RD = total_depth / D,   D = sum(total_depth * length) / sum(length) over kept autosomal segments

    Why this equals HATCHet2's RD (RemixT v0.6.2):

    - ``total_depth = readcount / length`` (remixt/analysis/experiment.py), where ``readcount`` counts fragments in the
      segment and ``length`` is an effective length that already corrects GC and mappability bias, rescaled so that
      ``sum(length) == sum(end - start)`` (remixt/analysis/binbias.py, calculate_biased_length).
    - RemixT models ``E[readcount] = length * sum_m h_m * C_m`` (remixt/bpmodel.pyx), with ``h_m`` the depth per copy
      of clone m and the normal clone at C = 2. Dividing by the length-weighted mean depth therefore gives
      ``E[RD] = (2 h_0 + sum_{m>0} h_m C_m) / (2 h_0 + sum_{m>0} h_m ploidy_m)``: fractional copy number over mean
      copy number, which is HATCHet's RDR.
    - HATCHet2 computes ``RD = (T / N) * (N_total / T_total)`` (a length-weighted ratio, with the matched normal
      playing the role of RemixT's effective length), GC-corrects it, and rescales it to mean 1 over autosomal bins
      (utils/combine_counts.py, utils/rd_gccorrect.py). X/Y are likewise excluded from D here. If no autosomal
      segment is kept, D is computed over all kept segments.

    compute-cn rescales RD per sample, so the choice of D only sets the scale of RD, not the inferred copy numbers.

    Args:
        cn_tables: {sample: RemixT cn DataFrame}. All tables must contain the same segments.
        keep_masked: if True, keep segments that RemixT excluded from its likelihood.

    Returns:
        DataFrame with columns BB_COLUMNS, sorted by #CHR, START and SAMPLE.
    """
    if len(cn_tables) == 0:
        raise ValueError('No RemixT samples to read')

    samples = list(cn_tables)
    tables = [_canonical_cn(s, cn_tables[s], keep_masked) for s in samples]

    # All samples must share one segmentation, so that row i is the same segment in every sample
    ref_coords = tables[0][COORD_COLUMNS]
    ref_set = set(ref_coords.itertuples(index=False, name=None))
    for sample, cn in zip(samples[1:], tables[1:]):
        coords = cn[COORD_COLUMNS]
        if not coords.equals(ref_coords):
            n_diff = len(ref_set.symmetric_difference(coords.itertuples(index=False, name=None)))
            raise ValueError(
                f'RemixT segmentation differs between samples {samples[0]} and {sample} ({n_diff} segments are in '
                'only one of them). All samples must come from one multi-sample RemixT run.'
            )

    # Shape (n_samples, n_segments)
    def stack(column):
        return np.vstack([cn[column].to_numpy(dtype=float) for cn in tables])

    allele_a = stack('allele_a_readcount')
    allele_b = stack('allele_b_readcount')
    depth = stack('total_depth')
    length = stack('length')
    n_blocks = stack('num_hap_blocks')
    allelic = allele_a + allele_b

    # Comparisons written as "not (x > 0)" so NaN counts as undefined. RemixT writes inf/NaN total_depth where the
    # effective length is 0, so a finite positive total_depth also implies length > 0.
    undefined = np.any(~(allelic > 0) | ~np.isfinite(depth) | ~(depth > 0), axis=0)
    if keep_masked:
        masked = np.zeros_like(undefined)
    else:
        masked = np.any(stack('total_likelihood_mask') == 0, axis=0) | np.any(
            stack('allele_likelihood_mask') == 0, axis=0
        )
    keep = ~undefined & ~masked

    n_segments = len(keep)
    sp.log(
        msg=(
            f'# RemixT input: {len(samples)} samples, {n_segments} segments. Dropped {int(undefined.sum())} with '
            f'undefined BAF or RD and {int((masked & ~undefined).sum())} more that RemixT masked'
            f'{" (masked segments kept)" if keep_masked else ""}. Keeping {int(keep.sum())}.\n'
        ),
        level='INFO',
    )
    if not keep.any():
        raise ValueError('No RemixT segments remain after filtering')

    allele_a, allele_b, depth, length, n_blocks, allelic = (
        x[:, keep] for x in (allele_a, allele_b, depth, length, n_blocks, allelic)
    )
    coords = ref_coords[keep].reset_index(drop=True)

    # RD: total_depth over its length-weighted mean across kept autosomal segments (see docstring)
    norm = coords['chromosome'].map(_is_autosome).to_numpy(dtype=bool)
    if norm.any():
        sp.log(
            msg=f'# RemixT input: RD = total_depth / length-weighted mean over {int(norm.sum())} autosomal segments\n',
            level='INFO',
        )
    else:
        norm = np.ones(len(coords), dtype=bool)
        sp.log(
            msg=(
                '# RemixT input: no autosomal segments kept; RD = total_depth / length-weighted mean over all '
                f'{len(coords)} kept segments\n'
            ),
            level='WARN',
        )
    mean_depth = (depth[:, norm] * length[:, norm]).sum(axis=1, keepdims=True) / length[:, norm].sum(
        axis=1, keepdims=True
    )
    rd = depth / mean_depth

    # BAF = b / (a + b), held as ALPHA / (ALPHA + BETA) per the HATCHet convention
    alpha = allele_b.copy()
    beta = allele_a.copy()
    baf = alpha / allelic

    # Flip each segment jointly across samples so that its mean BAF is <= 0.5
    flip = baf.mean(axis=0) > 0.5
    alpha[:, flip], beta[:, flip] = beta[:, flip], alpha[:, flip]  # boolean indexing on the right makes copies
    baf[:, flip] = 1 - baf[:, flip]
    sp.log(msg=f'# RemixT input: flipped {int(flip.sum())} segments so that mean BAF <= 0.5\n', level='INFO')

    cov = np.divide(allelic, n_blocks, out=np.zeros_like(allelic), where=n_blocks > 0)

    frames = []
    for i, sample in enumerate(samples):
        frames.append(
            pd.DataFrame(
                {
                    '#CHR': coords['chromosome'].to_numpy(),
                    'START': coords['start'].to_numpy(dtype=np.int64),
                    'END': coords['end'].to_numpy(dtype=np.int64),
                    'SAMPLE': sample,
                    'RD': rd[i],
                    '#SNPS': n_blocks[i].astype(np.int64),
                    'COV': cov[i],
                    'ALPHA': alpha[i].astype(np.int64),
                    'BETA': beta[i].astype(np.int64),
                    'BAF': baf[i],
                }
            )
        )
    bb = pd.concat(frames, ignore_index=True)
    return bb.sort_values(['#CHR', 'START', 'SAMPLE']).reset_index(drop=True)
