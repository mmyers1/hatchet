"""
Helpers for laying out bins along a genome-wide axis (used by the 1D plotting commands).
"""
from importlib.resources import path

import numpy as np
import pandas as pd

import hatchet.data

# Rank of non-numeric chromosomes, which are placed after the numbered ones
_NON_NUMERIC_CHR_ORDER = {'X': 0, 'Y': 1, 'M': 2, 'MT': 2}


def chromosome_sort_key(name):
    """
    Sort key placing numbered chromosomes first (numerically), then X, Y, M/MT, then any other names
    alphabetically. A leading 'chr' prefix is ignored.
    """
    base = str(name)
    if base.startswith('chr'):
        base = base[3:]
    if base.isdigit():
        return (0, int(base), '')
    if base in _NON_NUMERIC_CHR_ORDER:
        return (1, _NON_NUMERIC_CHR_ORDER[base], '')
    return (2, 0, base)


def chromosome_layout(bbc):
    """
    Lay the chromosomes present in bbc (columns '#CHR' and 'END') end to end along a single genome-wide axis.
    Each chromosome's width is the largest END observed for it.

    Returns:
        chromosomes: chromosome names in plotting order (see chromosome_sort_key)
        offsets: {chromosome: genome-wide x coordinate of its position 0}
        chr_ends: cumulative boundaries [0, end_1, end_1 + end_2, ...], one more entry than chromosomes
    """
    chromosomes = sorted(bbc['#CHR'].unique(), key=chromosome_sort_key)
    lengths = bbc.groupby('#CHR').END.max()
    chr_ends = np.concatenate([[0], np.cumsum([lengths[c] for c in chromosomes])])
    offsets = {c: chr_ends[i] for i, c in enumerate(chromosomes)}
    return chromosomes, offsets, chr_ends


def _strip_chr(name):
    name = str(name)
    return name[3:] if name.startswith('chr') else name


def load_centromeres(ref_version):
    """
    Read the centromere bands bundled with HATCHet (hatchet/data/<ref_version>.centromeres.txt, UCSC 'acen'
    cytobands; ref_version is 'hg19' or 'hg38') and merge each chromosome's bands into a single interval.

    Returns:
        {chromosome as named in the file, e.g. 'chr1': (start, end)}
    """
    with path(hatchet.data, f'{ref_version}.centromeres.txt') as f:
        bands = pd.read_table(f, header=None, names=['CHR', 'START', 'END', 'NAME', 'gieStain'])
    return {ch: (int(df.START.min()), int(df.END.max())) for ch, df in bands.groupby('CHR')}


def find_centromeres(bbc, reference, tolerance=1000000):
    """
    Fuzzy-match each chromosome's reference centromere to a gap in the data: among the regions of the chromosome
    not covered by any bin in bbc (columns '#CHR', 'START', 'END'), choose the largest one that overlaps the
    reference centromere widened by `tolerance` bp on each side.

    Candidate gaps run between consecutive bins (from the furthest END reached so far to the next START, so
    overlapping bins never create a gap) and from position 0 to the first bin, where the centromere of an
    acrocentric chromosome falls when its short arm has no bins. Bins are deduplicated across samples; ties go to
    the leftmost gap. Chromosome names are matched to the reference ignoring a leading 'chr'. Chromosomes absent
    from the reference, or with no gap overlapping the widened reference interval, are omitted.

    Args:
        bbc: table of bins
        reference: {chromosome: (start, end)}, e.g. from load_centromeres
        tolerance: bp added to each side of the reference centromere before testing overlap
    Returns:
        {chromosome as named in bbc: (gap_start, gap_end)}
    """
    ref = {_strip_chr(ch): interval for ch, interval in reference.items()}
    bins = bbc[['#CHR', 'START', 'END']].drop_duplicates().sort_values(['#CHR', 'START', 'END'])
    centromeres = {}
    for ch, df in bins.groupby('#CHR', sort=False):
        key = _strip_chr(ch)
        if key not in ref:
            continue
        lo, hi = ref[key][0] - tolerance, ref[key][1] + tolerance

        gap_starts = np.concatenate([[0], np.maximum.accumulate(df['END'].to_numpy())[:-1]])
        gap_ends = df['START'].to_numpy()
        sizes = gap_ends - gap_starts
        matches = (sizes > 0) & (gap_starts < hi) & (gap_ends > lo)
        if not matches.any():
            continue
        i = int(np.argmax(np.where(matches, sizes, -1)))
        centromeres[ch] = (gap_starts[i], gap_ends[i])
    return centromeres
