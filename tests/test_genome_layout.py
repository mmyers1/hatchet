import pandas as pd
import pytest

from hatchet.utils.genome_layout import chromosome_layout, find_centromeres, load_centromeres

MB = 1000000


def test_chromosome_layout_order_and_offsets():
    bbc = pd.DataFrame(
        {
            '#CHR': ['chrX', 'chr10', 'chr2', 'chrY', 'chrM', 'chr2'],
            'END': [50, 30, 10, 5, 2, 20],
        }
    )
    chromosomes, offsets, chr_ends = chromosome_layout(bbc)
    assert chromosomes == ['chr2', 'chr10', 'chrX', 'chrY', 'chrM']
    assert offsets == {'chr2': 0, 'chr10': 20, 'chrX': 50, 'chrY': 100, 'chrM': 105}
    assert list(chr_ends) == [0, 20, 50, 100, 105, 107]


def make_bbc(bins, samples=('S1', 'S2')):
    """bins: (chromosome, start, end) in Mb; repeated per sample and listed in reverse to test sorting."""
    rows = [(c, int(s * MB), int(e * MB), sample) for sample in samples for c, s, e in reversed(bins)]
    return pd.DataFrame(rows, columns=['#CHR', 'START', 'END', 'SAMPLE'])


def test_find_centromeres_picks_largest_gap_overlapping_reference():
    # gaps: 20-26 (largest overall, away from the centromere), 58-61 and 61.5-61.6 (both overlap the reference)
    bbc = make_bbc([('chr7', 0, 20), ('chr7', 26, 58), ('chr7', 61, 61.5), ('chr7', 61.6, 100)])
    reference = {'chr7': (58 * MB, 61.7 * MB)}
    assert find_centromeres(bbc, reference, tolerance=0) == {'chr7': (58 * MB, 61 * MB)}


def test_find_centromeres_tolerance_allows_nearby_gap():
    # the only gap (50-52) sits 1 Mb left of the reference centromere (53-55)
    bbc = make_bbc([('chr1', 0, 50), ('chr1', 52, 100)])
    reference = {'chr1': (53 * MB, 55 * MB)}
    assert find_centromeres(bbc, reference, tolerance=0) == {}
    assert find_centromeres(bbc, reference, tolerance=int(1.5 * MB)) == {'chr1': (50 * MB, 52 * MB)}


def test_find_centromeres_acrocentric_uses_region_before_first_bin():
    # no bins on the short arm: the region 0-19 Mb is the only gap overlapping the reference (16.3-19.5)
    bbc = make_bbc([('chr13', 19, 50), ('chr13', 50.5, 100)])
    reference = {'chr13': (16.3 * MB, 19.5 * MB)}
    assert find_centromeres(bbc, reference) == {'chr13': (0, 19 * MB)}


def test_find_centromeres_name_matching_and_omissions():
    # data without 'chr' prefix matches a 'chr'-prefixed reference; chrM is not in the reference;
    # chr2 has no gap at all; chr3 has a gap far from its centromere
    bbc = make_bbc(
        [
            ('X', 0, 58),
            ('X', 61, 150),
            ('M', 0, 0.01),
            ('2', 0, 100),
            ('3', 0, 10),
            ('3', 12, 100),
        ]
    )
    reference = {'chrX': (58.1 * MB, 63 * MB), 'chr2': (40 * MB, 45 * MB), 'chr3': (60 * MB, 65 * MB)}
    assert find_centromeres(bbc, reference) == {'X': (58 * MB, 61 * MB)}


def test_find_centromeres_gap_is_measured_from_furthest_end():
    # the long first bin covers up to 300, so the gap is 300-320, not 100-320 after the short bin
    bbc = pd.DataFrame({'#CHR': ['chr1'] * 3, 'START': [0, 50, 320], 'END': [300, 100, 400]})
    assert find_centromeres(bbc, {'chr1': (310, 315)}, tolerance=0) == {'chr1': (300, 320)}


@pytest.mark.parametrize('ref_version, chr7', [('hg19', (58000000, 61700000)), ('hg38', (58100000, 62100000))])
def test_load_centromeres(ref_version, chr7):
    centromeres = load_centromeres(ref_version)
    assert set(centromeres) == {f'chr{i}' for i in list(range(1, 23)) + ['X', 'Y']}
    assert centromeres['chr7'] == chr7
