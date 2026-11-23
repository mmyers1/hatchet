"""Tests for RemixT segment-table input to cluster-bins (hatchet.utils.remixt_input)."""
import os

import numpy as np
import pandas as pd
import pytest

from hatchet.utils.ArgParsing import parse_cluster_bins_args
from hatchet.utils.cluster_bins import bb_to_tracks
from hatchet.utils.remixt_input import (
    BB_COLUMNS,
    list_remixt_files,
    remixt_tables_to_bb,
)

this_dir = os.path.dirname(__file__)

# 10 segments: chr1 has a 50 kb gap (200k-350k after seg 2) and a 2 Mb gap (550k-2.55M); chrX is contiguous
COORDS = [
    ('1', 0, 100_000),
    ('1', 100_000, 200_000),
    ('1', 200_000, 300_000),
    ('1', 350_000, 450_000),
    ('1', 450_000, 550_000),
    ('1', 2_550_000, 2_650_000),
    ('1', 2_650_000, 2_750_000),
    ('X', 0, 100_000),
    ('X', 100_000, 200_000),
    ('X', 200_000, 300_000),
]
UNDEFINED = 2  # no allelic reads in S2 only
MASKED = 4  # allele_likelihood_mask == 0 in S1 only
FLIPPED = 5  # BAF 0.7 and 0.8, mean > 0.5
NOT_FLIPPED = 6  # BAF 0.6 and 0.3, mean 0.45
LENGTH = [90_000, 95_000, 90_000, 100_000, 90_000, 85_000, 90_000, 92_000, 90_000, 88_000]
ALLELES = {
    'S1': [
        (100, 100),
        (110, 90),
        (60, 40),
        (100, 100),
        (100, 100),
        (30, 70),
        (40, 60),
        (140, 60),
        (150, 50),
        (140, 60),
    ],
    'S2': [(100, 100), (95, 105), (0, 0), (100, 100), (100, 100), (20, 80), (70, 30), (130, 70), (140, 60), (135, 65)],
}
READCOUNT = {
    'S1': [1000, 1000, 1000, 1000, 1000, 1000, 1000, 750, 750, 750],
    'S2': [2000, 2000, 2000, 2000, 2000, 2000, 2000, 1500, 1500, 1500],
}


def make_cn(sample):
    a, b = zip(*ALLELES[sample])
    cn = pd.DataFrame(COORDS, columns=['chromosome', 'start', 'end'])
    cn['length'] = np.array(LENGTH, dtype=float)
    cn['readcount'] = READCOUNT[sample]
    cn['total_depth'] = cn['readcount'] / cn['length']  # as RemixT defines it
    cn['allele_a_readcount'] = a
    cn['allele_b_readcount'] = b
    cn['num_hap_blocks'] = [0 if x + y == 0 else 4 for x, y in ALLELES[sample]]
    cn['total_likelihood_mask'] = 1
    cn['allele_likelihood_mask'] = 1
    if sample == 'S1':
        cn.loc[MASKED, 'allele_likelihood_mask'] = 0
    cn['major_1'] = 1  # an unused RemixT column
    # Shuffle rows to check that the reader sorts them
    return cn.sample(frac=1, random_state=0).reset_index(drop=True)


def tables():
    return {'S1': make_cn('S1'), 'S2': make_cn('S2')}


def set_segment_value(cn, idx, column, value):
    ch, start, end = COORDS[idx]
    cn.loc[(cn.chromosome == ch) & (cn.start == start) & (cn.end == end), column] = value


def segment(bb, idx, sample):
    ch, start, end = COORDS[idx]
    row = bb[(bb['#CHR'] == ch) & (bb.START == start) & (bb.END == end) & (bb.SAMPLE == sample)]
    assert len(row) <= 1
    return None if len(row) == 0 else row.iloc[0]


def test_columns_and_order():
    bb = remixt_tables_to_bb(tables())
    assert list(bb.columns) == BB_COLUMNS
    assert bb['#CHR'].map(type).eq(str).all()
    expected = bb.sort_values(['#CHR', 'START', 'SAMPLE']).reset_index(drop=True)
    pd.testing.assert_frame_equal(bb, expected)
    # Each sample has the same segments: 10 minus the undefined and masked ones
    counts = bb.groupby('SAMPLE').size()
    assert counts.to_dict() == {'S1': 8, 'S2': 8}


def test_baf_and_allele_mapping():
    bb = remixt_tables_to_bb(tables())
    for sample in ('S1', 'S2'):
        for idx in (0, 1, 3, 7, 8, 9):
            a, b = ALLELES[sample][idx]
            row = segment(bb, idx, sample)
            assert row.ALPHA == b and row.BETA == a
            assert row.BAF == pytest.approx(b / (a + b))
            assert row.BAF == pytest.approx(row.ALPHA / (row.ALPHA + row.BETA))


def test_joint_flip():
    bb = remixt_tables_to_bb(tables())
    for sample in ('S1', 'S2'):
        a, b = ALLELES[sample][FLIPPED]
        row = segment(bb, FLIPPED, sample)
        assert row.ALPHA == a and row.BETA == b
        assert row.BAF == pytest.approx(1 - b / (a + b))
    # Mean BAF 0.45: neither sample is flipped, so S1 keeps BAF 0.6
    assert segment(bb, NOT_FLIPPED, 'S1').BAF == pytest.approx(0.6)
    assert segment(bb, NOT_FLIPPED, 'S2').BAF == pytest.approx(0.3)
    # Every segment's mean BAF across samples is <= 0.5
    assert (bb.groupby(['#CHR', 'START']).BAF.mean() <= 0.5 + 1e-12).all()


def test_rd_normalization():
    bb = remixt_tables_to_bb(tables())
    for sample, df in bb.groupby('SAMPLE'):
        idx = [COORDS.index((c, s, e)) for c, s, e in zip(df['#CHR'], df.START, df.END)]
        lens = np.array([LENGTH[i] for i in idx])
        depth = np.array([READCOUNT[sample][i] / LENGTH[i] for i in idx])
        auto = (df['#CHR'] == '1').to_numpy()
        # Length-weighted mean RD over kept autosomal segments is 1 ...
        assert np.sum(lens[auto] * df.RD[auto]) / np.sum(lens[auto]) == pytest.approx(1.0)
        # ... but not over all kept segments, since chrX (lower depth here) is excluded from the normalization
        assert np.sum(lens * df.RD) / np.sum(lens) < 0.99
        # RD is proportional to total_depth
        ratio = df.RD.to_numpy() / depth
        assert np.allclose(ratio, ratio[0])


def test_rd_uses_total_depth_column():
    t = tables()
    for cn in t.values():
        cn.drop(columns=['readcount'], inplace=True)  # no longer needed
    depth0, depth1 = (READCOUNT['S1'][i] / LENGTH[i] for i in (0, 1))
    set_segment_value(t['S1'], 0, 'total_depth', 2 * depth0)
    bb = remixt_tables_to_bb(t)
    rd0, rd1 = (segment(bb, i, 'S1').RD for i in (0, 1))
    assert rd0 / rd1 == pytest.approx(2 * depth0 / depth1)


def test_nonfinite_total_depth_drops_from_all():
    # RemixT writes inf (reads but zero effective length) or NaN (no reads and zero effective length)
    t = tables()
    set_segment_value(t['S1'], 0, 'total_depth', np.inf)
    set_segment_value(t['S2'], 1, 'total_depth', np.nan)
    bb = remixt_tables_to_bb(t)
    for idx in (0, 1):
        assert segment(bb, idx, 'S1') is None
        assert segment(bb, idx, 'S2') is None
    assert np.isfinite(bb.RD).all()
    assert bb.groupby('SAMPLE').size().to_dict() == {'S1': 6, 'S2': 6}


def test_rd_normalization_falls_back_without_autosomes(capsys):
    t = {s: cn[cn.chromosome == 'X'] for s, cn in tables().items()}
    bb = remixt_tables_to_bb(t)
    assert 'no autosomal segments kept' in capsys.readouterr().err
    for _, df in bb.groupby('SAMPLE'):
        lens = np.array([LENGTH[COORDS.index((c, s, e))] for c, s, e in zip(df['#CHR'], df.START, df.END)])
        assert np.sum(lens * df.RD) / np.sum(lens) == pytest.approx(1.0)


def test_undefined_in_one_sample_drops_from_all():
    bb = remixt_tables_to_bb(tables(), keep_masked=True)
    assert segment(bb, UNDEFINED, 'S1') is None
    assert segment(bb, UNDEFINED, 'S2') is None
    assert not bb[['RD', 'BAF']].isna().any().any()


def test_masked_dropped_by_default_and_kept_on_request():
    default = remixt_tables_to_bb(tables())
    assert segment(default, MASKED, 'S1') is None
    assert segment(default, MASKED, 'S2') is None

    kept = remixt_tables_to_bb(tables(), keep_masked=True)
    assert segment(kept, MASKED, 'S1') is not None
    assert segment(kept, MASKED, 'S2') is not None
    assert kept.groupby('SAMPLE').size().to_dict() == {'S1': 9, 'S2': 9}


def test_subset_does_not_inherit_other_samples_filters():
    # S1 alone: S2's undefined segment is kept, S1's masked segment is still dropped
    bb = remixt_tables_to_bb({'S1': make_cn('S1')})
    assert segment(bb, UNDEFINED, 'S1') is not None
    assert segment(bb, MASKED, 'S1') is None
    assert len(bb) == 9


def test_mismatched_segmentation_raises():
    t = tables()
    t['S2'].loc[t['S2'].start == 0, 'end'] += 1
    with pytest.raises(ValueError, match='segmentation differs'):
        remixt_tables_to_bb(t)


def test_missing_columns_raises():
    t = {s: cn.drop(columns=['allele_likelihood_mask']) for s, cn in tables().items()}
    with pytest.raises(ValueError, match='missing columns'):
        remixt_tables_to_bb(t)
    # The masks are only needed when filtering on them
    assert len(remixt_tables_to_bb(t, keep_masked=True)) == 18

    t = {s: cn.drop(columns=['total_depth']) for s, cn in tables().items()}
    with pytest.raises(ValueError, match='missing columns'):
        remixt_tables_to_bb(t, keep_masked=True)


def test_bb_to_tracks_min_gap():
    bb = remixt_tables_to_bb(tables())
    # Kept chr1 segments: 0, 1, 3 (50 kb gap after 1, plus the dropped 2), then 5, 6 after a 2.1 Mb gap
    tracks, bb_sorted, samples, chr_labels = bb_to_tracks(bb, allow_gaps=True, min_gap=1_000_000)
    assert samples == ['S1', 'S2']
    assert [t.shape for t in tracks] == [(4, 3), (4, 2), (4, 3)]
    assert chr_labels == ['1_section0', '1_section1', 'X_section0']

    # min_gap=1 is the original --allow_gaps behavior: split at every gap
    tracks, _, _, chr_labels = bb_to_tracks(bb, allow_gaps=True)
    assert [t.shape[1] for t in tracks] == [2, 1, 2, 3]

    # Track rows alternate BAF and RD per sample, in segment order
    first = bb_sorted[(bb_sorted['#CHR'] == '1') & (bb_sorted.START == 0)].set_index('SAMPLE')
    assert tracks[0][0, 0] == pytest.approx(first.loc['S1', 'BAF'])
    assert tracks[0][1, 0] == pytest.approx(first.loc['S1', 'RD'])
    assert tracks[0][2, 0] == pytest.approx(first.loc['S2', 'BAF'])


def test_list_remixt_files(tmp_path):
    with pytest.raises(ValueError, match='No RemixT .h5 files'):
        list_remixt_files(str(tmp_path))
    with pytest.raises(ValueError, match='does not exist'):
        list_remixt_files(str(tmp_path / 'missing'))
    for name in ('S2.h5', 'S1.h5', 'notes.txt'):
        (tmp_path / name).write_text('')
    assert list(list_remixt_files(str(tmp_path))) == ['S1', 'S2']


def test_args_require_exactly_one_input(tmp_path):
    bbfile = os.path.join(this_dir, 'data', 'fw', 'bb', 'bulk.bb')
    with pytest.raises(ValueError, match='exactly one input'):
        parse_cluster_bins_args([])
    with pytest.raises(ValueError, match='exactly one input'):
        parse_cluster_bins_args([bbfile, '--remixt', str(tmp_path)])
    with pytest.raises(ValueError, match='RemixT directory does not exist'):
        parse_cluster_bins_args(['--remixt', str(tmp_path / 'missing')])
    with pytest.raises(ValueError, match='No RemixT .h5 files'):
        parse_cluster_bins_args(['--remixt', str(tmp_path)])

    (tmp_path / 'S1.h5').write_text('')
    args = parse_cluster_bins_args(['--remixt', str(tmp_path), '--remixt_min_gap', '500'])
    assert args['remixt'] == str(tmp_path) and args['bbfile'] is None
    assert args['remixt_min_gap'] == 500 and args['remixt_keep_masked'] is False


def test_args_subset(tmp_path):
    for name in ('S1.h5', 'S2.h5'):
        (tmp_path / name).write_text('')
    args = parse_cluster_bins_args(['--remixt', str(tmp_path), '-S', 'S1'])
    assert args['subset'] == ['S1']
    with pytest.raises(ValueError, match='subset'):
        parse_cluster_bins_args(['--remixt', str(tmp_path), '-S', 'S3'])

    # -S from the command line is a list (previously this raised AttributeError)
    bbfile = os.path.join(this_dir, 'data', 'fw', 'bb', 'bulk.bb')
    args = parse_cluster_bins_args([bbfile, '-S', 'Tumor1', 'Tumor2'])
    assert args['subset'] == ['Tumor1', 'Tumor2']


# ---- Tests that read and write .h5 files (need PyTables) ----


@pytest.fixture
def remixt_dir(tmp_path):
    pytest.importorskip('tables')
    d = tmp_path / 'remixt'
    d.mkdir()
    for sample in ('S1', 'S2'):
        path = str(d / f'{sample}.h5')
        make_cn(sample).to_hdf(path, key='cn')
        pd.DataFrame({'elbo': [0.0]}).to_hdf(path, key='stats')  # other keys are ignored
    return str(d)


def test_read_remixt_dir(remixt_dir, tmp_path):
    from hatchet.utils.remixt_input import read_remixt_dir

    pd.testing.assert_frame_equal(read_remixt_dir(remixt_dir), remixt_tables_to_bb(tables()))
    pd.testing.assert_frame_equal(
        read_remixt_dir(remixt_dir, subset=['S1']), remixt_tables_to_bb({'S1': make_cn('S1')})
    )

    bad = tmp_path / 'bad'
    bad.mkdir()
    pd.DataFrame({'elbo': [0.0]}).to_hdf(str(bad / 'S1.h5'), key='stats')
    with pytest.raises(ValueError, match='no "cn" table'):
        read_remixt_dir(str(bad))


@pytest.mark.parametrize('k_args', [['--exactK', '2'], ['--minK', '2', '--maxK', '3', '-R', '1']])
def test_cluster_bins_remixt_end_to_end(remixt_dir, tmp_path, k_args):
    from hatchet.utils.cluster_bins import main as cluster_bins

    seg = str(tmp_path / 'bulk.seg')
    bbc = str(tmp_path / 'bulk.bbc')
    cluster_bins(args=['--remixt', remixt_dir, '-o', seg, '-O', bbc] + k_args)

    bbc_df = pd.read_table(bbc, dtype={'#CHR': str})
    assert list(bbc_df.columns) == BB_COLUMNS + ['CLUSTER']
    assert len(bbc_df) == 16
    # Every segment has one cluster across samples
    assert (bbc_df.groupby(['#CHR', 'START']).CLUSTER.nunique() == 1).all()
    pd.testing.assert_frame_equal(
        bbc_df[BB_COLUMNS].reset_index(drop=True),
        remixt_tables_to_bb(tables()).reset_index(drop=True),
        check_dtype=False,
    )

    seg_df = pd.read_table(seg)
    assert set(seg_df.SAMPLE) == {'S1', 'S2'}
    assert set(seg_df['#ID']) == set(bbc_df.CLUSTER)
