import matplotlib

matplotlib.use('Agg')

import pandas as pd  # noqa: E402
import pytest  # noqa: E402

from hatchet.utils.plot_cn_1d2d import compute_gamma, main  # noqa: E402

MB = 1000000
SAMPLES = ['S1', 'S2']
# (chromosome, start, end, clone-1 state), coordinates in Mb.
# chr1 and chrX have a gap at their hg19/hg38 centromere; chr2 has no gap, so it is reported as not shaded.
BINS = [
    ('1', 119, 120.5, '1|1'),
    ('1', 120.5, 121.5, '1|1'),
    ('1', 125, 126, '2|1'),
    ('2', 0, 1, '2|1'),
    ('X', 57, 58, '1|1'),
    ('X', 63, 64, '2|1'),
]
COLUMNS = [
    '#CHR', 'START', 'END', 'SAMPLE', 'RD', '#SNPS', 'COV', 'ALPHA', 'BETA', 'BAF', 'CLUSTER',
    'cn_normal', 'u_normal', 'cn_clone1', 'u_clone1',
]  # fmt: skip


@pytest.fixture
def ucn_file(tmp_path):
    rows = []
    for ch, start, end, state in BINS:
        rd, baf = (1.0, 0.5) if state == '1|1' else (1.4, 0.35)
        for s in SAMPLES:
            rows.append([ch, int(start * MB), int(end * MB), s, rd, 5, 30.0, 10, 20, baf, 0, '1|1', 0.3, state, 0.7])
    path = tmp_path / 'best.bbc.ucn'
    pd.DataFrame(rows, columns=COLUMNS).to_csv(path, sep='\t', index=False)
    return path


@pytest.mark.parametrize(
    'extra, expected',
    [
        ([], ['1D-plot.png', '2D-plot.png']),
        (['--centromeres'], ['1D-plot.png', '2D-plot.png']),
        (['--centromeres', '-V', 'hg38'], ['1D-plot.png', '2D-plot.png']),
        (['--bysample', '--centromeres'], [f'{d}_{s}.png' for d in ('1D', '2D') for s in SAMPLES]),
    ],
)
def test_plot_cn_1d2d_with_chrX(ucn_file, tmp_path, capsys, extra, expected):
    outdir = tmp_path / 'plots'
    outdir.mkdir()
    main([str(ucn_file), '-O', str(outdir)] + extra)
    for f in expected:
        assert (outdir / f).is_file()
    if '--centromeres' in extra:
        assert 'centromere (not shaded): chr2\n' in capsys.readouterr().err


# Two tumor clones. RD is set to fcn / GAMMA_TRUE exactly, where fcn = sum_i u_i * (A_i + B_i) over normal and clones,
# so compute_gamma must recover GAMMA_TRUE from whichever bins it uses.
GAMMA_TRUE = 2.0
COLUMNS_2CLONE = COLUMNS + ['cn_clone2', 'u_clone2']
# (chromosome, start, end, clone-1 state, clone-2 state), coordinates in Mb; clone 2 is never balanced
BINS_2CLONE = [
    ('1', 119, 120.5, '2|2', '3|1'),
    ('1', 120.5, 121.5, '2|2', '3|1'),
    ('1', 125, 126, '2|1', '3|1'),
    ('2', 0, 1, '1|1', '3|1'),
]


def _two_clone_rows(sample, u_normal, u1, u2):
    rows = []
    for ch, start, end, s1, s2 in BINS_2CLONE:
        a1, b1 = (int(x) for x in s1.split('|'))
        a2, b2 = (int(x) for x in s2.split('|'))
        fcn = 2 * u_normal + (a1 + b1) * u1 + (a2 + b2) * u2
        baf = (b1 * u1 + b2 * u2 + u_normal) / fcn
        rows.append(
            [ch, int(start * MB), int(end * MB), sample, fcn / GAMMA_TRUE, 5, 30.0, 10, 20, min(baf, 1 - baf), 0,
             '1|1', u_normal, s1, u1, s2, u2]
        )  # fmt: skip
    return rows


def test_compute_gamma_ignores_absent_clones(capsys):
    # clone 2 is absent (u = 0) and never balanced: bins balanced in clone 1 alone must be used
    bbc = pd.DataFrame(_two_clone_rows('S1', 0.3, 0.7, 0.0), columns=COLUMNS_2CLONE)
    n_clones, gamma = compute_gamma(bbc)
    assert n_clones == 2
    assert gamma == pytest.approx(GAMMA_TRUE)
    assert 'no bin has one balanced state' not in capsys.readouterr().err


def test_compute_gamma_falls_back_to_all_bins(capsys):
    # both clones present and clone 2 never balanced: no balanced bins, so all bins with RD > 0 are used
    bbc = pd.DataFrame(_two_clone_rows('S2', 0.3, 0.4, 0.3), columns=COLUMNS_2CLONE)
    _, gamma = compute_gamma(bbc)
    assert gamma == pytest.approx(GAMMA_TRUE)
    err = capsys.readouterr().err
    assert 'Sample S2: no bin has one balanced state' in err


def test_plot_cn_1d2d_absent_clone_end_to_end(tmp_path):
    rows = _two_clone_rows('S1', 0.3, 0.7, 0.0) + _two_clone_rows('S2', 0.3, 0.4, 0.3)
    ucn = tmp_path / 'two_clone.bbc.ucn'
    pd.DataFrame(rows, columns=COLUMNS_2CLONE).to_csv(ucn, sep='\t', index=False)
    outdir = tmp_path / 'plots'
    outdir.mkdir()
    main([str(ucn), '-O', str(outdir), '--bysample', '--centromeres'])
    for d in ('1D', '2D'):
        for s in ('S1', 'S2'):
            assert (outdir / f'{d}_{s}.png').is_file()
