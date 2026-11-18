import matplotlib

matplotlib.use('Agg')

import pandas as pd  # noqa: E402
import pytest  # noqa: E402

from hatchet.utils.plot_cn_1d2d import main  # noqa: E402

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
