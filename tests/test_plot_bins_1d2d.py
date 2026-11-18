import matplotlib

matplotlib.use('Agg')

import pandas as pd  # noqa: E402
import pytest  # noqa: E402

from hatchet.utils.plot_bins_1d2d import main  # noqa: E402

MB = 1000000
SAMPLES = ['S1', 'S2']
# (chromosome, start, end, cluster), coordinates in Mb.
# chr1 and chrX have a gap at their hg19/hg38 centromere; chr2 has no gap, so it is reported as not shaded.
BINS = [
    ('1', 119, 120.5, 0),
    ('1', 120.5, 121.5, 0),
    ('1', 125, 126, 1),
    ('2', 0, 1, 1),
    ('X', 57, 58, 0),
    ('X', 63, 64, 1),
]


@pytest.fixture
def bbc_file(tmp_path):
    rows = []
    for ch, start, end, cluster in BINS:
        for i, s in enumerate(SAMPLES):
            rows.append([ch, int(start * MB), int(end * MB), s, 1.0 + 0.1 * i, 5, 30.0, 10, 20, 1 / 3, cluster])
    bbc = pd.DataFrame(
        rows, columns=['#CHR', 'START', 'END', 'SAMPLE', 'RD', '#SNPS', 'COV', 'ALPHA', 'BETA', 'BAF', 'CLUSTER']
    )
    path = tmp_path / 'bulk.bbc'
    bbc.to_csv(path, sep='\t', index=False)
    return path


@pytest.mark.parametrize('extra', [[], ['--centromeres'], ['--centromeres', '-V', 'hg38']])
def test_plot_bins_1d2d_with_chrX(bbc_file, tmp_path, capsys, extra):
    outdir = tmp_path / 'plots'
    outdir.mkdir()
    main(['-b', str(bbc_file), '-O', str(outdir)] + extra)
    for s in SAMPLES:
        assert (outdir / f'1D_{s}.png').is_file()
        assert (outdir / f'2D_{s}.png').is_file()
    if '--centromeres' in extra:
        assert 'centromere (not shaded): chr2\n' in capsys.readouterr().err


def test_plot_bins_1d2d_rejects_negative_tolerance(bbc_file, tmp_path):
    with pytest.raises(ValueError, match='centromere_tolerance'):
        main(['-b', str(bbc_file), '-O', str(tmp_path), '--centromeres', '--centromere_tolerance', '-1'])
