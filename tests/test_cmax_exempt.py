from copy import copy
from pathlib import Path
import os
import shlex
import subprocess

import pandas as pd
import pytest

from hatchet import config
from hatchet.bin.HATCHet import main as compute_cn_main
from hatchet.bin.HATCHet import makeBaseCMD, parsing_arguments
from hatchet.utils.fixed_matrix import (
    FixedMatrixFormatError,
    parse_fixed_matrix,
    resolve_fixed_matrix,
    validate_fixed_matrix,
)
from hatchet.utils.sample_clonal import (
    SampleClonalFormatError,
    parse_sample_clonal_inline,
    resolve_sample_clonal,
    validate_sample_clonal_constraints,
)
from hatchet.utils.solve import resolve_cluster_cn_max, solve, solver_available
from hatchet.utils.solve.ilp_subset import ILPSubset, ILPSubsetSplit


DATA_FOLDER = Path(__file__).parent / 'data'
REPOSITORY = Path(__file__).parents[1]
FIXED_MATRIX_MARKER = '# HATCHET_FIXED_ENTRIES 1'
CLUSTER_IDS = pd.Index(['cluster1', 'cluster2'], name='#ID')
SAMPLE_IDS = ['sample1', 'sample2']
CN_MAX = 6
# Pyomo MIP solver for the solving tests; e.g. HATCHET_TEST_MIP_SOLVER=cbc where the Gurobi licence is unreachable
MIP_SOLVER = os.getenv('HATCHET_TEST_MIP_SOLVER', 'gurobi')


def _build_ilp(model_class=ILPSubset, n=3, cluster_cn_max=None, copy_numbers=None, f_a=None, f_b=None, **overrides):
    if f_a is None:
        f_a = pd.DataFrame([[1.0, 1.0], [2.0, 2.0]], index=CLUSTER_IDS, columns=SAMPLE_IDS)
    if f_b is None:
        f_b = pd.DataFrame([[1.0, 1.0], [1.0, 1.0]], index=CLUSTER_IDS, columns=SAMPLE_IDS)
    options = dict(
        n=n,
        cn_max=CN_MAX,
        d=-1,
        mu=0.03,
        ampdel=True,
        copy_numbers=copy_numbers or {},
        f_a=f_a,
        f_b=f_b,
        w=pd.Series([1.0, 2.0], index=CLUSTER_IDS),
        purities=None,
        base=1,
        max_homdel_size=1,
        cluster_cn_max=cluster_cn_max,
    )
    options.update(overrides)
    if model_class is ILPSubsetSplit:
        options['binsA'] = {c: f_a.loc[[c]].reset_index(drop=True) for c in CLUSTER_IDS}
        options['binsB'] = {c: f_b.loc[[c]].reset_index(drop=True) for c in CLUSTER_IDS}
        options['lengths'] = {c: [1.0] for c in CLUSTER_IDS}
    return model_class(**options)


def _resolve_fixed_matrix(tmp_path, rows, clones=3):
    path = tmp_path / 'fixed.tsv'
    path.write_text(f'{FIXED_MATRIX_MARKER}\n# clones {clones}\nmatrix\trow\tcolumn\tvalue\n{rows}')
    return resolve_fixed_matrix(parse_fixed_matrix(path), tuple(CLUSTER_IDS), ('sample1', 'sample2'))


@pytest.mark.parametrize('model_class', (ILPSubset, ILPSubsetSplit))
def test_exempt_cluster_gets_its_own_bound_and_bits(model_class):
    n, k = 3, 2
    capped = _build_ilp(model_class, n=n)
    capped.create_model()
    # A cap equal to the global one is the same model
    same = _build_ilp(model_class, n=n, cluster_cn_max={'cluster2': CN_MAX})
    same.create_model()
    exempt = _build_ilp(model_class, n=n, cluster_cn_max={'cluster2': 20})
    exempt.create_model()

    assert same.model.nvariables() == capped.model.nvariables()
    assert same.model.nconstraints() == capped.model.nconstraints()

    assert (capped.bits('cluster1'), capped.bits('cluster2')) == (3, 3)
    assert (exempt.bits('cluster1'), exempt.bits('cluster2')) == (3, 5)
    # Tumor-clone bounds: the exempt cluster reaches its cap, the other cluster keeps the global one
    assert exempt.model.find_component('cA_2_2').ub == 20
    assert exempt.model.find_component('fA_2_1').ub == 20
    assert exempt.model.find_component('cA_1_2').ub == CN_MAX
    assert exempt.model.find_component('fA_1_1').ub == CN_MAX
    assert exempt.model.find_component('bitcA_5_2_2') is not None
    assert exempt.model.find_component('bitcA_4_1_2') is None

    # Two extra bits for one cluster: 2 alleles x 2 bits x n binaries and x n x k products, each product with 3 rows
    extra_bits = 2
    assert exempt.model.nvariables() - capped.model.nvariables() == 2 * extra_bits * n * (1 + k)
    assert exempt.model.nconstraints() - capped.model.nconstraints() == 6 * extra_bits * n * k

    carch = copy(exempt)
    assert carch.cluster_cn_max == {'cluster2': 20}
    carch.fix_u([[0.2, 0.2], [0.4, 0.4], [0.4, 0.4]])
    carch.create_model()
    capped_carch = copy(capped)
    capped_carch.fix_u([[0.2, 0.2], [0.4, 0.4], [0.4, 0.4]])
    capped_carch.create_model()
    # Coordinate-descent C-steps only get wider bounds
    assert carch.model.find_component('cA_2_2').ub == 20
    assert carch.model.nvariables() == capped_carch.model.nvariables()
    assert carch.model.nconstraints() == capped_carch.model.nconstraints()


def test_exempting_a_clonal_cluster_keeps_its_fixed_state():
    clonal = {'cluster1': (1, 1)}
    exempt = _build_ilp(copy_numbers=clonal, cluster_cn_max={'cluster1': 20})
    exempt.create_model()

    tumor = exempt.model.find_component('cA_1_2')
    assert (tumor.lb, tumor.ub) == (1, 1)


def test_first_hot_start_does_not_clamp_exempt_clusters_at_the_global_bound():
    f_a = pd.DataFrame([[1.0, 1.0], [9.0, 14.0]], index=CLUSTER_IDS, columns=SAMPLE_IDS)

    capped_a, capped_b = _build_ilp(f_a=f_a).first_hot_start()
    exempt_a, exempt_b = _build_ilp(f_a=f_a, cluster_cn_max={'cluster2': 12}).first_hot_start()

    # Clone 1 starts from sample2 (A=14) and clone 2 from sample1 (A=9); B is 1 in both. A total above the cluster's
    # bound is reset to A = bound - base, B = base.
    assert list(capped_a[1]) == [1, 5, 5]
    assert list(exempt_a[1]) == [1, 11, 9]
    assert list(capped_b[1]) == list(exempt_b[1]) == [1, 1, 1]


def test_resolve_cluster_cn_max():
    fractions = pd.DataFrame(
        [[2.0, 2.0], [7.2, 9.4], [3.0, 3.5]], index=pd.Index([1, 2, 3], name='#ID'), columns=SAMPLE_IDS
    )

    assert resolve_cluster_cn_max(6, None, None, fractions) == {}
    # Data-derived: ceil of the largest fractional total copy number, never below the global bound
    assert resolve_cluster_cn_max(6, ['2', '3'], None, fractions) == {2: 10, 3: 6}
    # A focal maximum replaces the data-derived bound, again never below the global bound
    assert resolve_cluster_cn_max(6, ['2'], 20, fractions) == {2: 20}
    assert resolve_cluster_cn_max(6, [2], 4, fractions) == {2: 6}
    assert resolve_cluster_cn_max(6, ['2'], 0, fractions) == {2: 10}

    with pytest.raises(ValueError, match='not found in the seg file: 99'):
        resolve_cluster_cn_max(6, ['2', '99'], None, fractions)
    with pytest.raises(ValueError, match='requires clusters exempt'):
        resolve_cluster_cn_max(6, None, 20, fractions)
    with pytest.raises(ValueError, match='non-negative'):
        resolve_cluster_cn_max(6, ['2'], -1, fractions)


def test_validate_fixed_matrix_uses_the_cluster_bound(tmp_path):
    fixed = _resolve_fixed_matrix(tmp_path, 'A\tcluster1\tclone1\t8\nB\tcluster1\tclone1\t2\n')
    options = {'cn_max': CN_MAX, 'mu': 0.03, 'ampdel': False, 'base': 1}

    with pytest.raises(FixedMatrixFormatError, match='exceeds copy-number bound 6'):
        validate_fixed_matrix(fixed, **options)
    with pytest.raises(FixedMatrixFormatError, match='exceeds copy-number bound 6'):
        validate_fixed_matrix(fixed, cluster_cn_max={'cluster2': 10}, **options)
    with pytest.raises(FixedMatrixFormatError, match='A\\+B total 10 .* exceeds copy-number bound 9'):
        validate_fixed_matrix(fixed, cluster_cn_max={'cluster1': 9}, **options)
    assert validate_fixed_matrix(fixed, cluster_cn_max={'cluster1': 10}, **options) is fixed


def test_validate_sample_clonal_uses_the_cluster_bound():
    resolved = resolve_sample_clonal(
        parse_sample_clonal_inline('TumorA=c1:7:1,c2:2:1'),
        ('c1', 'c2'),
        ('TumorA',),
    )
    options = {'cn_max': CN_MAX, 'base': 1, 'ampdel': False, 'weights': pd.Series({'c1': 1.0, 'c2': 1.0})}

    with pytest.raises(SampleClonalFormatError, match='exceeds copy-number bound 6'):
        validate_sample_clonal_constraints(resolved, [0.5], **options)
    with pytest.raises(SampleClonalFormatError, match='exceeds copy-number bound 6'):
        validate_sample_clonal_constraints(resolved, [0.5], cluster_cn_max={'c2': 8}, **options)
    validate_sample_clonal_constraints(resolved, [0.5], cluster_cn_max={'c1': 8}, **options)


def test_solve_resolves_exempt_labels_and_bounds(monkeypatch):
    monkeypatch.setattr('hatchet.utils.solve.solver_available', lambda solver=None: True)
    captured = {}

    class StopAtCoordinateDescent(Exception):
        pass

    def fake_coordinate_descent(**kwargs):
        captured.update(kwargs)
        raise StopAtCoordinateDescent()

    monkeypatch.setattr('hatchet.utils.solve.CoordinateDescent', fake_coordinate_descent)
    files = {'bbc_file': DATA_FOLDER / 'fw' / 'bulk.bbc', 'seg_file': DATA_FOLDER / 'fw' / 'bulk.seg'}

    with pytest.raises(StopAtCoordinateDescent):
        solve(clonal=None, n=3, cn_max=6, cmax_exempt=['3', '7'], focal_max=20, **files)
    # The seg file's #ID column is numeric, so string labels must resolve to the integer identifiers
    assert captured['cluster_cn_max'] == {3: 20, 7: 20}

    with pytest.raises(StopAtCoordinateDescent):
        solve(clonal=None, n=3, cn_max=1, cmax_exempt=['3'], **files)
    scaled_totals = (captured['f_a'] + captured['f_b']).loc[3]
    assert captured['cluster_cn_max'] == {3: max(1, int(-(-scaled_totals.max() // 1)))}

    with pytest.raises(StopAtCoordinateDescent):
        solve(clonal=None, n=3, cn_max=6, **files)
    assert captured['cluster_cn_max'] == {}

    with pytest.raises(ValueError, match='not found in the seg file: 99'):
        solve(clonal=None, n=3, cmax_exempt=['3', '99'], **files)
    with pytest.raises(ValueError, match='requires clusters exempt'):
        solve(clonal=None, n=3, focal_max=20, **files)


def _compute_cn_input(tmp_path):
    prefix = tmp_path / 'bulk'
    prefix.with_suffix('.seg').touch()
    prefix.with_suffix('.bbc').touch()
    return str(prefix)


def test_compute_cn_parses_cmax_exempt_and_focalmax_from_cli_and_config(tmp_path, monkeypatch):
    monkeypatch.setattr(config.compute_cn, 'solver', 'gurobi')
    base_args = ['-i', _compute_cn_input(tmp_path), '-x', str(tmp_path), '-n', '3']

    parsed = parsing_arguments(base_args)
    assert parsed['cmax_exempt'] is None
    assert parsed['focalmax'] is None

    parsed = parsing_arguments(base_args + ['--cmax-exempt', '3,7, 3,', '--focalmax', '20'])
    assert parsed['cmax_exempt'] == ['3', '7']
    assert parsed['focalmax'] == 20
    assert parsing_arguments(base_args + ['--cmax-exempt', '3', '--focalmax', '0'])['focalmax'] is None

    with pytest.raises(ValueError, match='--focalmax requires --cmax-exempt'):
        parsing_arguments(base_args + ['--focalmax', '20'])
    with pytest.raises(ValueError, match='No cluster IDs'):
        parsing_arguments(base_args + ['--cmax-exempt', ' , '])
    with pytest.raises(ValueError, match='non-negative'):
        parsing_arguments(base_args + ['--cmax-exempt', '3', '--focalmax', '-2'])

    # The ini reader converts a single numeric value to int
    monkeypatch.setattr(config.compute_cn, 'cmaxexempt', 5)
    monkeypatch.setattr(config.compute_cn, 'focalmax', 30)
    parsed = parsing_arguments(base_args)
    assert parsed['cmax_exempt'] == ['5']
    assert parsed['focalmax'] == 30


def test_compute_cn_warns_when_focalmax_does_not_exceed_a_run_bound(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(config.compute_cn, 'solver', 'gurobi')
    base_args = ['-i', _compute_cn_input(tmp_path), '-x', str(tmp_path), '-n', '3', '--cmax-exempt', '3']

    parsing_arguments(base_args + ['--focalmax', '10', '-eD', '6', '-eT', '12'])
    warning = capsys.readouterr().err
    assert '--focalmax 10 does not exceed the tetraploid maximum copy number 12' in warning
    assert 'diploid maximum' not in warning

    parsing_arguments(base_args + ['--focalmax', '20', '-eD', '6', '-eT', '12'])
    assert 'does not exceed' not in capsys.readouterr().err


def test_compute_cn_rejects_exempt_clusters_missing_from_seg(tmp_path, monkeypatch):
    monkeypatch.setattr(config.compute_cn, 'solver', 'gurobi')
    args = ['-i', str(DATA_FOLDER / 'fw' / 'bulk'), '-x', str(tmp_path), '-n', '3', '--cmax-exempt', '3,99']

    with pytest.raises(ValueError, match='not found in SEG file: 99'):
        compute_cn_main(args)


@pytest.mark.parametrize(
    ('cmax_exempt', 'focalmax', 'expected'),
    [(['3', '7'], 20, ('3,7', '20')), (['3'], None, ('3', None)), (None, None, (None, None))],
)
def test_cpp_command_forwards_cmax_exempt_and_focalmax(cmax_exempt, focalmax, expected):
    args = {key: None for key in ('d', 'j', 'p', 'u', 'm', 's', 'f', 'r', 'M', 'fixedmatrix')}
    args.update({'solver': 'solve', 'input': 'bulk', 'ampdel': False, 'cmax_exempt': cmax_exempt, 'focalmax': focalmax})

    tokens = shlex.split(makeBaseCMD(args, 6))

    for option, value in zip(('--cmax-exempt', '--focalmax'), expected):
        if value is None:
            assert option not in tokens
        else:
            assert tokens[tokens.index(option) + 1] == value
    assert tokens[tokens.index('-e') + 1] == '6'


def _focal_ilp(cluster_cn_max=None, ampdel=False):
    """One 90%-pure sample and one tumor clone; cluster2 has the tumor state (9, 1), a total above the bound of 6."""
    samples = ['sample1']
    f_a = pd.DataFrame([[1.0], [0.1 + 0.9 * 9]], index=CLUSTER_IDS, columns=samples)
    f_b = pd.DataFrame([[1.0], [1.0]], index=CLUSTER_IDS, columns=samples)
    return _build_ilp(
        n=2,
        f_a=f_a,
        f_b=f_b,
        cluster_cn_max=cluster_cn_max,
        copy_numbers={'cluster1': (1, 1)},
        purities=[0.9],
        ampdel=ampdel,
    )


# With amp-del on, the amplified A allele is also bounded through the amp-del big-M coefficient
@pytest.mark.parametrize('ampdel', (False, True), ids=('noampdel', 'ampdel'))
@pytest.mark.parametrize(
    ('cluster_cn_max', 'total', 'objective'),
    [(None, 6, 2 * 0.9 * 4), ({'cluster2': 8}, 8, 2 * 0.9 * 2), ({'cluster2': 10}, 10, 0.0)],
    ids=('global-bound', 'focal-8', 'focal-10'),
)
def test_solver_lets_only_the_exempt_cluster_exceed_the_global_bound(cluster_cn_max, total, objective, ampdel):
    if not solver_available(MIP_SOLVER):
        pytest.skip(f'the Pyomo solver {MIP_SOLVER} is unavailable')
    ilp = _focal_ilp(cluster_cn_max, ampdel)
    ilp.create_model()

    obj, c_a, c_b, _, _, _ = ilp.run(solver_type=MIP_SOLVER, timelimit=30)

    # The fit loses 0.9 (the tumor proportion) per missing copy, weighted by cluster2's weight of 2
    assert c_a[1][1] + c_b[1][1] == total
    assert obj == pytest.approx(objective, abs=1e-6)
    assert (c_a[0][1], c_b[0][1]) == (1, 1)


@pytest.fixture(scope='module')
def native_solver():
    configured = os.getenv('HATCHET_TEST_CPP_SOLVER')
    candidates = [Path(configured)] if configured else []
    candidates += [REPOSITORY / 'build-native' / 'solve', REPOSITORY / 'src' / 'hatchet' / 'solve']
    for candidate in candidates:
        if candidate.is_file() and os.access(candidate, os.X_OK):
            result = subprocess.run([str(candidate), '-h'], text=True, capture_output=True)
            if '--cmax-exempt' in result.stdout:
                return candidate
    pytest.skip('build the native solver with --cmax-exempt support or set HATCHET_TEST_CPP_SOLVER')


def _write_native_inputs(tmp_path):
    """Cluster 1 is the clonal diploid cluster; cluster 2 has the tumor state (9, 1) in a 90%-pure sample.

    Fractional copy numbers are 2 and 0.2 + 0.9 * 10 = 9.2, so RD is proportional to (2, 9.2) and the BAF of cluster 2
    is 1 / 9.2.
    """
    prefix = tmp_path / 'native-input'
    baf = 1 / 9.2
    prefix.with_suffix('.seg').write_text(
        '#ID\tSAMPLE\t#BINS\tRD\t#SNPS\tCOV\tALPHA\tBETA\tBAF\n'
        '1\tTumor\t1\t0.2\t20\t30\t10\t10\t0.5\n'
        f'2\tTumor\t1\t0.92\t20\t30\t2\t18\t{baf}\n'
    )
    prefix.with_suffix('.bbc').write_text(
        '#CHR\tSTART\tEND\tSAMPLE\tRD\t#SNPS\tCOV\tALPHA\tBETA\tBAF\tCLUSTER\n'
        'chr1\t0\t100\tTumor\t0.2\t20\t30\t10\t10\t0.5\t1\n'
        f'chr1\t100\t200\tTumor\t0.92\t20\t30\t2\t18\t{baf}\t2\n'
    )
    return prefix


def _native_command(solver, prefix, tmp_path, *extra, mode=1):
    return [
        str(solver),
        str(prefix),
        '-n', '2', '-c', '1:1:1', '-e', '6', '-j', '1', '-p', '2', '-i', '2', '-u', '0.1',
        '-s', '30', '-r', '7', '-M', str(mode), '-v', '0',
        '-o', str(tmp_path / f'native-out-m{mode}'),
        *extra,
    ]  # fmt: skip


@pytest.mark.parametrize(
    ('extra', 'message'),
    [
        (['--cmax-exempt', '99'], 'cmax exempt cluster with ID 99 has not been found'),
        (['--focalmax', '20'], '--focalmax requires clusters exempt with --cmax-exempt'),
        (['--cmax-exempt', ','], 'No cluster IDs were given to --cmax-exempt'),
        (['--cmax-exempt', '2', '--focalmax', '-3'], '--focalmax must be a non-negative integer'),
        (['--cmax-exempt', '2', '--cmax-exempt', '1'], 'Multiple --cmax-exempt arguments found'),
    ],
)
def test_native_solver_rejects_invalid_cmax_exemptions_before_solving(tmp_path, native_solver, extra, message):
    prefix = _write_native_inputs(tmp_path)

    result = subprocess.run(_native_command(native_solver, prefix, tmp_path, *extra), text=True, capture_output=True)

    assert result.returncode != 0
    assert message in result.stderr + result.stdout


@pytest.mark.parametrize('mode', (0, 1, 2), ids=('cd-plus-ilp', 'ilp', 'cd'))
@pytest.mark.parametrize(
    ('extra', 'total'),
    [([], 6), (['--cmax-exempt', '2'], 10), (['--cmax-exempt', '2', '--focalmax', '8'], 8)],
    ids=('global-bound', 'data-derived', 'focal-8'),
)
def test_native_solver_lets_only_exempt_cluster_exceed_the_global_bound(tmp_path, native_solver, mode, extra, total):
    if not solver_available('cpp'):
        pytest.skip('GRB_LICENSE_FILE is not set; load the Gurobi module to run native solves')
    prefix = _write_native_inputs(tmp_path)

    subprocess.run(_native_command(native_solver, prefix, tmp_path, *extra, mode=mode), check=True)

    bbc = pd.read_table(tmp_path / f'native-out-m{mode}.bbc.ucn.tsv')
    cluster2 = bbc[bbc['CLUSTER'] == 2].iloc[0]
    assert sum(int(value) for value in cluster2['cn_clone1'].split('|')) == total
    cluster1 = bbc[bbc['CLUSTER'] == 1].iloc[0]
    assert cluster1['cn_clone1'] == '1|1'


def test_documentation_and_ini_cover_cmax_exempt():
    documentation = (REPOSITORY / 'docs' / 'source' / 'doc_compute_cn.md').read_text()
    for term in ('`--cmax-exempt`', '`--focalmax`', '`cmaxexempt`', '`focalmax`'):
        assert term in documentation
    for ini in (REPOSITORY / 'src' / 'hatchet' / 'hatchet.ini', REPOSITORY / 'script' / 'hatchet.ini'):
        text = ini.read_text()
        assert 'cmaxexempt =' in text
        assert 'focalmax =' in text
