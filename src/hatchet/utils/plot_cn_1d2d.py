import os
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.colors as mcolors
from matplotlib import collections
from matplotlib.patches import Rectangle

from hatchet.utils.ArgParsing import parse_plot_cn_1d2d_args
from hatchet.utils.Supporting import log, logArgs, error
from hatchet.utils.genome_layout import chromosome_layout, find_centromeres, load_centromeres

plt.rcParams['savefig.dpi'] = 300
plt.style.use('ggplot')
sns.set_style('whitegrid')

MAX_CLONES = 20


def main(args=None):
    log('# Checking and parsing input arguments\n')
    args = parse_plot_cn_1d2d_args(args)
    logArgs(args, 80)

    ### THESE VARIABLES ARE CURRENTLY DUMMIES ###
    # Consider exposing these as command-line arguments in the future
    title = None
    resample_balanced = False

    generate_1D2D_plots(
        bbc=pd.read_table(args['input']),
        fcn_lim=(args['minfcn'], args['maxfcn']),
        baf_lim=(args['minbaf'], args['maxbaf']),
        by_sample=args['bysample'],
        outdir=args['outdir'],
        # dummy variables
        title=title,
        show_centromeres=args['centromeres'],
        resample_balanced=resample_balanced,
        ref_version=args['refversion'],
        centromere_tolerance=args['centromere_tolerance'],
    )


def generate_1D2D_plots(
    bbc,
    fcn_lim=None,
    baf_lim=None,
    title=None,
    show_centromeres=False,
    by_sample=False,
    outdir=None,
    resample_balanced=False,
    ref_version='hg19',
    centromere_tolerance=1000000,
):

    if '#CHR' not in bbc:
        # throw HATCHet error
        raise ValueError('Input table is malformed (missing #CHR column)')

    # Prepend 'chr' to #CHR column if not already present
    using_chr = [str(a).startswith('chr') for a in bbc['#CHR'].unique()]
    if any(using_chr):
        if not all(using_chr):
            raise ValueError(error("Some chromosomes use 'chr' notation while others do not."))
        use_chr = True
    else:
        use_chr = False
    if not use_chr:
        bbc = bbc.copy()
        bbc['#CHR'] = 'chr' + bbc['#CHR'].astype('str')

    layout = chromosome_layout(bbc)

    n_clones = max([i for i in range(MAX_CLONES) if f'cn_clone{i}' in bbc.columns])
    _, mapping = reindex([k for k, _ in bbc.groupby([f'cn_clone{i + 1}' for i in range(n_clones)])])

    if show_centromeres:
        # shade the largest gap between bins that overlaps each chromosome's reference centromere
        chr2centro = find_centromeres(bbc, load_centromeres(ref_version), tolerance=centromere_tolerance)
        unmatched = [c for c in layout[0] if c not in chr2centro]
        if unmatched:
            log(
                msg=f'No gap within {centromere_tolerance} bp of the {ref_version} centromere (not shaded): '
                f'{", ".join(unmatched)}\n',
                level='WARN',
            )
    else:
        chr2centro = {}

    if resample_balanced:
        # Reflect BAF about 0.5 w.p. 0.5 for clusters where all clones are balanced
        bbc = bbc.copy()
        pt = pd.concat(
            [bbc[f'cn_clone{i}'].str.split('|', expand=True) for i in range(1, n_clones + 1)],
            axis=1,
        )

        balanced_indices = pt[0].to_numpy() == pt[1].to_numpy()

        if n_clones > 1:
            balanced_indices = balanced_indices.all(axis=1)

            np.random.seed(0)
            flips = np.random.randint(2, size=np.count_nonzero(balanced_indices))
            bbc.loc[balanced_indices, 'BAF'] = np.choose(
                flips,
                [
                    bbc.loc[balanced_indices, 'BAF'],
                    1 - bbc.loc[balanced_indices, 'BAF'],
                ],
            )

    log('Plotting copy-number states in 2D\n', level='INFO')
    if by_sample:
        plot_clusters(
            bbc,
            mapping,
            xlim=baf_lim,
            ylim=fcn_lim,
            dpi=300,
            save_samples=True,
            save_prefix=os.path.join(outdir, '2D'),
        )
    else:
        plot_clusters(
            bbc,
            mapping,
            xlim=baf_lim,
            ylim=fcn_lim,
            dpi=300,
            fname=os.path.join(outdir, '2D-plot.png'),
        )

    log('Plotting copy-number segments in 1D along the genome\n', level='INFO')
    if by_sample:
        plot_genome(
            bbc,
            mapping,
            layout,
            chr2centro,
            show_centromeres=show_centromeres,
            baf_ylim=baf_lim,
            fcn_ylim=fcn_lim,
            save_samples=True,
            save_prefix=os.path.join(outdir, '1D'),
        )
    else:
        plot_genome(
            bbc,
            mapping,
            layout,
            chr2centro,
            show_centromeres=show_centromeres,
            baf_ylim=baf_lim,
            fcn_ylim=fcn_lim,
            fname=os.path.join(outdir, '1D-plot.png'),
        )

    log('Done\n', level='INFO')


def limits_valid(lim):
    return lim is not None and len(lim) == 2 and lim[0] is not None and lim[1] is not None


def recompose_state(l):
    """
    Read copy-number state vector from list of allele-specific values
    """
    r = []
    for i in range(int(len(l) / 2)):
        r.append((int(l[i * 2]), int(l[i * 2 + 1])))
    return tuple(r)


str2cn = lambda x: tuple([int(a) for a in x.split('|')])
cn2totals = lambda x: tuple(sum(a) for a in x)
str2state = lambda cn: tuple([int(a) for a in cn.split('|')])


def reindex(labels):
    """
    Given a list of labels, reindex them as integers from 1 to n_labels
    Labels are in nonincreasing order of prevalence
    """
    old2new = {}
    j = 1
    for i, _ in Counter(labels).most_common():
        old2new[i] = j
        j += 1
    old2newf = lambda x: old2new[x]

    return [old2newf(a) for a in labels], old2new


def cn2total(s):
    tkns = s.split('|')
    assert len(tkns) == 2
    return int(tkns[0]) + int(tkns[1])


def compute_gamma(bbc):
    """
    Scale factor gamma such that fractional copy number ~= gamma * RD for one sample's bins.

    fcn_b = sum_i u_i * (A_ib + B_ib) over the normal and all tumor clones. gamma is mean(fcn_b / RD_b) over bins with
    RD > 0 in which every clone present in the sample (u_i > 0, after rounding to 6 decimals) has the same balanced
    state s. Candidate states s in {1|1, 2|2, 3|3, 4|4} are tried in decreasing prevalence in the sample's largest
    clone. Clones absent from the sample are ignored because they do not contribute to fcn_b. If no candidate has
    any such bin, all bins with RD > 0 are used.
    """
    bbc = bbc.reset_index(drop=True)
    n_clones = int((len(bbc.columns) - 13) / 2)
    fcn = sum([bbc.iloc[:, 11 + 2 * i].map(cn2total) * bbc.iloc[:, 12 + 2 * i] for i in range(n_clones + 1)])
    u = np.array([bbc['u_clone{}'.format(i + 1)][0] for i in range(n_clones)]).round(6)
    present = [j for j in range(n_clones) if u[j] > 0]
    largest_clone = np.argmax(u)
    dominant_cns = Counter(bbc['cn_clone{}'.format(largest_clone + 1)])
    balanced_options = sorted(['1|1', '2|2', '3|3', '4|4'], key=lambda x: dominant_cns[x], reverse=True)

    rd_positive = bbc['RD'] > 0
    for state in balanced_options:
        mask = rd_positive.copy()
        for j in present:
            mask &= bbc['cn_clone{}'.format(j + 1)] == state
        if mask.any():
            break
    else:
        mask = rd_positive
        log(
            msg=f'Sample {bbc["SAMPLE"][0]}: no bin has one balanced state shared by all clones present in the sample; '
            f'estimating the RD-to-copy-number scale from all {int(mask.sum())} bins with RD > 0\n',
            level='WARN',
        )

    return n_clones, np.mean(fcn[mask] / bbc['RD'][mask])


def cn2evs(cns, props):
    assert len(cns) == len(props)
    A = np.array([x[0] for x in cns])
    B = np.array([x[1] for x in cns])

    return np.sum((A + B) * props), np.sum(B * props) / np.sum((A + B) * props)


def plot_genome(
    big_bbc,
    mapping,
    layout,
    chr2centro,
    chromosomes=None,
    dpi=400,
    figsize=(8, 5),
    fname=None,
    show_centromeres=False,
    fcn_ylim=None,
    baf_ylim=None,
    save_samples=False,
    save_prefix=None,
):
    """
    layout is the (chromosomes, offsets, chr_ends) tuple returned by genome_layout.chromosome_layout.
    chromosomes optionally restricts which chromosomes are drawn (default: all chromosomes in layout).
    """
    layout_chromosomes, chr_offsets, chr_ends = layout
    if chromosomes is None:
        chromosomes = layout_chromosomes

    if save_samples:
        if save_prefix is None:
            raise ValueError(
                'If save_samples=True, 1D plotting requires filename prefix in [save_prefix] but found [None].'
            )

    big_bbc = big_bbc.copy()
    np.random.seed(0)

    colors1 = plt.cm.tab20b(np.arange(20))
    colors2 = plt.cm.tab20c(np.arange(20))

    # combine them and build a new colormap
    colors = np.vstack((colors1, colors2))
    cmap = mcolors.LinearSegmentedColormap.from_list('my_colormap', colors)

    samples = big_bbc.SAMPLE.unique()

    if save_samples:
        fig, axes = plt.subplots(2, dpi=dpi, figsize=figsize)
    else:
        fig, axes = plt.subplots(
            2 * len(samples),
            dpi=dpi,
            figsize=(figsize[0], int(len(samples) * figsize[1])),
        )

    n_states = len(mapping)
    mapping = mapping.copy()

    n_bins = len(big_bbc) / len(samples)

    # markersize decreases from 4 at 1-500 bins to 1 at >1500 bins
    markersize = int(max(1, 4 - np.floor(n_bins / 500)))

    if n_states <= 20:
        cmap = plt.get_cmap('tab20')
        mapping = {k: v % 20 for k, v in mapping.items()}

    else:
        colors1 = plt.cm.tab20b(np.arange(20))
        colors2 = plt.cm.tab20c(np.arange(20))

        # combine them and build a new colormap
        colors = np.vstack((colors1, colors2))
        cmap = mcolors.LinearSegmentedColormap.from_list('my_colormap', colors)
        mapping = {k: v % 40 / n_states for k, v in mapping.items()}

    for idx, sample in enumerate(samples):
        if save_samples:
            # Ignore the sample index and write on first 2 axes
            idx = 0

        bbc_ = big_bbc[big_bbc.SAMPLE == sample]
        bbc_ = bbc_.reset_index(drop=True)

        n_clones = max([i for i in range(MAX_CLONES) if f'cn_clone{i}' in bbc_.columns])
        props = np.array([bbc_.iloc[0, 2 * i + 12] for i in range(n_clones + 1)]).round(6)
        n_clones2, gamma = compute_gamma(bbc_)
        assert n_clones2 == n_clones

        # fig, axes = plt.subplots(2, 1, dpi = dpi, figsize = figsize)

        if limits_valid(fcn_ylim):
            minFCN, maxFCN = fcn_ylim
        else:
            minFCN = np.min(bbc_.RD * gamma)
            maxFCN = np.max(bbc_.RD * gamma)

        if limits_valid(baf_ylim):
            minBAF, maxBAF = baf_ylim
        else:
            minBAF = np.min(bbc_.BAF)
            maxBAF = np.max(bbc_.BAF)

        chrkey = 'CHR' if 'CHR' in bbc_.columns else '#CHR'

        for chromosome in chromosomes:
            bbc = bbc_[bbc_[chrkey] == chromosome]
            chr_start = chr_offsets[chromosome]

            flag = bbc['#CHR'] == chromosome
            bbc = bbc[flag]

            midpoint = np.mean(np.array([bbc.START, bbc.END]), axis=0) + chr_start

            # Add black bars indicating expected values for CN states
            fcn_lines = []
            baf_lines = []
            colors = []
            for _, r in bbc.iterrows():
                x0 = r.START + chr_start
                x1 = r.END + chr_start
                state = [(1, 1)] + [str2state(r[f'cn_clone{i + 1}']) for i in range(n_clones)]
                y_fcn, y_baf = cn2evs(state, props)
                fcn_lines.append([(x0, y_fcn), (x1, y_fcn)])
                baf_lines.append([(x0, y_baf), (x1, y_baf)])

                colors.append((0, 0, 0, 1))

            lc_fcn = collections.LineCollection(fcn_lines, linewidth=2, colors=colors)
            axes[idx * 2 + 0].add_collection(lc_fcn)
            lc_baf = collections.LineCollection(baf_lines, linewidth=2, colors=colors)
            axes[idx * 2 + 1].add_collection(lc_baf)

            if show_centromeres:
                if chromosome in chr2centro:
                    centro = chr2centro[chromosome]
                    axes[idx * 2 + 0].add_patch(
                        Rectangle(
                            (centro[0] + chr_start, minFCN - 0.1),
                            centro[1] - centro[0],
                            maxFCN - minFCN + 0.2,
                            linewidth=0,
                            color=(0, 0, 0, 0.4),
                        )
                    )
                    axes[idx * 2 + 1].add_patch(
                        Rectangle(
                            (centro[0] + chr_start, minBAF - 0.02),
                            centro[1] - centro[0],
                            maxBAF - minBAF + 0.04,
                            linewidth=0,
                            color=(0, 0, 0, 0.4),
                        )
                    )

            if n_clones == 1:
                my_colors = [cmap(mapping[tuple([r])]) for r in bbc.cn_clone1]
            else:
                my_colors = [
                    cmap(mapping[tuple(r)]) for _, r in bbc[[f'cn_clone{i + 1}' for i in range(n_clones)]].iterrows()
                ]

            axes[idx * 2 + 0].scatter(midpoint, bbc.RD * gamma, s=markersize, alpha=1, c=my_colors)
            axes[idx * 2 + 1].scatter(midpoint, bbc.BAF, s=markersize, alpha=1, c=my_colors)

        if show_centromeres:
            axes[idx * 2 + 0].grid(False)
            axes[idx * 2 + 1].grid(False)

        if limits_valid(fcn_ylim):
            axes[idx * 2 + 0].set_ylim(fcn_ylim)
        else:
            axes[idx * 2 + 0].set_ylim([minFCN - 0.1, maxFCN + 0.1])

        axes[idx * 2 + 0].set_xlim([0, chr_ends[-1]])
        axes[idx * 2 + 0].set_ylabel('Fractional copy number')

        if limits_valid(baf_ylim):
            axes[idx * 2 + 1].set_ylim(baf_ylim)
        else:
            axes[idx * 2 + 1].set_ylim([minBAF - 0.02, maxBAF + 0.02])

        axes[idx * 2 + 1].set_xlim([0, chr_ends[-1]])
        axes[idx * 2 + 1].set_ylabel('Mirrored haplotype BAF')

        axes[idx * 2 + 0].vlines(
            chr_ends[1:-1],
            minFCN - 0.1,
            maxFCN + 0.1,
            linewidth=0.5,
            colors='k',
        )
        axes[idx * 2 + 1].vlines(
            chr_ends[1:-1],
            minBAF - 0.02,
            (1 - minBAF) + 0.02,
            linewidth=0.5,
            colors='k',
        )
        axes[idx * 2 + 1].hlines(
            y=0.5,
            xmin=0,
            xmax=chr_ends[-1],
            colors='grey',
            linestyle=':',
            linewidth=1,
        )
        xtick_labels = layout_chromosomes
        xtick_locs = (chr_ends[:-1] + chr_ends[1:]) / 2
        axes[idx * 2 + 0].set_xticks(xtick_locs)
        axes[idx * 2 + 0].set_xticklabels(xtick_labels)
        axes[idx * 2 + 0].tick_params(axis='x', rotation=70)
        axes[idx * 2 + 1].set_xticks(xtick_locs)
        axes[idx * 2 + 1].set_xticklabels(xtick_labels)
        axes[idx * 2 + 1].tick_params(axis='x', rotation=70)

        axes[idx * 2 + 0].title.set_text(f'Sample: {sample}')
        axes[idx * 2 + 1].title.set_text(f'Sample: {sample}')

        axes[idx * 2 + 0].grid(False)
        axes[idx * 2 + 1].grid(False)

        if save_samples:
            plt.tight_layout()
            plt.savefig(f'{save_prefix}_{sample}.png')
            plt.close()
            fig, axes = plt.subplots(2, dpi=dpi, figsize=figsize)

    if not save_samples and fname is not None:
        plt.tight_layout()
        plt.savefig(fname)

    plt.close()


def plot_clusters(
    bbc,
    mapping,
    figsize=(4, 4),
    fname=None,
    dpi=300,
    xlim=None,
    ylim=None,
    save_samples=False,
    save_prefix=None,
    coloring='original',
):
    if save_samples:
        if save_prefix is None:
            raise ValueError(
                'If save_samples=True, 2D plotting requires filename prefix in [save_prefix] but found [None].'
            )

    samples = bbc.SAMPLE.unique()
    if save_samples:
        fig, axs = plt.subplots(figsize=figsize)
    else:
        fig, axs = plt.subplots(len(samples), figsize=(figsize[0], int(len(samples) * figsize[1])))

    n_states = len(mapping)
    mapping = mapping.copy()

    if n_states <= 20:
        cmap = plt.get_cmap('tab20')
        mapping = {k: v % 20 for k, v in mapping.items()}

    else:
        colors1 = plt.cm.tab20b(np.arange(20))
        colors2 = plt.cm.tab20c(np.arange(20))

        # combine them and build a new colormap
        colors = np.vstack((colors1, colors2))
        cmap = mcolors.LinearSegmentedColormap.from_list('my_colormap', colors)

        # incorporate normalization in mapping
        mapping = {k: v % 40 / n_states for k, v in mapping.items()}

    for idx, sample in enumerate(samples):
        my_ax = axs[idx] if len(samples) > 1 and not save_samples else axs

        bbc_ = bbc[bbc.SAMPLE == sample]
        bbc_ = bbc_.reset_index(drop=True)

        n_clones = max([i for i in range(MAX_CLONES) if f'cn_clone{i}' in bbc_.columns])
        props = np.array([bbc_.iloc[0, 2 * i + 12] for i in range(n_clones + 1)]).round(6)
        n_clones2, gamma = compute_gamma(bbc_)
        assert n_clones2 == n_clones, (n_clones2, n_clones)

        if n_clones == 1:
            my_colors = [cmap(mapping[tuple([r])]) for r in bbc_.cn_clone1]
        else:
            my_colors = [
                cmap(mapping[tuple(r)]) for _, r in bbc_[[f'cn_clone{i + 1}' for i in range(n_clones)]].iterrows()
            ]

        if coloring == 'local':
            # not yet implemented
            raise NotImplementedError('This coloring has not yet been implemented')

        elif coloring == 'hybrid':
            my_ax.scatter(bbc_.BAF, bbc_.RD * gamma, c=my_colors, s=1)

            exs = []
            eys = []
            cs = []

            present_clones = np.array([i for i, p in enumerate(props) if p > 0])

            already_written = set()
            for k, _ in bbc_.groupby([f'cn_clone{i + 1}' for i in range(n_clones)]):
                if type(k) == str:
                    # 1-clone case
                    state = [(1, 1), str2state(k)]
                else:
                    state = [(1, 1)] + [str2state(a) for a in k]
                    state = [state[i] for i in present_clones]

                # some states may come up more than once
                # (since they may only be different among clones not present in this sample)
                statekey = '|'.join([str(a) for a in state])
                if statekey in already_written:
                    continue
                else:
                    already_written.add(statekey)

                ey, ex = cn2evs(state, props[present_clones])
                if all([a == state[1] for a in state[1:]]) and len(present_clones) > 2:
                    my_ax.annotate(
                        f'{str(state[1])} ', (ex, ey), fontsize='x-small', fontweight='bold', ha='right', va='center'
                    )
                else:
                    my_ax.annotate(
                        f'{",".join([str(a) for a in state[1:]])} ',
                        (ex, ey),
                        fontsize='x-small',
                        ha='right',
                        va='center',
                    )
                exs.append(ex)
                eys.append(ey)
                cs.append(cmap(mapping[k]))

            my_ax.scatter(exs, eys, s=10, c=cs, edgecolor='k', linewidth=0.8)

            legendstr = []
            for i in present_clones:
                if i == 0:
                    legendstr.append('Normal: {:.3f}'.format(bbc_.u_normal[0]))
                else:
                    legendstr.append('Clone {}: {:.3f}'.format(i, bbc_['u_clone{}'.format(i)][0]))

        else:
            assert coloring == 'original'
            my_ax.scatter(bbc_.BAF, bbc_.RD * gamma, c=my_colors, s=1)

            exs = []
            eys = []
            cs = []
            for k, _ in bbc_.groupby([f'cn_clone{i + 1}' for i in range(n_clones)]):
                if type(k) == str:
                    state = [(1, 1), str2state(k)]
                else:
                    state = [(1, 1)] + [str2state(a) for a in k]
                ey, ex = cn2evs(state, props)
                if all([a == state[1] for a in state[1:]]) and n_clones > 1:
                    my_ax.annotate(
                        f'{str(state[1])} ',
                        (ex, ey),
                        fontsize='x-small',
                        fontweight='bold',
                    )
                else:
                    my_ax.annotate(
                        f'{",".join([str(a) for a in state[1:]])} ',
                        (ex, ey),
                        fontsize='x-small',
                    )
                exs.append(ex)
                eys.append(ey)
                cs.append(cmap(mapping[k]))

            my_ax.scatter(exs, eys, s=10, c=cs, edgecolor='k', linewidth=0.8)

            legendstr = []
            for i in range(n_clones + 1):
                if i == 0:
                    legendstr.append('Normal: {:.3f}'.format(bbc_.u_normal[0]))
                else:
                    legendstr.append('Clone {}: {:.3f}'.format(i, bbc_['u_clone{}'.format(i)][0]))

        handles = [Rectangle((0, 0), 1, 1, fc='white', ec='white', lw=0, alpha=0)]
        my_ax.legend(
            handles,
            ['\n'.join(legendstr)],
            loc='best',
            fontsize='small',
            fancybox=True,
            framealpha=0.7,
            handlelength=0,
            handletextpad=0,
        )

        if len(samples) > 1:
            my_ax.set_title(sample)

        if limits_valid(xlim):
            my_ax.set_xlim(xlim)
        else:
            xmin, xmax = my_ax.get_xlim()

        if limits_valid(ylim):
            my_ax.set_ylim(ylim)
            ymin, ymax = ylim
        else:
            ymin, ymax = my_ax.get_ylim()

        my_ax.vlines(
            ymin=ymin,
            ymax=ymax,
            x=0.5,
            linestyle=':',
            linewidth=1,
            colors='grey',
        )
        my_ax.set_ylim(ymin, ymax)

        my_ax.set_ylabel('Fractional Copy Number')
        if idx == len(samples) - 1 or save_samples:
            my_ax.set_xlabel('Mirrored haplotype BAF')

        if save_samples:
            plt.title(sample)
            plt.tight_layout()
            plt.savefig(f'{save_prefix}_{sample}.png')
            plt.close()
            fig, axs = plt.subplots(figsize=figsize)

    if fname is not None and not save_samples:
        plt.tight_layout()
        plt.savefig(fname)

    plt.close()


if __name__ == '__main__':
    main()
