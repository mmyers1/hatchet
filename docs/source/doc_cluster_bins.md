# cluster-bins

This step globally clusters genomic bins along the entire genome and jointly across tumor samples.
`cluster-bins` clusters bins while also taking into account their locations on the genome to preferentially form clusters that correspond to contiguous genomic segments on chromosome arms.
The input/output files for `cluster-bins` are exactly the same as those for `cluster-bins-gmm`.

## Input

`cluster-bins` takes in input a tab-separated file with the following fields.

| Field | Description |
|-------|-------------|
| `CHR` | Name of a chromosome |
| `START` | Starting genomic position of a genomic bin in `CHR` |
| `END` | Ending genomic position of a genomic bin in `CHR` |
| `SAMPLE` | Name of a tumor sample |
| `RD` | RDR of the bin in `SAMPLE` |
| `#SNPS` | Number of SNPs present in the bin in `SAMPLE` |
| `COV` | Average coverage in the bin in `SAMPLE` |
| `ALPHA` | Alpha parameter related to the binomial model of BAF for the bin in `SAMPLE`, typically total number of reads from A allele |
| `BETA` | Beta parameter related to the binomial model of BAF for the bin in `SAMPLE`, typically total number of reads from B allele |
| `BAF` | BAF of the bin in `SAMPLE` |

The fields `#SNPS`, `COV`, `ALPHA`, and `BETA` are currently deprecated and their values are ignored.

### RemixT input

Instead of a BB file, `cluster-bins` can read RemixT segment tables with `--remixt DIR`. Omit the BB file argument when
using it. `DIR` holds one RemixT `.h5` file per tumor sample, and the file stem is the sample name. From each file
only the `cn` table is read. All files must share one segmentation, as they do in a multi-sample RemixT run. Reading
`.h5` files requires PyTables (`conda install -c conda-forge pytables`, or `pip install "hatchet[remixt]"`).

```
hatchet cluster-bins --remixt remixt_results/ -o bbc/bulk.seg -O bbc/bulk.bbc
```

Each RemixT segment becomes one bin, with these fields:

| Field | Computed from the RemixT `cn` table |
|-------|-------------|
| `ALPHA` | `allele_b_readcount` |
| `BETA` | `allele_a_readcount` |
| `BAF` | `ALPHA / (ALPHA + BETA)`, i.e. `allele_b_readcount / (allele_a_readcount + allele_b_readcount)` |
| `RD` | `total_depth / D`, where `D = Σ total_depth·length / Σ length` over the sample's kept autosomal segments, so the length-weighted mean of `RD` over kept autosomes is 1. RemixT defines `total_depth = readcount / length`, with `length` the GC- and mappability-corrected effective length, and models `total_depth` as `Σ_m h_m·C_m` over clones; dividing by `D` therefore gives fractional copy number over mean copy number, as in HATCHet's RDR. Like `combine-counts`, the normalization excludes X and Y (it falls back to all kept segments if no autosome is kept) |
| `#SNPS` | `num_hap_blocks` (RemixT does not report SNP counts) |
| `COV` | `(allele_a_readcount + allele_b_readcount) / num_hap_blocks` |

If a segment's mean BAF across samples is above 0.5, `ALPHA` and `BETA` are swapped and `BAF` becomes `1 - BAF` in
every sample. This is the same convention `combine-counts` uses.

A segment is dropped from every sample if, in any sample, it has no allelic reads or a non-finite or non-positive
`total_depth` (RemixT writes `inf` or `NaN` where the effective length is 0).
It is also dropped if RemixT excluded it from its likelihood (`total_likelihood_mask` or `allele_likelihood_mask` is 0),
unless `--remixt_keep_masked` is set.

RemixT segments have many small gaps at assembly gaps. A new HMM sequence starts only where consecutive kept segments
are at least `--remixt_min_gap` bp apart (default 1 Mb), which splits chromosomes at centromeres and large
heterochromatin blocks. `--allow_gaps` is ignored with `--remixt`.

| Name | Description | Default |
|------|-------------|---------|
| `--remixt` | Directory of RemixT `.h5` files to use instead of a BB file | none |
| `--remixt_keep_masked` | Keep segments that RemixT masked from its likelihood | `False` |
| `--remixt_min_gap` | Smallest gap (bp) between segments that starts a new HMM sequence | `1000000` |

## Output

`cluster-bins` produces two tab-separated files:

1. A file of clustered genomic bins, specified by the flag `-O`, `--outbins`. The tab separated file has the same fields as the input plus a last field `CLUSTER` which specifies the name of the corresponding cluster.

2. A file of clustered genomic bins, specified by the flag `-o`, `--outsegments`. The tab separated file has the following fields.

| Field | Description |
|-------|-------------|
| `ID` | The name of a cluster |
| `SAMPLE` | The name of a sample |
| `#BINS` | The number of bins included in `ID` |
| `RD` | The RDR of the cluster `ID` in `SAMPLE` |
| `#SNPS` | The total number of SNPs in the cluster `ID` |
| `COV` | The average coverage in the cluster `ID` |
| `ALPHA` | The alpha parameter of the binomial model for the BAF of the cluster `ID` |
| `BETA` | The beta parameter of the binomial model for the BAF of the cluster `ID` |
| `BAF` | The BAF of the cluster `ID` in `SAMPLE` |


## Main parameters

1. `cluster-bins` has a parameter `-d`, `--diploidbaf` that specifies the maximum expected shift from 0.5 the BAF of a balanced cluster (i.e., diploid with copy-number state (1, 1) or tetraploid with copy-number state (2, 2)). This threshold is used to correct bias in the BAF of these balanced clusters.
The default value of this parameter (0.1) is often sufficient, but the most appropriate value will vary depending on noise and coverage. In general, this value should be set to include only those clusters that are closest to 0.5 -- for example, if some clusters have centroids near 0.47 and others have centroids near 0.42, this parameter should be set to 0.035 or 0.04.
To determine the best setting for this value, please check the plots produced by `plot-bins` and the centroid values described  `bbc/bulk.seg` (output from this command).

2. By default, `cluster-bins` takes as input a minimum number of clusters (`--minK`, default `2`) and maximum number of clusters (`--maxK`, default `30`), and chooses the number `K` of clusters in this closed interval that maximizes the silhoutette score. Users can also specify an exact number of clusters (`--exactK`) to infer, which skips the model selection step.

3. Other options are available to change aspects of the Gaussian Hidden Markov model (GHMM) that is used by `cluster-bins`:

| Name | Description | Usage | Default |
|------|-------------|-------|---------|
| `--tau` | Off-diagonal value for initializing transition matrix | must be `<= 1/(K-1)` | `1e-6` |
| `-t`, `--transmat` | Type of transition matrix to infer | `fixed` (to off-diagonal = tau), `diag` (all diagonal elements are equal, all off-diagonal elements are equal) or `full` (freely varying) | `diag` |
| `-c`, `--covar` | Type of covariance matrix to infer | options described in [hmmlearn documentation](https://hmmlearn.readthedocs.io/en/latest/api.html#hmmlearn.hmm.GaussianHMM) | `diag` |
| `-x`, `--decoding` | Decoding algorithm to use to infer final estimates of states | `map` for MAP inference, `viterbi` for Viterbi algorithm | `map` |

Particularly, `tau` controls the balance between global information (RDR and BAf across samples) and local information (assigning adjacent bins to the same cluster): smaller values of `tau` put more weight on *local* information, and larger values of `tau` put more weight on *global* information. It may be appropriate to reduce `tau` by several orders of magnitude for noisier or lower-coverage datasets.

## Optional parameters

| Name | Description | Usage | Default |
|------|-------------|-------|---------|
| `-R`, `--restarts` | Number of restarts (initializations) | For each K, the HMM is initialized randomly this many times and the solution with the highest log-likelihood is kept | 10 |
