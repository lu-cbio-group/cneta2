# `cnetml`

`cnetml` builds phylogenetic trees from copy-number profiles by maximum
likelihood, jointly inferring tree topology, node ages, and mutation rates
from (optionally longitudinal) samples of a single patient.

:::{thumbnail} /_static/briefing.jpeg
:alt: Overview of the cnetml2 workflow, from longitudinal sampling to copy number profiles to multi-scale, variable-rate modelling of tumour evolution
:align: center
:class: centered-figure
:show_caption: true
:title: Longitudinal tumour sampling, copy-number profiles, and a time-scaled phylogeny with branch- and event-specific rates inferred by cnetml2 (illustrative). CN, copy number; CNA, copy-number alteration; Chr, chromosome; Hap, haplotype; T and S, sampling time point and tumour sample; ToTI, time of tumour initiation (the root, the last ancestor with a normal copy number); MRCA, most recent common ancestor of all tumour samples.
:::


## Status
Mature and published — see
[Lu et al., Genome Biology 2023](https://doi.org/10.1186/s13059-023-02983-0).

## Usage
```bash
bin/cnetml [options]
```

`bin/run-cnetml.sh` is the maintained example driver, parameterised by a
`mode` variable at the top of the script.

## Modes (`mode`)
- `0` (default) — Infer the maximum-likelihood tree from input copy
  numbers. Add `-b 1` to bootstrap.
- `1` — Simple comprehensive test on a simulated tree.
- `2` — Compute the likelihood of a given tree and parameters.
- `3` — Optimize branch lengths (and rates) for a given topology. Add
  `-b 1` to bootstrap.
- `4` — Infer marginal and joint ancestral states for a given tree.
  With `-d 3`, `--edge_rate_file` uses a different rate on each branch;
  see [Ancestral states with branch-specific rates](#ancestral-states-with-branch-specific-rates).

Modes 1-3 are mainly used to validate the likelihood computation, per the
original README.

## Options
Grouped by purpose; see `run-cnetml.sh` for the full set with example
values, and the [options reference](../configuration/options.md#cnetml-maximum-likelihood-inference)
for every option with its default and accepted values.

Time constraints
: - `--constrained`/`cons` — optimize under patient-age/tip-timing
    constraints.
  - `--estmu` — estimate mutation rates. Only reliable with informative
    tip-timing, i.e. `cons=1` and non-zero time differences between tips.

Model (`--model`/`-d`)
: - `0` — Mk, deprecated.
  - `1` — bounded total copy number, deprecated.
  - `2` — bounded haplotype-specific copy number.
  - `3` — independent Markov chain, recommended for data with
    chromosome gain/loss and WGD. Differs from the model typically used
    to *simulate* such data in `cnets` (usually model 2). Model 2 can
    also be used for reconstruction, but assumes a strict event order:
    WGD, then chromosomal gain/loss, then duplication/deletion.

  Branch-specific rates (`--bsr_mode` 1-3, with `mode` 3) need model 3:
  only its likelihood reads per-branch rates. With any other model
  `cnetml` stops with an error rather than silently fitting one rate.

Independent Markov chain dimensions (model 3 only)
: - `max_wgd` — default 1. If a sample looks like it has more WGDs
    (mean copy number above 6, or a count in `--meta_file`), cnetml
    stops and asks for a larger value. cnets can simulate two WGDs in
    one sample. Values above 1 are only checked to run, not validated.
    With `--cn_type 0` or `3`, which do not model WGD, cnetml prints a
    warning if any sample looks like it has a WGD.
  - `max_chr_change` — usually 1, higher only if some chromosomes
    undergo more than one gain/loss event.
  - `max_site_change` — often >1, since site-level CNAs frequently
    overlap, e.g. with no WGD/chromosome events and a maximum copy
    number of 5, use `max_site_change = 3`.
  - `m_max` — maximum segment copies before chromosome-level events.

  Setting these too low gives an incorrect likelihood; too high slows
  computation. Use
  `Rscript util/check_site_pattern.R -c sim1-cn.txt -t sim1-patterns.txt`
  to help pick values for real data.

Shift-edge search (`--bsr_mode 3`, with `mode` 3)
: - `rlc_search_method` — `0` exhaustive (every subset of the candidate
    branches, small trees only), `1` stepwise (default), `2` genetic
    algorithm.
  - `rlc_criterion` — `0` AIC (default) or `1` BIC decides which set of
    shift edges is kept.
  - `estimate_bsr0_first` — `0` (default) fits the trunk's own rates
    jointly with the multipliers; `1` calibrates them first and holds
    them fixed.

  AIC and BIC count the parameters the shift edges add, K times the
  number of rate types; the node ages and reference rates fitted in
  every candidate add the same constant to each and are left out. The
  AICc in the log counts every fitted parameter and is for information
  only. BIC's sample size is the number of sites in the likelihood. The
  invariant sites are always in it. With `is_bin 0`: with `incl_all 1`
  each is a site of its own; with `incl_all 0` the likelihood of one
  all-normal site is multiplied by their number (the bias correction).
  `correct_bias` follows `incl_all` (0 with `incl_all 1`, 1 with
  `incl_all 0`); a `--correct_bias 0` given with `incl_all 0` is
  overridden with a note, since it would drop the invariant sites. With
  `is_bin 1` (the default) every segment is listed, runs of normal bins
  included, so the sample size is the number of segments and
  `correct_bias` is 0. With `-d 3 --cn_type 1` there is no site-level
  likelihood, so the sample size is the number of chromosomes scored by
  the chromosome-level term, whatever `is_bin` says. The WGD term stays
  in the likelihood but does not add to the sample size, since WGD is
  inferred from the same copy-number profiles. The search prints these
  counts at its start.

Tree search (`tree_search`)
: - `0` — genetic algorithm. Slow, deprecated.
  - `1` — heuristic/hill-climbing. For at least 5 samples.
  - `2` — exhaustive. Efficient for up to 7 samples.

Optimiser (`--optim 1`, L-BFGS-B, the default)
: - `tolerance` — stop when the projected gradient is below this value
    (default 0.01).
  - `factr` — stop when an iteration reduces the negative log-likelihood
    by less than `factr` times the machine precision, relative to its
    value (default 1e7, about 2e-9). Smaller is stricter and slower.
  - `max_restarts` — after a stop on that relative-reduction test, restart
    from the stopping point up to this many times (default 2); a restart
    that gains less than `loglh_epsilon` ends them.
  - `miter` — maximum iterations per fit (default 2000).

  The optimiser works on the logarithm of every rate, multiplier, branch
  length and root age, and on the node-age ratios as they are, so one step
  and one tolerance mean the same relative change for every parameter.
  With `--constrained 1` the root age is at least `scale_tobs` times the
  largest sampling-time difference plus 0.001 per sample (the normal one
  included), and higher where
  the tree needs an older root to keep every branch at least 0.001 long.
  The gradient is taken by central differences. At the end of a run
  `cnetml` prints how many fits stopped on which test; `--verbose 1` adds
  one line per fit.

  With the defaults a fit can stop a few hundredths of a log-likelihood
  unit short of its optimum. For final runs, `--tolerance 1e-3 --factr
  1e5` brings that down to the print precision at about twice the run
  time again.

Mutation types (`cn_type`)
: - `0` — segment only.
  - `1` — chromosome+WGD.
  - `2` — segment+WGD.
  - `3` — segment+chromosome.
  - `4` — all.

  Which rate categories to estimate. This flag is specific to
  `cnetml`/`cnetmcmc` — `cnets` has no `cn_type` selector; it turns
  event types on/off by zeroing the corresponding rate flag instead
  (see [`cnets` options](cnets.md#options)).

  With model 3 and absolute copy numbers, `cn_type 0` measures site
  changes from two copies (1/1), with no WGD or chromosome adjustment.
  `cn_type 1` uses the
  chromosome-level estimate and warns if copy numbers vary within a
  chromosome. Every chromosome in the input is represented: with
  `is_bin 0` all input sites are retained, and with `is_bin 1` a
  chromosome whose bins are all normal is one segment. `cn_type 2` measures site changes
  from the baseline implied by WGD, without a chromosome adjustment.
  `cn_type 3` uses a diploid baseline for chromosome and site changes.
  The diagnostic can still report evidence of WGD with `cn_type 0` or `3`.

  With model 3, `is_bin 0` and `incl_all 0`, a site that is normal in
  every sample is still listed if it has a site-level change once the
  chromosome-level change is split off (normal copy numbers on a gained
  chromosome), and with `cn_type` 3 or 4, when the data have
  chromosome-level changes, one site is listed for a chromosome with no
  other site, for its chromosome-level term. When the likelihood has
  site-level terms, modes 0 to 3 score the remaining invariant sites as
  all-normal sites, so `incl_all 0` and `1` give the same likelihood.
  Mode 4 leaves them out (see below). The log says how many sites are
  listed and what happens to the rest.

## Inputs
Required
: A copy-number file (`*-cn.txt.gz` or `*-haplotype-cn.txt.gz`), space
  separated, **no header row**: `sample_ID chr_ID site_ID CN` (4 columns)
  for total copy number, or `sample_ID chr_ID site_ID cnA cnB` (5 columns)
  for haplotype-specific.
  `sample_ID` must be ordered from 1 to the number of patient samples.

Optional
: A sample-timing file (`*-rel-times.txt`); a directory of initial trees
  for tree search (recommended for large trees, to avoid local optima).

See [File formats](../file-formats/index.md) for full column definitions.

:::{warning}
"Please ensure the input file exists and its name is correct, or else
there may be an error of 'Segmentation fault (core dumped)'" — from the
original README.
:::

## Outputs
:::{warning}
The original README (and earlier versions of this page) described these
as `*-tree.txt` / `*-tree.nex` / `*-tree.nmut.nex`. That's not what the
code does: there is no hardcoded `-tree` suffix. All of the files below
are `<ofile>` plus a fixed extension, where `<ofile>` is whatever you
pass to `-o`/`--ofile` (default `maxL-tree.txt`; `run-cnetml.sh` sets it
to `MaxL-<suffix>.txt`). See [File formats](../file-formats/index.md)
for the verified naming.
:::

`<ofile>` / `<ofile>.nex` (reconstructed tree, calendar-time branch
lengths), `<ofile>.nmut.nex` (branch lengths in mutation counts),
`<ofile>.summary.txt` (run metadata: mode, model, `bsr_mode`, likelihood,
mutation-rate estimates), `<ofile>.edge_rates.txt` (per-branch rate and
expected/observed mutation-count breakdown — only meaningful with
`bsr_mode > 0`), `*-segs.txt` (postprocessed copy-number matrix, written
when reading the input file, named by `--seg_file`).

Ancestral-state mode (`mode=4`) additionally writes `<ofile>.mrca.cn` /
`<ofile>.joint.cn` and `<ofile>.mrca.state` / `<ofile>.joint.state` for
models 0-2. Model 3 (independent Markov chains) splits the MRCA state
file by event type instead — `<ofile>.mrca.seg.state` /
`.mrca.chr.state` / `.mrca.wgd.state` — while the joint state file stays
a single `<ofile>.joint.state`. Its `.cn` files also give the WGD,
chromosome-level and site-level changes behind each copy number, and
`.mrca.cn` the probability of the reported copy number. See
[File formats](../file-formats/index.md) for column definitions.

## Ancestral states with branch-specific rates
By default, mode 4 uses the same rates (`--dup_rate`, `--del_rate`, …) on
every branch. If the rates were estimated per branch (`--bsr_mode 1`, `2`
or `3` in mode 3), the reconstruction can use those rates instead. This
takes two runs:

```bash
# 1. Estimate per-branch rates on the tree.
#    Writes the fitted tree <ofile> and <ofile>.edge_rates.txt.
bin/cnetml --mode 3 -d 3 --bsr_mode 3 --optim 1 --estmu 0 \
    --tree_file input-tree.txt -o fit.txt [data options]

# 2. Reconstruct ancestral states with those rates.
bin/cnetml --mode 4 -d 3 --tree_file fit.txt \
    --edge_rate_file fit.txt.edge_rates.txt -o asr [data options]
```

In step 2, give the tree written by step 1, not the input tree. Step 1
re-estimates the branch lengths, and the rate table records the lengths it
was fitted with. For simulated data, the true tree (`*-tree.txt`) and the
true rates (`*-edge_rates.txt`) from `cnets` can also be used together.

`--edge_rate_file`
: - Only with `--mode 4` and `-d 3`. Any other combination stops with an
    error, because only the independent Markov chain model reads per-branch
    rates.
  - Reads the `.edge_rates.txt` written by `cnetml` or the
    `-edge_rates.txt` written by `cnets`. Columns are found by name:
    `start`, `end`, `length`, `dup_rate`, `del_rate`, `chr_gain_rate`,
    `chr_loss_rate` and `wgd_rate`. Other columns are ignored.
  - Each row is matched to a branch by its start and end node. cnetml stops
    if a branch is missing or repeated, a node pair is not in the tree, a
    rate is negative or not a number, or a `length` differs from the
    tree's branch length. The length check catches a rate table paired
    with the wrong tree. It cannot catch a table fitted to a different
    dataset on the same tree, so keep the tree and the rate table from the
    same run.
  - If the data contain an event type whose rate is zero on every branch
    of the table, cnetml prints a warning and continues. That chain then
    cannot change along any branch.
  - When a rate table is given, the global rate options (`--dup_rate`,
    `--del_rate`, …) do not affect the reconstruction.

The log likelihood that mode 4 prints is computed without the
acquisition-bias correction, over the sites that were read, with no
separate term for invariant sites. With `--incl_all 0` the sites read are
the variable ones and, under model 3, the normal sites listed again (see
`cn_type` above); mode 4 reconstructs on those retained sites alone and
leaves the other invariant sites out. The log likelihood
equals the one from step 1 only when both steps ran with `--incl_all 1`.

## Examples
```bash
bin/run-cnetml.sh
```

See [Quick start](../quickstart/index.md) for how this chains onto
`cnets`' output.
