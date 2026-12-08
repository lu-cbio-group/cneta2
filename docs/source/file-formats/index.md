# File formats

:::{note}
Content below is migrated from the top-level `README.md`, `mcmc.cfg` (now
`config/cnet_mcmc.cfg`),
and example output in `example/`. Please review for accuracy — some
sections flag open questions that need confirming against the current
code.
:::

## Copy-number input

A file containing integer absolute/relative copy numbers for all the patient samples and/or the normal sample (*-cn.txt.gz or *-haplotype-cn.txt.gz).

Either compressed file or uncompressed file is fine. There need to be at least four columns, separated by space, in this file: sample_ID, chr_ID, site_ID, CN. Each column is an integer. Note that there should be __no header names__ in this file.

The sample_ID has to be __ordered from 1 to the number of patient samples__.

The chr_ID and site_ID together determine a unique site along the genome of a sample, ordering from 1 to the largest number (1, 2, 3, ...).

The site_ID can be __consecutive numbers__ from 1 to the total number of sites along the genome, or __consecutive numbers__ from 1 to the total number of sites along each chromosome of the genome.

For __haplotype-specific__ CN, there need to be at least five columns, with the last two being cnA, cnB.

If the total CN is larger than the specified maximum CN allowed by the program, the total CN will be automatically decreased to the maximum CN when the input is total CN and the program will exit when the input is haplotype-specific CN.

When the input copy numbers are relative with normal copy being 0 as those output by CGHcall, please specify it with option "--is_rcn 1".

When the input copy numbers are haplotype-specific which have been scaled relative to ploidy or not, please specify it with option "--is_total 0 --is_rcn 0".

When the input copy numbers are in bins of fixed size, please specify it with option "--bin 0" to use original data. By default "--bin 1" is used to get segment-level data by merging consecutive bins with the same copy number in a sample with change points aligned across all the samples.

## Sample timing files

`*-rel-times.txt` (optional input to `cnetml`/`cnetmcmc`; also written
by `cnets` as simulation output) records the sampling time of each tip
node.

Three space-separated columns, no header:

| column      | meaning                                                  |
| ----------- | --------------------------------------------------------- |
| `sample_ID` | ordered from 1 to n (number of patient samples)          |
| `time`      | time relative to the 1st sample, in years (float)        |
| `age`       | patient age at the time of sampling, in years (integer)  |

Providing this file lets `cnetml`/`cnetmcmc` use tip-time information
when estimating divergence times and mutation rates (see `--constrained`
in `cnetml`, `--cons` in `cnetmcmc`, and `--tdiff` in `cnets` — see
[Configuration](../configuration/index.md)).

## Tree formats

:::{warning}
Filenames below were checked against `code/cnets.cpp`, `code/cnetml.cpp`,
and each tool's `run-*.sh` — not just taken from `README.md`, which gets
`cnetml`'s naming wrong (see the `cnetml` subsection).
:::

### `cnets` (tab-delimited `*-tree.txt`, NEWICK `*-tree.nex` / `*-tree-nmut.nex`)

Filenames are hardcoded as `<prefix>-tree.txt`, `<prefix>-tree.nex`,
`<prefix>-tree-nmut.nex` — not user-configurable beyond the run's
`prefix`.

The tab-delimited file has one row per branch (edge) of the tree,
columns `start`, `end`, `length`, `eid`, `nmut`:

| column   | meaning                                                |
| -------- | ------------------------------------------------------- |
| `start`  | parent node ID                                         |
| `end`    | child node ID                                          |
| `length` | branch length, in years                                |
| `eid`    | edge ID (matches the `edge_ID` column in `*-mut.txt`)  |
| `nmut`   | number of mutations simulated on this branch           |

:::{warning}
The top-level `README.md` states node IDs run 0..n-1 for samples, n
for the normal sample, n+1 for the root, and n+2..2n+1 for internal
nodes. The example output in `example/sim-data-1-tree.txt` instead
uses 1-based sample IDs (1..4, with 5 as root). Please confirm which
convention the current code actually uses before relying on this.
:::

The two NEWICK files are standard NEXUS-wrapped NEWICK, one tree per
file:

- `*-tree.nex`: branch length = calendar time (years)
- `*-tree-nmut.nex`: branch length = expected number of CNAs per site

Example (from `example/sim-data-1-tree.nex`):

```text
#nexus
begin trees;
tree 1 = (((2:13.5854296603,3:15.5854296603)6:3.8658646437,1:17.4512943040)7:0.8285947280,4:0.0000000000)5;
end;
```

### `cnetml` (`<ofile>`, `<ofile>.nex`, `<ofile>.nmut.nex`)

:::{warning}
`README.md` (and earlier versions of the `cnetml` User guide page)
describe these as `*-tree.txt` / `*-tree.nex` / `*-tree.nmut.nex`. That's
wrong: `code/cnetml.cpp` has no hardcoded `-tree` suffix anywhere.
:::

`cnetml` writes its reconstructed tree to whatever file you pass with
`-o`/`--ofile` (C++ default: `maxL-tree.txt`), then appends fixed
extensions for the other outputs. `run-cnetml.sh` sets `--ofile` to
`MaxL-<suffix>.txt`, so in practice you'll see e.g. `MaxL-sim1.txt`,
`MaxL-sim1.txt.nex`, `MaxL-sim1.txt.nmut.nex` — not files with `-tree`
in the name at all, unless you choose an `--ofile` value that includes
it.

- `<ofile>`: the tree in the same tab-delimited format as `cnets`
  (calendar-time branch lengths)
- `<ofile>.nex`: NEWICK, calendar-time branch lengths
- `<ofile>.nmut.nex`: NEWICK, branch length = number of mutations

### `cnetml` run reports (`<ofile>.summary.txt`, `<ofile>.edge_rates.txt`)

Written alongside the tree files above; not mentioned in `README.md` at
all.

`<ofile>.summary.txt`
: `key<TAB>value` lines: `mode`, `model`, `bsr_mode`, `cn_type`,
  `constrained`, `estmu`, `estimate_bsr0_first`, `rlc_criterion` (for
  `bsr_mode 3`), `raw_logL`, `penalized_score`, `K_shift_edges`,
  `shift_eids`, per-event-type reference mutation rates
  (`dup_rate_reference`, ...), length-weighted effective rates
  (`dup_rate_final_global_weighted`, ...), `n_edges`, `n_leaves`. With
  `--wgd_shift_samples` also `wgd_shift_samples` (the value given) and
  `n_wgd_multipliers` (the number of WGD multipliers estimated).

`<ofile>.edge_rates.txt`
: One row per edge. Columns: `eid`, `start`, `end`, `length`,
  `nmut_expected`, `dup_expected`, `del_expected`, `chr_gain_expected`,
  `chr_loss_expected`, `wgd_expected`, `nmut_observed`, `dup_observed`,
  `del_observed`, `chr_gain_observed`, `chr_loss_observed`,
  `wgd_observed`, `dup_rate`, `del_rate`, `chr_gain_rate`,
  `chr_loss_rate`, `wgd_rate`, `total_rate`, `m_shared`, `m_dup`,
  `m_del`, `m_chr_gain`, `m_chr_loss`, `m_wgd`, `is_shift_edge`,
  `local_clock_id`. The last several columns are only meaningful with
  `bsr_mode > 0` (`NA` otherwise).

  With `--wgd_shift_samples` the table has the same 6 more columns as the
  `cnets` table (`*-edge_rates.txt`, below) with `--use_wgd_shift 1`: `wgd_m_dup`, `wgd_m_del`, `wgd_m_chr_gain`,
  `wgd_m_chr_loss`, `wgd_m_wgd` (the estimated WGD multipliers used on
  this branch; 1 on the other branches and for rates that are not
  estimated) and `is_wgd_shift_edge` (1 on the branches right below a
  branch with a WGD). The `*_rate` columns are the reference rates times
  `wgd_m_*`. The two tables of one tree can be compared row by row: both
  number `eid` from 0 and `start`, `end` from 1.

### MCMC sampled trees (`*.t`)

Written by `cnetmcmc` in a format similar to MrBayes output — a block
of trees sampled during the chain. Analyze with
[TreeAnnotator](https://beast.community/treeannotator) to get a
maximum-clade-credibility summary tree.

## Mutation outputs

### Simulated mutation list (`*-mut.txt`, from `cnets`)

One row per simulated mutation event. Columns, in the order the code
writes them (`code/cnets.cpp`, the `*-mut.txt` writer): `sample_ID`,
`edge_ID`, `muttype_ID`, `mut_btime`, `mut_etime`, `chr_haplotype`,
`chr`, `seg_ID`.

- `edge_ID` matches the `eid` column in `*-tree.txt` (see
  [Tree formats](#tree-formats)), so mutations can be mapped onto
  branches.
- For a chromosome gain/loss event, `seg_ID` is `-1`.
- For a whole-genome-doubling event, `chr` is `0` and `seg_ID` is `-1`.

:::{note}
`muttype_ID` isn't enumerated anywhere in the code near the writer;
treat its values as opaque until confirmed (likely the same event-type
IDs as `--cn_type`/`r1`-`r5`).

`chr_haplotype` and `chr` **are** resolvable, and don't mean quite what
the column names suggest. Internally each chromosome is stored twice —
once per haplotype copy — as a single 0-based index 0..43
(`genome.hpp`/`genome.cpp`: `hap_index = chromosome(0..21) + 22 *
haplotype(0 or 1)`, since `NUM_CHR = 22`, autosomes only). The mutation
struct keeps only this combined index (`mutation.chr` — there's no
separate haplotype field). The writer then outputs:

- `chr_haplotype` = `mutation.chr + 1` (range 1..44) — chromosome *and*
  haplotype together, not haplotype alone despite the column name.
- `chr` = `(mutation.chr + 1) % 22` — recovers the 1-based chromosome
  number, **except** chromosome 22 itself wraps to `0` (there's no
  explicit re-mapping back to 22).

To recover haplotype separately: `mutation.chr >= 22` (i.e.
`chr_haplotype > 22`) is the second haplotype copy.
:::

### Per-branch mutation counts (`*-info.txt`, from `cnets`)

The first two lines record the seeds that produced the data set:
`SEED: <number>`, and `TREE SEED: <number>` or `TREE SEED: same stream as
SEED` when `--tree_seed` was not given. Then the time of each node and the
total number of mutations simulated on each branch, grouped by the
lineages of tip nodes.

### Simulation edge-rate table (`*-edge_rates.txt`, from `cnets`)

Same column layout as `cnetml`'s
[`<ofile>.edge_rates.txt`](#tree-formats) — the true, simulation-time
per-branch rates and (for `bsr_mode > 0`) which branches got a rate
shift, rather than `cnetml`'s reconstructed estimates. Not mentioned in
`README.md`.

Either table can be given to `cnetml --mode 4 -d 3 --edge_rate_file` to
reconstruct ancestral states with per-branch rates. cnetml reads only the
`start`, `end`, `length` and five `*_rate` columns. See
[Ancestral states with branch-specific rates](../user-guide/cnetml.md#ancestral-states-with-branch-specific-rates).

With `cnets --use_wgd_shift 1` the table has 6 more columns at the end:

| Column | Meaning |
|---|---|
| `wgd_m_dup`, `wgd_m_del`, `wgd_m_chr_gain`, `wgd_m_chr_loss`, `wgd_m_wgd` | The WGD multipliers used on this branch. 1 if no branch above it has had a WGD |
| `is_wgd_shift_edge` | 1 on the branches right below the branch with the first WGD of a lineage, where the multipliers start. 0 on all other branches |

- The five `*_rate` columns, `total_rate` and the `*_expected` columns
  include these multipliers. Each `*_rate` is the branch rate from
  `--bsr_mode` times `wgd_m_*`: the rate used to simulate the branch.
  To get the rate without the WGD multiplier, divide `*_rate` by
  `wgd_m_*`.
- The branch with the first WGD has multipliers of 1. It keeps its rates.
- The `m_*`, `is_shift_edge` and `local_clock_id` columns describe
  `--bsr_mode` only. They are the same as without the option.

### Ancestral-state reconstruction outputs (`cnetml` mode 4)

Named `<ofile>.<suffix>`, same `<ofile>` as in
[Tree formats](#tree-formats).

For models 0-2:

| file             | contents                                                                                                                                                                                      |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `<ofile>.mrca.cn`    | Reconstructed copy numbers for the most recent common ancestor of all tumour samples. `node_ID chr_ID site_ID CN` (total) or `node_ID chr_ID site_ID cnA cnB` (haplotype-specific).           |
| `<ofile>.joint.cn`   | Same, for all internal nodes.                                                                                                                                                                 |
| `<ofile>.mrca.state` | Posterior probability of each possible copy-number state, for each variant site (a site with at least one atypical copy number across samples), at the MRCA node: `node_ID site_ID probability_stateID`. |
| `<ofile>.joint.state`| Possible copy-number state at each variant site, for all internal nodes: `node_ID site_ID cn_stateID`.                                                                                        |

In `<ofile>.mrca.state`/`<ofile>.joint.state`, `site_ID` is written as
`chromosomeID_siteID`, and the state ID matches the state index of the
Markov-model rate matrix used for reconstruction.

For model 3 (independent Markov chains), copy-number changes are
modelled by three chains: whole-genome doublings (WGD), chromosome-level
changes and site-level changes. Each file is tab-separated.

| file                      | contents |
| ------------------------- | -------- |
| `<ofile>.joint.cn`        | Reconstructed state of each chain at every internal node and site. |
| `<ofile>.mrca.cn`         | Most likely state of each chain at the MRCA at every site, as above plus `prob`. |
| `<ofile>.joint.state`     | State index of each chain for every internal node: `node site wgd_state chr_state site_state`. |
| `<ofile>.mrca.seg.state`  | Posterior probability of each site-level state at the MRCA, per site. |
| `<ofile>.mrca.chr.state`  | Same, chromosome-level, per chromosome. |
| `<ofile>.mrca.wgd.state`  | Posterior probability of 0, 1, … WGDs at the MRCA. |

The `.cn` files start with a header line beginning with `#`:

```text
#node  chr  site  num_wgd  chr_change  site_change  [prob]                                       (total)
#node  chr  site  num_wgd  chr_change_A  chr_change_B  site_change_A  site_change_B  [prob]     (haplotype-specific)
```

- `num_wgd` is the number of WGDs; each one doubles the baseline of one
  copy per haplotype. `chr_change` and `site_change` are the copies
  gained (positive) or lost (negative) at chromosome and site level, on
  top of that baseline. With total copy numbers the changes are summed
  over the two haplotypes.
- The chains are independent. Each chain's state is reported as its most
  likely value given the posterior distribution. A copy number is not
  computed here because it depends on the order of events (WGD relative
  to chromosome and site changes), which cannot be uniquely determined
  from independent chain posteriors alone. Users can compute copy numbers
  if needed using the reported chain changes and the assumed event order.
  With total copy numbers, the most likely change pair (A, B) is chosen
  first and then summed, so the reported change can differ from the
  largest column in the `.mrca.*.state` files, which sum over pairs
  first.
- A chain that is not modelled (its maximum change is 0, or the data
  have no events of that type) is reported as no change.
- `prob` (`.mrca.cn` only) is the posterior probability of the most
  likely chain state (currently the highest posterior among the chains).
- In the `.mrca.*.state` files, `probability_k` is the probability of
  state `k`: for total copy numbers, the copy number `k` from that chain
  alone (`k = 2` is no change); for haplotype-specific copy numbers, the
  index of the change pair in the chain's rate matrix. The probabilities
  include the trunk edge from the normal root to the MRCA. The
  `.seg`/`.chr`/`.wgd` files are written only for chains with a
  non-zero state space.
- `.joint.state` writes each distinct pattern of observed copy numbers
  once, at its first site; `.joint.cn` has every site.

None of this is in `README.md`; model 3 is still described there as
"in development, at test branch".

## MCMC configuration and trace files

### Config file (`config/cnet_mcmc.cfg`)

Plain-text `key=value` pairs, one per line, `#` for comments and blank
lines allowed. Each key is a `cnetmcmc` long option name without the
leading `--`; an unknown key is an error. A value given on the command line
overrides the same key in the file. Passed to `cnetmcmc` with `--config_file`
(see `bin/run-cnetmcmc.sh`). Grouped in the file by purpose:

```text
verbose=0

# Parameters about input files
is_bin=0
incl_all=0

# Model parameters
cn_max=4
model=2
cons=0

# MCMC parameters
n_draws=2000
n_burnin=1000
n_gap=10   # sampling every kth sample

# Parameters for initial coalescence tree
epop=90000
beta=1.563e-3
gtime=0.002739726
```

...followed by blocks for the true/initial mutation rates, per-rate-type
prior/proposal parameters (`sigma_l*` for the log-normal prior,
`sigma_*` for the proposal, one pair per event type), tree-height
parameters, and branch-length parameters. See `config/cnet_mcmc.cfg` for
the full set with inline comments, and
[`cnetmcmc` options](../user-guide/cnetmcmc.md#options) for what each
group controls.

### Trace files (output)

MrBayes-compatible:

`*.p`
: Parameter traces. Check convergence with
  [Tracer](https://beast.community/tracer) or `util/check_convergence.R`
  (uses [RWTY](https://github.com/danlwarren/RWTY)).

`*.t`
: Sampled trees — see [Tree formats](#tree-formats).

## Identifiers and conventions

`sample_ID`
: 1-based, ordered from 1 to n (the number of patient samples). Used
  consistently in `*-cn.txt.gz`/`*-haplotype-cn.txt.gz` and
  `*-rel-times.txt`. The normal sample is not counted in n and is
  identified separately (see the tree-node-ID warning under
  [Tree formats](#tree-formats) — the exact convention needs
  confirming).

`chr_ID`, `site_ID`
: Both 1-based. Together they identify a unique site on the genome of a
  sample. `site_ID` can be numbered either consecutively across the
  whole genome, or consecutively within each chromosome — the file
  itself doesn't say which, so the two ends of a pipeline (e.g. a
  preprocessing script and `cnetml`) must agree on the convention out of
  band.

`edge_ID` / `eid`
: 1-based, shared between `*-tree.txt` and `*-mut.txt` to map mutations
  onto tree branches.

0- vs 1-based coordinates
: Input files (`*-cn.txt.gz`, `*-rel-times.txt`) are consistently
  1-based. Tree node IDs are where the documentation and an actual
  example output disagree — see the warning under
  [Tree formats](#tree-formats).
