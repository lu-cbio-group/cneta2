"""End-to-end tests for cnetml, the maximum-likelihood inference tool.

Two very different kinds of test live here.

`--mode 2` scores a supplied tree: no RNG, no tree search, so its output is
reproducible to the digit and can be compared against a committed reference.
That is the regression anchor for the libcneta refactor.

`--mode 0` searches for a tree. It is stochastic and parallel, so the tests
check structure and ranking instead of exact numbers.
"""

from __future__ import annotations

import gzip
import json
import re

import pytest

from helpers import cli
from helpers.outputs import (
    parse_scored_logl,
    parse_search_neg_logl,
    read_copy_numbers,
    read_summary,
    read_tree,
)

from conftest import Simulation

EXPECTED_LEAVES = cli.NS + 1

# cnetml prints 6 significant figures, which sets the floor on how tightly
# these can be compared.
LOGL_TOLERANCE = 1e-5


@pytest.fixture(scope="module")
def expected(data_dir):
    return json.loads((data_dir / "expected.json").read_text())


# --------------------------------------------------------------------------
# mode 2: scoring a given tree
# --------------------------------------------------------------------------

@pytest.mark.parametrize("tree_name", ["tiny-tree.txt", "tiny-tree-alt.txt"])
def test_scoring_a_tree_matches_the_reference(tree_name, data_dir, cnetml, run,
                                              expected):
    """The regression test: a fixed tree and dataset must keep scoring the same.

    If this fails after a refactor, the likelihood calculation changed. That
    might be intentional -- but it must never happen by accident.
    """
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / tree_name,
        ),
    ]).assert_ok()

    logl = parse_scored_logl(result.stdout)
    reference = expected["mode2_logl"][tree_name]

    assert logl == pytest.approx(reference, rel=LOGL_TOLERANCE), (
        f"log-likelihood for {tree_name} moved from {reference} to {logl}.\n"
        "If this was intentional, update tests/data/expected.json and say why "
        "in the commit message."
    )


def test_scoring_is_reproducible(data_dir, cnetml, run):
    """Same inputs, same answer -- twice in the same session."""
    scores = []
    for _ in range(2):
        result = run([
            cnetml,
            *cli.cnetml_score_args(
                cn_file=data_dir / "tiny-cn.txt.gz",
                times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / "tiny-tree.txt",
            ),
        ]).assert_ok()
        scores.append(parse_scored_logl(result.stdout))

    assert scores[0] == scores[1]


def test_leaving_the_invariant_sites_out_keeps_the_bias_correction(
        data_dir, cnetml, run, expected):
    """With incl_all 0 the site list holds only the variable sites, and the
    likelihood of one all-normal site times the number left out is added
    back (correct_bias). --correct_bias 0 used to switch that off, which
    dropped the invariant sites from the likelihood and gave a higher score.
    It is now overridden with a note, so the score is the reference one."""
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--incl_all": 0, "--correct_bias": 0},
        ),
    ]).assert_ok()

    assert "using correct_bias 1" in result.stdout
    assert parse_scored_logl(result.stdout) == pytest.approx(
        expected["mode2_logl"]["tiny-tree.txt"], rel=LOGL_TOLERANCE)


# How many of the 41 sites with normal copy numbers in every sample incl_all 0
# lists again under model 3 (0: none, and no log line)
LISTED_NORMAL_SITES = {
    (3, "tiny-cn.txt.gz"): 18, (3, "tiny-haplotype-cn.txt.gz"): 17,
    (4, "tiny-cn.txt.gz"): 17, (4, "tiny-haplotype-cn.txt.gz"): 16,
}


@pytest.mark.parametrize("model, cn_type", [
    (2, 0), (3, 0), (3, 2), (3, 3), (3, 4),
])
@pytest.mark.parametrize("cn_file, is_total", [
    ("tiny-cn.txt.gz", 1), ("tiny-haplotype-cn.txt.gz", 0),
])
def test_leaving_the_invariant_sites_out_scores_the_same(model, cn_type, cn_file,
                                                         is_total, data_dir,
                                                         cnetml, run):
    """incl_all 1 lists every site; incl_all 0 lists the variable ones and
    adds the likelihood of one all-normal site times the number left out.
    The two layouts describe the same data, so a given tree must score the
    same under both. Under model 3 a site with normal copy numbers can still
    have a site-level change once a chromosome-level change is split off, and
    a chromosome needs one listed site to keep its chromosome-level term;
    with incl_all 0 such sites are listed too (#49). With --cn_type 3 on
    tiny-cn.txt.gz that is 18 sites: 3 with a site-level change and 15 for
    chromosomes with no other listed site. The log line with that count
    shows the test covers the listing."""
    listed = LISTED_NORMAL_SITES.get((cn_type, cn_file), 0) if model == 3 else 0
    scores = {}
    for incl_all in (1, 0):
        result = run([
            cnetml,
            *cli.cnetml_score_args(
                cn_file=data_dir / cn_file,
                times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / "tiny-tree.txt",
                **{"-d": model, "--cn_type": cn_type, "--is_total": is_total,
                   "--incl_all": incl_all,
                   "--chr_gain_rate": 0.001, "--chr_loss_rate": 0.001,
                   "--wgd_rate": 0.0001},
            ),
        ]).assert_ok()
        scores[incl_all] = parse_scored_logl(result.stdout)

    # result is the incl_all 0 run
    if listed:
        assert (f"Of the 41 invariant sites, {listed} are listed as sites and "
                f"{41 - listed} are scored as all-normal sites") in result.stdout
    else:
        assert "are listed as sites" not in result.stdout
    assert scores[0] == pytest.approx(scores[1], rel=LOGL_TOLERANCE), (
        f"model {model}, cn_type {cn_type}: incl_all 0 scores {scores[0]}, "
        f"incl_all 1 scores {scores[1]}"
    )


@pytest.mark.parametrize("incl_all", [1, 0])
def test_all_normal_input_is_rejected_with_either_incl_all(incl_all, tmp_path,
                                                          data_dir, cnetml, run):
    """All 50 sites are set to copy number 2, so there is nothing to build a
    tree from, and cnetml must reject the input with either --incl_all. The
    input check counts every normal site, whether or not model 3 lists it
    again with --incl_all 0 (#49); here nothing is listed, as no
    chromosome-level or site-level change is inferred."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, _ = line.split()
        rows.append("\t".join([sample, chrom, site, "2"]))
    cn_file = _write_gz(tmp_path / "all-normal-cn.txt.gz", "\n".join(rows) + "\n")
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=cn_file,
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"-d": 3, "--cn_type": 3, "--incl_all": incl_all,
               "--chr_gain_rate": 0.001, "--chr_loss_rate": 0.001},
        ),
    ])
    assert_clean_rejection(result, mentions="no variant segments")


def test_no_site_is_kept_for_chromosome_terms_the_likelihood_does_not_have(
        tmp_path, data_dir, cnetml, run):
    """The input is normal everywhere except one site on chromosome 6 in
    sample 1 (3 copies), so no chromosome-level change is inferred and the
    likelihood has no chromosome-level terms. With --incl_all 0, only that
    site is listed: before, one normal site of each of the other 21
    chromosomes was listed too, for terms that are never scored, and mode 4
    reconstructed 22 sites. Both --incl_all settings must still score the
    same."""
    rows = [line.split() for line in (data_dir / "tiny-cn.txt").read_text().splitlines()]
    first_site_chr6 = min(int(site) for _, chrom, site, _ in rows if chrom == "6")
    text = "".join(
        "\t".join([sample, chrom, site,
                   "3" if (sample, chrom, int(site)) == ("1", "6", first_site_chr6) else "2"]) + "\n"
        for sample, chrom, site, _ in rows)
    cn_file = _write_gz(tmp_path / "one-change-cn.txt.gz", text)
    model3 = {"-d": 3, "--cn_type": 3, "--chr_gain_rate": 0.001, "--chr_loss_rate": 0.001}
    files = dict(cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
                 tree_file=data_dir / "tiny-tree.txt")

    scores = {}
    for incl_all in (1, 0):
        result = run([cnetml, *cli.cnetml_score_args(**files, **model3, **{"--incl_all": incl_all})])
        result.assert_ok()
        scores[incl_all] = parse_scored_logl(result.stdout)
    assert scores[0] == pytest.approx(scores[1], rel=LOGL_TOLERANCE)

    result = run([cnetml, *cli.cnetml_asr_args(**files, out_file=tmp_path / "asr",
                                               **model3, **{"--incl_all": 0})])
    result.assert_ok()
    assert "maximum number of chromosome gain/loss events on one chromosome is 0" in result.stdout
    assert ("Mode 4 reconstructs ancestral states for 1 retained input sites "
            "(49 sites normal in every sample were left out)") in result.stdout


def test_model3_chromosome_only_scores_with_or_without_invariant_sites(
        data_dir, cnetml, run):
    """--cn_type 1 scores chromosome-level changes only, so every chromosome
    in the input must count, whatever the layout. The reference is
    --is_bin 0 with every site listed. With --is_bin 1 the 15 chromosomes
    whose bins are all normal used to be left out (-9.61 instead of -13.18)
    until runs of normal bins became segments too (#49)."""
    scores = {}
    for is_bin in (0, 1):
        for incl_all in (0, 1):
            result = run([
                cnetml,
                *cli.cnetml_score_args(
                    cn_file=data_dir / "tiny-cn.txt.gz",
                    times_file=data_dir / "tiny-rel-times.txt",
                    tree_file=data_dir / "tiny-tree.txt",
                    **{"-d": 3, "--cn_type": 1, "--is_bin": is_bin, "--incl_all": incl_all,
                       "--chr_gain_rate": 0.001, "--chr_loss_rate": 0.001},
                ),
            ]).assert_ok()
            assert "copy numbers vary within a chromosome" in result.stderr
            scores[(is_bin, incl_all)] = parse_scored_logl(result.stdout)

    reference = scores[(0, 1)]
    for layout, score in scores.items():
        assert score == pytest.approx(reference, rel=LOGL_TOLERANCE), (
            f"is_bin {layout[0]}, incl_all {layout[1]}: {score}, expected {reference}"
        )


def _write_runs_as_sites(source, target) -> int:
    """Write each run of sites with the same tumour copy numbers on a
    chromosome as one site, as --is_bin 1 merges bins, runs of normal sites
    included. Returns the number of runs."""
    rows = read_copy_numbers(source).rows
    samples = sorted({sample for sample, _, _, _ in rows})
    profiles: dict[tuple[int, int], dict[int, int]] = {}
    for sample, chrom, site, cn in rows:
        profiles.setdefault((chrom, site), {})[sample] = cn

    runs: list[tuple[int, dict[int, int]]] = []
    last = None
    for (chrom, _), cns in sorted(profiles.items()):
        # the reader merges on the tumour samples; the extra normal sample is skipped
        key = (chrom, tuple(cns[s] for s in samples if s <= cli.NS))
        if key != last:
            runs.append((chrom, cns))
            last = key

    lines = []
    for sample in samples:
        site_on_chrom: dict[int, int] = {}
        for chrom, cns in runs:
            site_on_chrom[chrom] = site_on_chrom.get(chrom, 0) + 1
            lines.append(f"{sample}\t{chrom}\t{site_on_chrom[chrom]}\t{cns[sample]}")
    _write_gz(target, "\n".join(lines) + "\n")
    return len(runs)


@pytest.mark.parametrize("incl_all, correct_bias", [(1, 1), (1, 0), (0, 1), (0, 0)])
def test_bins_score_the_same_as_their_runs_written_out(incl_all, correct_bias,
                                                      tmp_path, data_dir,
                                                      cnetml, run):
    """With --is_bin 1 each run of bins with the same copy numbers on a
    chromosome is one segment, runs of normal bins included, and every
    segment is scored once. So the bins must score the same as the runs
    written out as sites and read with --is_bin 0, whatever --incl_all and
    --correct_bias say. Before, normal runs were left out, and
    --correct_bias 1 added one normal site per normal bin: on this fixture
    -42.95 (0: -33.18) instead of -38.90 for its 33 runs (#49)."""
    runs_file = tmp_path / "runs-cn.txt.gz"
    n_runs = _write_runs_as_sites(data_dir / "tiny-cn.txt.gz", runs_file)
    common = dict(times_file=data_dir / "tiny-rel-times.txt",
                  tree_file=data_dir / "tiny-tree.txt")

    reference = run([cnetml, *cli.cnetml_score_args(
        cn_file=runs_file, **common, **{"--is_bin": 0, "--incl_all": 1})]).assert_ok()
    bins = run([cnetml, *cli.cnetml_score_args(
        cn_file=data_dir / "tiny-cn.txt.gz", **common,
        **{"--is_bin": 1, "--incl_all": incl_all, "--correct_bias": correct_bias})]).assert_ok()

    merged = re.search(r"Found segments \(after merging consecutive bins\):\s+(\d+)", bins.stdout)
    assert merged and int(merged.group(1)) == n_runs, bins.stdout
    assert parse_scored_logl(bins.stdout) == pytest.approx(
        parse_scored_logl(reference.stdout), rel=LOGL_TOLERANCE)


def test_bins_and_their_runs_give_the_same_mutation_counts(tmp_path, data_dir,
                                                          cnetml, run):
    """The expected numbers of duplications and deletions in the output (the
    edge-rate table, and the counts on the tree) are per segment. Bins read
    with --is_bin 1 and their runs written out as sites describe the same
    segments, so a fit of the same tree must write the same table. Before,
    the bins were counted (50 here) instead of the segments (33)."""
    runs_file = tmp_path / "runs-cn.txt.gz"
    _write_runs_as_sites(data_dir / "tiny-cn.txt.gz", runs_file)

    tables = {}
    for name, cn_file, is_bin in (("bins", data_dir / "tiny-cn.txt.gz", 1),
                                  ("runs", runs_file, 0)):
        out_file = tmp_path / f"{name}.txt"
        run([cnetml, *cli.cnetml_score_args(
            cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "-o": out_file, "--optim": 1, "--estmu": 0,
               "--is_bin": is_bin, "--incl_all": 1})]).assert_ok()
        tables[name] = out_file.with_name(out_file.name + ".edge_rates.txt").read_text()

    assert tables["bins"] == tables["runs"]


def test_cn_type_is_required(data_dir, cnetml, run):
    """`--cn_type` decides which event types the model considers, and there is
    no right default. It used to have none and no check either: without it the
    variable was never set, and mode 3 stopped with "Unknown CN model type!"
    after reading the uninitialised value. It is now a required option, so
    leaving it out gives a clean error that names it."""
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--cn_type": None},
        ),
    ])

    assert_clean_rejection(result, mentions="cn_type")


def test_bsr_mode_is_refused_without_model_3(data_dir, cnetml, run):
    """Branch-specific rates (--bsr_mode > 0) only enter the likelihood of
    model 3 (independent Markov chains, -d 3). With the default -d 2 the
    option used to be accepted and ignored: every rate multiplier stayed at
    1.0, every shift-edge subset scored the same, and the search reported
    no shift edges. It must now stop with a message naming both options."""
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "--optim": 1, "--estmu": 0, "--bsr_mode": 3},
        ),
    ])

    assert_clean_rejection(result, mentions="bsr_mode")
    assert "model" in result.stdout + result.stderr, str(result)


def test_true_tree_beats_a_wrong_topology(data_dir, cnetml, run):
    """A cheap sanity check on the science, not just the plumbing.

    tiny-tree.txt is the topology the data was simulated under;
    tiny-tree-alt.txt is a different topology on the same leaves. The true
    one must score higher, or the likelihood is not measuring what it claims.
    """
    scores = {}
    for tree_name in ("tiny-tree.txt", "tiny-tree-alt.txt"):
        result = run([
            cnetml,
            *cli.cnetml_score_args(
                cn_file=data_dir / "tiny-cn.txt.gz",
                times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / tree_name,
            ),
        ]).assert_ok()
        scores[tree_name] = parse_scored_logl(result.stdout)

    assert scores["tiny-tree.txt"] > scores["tiny-tree-alt.txt"], (
        f"the true topology scored worse than a wrong one: {scores}"
    )


# --------------------------------------------------------------------------
# mode 0: searching for a tree
# --------------------------------------------------------------------------

def test_tree_search_writes_a_usable_tree(tmp_path, tiny_sim: Simulation,
                                          cnetml, run):
    out_file = tmp_path / "MaxL.txt"

    result = run([
        cnetml,
        *cli.cnetml_search_args(tiny_sim.cn, tiny_sim.times, out_file),
    ]).assert_ok()

    assert out_file.is_file(), str(result)

    tree = read_tree(out_file)
    assert tree.n_leaves == EXPECTED_LEAVES
    assert tree.n_edges == 2 * EXPECTED_LEAVES - 2
    assert all(edge.length >= 0 for edge in tree.edges), (
        "inferred tree has a negative branch length"
    )

    # cnetml reports the negated log-likelihood, so this is positive.
    neg_logl = parse_search_neg_logl(result.stdout)
    assert neg_logl > 0, f"expected a positive -logL, got {neg_logl}"

    # stdout and the summary sidecar must describe the same run.
    summary = read_summary(out_file.with_name(out_file.name + ".summary.txt"))
    assert float(summary["raw_logL"]) == pytest.approx(-neg_logl, rel=LOGL_TOLERANCE)


def test_tree_search_writes_a_consistent_summary(tmp_path, tiny_sim: Simulation,
                                                 cnetml, run, cneta_version):
    """The .summary.txt sidecar is the machine-readable record of a run."""
    out_file = tmp_path / "MaxL.txt"

    run([
        cnetml,
        *cli.cnetml_search_args(tiny_sim.cn, tiny_sim.times, out_file),
    ]).assert_ok()

    summary_file = out_file.with_name(out_file.name + ".summary.txt")
    assert summary_file.is_file()

    summary = read_summary(summary_file)

    assert summary["mode"] == "0"
    assert summary["model"] == "2"
    # The seed and the version travel with the result, whatever launched
    # the program.
    assert summary["seed"] == str(cli.SEED)
    assert summary["version"].split()[0] == cneta_version
    assert int(summary["n_leaves"]) == EXPECTED_LEAVES
    assert int(summary["n_edges"]) == 2 * EXPECTED_LEAVES - 2

    # The summary's score must agree with the tree file it describes.
    assert float(summary["raw_logL"]) < 0

    # Estimated rates must be usable numbers, not NaN escaping the optimiser.
    for key in ("dup_rate_reference", "del_rate_reference"):
        rate = float(summary[key])
        assert rate == rate, f"{key} is NaN"
        assert rate >= 0, f"{key} is negative: {rate}"


def test_fixed_tree_with_branch_specific_rates_runs(tmp_path, data_dir, cnetml,
                                                     run):
    """Mode 3 with bsr_mode 3 (random local clock) on the tiny fixture: the
    path the researchers use for rate shifts, and the only test that runs
    the shift-edge search. Checks that the run completes and that the
    summary records the settings. About 0.08 s on the fixture.

    Model 3 (-d 3) is required: only its likelihood reads the per-branch
    rates. With the suite's default -d 2 the multipliers never moved, and
    cnetml now refuses that combination."""
    out_file = tmp_path / "fixed.txt"
    run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "-o": out_file, "--optim": 1, "--estmu": 0,
               "--bsr_mode": 3, "-d": 3},
        ),
    ]).assert_ok()

    summary = read_summary(tmp_path / "fixed.txt.summary.txt")
    assert summary["mode"] == "3"
    assert summary["model"] == "3"
    assert summary["bsr_mode"] == "3"
    assert summary["rlc_criterion"] == "AIC"
    assert float(summary["raw_logL"]) < 0
    assert (tmp_path / "fixed.txt.edge_rates.txt").is_file(), (
        "mode 3 with bsr_mode 3 wrote no edge-rate table"
    )


@pytest.mark.parametrize("is_bin, incl_all, n_sites", [(0, 1, 50), (0, 0, 50), (1, 1, 33), (1, 0, 33)])
def test_shift_edge_search_states_its_parameter_count(is_bin, incl_all, n_sites,
                                                      tmp_path, data_dir,
                                                      cnetml, run):
    """The shift-edge search prints what its information criteria rest on:
    the number of sites behind BIC's sample size, the shift parameters per
    edge, and the shared parameters that only AICc includes. On the tiny
    fixture (3 regions, age-constrained tree, segment-level rates) that is
    3 node-age parameters plus 2 reference rates, so 5 shared ones.

    The sample size is the number of sites in the likelihood, whatever the
    input layout: all 50 sites with incl_all 1, or the 9 variable sites
    plus the 41 invariant ones that the bias correction adds back with
    incl_all 0. Both must report n=50. Read as bins (--is_bin 1), the 50
    sites are 33 runs, each one segment: n=33 either way."""
    out_file = tmp_path / "fixed.txt"
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "-o": out_file, "--optim": 1, "--estmu": 0,
               "--bsr_mode": 3, "-d": 3, "--is_bin": is_bin, "--incl_all": incl_all},
        ),
    ])
    result.assert_ok()

    assert f"information criteria: n={n_sites} sites in the likelihood" in result.stdout
    assert "AIC/BIC count K x 2 shift parameters" in result.stdout
    assert "AICc also counts the 5 shared ones" in result.stdout


# In tiny-tree.txt samples 1 and 3 form a subtree (node 6), and sample 2 is
# their sister.
WGD_FIT = {"--mode": 3, "--optim": 1, "--estmu": 1, "--bsr_mode": 0, "-d": 3}


def _fit_on_tiny_tree(data_dir, out_file, **extra):
    return [*cli.cnetml_score_args(
        cn_file=data_dir / "tiny-cn.txt.gz",
        times_file=data_dir / "tiny-rel-times.txt",
        tree_file=data_dir / "tiny-tree.txt",
        **{**WGD_FIT, "-o": out_file, **extra},
    )]


def _table(path):
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


RATE_NAMES = ("dup", "del", "chr_gain", "chr_loss", "wgd")
# Per --cn_type: the rates it estimates (one multiplier each) and starting rates
# for the ones that default to 0.
CN_TYPE_RATES = {
    0: ("dup", "del"),
    1: ("chr_gain", "chr_loss", "wgd"),
    2: ("dup", "del", "wgd"),
    3: ("dup", "del", "chr_gain", "chr_loss"),
    4: RATE_NAMES,
}
START_RATES = {"--chr_gain_rate": 0.0005, "--chr_loss_rate": 0.0005, "--wgd_rate": 0.01}
# A rate has a multiplier only if the data have events of its kind: otherwise its chain is
# not in the likelihood and neither the rate nor the multiplier is estimated (NA). The tiny
# data have segment and chromosome changes, but no WGD.
RATES_WITH_EVENTS = {
    0: ("dup", "del"),
    1: ("chr_gain", "chr_loss"),
    2: ("dup", "del"),
    3: ("dup", "del", "chr_gain", "chr_loss"),
    4: ("dup", "del", "chr_gain", "chr_loss"),
}


@pytest.mark.parametrize("cn_type", sorted(CN_TYPE_RATES))
def test_wgd_shift_samples_fits_multipliers_below_the_wgd(cn_type, tmp_path, data_dir,
                                                          cnetml, run):
    """--wgd_shift_samples "1,3" puts a WGD on the edge above samples 1 and 3.
    That edge keeps the rates; the two edges below it use the rates times one
    multiplier per rate that --cn_type estimates and that has events in the data.
    Fit 1, the same run without the option, is fit 2 with all multipliers 1, so
    fit 2 is at least as good.

    The edge-rate table shows the result. Its rates are read here, not the
    multiplier columns, which are computed from them: edges outside the WGD keep
    the reference rate, the two edges below it share one rate, and that rate is
    within the multiplier bounds of the reference. A rate without events in the
    data is NA in the summary and in the table."""
    estimated = CN_TYPE_RATES[cn_type]
    with_events = RATES_WITH_EVENTS[cn_type]
    without_events = [name for name in estimated if name not in with_events]
    common = {"--cn_type": cn_type,
              **{opt: v for opt, v in START_RATES.items()
                 if opt[2:-len("_rate")] in estimated}}
    run([cnetml, *_fit_on_tiny_tree(data_dir, tmp_path / "fit1.txt", **common)]).assert_ok()
    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit2.txt", **common, **{"--wgd_shift_samples": "1,3"})])
    result.assert_ok()
    assert "on edge 2 (7 -> 6): the edges below it use multiplier set 1" in result.stdout

    fit1 = read_summary(tmp_path / "fit1.txt.summary.txt")
    fit2 = read_summary(tmp_path / "fit2.txt.summary.txt")
    assert "n_wgd_multipliers" not in fit1
    assert fit2["n_wgd_multipliers"] == str(len(with_events))
    assert fit2["wgd_shift_rates_without_events"] == (",".join(without_events) or "NA")
    assert float(fit2["raw_logL"]) >= float(fit1["raw_logL"]) - LOGL_TOLERANCE

    assert len(_table(tmp_path / "fit1.txt.edge_rates.txt")[0]) == 30
    rows = _table(tmp_path / "fit2.txt.edge_rates.txt")
    assert len(rows[0]) == 36
    below_rows = [row for row in rows if row["start"] == "6"]  # node 6 ends the WGD edge
    assert len(below_rows) == 2
    for row in rows:
        assert row["is_wgd_shift_edge"] == ("1" if row in below_rows else "0")
        for name in RATE_NAMES:
            if name in without_events:
                for column in (f"wgd_m_{name}", f"{name}_rate", f"{name}_expected"):
                    assert row[column] == "NA", f"{column} on edge {row['eid']}"
                assert fit2[f"{name}_rate_reference"] == "NA"
                assert fit2[f"{name}_rate_final_global_weighted"] == "NA"
                continue
            m = float(row[f"wgd_m_{name}"])
            if name not in with_events or row not in below_rows:
                assert m == 1, f"{name} on edge {row['eid']}"
            else:
                assert 1e-3 <= m <= 100
            reference = float(fit2[f"{name}_rate_reference"])
            rate = float(row[f"{name}_rate"])
            if row in below_rows and name in with_events:
                assert reference * 1e-3 * (1 - 1e-6) <= rate <= reference * 100 * (1 + 1e-6)
            else:
                assert rate == pytest.approx(reference, rel=1e-5)
    for name in with_events:
        assert float(below_rows[0][f"{name}_rate"]) == pytest.approx(
            float(below_rows[1][f"{name}_rate"]), rel=1e-5)


# Starting rates far from the fitted ones (0.1; the fit gives much lower rates).
FAR_START = {"--cn_type": 0, "--is_bin": 1, "--dup_rate": 0.1, "--del_rate": 0.1}


def _score_fits(tmp_path, data_dir, cnetml, run, groups):
    """Summaries of the fit without --wgd_shift_samples and the one with it."""
    run([cnetml, *_fit_on_tiny_tree(data_dir, tmp_path / "fit1.txt", **FAR_START)]).assert_ok()
    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit2.txt", **FAR_START, **{"--wgd_shift_samples": groups})])
    result.assert_ok()
    return (read_summary(tmp_path / "fit1.txt.summary.txt"),
            read_summary(tmp_path / "fit2.txt.summary.txt"), result.stdout)


@pytest.mark.parametrize("groups", ["1,3", "1,2,3"])
def test_wgd_shift_fit_starts_from_the_fit_without_multipliers(groups, tmp_path, data_dir,
                                                               cnetml, run):
    """With every multiplier 1 the model is the one without the option, so a fit with
    multipliers can not be worse than the fit without them. Started from the given rates
    alone it was: on the tiny data with starting rates 0.1, the log-likelihood was -44.2
    for "1,3" against -34.6 without the option. The fit now starts from the fit without
    multipliers and keeps the better of the two."""
    fit1, fit2, stdout = _score_fits(tmp_path, data_dir, cnetml, run, groups)
    assert float(fit2["raw_logL"]) >= float(fit1["raw_logL"]) - LOGL_TOLERANCE
    assert fit2["wgd_shift_solution"] == "with_multipliers"
    assert "[WGD SHIFT] -log likelihood without multipliers" in stdout
    assert "wgd_shift_solution" not in fit1


def test_wgd_shift_fit_keeps_the_fit_without_multipliers_when_they_do_not_help(
        tmp_path, data_dir, cnetml, run):
    """A WGD on the terminal branch of sample 1 has no edge below it, so its multipliers
    change nothing and the fit with them can not score better. The fit without
    multipliers is kept: the same score, and every multiplier in the table is 1."""
    fit1, fit2, stdout = _score_fits(tmp_path, data_dir, cnetml, run, "1")
    assert float(fit2["raw_logL"]) == pytest.approx(float(fit1["raw_logL"]), rel=LOGL_TOLERANCE)
    assert fit2["wgd_shift_solution"] == "without_multipliers"
    assert "keeping the fit without multipliers" in stdout
    for row in _table(tmp_path / "fit2.txt.edge_rates.txt"):
        for name in ("dup", "del"):
            assert float(row[f"wgd_m_{name}"]) == 1
            assert float(row[f"{name}_rate"]) == pytest.approx(
                float(fit2[f"{name}_rate_reference"]), rel=1e-5)


def test_wgd_shift_samples_warns_when_the_data_have_no_wgd_below_it(tmp_path, data_dir,
                                                                    cnetml, run):
    """The place of a WGD (--wgd_shift_samples) and the WGD counts of the data are
    separate inputs. Samples 1 and 3 have no WGD in tiny-cn.txt, so a WGD above them
    is said to disagree with the data, and the fit goes on. --cn_type 0 assumes no
    WGD in any sample, so it says nothing."""
    options = {"--wgd_shift_samples": "1,3", "--cn_type": 2, "--wgd_rate": 0.01}
    result = run([cnetml, *_fit_on_tiny_tree(data_dir, tmp_path / "fit.txt", **options)])
    result.assert_ok()
    assert "WGD 1 is below samples that have no WGD in the data: sample 1 3" in result.stdout

    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit0.txt", **{**options, "--cn_type": 0})])
    result.assert_ok()
    assert "no WGD in the data" not in result.stdout


def test_wgd_shift_samples_does_not_warn_when_the_samples_have_wgds(tmp_path, data_dir,
                                                                    cnetml, run):
    """Raise the copy number of the three tumour samples so that each counts as having
    WGDs (as in test_more_wgds_than_max_wgd_is_rejected). Then nothing disagrees."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, cn = line.split()
        if int(sample) <= cli.NS:
            cn = str(int(cn) + 5)
        rows.append("\t".join([sample, chrom, site, cn]))
    cn_file = _write_gz(tmp_path / "wgd-cn.txt.gz", "\n".join(rows) + "\n")
    result = run([cnetml, *cli.cnetml_score_args(
        cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
        tree_file=data_dir / "tiny-tree.txt",
        **{**WGD_FIT, "-o": tmp_path / "fit.txt", "--cn_type": 2, "--cn_max": 10,
           "--max_wgd": 2, "--wgd_rate": 0.01, "--wgd_shift_samples": "1,3"})])
    result.assert_ok()
    assert "no WGD in the data" not in result.stdout


@pytest.mark.parametrize("added_copies, warned", [(2, True), (5, False)],
                         ids=["one-wgd-each", "two-wgds-each"])
def test_wgd_shift_samples_warns_when_nested_wgds_exceed_the_wgds_of_a_sample(
        added_copies, warned, tmp_path, data_dir, cnetml, run):
    """"1,2,3;1,3" puts a second WGD below the first, so samples 1 and 3 lie below two.
    Adding 2 to the copy numbers of the three tumour samples gives each one WGD (mean copy
    number about 4, above the WGD cut-off 3); adding 5 gives two. Sample 2 has one WGD
    above it and is fine either way."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, cn = line.split()
        if int(sample) <= cli.NS:
            cn = str(int(cn) + added_copies)
        rows.append("\t".join([sample, chrom, site, cn]))
    cn_file = _write_gz(tmp_path / "wgd-cn.txt.gz", "\n".join(rows) + "\n")
    result = run([cnetml, *cli.cnetml_score_args(
        cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
        tree_file=data_dir / "tiny-tree.txt",
        **{**WGD_FIT, "-o": tmp_path / "fit.txt", "--cn_type": 2, "--cn_max": 10,
           "--max_wgd": 2, "--wgd_rate": 0.01, "--wgd_shift_samples": "1,2,3;1,3"})])
    result.assert_ok()
    for sample in (1, 3):
        message = f"sample {sample} is below 2 WGDs here but has only 1 in the data"
        assert (message in result.stdout) == warned
    assert "sample 2 is below" not in result.stdout
    assert "no WGD in the data" not in result.stdout


def test_wgd_shift_samples_keeps_the_wgd_multiplier_when_the_data_have_wgds(
        tmp_path, data_dir, cnetml, run):
    """With WGDs in the data the WGD chain is in the likelihood, so the WGD rate has a
    multiplier like the others and is reported. With --cn_type 2 that is dup, del and wgd."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, cn = line.split()
        if int(sample) <= cli.NS:
            cn = str(int(cn) + 5)
        rows.append("\t".join([sample, chrom, site, cn]))
    cn_file = _write_gz(tmp_path / "wgd-cn.txt.gz", "\n".join(rows) + "\n")
    result = run([cnetml, *cli.cnetml_score_args(
        cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
        tree_file=data_dir / "tiny-tree.txt",
        **{**WGD_FIT, "-o": tmp_path / "fit.txt", "--cn_type": 2, "--cn_max": 10,
           "--max_wgd": 2, "--wgd_rate": 0.01, "--wgd_shift_samples": "1,3"})])
    result.assert_ok()
    assert "No multiplier for" not in result.stdout

    fit = read_summary(tmp_path / "fit.txt.summary.txt")
    assert fit["n_wgd_multipliers"] == "3"
    assert fit["wgd_shift_rates_without_events"] == "NA"
    assert fit["wgd_rate_reference"] != "NA"
    rows = _table(tmp_path / "fit.txt.edge_rates.txt")
    assert all(row["wgd_m_wgd"] != "NA" and row["wgd_rate"] != "NA" for row in rows)


def test_edge_rates_with_na_rates_are_read_back_by_mode_4(tmp_path, data_dir, cnetml, run):
    """A rate without events in the data is NA in the edge-rate table. The table is the
    input of --edge_rate_file, so mode 4 has to read it: NA counts as a rate of 0."""
    fit = tmp_path / "fit.txt"
    run([cnetml, *_fit_on_tiny_tree(
        data_dir, fit, **{"--cn_type": 2, "--wgd_rate": 0.01, "--wgd_shift_samples": "1,3"})]).assert_ok()
    table = _table(tmp_path / "fit.txt.edge_rates.txt")
    assert {row["wgd_rate"] for row in table} == {"NA"}

    result = run([cnetml, *cli.cnetml_asr_args(
        cn_file=data_dir / "tiny-cn.txt.gz", times_file=data_dir / "tiny-rel-times.txt",
        tree_file=fit, out_file=tmp_path / "asr.txt",
        **{"--cn_type": 2, "--edge_rate_file": tmp_path / "fit.txt.edge_rates.txt"})])
    result.assert_ok()
    assert "Reading branch-specific rates from" in result.stdout
    assert "is not a number" not in result.stdout + result.stderr


@pytest.mark.parametrize("samples, message", [
    ("1,2", "has samples 1 2 3"),     # 1 and 2 are not a subtree without 3
    ("1,4", "not between 1 and 3"),
    ("1,3;", "Empty group"),
])
def test_wgd_shift_samples_that_are_not_a_subtree_are_refused(
        samples, message, tmp_path, data_dir, cnetml, run):
    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit.txt", **{"--wgd_shift_samples": samples})])
    assert_clean_rejection(result, mentions=message)


@pytest.mark.parametrize("setting", [
    {"--bsr_mode": 3, "--estmu": 0},   # WGD fixed plus the shift search: not yet
    {"--estmu": 0},
    {"-d": 2},
    {"--mode": 2},
    {"--constrained": 0},              # free branch lengths: multipliers not identifiable
])
def test_wgd_shift_samples_is_refused_outside_its_settings(
        setting, tmp_path, data_dir, cnetml, run):
    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit.txt",
        **{"--wgd_shift_samples": "1,3", **setting})])
    assert_clean_rejection(result, mentions="wgd_shift_samples")


@pytest.mark.parametrize("with_wgd", [False, True], ids=["no-wgd", "one-wgd"])
@pytest.mark.parametrize("is_bin", [0, 1])
def test_chromosome_only_bic_counts_chromosomes(is_bin, with_wgd, tmp_path,
                                               data_dir, cnetml, run):
    """--cn_type 1 (model 3) has no site-level likelihood: each chromosome
    adds one chromosome-level term, and the tree one WGD term if the data
    have WGDs. BIC's sample size is the number of scored chromosomes, read
    as sites or as bins, with or without a WGD: WGD is inferred from the
    same profiles, so its term does not add to n. Before, n counted the
    sites (50) or the merged segments (33). The one-WGD data add 2 to every
    tumour copy number (mean copy number about 4, above the WGD cut-off 3)."""
    cn_file = data_dir / "tiny-cn.txt.gz"
    wgd_args = {}
    if with_wgd:
        rows = []
        for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
            sample, chrom, site, cn = line.split()
            if int(sample) <= cli.NS:
                cn = str(int(cn) + 2)
            rows.append("\t".join([sample, chrom, site, cn]))
        cn_file = _write_gz(tmp_path / "one-wgd-cn.txt.gz", "\n".join(rows) + "\n")
        wgd_args = {"--cn_max": 8, "--wgd_rate": 0.0001}
    n_chromosomes = len({chrom for _, chrom, _, _ in read_copy_numbers(cn_file).rows})
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=cn_file,
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "-o": tmp_path / "fixed.txt", "--optim": 1, "--estmu": 0,
               "--bsr_mode": 3, "--rlc_criterion": 1, "-d": 3, "--cn_type": 1,
               "--is_bin": is_bin, "--chr_gain_rate": 0.001, "--chr_loss_rate": 0.001,
               **wgd_args},
        ),
    ]).assert_ok()

    assert f"maximum number of WGD events is {int(with_wgd)}" in result.stdout
    assert (f"information criteria: n={n_chromosomes} scored chromosomes "
            "in the likelihood") in result.stdout


def test_tree_search_writes_edge_rates(tmp_path, tiny_sim: Simulation,
                                       cnetml, run):
    out_file = tmp_path / "MaxL.txt"

    run([
        cnetml,
        *cli.cnetml_search_args(tiny_sim.cn, tiny_sim.times, out_file),
    ]).assert_ok()

    edge_rates = out_file.with_name(out_file.name + ".edge_rates.txt")
    assert edge_rates.is_file()

    lines = [line for line in edge_rates.read_text().splitlines() if line.strip()]
    header, rows = lines[0].split("\t"), lines[1:]

    assert header[0] == "eid"
    # One row per edge.
    assert len(rows) == 2 * EXPECTED_LEAVES - 2


def test_seg_file_is_written_not_read(tmp_path, tiny_sim: Simulation,
                                      cnetml, run):
    """--seg_file names an *output*, despite reading like an input.

    run-cnetml.sh points it at `<prefix>-segs.txt`, a file cnets never
    creates, which looks like a bug until you notice cnetml writes it. This
    test pins the direction down so nobody else has to work it out.
    """
    out_file = tmp_path / "MaxL.txt"
    seg_file = tmp_path / "does-not-exist-yet-segs.txt"

    assert not seg_file.exists()

    run([
        cnetml,
        *cli.cnetml_search_args(tiny_sim.cn, tiny_sim.times, out_file,
                                **{"--seg_file": seg_file}),
    ]).assert_ok()

    assert seg_file.is_file(), "cnetml did not write the --seg_file output"
    assert seg_file.stat().st_size > 0


def _search_outputs(out_dir, sim: Simulation, cnetml, run, threads: str,
                    **overrides) -> tuple[bytes, bytes]:
    """Run one seeded tree search with the given thread count; return the
    tree file and its summary sidecar as bytes."""
    out_dir.mkdir()
    out_file = out_dir / "MaxL.txt"
    run([
        cnetml,
        *cli.cnetml_search_args(sim.cn, sim.times, out_file, **overrides),
    ], env={"OMP_NUM_THREADS": threads}).assert_ok()

    summary = out_file.with_name(out_file.name + ".summary.txt")
    return out_file.read_bytes(), summary.read_bytes()


def test_same_seed_gives_the_same_tree_whatever_the_thread_count(
        tmp_path, tiny_sim: Simulation, cnetml, run):
    """The search is parallelised with OpenMP. Each thread optimises its own
    copy of a tree and no random number is drawn inside a parallel region,
    so the thread count must not change the answer -- the seed alone does.
    """
    outputs = [_search_outputs(tmp_path / f"threads-{threads}", tiny_sim,
                               cnetml, run, threads)
               for threads in ("1", "4")]

    assert outputs[0] == outputs[1], "the thread count changed the result"


@pytest.mark.slow
def test_hill_climbing_is_reproducible_across_thread_counts(tmp_path, cnets,
                                                            cnetml, run):
    """Hill climbing draws random numbers between its parallel sections
    (random start trees, then random perturbations of the best ones), so it
    is the search most likely to pick up a thread-order dependence. It needs
    at least 5 samples, hence its own simulation."""
    samples = 5
    simdir = tmp_path / "sim"
    simdir.mkdir()
    run([cnets, *cli.cnets_args(simdir, **{"-r": samples})]).assert_ok()
    sim = Simulation.at(simdir)

    outputs = [_search_outputs(tmp_path / f"threads-{threads}", sim, cnetml,
                               run, threads,
                               **{"--tree_search": 1, "-s": samples})
               for threads in ("1", "4")]

    assert outputs[0] == outputs[1], "the thread count changed the result"


# --------------------------------------------------------------------------
# Error handling
# --------------------------------------------------------------------------

def _write_gz(path, text: str):
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


def assert_clean_rejection(result, mentions: str):
    """The program refused the input with a message, rather than crashing.

    A crash also exits non-zero, so `returncode != 0` alone cannot tell the
    two apart: killed by a signal, subprocess reports a negative code
    (-11 for a segfault). This test once passed while cnetml segfaulted.
    """
    assert result.returncode > 0, (
        "expected a clean non-zero exit, got "
        + ("a crash (signal %d)" % -result.returncode if result.returncode < 0
           else "success")
        + "\n" + str(result)
    )
    assert mentions in result.stdout + result.stderr, (
        f"the error message does not mention {mentions!r}\n{result}"
    )


@pytest.mark.parametrize("problem", ["missing", "empty", "short-line"])
def test_unusable_input_file_is_rejected_with_a_message(tmp_path, data_dir,
                                                        cnetml, run, problem):
    """A missing file, an empty one, and a line with too few columns all used
    to reach code that indexes into the data (two of them segfaulted)."""
    cn_file = tmp_path / f"{problem}-cn.txt.gz"
    if problem == "empty":
        _write_gz(cn_file, "")
    elif problem == "short-line":
        _write_gz(cn_file, "1\t1\n")

    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=cn_file,
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
        ),
    ])

    assert_clean_rejection(result, mentions=str(cn_file))


def test_sample_count_larger_than_the_file_is_rejected(data_dir, cnetml, run):
    """`-s` larger than the number of samples in the file (here: the default
    `-s 5` on the 4-sample fixture) left samples without data, and cnetml
    segfaulted after "Reading data and group regions by chromosome". It
    must stop with a message that names the file and the missing sample.

    No sample-times file and no age constraint: the times reader already
    checks its own entry count against `-s`, which would mask this."""
    cn_file = data_dir / "tiny-cn.txt.gz"
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=cn_file,
            times_file=None,
            tree_file=data_dir / "tiny-tree.txt",
            **{"-s": cli.NS + 2, "--constrained": 0},
        ),
    ])

    assert_clean_rejection(result, mentions=str(cn_file))
    assert f"sample {cli.NS + 2} has no rows" in result.stdout + result.stderr, str(result)


@pytest.mark.parametrize("which", ["cn", "times", "tree"])
def test_a_file_without_a_final_newline_scores_the_same(tmp_path, data_dir,
                                                        cnetml, run, expected,
                                                        which):
    """The readers looped on `.eof()`, which drops a last line that has no
    newline after it: the last sample's time, the last edge of a tree, or
    the last site of the last sample read. The score must not depend on
    whether a file ends with a newline."""
    inputs = {
        "cn": data_dir / "tiny-cn.txt.gz",
        "times": data_dir / "tiny-rel-times.txt",
        "tree": data_dir / "tiny-tree.txt",
    }
    source = inputs[which]
    copy = tmp_path / source.name
    if which == "cn":
        with gzip.open(source, "rt") as handle:
            _write_gz(copy, handle.read().rstrip("\n"))
    else:
        copy.write_text(source.read_text().rstrip("\n"))
    inputs[which] = copy

    result = run([
        cnetml,
        *cli.cnetml_score_args(cn_file=inputs["cn"], times_file=inputs["times"],
                               tree_file=inputs["tree"]),
    ]).assert_ok()

    assert parse_scored_logl(result.stdout) == pytest.approx(
        expected["mode2_logl"]["tiny-tree.txt"], rel=LOGL_TOLERANCE), (
        f"the score changed when {source.name} lost its final newline"
    )


def test_more_wgds_than_max_wgd_is_rejected(tmp_path, data_dir, cnetml, run):
    """Tumour samples with a mean copy number above 6 count as two WGDs, but the
    model-3 WGD chain has only --max_wgd + 1 states (default 1). cnetml used to
    write the tip state past the end of the WGD table (a crash or silently
    wrong results); it must stop and point to --max_wgd. With --max_wgd 2 the
    same data run."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, cn = line.split()
        if int(sample) <= cli.NS:
            cn = str(int(cn) + 5)    # mean copy number about 7
        rows.append("\t".join([sample, chrom, site, cn]))
    cn_file = _write_gz(tmp_path / "two-wgd-cn.txt.gz", "\n".join(rows) + "\n")
    args = dict(cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / "tiny-tree.txt")
    model3 = {"-d": 3, "--cn_type": 2, "--cn_max": 10, "--wgd_rate": 0.01}

    result = run([cnetml, *cli.cnetml_score_args(**args, **model3)])
    assert_clean_rejection(result, mentions="--max_wgd")

    result = run([cnetml, *cli.cnetml_score_args(**args, **model3, **{"--max_wgd": 2})])
    assert result.returncode == 0, str(result)


def test_wgd_in_data_warns_when_cn_type_has_no_wgd(tmp_path, data_dir, cnetml, run):
    """--cn_type 3 builds no WGD chain, so a sample that looks like it has WGDs
    is fitted without them. cnetml runs, but says so."""
    rows = []
    for line in (data_dir / "tiny-cn.txt").read_text().splitlines():
        sample, chrom, site, cn = line.split()
        if int(sample) <= cli.NS:
            cn = str(int(cn) + 5)    # mean copy number about 7
        rows.append("\t".join([sample, chrom, site, cn]))
    cn_file = _write_gz(tmp_path / "two-wgd-cn.txt.gz", "\n".join(rows) + "\n")
    args = dict(cn_file=cn_file, times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / "tiny-tree.txt")

    result = run([cnetml, *cli.cnetml_score_args(**args, **{"-d": 3, "--cn_type": 3, "--cn_max": 10})])
    assert result.returncode == 0, str(result)
    assert "does not model WGD" in result.stdout


@pytest.mark.parametrize("epsilon", ["0", "-0.001", "nan", "inf"])
def test_loglh_epsilon_must_be_a_positive_number(data_dir, cnetml, run, epsilon):
    """The search stops refitting a tree, and restarts its perturbation count,
    only for a gain of at least --loglh_epsilon. With 0 an unchanged score
    counts as a gain, so the search never stops; it must refuse the value."""
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--loglh_epsilon": epsilon},
        ),
    ])
    assert_clean_rejection(result, mentions="--loglh_epsilon")
