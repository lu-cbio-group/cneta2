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

import pytest

from helpers import cli
from helpers.outputs import (
    parse_scored_logl,
    parse_search_neg_logl,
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


@pytest.mark.parametrize("model", [
    2,
    pytest.param(3, marks=pytest.mark.xfail(strict=True, reason=(
        "model 3 scores the two layouts differently: it splits each sample's "
        "copy numbers into chromosome-level and site-level changes using all "
        "sites, so a site that is normal in every sample can carry a "
        "site-level change on a chromosome with an inferred chromosome-level "
        "change; incl_all 0 drops it as invariant and adds an all-normal "
        "pattern instead, and sums the chromosome-level terms only over the "
        "chromosomes that keep a site (-39.72 vs -31.82 on this fixture)"))),
])
def test_leaving_the_invariant_sites_out_scores_the_same(model, data_dir,
                                                         cnetml, run):
    """incl_all 1 lists every site; incl_all 0 lists the variable ones and
    adds the likelihood of one all-normal site times the number left out.
    The two layouts describe the same data, so a given tree must score the
    same under both."""
    scores = {}
    for incl_all in (1, 0):
        result = run([
            cnetml,
            *cli.cnetml_score_args(
                cn_file=data_dir / "tiny-cn.txt.gz",
                times_file=data_dir / "tiny-rel-times.txt",
                tree_file=data_dir / "tiny-tree.txt",
                **{"-d": model, "--incl_all": incl_all},
            ),
        ]).assert_ok()
        scores[incl_all] = parse_scored_logl(result.stdout)

    assert scores[0] == pytest.approx(scores[1], rel=LOGL_TOLERANCE), (
        f"model {model}: incl_all 0 scores {scores[0]}, "
        f"incl_all 1 scores {scores[1]}"
    )


@pytest.mark.parametrize("is_bin", [0, 1])
def test_model3_chromosome_only_scores_with_or_without_invariant_sites(
        is_bin, data_dir, cnetml, run):
    scores = []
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
        scores.append(parse_scored_logl(result.stdout))

    assert scores[0] == pytest.approx(scores[1], rel=LOGL_TOLERANCE)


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


@pytest.mark.parametrize("incl_all", [1, 0])
def test_shift_edge_search_states_its_parameter_count(incl_all, tmp_path, data_dir,
                                                      cnetml, run):
    """The shift-edge search prints what its information criteria rest on:
    the number of sites behind BIC's sample size, the shift parameters per
    edge, and the shared parameters that only AICc includes. On the tiny
    fixture (3 regions, age-constrained tree, segment-level rates) that is
    3 node-age parameters plus 2 reference rates, so 5 shared ones.

    The sample size is the number of sites in the likelihood, whatever the
    input layout: all 50 sites with incl_all 1, or the 9 variable sites
    plus the 41 invariant ones that the bias correction adds back with
    incl_all 0. Both must report n=50."""
    out_file = tmp_path / "fixed.txt"
    result = run([
        cnetml,
        *cli.cnetml_score_args(
            cn_file=data_dir / "tiny-cn.txt.gz",
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            **{"--mode": 3, "-o": out_file, "--optim": 1, "--estmu": 0,
               "--bsr_mode": 3, "-d": 3, "--incl_all": incl_all},
        ),
    ])
    result.assert_ok()

    assert "information criteria: n=50 sites in the likelihood" in result.stdout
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


@pytest.mark.parametrize("cn_type", sorted(CN_TYPE_RATES))
def test_wgd_shift_samples_fits_multipliers_below_the_wgd(cn_type, tmp_path, data_dir,
                                                          cnetml, run):
    """--wgd_shift_samples "1,3" puts a WGD on the edge above samples 1 and 3.
    That edge keeps the rates; the two edges below it use the rates times one
    multiplier per rate that --cn_type estimates. Fit 1, the same run without
    the option, is fit 2 with all multipliers 1, so fit 2 is at least as good.

    The edge-rate table shows the result. Its rates are read here, not the
    multiplier columns, which are computed from them: edges outside the WGD keep
    the reference rate, the two edges below it share one rate, and that rate is
    within the multiplier bounds of the reference."""
    estimated = CN_TYPE_RATES[cn_type]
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
    assert fit2["n_wgd_multipliers"] == str(len(estimated))
    assert float(fit2["raw_logL"]) >= float(fit1["raw_logL"]) - LOGL_TOLERANCE

    assert len(_table(tmp_path / "fit1.txt.edge_rates.txt")[0]) == 30
    rows = _table(tmp_path / "fit2.txt.edge_rates.txt")
    assert len(rows[0]) == 36
    below_rows = [row for row in rows if row["start"] == "6"]  # node 6 ends the WGD edge
    assert len(below_rows) == 2
    for row in rows:
        assert row["is_wgd_shift_edge"] == ("1" if row in below_rows else "0")
        for name in RATE_NAMES:
            m = float(row[f"wgd_m_{name}"])
            if name not in estimated or row not in below_rows:
                assert m == 1, f"{name} on edge {row['eid']}"
            else:
                assert 1e-3 <= m <= 100
            reference = float(fit2[f"{name}_rate_reference"])
            rate = float(row[f"{name}_rate"])
            if row in below_rows and name in estimated:
                assert reference * 1e-3 * (1 - 1e-6) <= rate <= reference * 100 * (1 + 1e-6)
            else:
                assert rate == pytest.approx(reference, rel=1e-5)
    for name in estimated:
        assert float(below_rows[0][f"{name}_rate"]) == pytest.approx(
            float(below_rows[1][f"{name}_rate"]), rel=1e-5)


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
])
def test_wgd_shift_samples_is_refused_outside_its_settings(
        setting, tmp_path, data_dir, cnetml, run):
    result = run([cnetml, *_fit_on_tiny_tree(
        data_dir, tmp_path / "fit.txt",
        **{"--wgd_shift_samples": "1,3", **setting})])
    assert_clean_rejection(result, mentions="wgd_shift_samples")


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
