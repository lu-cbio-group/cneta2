// Unit tests for pieces of the ML-RLC (bsr_mode=3) shift-edge search in
// optimization.hpp.
//
// The random-local-clock shift-edge search must never pick the trunk
// edge as a shift edge when estimate_bsr0_first=false, because that edge's
// rate is instead estimated directly as mu0 (see optimization.cpp around
// trunk_eid_bsr1). find_trunk_eid identifies the edge, get_active_bsr_eids
// excludes it from the candidate pool when asked to, and
// pick_best_improving is the comparison step that actually decides which
// candidate (trunk edge or otherwise) wins each round of the search.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "optimization.hpp"
#include "tree_op.hpp"

namespace {

std::string data_path(const std::string& name){
    return std::string(CNETA_TEST_DATA_DIR) + "/" + name;
}

const int NS = 3;
const int NLEAF = NS + 1;

}  // namespace

TEST_CASE("find_trunk_eid finds the length>0 edge leaving the root", "[optimization]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    int trunk_eid = find_trunk_eid(tree);

    REQUIRE(trunk_eid >= 0);
    REQUIRE(tree.edges[trunk_eid].start == tree.root_node_id);
    REQUIRE(tree.edges[trunk_eid].length > 0);

    // The root's other outgoing edge (the zero-length one, if it has one) is
    // not the trunk edge, even though it also starts at the root.
    for(int eid = 0; eid < (int)tree.edges.size(); ++eid){
        if(tree.edges[eid].start == tree.root_node_id && eid != trunk_eid){
            REQUIRE(tree.edges[eid].length == 0);
        }
    }
}

TEST_CASE("get_active_bsr_eids excludes the normal-sample edge", "[optimization]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    std::vector<int> active = get_active_bsr_eids(tree);

    for(int eid : active){
        REQUIRE_FALSE(tree.is_normal_sample_edge(eid));
    }
    // One normal-sample edge is excluded from the full edge set.
    REQUIRE(active.size() == tree.edges.size() - 1);
}

TEST_CASE("get_active_bsr_eids also excludes the trunk edge when asked", "[optimization]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    int trunk_eid = find_trunk_eid(tree);

    std::vector<int> active_with_trunk = get_active_bsr_eids(tree);
    std::vector<int> active_without_trunk = get_active_bsr_eids(tree, trunk_eid);

    // estimate_bsr0_first=true path: the trunk edge is a normal shift-edge candidate.
    REQUIRE(std::find(active_with_trunk.begin(), active_with_trunk.end(), trunk_eid)
            != active_with_trunk.end());

    // estimate_bsr0_first=false path: the trunk edge can never be picked as a shift
    // edge, because its rate is estimated directly as mu0 instead.
    REQUIRE(std::find(active_without_trunk.begin(), active_without_trunk.end(), trunk_eid)
            == active_without_trunk.end());
    REQUIRE(active_without_trunk.size() == active_with_trunk.size() - 1);
}

// pick_best_improving is the comparison step inside stepwise_search_shift_edges
// that actually decides which candidate edge (if any) gets added as a shift
// edge — see optimization.cpp:2424 (forward selection) and :2537 (backward
// removal). It takes already-computed scores rather than computing them
// itself, so it can be tested with hand-picked numbers instead of running a
// real likelihood optimization.

TEST_CASE("pick_best_improving requires beating the baseline by more than eps", "[optimization]"){
    double cur_score = 5.0;
    double eps = 1e-6;

    SECTION("a score exactly at cur_score + eps does not count as an improvement"){
        std::vector<char> evaluated{1};
        std::vector<double> scores{cur_score + eps};
        std::vector<int> ids{0};

        REQUIRE(pick_best_improving(1, evaluated, scores, ids, cur_score, eps) == -1);
    }

    SECTION("a score just above cur_score + eps is picked"){
        std::vector<char> evaluated{1};
        std::vector<double> scores{cur_score + eps * 2};
        std::vector<int> ids{0};

        REQUIRE(pick_best_improving(1, evaluated, scores, ids, cur_score, eps) == 0);
    }
}

TEST_CASE("pick_best_improving picks the highest-scoring candidate", "[optimization]"){
    // Candidate order in the arrays does not matter; index 1 has the best score.
    std::vector<char> evaluated{1, 1, 1};
    std::vector<double> scores{7.0, 9.0, 8.0};
    std::vector<int> ids{10, 11, 12};

    int best = pick_best_improving(3, evaluated, scores, ids, 5.0, 1e-6);

    REQUIRE(best == 1);
}

TEST_CASE("pick_best_improving skips candidates that were not evaluated", "[optimization]"){
    // Index 1 has the top score but was never evaluated (e.g. already selected
    // in a previous round), so index 2 should win instead.
    std::vector<char> evaluated{1, 0, 1};
    std::vector<double> scores{7.0, 9.0, 8.0};
    std::vector<int> ids{10, 11, 12};

    int best = pick_best_improving(3, evaluated, scores, ids, 5.0, 1e-6);

    REQUIRE(best == 2);
}

TEST_CASE("pick_best_improving returns -1 when nothing improves on the baseline", "[optimization]"){
    std::vector<char> evaluated{1, 1};
    std::vector<double> scores{3.0, 4.0};
    std::vector<int> ids{0, 1};

    int best = pick_best_improving(2, evaluated, scores, ids, 5.0, 1e-6);

    REQUIRE(best == -1);
}

// optimize_until repeats an optimiser step (in the tree search: a fit of all
// branch lengths) until the score reaches a target. The steps here are
// made-up sequences of scores, so no likelihood is computed.

TEST_CASE("optimize_until stops when a step no longer gains, even below the target", "[optimization]"){
    // A converged fit returns the same score every time, here 2e-13 below the
    // target (a rounding difference seen in a real search). Before, the loop
    // repeated the fit for ever.
    int calls = 0;
    auto step = [&](){ ++calls; return -1949.4073878340937; };

    double score = optimize_until(step, -1e30, -1949.4073878340935, 0.001);

    REQUIRE(score == -1949.4073878340937);
    REQUIRE(calls == 2);
}

TEST_CASE("optimize_until repeats the step while it gains, until the target is reached", "[optimization]"){
    std::vector<double> scores{-20.0, -15.0, -11.0, -9.5, -9.0};
    int calls = 0;
    auto step = [&](){ return scores[calls++]; };

    double score = optimize_until(step, -1e30, -10.0, 0.001);

    REQUIRE(score == -9.5);
    REQUIRE(calls == 4);
}

TEST_CASE("optimize_until does not run the step when the score already reaches the target", "[optimization]"){
    int calls = 0;
    auto step = [&](){ ++calls; return 0.0; };

    REQUIRE(optimize_until(step, -5.0, -6.0, 0.001) == -5.0);
    REQUIRE(calls == 0);
}

TEST_CASE("pick_best_improving decides whether the trunk edge is picked as a shift edge",
          "[optimization]"){
    // Mirrors the forward-selection call inside stepwise_search_shift_edges:
    // the trunk edge is just another candidate id competing on score. Scores
    // here are made up by hand -- in the real search they would come from
    // compute_rlc_ic on a real likelihood run.
    const int trunk_index = 0;
    const int trunk_id = 4;  // matches find_trunk_eid's result on tiny-tree.txt

    SECTION("Trunk edge scores clearly higher than every other candidate: the trunk edge is picked"){
        std::vector<char> evaluated{1, 1, 1};
        std::vector<double> scores{10.0, 6.0, 7.0};
        std::vector<int> ids{trunk_id, 1, 2};

        int best = pick_best_improving(3, evaluated, scores, ids, 5.0, 1e-6);

        REQUIRE(best == trunk_index);
    }

    SECTION("Trunk edge ties with another candidate but has the larger id: the trunk edge loses the tie"){
        std::vector<char> evaluated{1, 1};
        std::vector<int> ids{trunk_id, 1};  // trunk_id (4) > 1
        std::vector<double> scores{9.0, 9.0};

        int best = pick_best_improving(2, evaluated, scores, ids, 5.0, 1e-6);

        REQUIRE(best != trunk_index);
        REQUIRE(ids[best] == 1);
    }

    SECTION("Trunk edge ties with another candidate but has the smaller id: the trunk edge wins the tie"){
        std::vector<char> evaluated{1, 1};
        std::vector<int> ids{trunk_id, 9};  // trunk_id (4) < 9
        std::vector<double> scores{9.0, 9.0};

        int best = pick_best_improving(2, evaluated, scores, ids, 5.0, 1e-6);

        REQUIRE(best == trunk_index);
    }
}

TEST_CASE("compute_rlc_ic counts the shared parameters in AICc only", "[optimization]"){
    // 1000 sites, two rate types per edge, K=2 shift edges and 7 shared parameters
    // (5 node ages + 2 reference rates): AIC and BIC see k = 4, AICc sees k = 11.
    RlcIC ic = compute_rlc_ic(1000.0, 2, 2, 1000, 0, 7);

    REQUIRE(ic.raw_logL == -1000.0);
    REQUIRE(ic.aic == Catch::Approx(2008.0));
    REQUIRE(ic.bic == Catch::Approx(2000.0 + 4.0 * std::log(1000.0)));
    REQUIRE(ic.aicc == Catch::Approx(2022.0 + 2.0 * 11.0 * 12.0 / 988.0));
    REQUIRE(ic.score == -ic.aic);

    SECTION("BIC drives the score when asked, AICc stays the same"){
        RlcIC by_bic = compute_rlc_ic(1000.0, 2, 2, 1000, 1, 7);

        REQUIRE(by_bic.score == -by_bic.bic);
        REQUIRE(by_bic.aicc == Catch::Approx(ic.aicc));
    }

    SECTION("Without shared parameters AICc is the plain correction of AIC"){
        RlcIC plain = compute_rlc_ic(1000.0, 2, 2, 1000, 0, 0);

        REQUIRE(plain.aicc == Catch::Approx(2008.0 + 2.0 * 4.0 * 5.0 / 995.0));
    }

    SECTION("AICc is NaN when the sample is too small for its correction"){
        RlcIC tiny = compute_rlc_ic(1000.0, 2, 2, 12, 0, 7);  // n - k_full - 1 == 0

        REQUIRE(std::isnan(tiny.aicc));
        REQUIRE(tiny.aic == Catch::Approx(2008.0));
    }
}

// The constrained fit (--constrained 1) varies the root age and one ratio per
// other internal node; update_edges_from_ratios turns them into branch lengths.
// Its lower bound on the root age is get_min_root_age, so every root age the
// optimiser can try must give a tree whose branches are all at least BLEN_MIN.
TEST_CASE("At the lowest root age every branch is still at least BLEN_MIN, whatever the ratios", "[optimization]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    std::vector<int> knodes = get_inodes_bottom_up(tree, 0);
    double min_root = tree.get_min_root_age();
    // Sample 3 was taken 4 years before the others and is two branches below
    // the tumour MRCA (7 -> 6 -> 3): 0.001 for each of those branches, 0.001
    // for the MRCA's branch to the root and 0.001 that the ratios keep spare.
    REQUIRE(min_root == Catch::Approx(4.0 + 4 * BLEN_MIN));

    for(double ratio : {MIN_RATIO, 0.5, MAX_RATIO}){
        std::vector<double> ratios = tree.get_ratio_from_age();
        ratios[0] = min_root;
        for(size_t i = 1; i < ratios.size(); ++i) ratios[i] = ratio;

        tree.update_edges_from_ratios(ratios, knodes);

        REQUIRE(tree.nodes[tree.root_node_id].age == Catch::Approx(min_root));
        for(int eid = 0; eid < (int)tree.edges.size(); ++eid){
            if(tree.is_normal_sample_edge(eid)) continue;   // length 0 by design
            REQUIRE(tree.edges[eid].length >= BLEN_MIN - 1e-10);
        }
    }
}
