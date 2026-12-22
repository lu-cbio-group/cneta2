// Unit tests for the tree helpers in tree_op.cpp / evo_tree.cpp.
//
// The tree-string functions deserve the most attention: tree search uses them
// to decide whether two candidate topologies are the same, so a change in
// their behaviour silently changes which trees get explored.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <fstream>
#include <set>
#include <string>
#include <vector>

#include "tree_op.hpp"

namespace {

std::string data_path(const std::string& name){
    return std::string(CNETA_TEST_DATA_DIR) + "/" + name;
}

const int NS = 3;        // tumour regions in the fixture
const int NLEAF = NS + 1;  // plus the normal sample

}  // namespace

TEST_CASE("get_tree_height returns the largest node time", "[tree_op]"){
    std::vector<double> node_times{0.0, 3.5, 1.25, 7.0, 2.0};

    REQUIRE_THAT(get_tree_height(node_times),
                 Catch::Matchers::WithinRel(7.0, 1e-12));
}

TEST_CASE("get_total_time discounts the last sampling time", "[tree_op]"){
    // Height measured to the last sample, minus how long after the first
    // sample that last one was taken.
    std::vector<double> node_times{0.0, 3.5, 7.0};

    REQUIRE_THAT(get_total_time(node_times, 2.0),
                 Catch::Matchers::WithinRel(5.0, 1e-12));
    REQUIRE_THAT(get_total_time(node_times, 0.0),
                 Catch::Matchers::WithinRel(7.0, 1e-12));
}

TEST_CASE("get_first_sample finds the earliest sampled region", "[tree_op]"){
    // tobs holds times relative to the first sample, so the first sample is
    // the entry equal to zero.
    REQUIRE(get_first_sample(std::vector<double>{0.0, 4.0, 4.0}) == 0);
    REQUIRE(get_first_sample(std::vector<double>{4.0, 0.0, 2.0}) == 1);

    // No zero entry means no first sample could be identified.
    REQUIRE(get_first_sample(std::vector<double>{1.0, 4.0, 2.0}) == -1);
}

TEST_CASE("read_tree_info loads the fixture tree", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    REQUIRE(tree.nleaf == NLEAF);
    // A rooted binary tree on n leaves has 2n-2 edges.
    REQUIRE(tree.edges.size() == static_cast<size_t>(2 * NLEAF - 2));
    // ... and 2n-1 nodes.
    REQUIRE(tree.nodes.size() == static_cast<size_t>(2 * NLEAF - 1));
}

TEST_CASE("is_blen_valid rejects negative branch lengths", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    SECTION("the fixture tree is valid as read"){
        REQUIRE(is_blen_valid(tree));
    }

    SECTION("flipping one branch negative makes it invalid"){
        tree.edges[0].length = -1.0;
        REQUIRE_FALSE(is_blen_valid(tree));
    }
}

TEST_CASE("edge lengths agree with node times", "[tree_op]"){
    // Every edge must span exactly the time between the nodes it connects.
    // Optimisation updates times and lengths separately, so this consistency
    // is worth stating explicitly.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    std::vector<double> times = tree.get_node_times();

    for(const auto& e : tree.edges){
        const double span = times[e.end] - times[e.start];
        INFO("edge " << e.start << " -> " << e.end);
        REQUIRE_THAT(e.length, Catch::Matchers::WithinAbs(span, 1e-9));
    }
}

TEST_CASE("tree strings ignore the order edges are listed in", "[tree_op]"){
    // tiny-tree-shuffled.txt holds exactly the same topology and branch
    // lengths as tiny-tree.txt, with the edge rows in a different order.
    //
    // Note it is order_tree_string_uniq() that supplies the invariance:
    // create_tree_string_uniq() emits the root's two children in whatever
    // order they were stored, so the two must be used together. That pairing
    // is the contract tree search relies on.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    evo_tree shuffled = read_tree_info(data_path("tiny-tree-shuffled.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            == order_tree_string_uniq(create_tree_string_uniq(shuffled)));
}

TEST_CASE("different topologies give different tree strings", "[tree_op]"){
    // Without this, tree search could treat two genuinely distinct
    // topologies as already-visited and skip one.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    evo_tree other = read_tree_info(data_path("tiny-tree-alt.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            != order_tree_string_uniq(create_tree_string_uniq(other)));
}

// The next three cases guard against a fixed bug: order_tree_string_uniq()
// used to sort before skipping the empty string left by the trailing ':'.
// Sorting moves that empty string to the front, so the loop dropped the
// lexicographically largest node instead, leaving a leading ':', one node
// short, and losing another node on every further pass.
TEST_CASE("order_tree_string_uniq is idempotent", "[tree_op]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    const std::string once = order_tree_string_uniq(create_tree_string_uniq(tree));
    REQUIRE(order_tree_string_uniq(once) == once);
}

TEST_CASE("canonical tree strings keep every node", "[tree_op]"){
    // One entry per node: tips 1-4, root 5 with its children in order, then
    // the two inner nodes, named after the tips below them.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    REQUIRE(order_tree_string_uniq(create_tree_string_uniq(tree))
            == "1:2:3:4:5;4;7:n_1-3;1;3:n_2-[n_1-3];2;n_1-3:");
}

TEST_CASE("canonical tree strings contain no empty component", "[tree_op]"){
    // A leading ':' or a '::' is an empty component, which is what the bug
    // left in place of the node it dropped.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);

    const std::string canonical =
        order_tree_string_uniq(create_tree_string_uniq(tree));

    INFO("canonical string: " << canonical);
    REQUIRE_FALSE(canonical.empty());
    REQUIRE(canonical.front() != ':');
    REQUIRE(canonical.find("::") == std::string::npos);
}

// --------------------------------------------------------------------------
// Copying a tree, and the neighbour lists used by NNI
// --------------------------------------------------------------------------
//
// generate_neighbors() gives each node a list of Neighbor objects, which the
// node frees in its destructor. A copy of a tree must not share them, or both
// trees free the same objects.

namespace {

size_t count_neighbours(const evo_tree& tree){
    size_t n = 0;
    for(const auto& node : tree.nodes) n += node.neighbors.size();
    return n;
}

// True if every neighbour points at a node of this tree.
bool neighbours_point_into(const evo_tree& tree){
    std::set<const Node*> own;
    for(const auto& node : tree.nodes) own.insert(&node);
    for(const auto& node : tree.nodes){
        for(const Neighbor* nei : node.neighbors){
            if(own.count(nei->node) == 0) return false;
        }
    }
    return true;
}

}  // namespace

TEST_CASE("assigning a tree does not share its neighbours", "[evo_tree]"){
    evo_tree source = read_tree_info(data_path("tiny-tree.txt"), NS);
    source.generate_neighbors();
    const size_t built = count_neighbours(source);
    REQUIRE(built > 0);

    // The target has neighbours of its own, like a kept tree that tree
    // search overwrites with a better one.
    evo_tree target = read_tree_info(data_path("tiny-tree-alt.txt"), NS);
    target.generate_neighbors();
    REQUIRE(create_tree_string_uniq(target) != create_tree_string_uniq(source));

    target = source;

    // The tree is copied; the neighbours are not. The source keeps its own.
    REQUIRE(create_tree_string_uniq(target) == create_tree_string_uniq(source));
    REQUIRE(count_neighbours(target) == 0);
    REQUIRE(count_neighbours(source) == built);
    REQUIRE(neighbours_point_into(source));

    // The target can build its own again.
    target.generate_neighbors();
    REQUIRE(count_neighbours(target) == built);
    REQUIRE(neighbours_point_into(target));
}

TEST_CASE("copying a tree does not copy its neighbours", "[evo_tree]"){
    evo_tree source = read_tree_info(data_path("tiny-tree.txt"), NS);
    source.generate_neighbors();

    evo_tree copy(source);

    REQUIRE(create_tree_string_uniq(copy) == create_tree_string_uniq(source));
    REQUIRE(count_neighbours(copy) == 0);
    REQUIRE(count_neighbours(source) > 0);
}

TEST_CASE("assigning a tree to itself changes nothing", "[evo_tree]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();
    const std::string before = create_tree_string_uniq(tree);
    const size_t built = count_neighbours(tree);

    evo_tree& same = tree;
    tree = same;

    REQUIRE(create_tree_string_uniq(tree) == before);
    REQUIRE(count_neighbours(tree) == built);
    REQUIRE(neighbours_point_into(tree));
}

// --------------------------------------------------------------------------
// The kept trees in the last stage of hill climbing
// --------------------------------------------------------------------------

namespace {

// Three kept trees, scores -10 (best), -20, -30 (worst), stored out of
// order so that tree index and rank differ.
struct KeptTrees {
    std::vector<evo_tree> trees;
    std::vector<double> scores{-20.0, -10.0, -30.0};
    std::vector<int> order{1, 0, 2};   // best first

    KeptTrees(){
        evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
        for(double s : scores){
            tree.score = s;
            trees.push_back(tree);
        }
    }
};

evo_tree candidate_with_score(double score){
    evo_tree tree = read_tree_info(data_path("tiny-tree-alt.txt"), NS);
    tree.score = score;
    return tree;
}

}  // namespace

TEST_CASE("a tree better than the worst kept tree replaces the worst", "[tree_op]"){
    KeptTrees kept;
    const evo_tree candidate = candidate_with_score(-15.0);

    REQUIRE_FALSE(replace_worst_kept_tree(kept.trees, kept.scores, kept.order, candidate));

    REQUIRE(kept.scores == std::vector<double>{-20.0, -10.0, -15.0});
    REQUIRE(kept.trees[2].score == -15.0);
    REQUIRE(create_tree_string_uniq(kept.trees[2]) == create_tree_string_uniq(candidate));
    REQUIRE(kept.order == std::vector<int>{1, 2, 0});
}

TEST_CASE("a new best tree replaces the worst and is reported", "[tree_op]"){
    KeptTrees kept;
    const evo_tree candidate = candidate_with_score(-5.0);

    REQUIRE(replace_worst_kept_tree(kept.trees, kept.scores, kept.order, candidate));

    // The former best tree is still kept.
    REQUIRE(kept.scores == std::vector<double>{-20.0, -10.0, -5.0});
    REQUIRE(kept.order == std::vector<int>{2, 1, 0});
}

TEST_CASE("a second replacement finds the worst tree at its new position", "[tree_op]"){
    KeptTrees kept;

    // After the first replacement the worst tree (-20) is tree 0, ranked last.
    REQUIRE_FALSE(replace_worst_kept_tree(kept.trees, kept.scores, kept.order, candidate_with_score(-15.0)));
    REQUIRE(kept.order == std::vector<int>{1, 2, 0});

    // Tree 0 is replaced; the best tree (-10, tree 1) is kept.
    REQUIRE_FALSE(replace_worst_kept_tree(kept.trees, kept.scores, kept.order, candidate_with_score(-12.0)));
    REQUIRE(kept.scores == std::vector<double>{-12.0, -10.0, -15.0});
    REQUIRE(kept.order == std::vector<int>{1, 0, 2});

    // The stored trees moved with their scores, and tree 1 is still the original best tree.
    REQUIRE(kept.trees[0].score == -12.0);
    REQUIRE(kept.trees[1].score == -10.0);
    REQUIRE(kept.trees[2].score == -15.0);
    const evo_tree original = read_tree_info(data_path("tiny-tree.txt"), NS);
    REQUIRE(create_tree_string_uniq(kept.trees[1]) == create_tree_string_uniq(original));
}

TEST_CASE("a tree worse than every kept tree changes nothing", "[tree_op]"){
    KeptTrees kept;
    const evo_tree candidate = candidate_with_score(-40.0);

    REQUIRE_FALSE(replace_worst_kept_tree(kept.trees, kept.scores, kept.order, candidate));

    REQUIRE(kept.scores == std::vector<double>{-20.0, -10.0, -30.0});
    REQUIRE(kept.order == std::vector<int>{1, 0, 2});
}

TEST_CASE("the perturbation count starts again only after the best score gains min_gain", "[tree_op]"){
    double count_start = -100.0;

    // Gains smaller than 0.001 add up until together they reach it.
    REQUIRE_FALSE(restart_perturbation_count(-99.9996, count_start, 0.001));
    REQUIRE_FALSE(restart_perturbation_count(-99.9992, count_start, 0.001));
    REQUIRE(restart_perturbation_count(-99.9989, count_start, 0.001));
    REQUIRE(count_start == -99.9989);

    // The next gain is measured from the new start.
    REQUIRE_FALSE(restart_perturbation_count(-99.9985, count_start, 0.001));
    REQUIRE(count_start == -99.9989);
}

TEST_CASE("delete_neighbors empties every node, and they can be rebuilt", "[evo_tree]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();
    const size_t built = count_neighbours(tree);
    REQUIRE(built > 0);

    tree.delete_neighbors();
    REQUIRE(count_neighbours(tree) == 0);

    tree.delete_neighbors();   // a second call does nothing
    REQUIRE(count_neighbours(tree) == 0);

    tree.generate_neighbors();
    REQUIRE(count_neighbours(tree) == built);
    REQUIRE(neighbours_point_into(tree));
}

namespace {

// Five samples: ((1,2),(3,(4,5))). Nodes are 0-based: samples 0-4, normal 5, root 6,
// internal nodes 7-10.
evo_tree five_sample_tree(){
    std::vector<edge> edges{
        edge(0, 6, 5, 0), edge(1, 6, 7, 1),   // root to normal, trunk
        edge(2, 7, 8, 1), edge(3, 7, 9, 1),   // to (1,2) and (3,(4,5))
        edge(4, 8, 0, 1), edge(5, 8, 1, 1),   // to samples 1, 2
        edge(6, 9, 2, 1), edge(7, 9, 10, 1),  // to sample 3 and (4,5)
        edge(8, 10, 3, 1), edge(9, 10, 4, 1), // to samples 4, 5
    };
    return evo_tree(6, edges);
}

}  // namespace

TEST_CASE("parse_wgd_shift_samples reads 1-based groups separated by ;", "[tree_op]"){
    std::vector<std::vector<int>> groups = parse_wgd_shift_samples("3,4,5; 1", 5);

    REQUIRE(groups == std::vector<std::vector<int>>{{2, 3, 4}, {0}});
    REQUIRE_THROWS(parse_wgd_shift_samples("3,6", 5));    // no sample 6
    REQUIRE_THROWS(parse_wgd_shift_samples("3,3", 5));    // sample given twice
    REQUIRE_THROWS(parse_wgd_shift_samples("3,4;", 5));   // empty group
    REQUIRE_THROWS(parse_wgd_shift_samples("3,a", 5));
}

TEST_CASE("parse_wgd_shift_samples refuses a trailing comma", "[tree_op]"){
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,4,", 5), Catch::Matchers::ContainsSubstring("Empty entry"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,4,;1", 5), Catch::Matchers::ContainsSubstring("Empty entry"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("1;3,4, ", 5), Catch::Matchers::ContainsSubstring("Empty entry"));
}

TEST_CASE("get_wgd_shift_groups: the edges below the WGD use its multipliers", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    WGD_SHIFT_GROUPS g = get_wgd_shift_groups(tree, {{2, 3, 4}});

    REQUIRE(g.wgd_node == std::vector<int>{9});
    // edge 3 has the WGD and keeps its rates; edges 6-9 are below it
    REQUIRE(g.edge_group == std::vector<int>{-1, -1, -1, -1, -1, -1, 0, 0, 0, 0});
}

TEST_CASE("get_wgd_shift_groups: separate WGDs each have their own multipliers", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    WGD_SHIFT_GROUPS g = get_wgd_shift_groups(tree, {{0, 1}, {3, 4}});

    REQUIRE(g.wgd_node == std::vector<int>{8, 10});
    REQUIRE(g.edge_group == std::vector<int>{-1, -1, -1, -1, 0, 0, -1, -1, 1, 1});
}

TEST_CASE("get_wgd_shift_groups: a later WGD in a lineage adds no multipliers", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    WGD_SHIFT_GROUPS g = get_wgd_shift_groups(tree, {{3, 4}, {2, 3, 4}});

    REQUIRE(g.wgd_node == std::vector<int>{10, 9});
    // edges 8 and 9 are below both WGDs and use the higher one (the second)
    REQUIRE(g.edge_group == std::vector<int>{-1, -1, -1, -1, -1, -1, 1, 1, 1, 1});
}

TEST_CASE("get_wgd_shift_groups: the outer WGD wins whichever order the groups are given in", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    // the same two WGDs as above, the outer one first
    WGD_SHIFT_GROUPS g = get_wgd_shift_groups(tree, {{2, 3, 4}, {3, 4}});

    REQUIRE(g.wgd_node == std::vector<int>{9, 10});
    REQUIRE(g.edge_group == std::vector<int>{-1, -1, -1, -1, -1, -1, 0, 0, 0, 0});
}

TEST_CASE("parse_wgd_shift_samples names what is wrong with the text", "[tree_op]"){
    using Catch::Matchers::ContainsSubstring;

    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,6", 5),
        ContainsSubstring("Sample 6 in --wgd_shift_samples group '3,6' is not between 1 and 5"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("0,3", 5), ContainsSubstring("Sample 0 in"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,3", 5),
        ContainsSubstring("Sample 3 is given twice in --wgd_shift_samples group '3,3'"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,4;", 5),
        ContainsSubstring("Empty group in --wgd_shift_samples '3,4;'"));
    REQUIRE_THROWS_WITH(parse_wgd_shift_samples("3,a", 5),
        ContainsSubstring("Invalid integer 'a' in --wgd_shift_samples group '3,a'"));
}

TEST_CASE("get_wgd_shift_groups: a WGD on a terminal branch has no edges below it", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    WGD_SHIFT_GROUPS g = get_wgd_shift_groups(tree, {{2}});

    REQUIRE(g.wgd_node == std::vector<int>{2});
    REQUIRE(g.edge_group == std::vector<int>(10, -1));
}

TEST_CASE("get_wgd_shift_groups: samples that are not one subtree are refused", "[tree_op]"){
    evo_tree tree = five_sample_tree();

    // the smallest subtree with samples 3 and 4 also has sample 5
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{2, 3}}),
        Catch::Matchers::ContainsSubstring("has samples 3 4 5"));
    // the same WGD twice, with the samples in another order
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{0, 1}, {1, 0}}),
        Catch::Matchers::ContainsSubstring("A WGD is given twice"));
}

TEST_CASE("get_wgd_shift_groups: an id that is not a sample of the tree is refused", "[tree_op]"){
    evo_tree tree = five_sample_tree();   // samples 0-4; leaf 5 is the normal sample

    // called directly, without parse_wgd_shift_samples, so the ids are not checked before
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{5}}), Catch::Matchers::ContainsSubstring("between 1 and 5"));   // normal sample
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{7}}), Catch::Matchers::ContainsSubstring("between 1 and 5"));   // internal node
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{-1}}), Catch::Matchers::ContainsSubstring("between 1 and 5"));
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{0, 9}}), Catch::Matchers::ContainsSubstring("between 1 and 5"));
    REQUIRE_THROWS_WITH(get_wgd_shift_groups(tree, {{}}), Catch::Matchers::ContainsSubstring("no samples"));
}
