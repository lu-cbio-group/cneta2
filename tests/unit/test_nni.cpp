// Unit tests for the NNI checks in nni.cpp.
//
// An NNI on the inner branch u -> v moves v's sibling c under v. In a dated
// tree that is only possible when v is older than c, so is_valid_NNI compares
// the age of v with the age of its sibling. If it compares v with itself
// instead, the difference is 0 and the branch is never used by tree search.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "nni.hpp"
#include "tree_op.hpp"

namespace {

std::string data_path(const std::string& name){
    return std::string(CNETA_TEST_DATA_DIR) + "/" + name;
}

const int NS = 3;   // tumour regions in the fixture

// In tiny-tree.txt (0-based IDs) node 6 has children 5 (inner) and 1 (a
// tip). The branch 6 -> 5 is the only inner branch that NNI can use: the
// root (4) has only two neighbours.
const int U = 6;
const int V = 5;
const int SIBLING = 1;

}  // namespace

TEST_CASE("is_valid_NNI compares a child with its sibling, in either order", "[nni]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    REQUIRE(tree.nodes[U].daughters.size() == 2);
    // v is about 18 years older than its sibling, so the NNI is possible.
    REQUIRE(tree.nodes[V].age - tree.nodes[SIBLING].age > 1.0);

    const Branch branch(&tree.nodes[U], &tree.nodes[V]);

    SECTION("daughters as read"){
        REQUIRE(is_valid_NNI(tree, branch));
    }

    SECTION("daughters in the other order"){
        std::swap(tree.nodes[U].daughters[0], tree.nodes[U].daughters[1]);
        REQUIRE(is_valid_NNI(tree, branch));
    }
}

TEST_CASE("is_valid_NNI rejects a child that is younger than its sibling", "[nni]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    // Only the ages are read by the check, so make the sibling older than v.
    tree.nodes[SIBLING].age = tree.nodes[V].age + 1.0;

    const Branch branch(&tree.nodes[U], &tree.nodes[V]);
    REQUIRE_FALSE(is_valid_NNI(tree, branch));

    std::swap(tree.nodes[U].daughters[0], tree.nodes[U].daughters[1]);
    REQUIRE_FALSE(is_valid_NNI(tree, branch));
}

TEST_CASE("save and restore keep each branch length on its own edge after an NNI", "[nni]"){
    // An NNI moves neighbours together with their old edge IDs, so after it a
    // neighbour's ID can name another edge. Hill climbing saves the branch
    // lengths before trying several NNIs and restores them if the tree got
    // worse; the lengths must come back on the same edges. With --constrained 1
    // the NNI sets the new lengths on both the edges and the neighbours; with
    // --constrained 0 the neighbours keep their old lengths until the next fit.
    const int cons = GENERATE(1, 0);
    INFO("constrained " << cons);
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();

    // NNI on U -> V: V's child A and U's other child (SIBLING) swap places.
    const int A = 2;
    NNIMove move;
    move.node1 = &tree.nodes[U];
    move.node2 = &tree.nodes[V];
    move.node1Nei_it = tree.nodes[U].findNeighborIt(&tree.nodes[SIBLING]);
    move.node2Nei_it = tree.nodes[V].findNeighborIt(&tree.nodes[A]);
    do_one_NNI(tree, move, cons);

    // The two edges the NNI changed have different lengths, so a swap shows.
    const int e_ua = tree.get_edge_id(U, A);
    const int e_vc = tree.get_edge_id(V, SIBLING);
    REQUIRE(std::abs(tree.edges[e_ua].length - tree.edges[e_vc].length) > 0.1);

    std::vector<double> before;
    for(const auto& e : tree.edges) before.push_back(e.length);

    DoubleVector lenvec;
    save_branch_lengths(tree, lenvec);
    restore_branch_lengths(tree, lenvec);

    for(size_t i = 0; i < tree.edges.size(); ++i){
        INFO("edge " << i);
        REQUIRE(tree.edges[i].length == before[i]);
    }
}

TEST_CASE("get_NNI_branches finds the inner branch of the fixture tree", "[nni]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();

    Branches branches;
    get_NNI_branches(tree, branches, 1, &tree.nodes[tree.nleaf], NULL);

    REQUIRE(branches.size() == 1);
    const Branch& found = branches.begin()->second;
    REQUIRE(found.first->id == U);
    REQUIRE(found.second->id == V);
}

TEST_CASE("get_NNI_branches checks ages only when branch lengths are constrained", "[nni]"){
    // With --constrained 0 the branch lengths are free, so the current ages
    // of v and its sibling should not rule out a topology.
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.nodes[SIBLING].age = tree.nodes[V].age + 1.0;   // fails the age check
    tree.generate_neighbors();

    Branches constrained;
    get_NNI_branches(tree, constrained, 1, &tree.nodes[tree.nleaf], NULL);
    REQUIRE(constrained.empty());

    Branches free_lengths;
    get_NNI_branches(tree, free_lengths, 0, &tree.nodes[tree.nleaf], NULL);
    REQUIRE(free_lengths.size() == 1);
    REQUIRE(free_lengths.begin()->second.second->id == V);
}
