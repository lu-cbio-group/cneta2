// Unit tests for the NNI checks in nni.cpp.
//
// An NNI on the inner branch u -> v moves v's sibling c under v. In a dated
// tree that is only possible when v is older than c, so is_valid_NNI compares
// the age of v with the age of its sibling. If it compares v with itself
// instead, the difference is 0 and the branch is never used by tree search.

#include <catch2/catch_test_macros.hpp>

#include <string>
#include <utility>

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

TEST_CASE("get_NNI_branches finds the inner branch of the fixture tree", "[nni]"){
    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    tree.generate_neighbors();

    Branches branches;
    get_NNI_branches(tree, branches, &tree.nodes[tree.nleaf], NULL);

    REQUIRE(branches.size() == 1);
    const Branch& found = branches.begin()->second;
    REQUIRE(found.first->id == U);
    REQUIRE(found.second->id == V);
}
