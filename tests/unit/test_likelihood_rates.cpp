// Unit tests for the two model-3 likelihoods in likelihood.cpp: one with the
// global rates of the tree (get_likelihood_change), one with a rate set per
// edge (get_likelihood_change_variable_rate).
//
// cnetml --wgd_shift_samples compares a fit with per-edge rates against a fit
// with global rates, so the two must agree when every edge has the global rates.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <string>
#include <vector>

#include "likelihood.hpp"
#include "parse_cn.hpp"
#include "tree_op.hpp"

using Catch::Matchers::WithinRel;

namespace {

std::string data_path(const std::string& name){
    return std::string(CNETA_TEST_DATA_DIR) + "/" + name;
}

const int NS = 3;    // tumour regions in the fixture

}  // namespace


TEST_CASE("the per-edge likelihood equals the global one when all edges have the global rates", "[likelihood]"){
    const int cn_max = 4, max_wgd = 1, max_chr_change_haplotype = 1, max_site_change_haplotype = 2;
    INPUT_PROPERTY prop{.Ns = NS, .cn_max = cn_max, .max_wgd = max_wgd,
                        .max_chr_change_haplotype = max_chr_change_haplotype,
                        .max_site_change_haplotype = max_site_change_haplotype,
                        .model = DECOMP, .is_total = 1, .is_rcn = 0, .is_bin = 0, .incl_all = 1};
    INPUT_DATA data{.num_invar_bins = 0, .num_total_bins = 0, .seg_size = 0,
                    .sample_num_wgd = vector<int>(NS, 0), .chr_max_change = vector<int>(NS, 0),
                    .site_max_change = vector<int>(NS, 0)};
    map<int, vector<vector<int>>> data_change;
    read_data_var_regions_by_chr_change(data_change, data_path("tiny-cn.txt.gz"), "", "", prop, data, 0);
    map<int, vector<vector<CN_CHANGE>>> vobs_change;
    get_obs_vector_by_chr_change(data_change, vobs_change, NS);

    int max_site_change = *max_element(data.site_max_change.begin(), data.site_max_change.end());
    OBS_DECOMP obs_decomp{.m_max = 1, .max_wgd = 1, .max_chr_change = 1, .max_site_change = max_site_change};

    evo_tree tree = read_tree_info(data_path("tiny-tree.txt"), NS);
    restore_mutation_rates(tree, vector<double>{0, 0.001, 0.002, 0.0005, 0.0003, 0.0002});
    vector<int> inodes = get_inodes_bottom_up(tree, 0);
    LNL_TYPE lnl_type{.model = DECOMP, .cn_max = cn_max, .max_wgd = max_wgd,
                      .max_chr_change_haplotype = max_chr_change_haplotype,
                      .max_site_change_haplotype = max_site_change_haplotype,
                      .is_total = 1, .cons = 1, .max_tobs = 4.0, .patient_age = 100,
                      .use_repeat = 1, .correct_bias = 0, .num_invar_bins = data.num_invar_bins,
                      .n_sites_for_ic = data.seg_size, .cn_type = 0, .knodes = inodes};

    double global = get_likelihood_change(tree, vobs_change, obs_decomp, lnl_type, 0);
    tree.init_edge_rates(RateSet(0, tree.dup_rate, tree.del_rate, tree.chr_gain_rate,
                                 tree.chr_loss_rate, tree.wgd_rate));
    double per_edge = get_likelihood_change_variable_rate(tree, vobs_change, obs_decomp, lnl_type, 0);

    REQUIRE(std::isfinite(global));
    REQUIRE_THAT(per_edge, WithinRel(global, 1e-10));
}
