// Unit tests for the rates cnets simulates chromosome gains and losses with
// (genome.cpp, get_total_rates_haplotype_specific).
//
// --chr_gain and --chr_loss are rates per haplotype, like --dup_rate and
// --del_rate, and like the chromosome-level chain of cnetml's model 3: each
// of the two haplotypes (A and B) of each of the 22 chromosomes is gained or
// lost at that rate, however many copies of it there are.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <numeric>
#include <vector>

#include "common.hpp"
#include "genome.hpp"

using Catch::Matchers::WithinRel;

namespace {

const double RATE = 0.01;   // --chr_gain and --chr_loss
const int CN_MAX = 4;

struct ChrRates {
    std::vector<double> gain;    // per haplotype: chr for A, chr + NUM_CHR for B
    std::vector<double> loss;
    std::vector<double> types;   // dup, del, gain, loss, WGD summed over the genome
};

ChrRates chromosome_rates(genome& g, const std::vector<int>& chr_lengths){
    g.calculate_cn(chr_lengths, 0);
    g.calculate_allele_cn(0);
    int nsite = std::accumulate(chr_lengths.begin(), chr_lengths.end(), 0);
    std::vector<double> dup(nsite, 0.0), del(nsite, 0.0);
    ChrRates rates{std::vector<double>(2 * NUM_CHR, 0.0), std::vector<double>(2 * NUM_CHR, 0.0), {}};
    get_total_rates_haplotype_specific(g, dup, del, rates.gain, rates.loss, rates.types,
                                       {0.0, 0.0, RATE, RATE, 0.0}, BOUNDA, CN_MAX, 0);
    return rates;
}

}  // namespace


TEST_CASE("chromosome gains and losses happen per haplotype", "[genome]"){
    const std::vector<int> chr_lengths(NUM_CHR, 2);
    genome g(chr_lengths, NORM_PLOIDY);

    SECTION("a diploid genome: 2 x 22 haplotypes, each at the given rate"){
        ChrRates rates = chromosome_rates(g, chr_lengths);
        CHECK_THAT(rates.types[2], WithinRel(2 * NUM_CHR * RATE, 1e-12));
        CHECK_THAT(rates.types[3], WithinRel(2 * NUM_CHR * RATE, 1e-12));
        for(int hap = 0; hap < 2 * NUM_CHR; hap++){
            CHECK(rates.gain[hap] == RATE);
            CHECK(rates.loss[hap] == RATE);
        }
    }

    SECTION("a second copy of a haplotype does not double its rate"){
        REQUIRE(generate_chr_gain(g, 0, CN_MAX, 0) == 1);   // haplotype A of chromosome 1
        ChrRates rates = chromosome_rates(g, chr_lengths);
        CHECK(get_copies_of_haplotype(g, 0).size() == 2);
        CHECK(rates.loss[0] == RATE);
        CHECK_THAT(rates.types[3], WithinRel(2 * NUM_CHR * RATE, 1e-12));
    }

    SECTION("a lost haplotype has no rate, the other keeps its own"){
        REQUIRE(generate_chr_loss(g, NUM_CHR, 0) == 1);   // haplotype B of chromosome 1
        ChrRates rates = chromosome_rates(g, chr_lengths);
        CHECK(rates.gain[NUM_CHR] == 0.0);
        CHECK(rates.loss[NUM_CHR] == 0.0);
        CHECK(rates.gain[0] == RATE);
        CHECK(rates.loss[0] == RATE);
        CHECK_THAT(rates.types[3], WithinRel((2 * NUM_CHR - 1) * RATE, 1e-12));
    }
}


TEST_CASE("a chromosome can still change while any copy of it is left", "[genome]"){
    // Losing haplotype A of chromosome 1 empties the first copy, g.chrs[0].
    // Haplotype B is still there and must keep its gain and loss rates.
    const std::vector<int> chr_lengths(NUM_CHR, 2);
    genome g(chr_lengths, NORM_PLOIDY);
    REQUIRE(generate_chr_loss(g, 0, 0) == 1);

    ChrRates rates = chromosome_rates(g, chr_lengths);
    CHECK(rates.gain[0] == 0.0);
    CHECK(rates.loss[0] == 0.0);
    CHECK(rates.gain[NUM_CHR] == RATE);
    CHECK(rates.loss[NUM_CHR] == RATE);
}
