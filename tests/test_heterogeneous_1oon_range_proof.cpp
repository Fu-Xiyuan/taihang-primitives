#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <sstream>
#include <stdexcept>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_1oon_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>

namespace {

using namespace taihang;
namespace binary = zkp::nizk::fixed_weight_binary_vector;
namespace protocol = zkp::koon::heterogeneous_1oon_range;

TEST(Heterogeneous1oonRangeProofStandaloneTest, ChecksBothSelectorSetupPaths) {
    constexpr int curve = NID_X9_62_prime256v1;
    // With n = 1 the bit proof is defined but there are no index bits.
    const auto singleton = binary::setup(curve, 1);
    EXPECT_THROW(protocol::setup(curve, 1, 8), std::invalid_argument);
    EXPECT_THROW(protocol::setup(singleton, 8), std::invalid_argument);
    auto selector = binary::setup(curve, 2);
    selector.vector_h.pop_back();
    EXPECT_THROW(protocol::setup(selector, 8), std::invalid_argument);
    selector = binary::setup(curve, 2);
    ++selector.rounds;
    EXPECT_THROW(protocol::setup(selector, 8), std::invalid_argument);
}

TEST(Heterogeneous1oonRangeProofStandaloneTest, ChecksTheWholeReusedBasis) {
    const auto selector = binary::setup(NID_X9_62_prime256v1, 4);
    const auto other = binary::setup(NID_X9_62_prime256v1, 4);
    auto mixed = selector;
    mixed.vector_h[2] = other.vector_h[2];
    EXPECT_THROW(protocol::setup(mixed, 8), std::invalid_argument);
    // The coefficient of H[2] is zero at index 2. 
    // The generator must still be valid.
    EXPECT_THROW(binary::commit_selector(mixed, 2), std::invalid_argument);

    auto missing = selector;
    missing.vector_g[1] = selector.group_ctx->get_infinity();
    EXPECT_THROW(protocol::setup(missing, 8), std::invalid_argument);
}

TEST(Heterogeneous1oonRangeProofStandaloneTest, ReusesTwoPositionSelector) {
    const auto selector = binary::setup(NID_X9_62_prime256v1, 2);
    const auto pp = protocol::setup(selector, 8, 1);
    const auto [s, opening] = binary::commit_selector(selector, 1);
    const auto zero = selector.group_ctx->get_infinity();
    protocol::Statement statement;
    statement.selector = s;
    for (std::size_t j = 0; j < 2; ++j) {
        statement.bases.push_back({selector.g, zero, zero, selector.h});
        statement.outputs.push_back({selector.g, selector.h});
    }
    const auto one = selector.ring_ctx->get_one();
    const auto proof = protocol::prove(pp, statement, {opening, {one, one}});
    auto decoded = protocol::initialize_proof(pp);
    std::stringstream stream;
    ASSERT_TRUE((stream << proof) && (stream >> decoded));
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
}

class Heterogeneous1oonRangeProofTest : public ::testing::Test {
protected:
    Heterogeneous1oonRangeProofTest()
        : pp(protocol::setup(NID_X9_62_prime256v1, 4, 8, 1)), witness{} {
        const auto& sp = pp.selector;
        const auto pair = binary::commit_selector(sp, 3);
        statement.selector = pair.first;
        witness.opening = pair.second;
        for (std::size_t j = 0; j < sp.vector_length; ++j) {
            statement.bases.push_back({sp.vector_g[j], sp.vector_h[j], sp.g, sp.h});
            statement.outputs.push_back({sp.h, sp.g});
        }
        set_preimage(256, 17);
    }

    void set_preimage(std::uint64_t a, std::uint64_t b) {
        const auto& ring = pp.selector.ring_ctx;
        witness.preimage = {ZnElement(ring, BigInt(a)), ZnElement(ring, BigInt(b))};
        const auto i = witness.opening.index;
        const auto& bases = statement.bases[i];
        for (std::size_t q = 0; q < 2; ++q) {
            statement.outputs[i][q] = ec_point_msm(
                bases[2 * q], witness.preimage[0], bases[2 * q + 1], witness.preimage[1]);
        }
    }

    protocol::PublicParameters pp;
    protocol::Statement statement;
    protocol::Witness witness;
};

TEST_F(Heterogeneous1oonRangeProofTest, ChecksOnlyTheSpecifiedCoordinate) {
    // Only the unbounded coordinate can equal 256 in an eight-bit range proof.
    for (const std::uint64_t amount : {0U, 255U, 256U}) {
        set_preimage(256, amount);
        EXPECT_EQ(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)),
                  amount < 256);
    }
    pp.range_coordinate = 0;
    set_preimage(255, 256);
    EXPECT_TRUE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
}

TEST_F(Heterogeneous1oonRangeProofTest, BindsBothOutputsSelectorAndContext) {
    const auto proof = protocol::prove(pp, statement, witness, "map");
    ASSERT_TRUE(protocol::verify(pp, statement, proof, "map"));
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "other"));
    for (std::size_t q = 0; q < 2; ++q) {
        auto other = statement;
        other.outputs[3][q] = other.outputs[3][q] + pp.selector.u;
        EXPECT_FALSE(protocol::verify(pp, other, proof, "map"));
    }
    statement.selector = binary::commit_selector(pp.selector, 0).first;
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "map"));
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
}

TEST_F(Heterogeneous1oonRangeProofTest, RejectsSubproofSplicingAndBadOpenings) {
    const auto first = protocol::prove(pp, statement, witness);
    const auto other = protocol::prove(pp, statement, witness);
    auto mixed = first;
    mixed.range = other.range;
    EXPECT_FALSE(protocol::verify(pp, statement, mixed));
    mixed = first;
    mixed.homomorphism = other.homomorphism;
    EXPECT_FALSE(protocol::verify(pp, statement, mixed));
    mixed = first;
    mixed.binary = other.binary;
    EXPECT_FALSE(protocol::verify(pp, statement, mixed));
    mixed = first;
    mixed.representation = other.representation;
    EXPECT_FALSE(protocol::verify(pp, statement, mixed));
    witness.preimage[0] += pp.selector.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
}

TEST_F(Heterogeneous1oonRangeProofTest, RoundTripTruncationAndDimensions) {
    const auto valid = protocol::prove(pp, statement, witness);
    auto decoded = protocol::initialize_proof(pp);
    std::stringstream stream;
    stream << valid;
    ASSERT_TRUE(stream >> decoded);
    EXPECT_EQ(decoded, valid);
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
    std::istringstream truncated(stream.str().substr(0, stream.str().size() - 1));
    EXPECT_FALSE(truncated >> decoded);
    statement.bases.pop_back();
    EXPECT_FALSE(protocol::verify(pp, statement, valid));
}

} // namespace
