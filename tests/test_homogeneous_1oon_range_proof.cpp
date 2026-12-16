#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <sstream>
#include <stdexcept>

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_1oon_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>

namespace {

using namespace taihang;
namespace binary = zkp::nizk::fixed_weight_binary_vector;
namespace protocol = zkp::koon::homogeneous_1oon_range;

TEST(Homogeneous1oonRangeProofStandaloneTest, ChecksBothSelectorSetupPaths) {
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

TEST(Homogeneous1oonRangeProofStandaloneTest, ChecksTheWholeReusedBasis) {
    const auto selector = binary::setup(NID_X9_62_prime256v1, 4);
    const auto other = binary::setup(NID_X9_62_prime256v1, 4);
    auto mixed = selector;
    mixed.vector_h[2] = other.vector_h[2];
    EXPECT_THROW(protocol::setup(mixed, 8), std::invalid_argument);
    // The coefficient of H[2] is zero at index 2. The generator must still be valid.
    EXPECT_THROW(binary::commit_selector(mixed, 2), std::invalid_argument);

    auto missing = selector;
    missing.vector_g[1] = selector.group_ctx->get_infinity();
    EXPECT_THROW(protocol::setup(missing, 8), std::invalid_argument);
}

TEST(Homogeneous1oonRangeProofStandaloneTest, ReusesTwoPositionSelector) {
    const auto selector = binary::setup(NID_X9_62_prime256v1, 2);
    const auto pp = protocol::setup(selector, 8, protocol::Interval::Positive);
    const auto [s, opening] = binary::commit_selector(selector, 0);
    const auto one = selector.ring_ctx->get_one();
    const protocol::Statement statement{{selector.g + selector.h, selector.h}, s};
    const auto proof = protocol::prove(pp, statement, {opening, one, one});
    auto decoded = protocol::initialize_proof(pp);
    std::stringstream stream;
    ASSERT_TRUE((stream << proof) && (stream >> decoded));
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
}

class Homogeneous1oonRangeProofTest : public ::testing::Test {
protected:
    Homogeneous1oonRangeProofTest()
        : pp(protocol::setup(NID_X9_62_prime256v1, 8, 8, protocol::Interval::Positive)),
          statement{pp.selector.vector_g, {ECPoint(pp.selector.group_ctx)}}, witness{} {
        const auto pair = binary::commit_selector(pp.selector, 6);
        statement.selector = pair.first;
        witness.opening = pair.second;
        set_value(17);
    }

    void set_value(std::uint64_t amount) {
        const auto& sp = pp.selector;
        witness.value = ZnElement(sp.ring_ctx, BigInt(amount));
        witness.randomness = sp.ring_ctx->gen_random();
        statement.commitments[witness.opening.index] =
            ec_point_msm(sp.g, witness.randomness, sp.h, witness.value);
    }

    protocol::PublicParameters pp;
    protocol::Statement statement;
    protocol::Witness witness;
};

TEST_F(Homogeneous1oonRangeProofTest, PositiveAndNonnegativeBoundaries) {
    // For eight bits, bounding v excludes 256 and bounding v-1 excludes zero.
    for (const std::uint64_t amount : {0U, 1U, 255U, 256U}) {
        set_value(amount);
        const auto proof = protocol::prove(pp, statement, witness);
        EXPECT_EQ(protocol::verify(pp, statement, proof), amount > 0 && amount < 256);
    }
    pp.interval = protocol::Interval::Nonnegative;
    set_value(0);
    const auto proof = protocol::prove(pp, statement, witness);
    EXPECT_FALSE(proof.shifted);
    EXPECT_TRUE(protocol::verify(pp, statement, proof));
}

TEST_F(Homogeneous1oonRangeProofTest, RejectsDifferentIndexAndBlindings) {
    auto other = binary::commit_selector(pp.selector, 2);
    statement.selector = other.first;
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
    witness.opening = other.second;
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
    set_value(1);
    const auto valid = protocol::prove(pp, statement, witness);
    ASSERT_TRUE(protocol::verify(pp, statement, valid));
    statement.selector = binary::commit_selector(pp.selector, 2).first;
    EXPECT_FALSE(protocol::verify(pp, statement, valid));
}

TEST_F(Homogeneous1oonRangeProofTest, BindsCorrectionsResponsesAndContext) {
    const auto valid = protocol::prove(pp, statement, witness, "a");
    ASSERT_TRUE(protocol::verify(pp, statement, valid, "a"));
    EXPECT_FALSE(protocol::verify(pp, statement, valid, "b"));
    auto proof = valid;
    proof.c_s[0] = proof.c_s[0] + pp.selector.u;
    proof.z_s += pp.selector.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "a"));
    proof = valid;
    proof.c_c.pop_back();
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "a"));
    proof = valid;
    proof.shifted->t += pp.selector.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "a"));
    proof.shifted.reset();
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "a"));
}

TEST_F(Homogeneous1oonRangeProofTest, RoundTripAndTruncation) {
    const auto valid = protocol::prove(pp, statement, witness);
    auto decoded = protocol::initialize_proof(pp);
    std::stringstream stream;
    stream << valid;
    ASSERT_TRUE(stream >> decoded);
    EXPECT_EQ(decoded, valid);
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
    std::istringstream truncated(stream.str().substr(0, stream.str().size() - 1));
    EXPECT_FALSE(truncated >> decoded);
}

} // namespace
