#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <sstream>
#include <utility>

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_range_proof.hpp>

namespace {

using namespace taihang;
namespace protocol = taihang::zkp::koon::homogeneous_range;
namespace range = taihang::zkp::range_proofs::aggregate_range;

class HomogeneousKoonRangeProofTest : public ::testing::Test {
protected:
    HomogeneousKoonRangeProofTest()
        : pp(protocol::setup(NID_X9_62_prime256v1, 8, 3, 8)),
          witness{{7, 0, 3}, {ZnElement(pp.subset.ring_ctx, BigInt(uint64_t{0})),
                    ZnElement(pp.subset.ring_ctx, BigInt(uint64_t{17})),
                    ZnElement(pp.subset.ring_ctx, BigInt(uint64_t{255}))},
                    gen_random_znelement_vector(pp.subset.ring_ctx, 3)},
          statement{pp.subset.vector_g} {
        update_statement();
    }

    void update_statement() {
        for (std::size_t i = 0; i < pp.subset.threshold; ++i) {
            statement.commitments[witness.indices[i]] =
                pp.subset.g * witness.randomness[i] + pp.subset.h * witness.values[i];
        }
    }

    protocol::Proof empty() const {
        return protocol::initialize_proof(pp);
    }

    protocol::PublicParameters pp;
    protocol::Witness witness;
    protocol::Statement statement;
};

TEST_F(HomogeneousKoonRangeProofTest, AcceptsArbitraryThresholdAndBoundaryValues) {
    EXPECT_TRUE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsOutOfRangeSelectedValue) {
    witness.values[0] = ZnElement(pp.subset.ring_ctx, BigInt(uint64_t{256}));
    update_statement();
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
    witness.values[0] = ZnElement(pp.subset.ring_ctx, pp.subset.ring_ctx->modulus - kBigIntOne);
    update_statement();
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsWrongOpeningAndSelectedIndex) {
    protocol::Witness wrong = witness;
    wrong.randomness[0] += pp.subset.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, wrong)));
    wrong = witness;
    wrong.values[1] += pp.subset.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, wrong)));
    wrong = witness;
    wrong.indices[0] = 1;
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, wrong)));
}

TEST_F(HomogeneousKoonRangeProofTest, BindsContextAndPublicStatement) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness, "a");
    EXPECT_TRUE(protocol::verify(pp, statement, proof, "a"));
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "b"));
    for (std::size_t j = 0; j < pp.subset.statement_count; ++j) {
        protocol::Statement changed = statement;
        changed.commitments[j] = changed.commitments[j] + pp.subset.h;
        EXPECT_FALSE(protocol::verify(pp, changed, proof, "a"));
    }
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsSplicingAndBridgeTampering) {
    const protocol::Proof first = protocol::prove(pp, statement, witness);
    const protocol::Proof second = protocol::prove(pp, statement, witness);
    protocol::Proof proof = first;
    proof.range = second.range;
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
    proof = first;
    proof.range.t1 = proof.range.t1 + pp.subset.g;
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
    proof = first;
    proof.subset.c_c[0] = proof.subset.c_c[0] + pp.subset.g;
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(HomogeneousKoonRangeProofTest, PositiveRangeBindsBothIntervalsToOneSubset) {
    pp.interval = protocol::Interval::Positive;
    EXPECT_FALSE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));

    // At v = 1 the shifted value is zero. 
    // Both range proofs refer to the same commitments with the same weights.
    witness.values.front() = pp.subset.ring_ctx->get_one();
    update_statement();
    const auto valid = protocol::prove(pp, statement, witness, "positive");
    ASSERT_TRUE(valid.shifted);
    EXPECT_TRUE(protocol::verify(pp, statement, valid, "positive"));
    std::stringstream stream;
    stream << valid;
    auto decoded = empty();
    ASSERT_TRUE(stream >> decoded);
    EXPECT_EQ(valid, decoded);
    decoded.shifted.reset();
    EXPECT_FALSE(protocol::verify(pp, statement, decoded, "positive"));
    const auto other = protocol::prove(pp, statement, witness, "positive");
    decoded.shifted = other.shifted;
    EXPECT_FALSE(protocol::verify(pp, statement, decoded, "positive"));
    pp.interval = protocol::Interval::Nonnegative;
    EXPECT_FALSE(protocol::verify(pp, statement, valid, "positive"));
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsReblindedSelectorAfterRangeCommitments) {
    // Changing a correction term also changes x_1 and x_2 in Figure 5.
    auto proof = protocol::prove(pp, statement, witness);
    proof.subset.c_p[0] = proof.subset.c_p[0] + pp.subset.u;
    proof.subset.z_p += pp.subset.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsDimensionAndNestedProofTampering) {
    const protocol::Proof valid = protocol::prove(pp, statement, witness);
    protocol::Proof proof = valid;
    proof.range.inner_product.left.pop_back();
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
    proof = valid;
    proof.subset.linear_binary.f.pop_back();
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
    protocol::Statement changed = statement;
    changed.commitments.pop_back();
    EXPECT_FALSE(protocol::verify(pp, changed, valid));
}

TEST_F(HomogeneousKoonRangeProofTest, SerializationAndTruncation) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    std::stringstream stream;
    stream << proof;
    protocol::Proof decoded = empty();
    stream >> decoded;
    ASSERT_TRUE(stream);
    EXPECT_EQ(decoded, proof);
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
    const std::string bytes = stream.str();
    for (std::size_t n = 0; n < bytes.size(); n += 7) {
        std::istringstream input(bytes.substr(0, n));
        decoded = empty();
        input >> decoded;
        ASSERT_TRUE(input.fail());
    }
}

TEST(HomogeneousKoonRangeProofStandaloneTest, HandlesThresholdExtremes) {
    for (const auto& [n, k] : {std::pair{2U, 1U}, {2U, 2U}, {4U, 4U}}) {
        const auto pp = protocol::setup(NID_X9_62_prime256v1, n, k, 4);
        protocol::Witness witness;
        protocol::Statement statement{pp.subset.vector_g};
        for (std::size_t j = 0; j < k; ++j) {
            witness.indices.push_back(j);
            witness.values.emplace_back(pp.subset.ring_ctx, BigInt(uint64_t{j}));
            witness.randomness.push_back(pp.subset.ring_ctx->get_zero());
            statement.commitments[j] = pp.subset.h * witness.values.back();
        }
        EXPECT_TRUE(protocol::verify(pp, statement, protocol::prove(pp, statement, witness)));
    }
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsEveryEmbeddedRangeResponseTampering) {
    const protocol::Proof valid = protocol::prove(pp, statement, witness, "embedded-range");
    ASSERT_TRUE(protocol::verify(pp, statement, valid, "embedded-range"));
    const ZnElement one = pp.subset.ring_ctx->get_one();
    for (std::size_t field = 0; field < 5; ++field) {
        protocol::Proof proof = valid;
        ZnElement* responses[] = {&proof.range.taux, &proof.range.mu, &proof.range.t,
            &proof.range.inner_product.a, &proof.range.inner_product.b};
        *responses[field] += one;
        EXPECT_FALSE(protocol::verify(pp, statement, proof, "embedded-range"));
    }
    for (std::size_t round = 0; round < pp.range.rounds; ++round) {
        protocol::Proof proof = valid;
        proof.range.inner_product.left[round] =
            proof.range.inner_product.left[round] + pp.subset.g;
        EXPECT_FALSE(protocol::verify(pp, statement, proof, "embedded-range"));
        proof = valid;
        proof.range.inner_product.right[round] =
            proof.range.inner_product.right[round] + pp.subset.h;
        EXPECT_FALSE(protocol::verify(pp, statement, proof, "embedded-range"));
    }
}

TEST_F(HomogeneousKoonRangeProofTest, RejectsSelectorSplicingWithEmbeddedRange) {
    const protocol::Proof first = protocol::prove(pp, statement, witness, "parent-binding");
    const protocol::Proof second = protocol::prove(pp, statement, witness, "parent-binding");
    protocol::Proof proof = first;
    proof.subset = second.subset;
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "parent-binding"));
    proof = first;
    proof.range.a = proof.range.a + pp.subset.g;
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "parent-binding"));
    proof = first;
    proof.range.s = proof.range.s + pp.subset.h;
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "parent-binding"));
}

} // namespace
