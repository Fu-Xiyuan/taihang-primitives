#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>

namespace {

using namespace taihang;
namespace gk = taihang::zkp::koon::groth_kohlweiss;

class GrothKohlweissProofTest : public ::testing::Test {
protected:
    const gk::PublicParameters pp = gk::setup(NID_X9_62_prime256v1, 8);
    const gk::Witness witness{5, ZnElement(pp.ring_ctx, BigInt(29))};
    gk::Statement statement{pp.group_ctx->gen_random(pp.statement_count)};

    void SetUp() override {
        statement.commitments[witness.index] = pp.g * witness.randomness;
    }
};

TEST_F(GrothKohlweissProofTest, SelectorCoefficientsMatchTheDirectProduct) {
    // Compute p_j(X) directly, including the coefficient of X^m omitted by the prover.
    const auto& ring = pp.ring_ctx;
    const auto one = ring->get_one();
    const auto zero = ring->get_zero();
    const ZnElement x(ring, BigInt(17));
    for (const std::size_t m : {1U, 2U, 3U, 5U}) {
        const auto n = std::size_t{1} << m;
        for (std::size_t index = 0; index < n; ++index) {
            const auto masks = gen_random_znelement_vector(ring, m);
            std::vector<ZnElement> bits, responses;
            for (std::size_t b = 0; b < m; ++b) {
                bits.push_back((index >> b) & 1U ? one : zero);
                responses.push_back(masks[b] + bits.back() * x);
            }
            const auto rows = gk::detail::selector_coefficients(bits, masks);
            const auto weights = gk::detail::selector_weights(responses, x);
            ASSERT_EQ(rows.size(), m);
            ASSERT_EQ(weights.size(), n);
            for (std::size_t j = 0; j < n; ++j) {
                auto product = one;
                for (std::size_t b = 0; b < m; ++b) {
                    product *= (j >> b) & 1U ? responses[b] : x - responses[b];
                }
                auto evaluated = j == index ? one : zero;
                for (std::size_t d = m; d > 0; --d) {
                    evaluated = evaluated * x + rows[d - 1][j];
                }
                EXPECT_EQ(evaluated, product);
                EXPECT_EQ(weights[j], product);
            }
        }
    }
}

TEST_F(GrothKohlweissProofTest, ProvesAnOpeningToZeroAtEveryIndex) {
    // Exercise both factors f_i(x) and x - f_i(x) at every bit position.
    for (std::size_t count : {2U, 8U}) {
        const auto parameters = gk::setup(NID_X9_62_prime256v1, count);
        for (std::size_t index = 0; index < count; ++index) {
            SCOPED_TRACE(index);
            const gk::Witness opening{index, parameters.ring_ctx->gen_random()};
            gk::Statement commitments{parameters.group_ctx->gen_random(count)};
            commitments.commitments[index] = parameters.g * opening.randomness;
            const auto proof = gk::prove(parameters, commitments, opening);
            EXPECT_TRUE(gk::verify(parameters, commitments, proof));
            EXPECT_EQ(proof.correction_commitments.size(), count == 2 ? 1U : 3U);
            EXPECT_EQ(proof.linear_binary.f.size(), proof.correction_commitments.size());
        }
    }
}

TEST_F(GrothKohlweissProofTest, AcceptsTheIdentityWithAZeroOpening) {
    const gk::Witness opening{witness.index, pp.ring_ctx->get_zero()};
    statement.commitments[opening.index] = pp.group_ctx->get_infinity();
    EXPECT_TRUE(gk::verify(pp, statement, gk::prove(pp, statement, opening)));
}

TEST_F(GrothKohlweissProofTest, RejectsWrongWitnessAndDimensions) {
    EXPECT_THROW(gk::setup(NID_X9_62_prime256v1, 1), std::invalid_argument);
    EXPECT_THROW(gk::setup(NID_X9_62_prime256v1, 3), std::invalid_argument);
    auto wrong = witness;
    wrong.randomness += pp.ring_ctx->get_one();
    EXPECT_THROW(gk::prove(pp, statement, wrong), std::invalid_argument);
    wrong.index = pp.statement_count;
    EXPECT_THROW(gk::prove(pp, statement, wrong), std::invalid_argument);
    const auto proof = gk::prove(pp, statement, witness);
    statement.commitments.pop_back();
    EXPECT_FALSE(gk::verify(pp, statement, proof));
}

TEST_F(GrothKohlweissProofTest, BindsContextStatementAndFirstMessages) {
    const std::string context("gk\0test", 7);
    const auto proof = gk::prove(pp, statement, witness, context);
    ASSERT_TRUE(gk::verify(pp, statement, proof, context));
    EXPECT_FALSE(gk::verify(pp, statement, proof, "gk"));

    auto changed = statement;
    changed.commitments[0] = changed.commitments[0] + pp.g;
    EXPECT_FALSE(gk::verify(pp, changed, proof, context));

    auto tampered = proof;
    tampered.index_commitment = tampered.index_commitment + pp.g;
    EXPECT_FALSE(gk::verify(pp, statement, tampered, context));
    for (std::size_t degree = 0; degree < proof.correction_commitments.size(); ++degree) {
        tampered = proof;
        tampered.correction_commitments[degree] = tampered.correction_commitments[degree] + pp.g;
        EXPECT_FALSE(gk::verify(pp, statement, tampered, context));
    }
    tampered = proof;
    tampered.linear_binary.f[0] += pp.ring_ctx->get_one();
    EXPECT_FALSE(gk::verify(pp, statement, tampered, context));
    tampered = proof;
    tampered.z += pp.ring_ctx->get_one();
    EXPECT_FALSE(gk::verify(pp, statement, tampered, context));
    tampered = proof;
    tampered.correction_commitments.pop_back();
    EXPECT_FALSE(gk::verify(pp, statement, tampered, context));
}

TEST_F(GrothKohlweissProofTest, BindsCorrectionCommitmentsBeforeTheChallenge) {
    auto proof = gk::prove(pp, statement, witness);
    // These changes cancel in the opening equation if x is held fixed.
    proof.correction_commitments[0] = proof.correction_commitments[0] + pp.g;
    proof.z -= pp.ring_ctx->get_one();
    EXPECT_FALSE(gk::verify(pp, statement, proof));
}

TEST_F(GrothKohlweissProofTest, RoundTripsAndRejectsInvalidProofEncoding) {
    const auto proof = gk::prove(pp, statement, witness);
    std::ostringstream stream;
    stream << proof;
    const std::string bytes = stream.str();
    const std::size_t m = pp.index_g.size();
    EXPECT_EQ(bytes.size(), (m + 4) * pp.group_ctx->get_point_byte_len() +
                               (m + 3) * pp.ring_ctx->element_byte_len + sizeof(std::uint64_t));

    auto decoded = gk::initialize_proof(pp);
    std::istringstream input(bytes);
    ASSERT_TRUE(input >> decoded);
    EXPECT_EQ(proof, decoded);
    EXPECT_TRUE(gk::verify(pp, statement, decoded));

    std::istringstream truncated(bytes.substr(0, bytes.size() - 1));
    EXPECT_FALSE(truncated >> decoded);
    EXPECT_EQ(proof, decoded);

    auto malformed = bytes;
    malformed[0] = static_cast<char>(0xff);
    std::istringstream invalid_point(malformed);
    EXPECT_FALSE(invalid_point >> decoded);
    EXPECT_EQ(proof, decoded);
}

} // namespace
