#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <limits>
#include <sstream>
#include <stdexcept>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_proof.hpp>

namespace {
using namespace taihang;
namespace knowledge = taihang::zkp::koon::heterogeneous;
namespace evaluation = taihang::zkp::nizk::homomorphism_evaluation;

class HeterogeneousKoonProofTest : public ::testing::Test {
protected:
    HeterogeneousKoonProofTest() : pp(knowledge::setup(NID_X9_62_prime256v1, 4, 2, 2, 2)) {
        const evaluation::PublicParameters& cp = pp.commitment;
        witness.indices = {3, 0};
        for (std::size_t i = 0; i < 2; ++i) {
            witness.openings.push_back({ZnElement(cp.ring_ctx, BigInt(uint64_t{i + 3})),
                                        ZnElement(cp.ring_ctx, BigInt(uint64_t{i + 17}))});
        }
        statement.bases.assign(4, std::vector<ECPoint>(4, ECPoint(cp.group_ctx)));
        statement.outputs.assign(4, std::vector<ECPoint>(2, ECPoint(cp.group_ctx)));
        for (std::size_t j = 0; j < 4; ++j) {
            for (ECPoint& base : statement.bases[j]) {
                base = cp.group_ctx->gen_random();
            }
            for (ECPoint& output : statement.outputs[j]) {
                output = cp.group_ctx->gen_random();
            }
        }
        update_outputs();
    }
    void update_outputs() {
        // Compute each output separately before taking a linear combination.
        // The i-th preimage belongs to the homomorphism at indices[i].
        for (std::size_t i = 0; i < 2; ++i) {
            const std::size_t j = witness.indices[i];
            for (std::size_t q = 0; q < 2; ++q) {
                statement.outputs[j][q] = ec_point_msm(statement.bases[j][q * 2],
                    witness.openings[i][0],
                    statement.bases[j][q * 2 + 1], witness.openings[i][1]);
            }
        }
    }
    knowledge::PublicParameters pp;
    knowledge::Witness witness;
    knowledge::Statement statement;
};

TEST_F(HeterogeneousKoonProofTest, AcceptsDistinctMultiInputMultiOutputMaps) {
    const knowledge::Proof proof = knowledge::prove(pp, statement, witness);
    EXPECT_TRUE(knowledge::verify(pp, statement, proof));
}

TEST_F(HeterogeneousKoonProofTest, FreshMasksProduceDifferentProofs) {
    const knowledge::Proof first = knowledge::prove(pp, statement, witness);
    const knowledge::Proof second = knowledge::prove(pp, statement, witness);
    EXPECT_NE(first, second);
    EXPECT_TRUE(knowledge::verify(pp, statement, second));
}

TEST_F(HeterogeneousKoonProofTest, RejectsWrongOpeningInEveryCoordinate) {
    const std::shared_ptr<Zn> ring = pp.commitment.ring_ctx;
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t a = 0; a < 2; ++a) {
            knowledge::Witness wrong = witness;
            wrong.openings[i][a] += ring->get_one();
            EXPECT_FALSE(knowledge::verify(pp, statement, knowledge::prove(pp, statement, wrong)));
        }
    }
}

TEST_F(HeterogeneousKoonProofTest, RejectsWrongSelectedIndexAndChangedSelectedOutput) {
    knowledge::Witness wrong = witness;
    wrong.indices[0] = 1;
    EXPECT_FALSE(knowledge::verify(pp, statement, knowledge::prove(pp, statement, wrong)));
    knowledge::Statement changed = statement;
    changed.outputs[3][1] = changed.outputs[3][1] + pp.selection.u;
    EXPECT_FALSE(knowledge::verify(pp, changed, knowledge::prove(pp, changed, witness)));
}

TEST_F(HeterogeneousKoonProofTest, BindsContextEveryMapAndEveryPublicOutput) {
    const knowledge::Proof proof = knowledge::prove(pp, statement, witness, "a");
    EXPECT_TRUE(knowledge::verify(pp, statement, proof, "a"));
    EXPECT_FALSE(knowledge::verify(pp, statement, proof, "b"));
    for (std::size_t j = 0; j < 4; ++j) {
        knowledge::Statement changed = statement;
        changed.bases[j][0] = changed.bases[j][0] + pp.selection.u;
        EXPECT_FALSE(knowledge::verify(pp, changed, proof, "a"));
        changed = statement;
        changed.outputs[j][0] = changed.outputs[j][0] + pp.selection.u;
        EXPECT_FALSE(knowledge::verify(pp, changed, proof, "a"));
    }
}

TEST_F(HeterogeneousKoonProofTest, AcceptsArbitraryUnselectedOutputsAndMaps) {
    statement.outputs[1][0] = pp.commitment.group_ctx->get_infinity();
    statement.bases[2][0] = pp.selection.u;
    EXPECT_TRUE(knowledge::verify(pp, statement, knowledge::prove(pp, statement, witness)));
}

TEST_F(HeterogeneousKoonProofTest, RejectsSplicedConsistencySelectionOrEvaluation) {
    const knowledge::Proof first = knowledge::prove(pp, statement, witness);
    const knowledge::Proof second = knowledge::prove(pp, statement, witness);
    knowledge::Proof proof = first;
    knowledge::Proof& core = proof;
    const knowledge::Proof& other = second;
    core.consistency = other.consistency;
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = first;
    core.selection = other.selection;
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = first;
    core.evaluations[0] = other.evaluations[0];
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
}

TEST_F(HeterogeneousKoonProofTest, RejectsCommitmentAndNestedResponseTampering) {
    const knowledge::Proof valid = knowledge::prove(pp, statement, witness);
    knowledge::Proof proof = valid;
    knowledge::Proof& core = proof;
    core.p = core.p + pp.selection.u;
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = valid;
    core.s = core.s + pp.selection.u;
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = valid;
    core.evaluations[0].f += pp.commitment.ring_ctx->get_one();
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = valid;
    core.consistency.a += pp.commitment.ring_ctx->get_one();
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
}

TEST_F(HeterogeneousKoonProofTest, RejectsMalformedStatementAndProofDimensions) {
    const knowledge::Proof valid = knowledge::prove(pp, statement, witness);
    knowledge::Statement changed = statement;
    changed.bases[0].pop_back();
    EXPECT_FALSE(knowledge::verify(pp, changed, valid));
    changed = statement;
    changed.outputs[0].pop_back();
    EXPECT_FALSE(knowledge::verify(pp, changed, valid));
    knowledge::Proof proof = valid;
    knowledge::Proof& core = proof;
    core.evaluations.pop_back();
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = valid;
    core.selection.inner_product.left.pop_back();
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
    proof = valid;
    core.consistency.right.pop_back();
    EXPECT_FALSE(knowledge::verify(pp, statement, proof));
}

TEST_F(HeterogeneousKoonProofTest, SerializationAndTruncation) {
    const knowledge::Proof proof = knowledge::prove(pp, statement, witness);
    std::stringstream stream;
    stream << proof;
    knowledge::Proof decoded = knowledge::initialize_proof(pp);
    stream >> decoded;
    ASSERT_TRUE(stream);
    EXPECT_EQ(proof, decoded);
    EXPECT_TRUE(knowledge::verify(pp, statement, decoded));
    const std::string bytes = stream.str();
    for (std::size_t n = 0; n < bytes.size(); n += 11) {
        std::istringstream input(bytes.substr(0, n));
        decoded = knowledge::initialize_proof(pp);
        input >> decoded;
        ASSERT_TRUE(input.fail());
    }
}

TEST_F(HeterogeneousKoonProofTest, RejectsDuplicateOutOfRangeAndWrongDimensionWitnesses) {
    knowledge::Witness wrong = witness;
    wrong.indices[0] = wrong.indices[1];
    EXPECT_THROW(knowledge::prove(pp, statement, wrong), std::invalid_argument);
    wrong = witness;
    wrong.indices[0] = 4;
    EXPECT_THROW(knowledge::prove(pp, statement, wrong), std::invalid_argument);
    wrong = witness;
    wrong.openings[0].pop_back();
    EXPECT_THROW(knowledge::prove(pp, statement, wrong), std::invalid_argument);
}

TEST_F(HeterogeneousKoonProofTest, ChecksSizesBeforeAllocation) {
    constexpr auto maximum = std::numeric_limits<std::size_t>::max();
    const auto curve = pp.selection.curve_id;
    EXPECT_THROW(knowledge::setup(curve, 0, 1, 1, 1), std::invalid_argument);
    EXPECT_THROW(knowledge::setup(curve, 4, 2, maximum, 1), std::invalid_argument);
    EXPECT_THROW(knowledge::setup(curve, 1, 1, maximum - 1, 1), std::invalid_argument);
    EXPECT_THROW(knowledge::setup(curve, 4, 2, 2, maximum), std::invalid_argument);
}

TEST_F(HeterogeneousKoonProofTest, RejectsChangedThresholdAndParameterDimensions) {
    const knowledge::Proof proof = knowledge::prove(pp, statement, witness);
    knowledge::PublicParameters changed = pp;
    changed.threshold = 1;
    EXPECT_FALSE(knowledge::verify(changed, statement, proof));
    changed = pp;
    changed.opening_length = 0;
    EXPECT_FALSE(knowledge::verify(changed, statement, proof));
    changed = pp;
    changed.commitment.vector_g.pop_back();
    EXPECT_FALSE(knowledge::verify(changed, statement, proof));
    changed = pp;
    changed.selection.vector_h.pop_back();
    EXPECT_FALSE(knowledge::verify(changed, statement, proof));

}

TEST_F(HeterogeneousKoonProofTest, RejectsUnexpectedEvaluationCountAndNonCanonicalFinalScalar) {
    const knowledge::Proof proof = knowledge::prove(pp, statement, witness);
    const knowledge::Proof& core = proof;
    std::ostringstream prefix;
    prefix << core.p << core.s << core.a_x << core.f << core.selection << core.consistency;
    std::ostringstream stream;
    stream << proof;
    std::string bytes = stream.str();
    const std::uint64_t count = std::numeric_limits<std::uint64_t>::max();
    bytes.replace(prefix.str().size(), sizeof(count), reinterpret_cast<const char*>(&count),
        sizeof(count));
    std::istringstream input(bytes);
    knowledge::Proof decoded = knowledge::initialize_proof(pp);
    input >> decoded;
    EXPECT_TRUE(input.fail());
    bytes = stream.str();
    const std::vector<uint8_t> modulus = pp.commitment.ring_ctx->modulus.to_bytes();
    bytes.replace(bytes.size() - modulus.size(), modulus.size(),
                  reinterpret_cast<const char*>(modulus.data()), modulus.size());
    std::istringstream invalid_scalar(bytes);
    decoded = knowledge::initialize_proof(pp);
    invalid_scalar >> decoded;
    EXPECT_TRUE(invalid_scalar.fail());
}

TEST(HeterogeneousKoonProofStandaloneTest,
     HandlesSingleInstanceFullThresholdAndRectangularMaps) {
    const std::vector<std::vector<std::size_t>> test_dimensions = {
        {1, 1, 1, 1}, {2, 2, 1, 1}, {4, 4, 2, 1}, {8, 3, 3, 2}
    };
    for (const std::vector<std::size_t>& dimensions : test_dimensions) {
        const std::size_t n = dimensions[0];
        const std::size_t k = dimensions[1];
        const std::size_t d = dimensions[2];
        const std::size_t q = dimensions[3];
        const knowledge::PublicParameters pp = knowledge::setup(NID_X9_62_prime256v1, n, k, d, q);
        const evaluation::PublicParameters& cp = pp.commitment;
        knowledge::Statement statement;
        knowledge::Witness witness;
        for (std::size_t j = 0; j < n; ++j) {
            statement.bases.push_back(cp.group_ctx->gen_random(d * q));
            statement.outputs.push_back(cp.group_ctx->gen_random(q));
        }
        for (std::size_t i = 0; i < k; ++i) {
            witness.indices.push_back(n - 1 - i);
            witness.openings.push_back(gen_random_znelement_vector(cp.ring_ctx, d));

            const std::size_t j = witness.indices.back();
            for (std::size_t output = 0; output < q; ++output) {
                const auto* row = statement.bases[j].data() + output * d;
                const std::vector<ECPoint> bases(row, row + d);
                statement.outputs[j][output] = ec_point_msm(bases, witness.openings.back());
            }
        }
        EXPECT_TRUE(knowledge::verify(pp, statement, knowledge::prove(pp, statement, witness)));
        witness.openings[0][0] += cp.ring_ctx->get_one();
        EXPECT_FALSE(knowledge::verify(pp, statement, knowledge::prove(pp, statement, witness)));
    }
}

} // namespace
