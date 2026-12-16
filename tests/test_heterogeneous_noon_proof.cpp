#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <sstream>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_noon_proof.hpp>

namespace {

using namespace taihang;
namespace noon = zkp::koon::heterogeneous_noon;

TEST(HeterogeneousNoonProofStandaloneTest, BindsContextForOneScalarAndPaddedMaps) {
    for (const std::size_t n : {1U, 3U, 5U}) {
        const auto pp = noon::setup(NID_X9_62_prime256v1, n, 1, 1);
        const auto& cp = pp.commitment;
        noon::Statement statement;
        noon::Witness witness;
        for (std::size_t j = 0; j < n; ++j) {
            const auto a = cp.ring_ctx->gen_random();
            statement.bases.push_back({cp.vector_g[j]});
            statement.outputs.push_back({cp.vector_g[j] * a});
            witness.openings.push_back({a});
        }
        const auto proof = noon::prove(pp, statement, witness, "first");
        ASSERT_TRUE(noon::verify(pp, statement, proof, "first"));
        EXPECT_FALSE(noon::verify(pp, statement, proof, "second"));
    }
}

class HeterogeneousNoonProofTest : public ::testing::Test {
protected:
    HeterogeneousNoonProofTest() : pp(noon::setup(NID_X9_62_prime256v1, 3, 2, 3)) {
        const auto& cp = pp.commitment;

        // Three preimages of length two require two padding coordinates. 
        // Each homomorphism has three outputs, so its input and output dimensions differ.
        for (std::size_t j = 0; j < pp.statement_count; ++j) {
            const auto row = gen_random_znelement_vector(cp.ring_ctx, 2);
            witness.openings.push_back(row);
            std::vector<ECPoint> bases;
            std::vector<ECPoint> outputs;
            for (std::size_t q = 0; q < pp.output_length; ++q) {
                bases.push_back(cp.vector_g[j + q]);
                bases.push_back(cp.vector_g[j + q + 2]);
                outputs.push_back(ec_point_msm(bases[2 * q], row[0], bases[2 * q + 1], row[1]));
            }
            statement.bases.push_back(bases);
            statement.outputs.push_back(outputs);
        }
    }

    noon::PublicParameters pp;
    noon::Statement statement;
    noon::Witness witness;
};

TEST_F(HeterogeneousNoonProofTest, PaddedRectangularMapsAndStreamInput) {
    const auto proof = noon::prove(pp, statement, witness, "all");
    std::stringstream stream;
    stream << proof;
    auto decoded = noon::initialize_proof(pp);
    ASSERT_TRUE(stream >> decoded);
    EXPECT_EQ(decoded, proof);
    EXPECT_TRUE(noon::verify(pp, statement, decoded, "all"));
    EXPECT_FALSE(noon::verify(pp, statement, decoded, "other"));
    std::istringstream truncated(stream.str().substr(0, stream.str().size() - 1));
    EXPECT_FALSE(truncated >> decoded);
}

TEST_F(HeterogeneousNoonProofTest, RequiresEveryPreimageAndEveryOutput) {
    const auto proof = noon::prove(pp, statement, witness);
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        auto invalid = witness;
        invalid.openings[j][0] += pp.commitment.ring_ctx->get_one();
        EXPECT_FALSE(noon::verify(pp, statement, noon::prove(pp, statement, invalid)));
        auto changed = statement;
        changed.outputs[j][2] = changed.outputs[j][2] + pp.commitment.u;
        EXPECT_FALSE(noon::verify(pp, changed, proof));
    }
    statement.bases[0].pop_back();
    EXPECT_FALSE(noon::verify(pp, statement, proof));
}

} // namespace
