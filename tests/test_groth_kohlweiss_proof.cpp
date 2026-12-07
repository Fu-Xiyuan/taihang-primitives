#include <gtest/gtest.h>

#include <cstdint>
#include <string>
#include <vector>

#include <openssl/obj_mac.h>

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>

namespace {

using namespace taihang;
namespace gk = taihang::zkp::koon::groth_kohlweiss;

TEST(GrothKohlweissProofTest, ProvesOneHiddenCommitmentOpening) {
    const gk::PublicParameters pp =
        gk::setup(NID_X9_62_prime256v1, 8);
    const auto& core = pp.homogeneous_koon;
    const gk::Witness witness{
        5,
        ZnElement(core.ring_ctx, BigInt(uint64_t{17})),
        ZnElement(core.ring_ctx, BigInt(uint64_t{29}))
    };

    gk::Statement statement{core.vector_g};
    statement.commitments[witness.index] = ec_point_msm(
        core.g, witness.randomness, core.h, witness.value);

    const gk::Proof proof =
        gk::prove(pp, statement, witness, "standard-gk-test");
    EXPECT_TRUE(gk::verify(pp, statement, proof, "standard-gk-test"));
    EXPECT_FALSE(gk::verify(pp, statement, proof, "other-context"));

    gk::Statement changed = statement;
    changed.commitments[witness.index] =
        changed.commitments[witness.index] + core.u;
    EXPECT_FALSE(gk::verify(pp, changed, proof, "standard-gk-test"));

    gk::Witness wrong = witness;
    wrong.value += core.ring_ctx->get_one();
    EXPECT_FALSE(gk::verify(
        pp, statement, gk::prove(pp, statement, wrong, "standard-gk-test"),
        "standard-gk-test"));
    wrong = witness;
    wrong.index = 2;
    EXPECT_FALSE(gk::verify(
        pp, statement, gk::prove(pp, statement, wrong, "standard-gk-test"),
        "standard-gk-test"));
}

TEST(GrothKohlweissProofTest, RejectsParametersForMultipleSelections) {
    gk::PublicParameters pp{taihang::zkp::koon::homogeneous::setup(
        NID_X9_62_prime256v1, 8, 2)};
    gk::Statement statement{pp.homogeneous_koon.vector_g};
    gk::Proof proof;
    EXPECT_FALSE(gk::verify(pp, statement, proof));
}

} // namespace
