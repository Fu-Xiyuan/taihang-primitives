#include <gtest/gtest.h>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/any_out_of_many_proof.hpp>

namespace {

using namespace taihang;
namespace protocol = taihang::zkp::koon::any_out_of_many;

class AnyOutOfManyProofTest : public ::testing::Test {
protected:
    AnyOutOfManyProofTest()
        : pp(protocol::setup(NID_X9_62_prime256v1, 4)),
          randomness(gen_random_znelement_vector(pp.ring_ctx, 4)) {
        for (std::size_t j = 0; j < 4; ++j) {
            const ZnElement value(pp.ring_ctx, BigInt(uint64_t{j == 1 ? 0 : j + 2}));
            statement.commitments.push_back(ec_point_msm(pp.g, randomness[j], pp.h, value));
        }
        statement.count = 1;
        witness.bits.assign(4, pp.ring_ctx->get_zero());
        witness.bits[1] = pp.ring_ctx->get_one();
        witness.randomness = {randomness[1]};
    }

    protocol::PublicParameters pp;
    std::vector<ZnElement> randomness;
    protocol::Statement statement;
    protocol::Witness witness;
};

TEST_F(AnyOutOfManyProofTest, AcceptsZeroOpeningAndAssociatedContext) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness, "payment");
    EXPECT_TRUE(protocol::verify(pp, statement, proof, "payment"));
    EXPECT_FALSE(protocol::verify(pp, statement, proof, "other-payment"));
}

TEST_F(AnyOutOfManyProofTest, RejectsChangedPublicInput) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    statement.commitments[1] = statement.commitments[1] + pp.h;
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(AnyOutOfManyProofTest, RejectsWrongWitness) {
    witness.bits[1] = pp.ring_ctx->get_zero();
    witness.bits[2] = pp.ring_ctx->get_one();
    witness.randomness = {randomness[2]};
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(AnyOutOfManyProofTest, FreshMasksAndResponseTampering) {
    protocol::Proof proof = protocol::prove(pp, statement, witness);
    const protocol::Proof other = protocol::prove(pp, statement, witness);
    EXPECT_NE(proof, other);
    proof.f_s += pp.ring_ctx->get_one();
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(AnyOutOfManyProofTest, SerializationRoundTripAndTruncation) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    std::ostringstream output;
    output << proof;
    protocol::Proof decoded = protocol::initialize_proof(pp);
    std::istringstream input(output.str());
    input >> decoded;
    ASSERT_TRUE(input);
    EXPECT_EQ(proof, decoded);
    EXPECT_TRUE(protocol::verify(pp, statement, decoded));
    for (const std::size_t length : {std::size_t{0}, output.str().size() / 2,
        output.str().size() - 1}) {
        std::istringstream truncated(output.str().substr(0, length));
        decoded = protocol::initialize_proof(pp);
        truncated >> decoded;
        EXPECT_TRUE(truncated.fail());
    }
}

TEST_F(AnyOutOfManyProofTest, RejectsInvalidCountAndPackedOpeningLength) {
    EXPECT_THROW(protocol::setup(NID_X9_62_prime256v1, 3), std::invalid_argument);
    auto incomplete = witness;
    incomplete.randomness.clear();
    EXPECT_THROW(protocol::prove(pp, statement, incomplete), std::invalid_argument);
    statement.count = pp.statement_count + 1;
    EXPECT_THROW(protocol::prove(pp, statement, witness), std::invalid_argument);
}

TEST_F(AnyOutOfManyProofTest, RejectsMalformedDimensions) {
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    statement.commitments.pop_back();
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(AnyOutOfManyProofTest, AcceptsEmptySelectionAndRejectsWrongCardinality) {
    // With no decoy accounts the indication bit vector has n zero entries 
    // and the list of blinding factors is empty.
    statement.count = 0;
    witness.bits.assign(4, pp.ring_ctx->get_zero());
    witness.randomness.clear();
    const protocol::Proof proof = protocol::prove(pp, statement, witness);
    EXPECT_TRUE(protocol::verify(pp, statement, proof));
    statement.count = 1;
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

TEST_F(AnyOutOfManyProofTest, AcceptsAllOpeningsAndBindsTheirOrder) {
    statement.count = 4;
    witness.bits.assign(4, pp.ring_ctx->get_one());
    witness.randomness = randomness;
    for (std::size_t j = 0; j < 4; ++j) {
        statement.commitments[j] = pp.g * randomness[j];
    }
    const auto proof = protocol::prove(pp, statement, witness);
    EXPECT_TRUE(protocol::verify(pp, statement, proof));
    std::swap(statement.commitments.front(), statement.commitments.back());
    EXPECT_FALSE(protocol::verify(pp, statement, proof));
}

} // namespace
