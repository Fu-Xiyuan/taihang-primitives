/****************************************************************************
 * @file      heterogeneous_noon_proof.hpp
 * @brief     Heterogeneous n-out-of-n proof.
 *
 * For public homomorphisms F_1, ..., F_n and images Y_1, ..., Y_n, 
 * the prover demonstrates knowledge of x_j satisfying F_j(x_j) = Y_j for every j.
 *
 * When k = n the indication bit vector is public and consists entirely of ones. 
 * The prover commits directly to the preimages 
 * and proves one aggregate homomorphism equation.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_NOON_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_NOON_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_noon {

/** @brief Dimensions of the homomorphisms and parameters for the vector commitment. */
struct PublicParameters {
    std::size_t statement_count;
    std::size_t opening_length;
    std::size_t output_length;
    nizk::homomorphism_evaluation::PublicParameters commitment;
};

/**
 * @brief Public bases and images of the n homomorphisms.
 *
 * The q-th row of F_j starts at `bases[j][q * opening_length]`.
 */
using Statement = heterogeneous::Statement;

/** @brief Preimages of all n public images, in statement order. */
struct Witness {
    std::vector<std::vector<ZnElement>> openings; ///< Preimage x_j for each F_j.
};

/** @brief Commitment P to the preimages and proof of homomorphism evaluation. */
struct Proof {
    ECPoint p;
    nizk::homomorphism_evaluation::Proof evaluation;

    bool operator==(const Proof& other) const = default;
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note The caller must initialize all point and scalar contexts before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Set up the proof for n homomorphisms of the same dimensions.
 *
 * The commitment basis has length n*opening_length rounded up to a power of two.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t opening_length,
                       std::size_t output_length);

/** @brief Set up the proof with the group and scalar ring of a parent protocol. */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t statement_count,
                       std::size_t opening_length,
                       std::size_t output_length);

/** @brief Initialize the commitment and embedded proof for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of preimages for all n public images.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the heterogeneous n-out-of-n proof.
 *
 * The verifier derives the coefficients of the aggregate homomorphism from the public statement and P.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::heterogeneous_noon

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_NOON_PROOF_HPP
