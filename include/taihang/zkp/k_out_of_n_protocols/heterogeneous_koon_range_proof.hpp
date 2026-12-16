/****************************************************************************
 * @file      heterogeneous_koon_range_proof.hpp
 * @brief     Heterogeneous k-out-of-n range proof.
 *
 * Figure 7 uses a bridge commitment V_j = g*r_j + h*v_j for each j, 
 * where v_j is the designated coordinate of s_j*x_j. 
 * The Bulletproof verification equation uses these commitments only through the sum
 *
 *   V = sum_j z^(j+2) * V_j,     j = 0, ..., n-1.
 *
 * This implementation commits to the preimages and bits 
 * before deriving z and sends only V. 
 * An additional homomorphism equation on P 
 * proves that V is the same linear combination of the committed coordinates. 
 * This eliminates the n individual bridge commitments from the proof.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <string_view>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_proof.hpp>
#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_range {

/** @brief Public parameters for the heterogeneous proof and the aggregate range proof. */
struct PublicParameters {
    /// The extra input coordinate holds the blinding factor r_j of V_j.
    heterogeneous::PublicParameters core;
    range_proofs::aggregate_range::PublicParameters range;
    /// Zero-based coordinate of x_j whose range is proved.
    std::size_t range_coordinate = 0;
};

using Statement = heterogeneous::Statement;
/** @brief Indices, preimages, and blinding factors for the k selected images. */
struct Witness {
    std::vector<std::size_t> indices;
    std::vector<std::vector<ZnElement>> openings;
    /// Blinding factors r_j in the same order as the indices.
    std::vector<ZnElement> randomness;
};

/** @brief Heterogeneous k-out-of-n proof and range proof for the aggregate commitment V. */
struct Proof {
    heterogeneous::Proof core;
    range_proofs::aggregate_range::DelayedProof range;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note The embedded proof has output_length + 1 homomorphism evaluations. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the homomorphism and range proofs for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Set up a range proof on one coordinate of each selected preimage.
 *
 * The number n of homomorphisms and the bit length are powers of two. 
 * The threshold satisfies 1 <= k <= n and both homomorphism dimensions are positive.
 *
 * @param range_coordinate Index of the input coordinate in [0, opening_length).
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t opening_length,
                       std::size_t output_length,
                       std::size_t range_bits,
                       std::size_t range_coordinate = 0);

/** @brief Reconstruct the powers of z used in the aggregate commitment. */
std::vector<ZnElement> aggregate_weights(const PublicParameters& pp,
                                         const Statement& statement,
                                         const Proof& proof,
                                         std::string_view context = {});

/**
 * @brief Prove knowledge of k preimages whose designated coordinates lie in [0, 2^range_bits).
 *
 * The prover supplies one blinding factor per selected preimage. 
 * Unselected indices contribute zeros to the n bit decompositions.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the range proof and check the aggregate commitment against P. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::heterogeneous_range
#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP
