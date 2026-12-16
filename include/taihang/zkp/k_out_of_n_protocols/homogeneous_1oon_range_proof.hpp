/****************************************************************************
 * @file      homogeneous_1oon_range_proof.hpp
 * @brief     Homogeneous 1-out-of-n range proof.
 *
 * For public commitments C_j = g*r_j + h*v_j 
 * and a commitment S to the indication bit vector of an index l, 
 * the prover demonstrates knowledge of an opening of C_l with v_l in the prescribed interval.
 *
 * The Groth-Kohlweiss index polynomials determine both the commitment to the selected value 
 * and the verification equation for S. 
 * Figure 8 uses this relation to prove that the sender's transfer amount is negative.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_1OON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_1OON_RANGE_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <optional>
#include <string_view>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>

namespace taihang::zkp::koon::homogeneous_1oon_range {

using SelectorParameters = nizk::fixed_weight_binary_vector::PublicParameters;
using nizk::fixed_weight_binary_vector::Selector;
using nizk::fixed_weight_binary_vector::SelectorOpening;
using Interval = homogeneous_range::Interval;

/** @brief Public parameters for the index commitment and a single range proof. */
struct PublicParameters {
    SelectorParameters selector;
    nizk::linear_binary_vector::PublicParameters index;
    range_proofs::aggregate_range::PublicParameters range;
    Interval interval;
};

/** @brief Public commitments and the commitment S to an index in the same list. */
struct Statement {
    std::vector<ECPoint> commitments; ///< C_j = g*r_j + h*v_j.
    Selector selector;
};

/** @brief Openings of S and of the corresponding commitment C_l. */
struct Witness {
    SelectorOpening opening;
    ZnElement value;
    ZnElement randomness;
};

/** @brief Bit proof, correction terms, and range proof for the selected value. */
struct Proof {
    ECPoint b;
    nizk::linear_binary_vector::Proof linear_binary;
    /// Correction terms for the public commitments and for S.
    std::vector<ECPoint> c_c;
    std::vector<ECPoint> c_s;
    ZnElement z_s; ///< Blinding response for S.
    range_proofs::aggregate_range::Proof range;
    std::optional<range_proofs::aggregate_range::Proof> shifted;

    bool operator==(const Proof& other) const = default;
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Initialize the proof with the prescribed interval before deserialization. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Set up the proof for n = 2^m commitments with m >= 1. */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t range_bits,
                       Interval interval = Interval::Nonnegative);

/**
 * @brief Set up the proof with an existing basis for the indication bit vector.
 * @throws std::invalid_argument If the number of generators, their group contexts, 
 * or the number of folding rounds is inconsistent with a power-of-two length n >= 2, or a generator is the identity.
 */
PublicParameters setup(const SelectorParameters& selector,
                       std::size_t range_bits,
                       Interval interval = Interval::Nonnegative);

/**
 * @brief Initialize the m correction terms for each equation and the required range proofs.
 */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove that the value committed at the index specified by S lies in the prescribed interval.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the index commitment and the range proof for the selected value. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::homogeneous_1oon_range

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_1OON_RANGE_PROOF_HPP
