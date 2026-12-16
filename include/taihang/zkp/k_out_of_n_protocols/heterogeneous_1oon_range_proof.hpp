/****************************************************************************
 * @file      heterogeneous_1oon_range_proof.hpp
 * @brief     Heterogeneous 1-out-of-n range proof.
 *
 * Let S commit to the indication bit vector of an index l. 
 * The prover knows a preimage (a, b) of Y_l under F_l 
 * and proves that one specified coordinate lies in [0, 2^range_bits). 
 * Each F_j has two inputs and two outputs.
 *
 * In Figure 8, (a, b) is the inverse secret key and the updated balance. 
 * A single commitment V suffices for the range proof on b. 
 * The two output equations and the equation for V 
 * are combined into one homomorphism on the vector committed in P.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_1OON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_1OON_RANGE_PROOF_HPP

#include <array>
#include <cstddef>
#include <iosfwd>
#include <string_view>
#include <vector>

#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>
#include <taihang/zkp/sigma_protocols/homomorphism_evaluation_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_1oon_range {

using SelectorParameters = nizk::fixed_weight_binary_vector::PublicParameters;
using nizk::fixed_weight_binary_vector::Selector;
using nizk::fixed_weight_binary_vector::SelectorOpening;

/**
 * @brief Generator bases and arithmetic contexts for the two commitments and range proof.
 */
struct PublicParameters {
    SelectorParameters selector;
    /// Index of the bounded coordinate in the preimage (a, b).
    std::size_t range_coordinate;
    nizk::homomorphism_evaluation::PublicParameters commitment;
    nizk::multi_exponentiation::PublicParameters consistency;
    range_proofs::aggregate_range::PublicParameters range;
};

/** @brief Public homomorphisms, their images, and the commitment S to the index. */
struct Statement {
    /// Bases of the two rows of F_j in row-major order.
    std::vector<std::array<ECPoint, 4>> bases;
    std::vector<std::array<ECPoint, 2>> outputs;
    Selector selector;
};

/** @brief Opening of S and preimage of the corresponding public image. */
struct Witness {
    SelectorOpening opening;
    std::array<ZnElement, 2> preimage;
};

/**
 * @brief Heterogeneous range proof for the index committed in S.
 *
 * The commitment S is part of the public statement. 
 * It can also be used in a homogeneous 1-out-of-n range proof on the same ordered set.
 */
struct Proof {
    ECPoint p; ///< Commitment to the indication bit vector, preimages, and blinding factors.
    ECPoint v; ///< Commitment to the bounded coordinate.
    /// Commitment and blinding response for the representation of P - S.
    ECPoint a_x;
    ZnElement f;
    nizk::fixed_weight_binary_vector::Proof binary;
    nizk::multi_exponentiation::Proof representation;
    nizk::homomorphism_evaluation::Proof homomorphism;
    range_proofs::aggregate_range::Proof range;

    bool operator==(const Proof& other) const = default;
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Initialize all embedded proofs with initialize_proof() before reading. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Create deterministic generators for n = 2^m homomorphisms with m >= 1. */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t range_bits,
                       std::size_t range_coordinate = 0);

/**
 * @brief Set up the proof with an existing basis for the indication bit vector.
 * @throws std::invalid_argument If the number of generators, 
 * their group contexts, or the number of folding rounds 
 * is inconsistent with a power-of-two length n >= 2, or a generator is the identity.
 */
PublicParameters setup(const SelectorParameters& selector,
                       std::size_t range_bits,
                       std::size_t range_coordinate = 0);

/** @brief Initialize the bit, multi-exponentiation, homomorphism, and range proofs. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of a preimage at the committed index and the range of its designated coordinate.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the bit proof on S, the range proof on V, and their relations to P. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::heterogeneous_1oon_range

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_1OON_RANGE_PROOF_HPP
