/****************************************************************************
 * @file      fixed_weight_binary_vector_proof.hpp
 * @brief     Logarithmic-size proof for vector commitments to bits with k ones.
 *
 * The protocol for L_kbit in Section 2.4 adds the constraint <a, 1^n> = k 
 * to the two bit constraints. 
 * Adding z^2*1^n to the right vector in Equation (4) contributes
 *
 *   z^2 * <a - z*1^n, 1^n> = z^2 * (k - n*z)
 *
 * to the constant term of the inner-product polynomial. 
 * The proof has the same size as the proof for L'_bit.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_FIXED_WEIGHT_BINARY_VECTOR_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_FIXED_WEIGHT_BINARY_VECTOR_PROOF_HPP

#include <cstddef>
#include <memory>
#include <string_view>
#include <utility>
#include <vector>

#include <taihang/zkp/sigma_protocols/logarithmic_binary_vector_proof.hpp>

namespace taihang::zkp::nizk::fixed_weight_binary_vector {

// The public weight changes the statement and its Fiat-Shamir input. 
// The opening and proof have the same representation as in the logarithmic bit proof.
using logarithmic_binary_vector::PublicParameters;
using logarithmic_binary_vector::Witness;
using logarithmic_binary_vector::Proof;
using logarithmic_binary_vector::initialize_proof;

/** @brief Public commitment P = sum_i (g_i*a_i + h_i*b_i) + u*r and weight k. */
struct Statement {
    ECPoint p;
    std::size_t weight; ///< Number of ones in a, between zero and vector_length.
};

/** @brief Create deterministic generators for a power-of-two vector length. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the proof with the generator bases of a parent protocol.
 *
 * The two vector bases have the same power-of-two length. 
 * The caller supplies independent, 
 * nonidentity generators in @p group_ctx and a scalar ring module the group order.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       const ECPoint& u,
                       const ECPoint& inner_product_u,
                       const std::vector<ECPoint>& vector_g,
                       const std::vector<ECPoint>& vector_h);

/**
 * @brief Prove that P commits to a bit vector with exactly k ones.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the bit and weight constraints with one inner-product argument.
 *
 * The verifier includes k in the Fiat-Shamir input 
 * and in the constant coefficient of the inner-product polynomial.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

/**
 * @brief Commitment S to the indication bit vector of a single index.
 *
 * For the i-th unit vector e_i, the commitment is
 *
 *   S = G_i + <H, e_i - 1^n> + u*r.
 *
 * The homogeneous and heterogeneous 1-out-of-n range proofs in Figure 8 take the same S as public input. 
 * The prover uses one fresh opening for each pair of proofs.
 */
struct Selector {
    ECPoint s;
    bool operator==(const Selector& other) const = default;
};

/** @brief Index i and blinding factor r opening S. */
struct SelectorOpening {
    std::size_t index;
    ZnElement randomness;
};

/** @brief Derive the common generator basis for the two 1-out-of-n range proofs. */
PublicParameters setup_selector(const std::shared_ptr<ECGroup>& group_ctx,
                                const std::shared_ptr<Zn>& ring_ctx,
                                const ECPoint& g,
                                const ECPoint& h,
                                std::size_t statement_count);

/** @brief Commit to the indication bit vector of @p index with fresh randomness. */
std::pair<Selector, SelectorOpening> commit_selector(const PublicParameters& pp,
                                                     std::size_t index);

namespace detail {

/** @brief Check the generator basis and the power-of-two statement count n >= 2. */
bool valid_selector(const PublicParameters& pp);

} // namespace detail

} // namespace taihang::zkp::nizk::fixed_weight_binary_vector

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_FIXED_WEIGHT_BINARY_VECTOR_PROOF_HPP
