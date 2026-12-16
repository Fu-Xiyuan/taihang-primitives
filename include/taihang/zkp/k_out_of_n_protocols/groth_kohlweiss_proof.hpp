/****************************************************************************
 * @file      groth_kohlweiss_proof.hpp
 * @brief     Groth-Kohlweiss 1-out-of-n proof of an opening to zero.
 *
 * For n = 2^m commitments, 
 * the prover knows an index l and a blinding factor r such that C_l = g*r. 
 * The protocol in Section 3.1 commits to the m bits of l 
 * and proves that each entry is a bit.
 *
 * For every public index j, 
 * the bit responses determine a polynomial p_j(X) of degree at most m. 
 * Its coefficient of X^m is one for j = l and zero otherwise. 
 * Subtracting the correction terms for the lower degrees 
 * leaves a commitment to zero.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <span>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/linear_binary_vector_proof.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {

/** @brief Public parameters for the Groth-Kohlweiss 1-out-of-n proof. */
struct PublicParameters {
    std::size_t statement_count = 0;
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;
    /// Blinding base for the public commitments and the commitment to the index bits.
    ECPoint g;
    /// Generator vector for the m bits of the secret index.
    std::vector<ECPoint> index_g;
};

/** @brief Public commitments C_0, ..., C_{n-1}. */
struct Statement {
    std::vector<ECPoint> commitments;
};

/** @brief Index l and randomness r satisfying C_l = g*r. */
struct Witness {
    std::size_t index;
    ZnElement randomness;
};

/** @brief Commitment to the index, proof of the bit constraints, and opening to zero. */
struct Proof {
    /// Commitment B to the binary representation of l.
    ECPoint index_commitment;
    nizk::linear_binary_vector::Proof linear_binary;
    /// Correction terms for degrees 0 through m-1.
    std::vector<ECPoint> correction_commitments;
    /// Blinding response z in the final commitment equation.
    ZnElement z;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the commitments and scalar responses with initialize_proof() before reading.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Set up the proof for n = 2^m commitments with m >= 1. */
PublicParameters setup(int curve_id, std::size_t statement_count);

/** @brief Initialize the bit proof and the m correction terms for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of an opening to zero for one of the n commitments.
 * @param context Optional associated data that must also be supplied to verify().
 * @throws std::invalid_argument If the dimensions or contexts are incompatible or the supplied opening is invalid.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the bit proof and the opening of the resulting commitment to zero. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Index polynomials shared with the homogeneous k-out-of-n proofs.
namespace detail {

/**
 * @brief Compute the coefficients of the index polynomials in Equation (7).
 *
 * Entry (d, j) is the coefficient of X^d in p_j(X), for 0 <= d < m. 
 * The coefficient of X^m is determined by the committed index and is omitted.
 */
std::vector<std::vector<ZnElement>> selector_coefficients(std::span<const ZnElement> bits,
                                                          std::span<const ZnElement> masks);

/** @brief Evaluate p_j(x) for every j from the bit responses f_i(x). */
std::vector<ZnElement> selector_weights(std::span<const ZnElement> responses,
                                        const ZnElement& x);

} // namespace detail

} // namespace taihang::zkp::koon::groth_kohlweiss

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
