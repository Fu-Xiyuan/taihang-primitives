/****************************************************************************
 * @file      attema_cramer_fehr_proof.hpp
 * @brief     Attema-Cramer-Fehr k-out-of-n proof for discrete logarithms.
 *
 * Let c_1, ..., c_n be public points with common base g. 
 * The prover constructs a polynomial q of degree at most n-k with q(0) = 1 
 * and proves the n equations
 *
 *   c_j * q(j) = g * b_j,     j = 1, ..., n.
 *
 * At most n-k of the evaluation points can be roots of q. 
 * At every other point b_j/q(j) is the discrete logarithm of c_j. 
 * The amortized proof of Section 4.1 checks all n equations on one vector commitment.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_ATTEMA_CRAMER_FEHR_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_ATTEMA_CRAMER_FEHR_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/amortized_homomorphism_proof.hpp>

namespace taihang::zkp::koon::attema_cramer_fehr {

/** @brief Generator basis and arithmetic contexts for the ACF k-out-of-n proof. */
struct PublicParameters {
    int curve_id;
    std::size_t statement_count;
    std::size_t threshold;

    /// Number of folding rounds for a vector of length 2*n.
    std::size_t rounds;

    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;

    /// Common base g of the public points c_j.
    ECPoint g;

    /// Blinding base and commitment bases for the 2*n-k witness coordinates.
    ECPoint h;
    std::vector<ECPoint> vector_g;
};

/** @brief Public points c_1, ..., c_n. */
struct Statement {
    std::vector<ECPoint> points;
};

/**
 * @brief Indices of k distinct public points and their discrete logarithms.
 *
 * The i-th opening satisfies `points[indices[i]] = g * secrets[i]`. 
 * The indices are zero-based, 
 * so index j corresponds to evaluation point j+1 in the polynomial q.
 */
struct Witness {
    std::vector<std::size_t> indices;
    std::vector<ZnElement> secrets;
};

/** @brief Commitment P and amortized proof of the n homomorphism equations. */
struct Proof {
    /// Commitment to the nonconstant coefficients of q and the scalars b_j.
    ECPoint p;
    nizk::amortized_homomorphism::Proof amortized_homomorphism;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note The caller must initialize all point and scalar contexts before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize P and the embedded homomorphism proof for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Create deterministic generators for n statements and threshold k.
 * @note The statement count n is a power of two and 1 <= k <= n.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold);

/**
 * @brief Prove knowledge of k discrete logarithms in @p statement.
 * @param context Optional associated data that must also be supplied to verify().
 * @note The caller must provide compatible parameter, statement, and witness contexts.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the ACF k-out-of-n proof.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::attema_cramer_fehr

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_ATTEMA_CRAMER_FEHR_PROOF_HPP
