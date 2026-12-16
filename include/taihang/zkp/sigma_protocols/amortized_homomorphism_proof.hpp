/****************************************************************************
 * @file      amortized_homomorphism_proof.hpp
 * @brief     Amortized proof of homomorphism evaluation for the ACF protocol.
 *
 * Section 4.1 reduces k-out-of-n knowledge to n homomorphism equations 
 * on one committed vector. 
 * For discrete logarithms these equations are
 *
 *   c_j * q(j) = g * b_j,     j = 1, ..., n,
 *
 * where q(0) = 1 and deg(q) <= n - k. 
 * The verifier's challenge rho combines the equations into one homomorphism. 
 * A compressed sigma protocol proves that its preimage is the vector committed in P.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_AMORTIZED_HOMOMORPHISM_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_AMORTIZED_HOMOMORPHISM_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_equality_proof.hpp>

namespace taihang::zkp::nizk::amortized_homomorphism {

/** @brief Public parameters for n statements with threshold k. */
struct PublicParameters {
    int curve_id;
    std::size_t statement_count;
    std::size_t threshold;

    /// Length 2*n of the padded vector and number of folding rounds.
    std::size_t vector_length;
    std::size_t rounds;

    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;

    /// Common base of the discrete-log statements.
    ECPoint g;

    /// Blinding base of the vector commitment P.
    ECPoint u;
    std::vector<ECPoint> vector_g;
};

/** @brief Commitment P and the public points c_1, ..., c_n. */
struct Statement {
    ECPoint p;
    std::vector<ECPoint> c;
};

/**
 * @brief Opening of the vector commitment P.
 *
 * Write q(X) = 1 + sum_i a_i*X^i. The committed vector is
 *
 *   y = (a_1, ..., a_{n-k}, b_1, ..., b_n, 0^k).
 *
 * The last k entries extend the vector to a power-of-two length. 
 * They have zero coefficients in every homomorphism.
 */
struct Witness {
    std::vector<ZnElement> y;
    ZnElement r;
};

/** @brief First-round commitments and responses of the compressed sigma protocol. */
struct Proof {
    /// Commitment to a random vector and its image under the aggregate homomorphism.
    ECPoint a_p;
    ECPoint a_f;
    /// Response f = beta + e*r for the blinding factor of P.
    ZnElement f;
    multi_exponentiation_equality::Proof equality_proof;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Initialize all point and scalar contexts before deserialization. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the commitments and embedded equality proof for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Derive deterministic generators for a power-of-two statement count n.
 *
 * The threshold satisfies 1 <= k <= n. The last k entries of the commitment basis are the identity.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold);

/**
 * @brief Set up the argument with the commitment basis of a parent protocol.
 *
 * @note The vector basis has length 2*n. 
 * The caller supplies nonidentity bases g and u and independent generators for the unpadded coordinates.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t statement_count,
                       std::size_t threshold,
                       const ECPoint& g,
                       const ECPoint& u,
                       const std::vector<ECPoint>& vector_g);

/**
 * @brief Prove that the opening of P satisfies the n homomorphism equations.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the amortized proof of homomorphism evaluation.
 *
 * The verifier reconstructs the aggregate homomorphism from the public points and rho. 
 * Its image is determined by the constant coefficient q(0) = 1.
 *
 * @param context Associated data used by the prover.
 * @note The caller must provide compatible parameter, statement, and proof contexts.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::nizk::amortized_homomorphism

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_AMORTIZED_HOMOMORPHISM_PROOF_HPP
