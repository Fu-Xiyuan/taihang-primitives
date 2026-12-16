/****************************************************************************
 * @file      homomorphism_evaluation_proof.hpp
 * @brief     Compressed sigma protocol for homomorphism evaluation.
 *
 * Let P be a vector commitment and let F be the homomorphism 
 * defined by the public bases B. 
 * The prover demonstrates knowledge of a and r satisfying
 *
 *   P = sum_i G_i * a_i + u * r,
 *   Q = F(a) = sum_i B_i * a_i.
 *
 * The two equations use the same response vector. 
 * A proof of equality of multi-exponentiations reduces that vector to one scalar.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_HOMOMORPHISM_EVALUATION_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_HOMOMORPHISM_EVALUATION_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_equality_proof.hpp>

namespace taihang::zkp::nizk::homomorphism_evaluation {

/** @brief Commitment bases and arithmetic contexts for a power-of-two vector length. */
struct PublicParameters {
    int curve_id;
    std::size_t vector_length;
    std::size_t rounds;
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;
    ECPoint u;
    std::vector<ECPoint> vector_g;
};

/** @brief Commitment P, image Q, and bases defining the homomorphism F. */
struct Statement {
    ECPoint p;
    ECPoint q;
    std::vector<ECPoint> bases;
};

/** @brief Opening of P with F(a) = Q. */
struct Witness {
    std::vector<ZnElement> a;
    ZnElement r;
};

/** @brief First-round commitments, blinding response, and compressed proof of equality. */
struct Proof {
    /// Commitments A_P and A_Q to the same random vector.
    ECPoint a_p;
    ECPoint a_q;
    /// Blinding response f = beta + e*r.
    ZnElement f;
    multi_exponentiation_equality::Proof equality_proof;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the commitments, blinding response, 
     * and embedded equality proof before reading.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Create deterministic generators for the vector commitment. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the argument with the commitment bases of a parent protocol.
 * @note The caller supplies independent generators for the unpadded coordinates 
 * and a nonidentity blinding base.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& u,
                       const std::vector<ECPoint>& vector_g);

/**
 * @brief Prove that the vector committed in P is a preimage of Q.
 *
 * The prover commits to a random vector alpha under both bases. 
 * For challenge e the two responses are z = alpha + e*a and f = beta + e*r. 
 * The equality proof establishes both representations of z.
 *
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the homomorphism evaluation proof.
 * @param context Associated data used by the prover.
 * @note The caller must provide compatible parameter, statement, and proof contexts.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

/** @brief Initialize the commitments, scalar response, and embedded equality proof. */
Proof initialize_proof(const PublicParameters& pp);

} // namespace taihang::zkp::nizk::homomorphism_evaluation
#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_HOMOMORPHISM_EVALUATION_PROOF_HPP
