/****************************************************************************
 * @file      linear_binary_vector_proof.hpp
 * @brief     Linear-size proof for vector commitments to bits.
 *
 * Figure 2 proves that each entry a_i in the commitment
 *
 *   P = sum_i g_i * a_i + h * r
 *
 * is either zero or one. 
 * For f_i(X) = alpha_i + a_i*X, 
 * the coefficient of X^2 in f_i(X)*(X - f_i(X)) 
 * is a_i*(1 - a_i). It vanishes for a bit.
 *
 * The prover commits to the two lower coefficients and sends f_i(x) for every i. 
 * The Groth-Kohlweiss verifier also uses these responses 
 * to evaluate the index polynomials.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_LINEAR_BINARY_VECTOR_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_LINEAR_BINARY_VECTOR_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>

namespace taihang::zkp::nizk::linear_binary_vector {

/** @brief Generator basis and arithmetic contexts for the vector commitment. */
struct PublicParameters {
    int curve_id;
    std::size_t vector_length;
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;

    /// Blinding base h and generators g_i of the commitment P.
    ECPoint h;
    std::vector<ECPoint> vector_g;
};

/** @brief Public commitment P = sum_i g_i * a_i + h * r. */
struct Statement {
    ECPoint p;
};

/** @brief Bit vector a and blinding factor r opening P. */
struct Witness {
    std::vector<ZnElement> a;
    ZnElement r;
};

/** @brief First-round commitments and responses in Figure 2. */
struct Proof {
    /// A commits to alpha. C and D commit to the linear and constant coefficients.
    ECPoint a;
    ECPoint c;
    ECPoint d;
    /// Responses f_i = alpha_i + x*a_i.
    std::vector<ZnElement> f;
    /// Blinding factors of A + x*P and x*C + D.
    ZnElement z_a;
    ZnElement z_c;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the point and scalar contexts and size f to
     * PublicParameters::vector_length before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the three commitments and response vector for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/** @brief Create deterministic generators for a vector of arbitrary positive length. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the proof with an existing commitment basis.
 *
 * The caller supplies independent, nonidentity generators in @p group_ctx 
 * and a scalar ring modulo the group order. 
 * The vector length need not be a power of two.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& h,
                       const std::vector<ECPoint>& vector_g);

/**
 * @brief Prove that P is a commitment to bits.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the two commitment equations in Figure 2.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Commitment and response rounds for a proof embedded in a parent protocol.
namespace detail {

/**
 * @brief Private randomness and first-round commitments.
 *
 * The parent protocol uses alpha to construct its polynomial commitments 
 * before it derives x. 
 * The prover must keep the random scalars private and use each state only once. 
 * Two responses to distinct challenges with the same alpha reveal the committed vector.
 */
struct ProverState {
    ECPoint a;
    ECPoint c;
    ECPoint d;
    std::vector<ZnElement> alpha;
    ZnElement r_a;
    ZnElement r_c;
    ZnElement r_d;
};

/** @brief Compute A, C, and D and retain the randomness needed by respond(). */
ProverState commit(const PublicParameters& pp, const Witness& witness);

/**
 * @brief Compute f, z_a, and z_c for the challenge supplied by the parent protocol.
 *
 * @note The parent must bind the public parameters, statement, associated data,
 * and all first-round commitments before deriving the nonzero challenge. 
 * This call consumes @p state.
 */
Proof respond(const PublicParameters& pp,
              const Witness& witness,
              ProverState&& state,
              const ZnElement& challenge);

/**
 * @brief Verify both commitment equations for a given nonzero challenge.
 *
 * The parent verifier reconstructs the challenge from its own transcript. 
 * The standalone verify() function derives the challenge from the bit proof.
 */
bool verify_with_challenge(const PublicParameters& pp,
                           const Statement& statement,
                           const Proof& proof,
                           const ZnElement& challenge);

} // namespace detail

} // namespace taihang::zkp::nizk::linear_binary_vector

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_LINEAR_BINARY_VECTOR_PROOF_HPP
