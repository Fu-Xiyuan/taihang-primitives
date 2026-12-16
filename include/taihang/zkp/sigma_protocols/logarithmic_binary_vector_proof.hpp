/****************************************************************************
 * @file      logarithmic_binary_vector_proof.hpp
 * @brief     Logarithmic-size proof for vector commitments to bits.
 *
 * For a commitment P = sum_i (g_i*a_i + h_i*b_i) + u*r, 
 * the two constraints a_i*b_i = 0 and b_i = a_i - 1 imply that a_i is a bit. 
 * Equation (4) combines the constraints into one inner-product relation
 *
 *   <a - z*1, y^n o (b + z*1)> = (z - z^2) * sum_i y^i,
 *
 * where y^n = (1, y, ..., y^(n-1)) and o denotes componentwise multiplication. 
 * The Bulletproof inner-product argument gives logarithmic proof size.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_LOGARITHMIC_BINARY_VECTOR_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_LOGARITHMIC_BINARY_VECTOR_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/range_proofs/inner_product_proof.hpp>

namespace taihang::zkp::nizk::logarithmic_binary_vector {

/** @brief Generator bases and arithmetic contexts for a power-of-two vector length. */
struct PublicParameters {
    int curve_id;
    std::size_t vector_length;
    std::size_t rounds;

    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;

    /// Value and blinding bases in T_j = g*t_j + h*tau_j.
    ECPoint g;
    ECPoint h;

    /// Blinding base of the vector commitment P.
    ECPoint u;

    /// Generator carrying the scalar inner product.
    ECPoint inner_product_u;

    std::vector<ECPoint> vector_g;
    std::vector<ECPoint> vector_h;
};

/** @brief Public commitment P = sum_i (g_i*a_i + h_i*b_i) + u*r. */
struct Statement {
    ECPoint p;
};

/** @brief Opening of P with a_i in {0, 1} and b_i = a_i - 1. */
struct Witness {
    std::vector<ZnElement> a;
    std::vector<ZnElement> b;
    ZnElement r;
};

/** @brief Polynomial commitments, scalar responses, and inner-product proof. */
struct Proof {
    /// Commitment A to the random vectors alpha and beta.
    ECPoint a;
    /// Commitments T1 and T2 to the nonconstant coefficients of t(X).
    ECPoint t1;
    ECPoint t2;
    /// Evaluation t(x) and blinding responses for T(x) and P + x*A.
    ZnElement t;
    ZnElement tau;
    ZnElement mu;
    range_proofs::inner_product::Proof inner_product;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the point and scalar contexts 
     * and both inner-product vectors before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Initialize the commitments, responses, and inner-product proof for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/** @brief Create deterministic, curve-bound generators for a power-of-two vector length. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the proof with the generator bases of a parent protocol.
 *
 * The two vector bases have the same power-of-two length. 
 * The caller supplies independent, nonidentity generators in @p group_ctx 
 * and a scalar ring modulo the group order.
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
 * @brief Prove that P commits to a bit vector a and the vector b = a - 1.
 *
 * The prover commits to two random vectors and to the nonconstant coefficients of t(X) = <l(X), r(X)>. 
 * The inner-product proof opens the two vectors at the Fiat-Shamir challenge x.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the polynomial identity and the inner-product argument.
 * @param context Associated data used by the prover.
 * @note This relation places no restriction on the number of ones in a.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Common prover and verifier for the two relations in Section 2.4.
namespace detail {

/**
 * @brief Public commitment and optional number of ones.
 *
 * A weight of zero requires every bit to be zero. 
 * An absent weight imposes only the bit constraints.
 */
struct Relation {
    const ECPoint& p;
    std::optional<std::size_t> weight;
};

PublicParameters setup(int curve_id, std::size_t vector_length, const std::string& domain);

Proof prove(const PublicParameters& pp,
            const Relation& statement,
            const Witness& witness,
            std::string_view context);

bool verify(const PublicParameters& pp,
            const Relation& statement,
            const Proof& proof,
            std::string_view context);

} // namespace detail

} // namespace taihang::zkp::nizk::logarithmic_binary_vector

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_LOGARITHMIC_BINARY_VECTOR_PROOF_HPP
