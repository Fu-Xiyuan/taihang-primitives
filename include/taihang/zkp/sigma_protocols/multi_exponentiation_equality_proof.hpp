/****************************************************************************
 * @file      multi_exponentiation_equality_proof.hpp
 * @brief     Logarithmic-size argument for multi-exponentiation equality.
 *
 * The public points G and P have representations
 *
 *   G = sum_i g_i * a_i,
 *   P = sum_i p_i * a_i
 *
 * with the same exponent vector a. 
 * The prover folds both generator bases with a common Fiat-Shamir challenge in each round. 
 * The verifier checks both equations against the same final scalar.
 *
 * As in the single multi-exponentiation argument, 
 * the parent protocol supplies the masking required for zero knowledge.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_EQUALITY_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_EQUALITY_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>

namespace taihang::zkp::nizk::multi_exponentiation_equality {

/**
 * @brief Generator bases and arithmetic contexts for the two relations.
 *
 * The two bases have the same power-of-two length. 
 * A parent protocol may supply identity points for coordinates introduced by zero padding.
 */
struct PublicParameters {
    /// OpenSSL curve identifier.
    int curve_id;

    /// Number of entries in g, p, and a.
    std::size_t vector_length;

    /// Number of folding rounds, equal to log2(vector_length).
    std::size_t rounds;

    /// Shared elliptic-curve context.
    std::shared_ptr<ECGroup> group_ctx;

    /// Scalar field modulo the group order.
    std::shared_ptr<Zn> ring_ctx;

    /// Generator basis for the representation of G.
    std::vector<ECPoint> g;

    /// Generator basis for the representation of P.
    std::vector<ECPoint> p;
};

/** @brief Public points G and P with a common exponent vector. */
struct Statement {
    ECPoint g;
    ECPoint p;
};

/** @brief Exponents in the two multi-exponentiation relations. */
struct Witness {
    std::vector<ZnElement> a;
};

/** @brief Four cross commitments per folding round and one final scalar. */
struct Proof {
    /// L commitments for the representation of G.
    std::vector<ECPoint> left_g;

    /// R commitments for the representation of G.
    std::vector<ECPoint> right_g;

    /// L commitments for the representation of P.
    std::vector<ECPoint> left_p;

    /// R commitments for the representation of P.
    std::vector<ECPoint> right_p;

    /// Final folded scalar a, common to both relations.
    ZnElement a;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note The caller must initialize the point and scalar contexts 
     * and size all four vectors to PublicParameters::rounds before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the four folding vectors and final scalar for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/** @brief Create two deterministic generator bases of the same power-of-two length. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the argument with the two bases of a parent protocol.
 *
 * Both bases must use @p group_ctx and have the same power-of-two length. 
 * The scalar modulus must equal the group order. 
 * The parent protocol specifies any additional requirements on the generators.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const std::vector<ECPoint>& generators_g,
                       const std::vector<ECPoint>& generators_p);

/**
 * @brief Prove that G and P have the same exponent vector.
 *
 * Each round appends the four cross commitments to the transcript before deriving x. 
 * Both relations use the folded vector a_L + x*a_R.
 *
 * @param context Optional associated data included in each folding challenge.
 * @note At length one the proof consists of the input scalar. 
 * There is no challenge binding @p context in this case.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify both multi-exponentiation relations.
 *
 * The verifier computes the folding coefficients once and evaluates one MSM for each basis. 
 * At length one the two equations reduce to G = g_0 * a_0 and P = p_0 * a_0.
 *
 * @param context Associated data used by the prover.
 * @note The caller must provide compatible parameter, statement, and proof contexts.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::nizk::multi_exponentiation_equality

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_EQUALITY_PROOF_HPP
