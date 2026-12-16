/****************************************************************************
 * @file      multi_exponentiation_proof.hpp
 * @brief     Logarithmic-size argument for the multi-exponentiation relation.
 *
 * The Bulletproof compression technique in Section 2.4 reduces the relation
 *
 *   G = sum_i g_i * a_i
 *
 * to a single scalar multiplication. 
 * Each round contributes two group elements L and R to the proof 
 * and halves the length of the generator and witness vectors. 
 * The prover sends the remaining scalar after the last round.
 *
 * This argument alone does not provide zero knowledge. 
 * In a compressed sigma protocol the vector a is the prover's masked response.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>

namespace taihang::zkp::nizk::multi_exponentiation {

/**
 * @brief Generator basis and arithmetic contexts for the multi-exponentiation relation.
 *
 * The generator vector has power-of-two length. 
 * A parent protocol can supply its own generators and arithmetic contexts.
 */
struct PublicParameters {
    /// OpenSSL curve identifier.
    int curve_id;

    /// Number of entries in g and a.
    std::size_t vector_length;

    /// Number of folding rounds, equal to log2(vector_length).
    std::size_t rounds;

    /// Shared elliptic-curve context.
    std::shared_ptr<ECGroup> group_ctx;

    /// Scalar field modulo the group order.
    std::shared_ptr<Zn> ring_ctx;

    /// Generator basis for the witness vector a.
    std::vector<ECPoint> g;
};

/** @brief Public relation G = sum_i g_i * a_i. */
struct Statement {
    ECPoint g;
};

/** @brief Exponents in the representation of G. */
struct Witness {
    std::vector<ZnElement> a;
};

/**
 * @brief Logarithmic-size proof of the multi-exponentiation relation.
 *
 * For a vector of length n, `left` and `right` each contain log2(n) points.
 */
struct Proof {
    /// L commitments, one for each folding round.
    std::vector<ECPoint> left;

    /// R commitments, one for each folding round.
    std::vector<ECPoint> right;

    /// Final folded scalar a.
    ZnElement a;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note The caller must initialize the scalar and point contexts 
     * and size both vectors to PublicParameters::rounds before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the folding vectors and final scalar for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/** @brief Create deterministic, curve-bound generators for a power-of-two vector length. */
PublicParameters setup(int curve_id, std::size_t vector_length);

/**
 * @brief Set up the argument with the generator basis of a parent protocol.
 *
 * The generators must belong to @p group_ctx and their number must be a power of two. 
 * The scalar ring has modulus equal to the group order.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const std::vector<ECPoint>& generators);

/**
 * @brief Prove the multi-exponentiation relation in @p statement.
 *
 * The prover splits g and a into halves and computes the cross terms
 *
 *   L = sum_i g_L,i * a_R,i,
 *   R = sum_i g_R,i * a_L,i.
 *
 * The Fiat-Shamir challenge x determines the new basis x*g_L + g_R and witness a_L + x*a_R. 
 * The corresponding public point is x*G + x^2*L + R.
 *
 * @param context Optional associated data included in each folding challenge.
 * @note At length one there is no challenge. 
 * The proof reveals the input scalar and is independent of @p context.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the multi-exponentiation argument.
 *
 * The verifier reconstructs the folding challenges 
 * and checks the final group equation with one MSM. 
 * At length one this reduces to G = g_0 * a_0.
 *
 * @param context Associated data used by the prover.
 * @note The caller must provide compatible parameter, statement, and proof contexts.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Vector commitments and scalar operations shared by the proofs of partial knowledge.
namespace detail {

/** @brief Check a dimension or index before using it to allocate or access a vector. */
void require(bool condition, const char* message);

/** @brief Compute sum_i g_i*a_i + sum_j h_j*b_j + u*r with one MSM. */
ECPoint commit_vectors(const std::vector<ECPoint>& g,
                       const std::vector<ECPoint>& h,
                       const ECPoint& u,
                       const std::vector<ZnElement>& a,
                       const std::vector<ZnElement>& b,
                       const ZnElement& r);

/** @brief Compute the vector commitment sum_i g_i*a_i + u*r. */
ECPoint commit_vector(const std::vector<ECPoint>& g,
                      const ECPoint& u,
                      const std::vector<ZnElement>& a,
                      const ZnElement& r);

/** @brief Derive a curve point from the protocol label and generator index. */
ECPoint derive_generator(const std::string& label, const ECGroup& group);

/** @brief Generate (1, base, base^2, ..., base^(length-1)). */
std::vector<ZnElement> powers(std::size_t length, const ZnElement& base);

/** @brief Return log2(vector_length) for a power-of-two vector length. */
std::size_t folding_rounds(std::size_t vector_length);

/** @brief Compute the inner product of two nonempty vectors over the same scalar field. */
ZnElement dot(const std::vector<ZnElement>& a, const std::vector<ZnElement>& b);

/** @brief Hash the transcript to a scalar, replacing zero by one. */
ZnElement nonzero_challenge(const std::string& transcript, const Zn& ring);

} // namespace detail

} // namespace taihang::zkp::nizk::multi_exponentiation

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_MULTI_EXPONENTIATION_PROOF_HPP
