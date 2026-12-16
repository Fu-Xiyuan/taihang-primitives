/****************************************************************************
 * @file      aggregate_range_proof.hpp
 * @brief     Bulletproof range argument for an aggregate commitment.
 *
 * For public nonzero weights w_j and a commitment
 *
 *   V = g*r + h*sum_j w_j*v_j,
 *
 * the prover demonstrates knowledge of an opening with every v_j in [0, 2^range_bits). 
 * The proof uses the bit decomposition and inner-product argument of Figure 3.
 *
 * A weighted sum need not determine the individual values. 
 * When the values also occur in another statement, 
 * the parent protocol must establish that the same values occur in both relations.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_RANGE_PROOFS_AGGREGATE_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_RANGE_PROOFS_AGGREGATE_RANGE_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/range_proofs/inner_product_proof.hpp>

namespace taihang::zkp::range_proofs::aggregate_range {

/** @brief Generator bases and arithmetic contexts for the aggregate range proof. */
struct PublicParameters {
    int curve_id;
    /// Bits per value, number of values, and padded inner-product length.
    std::size_t range_bits;
    std::size_t value_count;
    std::size_t vector_length;
    std::size_t rounds;
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;
    ECPoint g; ///< Blinding base of V.
    ECPoint h; ///< Value base of V.
    ECPoint u; ///< Generator carrying the scalar inner product.
    std::vector<ECPoint> vector_g;
    std::vector<ECPoint> vector_h;
};

/** @brief Aggregate commitment V and the nonzero weights w_j. */
struct Statement {
    ECPoint aggregate;
    std::vector<ZnElement> weights;
};

/** @brief Values v_j in weight order and the blinding factor r opening V. */
struct Witness {
    std::vector<ZnElement> values;
    ZnElement randomness; ///< Blinding factor of the aggregate commitment.
};

/** @brief Commitments, scalar responses, and logarithmic inner-product proof. */
struct Proof {
    /// Commitments A and S to the bit vectors and their masks.
    ECPoint a;
    ECPoint s;
    /// Commitments T1 and T2 to the nonconstant coefficients of t(X).
    ECPoint t1;
    ECPoint t2;
    /// Blinding responses taux and mu and evaluation t(x).
    ZnElement taux;
    ZnElement mu;
    ZnElement t;
    range_proofs::inner_product::Proof inner_product;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note The caller must initialize the point and scalar contexts 
     * and the inner-product proof before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Range proof with the aggregate commitment computed after A and S.
 *
 * Here the Fiat-Shamir challenge z determines the weights. 
 * The prover includes V in the proof and the verifier reconstructs the same weights from A and S.
 */
struct DelayedProof : Proof {
    ECPoint aggregate;
    bool operator==(const DelayedProof& other) const;
    bool operator!=(const DelayedProof& other) const {
        return !(*this == other);
    }
    friend std::ostream& operator<<(std::ostream& os,
                                    const DelayedProof& proof);
    friend std::istream& operator>>(std::istream& is, DelayedProof& proof);
};

/**
 * @brief Create deterministic, curve-bound generators for the range argument.
 * @param curve_id OpenSSL curve identifier.
 * @param range_bits Power-of-two bit length smaller than the bit length of the scalar modulus.
 * @param value_count Number of committed values, at least one.
 */
PublicParameters setup(int curve_id,
                       std::size_t range_bits,
                       std::size_t value_count);

/**
 * @brief Set up the proof with the commitment bases of a parent protocol.
 * @note The caller supplies independent generators with compatible arithmetic contexts.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t range_bits,
                       std::size_t value_count,
                       const ECPoint& g,
                       const ECPoint& h,
                       const ECPoint& u);

/**
 * @brief Prove knowledge of an opening of V with all values in the prescribed range.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the polynomial identity and the logarithmic inner-product argument.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

/**
 * @brief Commit to the bit vectors before deriving the aggregate commitment.
 *
 * For zero-based j, the challenge z gives w_j = z^(j+2). 
 * The prover computes V from the values and their individual blinding factors. 
 * In the heterogeneous k-out-of-n range proof, unselected indices contribute zero to both sums.
 *
 * @note The parent protocol proves that the aggregate opens to the same values as its own commitment.
 */
DelayedProof prove_delayed(const PublicParameters& pp,
                           const std::vector<ZnElement>& values,
                           const std::vector<ZnElement>& randomness,
                           std::string_view context = {});

/**
 * @brief Verify the range proof for the aggregate included in @p proof.
 *
 * The parent verifier checks the homomorphism equation relating this aggregate to the parent statement.
 */
bool verify_delayed(const PublicParameters& pp,
                    const DelayedProof& proof,
                    std::string_view context = {});

/** @brief Reconstruct the coefficients z^2, ..., z^(value_count+1) of the aggregate. */
std::vector<ZnElement> delayed_weights(const PublicParameters& pp,
                                       const DelayedProof& proof,
                                       std::string_view context = {});

/** @brief Initialize the scalar responses, commitments, and inner-product proof. */
Proof initialize_proof(const PublicParameters& pp);

/** @brief Initialize the range proof and its additional aggregate commitment. */
DelayedProof initialize_delayed_proof(const PublicParameters& pp);

// Range proof rounds for an aggregate supplied by a parent protocol.
namespace detail {

using ScalarVector = std::vector<ZnElement>;

/** @brief Private bit vectors, masks, and blinding factors of A and S. */
struct ProverState {
    ScalarVector a_left;
    ScalarVector a_right;
    ScalarVector s_left;
    ScalarVector s_right;
    ZnElement alpha;
    ZnElement rho;
};

/**
 * @brief Coefficients of l(X) and r(X) and blinding factors for the polynomial commitments.
 */
struct Polynomial {
    ScalarVector l0;
    ScalarVector l1;
    ScalarVector r0;
    ScalarVector r1;
    ZnElement alpha;
    ZnElement rho;
    ZnElement tau1;
    ZnElement tau2;
};

/**
 * @brief Commit to the bit decompositions and their masks, padding the vectors with zeros.
 */
ProverState prepare(const PublicParameters& pp, const ScalarVector& values, Proof& proof);

/**
 * @brief Construct l(X) and r(X) and commit to the nonconstant coefficients of t(X).
 * @param factor Common multiplier of all weights in the aggregate commitment.
 */
Polynomial commit(const PublicParameters& pp,
                  ProverState&& state,
                  const ScalarVector& weights,
                  const ZnElement& y,
                  const ZnElement& z,
                  const ZnElement& factor,
                  Proof& proof);

/**
 * @brief Compute the scalar responses and the embedded inner-product proof.
 * @note The parent transcript must bind the statement, A, S, T1, T2, and x.
 */
void respond(const PublicParameters& pp,
             Polynomial&& polynomial,
             const ZnElement& aggregate_r,
             const ZnElement& y,
             const ZnElement& z,
             const ZnElement& x,
             Proof& proof,
             std::string_view context);

/**
 * @brief Verify the polynomial and inner-product equations with one MSM.
 *
 * The parent supplies the points and scalars defining V, 
 * so the verifier can include them directly in the final group equation.
 */
bool verify_embedded(const PublicParameters& pp,
                     const std::vector<const ECPoint*>& aggregate_points,
                     const ScalarVector& aggregate_scalars,
                     const ScalarVector& weights,
                     const ZnElement& y,
                     const ZnElement& z,
                     const ZnElement& x,
                     const Proof& proof,
                     std::string_view context);

/**
 * @brief Prove an inner-product relation with scaled generators.
 *
 * The public point has the form
 *
 *   P = <G, a> + <H', b> + u' * <a, b>,
 *
 * where H'_i = H_i * h_factors[i] and u' = u * u_factor. 
 * The standalone inner-product argument includes P in its Fiat-Shamir input. 
 * An embedded proof binds the components of P in the parent transcript.
 */
inner_product::Proof prove_scaled_inner_product(const inner_product::PublicParameters& pp,
                                                const inner_product::Statement& statement,
                                                const inner_product::Witness& witness,
                                                const std::vector<ZnElement>& h_factors,
                                                const ZnElement& u_factor,
                                                std::string_view context = {});

/** @brief Verify the inner-product argument with the same factors for H and u. */
bool verify_scaled_inner_product(const inner_product::PublicParameters& pp,
                                 const inner_product::Statement& statement,
                                 const inner_product::Proof& proof,
                                 const std::vector<ZnElement>& h_factors,
                                 const ZnElement& u_factor,
                                 std::string_view context = {});

} // namespace detail

} // namespace taihang::zkp::range_proofs::aggregate_range
#endif // TAIHANG_PROTOCOLS_ZKP_RANGE_PROOFS_AGGREGATE_RANGE_PROOF_HPP
