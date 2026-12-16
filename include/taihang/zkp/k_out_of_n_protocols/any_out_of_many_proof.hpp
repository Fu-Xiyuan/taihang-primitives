/****************************************************************************
 * @file      any_out_of_many_proof.hpp
 * @brief     ZGSX23 any-out-of-many proof of openings to zero.
 *
 * Given n Pedersen commitments C_i = g*r_i + h*v_i, 
 * the prover demonstrates knowledge of openings to zero at k distinct indices. 
 * The remaining commitments are unrestricted. 
 * Anonymous PGC uses this protocol for the proof of decoy integrity in Section 6.2.
 *
 * The indication bit vector b satisfies b_i*(b_i - 1) = 0 and sum_i b_i = k.
 * Powers of y combine the selected openings into one inner-product argument.
 * At k = 0 the vector b is zero and the list of openings is empty.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_ANY_OUT_OF_MANY_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_ANY_OUT_OF_MANY_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/zkp/range_proofs/inner_product_proof.hpp>

namespace taihang::zkp::koon::any_out_of_many {

/** @brief Generator bases and arithmetic contexts for the any-out-of-many proof. */
struct PublicParameters {
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;
    ECPoint g;
    ECPoint h;

    /// Number of commitments, always a power of two.
    std::size_t statement_count;

    /// Blinding base of the vector commitment and base of the inner-product argument.
    ECPoint u;

    /// Generator basis for the indication bit vector b.
    std::vector<ECPoint> vector_g;

    /// Generator basis for b - 1^n.
    std::vector<ECPoint> vector_h;
};

/** @brief Public commitments and number k of openings to zero. */
struct Statement {
    /// Pedersen commitments C_i = g*r_i + h*v_i.
    std::vector<ECPoint> commitments;

    /// Cardinality of the subset.
    std::size_t count;
};

/** @brief Indication bit vector of the subset and blinding factors of its commitments. */
struct Witness {
    /// The i-th bit is one if the subset contains i.
    std::vector<ZnElement> bits;

    /// Blinding factors r_i for the selected indices in increasing order.
    std::vector<ZnElement> randomness;
};

/** @brief Proof of the bit constraints, the weight constraint, and the openings to zero. */
struct Proof {
    /// Commitment A to b and b - 1^n.
    ECPoint a;

    /// Commitment S to the two masking vectors.
    ECPoint s;

    /// Commitment T1 to the linear coefficient of t(X).
    ECPoint t1;

    /// Commitment T2 to the quadratic coefficient of t(X).
    ECPoint t2;

    /// Commitment E to the linear term of sum_i l_i(X)*C_i.
    ECPoint e;

    /// Blinding response for T1 and T2.
    ZnElement taux;

    /// Blinding response for A and S.
    ZnElement mu;

    /// Inner product t = <l(x), r(x)>.
    ZnElement t;

    /// Response for the weighted sum of the selected blinding factors.
    ZnElement f_s;

    /// Inner-product proof for the modified generator basis.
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

/** @brief Set up the proof for a power-of-two number of commitments. */
PublicParameters setup(int curve_id, std::size_t statement_count);
/** @brief Use the commitment bases and arithmetic contexts of a parent protocol. */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count);

/**
 * @brief Prove knowledge of k openings to zero in @p statement.
 *
 * The witness contains n bits and exactly k blinding factors. 
 * The blinding factors follow the increasing order of the indices whose bits are one.
 *
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the polynomial identity and the inner-product argument.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

/**
 * @brief Initialize the commitments, responses, and inner-product proof for deserialization.
 */
Proof initialize_proof(const PublicParameters& pp);

} // namespace taihang::zkp::koon::any_out_of_many

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_ANY_OUT_OF_MANY_PROOF_HPP
