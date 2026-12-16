/****************************************************************************
 * @file      homogeneous_koon_range_proof.hpp
 * @brief     Homogeneous k-out-of-n range proof.
 *
 * Figure 5 proves knowledge of openings of k distinct commitments 
 * and establishes that each selected value lies in the prescribed interval. 
 * The correction terms from the homogeneous k-out-of-n proof 
 * give the verifier a commitment to
 *
 *   v_1 + z*v_2 + ... + z^(k-1)*v_k.
 *
 * The same challenge z weights the k values in the Bulletproof range argument. 
 * The prover uses the blinding factor of the aggregate commitment in the polynomial response.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_proof.hpp>
#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>

namespace taihang::zkp::koon::homogeneous_range {

/** @brief Intervals [0, 2^range_bits) and [1, 2^range_bits). */
enum class Interval { Nonnegative, Positive };

/** @brief Public parameters for n commitments and a range proof on k values. */
struct PublicParameters {
    homogeneous::PublicParameters subset;
    range_proofs::aggregate_range::PublicParameters range;
    Interval interval;
};

using Statement = homogeneous::Statement;
using Witness = homogeneous::Witness;

/**
 * @brief Homogeneous k-out-of-n range proof of Figure 5.
 *
 * The proof for a positive interval includes a second range proof on v_i - 1.
 * Both proofs use the same indices and the same powers of z.
 */
struct Proof {
    homogeneous::SelectionProof subset;
    range_proofs::aggregate_range::Proof range;
    /// The aggregate commitment for the shifted values differs by -h*sum_i w_i.
    std::optional<range_proofs::aggregate_range::Proof> shifted;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the proof with the prescribed interval and public parameters before reading.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Set up the homogeneous k-out-of-n range proof.
 *
 * The statement count n >= 2 and the number of bits per value are powers of two. 
 * The threshold k satisfies 1 <= k <= n.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits,
                       Interval interval = Interval::Nonnegative);

/** @brief Use the commitment bases and arithmetic contexts of a parent protocol. */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits,
                       Interval interval = Interval::Nonnegative);

/**
 * @brief Initialize the bit proofs, correction terms, and range proofs for deserialization.
 */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of k openings with values in the prescribed interval.
 *
 * The indices, values, and blinding factors have the same order as in the homogeneous k-out-of-n proof.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the homogeneous k-out-of-n range proof.
 *
 * The verifier reconstructs the aggregate commitment from the public commitments 
 * and the correction terms and includes it in the polynomial verification equation.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Range proof rounds common to the k-out-of-n and 1-out-of-n protocols.
namespace detail {

namespace range = range_proofs::aggregate_range;
using ScalarVector = std::vector<ZnElement>;

/**
 * @brief Fiat-Shamir challenges for Figure 5.
 *
 * In the positive interval the two proofs use independent masks and polynomial challenges. 
 * Both use the first proof's powers of z to aggregate the selected values.
 */
struct Challenges {
    ZnElement y;
    ZnElement z;
    ZnElement x;
};

/** @brief Common weights and evaluation challenges for the two range proofs. */
struct Rounds {
    Challenges value;
    std::optional<Challenges> shifted;
    /// Powers 1, z, ..., z^(k-1) in witness order.
    ScalarVector weights;
    /// Challenge x_1 for the index polynomials.
    ZnElement selector_x;
};

/** @brief Private bit vectors and masks for the requested interval. */
struct Masks {
    range::detail::ProverState value;
    std::optional<range::detail::ProverState> shifted;
};

/** @brief Polynomials for the original values and, when required, the shifted values. */
struct Polynomials {
    range::detail::Polynomial value;
    std::optional<range::detail::Polynomial> shifted;
};

/** @brief Commit to the bits and masking vectors for each range proof. */
Masks prepare(const range::PublicParameters& pp,
              const ScalarVector& values,
              range::Proof& proof,
              std::optional<range::Proof>& shifted);
/** @brief Derive the common weights after appending all bit commitments. */
Rounds first_round(const range::PublicParameters& pp,
                   const range::Proof& proof,
                   const std::optional<range::Proof>& shifted,
                   std::ostringstream& transcript);
/** @brief Commit to the nonconstant coefficients of each inner-product polynomial. */
Polynomials commit(const range::PublicParameters& pp,
                   Masks&& masks,
                   const Rounds& rounds,
                   range::Proof& proof,
                   std::optional<range::Proof>& shifted);
/** @brief Derive the evaluation challenges after appending T1 and T2 for each proof. */
void final_round(const range::PublicParameters& pp,
                 const range::Proof& proof,
                 const std::optional<range::Proof>& shifted,
                 Rounds& rounds,
                 std::ostringstream& transcript);
/**
 * @brief Complete the range proofs with the common blinding factor and separate inner-product transcripts.
 */
void respond(const range::PublicParameters& pp,
             Polynomials&& polynomials,
             const Rounds& rounds,
             const ZnElement& blinding,
             range::Proof& proof,
             std::optional<range::Proof>& shifted,
             std::string_view context);
/**
 * @brief Check the range equations using the aggregate commitment divided by x_1^m.
 *
 * For a positive interval the second equation includes the public shift -h*sum_i w_i.
 */
bool verify(const range::PublicParameters& pp,
            const Rounds& rounds,
            std::vector<const ECPoint*>& points,
            ScalarVector& scalars,
            const range::Proof& proof,
            const std::optional<range::Proof>& shifted,
            std::string_view context);

} // namespace detail

} // namespace taihang::zkp::koon::homogeneous_range
#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP
