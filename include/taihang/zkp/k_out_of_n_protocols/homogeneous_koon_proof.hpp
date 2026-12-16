/****************************************************************************
 * @file      homogeneous_koon_proof.hpp
 * @brief     Homogeneous k-out-of-n proof.
 *
 * Figure 4 generalizes the Groth-Kohlweiss 1-out-of-n proof to k distinct commitments. 
 * For n = 2^m the prover knows indices l_i and openings (r_i, v_i) satisfying
 *
 *   C_{l_i} = g*r_i + h*v_i,     i = 1, ..., k.
 *
 * The prover commits to the binary representations of the indices in B 
 * and to the indication bit vector s of the subset in P. 
 * Equation (8) gives a random linear combination of the k commitments. 
 * Equation (9) relates the same indices to s. 
 * Proving that every entry of s is a bit rules out repeated indices.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/linear_binary_vector_proof.hpp>
#include <taihang/zkp/sigma_protocols/logarithmic_binary_vector_proof.hpp>

namespace taihang::zkp::koon::homogeneous {

/** @brief Generator bases and arithmetic contexts for the homogeneous k-out-of-n proof. */
struct PublicParameters {
    int curve_id;
    std::size_t statement_count;
    std::size_t threshold;
    std::size_t index_bits;

    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;

    /// Blinding and value bases in C_j = g*r_j + h*v_j.
    ECPoint g;
    ECPoint h;

    /// Blinding and inner-product bases for the proofs of the bit constraints.
    ECPoint u;
    ECPoint inner_product_u;
    std::vector<ECPoint> vector_g;
    std::vector<ECPoint> vector_h;
    std::vector<ECPoint> index_g;
};

/** @brief Public commitments C_0, ..., C_{n-1}. */
struct Statement {
    std::vector<ECPoint> commitments;
};

/**
 * @brief Indices and openings of k distinct commitments.
 *
 * The i-th pair `randomness[i]`, `values[i]` opens `commitments[indices[i]]`.
 * The indices are zero-based and need not be sorted.
 */
struct Witness {
    std::vector<std::size_t> indices;
    std::vector<ZnElement> values;
    std::vector<ZnElement> randomness;
};

/**
 * @brief Commitments and responses common to Figures 4 and 5.
 *
 * The linear-size bit proof applies to the k*m bits committed in B. 
 * The logarithmic-size bit proof applies to the n entries of the indication bit vector committed in P. 
 * The two lists of correction terms relate these commitments to the same index polynomials.
 */
struct SelectionProof {
    ECPoint b;
    ECPoint p;
    nizk::linear_binary_vector::Proof linear_binary;
    /// Correction terms for the weighted sum in Equation (8).
    std::vector<ECPoint> c_c;
    /// Correction terms for the indication bit vector in Equation (9).
    std::vector<ECPoint> c_p;
    /// Blinding response for P.
    ZnElement z_p;
    nizk::logarithmic_binary_vector::Proof logarithmic_binary;

    bool operator==(const SelectionProof& other) const = default;
};

/** @brief Homogeneous k-out-of-n proof with the opening of the aggregate commitment. */
struct Proof : SelectionProof {
    /// Responses for the bases g and h in Equation (8).
    ZnElement z_g;
    ZnElement z_h;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Use initialize_proof() before reading. 
     * Each list of correction terms has m entries, the linear proof has k*m bit responses, 
     * and the inner-product argument has m folding rounds.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Create deterministic generators for the homogeneous k-out-of-n proof.
 * @param curve_id OpenSSL curve identifier.
 * @param statement_count Number n = 2^m of commitments, with m >= 1.
 * @param threshold Number k of distinct openings, with 1 <= k <= n.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold);

/**
 * @brief Set up the proof with the commitment bases and arithmetic contexts of a parent protocol.
 */
PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count,
                       std::size_t threshold);

/** @brief Initialize the correction terms and both bit proofs for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of openings of k distinct commitments in @p statement.
 * @param context Optional associated data that must also be supplied to verify().
 * @note The caller must provide compatible parameter, statement, and witness contexts.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify both bit proofs and the two commitment equations of Figure 4.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Commitment and response rounds shared by Figures 4 and 5.
namespace detail {

using ScalarVector = std::vector<ZnElement>;

/** @brief Private openings and random masks for one execution of the protocol. */
struct ProverState {
    nizk::linear_binary_vector::Witness indices;
    nizk::linear_binary_vector::detail::ProverState linear;
    nizk::logarithmic_binary_vector::Witness incidence;
    ScalarVector rho;   ///< Blinding factors alpha_d of C_c in Figure 4.
    ScalarVector alpha; ///< Blinding factors rho_d of C_p in Figure 4.
    ScalarVector beta;  ///< Coefficients beta_d of h in C_c, used only in Figure 4.
};

/** @brief Points and scalars of the MSM for the aggregate commitment. */
struct Aggregate {
    std::vector<const ECPoint*> points;
    ScalarVector scalars;
};

SelectionProof initialize(const PublicParameters& pp);
bool valid(const PublicParameters& pp,
           const Statement& statement,
           const SelectionProof& proof);
/** @brief Commit to the binary representations of the indices and to s. */
ProverState commit(const PublicParameters& pp,
                   const Statement& statement,
                   const Witness& witness,
                   SelectionProof& proof);
void append_first(std::ostream& out,
                  const PublicParameters& pp,
                  const Statement& statement,
                  const SelectionProof& proof,
                  std::string_view context);
/**
 * @brief Compute the two lists of correction terms.
 *
 * Figure 4 uses fresh coefficients of both g and h in C_c. 
 * Figure 5 omits the coefficient of h so the range proof can use the committed values.
 */
void correct(const PublicParameters& pp,
             const Statement& statement,
             const ScalarVector& weights,
             ProverState& state,
             SelectionProof& proof,
             bool mask_values);
void append_corrections(std::ostream& out, const SelectionProof& proof);
/** @brief Return the blinding response z_g. The proof in Figure 4 also requires z_h. */
ZnElement respond(const PublicParameters& pp,
                  const Witness& witness,
                  ProverState&& state,
                  const ScalarVector& weights,
                  const ZnElement& x,
                  SelectionProof& proof,
                  std::string_view context,
                  ZnElement* z_h = nullptr);
/**
 * @brief Verify the bit proofs and Equation (9) and reconstruct the left side of Equation (8).
 *
 * The caller checks the opening or incorporates the resulting MSM into a range proof. 
 * The points refer to the supplied parameters, statement, and proof.
 */
bool verify_and_aggregate(const PublicParameters& pp,
                          const Statement& statement,
                          const SelectionProof& proof,
                          const ScalarVector& weights,
                          const ZnElement& x,
                          Aggregate& aggregate,
                          std::string_view context);

std::ostream& write_commitments(std::ostream& os, const SelectionProof& proof);
std::istream& read_commitments(std::istream& is, SelectionProof& proof);

} // namespace detail

} // namespace taihang::zkp::koon::homogeneous

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_PROOF_HPP
