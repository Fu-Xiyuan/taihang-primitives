/****************************************************************************
 * @file      heterogeneous_koon_proof.hpp
 * @brief     Heterogeneous k-out-of-n proof.
 *
 * Given n group homomorphisms F_j and public images Y_j, 
 * the prover demonstrates knowledge of preimages at k distinct indices. 
 * Let s be the indication bit vector of this subset. 
 * In Figure 6 the prover commits to
 *
 *   y = (s, s_1*x_1, ..., s_n*x_n)
 *
 * in P and to (s, s - 1^n) in S. 
 * The bit proof establishes that s contains exactly k ones. 
 * The proof of representation of P-S identifies the first n coordinates of y with s. 
 * The remaining proof checks F_j(y_j) = s_j*Y_j for all j, where y_j = s_j*x_j.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <string>
#include <string_view>
#include <vector>

#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>
#include <taihang/zkp/sigma_protocols/homomorphism_evaluation_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::heterogeneous {

/** @brief Public parameters for the heterogeneous k-out-of-n proof. */
struct PublicParameters {
    std::size_t statement_count;
    std::size_t threshold;
    /// Number of inputs and outputs of each homomorphism.
    std::size_t opening_length;
    std::size_t output_length;
    nizk::fixed_weight_binary_vector::PublicParameters selection;
    nizk::homomorphism_evaluation::PublicParameters commitment;
};

/**
 * @brief Public homomorphisms and their images.
 *
 * For input dimension d, `bases[j][q*d+i]` is the coefficient of input i in output q of F_j. 
 * The corresponding public image is `outputs[j][q]`.
 */
struct Statement {
    std::vector<std::vector<ECPoint>> bases;
    std::vector<std::vector<ECPoint>> outputs;
};

/**
 * @brief Indices and preimages of the k selected statements.
 *
 * The i-th preimage belongs to the homomorphism with zero-based index `indices[i]`.
 */
struct Witness {
    std::vector<std::size_t> indices;
    std::vector<std::vector<ZnElement>> openings;
};

/** @brief Commitments P and S and the three arguments of Figure 6. */
struct Proof {
    /// Commitment to the indication bit vector and the n preimage vectors.
    ECPoint p;
    /// Commitment to s and s - 1^n under the bit proof generators.
    ECPoint s;
    nizk::fixed_weight_binary_vector::Proof selection;
    /// First-round commitment and blinding response for the proof on P - S.
    ECPoint a_x;
    ZnElement f;
    nizk::multi_exponentiation::Proof consistency;
    /// One proof per output coordinate, followed by the range proof's additional homomorphism when present.
    std::vector<nizk::homomorphism_evaluation::Proof> evaluations;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /**
     * @note Initialize the point and scalar contexts and the proofs for all output coordinates before deserialization.
     */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Initialize the commitments and embedded proofs for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Set up the heterogeneous k-out-of-n proof.
 * @param statement_count Number n of homomorphisms, a power of two.
 * @param threshold Number k of known preimages, with 1 <= k <= n.
 * @param opening_length Number of input coordinates of each homomorphism.
 * @param output_length Number of output coordinates of each homomorphism.
 * @note Both dimensions must be positive.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t opening_length = 1,
                       std::size_t output_length = 1);

/**
 * @brief Prove knowledge of preimages at k distinct indices.
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the bit proof, the representation of P - S, and the homomorphism equations.
 * @note The caller must provide compatible parameter, statement, and proof contexts.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

// Rounds common to the heterogeneous k-out-of-n proof and its range proof.
namespace detail {

/**
 * @brief Opening of P and S and the corresponding prover randomness.
 *
 * The state contains the secret indices and preimages and must remain private.
 */
struct ProverState {
    std::vector<ZnElement> y;
    std::vector<ZnElement> selection;
    std::vector<ZnElement> complement;
    ZnElement r_p;
    ZnElement r_s;
    ECPoint p;
    ECPoint s;
};

bool valid_parameters(const PublicParameters& pp);
bool valid_statement(const PublicParameters& pp, const Statement& statement);
/** @brief Construct y and commit to y and s with independent blinding factors. */
ProverState prepare(const PublicParameters& pp, const Witness& witness);
/** @brief Bind the ordered homomorphisms, public images, P, and S to the transcript. */
std::string binding_context(const PublicParameters& pp,
                            const Statement& statement,
                            const ECPoint& p,
                            const ECPoint& s,
                            std::string_view context);
/**
 * @brief Prove the relations in Figure 6 with an optional additional
 * homomorphism.
 *
 * The range proof supplies the bases and image for the aggregate commitment.
 * Its transcript must bind both to the preceding range proof.
 */
Proof prove_prepared(const PublicParameters& pp,
                     const Statement& statement,
                     const ProverState& state,
                     std::string_view context,
                     const std::vector<ECPoint>* bridge_bases = nullptr,
                     const ECPoint* bridge_target = nullptr);

/** @brief Verify the relations in Figure 6 and the additional homomorphism when present. */
bool verify_extended(const PublicParameters& pp,
                     const Statement& statement,
                     const Proof& proof,
                     std::string_view context,
                     const std::vector<ECPoint>* bridge_bases = nullptr,
                     const ECPoint* bridge_target = nullptr);

} // namespace detail

} // namespace taihang::zkp::koon::heterogeneous
#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_PROOF_HPP
