/****************************************************************************
 * @file      groth_kohlweiss_proof.hpp
 * @brief     Standard GK one-out-of-many proof for commitment openings.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP

#include <cstddef>
#include <string_view>

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_proof.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {

struct PublicParameters {
    homogeneous::PublicParameters homogeneous_koon;
};

using Statement = homogeneous::Statement;
using Proof = homogeneous::Proof;

/** @brief Opening of one zero-based commitment in the public list. */
struct Witness {
    std::size_t index;
    ZnElement value;
    ZnElement randomness;
};

/** @brief Set up the standard one-out-of-many GK proof for power-of-two n >= 2. */
PublicParameters setup(int curve_id, std::size_t statement_count);

/** @brief Prove knowledge of the opening of one commitment in the list. */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the one-out-of-many proof. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::groth_kohlweiss

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
