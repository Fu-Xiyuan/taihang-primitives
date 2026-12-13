/****************************************************************************
 * @file      groth_kohlweiss_proof.hpp
 * @brief     Groth-Kohlweiss one-out-of-many proof of an opening to zero.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <string_view>
#include <vector>

#include <taihang/crypto/ec_group.hpp>
#include <taihang/crypto/zn.hpp>
#include <taihang/zkp/sigma_protocols/linear_binary_vector_proof.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {

/** @brief Public parameters for a prime-order curve group. */
struct PublicParameters {
    std::size_t statement_count = 0;
    std::shared_ptr<ECGroup> group_ctx;
    std::shared_ptr<Zn> ring_ctx;
    /// Blinding base for statement commitments and the index-bit commitment.
    ECPoint g;
    /// Independent base for each of the log2(n) index bits.
    std::vector<ECPoint> index_g;
};

/** @brief Ordered public commitment list, with exactly statement_count entries. */
struct Statement {
    std::vector<ECPoint> commitments;
};

/** @brief Secret index and opening satisfying commitments[index] = g * randomness. */
struct Witness {
    std::size_t index;
    ZnElement randomness;
};

/** @brief Hidden index commitment, bit proof, correction commitments and response. */
struct Proof {
    ECPoint index_commitment;
    nizk::linear_binary_vector::Proof linear_binary;
    /// Lower-degree commitments in ascending polynomial degree.
    std::vector<ECPoint> correction_commitments;
    ZnElement z;

    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }

    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Initialize the destination with initialize_proof before reading. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/** @brief Derive bases for a power-of-two list containing at least two commitments. */
PublicParameters setup(int curve_id, std::size_t statement_count);

/** @brief Allocate context-bound fields before deserializing a proof. */
Proof initialize_proof(const PublicParameters& pp);

/**
 * @brief Prove knowledge of an opening to zero for one public commitment.
 * @param context Optional application data included in the challenge.
 * @throws std::invalid_argument If the inputs have incompatible dimensions or
 * contexts, or the witness does not open the selected commitment to zero.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the index bit proof and reconstructed zero-opening equation. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::groth_kohlweiss

#endif // TAIHANG_PROTOCOLS_ZKP_KOON_GROTH_KOHLWEISS_PROOF_HPP
