/****************************************************************************
 * @file      twisted_elgamal_batch_well_formedness_proof.hpp
 * @brief     NIZK proof of well-formedness for twisted-ElGamal ciphertexts.
 *
 * For each public key pk_j and ciphertext (C1_j, C2_j), 
 * the prover demonstrates knowledge of a plaintext v_j and randomness r_j satisfying
 *
 *   C1_j = pk_j * r_j,
 *   C2_j = g * r_j + h * v_j.
 *
 * This is the heterogeneous n-out-of-n statement 
 * for L_well-formed in Section 6.2. 
 * Conservation of value is proved separately.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_SIGMA_TWISTED_ELGAMAL_BATCH_WELL_FORMEDNESS_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_SIGMA_TWISTED_ELGAMAL_BATCH_WELL_FORMEDNESS_PROOF_HPP

#include <cstddef>
#include <iosfwd>
#include <string_view>
#include <vector>

#include <taihang/pke/twisted_elgamal.hpp>
#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_noon_proof.hpp>

namespace taihang::zkp::nizk::twisted_elgamal_batch_well_formedness {

/** @brief Public parameters shared by twisted ElGamal and the n-out-of-n proof. */
struct PublicParameters {
    pke::twisted_elgamal::PublicParameters encryption;
    koon::heterogeneous_noon::PublicParameters batch;
};

/** @brief Public keys and their corresponding ciphertexts. */
struct Statement {
    /// Public key pk_j for each ciphertext.
    std::vector<ECPoint> public_keys;

    /// Ciphertext (C1_j, C2_j) under pk_j.
    std::vector<pke::twisted_elgamal::Ciphertext> transfers;
};

/** @brief Plaintexts and encryption randomness for all n ciphertexts. */
struct Witness {
    /// Plaintexts v_1, ..., v_n.
    std::vector<ZnElement> values;

    /// Randomizers r_1, ..., r_n in the same order.
    std::vector<ZnElement> randomness;
};

using Proof = koon::heterogeneous_noon::Proof;

/**
 * @brief Set up the proof from an existing twisted-ElGamal setup.
 * @throws std::invalid_argument If the batch is empty or the encryption bases are invalid.
 */
PublicParameters setup(const pke::twisted_elgamal::PublicParameters& encryption,
                       std::size_t count);

/**
 * @brief Prove knowledge of the plaintext and randomness of each ciphertext.
 *
 * The j-th witness satisfies both ciphertext equations under the j-th public key. 
 * The plaintexts are elements of the scalar field.
 *
 * @param context Optional associated data that must also be supplied to verify().
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/**
 * @brief Verify the proof of well-formedness of the n ciphertexts.
 * @param context Associated data used by the prover.
 */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

/** @brief Initialize the embedded n-out-of-n proof for deserialization. */
Proof initialize_proof(const PublicParameters& pp);

} // namespace taihang::zkp::nizk::twisted_elgamal_batch_well_formedness

#endif // TAIHANG_PROTOCOLS_ZKP_SIGMA_TWISTED_ELGAMAL_BATCH_WELL_FORMEDNESS_PROOF_HPP
