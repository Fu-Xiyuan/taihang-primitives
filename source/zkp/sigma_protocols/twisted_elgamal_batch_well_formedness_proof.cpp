/****************************************************************************
 * @file      twisted_elgamal_batch_well_formedness_proof.cpp
 * @brief     Proof of well-formedness for twisted-ElGamal ciphertexts.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/twisted_elgamal_batch_well_formedness_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::twisted_elgamal_batch_well_formedness {
namespace {

using multi_exponentiation::detail::require;

namespace noon = koon::heterogeneous_noon;

bool relation(const PublicParameters& pp,
              const Statement& statement,
              noon::Statement& result) {
    const std::size_t n = pp.batch.statement_count;
    if (statement.public_keys.size() != n || statement.transfers.size() != n) {
        return false;
    }
    const auto& enc = pp.encryption;
    const auto zero = enc.group_ctx->get_infinity();
    result.bases.reserve(n);
    result.outputs.reserve(n);

    // In additive notation the homomorphism F_j of Section 6.2 is
    //
    //   [ pk_j   0 ] [ r_j ]   [ C1_j ]
    //   [ g      h ] [ v_j ] = [ C2_j ].
    //
    // The second row is common to all public keys.
    for (std::size_t j = 0; j < n; ++j) {
        const auto& key = statement.public_keys[j];
        const auto& ct = statement.transfers[j];
        if (key.group_ctx != enc.group_ctx.get() || key.is_at_infinity() ||
            ct.c1.group_ctx != enc.group_ctx.get() || ct.c2.group_ctx != enc.group_ctx.get()) {
            return false;
        }
        result.bases.push_back({key, zero, enc.g, enc.h});
        result.outputs.push_back({ct.c1, ct.c2});
    }
    return true;
}

} // namespace

PublicParameters setup(const pke::twisted_elgamal::PublicParameters& encryption,
                       std::size_t count) {
    // Check the common bases g and h in the encryption group.
    const auto& group = encryption.group_ctx;
    require(group && encryption.curve_id == group->curve_id &&
            encryption.g.group_ctx == group.get() && encryption.h.group_ctx == group.get() &&
            encryption.g.pt_ptr && encryption.h.pt_ptr &&
            !encryption.g.is_at_infinity() && !encryption.h.is_at_infinity() &&
            encryption.g != encryption.h,
            "invalid Twisted ElGamal batch bases");
    return {encryption, noon::setup(group, encryption.ring_ctx, count, 2, 2)};
}

Proof initialize_proof(const PublicParameters& pp) {
    return noon::initialize_proof(pp.batch);
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    const std::size_t n = pp.batch.statement_count;
    noon::Statement maps;
    require(relation(pp, statement, maps) && witness.values.size() == n &&
                witness.randomness.size() == n,
            "invalid Twisted ElGamal batch");

    // The columns of F_j correspond to r_j and v_j, in that order.
    noon::Witness openings;
    openings.openings.reserve(n);
    for (std::size_t j = 0; j < n; ++j) {
        openings.openings.push_back({witness.randomness[j], witness.values[j]});
    }
    return noon::prove(pp.batch, maps, openings, context);
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    // Reconstruct F_j from the public key and the encryption parameters.
    noon::Statement maps;
    return relation(pp, statement, maps) && noon::verify(pp.batch, maps, proof, context);
}

} // namespace taihang::zkp::nizk::twisted_elgamal_batch_well_formedness
