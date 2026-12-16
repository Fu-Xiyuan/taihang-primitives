/****************************************************************************
 * @file      heterogeneous_koon_range_proof.cpp
 * @brief     Heterogeneous k-out-of-n range proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_range_proof.hpp>

#include <cstdint>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_range {
namespace {

using nizk::multi_exponentiation::detail::require;

namespace range = taihang::zkp::range_proofs::aggregate_range;

bool compatible_parameters(const PublicParameters& pp) {
    return heterogeneous::detail::valid_parameters(pp.core) &&
        pp.core.opening_length >= 2 && pp.core.output_length > 0 &&
        pp.range_coordinate < pp.core.opening_length - 1 &&
        pp.core.opening_length <= std::numeric_limits<std::size_t>::max() / pp.core.output_length &&
        pp.range.vector_g.size() == pp.range.vector_length &&
        pp.range.vector_h.size() == pp.range.vector_length &&
        pp.range.value_count == pp.core.statement_count &&
        pp.range.group_ctx == pp.core.selection.group_ctx &&
        pp.range.ring_ctx == pp.core.selection.ring_ctx &&
        pp.range.g == pp.core.selection.g && pp.range.h == pp.core.selection.h &&
        pp.range.u == pp.core.selection.u;
}

/**
 * Append an identity point to each row of F_j. 
 * The additional input r_j then leaves F_j(x_j) unchanged.
 */
bool extend_statement(const PublicParameters& pp,
                      const Statement& statement,
                      Statement& result) {
    if (!compatible_parameters(pp) || statement.bases.size() != pp.core.statement_count ||
        statement.outputs.size() != pp.core.statement_count) {
        return false;
    }
    result.outputs = statement.outputs;
    result.bases.assign(pp.core.statement_count,
        std::vector<ECPoint>(pp.core.opening_length * pp.core.output_length,
                             pp.core.selection.group_ctx->get_infinity()));
    for (std::size_t j = 0; j < pp.core.statement_count; ++j) {
        if (statement.bases[j].size() != (pp.core.opening_length - 1) * pp.core.output_length ||
            statement.outputs[j].size() != pp.core.output_length) {
            return false;
        }
        for (std::size_t q = 0; q < pp.core.output_length; ++q) {
            for (std::size_t a = 0; a + 1 < pp.core.opening_length; ++a) {
                result.bases[j][q * pp.core.opening_length + a] =
                    statement.bases[j][q * (pp.core.opening_length - 1) + a];
            }
        }
    }
    return heterogeneous::detail::valid_statement(pp.core, result);
}

std::string range_context(const PublicParameters& pp,
                          const Statement& statement,
                          const ECPoint& p,
                          const ECPoint& s,
                          std::string_view context) {
    // The range transcript includes the bounded coordinate, the ordered statement, 
    // and the commitments P and S.
    const auto binding = heterogeneous::detail::binding_context(pp.core, statement, p, s, context);
    return binding + "/range/" + std::to_string(pp.range_coordinate);
}

// Bind the aggregate commitment and the powers of z from the range proof to the homomorphism proof.
std::string evaluation_context(const range::DelayedProof& proof, std::string_view context) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << context << "/bridge/" << proof;
    return out.str();
}

std::vector<ECPoint> bridge_bases(const PublicParameters& pp,
                                  const std::vector<ZnElement>& weights) {
    // Only the columns for v_j and r_j contribute to the additional equation
    //
    //   <bases, y> = sum_j w_j * (h*v_j + g*r_j).
    //
    // The first n columns correspond to s and therefore have identity bases.
    std::vector<ECPoint> bases(pp.core.commitment.vector_length,
        pp.range.group_ctx->get_infinity());
    for (std::size_t j = 0; j < pp.core.statement_count; ++j) {
        const std::size_t index = pp.core.statement_count + j * pp.core.opening_length;
        bases[index + pp.range_coordinate] = pp.range.h * weights[j];
        bases[index + pp.core.opening_length - 1] = pp.range.g * weights[j];
    }
    return bases;
}
} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t opening_length,
                       std::size_t output_length,
                       std::size_t range_bits,
                       std::size_t range_coordinate) {
    require(opening_length > 0 && opening_length + 1 > opening_length,
            "heterogeneous range invalid opening length");
    if (range_coordinate >= opening_length) {
        throw std::invalid_argument("heterogeneous range coordinate out of bounds");
    }
    PublicParameters pp;
    pp.range_coordinate = range_coordinate;
    pp.core = heterogeneous::setup(curve_id, statement_count, threshold, opening_length + 1,
        output_length);
    const nizk::fixed_weight_binary_vector::PublicParameters& bp = pp.core.selection;
    pp.range = range::setup(bp.group_ctx, bp.ring_ctx, range_bits, statement_count, bp.g, bp.h,
        bp.u);
    return pp;
}

std::vector<ZnElement> aggregate_weights(const PublicParameters& pp,
                                         const Statement& statement,
                                         const Proof& proof,
                                         std::string_view context) {
    Statement extended;
    if (!extend_statement(pp, statement, extended)) {
        throw std::invalid_argument("heterogeneous range statement dimensions mismatch");
    }
    const auto binding = range_context(pp, extended, proof.core.p, proof.core.s, context);
    return range::delayed_weights(pp.range, proof.range, binding);
}

Proof initialize_proof(const PublicParameters& pp) {
    auto core = heterogeneous::initialize_proof(pp.core);
    core.evaluations.push_back(nizk::homomorphism_evaluation::initialize_proof(pp.core.commitment));
    return {std::move(core), range::initialize_delayed_proof(pp.range)};
}

bool Proof::operator==(const Proof& other) const {
    return core == other.core && range == other.range;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.core << proof.range;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.core;
    if (is) {
        is >> proof.range;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    Statement extended;
    if (!extend_statement(pp, statement, extended)) {
        throw std::invalid_argument("heterogeneous range statement dimensions mismatch");
    }
    require(witness.indices.size() == pp.core.threshold &&
            witness.openings.size() == pp.core.threshold,
            "heterogeneous range witness length mismatch");
    require(witness.randomness.size() == pp.core.threshold,
            "heterogeneous range randomness length mismatch");

    // Append r_j to the selected preimage x_j. This coordinate contributes only to the bridge commitment.
    heterogeneous::Witness augmented{witness.indices, witness.openings};
    for (std::size_t i = 0; i < augmented.openings.size(); ++i) {
        require(augmented.openings[i].size() + 1 == pp.core.opening_length,
                "heterogeneous range opening length mismatch");
        augmented.openings[i].push_back(witness.randomness[i]);
    }
    const heterogeneous::detail::ProverState state = heterogeneous::detail::prepare(pp.core,
        augmented);

    // Use the coordinates of y committed in P. 
    // The exponent j+2 of z depends on the index of F_j in the statement, 
    // independently of the order in which the witness supplies the preimages.
    std::vector<ZnElement> values(pp.core.statement_count, pp.range.ring_ctx->get_zero());
    std::vector<ZnElement> randomness(pp.core.statement_count, pp.range.ring_ctx->get_zero());
    for (std::size_t j = 0; j < pp.core.statement_count; ++j) {
        const std::size_t offset = pp.core.statement_count + j * pp.core.opening_length;
        values[j] = state.y[offset + pp.range_coordinate];
        randomness[j] = state.y[offset + pp.core.opening_length - 1];
    }
    Proof proof;

    // The verifier in Figure 7 receives the individual bridge commitments V_j.
    // Here the two bit commitments determine z, 
    // and the prover computes V = sum_j z^(j+2)*V_j directly from the openings.
    const auto binding = range_context(pp, extended, state.p, state.s, context);
    proof.range = range::prove_delayed(pp.range, values, randomness, binding);
    const auto weights = range::delayed_weights(pp.range, proof.range, binding);
    const auto bases = bridge_bases(pp, weights);

    // An additional homomorphism evaluation on P binds the aggregate commitment V to the same preimages.
    proof.core = heterogeneous::detail::prove_prepared(
        pp.core, extended, state, evaluation_context(proof.range, binding),
        &bases, &proof.range.aggregate);
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    Statement extended;
    if (!extend_statement(pp, statement, extended)) {
        return false;
    }
    const auto binding = range_context(pp, extended, proof.core.p, proof.core.s, context);
    if (!range::verify_delayed(pp.range, proof.range, binding)) {
        return false;
    }

    // Recover the powers of z from the range transcript before checking the additional equation on P. 
    // The range equation alone does not establish this correspondence.
    const auto weights = range::delayed_weights(pp.range, proof.range, binding);
    const auto bases = bridge_bases(pp, weights);
    return heterogeneous::detail::verify_extended(
        pp.core, extended, proof.core, evaluation_context(proof.range, binding),
        &bases, &proof.range.aggregate);
}

} // namespace taihang::zkp::koon::heterogeneous_range
