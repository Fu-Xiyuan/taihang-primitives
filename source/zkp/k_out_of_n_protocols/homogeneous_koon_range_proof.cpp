/****************************************************************************
 * @file      homogeneous_koon_range_proof.cpp
 * @brief     Homogeneous Koon range proof implementation using a hidden aggregate.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_range_proof.hpp>

#include <cstdint>
#include <istream>
#include <ostream>
#include <sstream>
#include <utility>

#include <taihang/common/check.hpp>

namespace taihang::zkp::koon::homogeneous_range {
namespace {
namespace subset = taihang::zkp::nizk::subset_aggregation;
namespace range = taihang::zkp::nizk::aggregate_range;

bool compatible_parameters(const PublicParameters& pp) {
    return pp.range.vector_g.size() == pp.range.vector_length &&
           pp.range.vector_h.size() == pp.range.vector_length &&
           pp.range.value_count == pp.subset.threshold &&
           pp.range.group_ctx == pp.subset.group_ctx &&
           pp.range.ring_ctx == pp.subset.ring_ctx &&
           pp.range.g == pp.subset.g && pp.range.h == pp.subset.h &&
           pp.range.u == pp.subset.u;
}

/** Bind the public bridge and selector proof before the embedded range proof.
 * z_g is prover-only legacy metadata and is deliberately not transcript input.
 */
std::string range_context(const PublicParameters& pp,
                          const Statement& statement,
                          const subset::Proof& proof,
                          std::string_view context) {
    std::ostringstream transcript;
    transcript << "taihang/gk-range/embedded/v1";
    const std::uint64_t dimensions[] = {
        context.size(),
        pp.subset.statement_count,
        pp.subset.threshold,
        pp.range.range_bits
    };
    transcript.write(reinterpret_cast<const char*>(dimensions),
                     sizeof(dimensions));
    transcript.write(context.data(),
                     static_cast<std::streamsize>(context.size()));
    for (const ECPoint& point : statement.commitments) {
        transcript << point;
    }
    transcript << proof.b << proof.p << proof.linear_binary;
    for (const ECPoint& point : proof.c_c) {
        transcript << point;
    }
    for (const ECPoint& point : proof.c_p) {
        transcript << point;
    }
    transcript << proof.z_p << proof.logarithmic_binary;
    return transcript.str();
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits) {
    PublicParameters pp;
    pp.subset = subset::setup(curve_id, statement_count, threshold);
    pp.range = range::setup(pp.subset.group_ctx,
                            pp.subset.ring_ctx,
                            range_bits,
                            threshold,
                            pp.subset.g,
                            pp.subset.h,
                            pp.subset.u);
    return pp;
}

bool Proof::operator==(const Proof& other) const {
    return subset == other.subset && range == other.range;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.subset << proof.range;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.subset;
    if (is) {
        is >> proof.range;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    TAIHANG_ASSERT(compatible_parameters(pp),
                   "Homogeneous Koon range incompatible parameters");
    TAIHANG_ASSERT(witness.values.size() == pp.subset.threshold,
                   "Homogeneous Koon range witness length mismatch");
    Proof proof;
    proof.subset = subset::prove(pp.subset,
                                 {statement.commitments},
                                 {witness.indices, witness.randomness},
                                 context);
    const subset::detail::ProverAggregate aggregate =
        subset::detail::prover_aggregate(pp.subset, proof.subset, context);
    proof.range = range::detail::prove_embedded(
        pp.range,
        aggregate.weights,
        {witness.values, proof.subset.z_g * aggregate.normalization},
        range_context(pp, statement, proof.subset, context));
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!compatible_parameters(pp)) {
        return false;
    }
    const subset::Statement subset_statement{statement.commitments};
    subset::detail::LinearAggregate aggregate;
    if (!subset::detail::verify_and_aggregate(
            pp.subset, subset_statement, proof.subset, aggregate, context)) {
        return false;
    }
    return range::detail::verify_embedded(
        pp.range,
        aggregate.points,
        aggregate.scalars,
        aggregate.weights,
        proof.range,
        range_context(pp, statement, proof.subset, context));
}
} // namespace taihang::zkp::koon::homogeneous_range
