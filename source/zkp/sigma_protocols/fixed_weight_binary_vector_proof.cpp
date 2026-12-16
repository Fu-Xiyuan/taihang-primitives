/****************************************************************************
 * @file      fixed_weight_binary_vector_proof.cpp
 * @brief     Proof for vector commitments to bits with k ones.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>

#include <algorithm>
#include <bit>
#include <limits>
#include <string>
#include <utility>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::fixed_weight_binary_vector {

PublicParameters setup(int curve_id, std::size_t vector_length) {
    return logarithmic_binary_vector::detail::setup(
        curve_id, vector_length, "taihang/fixed-weight-binary-vector");
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       const ECPoint& u,
                       const ECPoint& inner_product_u,
                       const std::vector<ECPoint>& vector_g,
                       const std::vector<ECPoint>& vector_h) {
    return logarithmic_binary_vector::setup(group_ctx, ring_ctx, g, h, u, inner_product_u,
                                             vector_g, vector_h);
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    // A prescribed weight adds the z^2 term to the right vector in Equation (4). 
    // For k = 0 the weight constraint still applies.
    return logarithmic_binary_vector::detail::prove(
        pp, {statement.p, statement.weight}, witness, context);
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    return logarithmic_binary_vector::detail::verify(
        pp, {statement.p, statement.weight}, proof, context);
}

namespace {

using multi_exponentiation::detail::derive_generator;
using multi_exponentiation::detail::folding_rounds;
using multi_exponentiation::detail::require;

bool valid_selector_length(std::size_t n) {
    return n >= 2 && std::has_single_bit(n) &&
           n <= std::numeric_limits<std::size_t>::max() / 8;
}

} // namespace

bool detail::valid_selector(const PublicParameters& pp) {
    const auto n = pp.vector_length;
    if (!valid_selector_length(n) || pp.rounds != folding_rounds(n) ||
        pp.vector_g.size() != n || pp.vector_h.size() != n || !pp.group_ctx || !pp.ring_ctx ||
        pp.curve_id != pp.group_ctx->curve_id || pp.group_ctx->order != pp.ring_ctx->modulus) {
        return false;
    }

    // For index i, S contains only G_i and the H_j with j different from i.
    // Validate all generators so the result is independent of the secret index.
    const auto valid_base = [&](const ECPoint& base) {
        return base.group_ctx == pp.group_ctx.get() && base.pt_ptr && !base.is_at_infinity();
    };
    return valid_base(pp.g) && valid_base(pp.h) && pp.g != pp.h &&
           valid_base(pp.u) && valid_base(pp.inner_product_u) &&
           std::all_of(pp.vector_g.begin(), pp.vector_g.end(), valid_base) &&
           std::all_of(pp.vector_h.begin(), pp.vector_h.end(), valid_base);
}

PublicParameters setup_selector(const std::shared_ptr<ECGroup>& group_ctx,
                                const std::shared_ptr<Zn>& ring_ctx,
                                const ECPoint& g,
                                const ECPoint& h,
                                std::size_t statement_count) {
    require(group_ctx && ring_ctx && group_ctx->order == ring_ctx->modulus &&
                g.group_ctx == group_ctx.get() && h.group_ctx == group_ctx.get() &&
                !g.is_at_infinity() && !h.is_at_infinity() && g != h &&
                valid_selector_length(statement_count),
            "invalid one-hot selector parameters");

    // Both 1-out-of-n proofs use the same ordered generator vectors G and H and blinding base u.
    std::vector<ECPoint> vector_g;
    std::vector<ECPoint> vector_h;
    vector_g.reserve(statement_count);
    vector_h.reserve(statement_count);
    for (std::size_t i = 0; i < statement_count; ++i) {
        vector_g.push_back(derive_generator(
            "taihang/one-hot/vector-g/" + std::to_string(i), *group_ctx));
        vector_h.push_back(derive_generator(
            "taihang/one-hot/vector-h/" + std::to_string(i), *group_ctx));
    }
    return fixed_weight_binary_vector::setup(
        group_ctx, ring_ctx, g, h, derive_generator("taihang/one-hot/u", *group_ctx),
        derive_generator("taihang/one-hot/ip-u", *group_ctx), vector_g, vector_h);
}

std::pair<Selector, SelectorOpening> commit_selector(const PublicParameters& pp,
                                                     std::size_t index) {
    require(detail::valid_selector(pp), "invalid one-hot selector parameters");
    require(index < pp.vector_length, "one-hot selector index out of range");

    // For s = e_i the coefficient of H_i is zero and all other H coefficients are -1. 
    // Hence S = G_i - sum_{j != i} H_j + u*r.
    const auto r = pp.ring_ctx->gen_random();
    ECPoint s = pp.vector_g[index] + pp.u * r;
    for (std::size_t j = 0; j < pp.vector_length; ++j) {
        if (j != index) {
            s = s - pp.vector_h[j];
        }
    }
    return {{std::move(s)}, {index, r}};
}

} // namespace taihang::zkp::nizk::fixed_weight_binary_vector
