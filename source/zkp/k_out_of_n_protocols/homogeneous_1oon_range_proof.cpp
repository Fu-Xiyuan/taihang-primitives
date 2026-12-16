/****************************************************************************
 * @file      homogeneous_1oon_range_proof.cpp
 * @brief     Homogeneous 1-out-of-n range proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_1oon_range_proof.hpp>

#include <locale>
#include <sstream>
#include <utility>

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::homogeneous_1oon_range {
namespace {

using nizk::multi_exponentiation::detail::commit_vector;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

namespace selector = groth_kohlweiss::detail;
namespace binary = nizk::fixed_weight_binary_vector;
namespace linear = nizk::linear_binary_vector;
namespace selected_range = homogeneous_range::detail;
namespace range = range_proofs::aggregate_range;
using ScalarVector = std::vector<ZnElement>;

bool valid_statement(const PublicParameters& pp, const Statement& statement) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;
    return binary::detail::valid_selector(sp) && statement.commitments.size() == n &&
           pp.index.vector_length == sp.rounds &&
           pp.index.vector_g.size() == sp.rounds && pp.range.value_count == 1 &&
           pp.range.g == sp.g && pp.range.h == sp.h &&
           statement.selector.s.group_ctx == sp.group_ctx.get();
}

selected_range::Rounds challenges(const PublicParameters& pp,
                                   const Statement& statement,
                                   const Proof& proof,
                                   std::string_view context,
                                   std::ostringstream& transcript) {
    const auto& sp = pp.selector;
    transcript << "taihang/homogeneous-1oon-range/v1/" << sp.curve_id << '/'
               << sp.vector_length << '/' << context.size() << '/' << context
               << sp.g << sp.h << sp.u << statement.selector.s;
    for (const auto& commitment : statement.commitments) {
        transcript << commitment;
    }
    transcript << proof.linear_binary.a << proof.b
               << proof.linear_binary.c << proof.linear_binary.d;

    // For k = 1 the only weight is one. 
    // Figure 8 therefore allows the prover to compute both lists of correction terms 
    // before deriving the range challenges.
    for (const auto& point : proof.c_c) {
        transcript << point;
    }
    for (const auto& point : proof.c_s) {
        transcript << point;
    }
    return selected_range::first_round(pp.range, proof.range, proof.shifted, transcript);
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t range_bits,
                       Interval interval) {
    auto group = std::make_shared<ECGroup>(curve_id);
    auto ring = std::make_shared<Zn>(group->order);
    const auto h = derive_generator("taihang/one-hot/base-h", *group);
    auto selector = binary::setup_selector(
        group, ring, group->get_generator(), h, statement_count);
    return setup(selector, range_bits, interval);
}

PublicParameters setup(const SelectorParameters& selector,
                       std::size_t range_bits,
                       Interval interval) {
    require(binary::detail::valid_selector(selector), "invalid one-hot selector parameters");
    const auto& sp = selector;
    std::vector<ECPoint> bases;
    for (std::size_t i = 0; i < sp.rounds; ++i) {
        bases.push_back(derive_generator(
            "taihang/homogeneous-1oon/index/" + std::to_string(i), *sp.group_ctx));
    }
    return {sp, linear::setup(sp.group_ctx, sp.ring_ctx, sp.u, bases),
            range::setup(sp.group_ctx, sp.ring_ctx, range_bits, 1, sp.g, sp.h,
                         sp.inner_product_u), interval};
}

Proof initialize_proof(const PublicParameters& pp) {
    const ECPoint point(pp.selector.group_ctx);
    const ZnElement scalar(pp.selector.ring_ctx);
    const std::size_t m = pp.selector.rounds;
    const std::vector<ECPoint> corrections(m, point);
    Proof proof{point, {point, point, point, ScalarVector(m, scalar), scalar, scalar},
                corrections, corrections, scalar, range::initialize_proof(pp.range), std::nullopt};
    if (pp.interval == Interval::Positive) {
        proof.shifted = range::initialize_proof(pp.range);
    }
    return proof;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    os << proof.b << proof.linear_binary;
    for (const auto& point : proof.c_c) {
        os << point;
    }
    for (const auto& point : proof.c_s) {
        os << point;
    }
    os << proof.z_s << proof.range;
    if (proof.shifted) {
        os << *proof.shifted;
    }
    return os;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.b >> proof.linear_binary;
    for (auto& point : proof.c_c) {
        if (!(is >> point)) {
            return is;
        }
    }
    for (auto& point : proof.c_s) {
        if (!(is >> point)) {
            return is;
        }
    }
    is >> proof.z_s >> proof.range;
    if (is && proof.shifted) {
        is >> *proof.shifted;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;
    const std::size_t m = sp.rounds;
    require(valid_statement(pp, statement) && witness.opening.index < n,
            "invalid homogeneous 1oon statement or index");
    const auto zero = sp.ring_ctx->get_zero();
    const auto one = sp.ring_ctx->get_one();

    // Commit to the m bits of the index in little-endian order. 
    // Exactly one public index has this binary representation.
    linear::Witness index{ScalarVector(m, zero), sp.ring_ctx->gen_random()};
    for (std::size_t bit = 0; bit < m; ++bit) {
        index.a[bit] = (witness.opening.index >> bit) & 1U ? one : zero;
    }
    auto state = linear::detail::commit(pp.index, index);
    Proof proof = initialize_proof(pp);
    proof.b = commit_vector(pp.index.vector_g, sp.u, index.a, index.r);
    proof.linear_binary.a = state.a;
    proof.linear_binary.c = state.c;
    proof.linear_binary.d = state.d;

    // The coefficient of X^m in p_j(X) is one at the committed index and zero elsewhere. 
    // The two lists of correction terms use the same lower coefficients.
    const auto coefficients = selector::selector_coefficients(index.a, state.alpha);
    std::vector<ECPoint> bases;
    bases.reserve(n);
    for (std::size_t j = 0; j < n; ++j) {
        bases.push_back(sp.vector_g[j] + sp.vector_h[j]);
    }

    // The two equations use independent blinding factors and the same p_j(X).
    const auto rho = gen_random_znelement_vector(sp.ring_ctx, m);
    const auto beta = gen_random_znelement_vector(sp.ring_ctx, m);
    for (std::size_t d = 0; d < m; ++d) {
        proof.c_c[d] = commit_vector(statement.commitments, sp.g, coefficients[d], rho[d]);
        proof.c_s[d] = commit_vector(bases, sp.u, coefficients[d], beta[d]);
    }
    auto masks = selected_range::prepare(pp.range, {witness.value}, proof.range, proof.shifted);
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    auto rounds = challenges(pp, statement, proof, context, transcript);
    auto poly = selected_range::commit(pp.range, std::move(masks), rounds,
                                       proof.range, proof.shifted);
    selected_range::final_round(pp.range, proof.range, proof.shifted, rounds, transcript);
    const auto x_power = powers(m + 1, rounds.selector_x);
    proof.linear_binary = linear::detail::respond(
        pp.index, index, std::move(state), rounds.selector_x);

    // Subtract the C_c terms from the weighted sum and add the C_s terms to x^m*S. 
    // The prover sends z_s and uses z_g/x^m as the blinding factor in the range proof.
    ZnElement z_g = witness.randomness * x_power.back();
    proof.z_s = witness.opening.randomness * x_power.back();
    for (std::size_t d = 0; d < m; ++d) {
        z_g -= rho[d] * x_power[d];
        proof.z_s += beta[d] * x_power[d];
    }
    transcript << proof.linear_binary << proof.z_s;
    selected_range::respond(pp.range, std::move(poly), rounds, z_g * x_power.back().inv(),
                            proof.range, proof.shifted, transcript.str());
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;
    const std::size_t m = sp.rounds;
    if (!valid_statement(pp, statement) || proof.linear_binary.f.size() != m ||
        proof.c_c.size() != m || proof.c_s.size() != m ||
        proof.shifted.has_value() != (pp.interval == Interval::Positive)) {
        return false;
    }
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    auto rounds = challenges(pp, statement, proof, context, transcript);
    selected_range::final_round(pp.range, proof.range, proof.shifted, rounds, transcript);
    const auto& x = rounds.selector_x;
    if (!linear::detail::verify_with_challenge(pp.index, {proof.b}, proof.linear_binary, x)) {
        return false;
    }

    // The verification equation for S in Figure 8 is
    //
    //   x^m*S - sum_j (G_j*p_j(x) + H_j*(p_j(x) - x^m))
    //         + sum_d C_s[d]*x^d = u*z_s.
    const auto x_power = powers(m + 1, x);
    const auto normalization = x_power.back().inv();
    std::vector<const ECPoint*> link{&statement.selector.s, &sp.u};
    ScalarVector link_scalars{x_power.back(), -proof.z_s};
    std::vector<const ECPoint*> points;
    ScalarVector scalars;

    // The first MSM checks the opening of S. 
    // The second uses the same p_j(x) to recover a commitment to the selected value.
    const auto values = selector::selector_weights(proof.linear_binary.f, x);
    for (std::size_t j = 0; j < n; ++j) {
        const auto& value = values[j];
        link.push_back(&sp.vector_g[j]);
        link.push_back(&sp.vector_h[j]);
        link_scalars.push_back(-value);
        link_scalars.push_back(x_power.back() - value);
        points.push_back(&statement.commitments[j]);
        scalars.push_back(value * normalization);
    }
    for (std::size_t d = 0; d < m; ++d) {
        link.push_back(&proof.c_s[d]);
        link_scalars.push_back(x_power[d]);
        points.push_back(&proof.c_c[d]);
        scalars.push_back(-x_power[d] * normalization);
    }
    if (!ec_point_msm(link, link_scalars).is_at_infinity()) {
        return false;
    }

    // Dividing sum_j p_j(x)*C_j - sum_d x^d*C_c[d] by x^m gives a commitment with blinding factor z_g/x^m.
    transcript << proof.linear_binary << proof.z_s;
    return selected_range::verify(pp.range, rounds, points, scalars, proof.range,
                                  proof.shifted, transcript.str());
}

} // namespace taihang::zkp::koon::homogeneous_1oon_range
