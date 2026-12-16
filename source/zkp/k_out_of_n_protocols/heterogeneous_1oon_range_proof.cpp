/****************************************************************************
 * @file      heterogeneous_1oon_range_proof.cpp
 * @brief     Heterogeneous 1-out-of-n range proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_1oon_range_proof.hpp>

#include <algorithm>
#include <locale>
#include <sstream>
#include <utility>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_1oon_range {
namespace {

using nizk::multi_exponentiation::detail::commit_vector;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::nonzero_challenge;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

namespace binary = nizk::fixed_weight_binary_vector;
namespace representation = nizk::multi_exponentiation;
namespace evaluation = nizk::homomorphism_evaluation;
namespace range = range_proofs::aggregate_range;
using ScalarVector = std::vector<ZnElement>;

bool valid_statement(const PublicParameters& pp, const Statement& statement) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;
    return binary::detail::valid_selector(sp) && pp.range_coordinate < 2 &&
           statement.bases.size() == n && statement.outputs.size() == n &&
           pp.commitment.vector_length == 4 * n && pp.commitment.vector_g.size() == 4 * n &&
           pp.consistency.g.size() == 4 * n && pp.range.value_count == 1 &&
           pp.range.g == sp.g && pp.range.h == sp.h &&
           statement.selector.s.group_ctx == sp.group_ctx.get();
}

std::string binding_context(const PublicParameters& pp,
                            const Statement& statement,
                            const Proof& proof,
                            std::string_view context) {
    const auto& sp = pp.selector;
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "taihang/heterogeneous-1oon-range/v1/" << sp.curve_id << '/'
        << sp.vector_length << '/' << pp.range.range_bits << '/' << pp.range_coordinate
        << '/' << context.size() << '/' << context << sp.g << sp.h << sp.u
        << statement.selector.s << proof.p << proof.v;
    for (std::size_t j = 0; j < sp.vector_length; ++j) {
        for (const auto& base : statement.bases[j]) {
            out << base;
        }
        out << statement.outputs[j][0] << statement.outputs[j][1];
    }
    return out.str();
}

// For each j the two output equations give F_j(w_j) - s_j*Y_j = 0. 
// The additional equation h*w_j[c] + g*r_j - s_j*V = 0 uses the same V for every j
// because exactly one s_j is one.
evaluation::Statement relation(const PublicParameters& pp,
                               const Statement& statement,
                               const Proof& proof,
                               const std::string& context) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;

    // For zero-based j, weight the two outputs by rho^(3j) and rho^(3j+1) 
    // and the equation for V by rho^(3j+2).
    const auto rho = powers(3 * n, nonzero_challenge(context, *sp.ring_ctx));
    evaluation::Statement result{proof.p, sp.group_ctx->get_infinity(),
                                 std::vector<ECPoint>(4 * n, ECPoint(sp.group_ctx))};
    for (std::size_t j = 0; j < n; ++j) {
        const auto& bases = statement.bases[j];
        const auto& outputs = statement.outputs[j];
        const auto& a = rho[3 * j];
        const auto& b = rho[3 * j + 1];
        const auto& c = rho[3 * j + 2];
        result.bases[j] = ec_point_msm({outputs[0], outputs[1], proof.v}, {-a, -b, -c});
        for (std::size_t coordinate = 0; coordinate < 2; ++coordinate) {
            auto& base = result.bases[n + 2 * j + coordinate];
            base = ec_point_msm(bases[coordinate], a, bases[2 + coordinate], b);
            if (coordinate == pp.range_coordinate) {
                base = base + sp.h * c;
            }
        }
        result.bases[3 * n + j] = sp.g * c;
    }
    return result;
}

representation::Statement consistency_target(const PublicParameters& pp,
                                              const Statement& statement,
                                              const Proof& proof,
                                              const ZnElement& e) {
    const auto& sp = pp.selector;

    // The G coefficients cancel in P - S. 
    // Subtracting u*f removes the blinding factor from A_x + e*(P - S).
    return {ec_point_msm({proof.p, statement.selector.s, proof.a_x, sp.u},
                         {e, -e, sp.ring_ctx->get_one(), -proof.f})};
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t range_bits,
                       std::size_t range_coordinate) {
    auto group = std::make_shared<ECGroup>(curve_id);
    auto ring = std::make_shared<Zn>(group->order);
    const auto h = derive_generator("taihang/one-hot/base-h", *group);
    auto selector = binary::setup_selector(
        group, ring, group->get_generator(), h, statement_count);
    return setup(selector, range_bits, range_coordinate);
}

PublicParameters setup(const SelectorParameters& selector,
                       std::size_t range_bits,
                       std::size_t range_coordinate) {
    require(range_coordinate < 2, "invalid 1oon range coordinate");
    require(binary::detail::valid_selector(selector), "invalid one-hot selector parameters");
    const auto& sp = selector;

    // S uses G for s and H for s - 1^n. 
    // The representation of P - S therefore uses H for the first n coordinates and retains the other 3*n bases of P.
    std::vector<ECPoint> bases = sp.vector_g;
    for (std::size_t i = 0; i < 3 * sp.vector_length; ++i) {
        bases.push_back(derive_generator(
            "taihang/heterogeneous-1oon/opening/" + std::to_string(i), *sp.group_ctx));
    }
    auto commitment = evaluation::setup(sp.group_ctx, sp.ring_ctx, sp.u, bases);
    std::copy(sp.vector_h.begin(), sp.vector_h.end(), bases.begin());
    return {sp, range_coordinate, std::move(commitment),
            representation::setup(sp.group_ctx, sp.ring_ctx, bases),
            range::setup(sp.group_ctx, sp.ring_ctx, range_bits, 1, sp.g, sp.h,
                         sp.inner_product_u)};
}

Proof initialize_proof(const PublicParameters& pp) {
    const auto& sp = pp.selector;
    const ECPoint point(sp.group_ctx);
    const ZnElement scalar(sp.ring_ctx);
    const std::vector<ECPoint> bits(sp.rounds, point);
    const std::vector<ECPoint> rounds(pp.consistency.rounds, point);
    return {point, point, point, scalar,
            {point, point, point, scalar, scalar, scalar, {bits, bits, scalar, scalar}},
            {rounds, rounds, scalar}, evaluation::initialize_proof(pp.commitment),
            range::initialize_proof(pp.range)};
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.p << proof.v << proof.a_x << proof.f << proof.binary
              << proof.representation << proof.homomorphism << proof.range;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    return is >> proof.p >> proof.v >> proof.a_x >> proof.f >> proof.binary
              >> proof.representation >> proof.homomorphism >> proof.range;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    const auto& sp = pp.selector;
    const std::size_t n = sp.vector_length;
    const std::size_t index = witness.opening.index;
    require(valid_statement(pp, statement) && index < n,
            "invalid heterogeneous 1oon statement or index");
    const auto& ring = sp.ring_ctx;
    const auto one = ring->get_one();
    const auto r_p = ring->gen_random();
    const auto r_v = ring->gen_random();
    ScalarVector selection(n, ring->get_zero());
    ScalarVector complement(n, -one);
    selection[index] = one;
    complement[index] = ring->get_zero();

    // In y = (s, w_0, ..., w_{n-1}, r), each w_j contains two scalars. 
    // Only w_l and r_l contain the supplied preimage and the blinding factor of V.
    ScalarVector y(4 * n, ring->get_zero());
    y[index] = one;
    y[n + 2 * index] = witness.preimage[0];
    y[n + 2 * index + 1] = witness.preimage[1];
    y[3 * n + index] = r_v;

    Proof proof = initialize_proof(pp);
    const auto& value = witness.preimage[pp.range_coordinate];
    proof.v = ec_point_msm(sp.g, r_v, sp.h, value);
    proof.p = commit_vector(pp.commitment.vector_g, sp.u, y, r_p);

    // Bind S, P, V, and all homomorphisms and images 
    // before deriving the coefficients of the aggregate homomorphism. 
    // The range proof opens one value with weight one.
    const auto binding = binding_context(pp, statement, proof, context);
    proof.range = range::prove(pp.range, {proof.v, {one}}, {{value}, r_v}, binding + "/range");
    proof.binary = binary::prove(sp, {statement.selector.s, 1},
        {selection, complement, witness.opening.randomness}, binding + "/selector");

    // The first n coordinates in the representation of P - S are 1 - s_j. 
    // Mask this vector before applying the multi-exponentiation argument.
    auto response = gen_random_znelement_vector(ring, 4 * n);
    const auto beta = ring->gen_random();
    proof.a_x = commit_vector(pp.consistency.g, sp.u, response, beta);
    std::ostringstream input;
    input.imbue(std::locale::classic());
    input << binding << "/consistency" << proof.a_x;
    const auto e = nonzero_challenge(input.str(), *ring);
    proof.f = beta + e * (r_p - witness.opening.randomness);
    for (std::size_t i = 0; i < response.size(); ++i) {
        response[i] += e * (i < n ? one - selection[i] : y[i]);
    }
    proof.representation = representation::prove(
        pp.consistency, consistency_target(pp, statement, proof, e),
        {std::move(response)}, input.str());

    // Prove the two output equations and the opening of V on the same commitment P.
    const auto maps = relation(pp, statement, proof, binding);
    proof.homomorphism = evaluation::prove(
        pp.commitment, maps, {std::move(y), r_p}, binding + "/evaluation");
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_statement(pp, statement)) {
        return false;
    }
    const auto& sp = pp.selector;
    const auto binding = binding_context(pp, statement, proof, context);
    if (!range::verify(pp.range, {proof.v, {sp.ring_ctx->get_one()}},
                       proof.range, binding + "/range") ||
        !binary::verify(sp, {statement.selector.s, 1}, proof.binary, binding + "/selector")) {
        return false;
    }

    // The indication bit vector has weight one. The proof on P - S ties the index in S to the preimage in P. 
    // The homomorphism proof binds V to the designated coordinate of that preimage.
    std::ostringstream input;
    input.imbue(std::locale::classic());
    input << binding << "/consistency" << proof.a_x;
    const auto e = nonzero_challenge(input.str(), *sp.ring_ctx);
    if (!representation::verify(pp.consistency, consistency_target(pp, statement, proof, e),
                                proof.representation, input.str())) {
        return false;
    }
    return evaluation::verify(pp.commitment, relation(pp, statement, proof, binding),
                              proof.homomorphism, binding + "/evaluation");
}

} // namespace taihang::zkp::koon::heterogeneous_1oon_range
