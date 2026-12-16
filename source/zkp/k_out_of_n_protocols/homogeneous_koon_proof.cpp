/****************************************************************************
 * @file      homogeneous_koon_proof.cpp
 * @brief     Homogeneous k-out-of-n proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_proof.hpp>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <ios>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <span>
#include <sstream>
#include <string>
#include <utility>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::homogeneous {
namespace {

using nizk::multi_exponentiation::detail::commit_vector;
using nizk::multi_exponentiation::detail::commit_vectors;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::dot;
using nizk::multi_exponentiation::detail::folding_rounds;
using nizk::multi_exponentiation::detail::nonzero_challenge;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

namespace selector = groth_kohlweiss::detail;

using taihang::arithmetic::is_pow2;
using ScalarVector = std::vector<ZnElement>;
namespace linear_binary = taihang::zkp::nizk::linear_binary_vector;
namespace logarithmic_binary = taihang::zkp::nizk::logarithmic_binary_vector;

bool valid_dimensions(const PublicParameters& pp) {
    return pp.statement_count >= 2 && is_pow2(pp.statement_count) &&
           pp.statement_count <= (std::numeric_limits<std::size_t>::max() - 3) / 2 &&
           pp.threshold > 0 && pp.threshold <= pp.statement_count &&
           pp.index_bits == folding_rounds(pp.statement_count) &&
           pp.threshold < std::numeric_limits<std::size_t>::max() / pp.index_bits &&
           pp.vector_g.size() == pp.statement_count &&
           pp.vector_h.size() == pp.statement_count &&
           pp.index_g.size() == pp.threshold * pp.index_bits;
}

logarithmic_binary::PublicParameters logarithmic_parameters(const PublicParameters& pp) {
    return logarithmic_binary::setup(
        pp.group_ctx, pp.ring_ctx, pp.g, pp.h, pp.u, pp.inner_product_u,
        pp.vector_g, pp.vector_h);
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold) {
    const auto group = std::make_shared<ECGroup>(curve_id);
    const auto ring = std::make_shared<Zn>(group->order);
    return setup(group, ring, group->get_generator(),
                 derive_generator("taihang/groth-kohlweiss/base-h", *group),
                 statement_count, threshold);
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count,
                       std::size_t threshold) {
    require(group_ctx && ring_ctx && group_ctx->order == ring_ctx->modulus &&
                g.group_ctx == group_ctx.get() && h.group_ctx == group_ctx.get() &&
                !g.is_at_infinity() && !h.is_at_infinity() && g != h,
            "invalid homogeneous Koon bases");
    require(statement_count >= 2 && is_pow2(statement_count) &&
            statement_count <= (std::numeric_limits<std::size_t>::max() - 3) / 2,
            "homogeneous Koon statement count must be a power of two at least two");
    require(threshold > 0 && threshold <= statement_count,
            "homogeneous Koon threshold out of range");
    const std::size_t bits = folding_rounds(statement_count);
    require(threshold < std::numeric_limits<std::size_t>::max() / bits,
            "homogeneous Koon index vector length overflow");

    PublicParameters pp;
    pp.curve_id = group_ctx->curve_id;
    pp.statement_count = statement_count;
    pp.threshold = threshold;
    pp.index_bits = bits;
    pp.group_ctx = group_ctx;
    pp.ring_ctx = ring_ctx;
    pp.g = g;
    pp.h = h;
    pp.u = derive_generator("taihang/groth-kohlweiss/base-u", *pp.group_ctx);
    pp.inner_product_u = derive_generator(
        "taihang/groth-kohlweiss/inner-product-u", *pp.group_ctx);
    pp.vector_g = std::vector<ECPoint>(statement_count, ECPoint(pp.group_ctx));
    pp.vector_h = std::vector<ECPoint>(statement_count, ECPoint(pp.group_ctx));
    pp.index_g = std::vector<ECPoint>(threshold * bits, ECPoint(pp.group_ctx));
    for (std::size_t i = 0; i < statement_count; ++i) {
        pp.vector_g[i] = derive_generator(
            "taihang/groth-kohlweiss/vector-g/" + std::to_string(i), *pp.group_ctx);
        pp.vector_h[i] = derive_generator(
            "taihang/groth-kohlweiss/vector-h/" + std::to_string(i), *pp.group_ctx);
    }
    for (std::size_t i = 0; i < pp.index_g.size(); ++i) {
        pp.index_g[i] = derive_generator(
            "taihang/groth-kohlweiss/index-g/" + std::to_string(i), *pp.group_ctx);
    }
    return pp;
}

namespace detail {

SelectionProof initialize(const PublicParameters& pp) {
    const ECPoint point(pp.group_ctx);
    const ZnElement scalar(pp.ring_ctx);
    const std::vector<ECPoint> rounds(pp.index_bits, point);
    return {point, point,
            {point, point, point, ScalarVector(pp.index_g.size(), scalar), scalar, scalar},
            rounds, rounds, scalar,
            {point, point, point, scalar, scalar, scalar, {rounds, rounds, scalar, scalar}}};
}

std::ostream& write_commitments(std::ostream& os, const SelectionProof& proof) {
    os << proof.b << proof.p << proof.linear_binary;
    const std::uint64_t count = static_cast<std::uint64_t>(proof.c_c.size());
    os.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (const ECPoint& point : proof.c_c) {
        os << point;
    }
    for (const ECPoint& point : proof.c_p) {
        os << point;
    }
    return os;
}

std::istream& read_commitments(std::istream& is, SelectionProof& proof) {
    is >> proof.b >> proof.p;
    if (is) {
        is >> proof.linear_binary;
    }
    std::uint64_t count = 0;
    if (!is.read(reinterpret_cast<char*>(&count), sizeof(count))) {
        return is;
    }
    if (count != proof.c_c.size() || count != proof.c_p.size()) {
        is.setstate(std::ios::failbit);
        return is;
    }
    for (std::vector<ECPoint>* points : {&proof.c_c, &proof.c_p}) {
        for (ECPoint& point : *points) {
            if (!(is >> point)) {
                return is;
            }
        }
    }
    return is;
}

bool valid(const PublicParameters& pp,
           const Statement& statement,
           const SelectionProof& proof) {
    return valid_dimensions(pp) && statement.commitments.size() == pp.statement_count &&
           proof.linear_binary.f.size() == pp.index_g.size() &&
           proof.c_c.size() == pp.index_bits && proof.c_p.size() == pp.index_bits &&
           proof.logarithmic_binary.inner_product.left.size() == pp.index_bits &&
           proof.logarithmic_binary.inner_product.right.size() == pp.index_bits;
}

ProverState commit(const PublicParameters& pp,
                   const Statement& statement,
                   const Witness& witness,
                   SelectionProof& proof) {
    require(valid_dimensions(pp), "homogeneous Koon parameter dimensions mismatch");
    require(statement.commitments.size() == pp.statement_count,
            "homogeneous Koon statement length mismatch");
    require(witness.indices.size() == pp.threshold &&
            witness.values.size() == pp.threshold &&
            witness.randomness.size() == pp.threshold,
            "homogeneous Koon witness length mismatch");

    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();

    // B commits to the k binary indices, each represented by m bits in little-endian order. 
    // P commits to s and s - 1^n, where s_j counts the occurrences of j among the indices.
    ScalarVector bits(pp.index_g.size(), zero);
    ScalarVector selection(pp.statement_count, zero);
    ScalarVector complement(pp.statement_count, -one);
    std::vector<bool> used(pp.statement_count, false);
    for (std::size_t i = 0; i < pp.threshold; ++i) {
        const std::size_t index = witness.indices[i];
        require(index < pp.statement_count, "homogeneous Koon witness index out of range");
        require(!used[index], "homogeneous Koon witness indices must be distinct");
        used[index] = true;
        selection[index] = one;
        complement[index] = zero;
        for (std::size_t bit = 0; bit < pp.index_bits; ++bit) {
            bits[i * pp.index_bits + bit] = ((index >> bit) & 1U) ? one : zero;
        }
    }

    // Equation (9) ties these counts to the indices committed in B. 
    // The bit proof for P excludes counts greater than one.
    const ZnElement r_b = pp.ring_ctx->gen_random();
    const ZnElement r_p = pp.ring_ctx->gen_random();
    proof.b = commit_vector(pp.index_g, pp.u, bits, r_b);
    proof.p = commit_vectors(pp.vector_g, pp.vector_h, pp.u, selection, complement, r_p);
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.u, pp.index_g);
    linear_binary::Witness indices{std::move(bits), r_b};
    auto linear = linear_binary::detail::commit(linear_pp, indices);
    proof.linear_binary.a = linear.a;
    proof.linear_binary.c = linear.c;
    proof.linear_binary.d = linear.d;
    return {std::move(indices), std::move(linear),
            {std::move(selection), std::move(complement), r_p}, {}, {}, {}};
}

void append_first(std::ostream& out,
                  const PublicParameters& pp,
                  const Statement& statement,
                  const SelectionProof& proof,
                  std::string_view context) {
    out << pp.curve_id << '/' << pp.statement_count << '/' << pp.threshold << '/'
        << context.size() << '/' << context << pp.g << pp.h << pp.u << pp.inner_product_u;
    for (const auto& commitment : statement.commitments) {
        out << commitment;
    }
    out << proof.linear_binary.a << proof.b << proof.linear_binary.c
        << proof.linear_binary.d << proof.p;
}

void correct(const PublicParameters& pp,
             const Statement& statement,
             const ScalarVector& weights,
             ProverState& state,
             SelectionProof& proof,
             bool mask_values) {
    const ZnElement zero = pp.ring_ctx->get_zero();
    // Equation (7) defines p_{i,j}(X) from the m bits of l_i. 
    // Accumulate the coefficients for one index at a time. 
    // Equation (8) uses the weighted sums and Equation (9) uses the unweighted sums.
    const auto m = pp.index_bits;
    const std::span<const ZnElement> bits = state.indices.a;
    const std::span<const ZnElement> masks = state.linear.alpha;
    std::vector<ScalarVector> weighted(m, ScalarVector(pp.statement_count, zero));
    std::vector<ScalarVector> unweighted(m, ScalarVector(pp.statement_count, zero));
    for (std::size_t i = 0; i < pp.threshold; ++i) {
        const auto coefficients = selector::selector_coefficients(
            bits.subspan(i * m, m), masks.subspan(i * m, m));
        for (std::size_t d = 0; d < m; ++d) {
            for (std::size_t j = 0; j < pp.statement_count; ++j) {
                weighted[d][j] += weights[i] * coefficients[d][j];
                unweighted[d][j] += coefficients[d][j];
            }
        }
    }

    // Each C_c[d] commits to the coefficient of X^d in sum_{i,j} w_i*p_{i,j}(X)*C_j. 
    // Figure 5 omits the random multiple of h so the value term can enter the range equation.
    state.rho = gen_random_znelement_vector(pp.ring_ctx, pp.index_bits);
    state.alpha = gen_random_znelement_vector(pp.ring_ctx, pp.index_bits);
    if (mask_values) {
        state.beta = gen_random_znelement_vector(pp.ring_ctx, pp.index_bits);
    }

    // Adding sum_j H_j to P gives a commitment to s under G_j + H_j. 
    // The correction terms C_p[d] use the same coefficients without the weights w_i.
    std::vector<ECPoint> selection_bases(pp.statement_count, ECPoint(pp.group_ctx));
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        selection_bases[j] = pp.vector_g[j] + pp.vector_h[j];
    }
    for (std::size_t degree = 0; degree < pp.index_bits; ++degree) {
        proof.c_c[degree] = commit_vector(
            statement.commitments, pp.g, weighted[degree], state.rho[degree]);
        if (mask_values) {
            proof.c_c[degree] = proof.c_c[degree] + pp.h * state.beta[degree];
        }
        proof.c_p[degree] = commit_vector(
            selection_bases, pp.u, unweighted[degree], state.alpha[degree]);
    }
}

void append_corrections(std::ostream& out, const SelectionProof& proof) {
    for (const auto& point : proof.c_c) {
        out << point;
    }
    for (const auto& point : proof.c_p) {
        out << point;
    }
}

ZnElement respond(const PublicParameters& pp,
                  const Witness& witness,
                  ProverState&& state,
                  const ScalarVector& weights,
                  const ZnElement& x,
                  SelectionProof& proof,
                  std::string_view context,
                  ZnElement* z_h) {
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.u, pp.index_g);
    proof.linear_binary = linear_binary::detail::respond(
        linear_pp, state.indices, std::move(state.linear), x);

    // Equation (8) subtracts the C_c terms and Equation (9) adds the C_p terms.
    // The blinding factors therefore enter z_g and z_p with opposite signs.
    const ScalarVector x_power = powers(pp.index_bits + 1, x);
    ZnElement z_g = dot(weights, witness.randomness) * x_power.back();
    if (z_h) {
        *z_h = dot(weights, witness.values) * x_power.back();
    }
    proof.z_p = state.incidence.r * x_power.back();
    for (std::size_t d = 0; d < pp.index_bits; ++d) {
        z_g -= state.rho[d] * x_power[d];
        proof.z_p += state.alpha[d] * x_power[d];
        if (z_h) {
            *z_h -= state.beta[d] * x_power[d];
        }
    }

    // The logarithmic bit proof for P takes the transcript through x as associated data. 
    // Its witness is the indication bit vector s.
    proof.logarithmic_binary = logarithmic_binary::prove(
        logarithmic_parameters(pp), {proof.p}, state.incidence, context);
    return z_g;
}

bool verify_and_aggregate(const PublicParameters& pp,
                          const Statement& statement,
                          const SelectionProof& proof,
                          const ScalarVector& weights,
                          const ZnElement& x,
                          Aggregate& aggregate,
                          std::string_view context) {
    const ScalarVector x_power = powers(pp.index_bits + 1, x);
    const linear_binary::PublicParameters linear_pp = linear_binary::setup(pp.group_ctx,
        pp.ring_ctx, pp.u, pp.index_g);
    if (!linear_binary::detail::verify_with_challenge(linear_pp, {proof.b}, proof.linear_binary,
        x)) {
        return false;
    }

    // Reuse the partial products in Equation (7) to evaluate all n polynomials for a given i in O(n) field operations.
    const auto zero = pp.ring_ctx->get_zero();
    const auto m = pp.index_bits;
    const std::span<const ZnElement> responses = proof.linear_binary.f;
    ScalarVector weighted(pp.statement_count, zero);
    ScalarVector unweighted(pp.statement_count, zero);
    for (std::size_t i = 0; i < pp.threshold; ++i) {
        const auto values = selector::selector_weights(responses.subspan(i * m, m), x);
        for (std::size_t j = 0; j < pp.statement_count; ++j) {
            weighted[j] += weights[i] * values[j];
            unweighted[j] += values[j];
        }
    }

    // Equation (9) in additive notation is
    //
    //   x^m * (P + sum_j H_j) - sum_j (G_j + H_j)*sum_i p_{i,j}(x)
    //       + sum_d C_p[d]*x^d = u*z_p.
    ScalarVector coefficients_g(pp.statement_count, zero);
    ScalarVector coefficients_h(pp.statement_count, zero);
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        coefficients_g[j] = -unweighted[j];
        coefficients_h[j] = x_power[pp.index_bits] - unweighted[j];
    }
    ScalarVector lower_x(x_power.begin(), x_power.end() - 1);
    std::vector<const ECPoint*> selection_points(
        2 * pp.statement_count + pp.index_bits + 2, nullptr);
    ScalarVector selection_scalars = coefficients_g;
    selection_scalars.insert(
        selection_scalars.end(), coefficients_h.begin(), coefficients_h.end());
    selection_scalars.insert(
        selection_scalars.end(), lower_x.begin(), lower_x.end());
    selection_scalars.push_back(x_power.back());
    selection_scalars.push_back(-proof.z_p);
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        selection_points[j] = &pp.vector_g[j];
        selection_points[pp.statement_count + j] = &pp.vector_h[j];
    }
    for (std::size_t degree = 0; degree < pp.index_bits; ++degree) {
        selection_points[2 * pp.statement_count + degree] = &proof.c_p[degree];
    }
    selection_points[selection_points.size() - 2] = &proof.p;
    selection_points.back() = &pp.u;
    if (!ec_point_msm(selection_points, selection_scalars).is_at_infinity()) {
        return false;
    }

    // The preceding equation identifies the entries of s with the multiplicities of the indices. 
    // The bit proof now establishes distinctness.
    const logarithmic_binary::PublicParameters log_pp = logarithmic_parameters(pp);
    if (!logarithmic_binary::verify(log_pp, {proof.p}, proof.logarithmic_binary, context)) {
        return false;
    }

    // Figure 4 checks the opening of this point directly. 
    // Figure 5 divides both the point and its blinding factor by x^m.
    aggregate.scalars = std::move(weighted);
    for (const auto& point : statement.commitments) {
        aggregate.points.push_back(&point);
    }
    for (std::size_t d = 0; d < pp.index_bits; ++d) {
        aggregate.points.push_back(&proof.c_c[d]);
        aggregate.scalars.push_back(-x_power[d]);
    }
    return true;
}

} // namespace detail

Proof initialize_proof(const PublicParameters& pp) {
    return {detail::initialize(pp), ZnElement(pp.ring_ctx), ZnElement(pp.ring_ctx)};
}

bool Proof::operator==(const Proof& other) const = default;

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return detail::write_commitments(os, proof)
        << proof.z_g << proof.z_h << proof.z_p << proof.logarithmic_binary;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    return detail::read_commitments(is, proof)
        >> proof.z_g >> proof.z_h >> proof.z_p >> proof.logarithmic_binary;
}

namespace {

// Figure 4 derives e from A, B, C, D, and P. 
// The two lists of correction terms enter the transcript before x.
ScalarVector first_round(std::ostringstream& out,
                         const PublicParameters& pp,
                         const Statement& statement,
                         const Proof& proof,
                         std::string_view context) {
    out << "taihang/homogeneous-koon/v1/";
    detail::append_first(out, pp, statement, proof, context);

    // The weights are 1, e, ..., e^(k-1) in witness order.
    const ZnElement e = nonzero_challenge(out.str(), *pp.ring_ctx);
    out << e;
    return powers(pp.threshold, e);
}

ZnElement final_round(std::ostringstream& out, const PublicParameters& pp, const Proof& proof) {
    detail::append_corrections(out, proof);
    const ZnElement x = nonzero_challenge(out.str(), *pp.ring_ctx);
    out << x;
    return x;
}

} // namespace

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    Proof proof = initialize_proof(pp);
    auto state = detail::commit(pp, statement, witness, proof);
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    const ScalarVector weights = first_round(transcript, pp, statement, proof, context);
    detail::correct(pp, statement, weights, state, proof, true);
    const ZnElement x = final_round(transcript, pp, proof);
    proof.z_g = detail::respond(
        pp, witness, std::move(state), weights, x, proof, transcript.str(), &proof.z_h);
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!detail::valid(pp, statement, proof)) {
        return false;
    }
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    const ScalarVector weights = first_round(transcript, pp, statement, proof, context);
    const ZnElement x = final_round(transcript, pp, proof);
    detail::Aggregate aggregate;
    if (!detail::verify_and_aggregate(
            pp, statement, proof, weights, x, aggregate, transcript.str())) {
        return false;
    }

    // Equation (8) checks the opening of the aggregate commitment,
    //
    //   sum_{i,j} e^i*p_{i,j}(x)*C_j - sum_d x^d*C_c[d] = g*z_g + h*z_h,
    //
    // where i starts at zero.
    aggregate.points.push_back(&pp.g);
    aggregate.points.push_back(&pp.h);
    aggregate.scalars.push_back(-proof.z_g);
    aggregate.scalars.push_back(-proof.z_h);
    return ec_point_msm(aggregate.points, aggregate.scalars).is_at_infinity();
}

} // namespace taihang::zkp::koon::homogeneous
