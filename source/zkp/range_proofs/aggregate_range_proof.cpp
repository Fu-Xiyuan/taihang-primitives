/****************************************************************************
 * @file      aggregate_range_proof.cpp
 * @brief     Bulletproof range argument for an aggregate commitment.
 *****************************************************************************/

#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>

#include <openssl/bn.h>

#include <bit>
#include <cstdint>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include <taihang/common/check.hpp>
#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::range_proofs::aggregate_range {
namespace {

using nizk::multi_exponentiation::detail::commit_vectors;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::dot;
using nizk::multi_exponentiation::detail::folding_rounds;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

using ScalarVector = std::vector<ZnElement>;

ScalarVector compute_s(const ScalarVector& x_square,
                       const ScalarVector& x_inverse,
                       const Zn* ring,
                       std::size_t vector_length) {
    // The coefficient of the first generator is s[0] = product_r x_r^(-1).
    // Choosing the right half in round r replaces x_r^(-1) by x_r.
    ScalarVector s(vector_length, ring->get_one());

    for (const ZnElement& inverse : x_inverse) {
        s[0] *= inverse;
    }

    // The first fold corresponds to the most significant index bit. 
    // Clearing the highest set bit gives an earlier coefficient that differs by a factor x_r^2.
    for (std::size_t i = 1; i < vector_length; ++i) {
        const auto highest_bit = static_cast<std::size_t>(std::bit_width(i) - 1);

        const std::size_t predecessor = i - (std::size_t{1} << highest_bit);
        const std::size_t challenge_index = x_square.size() - 1 - highest_bit;
        s[i] = s[predecessor] * x_square[challenge_index];
    }

    return s;
}

/** Invert a vector of nonzero scalars with one field inversion. */
ScalarVector batch_invert(const ScalarVector& input, const Zn* ring) {
    if (input.empty()) {
        return {};
    }

    ScalarVector prefix(input.size(), ring->get_one());
    ZnElement product = ring->get_one();
    for (std::size_t i = 0; i < input.size(); ++i) {
        prefix[i] = product;
        product *= input[i];
    }

    // At step i the accumulator holds the inverse of the product through i.
    // Multiplying by the preceding prefix product gives the inverse of entry i.
    ZnElement product_inverse = product.inv();
    ScalarVector result(input.size(), ring->get_zero());
    for (std::size_t i = input.size(); i-- > 0;) {
        result[i] = product_inverse * prefix[i];
        product_inverse *= input[i];
    }
    return result;
}

using taihang::arithmetic::is_pow2;
namespace inner_product = taihang::zkp::range_proofs::inner_product;

std::size_t padded_length(std::size_t bits, std::size_t count) {
    if (!is_pow2(bits) || count == 0 ||
        bits > std::numeric_limits<std::size_t>::max() / count) {
        return 0;
    }

    // Pad the concatenated bit vector to the next power of two. 
    // The offset of value j remains j*range_bits.
    std::size_t length = 1;
    while (length < bits * count) {
        if (length > (std::numeric_limits<std::size_t>::max() - 4) / 4) {
            return 0;
        }
        length *= 2;
    }
    return length;
}

bool valid_dimensions(const PublicParameters& pp) {
    return pp.vector_length > 0 &&
           pp.vector_length == padded_length(pp.range_bits, pp.value_count) &&
           pp.rounds < sizeof(std::size_t) * 8 &&
           (std::size_t{1} << pp.rounds) == pp.vector_length &&
           pp.vector_g.size() == pp.vector_length &&
           pp.vector_h.size() == pp.vector_length;
}

ZnElement challenge(const std::string& transcript, const Zn& ring) {
    ZnElement result = hash_to_zn(transcript, ring);
    if (result.value.is_zero()) {
        result = ring.get_one();
    }
    return result;
}

std::string initial_transcript(const PublicParameters& pp,
                               const Statement* statement,
                               std::string_view context) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "taihang/aggregate-range/v1/" << (statement ? "weighted/" : "delayed/")
        << pp.curve_id << '/' << pp.range_bits << '/' << pp.value_count << '/'
        << context.size() << '/' << context << pp.g << pp.h << pp.u;

    // A public V and its weights precede A and S in the transcript. 
    // In prove_delayed(), A and S determine the challenge z used to construct V.
    if (statement) {
        out << statement->aggregate;
        for (const auto& weight : statement->weights) {
            out << weight;
        }
    }
    return out.str();
}

bool valid_weights(const PublicParameters& pp, const Statement& statement) {
    if (statement.weights.size() != pp.value_count) {
        return false;
    }
    for (const ZnElement& weight : statement.weights) {
        if (weight.value.is_zero()) {
            return false;
        }
    }
    return true;
}

/** Expand the weight of each value into the coefficients of its binary representation. */
ScalarVector bit_coefficients(const PublicParameters& pp,
                              const ScalarVector& weights,
                              const ZnElement& factor) {
    // For bit i of value j, d_{j*b+i} = factor*w_j*2^i. 
    // Thus <a_L, d> equals factor*sum_j w_j*v_j. 
    // The coefficients of the padding bits are zero.
    ScalarVector result(pp.vector_length, pp.ring_ctx->get_zero());
    const ScalarVector two =
        powers(pp.range_bits, ZnElement(pp.ring_ctx, BigInt(uint64_t{2})));
    for (std::size_t j = 0; j < pp.value_count; ++j) {
        for (std::size_t bit = 0; bit < pp.range_bits; ++bit) {
            result[j * pp.range_bits + bit] = factor * weights[j] * two[bit];
        }
    }
    return result;
}

inner_product::PublicParameters inner_parameters(const PublicParameters& pp) {
    inner_product::PublicParameters ip;
    ip.curve_id = pp.curve_id;
    ip.vector_length = pp.vector_length;
    ip.rounds = pp.rounds;
    ip.group_ctx = pp.group_ctx;
    ip.ring_ctx = pp.ring_ctx;
    ip.g = pp.vector_g;
    ip.h = pp.vector_h;
    ip.u = pp.u;
    return ip;
}

ECPoint inner_statement(const PublicParameters& pp,
                        const Proof& proof,
                        const inner_product::PublicParameters& ip,
                        const ScalarVector& inverse_y,
                        const ScalarVector& coefficients,
                        const ZnElement& z,
                        const ZnElement& x,
                        const ZnElement& e) {
    const std::size_t length = pp.vector_length;

    // With H'_i = H_i*y^(-i), the public point for the inner-product argument
    // is
    //
    //   A + x*S - h*mu - z*sum_i G_i
    //       + sum_i H_i*(z + d_i*y^(-i)) + u*e*t.
    //
    // Here h blinds A and S, whereas g blinds T1 and T2.
    std::vector<const ECPoint*> points(2 * length + 4, nullptr);
    ScalarVector scalars(points.size(), pp.ring_ctx->get_zero());
    for (std::size_t i = 0; i < length; ++i) {
        points[i] = &ip.g[i];
        scalars[i] = -z;
        points[length + i] = &ip.h[i];
        scalars[length + i] = z + inverse_y[i] * coefficients[i];
    }
    points[2 * length] = &proof.a;
    scalars[2 * length] = pp.ring_ctx->get_one();
    points[2 * length + 1] = &proof.s;
    scalars[2 * length + 1] = x;
    points[2 * length + 2] = &pp.h;
    scalars[2 * length + 2] = -proof.mu;
    points[2 * length + 3] = &ip.u;
    scalars[2 * length + 3] = e * proof.t;
    return ec_point_msm(points, scalars);
}

inner_product::Witness evaluate(detail::Polynomial&& polynomial,
                                const ZnElement& x,
                                const ZnElement& blinding,
                                Proof& proof) {
    // Evaluate l(X) and r(X) at x. The blinding factor of V already includes the common multiplier used in d.
    for (std::size_t i = 0; i < polynomial.l0.size(); ++i) {
        polynomial.l0[i] += polynomial.l1[i] * x;
        polynomial.r0[i] += polynomial.r1[i] * x;
    }
    proof.t = dot(polynomial.l0, polynomial.r0);
    proof.taux = polynomial.tau1 * x + polynomial.tau2 * x * x + blinding;
    proof.mu = polynomial.alpha + polynomial.rho * x;
    return {std::move(polynomial.l0), std::move(polynomial.r0)};
}

DelayedProof prove_impl(const PublicParameters& pp,
                        const Statement* statement,
                        const ScalarVector& values,
                        const ZnElement& randomness,
                        const ScalarVector* per_value_randomness,
                        std::string_view context) {
    require(valid_dimensions(pp),
            "aggregate-range parameter dimensions mismatch");
    require(values.size() == pp.value_count,
            "aggregate-range witness length mismatch");
    require(!statement || valid_weights(pp, *statement),
            "aggregate-range invalid weights");
    DelayedProof proof = initialize_delayed_proof(pp);
    auto state = detail::prepare(pp, values, proof);
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << initial_transcript(pp, statement, context) << proof.a << proof.s;
    const ZnElement y = challenge(transcript.str(), *pp.ring_ctx);
    transcript << y;
    const ZnElement z = challenge(transcript.str(), *pp.ring_ctx);
    transcript << z;

    // The polynomial equation contains z^2*V for a public weighted sum. 
    // In prove_delayed() the weights z^(j+2) already include z^2.
    ScalarVector weights;
    ZnElement aggregate_r = randomness;
    const ZnElement factor = statement ? z * z : pp.ring_ctx->get_one();
    if (statement) {
        weights = statement->weights;
        proof.aggregate = statement->aggregate;
    } else {
        weights = powers(pp.value_count, z);
        for (ZnElement& weight : weights) {
            weight *= z * z;
        }

        // Compute V with one MSM from sum_j w_j*r_j and sum_j w_j*v_j.
        aggregate_r = dot(weights, *per_value_randomness);
        proof.aggregate =
            ec_point_msm(pp.g, aggregate_r, pp.h, dot(weights, values));
    }

    // Include the newly computed V before deriving x. 
    // A public V already entered the transcript before y and z.
    if (!statement) {
        transcript << proof.aggregate;
    }
    auto polynomial = detail::commit(pp, std::move(state), weights, y, z, factor, proof);
    transcript << proof.t1 << proof.t2;
    const ZnElement x = challenge(transcript.str(), *pp.ring_ctx);
    auto witness = evaluate(std::move(polynomial), x, factor * aggregate_r, proof);

    // Derive e after the scalar responses are fixed. 
    // The standalone inner-product proof also includes its public point in the transcript.
    transcript << x << proof.taux << proof.mu << proof.t;
    const ZnElement e = challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector inverse_y = powers(pp.vector_length, y.inv());
    const inner_product::PublicParameters ip = inner_parameters(pp);
    const ScalarVector coefficients = bit_coefficients(pp, weights, factor);
    const ECPoint p =
        inner_statement(pp, proof, ip, inverse_y, coefficients, z, x, e);
    proof.inner_product = detail::prove_scaled_inner_product(
        ip,
        {p},
        witness,
        inverse_y,
        e,
        transcript.str());
    return proof;
}

bool verify_impl(const PublicParameters& pp,
                 const Statement* statement,
                 const Proof& proof,
                 std::string_view context,
                 const ECPoint* delayed_aggregate = nullptr) {
    if (!valid_dimensions(pp) || proof.inner_product.left.size() != pp.rounds ||
        proof.inner_product.right.size() != pp.rounds ||
        (statement && !valid_weights(pp, *statement)) ||
        (!statement && !delayed_aggregate)) {
        return false;
    }
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << initial_transcript(pp, statement, context) << proof.a << proof.s;
    const ZnElement y = challenge(transcript.str(), *pp.ring_ctx);
    transcript << y;
    const ZnElement z = challenge(transcript.str(), *pp.ring_ctx);
    transcript << z;
    ScalarVector weights =
        statement ? statement->weights : powers(pp.value_count, z);
    if (!statement) {
        for (ZnElement& weight : weights) {
            weight *= z * z;
        }
    }
    const ZnElement factor = statement ? z * z : pp.ring_ctx->get_one();
    const ScalarVector coefficients = bit_coefficients(pp, weights, factor);
    const ScalarVector y_power = powers(pp.vector_length, y);
    ZnElement sum_y = pp.ring_ctx->get_zero();
    ZnElement sum_coefficients = pp.ring_ctx->get_zero();
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        sum_y += y_power[i];
        sum_coefficients += coefficients[i];
    }

    // For a_R = a_L - 1^n the constant coefficient is
    //
    //   t(0) = (z - z^2)*sum_i y^i - z*sum_i d_i + <a_L, d>.
    //
    // The first sum includes every padded coordinate. Its d_i is zero.
    const ZnElement delta = (z - z * z) * sum_y - z * sum_coefficients;
    const ECPoint& aggregate =
        statement ? statement->aggregate : *delayed_aggregate;
    if (!statement) {
        transcript << aggregate;
    }
    transcript << proof.t1 << proof.t2;
    const ZnElement x = challenge(transcript.str(), *pp.ring_ctx);

    // Check the polynomial equation
    //
    //   g*taux + h*(t - delta) = factor*V + x*T1 + x^2*T2.
    //
    // The inner-product proof relates t to the bit vectors committed in A.
    if (!ec_point_msm({pp.g, pp.h, aggregate, proof.t1, proof.t2},
                      {proof.taux, proof.t - delta, -factor, -x, -x * x})
             .is_at_infinity()) {
        return false;
    }
    transcript << x << proof.taux << proof.mu << proof.t;
    const ZnElement e = challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector inverse_y = powers(pp.vector_length, y.inv());
    const inner_product::PublicParameters ip = inner_parameters(pp);
    const ECPoint p =
        inner_statement(pp, proof, ip, inverse_y, coefficients, z, x, e);
    return detail::verify_scaled_inner_product(
        ip, {p}, proof.inner_product, inverse_y, e, transcript.str());
}

inner_product::PublicParameters scale_bases(inner_product::PublicParameters pp,
                                            const std::vector<ZnElement>& h_factors,
                                            const ZnElement& u_factor) {
    if (h_factors.size() != pp.vector_length || pp.h.size() != pp.vector_length) {
        throw std::invalid_argument("inner-product factor dimension mismatch");
    }

    // The factors depend on the transcript. 
    // Scale a copy of the generators so subsequent proofs can reuse the public parameters.
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        pp.h[i] = pp.h[i] * h_factors[i];
    }
    pp.u = pp.u * u_factor;
    return pp;
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t range_bits,
                       std::size_t value_count) {
    std::shared_ptr<ECGroup> group = std::make_shared<ECGroup>(curve_id);
    std::shared_ptr<Zn> ring = std::make_shared<Zn>(group->order);
    const ECPoint h =
        derive_generator("taihang/aggregate-range/base-h", *group);
    const ECPoint u =
        derive_generator("taihang/aggregate-range/base-u", *group);
    return setup(
        group, ring, range_bits, value_count, group->get_generator(), h, u);
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t range_bits,
                       std::size_t value_count,
                       const ECPoint& g,
                       const ECPoint& h,
                       const ECPoint& u) {
    require(group_ctx && ring_ctx &&
            ring_ctx->modulus == group_ctx->order,
            "aggregate-range invalid contexts");
    const std::size_t length = padded_length(range_bits, value_count);
    require(length > 0 &&
            range_bits < ring_ctx->modulus.get_bit_length(),
            "aggregate-range invalid dimensions or range width");
    for (const ECPoint* base : {&g, &h, &u}) {
        require(base->group_ctx == group_ctx.get() &&
                !base->is_at_infinity(),
                "aggregate-range invalid base");
    }
    PublicParameters pp{
        group_ctx->curve_id,
        range_bits,
        value_count,
        length,
        folding_rounds(length),
        group_ctx,
        ring_ctx,
        g,
        h,
        u,
        std::vector<ECPoint>(length, ECPoint(group_ctx)),
        std::vector<ECPoint>(length, ECPoint(group_ctx))
    };
    for (std::size_t i = 0; i < length; ++i) {
        pp.vector_g[i] = derive_generator("taihang/aggregate-range/vector-g/" +
                                              std::to_string(i),
                                          *group_ctx);
        pp.vector_h[i] = derive_generator("taihang/aggregate-range/vector-h/" +
                                              std::to_string(i),
                                          *group_ctx);
    }
    return pp;
}

bool Proof::operator==(const Proof& other) const {
    return a == other.a && s == other.s && t1 == other.t1 && t2 == other.t2 &&
           taux == other.taux && mu == other.mu && t == other.t &&
           inner_product == other.inner_product;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.a << proof.s << proof.t1 << proof.t2 << proof.taux
              << proof.mu << proof.t << proof.inner_product;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.a >> proof.s >> proof.t1 >> proof.t2 >> proof.taux >>
        proof.mu >> proof.t;
    if (is) {
        is >> proof.inner_product;
    }
    return is;
}

bool DelayedProof::operator==(const DelayedProof& other) const {
    return Proof::operator==(other) && aggregate == other.aggregate;
}

std::ostream& operator<<(std::ostream& os, const DelayedProof& proof) {
    return os << proof.a << proof.s << proof.aggregate << proof.t1 << proof.t2
              << proof.taux << proof.mu << proof.t << proof.inner_product;
}

std::istream& operator>>(std::istream& is, DelayedProof& proof) {
    is >> proof.a >> proof.s >> proof.aggregate >> proof.t1 >> proof.t2 >>
        proof.taux >> proof.mu >> proof.t;
    if (is) {
        is >> proof.inner_product;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    return prove_impl(
        pp, &statement, witness.values, witness.randomness, nullptr, context);
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    return verify_impl(pp, &statement, proof, context);
}

DelayedProof prove_delayed(const PublicParameters& pp,
                           const ScalarVector& values,
                           const ScalarVector& randomness,
                           std::string_view context) {
    require(randomness.size() == pp.value_count,
            "aggregate-range randomness length mismatch");
    return prove_impl(
        pp, nullptr, values, pp.ring_ctx->get_zero(), &randomness, context);
}

bool verify_delayed(const PublicParameters& pp,
                    const DelayedProof& proof,
                    std::string_view context) {
    return verify_impl(pp, nullptr, proof, context, &proof.aggregate);
}

ScalarVector delayed_weights(const PublicParameters& pp,
                             const DelayedProof& proof,
                             std::string_view context) {
    require(valid_dimensions(pp),
            "aggregate-range parameter dimensions mismatch");

    // The powers of z determine V. Reconstruct z from A and S before including V in the transcript.
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << initial_transcript(pp, nullptr, context) << proof.a << proof.s;
    const ZnElement y = challenge(transcript.str(), *pp.ring_ctx);
    transcript << y;
    const ZnElement z = challenge(transcript.str(), *pp.ring_ctx);
    ScalarVector result = powers(pp.value_count, z);
    for (ZnElement& weight : result) {
        weight *= z * z;
    }
    return result;
}

Proof initialize_proof(const PublicParameters& pp) {
    const ECPoint point(pp.group_ctx);
    const ZnElement scalar(pp.ring_ctx);
    const std::vector<ECPoint> rounds(pp.rounds, point);
    return {point, point, point, point, scalar, scalar, scalar,
            {rounds, rounds, scalar, scalar}};
}

DelayedProof initialize_delayed_proof(const PublicParameters& pp) {
    return {initialize_proof(pp), ECPoint(pp.group_ctx)};
}

namespace detail {

ProverState prepare(const PublicParameters& pp, const ScalarVector& values, Proof& proof) {
    require(valid_dimensions(pp) && values.size() == pp.value_count,
            "aggregate-range preparation dimensions mismatch");
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();
    ProverState state{
        ScalarVector(pp.vector_length, zero),
        ScalarVector(pp.vector_length, -one),
        gen_random_znelement_vector(pp.ring_ctx, pp.vector_length),
        gen_random_znelement_vector(pp.ring_ctx, pp.vector_length),
        pp.ring_ctx->gen_random(),
        pp.ring_ctx->gen_random()
    };

    // Encode each value in little-endian order. 
    // The unused coordinates have (a_L, a_R) = (0, -1) and independent masks.
    for (std::size_t j = 0; j < pp.value_count; ++j) {
        for (std::size_t bit = 0; bit < pp.range_bits; ++bit) {
            const std::size_t index = j * pp.range_bits + bit;
            state.a_left[index] =
                BN_is_bit_set(values[j].value.bn_ptr, static_cast<int>(bit))
                    ? one
                    : zero;
            state.a_right[index] = state.a_left[index] - one;
        }
    }

    // A and S commit to the bit vectors and their masks before the parent derives any weights. 
    // Both commitments use h as their blinding base.
    proof.a = commit_vectors(pp.vector_g,
                             pp.vector_h,
                             pp.h,
                             state.a_left,
                             state.a_right,
                             state.alpha);
    proof.s = commit_vectors(
        pp.vector_g, pp.vector_h, pp.h, state.s_left, state.s_right, state.rho);
    return state;
}

Polynomial commit(const PublicParameters& pp,
                  ProverState&& state,
                  const ScalarVector& weights,
                  const ZnElement& y,
                  const ZnElement& z,
                  const ZnElement& factor,
                  Proof& proof) {
    const auto coefficients = bit_coefficients(pp, weights, factor);
    const auto y_power = powers(pp.vector_length, y);
    Polynomial poly{std::move(state.a_left), std::move(state.s_left),
                    std::move(state.a_right), std::move(state.s_right),
                    state.alpha, state.rho,
                    pp.ring_ctx->gen_random(), pp.ring_ctx->gen_random()};

    // The vector polynomials in Figure 3 have coordinates
    //
    //   l_i(X) = a_Li - z + s_Li*X,
    //   r_i(X) = y^i*(a_Ri + z + s_Ri*X) + d_i.
    //
    // The coefficients d_i account for the weighted binary decompositions.
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        poly.l0[i] -= z;
        poly.r0[i] = y_power[i] * (poly.r0[i] + z) + coefficients[i];
        poly.r1[i] *= y_power[i];
    }

    // The public aggregate and delta determine t(0). 
    // Commit to the linear and quadratic coefficients of t(X) = <l(X), r(X)>.
    proof.t1 = ec_point_msm(pp.g, poly.tau1, pp.h,
                            dot(poly.l1, poly.r0) + dot(poly.l0, poly.r1));
    proof.t2 = ec_point_msm(pp.g, poly.tau2, pp.h, dot(poly.l1, poly.r1));
    return poly;
}

void respond(const PublicParameters& pp,
             Polynomial&& polynomial,
             const ZnElement& aggregate_r,
             const ZnElement& y,
             const ZnElement& z,
             const ZnElement& x,
             Proof& proof,
             std::string_view context) {
    // Figure 5 supplies the blinding factor gamma after division by x_1^m.
    // Continue the parent transcript through the scalar responses and the embedded inner-product proof.
    const auto witness = evaluate(std::move(polynomial), x, z * z * aggregate_r, proof);
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << context << proof.taux << proof.mu << proof.t;
    const ZnElement e = challenge(transcript.str(), *pp.ring_ctx);
    proof.inner_product = inner_product::detail::prove_embedded(
        inner_parameters(pp), witness, powers(pp.vector_length, y.inv()), e, transcript.str());
}

bool verify_embedded(const PublicParameters& pp,
                     const std::vector<const ECPoint*>& aggregate_points,
                     const ScalarVector& aggregate_scalars,
                     const ScalarVector& weights,
                     const ZnElement& y,
                     const ZnElement& z,
                     const ZnElement& x,
                     const Proof& proof,
                     std::string_view context) {
    if (!valid_dimensions(pp) || weights.size() != pp.value_count ||
        aggregate_points.empty() ||
        aggregate_points.size() != aggregate_scalars.size() ||
        proof.inner_product.left.size() != pp.rounds ||
        proof.inner_product.right.size() != pp.rounds) {
        return false;
    }
    for (const ECPoint* point : aggregate_points) {
        if (!point || point->group_ctx != pp.group_ctx.get()) {
            return false;
        }
    }
    for (const ZnElement& weight : weights) {
        if (weight.value.is_zero()) {
            return false;
        }
    }
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << context;

    // The verification equation contains z^2*V. 
    // Apply the same z^2 to every bit coefficient in d.
    const ZnElement z_square = z * z;
    const ScalarVector coefficients = bit_coefficients(pp, weights, z_square);
    const ScalarVector y_power = powers(pp.vector_length, y);
    const ScalarVector inverse_y = powers(pp.vector_length, y.inv());
    ZnElement sum_y = zero;
    ZnElement sum_coefficients = zero;
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        sum_y += y_power[i];
        sum_coefficients += coefficients[i];
    }
    const ZnElement delta = (z - z_square) * sum_y - z * sum_coefficients;
    transcript << proof.taux << proof.mu << proof.t;
    const ZnElement e = challenge(transcript.str(), *pp.ring_ctx);

    // Reconstruct the folding challenges from the parent transcript and the L/R pairs. 
    // Reversing the s-vector gives the inverse coefficients for H.
    ScalarVector ip_x(pp.rounds, zero);
    ScalarVector ip_square(pp.rounds, zero);
    for (std::size_t round = 0; round < pp.rounds; ++round) {
        transcript << proof.inner_product.left[round]
                   << proof.inner_product.right[round];
        ip_x[round] = challenge(transcript.str(), *pp.ring_ctx);
        ip_square[round] = ip_x[round] * ip_x[round];
    }
    const ScalarVector ip_inverse = batch_invert(ip_x, pp.ring_ctx.get());
    const ScalarVector ip_s =
        compute_s(ip_square, ip_inverse, pp.ring_ctx.get(), pp.vector_length);
    // Both final scalars enter the transcript before the batching challenge.
    transcript << proof.inner_product.a << proof.inner_product.b;
    const ZnElement batch = challenge(transcript.str(), *pp.ring_ctx);

    // Include the parent's MSM for V directly in the batched verification equation.
    const std::size_t length = pp.vector_length;
    const std::size_t count = aggregate_points.size();
    std::vector<const ECPoint*> points(count + 2 * length + 2 * pp.rounds + 7,
                                       nullptr);
    ScalarVector scalars(points.size(), zero);
    std::size_t cursor = 0;

    // Multiply the polynomial equation
    //
    //   z^2*V + h*(delta - t) + x*T1 + x^2*T2 - g*taux = 0
    //
    // by the batching scalar. The inner-product equation contributes h*mu on the same base.
    for (std::size_t i = 0; i < count; ++i) {
        points[cursor] = aggregate_points[i];
        scalars[cursor++] = batch * z_square * aggregate_scalars[i];
    }
    points[cursor] = &pp.h;
    scalars[cursor++] = batch * (delta - proof.t) + proof.mu;
    points[cursor] = &proof.t1;
    scalars[cursor++] = batch * x;
    points[cursor] = &proof.t2;
    scalars[cursor++] = batch * x * x;

    // Subtract the public point of the inner-product argument. 
    // This changes the signs of the G and H coefficients in inner_statement().
    for (std::size_t i = 0; i < length; ++i) {
        points[cursor] = &pp.vector_g[i];
        scalars[cursor++] = ip_s[i] * proof.inner_product.a + z;
    }
    for (std::size_t i = 0; i < length; ++i) {
        points[cursor] = &pp.vector_h[i];
        scalars[cursor++] =
            inverse_y[i] * ip_s[length - 1 - i] * proof.inner_product.b - z -
            inverse_y[i] * coefficients[i];
    }
    points[cursor] = &proof.a;
    scalars[cursor++] = -one;
    points[cursor] = &proof.s;
    scalars[cursor++] = -x;
    points[cursor] = &pp.u;
    scalars[cursor++] =
        e * (proof.inner_product.a * proof.inner_product.b - proof.t);

    // The folded public point includes x_r^2*L_r + x_r^(-2)*R_r for round r.
    for (std::size_t round = 0; round < pp.rounds; ++round) {
        points[cursor] = &proof.inner_product.left[round];
        scalars[cursor++] = -ip_square[round];
        points[cursor] = &proof.inner_product.right[round];
        scalars[cursor++] = -ip_inverse[round] * ip_inverse[round];
    }
    const ZnElement generator_scalar = -batch * proof.taux;
    points[cursor] = &pp.g;
    scalars[cursor++] = generator_scalar;
    TAIHANG_ASSERT(cursor == points.size(), "embedded range MSM size mismatch");

    // The fixed-base MSM applies only when g is the curve generator.
    if (pp.g == pp.group_ctx->get_generator()) {
        points.pop_back();
        scalars.pop_back();
        return ec_point_msm_with_generator(generator_scalar, points, scalars)
            .is_at_infinity();
    }
    return ec_point_msm(points, scalars).is_at_infinity();
}

inner_product::Proof prove_scaled_inner_product(const inner_product::PublicParameters& pp,
                                                const inner_product::Statement& statement,
                                                const inner_product::Witness& witness,
                                                const std::vector<ZnElement>& h_factors,
                                                const ZnElement& u_factor,
                                                std::string_view context) {
    return inner_product::prove(scale_bases(pp, h_factors, u_factor), statement, witness, context);
}

bool verify_scaled_inner_product(const inner_product::PublicParameters& pp,
                                 const inner_product::Statement& statement,
                                 const inner_product::Proof& proof,
                                 const std::vector<ZnElement>& h_factors,
                                 const ZnElement& u_factor,
                                 std::string_view context) {
    return h_factors.size() == pp.vector_length && pp.h.size() == pp.vector_length &&
           inner_product::verify(scale_bases(pp, h_factors, u_factor), statement, proof, context);
}

} // namespace detail

} // namespace taihang::zkp::range_proofs::aggregate_range
