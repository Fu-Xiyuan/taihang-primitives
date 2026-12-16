/****************************************************************************
 * @file      logarithmic_binary_vector_proof.cpp
 * @brief     Logarithmic-size proof for vector commitments to bits.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/logarithmic_binary_vector_proof.hpp>

#include <cstdint>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::logarithmic_binary_vector {
namespace {

using multi_exponentiation::detail::commit_vectors;
using multi_exponentiation::detail::derive_generator;
using multi_exponentiation::detail::dot;
using multi_exponentiation::detail::folding_rounds;
using multi_exponentiation::detail::nonzero_challenge;
using multi_exponentiation::detail::powers;
using multi_exponentiation::detail::require;

using detail::Relation;

using taihang::arithmetic::is_pow2;
using ScalarVector = std::vector<ZnElement>;
namespace inner_product = taihang::zkp::range_proofs::inner_product;
namespace aggregate = range_proofs::aggregate_range::detail;

bool valid_dimensions(const PublicParameters& pp) {
    return is_pow2(pp.vector_length) &&
           pp.vector_length <= (std::numeric_limits<std::size_t>::max() - 3) / 2 &&
           pp.vector_g.size() == pp.vector_length &&
           pp.vector_h.size() == pp.vector_length &&
           pp.rounds == folding_rounds(pp.vector_length);
}

// Include the generator bases and the public commitment in the Fiat-Shamir input. 
// The proof with a prescribed weight also binds k, including k = 0.
std::ostringstream initial_transcript(const PublicParameters& pp,
                                      const Relation& statement,
                                      const ECPoint& a,
                                      std::string_view context) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "taihang/binary-vector/v1/" << pp.curve_id << '/' << pp.vector_length << '/';
    if (statement.weight) {
        out << "weight/" << *statement.weight << '/';
    } else {
        out << "binary/";
    }
    out << context.size() << '/' << context << pp.g << pp.h << pp.u << pp.inner_product_u;
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        out << pp.vector_g[i] << pp.vector_h[i];
    }
    out << statement.p << a;
    return out;
}

/**
 * Remove the blinding factor of P + x*A and account for the public terms of l(x) and r(x).
 */
ECPoint unblinded_commitment(const PublicParameters& pp,
                             const Relation& statement,
                             const Proof& proof,
                             const ZnElement& x,
                             const ZnElement& z,
                             const ScalarVector& y_inverse_power) {
    const std::size_t length = pp.vector_length;
    const ZnElement weight_term = statement.weight ? z * z : pp.ring_ctx->get_zero();

    // The inner-product basis is H'_i = H_i*y^(-i). 
    // In the original basis the shifts are -z on G_i and z on H_i, 
    // with an additional z^2*y^(-i) on H_i for a prescribed weight.
    std::vector<const ECPoint*> points(2 * length + 3, nullptr);
    ScalarVector scalars(2 * length + 3, pp.ring_ctx->get_zero());
    for (std::size_t i = 0; i < length; ++i) {
        points[i] = &pp.vector_g[i];
        scalars[i] = -z;
        points[length + i] = &pp.vector_h[i];
        scalars[length + i] = z + weight_term * y_inverse_power[i];
    }
    points[2 * length] = &statement.p;
    scalars[2 * length] = pp.ring_ctx->get_one();
    points[2 * length + 1] = &proof.a;
    scalars[2 * length + 1] = x;
    points[2 * length + 2] = &pp.u;
    scalars[2 * length + 2] = -proof.mu;
    return ec_point_msm(points, scalars);
}

/** Construct the public parameters of the inner-product argument. */
inner_product::PublicParameters make_inner_product_parameters(
    const PublicParameters& pp) {
    inner_product::PublicParameters ip_pp;
    ip_pp.curve_id = pp.curve_id;
    ip_pp.vector_length = pp.vector_length;
    ip_pp.rounds = pp.rounds;
    ip_pp.group_ctx = pp.group_ctx;
    ip_pp.ring_ctx = pp.ring_ctx;
    ip_pp.g = pp.vector_g;
    ip_pp.h = pp.vector_h;
    ip_pp.u = pp.inner_product_u;
    return ip_pp;
}

} // namespace

PublicParameters setup(int curve_id, std::size_t vector_length) {
    return detail::setup(curve_id, vector_length, "taihang/logarithmic-binary-vector");
}

PublicParameters detail::setup(int curve_id, std::size_t vector_length, const std::string& domain) {
    require(is_pow2(vector_length) &&
            vector_length <= (std::numeric_limits<std::size_t>::max() - 3) / 2,
            "binary-vector length must be a positive power of two");

    PublicParameters pp;
    pp.curve_id = curve_id;
    pp.vector_length = vector_length;
    pp.rounds = folding_rounds(vector_length);
    pp.group_ctx = std::make_shared<ECGroup>(curve_id);
    pp.ring_ctx = std::make_shared<Zn>(pp.group_ctx->order);
    pp.g = pp.group_ctx->get_generator();
    pp.h = derive_generator(domain + "/base-h", *pp.group_ctx);
    pp.u = derive_generator(domain + "/base-u", *pp.group_ctx);
    pp.inner_product_u = derive_generator(
        domain + "/inner-product-u", *pp.group_ctx);
    pp.vector_g = std::vector<ECPoint>(vector_length, ECPoint(pp.group_ctx));
    pp.vector_h = std::vector<ECPoint>(vector_length, ECPoint(pp.group_ctx));
    for (std::size_t i = 0; i < vector_length; ++i) {
        pp.vector_g[i] = derive_generator(
            domain + "/vector-g/" + std::to_string(i),
            *pp.group_ctx);
        pp.vector_h[i] = derive_generator(
            domain + "/vector-h/" + std::to_string(i),
            *pp.group_ctx);
    }
    return pp;
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       const ECPoint& u,
                       const ECPoint& inner_product_u,
                       const std::vector<ECPoint>& vector_g,
                       const std::vector<ECPoint>& vector_h) {
    require(group_ctx != nullptr && ring_ctx != nullptr,
            "binary-vector contexts cannot be null");
    require(ring_ctx->modulus == group_ctx->order,
            "binary-vector scalar modulus mismatch");
    for (const ECPoint* base :
         {&g, &h, &u, &inner_product_u}) {
        require(base->group_ctx == group_ctx.get(),
                "binary-vector base context mismatch");
        require(!base->is_at_infinity(),
                "binary-vector bases cannot be identities");
    }
    for (const std::vector<ECPoint>* generators : {&vector_g, &vector_h}) {
        for (const ECPoint& generator : *generators) {
            require(generator.group_ctx == group_ctx.get(),
                    "binary-vector generator context mismatch");
            require(!generator.is_at_infinity(),
                    "binary-vector generators cannot be identities");
        }
    }

    PublicParameters pp;
    pp.curve_id = group_ctx->curve_id;
    pp.vector_length = vector_g.size();
    pp.rounds = folding_rounds(pp.vector_length);
    pp.group_ctx = group_ctx;
    pp.ring_ctx = ring_ctx;
    pp.g = g;
    pp.h = h;
    pp.u = u;
    pp.inner_product_u = inner_product_u;
    pp.vector_g = vector_g;
    pp.vector_h = vector_h;
    require(valid_dimensions(pp), "binary-vector parameter dimensions mismatch");
    return pp;
}

Proof initialize_proof(const PublicParameters& pp) {
    return {ECPoint(pp.group_ctx), ECPoint(pp.group_ctx), ECPoint(pp.group_ctx),
            ZnElement(pp.ring_ctx), ZnElement(pp.ring_ctx), ZnElement(pp.ring_ctx),
            {std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             ZnElement(pp.ring_ctx), ZnElement(pp.ring_ctx)}};
}

bool Proof::operator==(const Proof& other) const {
    return a == other.a && t1 == other.t1 && t2 == other.t2 &&
           t == other.t && tau == other.tau && mu == other.mu &&
           inner_product == other.inner_product;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.a << proof.t1 << proof.t2 << proof.t << proof.tau
              << proof.mu << proof.inner_product;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.a >> proof.t1 >> proof.t2 >> proof.t >> proof.tau >> proof.mu;
    if (is) {
        is >> proof.inner_product;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    return detail::prove(pp, {statement.p, std::nullopt}, witness, context);
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    return detail::verify(pp, {statement.p, std::nullopt}, proof, context);
}

namespace detail {

Proof prove(const PublicParameters& pp,
            const Relation& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_dimensions(pp), "binary-vector parameter dimensions mismatch");
    require(witness.a.size() == pp.vector_length &&
            witness.b.size() == pp.vector_length,
            "binary-vector witness length mismatch");

    require(!statement.weight || *statement.weight <= pp.vector_length,
            "binary-vector weight out of range");
    const std::size_t length = pp.vector_length;
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();

    // A commits to independent random vectors alpha and beta. 
    // Both P and A enter the transcript before the challenges y and z.
    const ScalarVector alpha = gen_random_znelement_vector(pp.ring_ctx, length);
    const ScalarVector beta = gen_random_znelement_vector(pp.ring_ctx, length);
    const ZnElement rho = pp.ring_ctx->gen_random();
    Proof proof{
        commit_vectors(pp.vector_g, pp.vector_h, pp.u, alpha, beta, rho),
        ECPoint(pp.group_ctx),
        ECPoint(pp.group_ctx),
        ZnElement(pp.ring_ctx),
        ZnElement(pp.ring_ctx),
        ZnElement(pp.ring_ctx),
        {}
    };

    auto transcript = initial_transcript(pp, statement, proof.a, context);
    const ZnElement y = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    transcript << y;
    const ZnElement z = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector y_power = powers(length, y);
    const ScalarVector y_inverse_power = powers(length, y.inv());

    // Equation (4) uses r(X) = y^n o (b + z*1 + beta*X). 
    // Adding z^2*1 to r(X) introduces the weight constraint in the constant term.
    const ZnElement weight_term = statement.weight ? z * z : zero;
    ScalarVector l0(length, zero);
    ScalarVector r0(length, zero);
    ScalarVector r1(length, zero);
    for (std::size_t i = 0; i < length; ++i) {
        l0[i] = witness.a[i] - z;
        r0[i] = y_power[i] * (witness.b[i] + z) + weight_term;
        r1[i] = y_power[i] * beta[i];
    }

    // Since l(X) = l_0 + alpha*X and r(X) = r_0 + r_1*X, 
    // the two nonconstant coefficients are <alpha,r_0> + <l_0,r_1> and <alpha,r_1>.
    const ZnElement t1 = dot(alpha, r0) + dot(l0, r1);
    const ZnElement t2 = dot(alpha, r1);
    const ZnElement tau1 = pp.ring_ctx->gen_random();
    const ZnElement tau2 = pp.ring_ctx->gen_random();
    proof.t1 = ec_point_msm(pp.g, t1, pp.h, tau1);
    proof.t2 = ec_point_msm(pp.g, t2, pp.h, tau2);

    // Hash T1 and T2 before evaluating l(X) and r(X) at x.
    transcript << proof.t1 << proof.t2;
    const ZnElement x = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    ScalarVector l_x(length, zero);
    ScalarVector r_x(length, zero);
    for (std::size_t i = 0; i < length; ++i) {
        l_x[i] = l0[i] + alpha[i] * x;
        r_x[i] = r0[i] + r1[i] * x;
    }
    proof.t = dot(l_x, r_x);
    proof.tau = tau1 * x + tau2 * x * x;
    proof.mu = witness.r + rho * x;

    // Bind the unblinded commitment and t(x) before deriving the factor e for the inner-product generator.
    const ECPoint p = unblinded_commitment(pp, statement, proof, x, z, y_inverse_power);
    transcript << p << proof.t;
    const ZnElement e = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const inner_product::PublicParameters ip_pp =
        make_inner_product_parameters(pp);
    const inner_product::Statement ip_statement{ec_point_msm(
        p, one, ip_pp.u, e * proof.t)};

    // Scaling H_i by y^(-i) cancels the factor y^i in r_i(x). 
    // The generator e*u_ip carries the claimed inner product t(x).
    proof.inner_product = aggregate::prove_scaled_inner_product(
        ip_pp,
        ip_statement,
        {std::move(l_x), std::move(r_x)},
        y_inverse_power,
        e,
        transcript.str());
    return proof;
}

bool verify(const PublicParameters& pp,
            const Relation& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_dimensions(pp) || (statement.weight && *statement.weight > pp.vector_length) ||
        proof.inner_product.left.size() != pp.rounds ||
        proof.inner_product.right.size() != pp.rounds) {
        return false;
    }
    const ZnElement one = pp.ring_ctx->get_one();
    auto transcript = initial_transcript(pp, statement, proof.a, context);
    const ZnElement y = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    transcript << y;
    const ZnElement z = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector y_power = powers(pp.vector_length, y);
    const ScalarVector y_inverse_power = powers(pp.vector_length, y.inv());
    ZnElement sum_y = pp.ring_ctx->get_zero();
    for (const ZnElement& value : y_power) {
        sum_y += value;
    }

    // Equation (4) gives delta(y,z) = (z - z^2) * sum_i y^i.
    transcript << proof.t1 << proof.t2;
    const ZnElement x = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    ZnElement delta = (z - z * z) * sum_y;

    // If a contains exactly k ones, the additional term is
    //   z^2 * sum_i (a_i - z) = z^2 * (k - n*z).
    if (statement.weight) {
        const ZnElement weight(pp.ring_ctx, BigInt(std::uint64_t{*statement.weight}));
        const ZnElement length(pp.ring_ctx, BigInt(std::uint64_t{pp.vector_length}));
        delta += z * z * (weight - z * length);
    }

    // The commitments to t_1 and t_2 must satisfy
    //   g*(t - delta) + h*tau = x*T1 + x^2*T2.
    if (!ec_point_msm({pp.g, pp.h, proof.t1, proof.t2},
                      {proof.t - delta, proof.tau, -x, -x * x})
             .is_at_infinity()) {
        return false;
    }

    // Reconstruct the commitment to l(x) and r(x) from the public inputs. 
    // The inner-product argument checks <l(x), r(x)> = t.
    const ECPoint p = unblinded_commitment(pp, statement, proof, x, z, y_inverse_power);
    transcript << p << proof.t;
    const ZnElement e = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const inner_product::PublicParameters ip_pp =
        make_inner_product_parameters(pp);
    const inner_product::Statement ip_statement{ec_point_msm(
        p, one, ip_pp.u, e * proof.t)};
    return aggregate::verify_scaled_inner_product(
        ip_pp, ip_statement, proof.inner_product, y_inverse_power, e, transcript.str());
}

} // namespace detail
} // namespace taihang::zkp::nizk::logarithmic_binary_vector
