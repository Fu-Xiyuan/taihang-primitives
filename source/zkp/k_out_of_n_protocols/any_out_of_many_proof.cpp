/****************************************************************************
 * @file      any_out_of_many_proof.cpp
 * @brief     ZGSX23 any-out-of-many proof of openings to zero.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/any_out_of_many_proof.hpp>

#include <openssl/obj_mac.h>

#include <istream>
#include <locale>
#include <ostream>
#include <sstream>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::any_out_of_many {
namespace {

using nizk::multi_exponentiation::detail::commit_vector;
using nizk::multi_exponentiation::detail::commit_vectors;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::dot;
using nizk::multi_exponentiation::detail::folding_rounds;
using nizk::multi_exponentiation::detail::nonzero_challenge;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

namespace inner = taihang::zkp::range_proofs::inner_product;
using ScalarVector = std::vector<ZnElement>;

bool valid_dimensions(const PublicParameters& pp, const Statement& statement) {
    return taihang::arithmetic::is_pow2(pp.statement_count) &&
           pp.vector_g.size() == pp.statement_count &&
           pp.vector_h.size() == pp.statement_count &&
           statement.commitments.size() == pp.statement_count &&
           statement.count <= pp.statement_count;
}

inner::PublicParameters inner_parameters(const PublicParameters& pp,
                                         const Statement& statement,
                                         const ScalarVector& inverse_y,
                                         const ZnElement& e) {
    // Set G'_i = y^(-i)*G_i + C_i. 
    // The first term cancels the factor y^i in l_i(x). 
    // The second contributes sum_i l_i(x)*C_i to the inner-product statement. 
    // The scalar e multiplies the inner-product base u.
    std::vector<ECPoint> g(pp.statement_count,
                           ECPoint(pp.group_ctx));
    for (std::size_t i = 0; i < pp.statement_count; ++i) {
        g[i] = ec_point_msm(pp.vector_g[i],
                            inverse_y[i],
                            statement.commitments[i],
                            pp.ring_ctx->get_one());
    }
    return {pp.group_ctx->curve_id, pp.statement_count, folding_rounds(pp.statement_count),
            pp.group_ctx, pp.ring_ctx, std::move(g), pp.vector_h, pp.u * e};
}

void append_first(std::ostream& out,
                  const PublicParameters& pp,
                  const Statement& statement,
                  const Proof& proof,
                  std::string_view context) {
    out << "taihang/any-out-of-many/v1/" << pp.group_ctx->curve_id << '/'
        << pp.statement_count << '/' << statement.count << '/'
        << context.size() << '/' << context << pp.g << pp.h << pp.u;
    for (const auto& commitment : statement.commitments) {
        out << commitment;
    }
    out << proof.a << proof.s;
}

} // namespace

PublicParameters setup(int curve_id, std::size_t statement_count) {
    auto group = std::make_shared<ECGroup>(curve_id);
    auto ring = std::make_shared<Zn>(group->order);
    return setup(group, ring, group->get_generator(),
                 derive_generator("taihang/any-out-of-many/base-h", *group), statement_count);
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count) {
    require(group_ctx && ring_ctx && group_ctx->order == ring_ctx->modulus &&
                g.group_ctx == group_ctx.get() && h.group_ctx == group_ctx.get() &&
                !g.is_at_infinity() && !h.is_at_infinity() && g != h &&
                taihang::arithmetic::is_pow2(statement_count),
            "invalid any-out-of-many parameters");
    PublicParameters pp{group_ctx, ring_ctx, g, h, statement_count,
                        derive_generator("taihang/any-out-of-many/u", *group_ctx), {}, {}};
    pp.vector_g.reserve(statement_count);
    pp.vector_h.reserve(statement_count);
    for (std::size_t i = 0; i < statement_count; ++i) {
        pp.vector_g.push_back(derive_generator(
            "taihang/any-out-of-many/vector-g/" + std::to_string(i), *group_ctx));
        pp.vector_h.push_back(derive_generator(
            "taihang/any-out-of-many/vector-h/" + std::to_string(i), *group_ctx));
    }
    return pp;
}

bool Proof::operator==(const Proof& other) const {
    return a == other.a && s == other.s && t1 == other.t1 && t2 == other.t2 &&
           e == other.e && taux == other.taux && mu == other.mu &&
           t == other.t && f_s == other.f_s &&
           inner_product == other.inner_product;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.a << proof.s << proof.t1 << proof.t2 << proof.e
              << proof.taux << proof.mu << proof.t << proof.f_s
              << proof.inner_product;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.a >> proof.s >> proof.t1 >> proof.t2 >> proof.e >> proof.taux >>
        proof.mu >> proof.t >> proof.f_s;
    if (is) {
        is >> proof.inner_product;
    }
    return is;
}

Proof initialize_proof(const PublicParameters& pp) {
    const std::shared_ptr<ECGroup> group = pp.group_ctx;
    const std::shared_ptr<Zn> ring = pp.ring_ctx;
    return {
        ECPoint(group),
        ECPoint(group),
        ECPoint(group),
        ECPoint(group),
        ECPoint(group),
        ZnElement(ring),
        ZnElement(ring),
        ZnElement(ring),
        ZnElement(ring),
        {std::vector<ECPoint>(folding_rounds(pp.statement_count), ECPoint(group)),
         std::vector<ECPoint>(folding_rounds(pp.statement_count), ECPoint(group)),
         ZnElement(ring), ZnElement(ring)}
    };
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_dimensions(pp, statement) &&
            witness.bits.size() == pp.statement_count,
            "any-out-of-many dimensions mismatch");
    const std::size_t n = pp.statement_count;
    const std::shared_ptr<Zn> ring = pp.ring_ctx;
    const ZnElement one = ring->get_one();

    // Commit to b and b - 1^n in A and to their random masks in S. 
    // The challenges y and z depend on both commitments.
    const ZnElement alpha = ring->gen_random();
    const ZnElement beta = ring->gen_random();
    const ScalarVector s_left = gen_random_znelement_vector(ring, n);
    const ScalarVector s_right = gen_random_znelement_vector(ring, n);
    ScalarVector a_right(n, ring->get_zero());
    for (std::size_t i = 0; i < n; ++i) {
        a_right[i] = witness.bits[i] - one;
    }
    Proof proof = initialize_proof(pp);
    proof.a = commit_vectors(
        pp.vector_g, pp.vector_h, pp.u, witness.bits, a_right, alpha);
    proof.s =
        commit_vectors(pp.vector_g, pp.vector_h, pp.u, s_left, s_right, beta);
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    append_first(transcript, pp, statement, proof, context);
    const ZnElement y = nonzero_challenge(transcript.str(), *ring);
    transcript << y;
    const ZnElement z = nonzero_challenge(transcript.str(), *ring);
    const ScalarVector y_power = powers(n, y);
    const ScalarVector inverse_y = powers(n, y.inv());

    // The vector polynomials are
    //
    //   l_i(X) = y^i * (b_i - z + s_Li*X),
    //   r_i(X) = b_i - 1 + z + z^2*y^(-i) + s_Ri*X.
    //
    // The inverse power of y makes the coefficient of each bit 
    // in the weight constraint independent of i.
    ScalarVector l0(n, ring->get_zero());
    ScalarVector l1(n, ring->get_zero());
    ScalarVector r0(n, ring->get_zero());
    for (std::size_t i = 0; i < n; ++i) {
        l0[i] = y_power[i] * (witness.bits[i] - z);
        l1[i] = y_power[i] * s_left[i];
        r0[i] = a_right[i] + z + z * z * inverse_y[i];
    }

    // The bit constraints and sum_i b_i = k determine t(0). 
    // Only the linear and quadratic coefficients of t(X) = <l(X), r(X)> require commitments.
    const ZnElement t1 = dot(l1, r0) + dot(l0, s_right);
    const ZnElement t2 = dot(l1, s_right);
    const ZnElement tau1 = ring->gen_random();
    const ZnElement tau2 = ring->gen_random();
    proof.t1 = ec_point_msm(pp.g, t1, pp.h, tau1);
    proof.t2 = ec_point_msm(pp.g, t2, pp.h, tau2);

    // The commitment E = sum_i l_{1,i}*C_i - g*r_s precedes x. 
    // The term -x*g*r_s cancels the corresponding term in g*f_s.
    const ZnElement r_s = ring->gen_random();
    proof.e = commit_vector(statement.commitments, pp.g, l1, -r_s);
    transcript << z << proof.t1 << proof.t2 << proof.e;
    const ZnElement x = nonzero_challenge(transcript.str(), *ring);
    ScalarVector l(n, ring->get_zero());
    ScalarVector r(n, ring->get_zero());
    for (std::size_t i = 0; i < n; ++i) {
        l[i] = l0[i] + l1[i] * x;
        r[i] = r0[i] + s_right[i] * x;
    }
    proof.t = dot(l, r);
    proof.taux = tau1 * x + tau2 * x * x;
    proof.mu = alpha + beta * x;

    // For each i with b_i = 1, use the next opening in the witness. 
    // Its coefficient y^i depends on the index of the public commitment, giving
    //   f_s = x*r_s + sum_{i in S} y^i*r_i.
    proof.f_s = r_s * x;
    std::size_t selected = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (witness.bits[i] == one) {
            require(selected < witness.randomness.size(),
                    "any-out-of-many randomness length mismatch");
            proof.f_s += witness.randomness[selected++] * y_power[i];
        }
    }
    require(selected == witness.randomness.size(),
            "any-out-of-many randomness length mismatch");

    // Bind all scalar responses before deriving the inner-product base e*u.
    transcript << x << proof.taux << proof.mu << proof.t << proof.f_s;
    const ZnElement e = nonzero_challenge(transcript.str(), *ring);
    const inner::PublicParameters ip =
        inner_parameters(pp, statement, inverse_y, e);
    const ECPoint p = commit_vectors(ip.g, ip.h, ip.u, l, r, proof.t);
    proof.inner_product = inner::prove(ip, {p}, {l, r}, transcript.str());
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_dimensions(pp, statement) ||
        proof.inner_product.left.size() !=
            folding_rounds(pp.statement_count) ||
        proof.inner_product.right.size() !=
            folding_rounds(pp.statement_count)) {
        return false;
    }
    const std::shared_ptr<Zn> ring = pp.ring_ctx;
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    append_first(transcript, pp, statement, proof, context);
    const ZnElement y = nonzero_challenge(transcript.str(), *ring);
    transcript << y;
    const ZnElement z = nonzero_challenge(transcript.str(), *ring);
    transcript << z << proof.t1 << proof.t2 << proof.e;
    const ZnElement x = nonzero_challenge(transcript.str(), *ring);
    transcript << x << proof.taux << proof.mu << proof.t << proof.f_s;
    const ZnElement e = nonzero_challenge(transcript.str(), *ring);
    const ScalarVector y_power = powers(pp.statement_count, y);
    const ScalarVector inverse_y = powers(pp.statement_count, y.inv());
    ZnElement sum_y = ring->get_zero();
    for (const ZnElement& power : y_power) {
        sum_y += power;
    }
    const ZnElement n(ring, BigInt(uint64_t{pp.statement_count}));
    const ZnElement count(ring, BigInt(uint64_t{statement.count}));

    // The constant coefficient is
    //
    //   t(0) = (z - z^2)*sum_i y^i + z^2*k - n*z^3.
    //
    // The verifier checks g*(t - t(0)) + h*taux = x*T1 + x^2*T2.
    const ZnElement delta = (z - z * z) * sum_y - z * z * z * n;
    if (!ec_point_msm({pp.g, pp.h, proof.t1, proof.t2},
                      {proof.t - delta - z * z * count, proof.taux, -x, -x * x})
             .is_at_infinity()) {
        return false;
    }
    const inner::PublicParameters ip =
        inner_parameters(pp, statement, inverse_y, e);
    const std::size_t length = pp.statement_count;

    // Begin with A + x*S - u*mu and include the public shifts in l(x) and r(x).
    // The C_i terms in the modified generator basis contribute
    //
    //   sum_i l_i(x)*C_i = x*E + g*f_s - z*sum_i y^i*C_i.
    //
    // Adding e*u*t gives the public point of the inner-product argument.
    std::vector<const ECPoint*> points(3 * length + 6, nullptr);
    ScalarVector scalars(points.size(), ring->get_zero());
    for (std::size_t i = 0; i < length; ++i) {
        points[i] = &pp.vector_g[i];
        scalars[i] = -z;
        points[length + i] = &pp.vector_h[i];
        scalars[length + i] = z + z * z * inverse_y[i];
        points[2 * length + i] = &statement.commitments[i];
        scalars[2 * length + i] = -z * y_power[i];
    }
    points[3 * length] = &proof.a;
    scalars[3 * length] = ring->get_one();
    points[3 * length + 1] = &proof.s;
    scalars[3 * length + 1] = x;
    points[3 * length + 2] = &pp.g;
    scalars[3 * length + 2] = proof.f_s;
    points[3 * length + 3] = &pp.u;
    scalars[3 * length + 3] = -proof.mu;
    points[3 * length + 4] = &proof.e;
    scalars[3 * length + 4] = x;
    points[3 * length + 5] = &ip.u;
    scalars[3 * length + 5] = proof.t;
    const ECPoint p = ec_point_msm(points, scalars);
    return inner::verify(ip, {p}, proof.inner_product, transcript.str());
}

} // namespace taihang::zkp::koon::any_out_of_many
