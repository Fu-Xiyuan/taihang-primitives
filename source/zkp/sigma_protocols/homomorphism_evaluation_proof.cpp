/****************************************************************************
 * @file      homomorphism_evaluation_proof.cpp
 * @brief     Compressed proof of homomorphism evaluation.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/homomorphism_evaluation_proof.hpp>

#include <istream>
#include <locale>
#include <ostream>
#include <sstream>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::homomorphism_evaluation {
namespace {

using multi_exponentiation::detail::commit_vector;
using multi_exponentiation::detail::nonzero_challenge;
using multi_exponentiation::detail::require;

namespace equality = taihang::zkp::nizk::multi_exponentiation_equality;

bool valid_dimensions(const PublicParameters& pp, const Statement& statement) {
    return pp.vector_length > 0 && (pp.vector_length & (pp.vector_length - 1)) == 0 &&
           pp.rounds < sizeof(std::size_t) * 8 &&
           (std::size_t{1} << pp.rounds) == pp.vector_length &&
           pp.vector_g.size() == pp.vector_length && statement.bases.size() == pp.vector_length;
}

std::string mask_context(const PublicParameters& pp,
                         const Statement& statement,
                         const Proof& proof,
                         std::string_view context) {
    std::ostringstream input;
    input.imbue(std::locale::classic());
    input << "taihang/homomorphism-evaluation/v1/" << pp.curve_id << '/'
          << pp.vector_length << '/' << context.size() << '/' << context
          << pp.u << statement.p << statement.q;
    for (const auto& base : statement.bases) {
        input << base;
    }
    input << proof.a_p << proof.a_q;
    return input.str();
}

} // namespace

PublicParameters setup(int curve_id, std::size_t vector_length) {
    const multi_exponentiation_equality::PublicParameters bases =
        multi_exponentiation_equality::setup(curve_id, vector_length);
    // Use a generator from the second, independently derived basis for u.
    return {curve_id, vector_length, bases.rounds, bases.group_ctx, bases.ring_ctx,
            bases.p[0], bases.g};
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& u,
                       const std::vector<ECPoint>& vector_g) {
    const multi_exponentiation_equality::PublicParameters bases =
        multi_exponentiation_equality::setup(group_ctx, ring_ctx, vector_g, vector_g);
    require(u.group_ctx == group_ctx.get() && !u.is_at_infinity(),
            "homomorphism-evaluation invalid blinding base");
    return {group_ctx->curve_id, vector_g.size(), bases.rounds, group_ctx, ring_ctx, u, vector_g};
}

bool Proof::operator==(const Proof& other) const {
    return a_p == other.a_p && a_q == other.a_q && f == other.f &&
           equality_proof == other.equality_proof;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.a_p << proof.a_q << proof.f << proof.equality_proof;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.a_p >> proof.a_q >> proof.f;
    if (is) {
        is >> proof.equality_proof;
    }
    return is;
}

Proof initialize_proof(const PublicParameters& pp) {
    return {ECPoint(pp.group_ctx), ECPoint(pp.group_ctx), ZnElement(pp.ring_ctx),
        {std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
         std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
         std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
         std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)), ZnElement(pp.ring_ctx)}};
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_dimensions(pp, statement),
            "homomorphism-evaluation dimensions mismatch");
    require(witness.a.size() == pp.vector_length,
            "homomorphism evaluation witness length mismatch");

    // Both commitments use the same alpha. Only the vector commitment has a blinding factor beta.
    const std::vector<ZnElement> alpha = gen_random_znelement_vector(pp.ring_ctx, pp.vector_length);
    const ZnElement beta = pp.ring_ctx->gen_random();
    Proof proof = initialize_proof(pp);
    proof.a_p = commit_vector(pp.vector_g, pp.u, alpha, beta);
    proof.a_q = ec_point_msm(statement.bases, alpha);
    const auto input = mask_context(pp, statement, proof, context);
    const auto e = nonzero_challenge(input, *pp.ring_ctx);
    proof.f = beta + e * witness.r;

    // The equality argument compresses the response z = alpha + e*a.
    std::vector<ZnElement> response(pp.vector_length, pp.ring_ctx->get_zero());
    for (std::size_t i = 0; i < response.size(); ++i) {
        response[i] = alpha[i] + e * witness.a[i];
    }

    // For f = beta + e*r, the two multi-exponentiation relations are
    //
    //   <B, z> = A_Q + e*Q,
    //   <G, z> = A_P + e*P - u*f.
    const equality::PublicParameters eq = equality::setup(pp.group_ctx, pp.ring_ctx,
                                                          statement.bases, pp.vector_g);
    const equality::Statement target{
        ec_point_msm(proof.a_q, pp.ring_ctx->get_one(), statement.q, e),
        ec_point_msm({statement.p, proof.a_p, pp.u},
                     {e, pp.ring_ctx->get_one(), -proof.f})
    };
    proof.equality_proof = equality::prove(eq, target, {std::move(response)}, input);
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_dimensions(pp, statement) ||
        proof.equality_proof.left_g.size() != pp.rounds ||
        proof.equality_proof.right_g.size() != pp.rounds ||
        proof.equality_proof.left_p.size() != pp.rounds ||
        proof.equality_proof.right_p.size() != pp.rounds) {
        return false;
    }

    // The verifier obtains both public points from P, Q, 
    // the first-round commitments, and the blinding response f.
    const auto input = mask_context(pp, statement, proof, context);
    const auto e = nonzero_challenge(input, *pp.ring_ctx);
    const equality::PublicParameters eq = equality::setup(pp.group_ctx, pp.ring_ctx,
                                                          statement.bases, pp.vector_g);
    const equality::Statement target{
        ec_point_msm(proof.a_q, pp.ring_ctx->get_one(), statement.q, e),
        ec_point_msm({statement.p, proof.a_p, pp.u},
                     {e, pp.ring_ctx->get_one(), -proof.f})
    };
    return equality::verify(eq, target, proof.equality_proof, input);
}

} // namespace taihang::zkp::nizk::homomorphism_evaluation
