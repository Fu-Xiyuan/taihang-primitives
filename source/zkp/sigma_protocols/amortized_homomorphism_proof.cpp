/****************************************************************************
 * @file      amortized_homomorphism_proof.cpp
 * @brief     Amortized proof of homomorphism evaluation.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/amortized_homomorphism_proof.hpp>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::amortized_homomorphism {
namespace {

using multi_exponentiation::detail::derive_generator;
using multi_exponentiation::detail::folding_rounds;
using multi_exponentiation::detail::nonzero_challenge;
using multi_exponentiation::detail::powers;
using multi_exponentiation::detail::require;

using taihang::arithmetic::is_pow2;
using ScalarVector = std::vector<ZnElement>;

bool valid_dimensions(const PublicParameters& pp) {
    return is_pow2(pp.statement_count) &&
           pp.statement_count <= std::numeric_limits<std::size_t>::max() / 2 &&
           pp.threshold > 0 && pp.threshold <= pp.statement_count &&
           pp.vector_length == 2 * pp.statement_count &&
           pp.vector_g.size() == pp.vector_length &&
           pp.rounds == folding_rounds(pp.vector_length);
}

/** The batching challenge depends on P and all n public points. */
std::ostringstream initial_transcript(const PublicParameters& pp,
                                      const Statement& statement,
                                      std::string_view context) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "taihang/amortized-homomorphism/v1/" << pp.curve_id << '/'
        << pp.statement_count << '/' << pp.threshold << '/'
        << context.size() << '/' << context << pp.g << pp.u;
    for (const auto& generator : pp.vector_g) {
        out << generator;
    }
    out << statement.p;
    for (const auto& point : statement.c) {
        out << point;
    }
    return out;
}

/** Combine the equations c_j*q(j) = g*b_j with coefficients rho^(j-1). */
std::vector<ECPoint> batched_bases(const PublicParameters& pp,
                                   const Statement& statement,
                                   const ScalarVector& rho_power) {
    const std::size_t n = pp.statement_count;
    const std::size_t degree = n - pp.threshold;
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();

    // The first n-k bases correspond to the nonconstant coefficients of q. 
    // The following n bases correspond to b_1, ..., b_n. 
    // The remaining k bases are the identity.
    std::vector<ECPoint> bases(pp.vector_length, pp.group_ctx->get_infinity());
    ScalarVector evaluation_power(n, one);
    ScalarVector coefficients(n, zero);
    ScalarVector indices(n, zero);
    for (std::size_t j = 0; j < n; ++j) {
        indices[j] = ZnElement(pp.ring_ctx, BigInt(uint64_t{j + 1}));
    }

    // The paper numbers the evaluation points from 1. 
    // For the coefficient of X^(i+1), point c[j] therefore has weight rho^j * (j+1)^(i+1).
    for (std::size_t i = 0; i < degree; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            evaluation_power[j] *= indices[j];
            coefficients[j] = rho_power[j] * evaluation_power[j];
        }
        for (std::size_t j = 0; j < n; ++j) {
            bases[i] = bases[i] + statement.c[j] * coefficients[j];
        }
    }

    // Moving g*b_j to the left gives the coefficient -rho^(j-1)*g. 
    // The constant coefficient of q contributes -sum_j rho^(j-1)*c_j on the right.
    for (std::size_t j = 0; j < n; ++j) {
        bases[degree + j] = pp.g * (-rho_power[j]);
    }
    return bases;
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold) {
    require(is_pow2(statement_count) &&
            statement_count <= std::numeric_limits<std::size_t>::max() / 2,
            "amortized-homomorphism count must be a positive power of two");
    require(threshold > 0 && threshold <= statement_count,
            "amortized-homomorphism threshold out of range");

    PublicParameters pp;
    pp.curve_id = curve_id;
    pp.statement_count = statement_count;
    pp.threshold = threshold;
    pp.vector_length = 2 * statement_count;
    pp.rounds = folding_rounds(pp.vector_length);
    pp.group_ctx = std::make_shared<ECGroup>(curve_id);
    pp.ring_ctx = std::make_shared<Zn>(pp.group_ctx->order);
    pp.g = pp.group_ctx->get_generator();
    pp.u = derive_generator("taihang/amortized-homomorphism/base-u", *pp.group_ctx);
    pp.vector_g = std::vector<ECPoint>(pp.vector_length,
                                      pp.group_ctx->get_infinity());
    for (std::size_t i = 0; i < pp.vector_length - threshold; ++i) {
        pp.vector_g[i] = derive_generator(
            "taihang/amortized-homomorphism/vector-g/" + std::to_string(i),
            *pp.group_ctx);
    }
    return pp;
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t statement_count,
                       std::size_t threshold,
                       const ECPoint& g,
                       const ECPoint& u,
                       const std::vector<ECPoint>& vector_g) {
    require(group_ctx != nullptr && ring_ctx != nullptr,
            "amortized-homomorphism contexts cannot be null");
    require(ring_ctx->modulus == group_ctx->order,
            "amortized-homomorphism scalar modulus mismatch");
    require(g.group_ctx == group_ctx.get() && u.group_ctx == group_ctx.get(),
            "amortized-homomorphism base context mismatch");
    require(!g.is_at_infinity() && !u.is_at_infinity(),
            "amortized-homomorphism bases cannot be identities");
    for (const ECPoint& generator : vector_g) {
        require(generator.group_ctx == group_ctx.get(),
                "amortized-homomorphism generator context mismatch");
    }

    PublicParameters pp;
    pp.curve_id = group_ctx->curve_id;
    pp.statement_count = statement_count;
    pp.threshold = threshold;
    pp.vector_length = vector_g.size();
    pp.rounds = folding_rounds(pp.vector_length);
    pp.group_ctx = group_ctx;
    pp.ring_ctx = ring_ctx;
    pp.g = g;
    pp.u = u;
    pp.vector_g = vector_g;
    require(valid_dimensions(pp),
            "amortized-homomorphism parameter dimensions mismatch");
    return pp;
}

Proof initialize_proof(const PublicParameters& pp) {
    return {ECPoint(pp.group_ctx), ECPoint(pp.group_ctx), ZnElement(pp.ring_ctx),
            {std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
             ZnElement(pp.ring_ctx)}};
}

bool Proof::operator==(const Proof& other) const {
    return a_p == other.a_p && a_f == other.a_f && f == other.f &&
           equality_proof == other.equality_proof;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.a_p << proof.a_f << proof.f << proof.equality_proof;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.a_p;
    if (is) {
        is >> proof.a_f;
    }
    if (is) {
        is >> proof.f;
    }
    if (is) {
        is >> proof.equality_proof;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_dimensions(pp),
            "amortized-homomorphism parameter dimensions mismatch");
    require(statement.c.size() == pp.statement_count,
            "amortized-homomorphism statement length mismatch");
    require(witness.y.size() == pp.vector_length,
            "amortized-homomorphism witness length mismatch");

    // Derive rho before computing the image of the random vector alpha.
    auto transcript = initial_transcript(pp, statement, context);
    const ZnElement rho = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector rho_power = powers(pp.statement_count, rho);
    const std::vector<ECPoint> bases = batched_bases(pp, statement, rho_power);

    // Commit to the same alpha under the commitment basis and the aggregate homomorphism.
    const ScalarVector alpha =
        gen_random_znelement_vector(pp.ring_ctx, pp.vector_length);
    const ZnElement beta = pp.ring_ctx->gen_random();
    Proof proof{
        ec_point_msm(pp.vector_g, alpha) + pp.u * beta,
        ec_point_msm(bases, alpha),
        ZnElement(pp.ring_ctx),
        {}
    };

    // Hash both first-round commitments to obtain e. 
    // The common response vector is z = alpha + e*y.
    transcript << rho << proof.a_p << proof.a_f;
    const ZnElement e = nonzero_challenge(transcript.str(), *pp.ring_ctx);

    ScalarVector z(pp.vector_length, pp.ring_ctx->get_zero());
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        z[i] = alpha[i] + e * witness.y[i];
    }
    proof.f = beta + e * witness.r;

    transcript << e << proof.f;
    // For a valid opening the image of y is -sum_j rho^(j-1)*c_j. 
    // The prover evaluates the homomorphism on the supplied witness.
    const multi_exponentiation_equality::PublicParameters equality_pp =
        multi_exponentiation_equality::setup(
            pp.group_ctx, pp.ring_ctx, bases, pp.vector_g);
    const multi_exponentiation_equality::Statement equality_statement{
        proof.a_f + ec_point_msm(bases, witness.y) * e,
        statement.p * e + proof.a_p - pp.u * proof.f
    };
    proof.equality_proof = multi_exponentiation_equality::prove(
        equality_pp, equality_statement, {std::move(z)}, transcript.view());
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_dimensions(pp) || statement.c.size() != pp.statement_count ||
        proof.equality_proof.left_g.size() != pp.rounds ||
        proof.equality_proof.right_g.size() != pp.rounds ||
        proof.equality_proof.left_p.size() != pp.rounds ||
        proof.equality_proof.right_p.size() != pp.rounds) {
        return false;
    }

    auto transcript = initial_transcript(pp, statement, context);
    const ZnElement rho = nonzero_challenge(transcript.str(), *pp.ring_ctx);
    const ScalarVector rho_power = powers(pp.statement_count, rho);
    const std::vector<ECPoint> bases = batched_bases(pp, statement, rho_power);

    // The verifier computes the same image from the public constant q(0) = 1.
    ECPoint target = pp.group_ctx->get_infinity();
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        target = target + statement.c[j] * rho_power[j];
    }
    target = target.neg();

    transcript << rho << proof.a_p << proof.a_f;
    const ZnElement e = nonzero_challenge(transcript.str(), *pp.ring_ctx);

    transcript << e << proof.f;
    // The two multi-exponentiations have the same exponent vector z.
    const multi_exponentiation_equality::PublicParameters equality_pp =
        multi_exponentiation_equality::setup(
            pp.group_ctx, pp.ring_ctx, bases, pp.vector_g);
    const multi_exponentiation_equality::Statement equality_statement{
        proof.a_f + target * e,
        statement.p * e + proof.a_p - pp.u * proof.f
    };
    return multi_exponentiation_equality::verify(
        equality_pp, equality_statement, proof.equality_proof, transcript.view());
}

} // namespace taihang::zkp::nizk::amortized_homomorphism
