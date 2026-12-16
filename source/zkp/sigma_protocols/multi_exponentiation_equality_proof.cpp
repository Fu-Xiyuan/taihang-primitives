/****************************************************************************
 * @file      multi_exponentiation_equality_proof.cpp
 * @brief     Proof of equality of two multi-exponentiations.
 *****************************************************************************/

#include <taihang/zkp/sigma_protocols/multi_exponentiation_equality_proof.hpp>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <ios>
#include <istream>
#include <locale>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::nizk::multi_exponentiation_equality {
namespace {

using multi_exponentiation::detail::derive_generator;
using multi_exponentiation::detail::folding_rounds;
using multi_exponentiation::detail::nonzero_challenge;
using multi_exponentiation::detail::require;

using taihang::arithmetic::is_pow2;
using ScalarVector = std::vector<ZnElement>;

std::ostringstream initial_transcript(const PublicParameters& pp,
                                      const Statement& statement,
                                      std::string_view context) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "taihang/multi-exponentiation-equality/v1/" << pp.curve_id << '/' << pp.vector_length
        << '/' << context.size() << '/' << context << statement.g << statement.p;
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        out << pp.g[i] << pp.p[i];
    }
    return out;
}

} // namespace

PublicParameters setup(int curve_id, std::size_t vector_length) {
    require(is_pow2(vector_length),
            "multi-exponentiation-equality length must be a positive power of two");

    PublicParameters pp;
    pp.curve_id = curve_id;
    pp.vector_length = vector_length;
    pp.rounds = folding_rounds(vector_length);
    pp.group_ctx = std::make_shared<ECGroup>(curve_id);
    pp.ring_ctx = std::make_shared<Zn>(pp.group_ctx->order);
    pp.g = std::vector<ECPoint>(vector_length, ECPoint(pp.group_ctx));
    pp.p = std::vector<ECPoint>(vector_length, ECPoint(pp.group_ctx));

    // The labels for the two generator vectors are distinct.
    for (std::size_t i = 0; i < vector_length; ++i) {
        pp.g[i] = derive_generator(
            "taihang/multi-exponentiation-equality/g/" + std::to_string(i),
            *pp.group_ctx);
        pp.p[i] = derive_generator(
            "taihang/multi-exponentiation-equality/p/" + std::to_string(i),
            *pp.group_ctx);
    }

    return pp;
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const std::vector<ECPoint>& generators_g,
                       const std::vector<ECPoint>& generators_p) {
    require(group_ctx != nullptr && ring_ctx != nullptr,
            "multi-exponentiation-equality contexts cannot be null");
    require(ring_ctx->modulus == group_ctx->order,
            "multi-exponentiation-equality scalar modulus mismatch");
    require(is_pow2(generators_g.size()) &&
            generators_g.size() == generators_p.size(),
            "multi-exponentiation-equality length must be a positive power of two");
    for (const ECPoint& generator : generators_g) {
        require(generator.group_ctx == group_ctx.get(),
                "multi-exponentiation-equality generator context mismatch");
    }

    for (const ECPoint& generator : generators_p) {
        require(generator.group_ctx == group_ctx.get(),
                "multi-exponentiation-equality generator context mismatch");
    }

    PublicParameters pp;
    pp.curve_id = group_ctx->curve_id;
    pp.vector_length = generators_g.size();
    pp.rounds = folding_rounds(pp.vector_length);
    pp.group_ctx = group_ctx;
    pp.ring_ctx = ring_ctx;
    pp.g = generators_g;
    pp.p = generators_p;
    return pp;
}

Proof initialize_proof(const PublicParameters& pp) {
    return {std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
            std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
            std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
            std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
            ZnElement(pp.ring_ctx)};
}

bool Proof::operator==(const Proof& other) const {
    return left_g == other.left_g && right_g == other.right_g &&
           left_p == other.left_p && right_p == other.right_p && a == other.a;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    const std::uint64_t count = static_cast<std::uint64_t>(proof.left_g.size());
    os.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (const ECPoint& point : proof.left_g) {
        os << point;
    }
    for (const ECPoint& point : proof.right_g) {
        os << point;
    }
    for (const ECPoint& point : proof.left_p) {
        os << point;
    }
    for (const ECPoint& point : proof.right_p) {
        os << point;
    }
    return os << proof.a;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    std::uint64_t count = 0;
    if (!is.read(reinterpret_cast<char*>(&count), sizeof(count))) {
        return is;
    }
    // All four point vectors contain one entry per folding round.
    if (count != proof.left_g.size() || count != proof.right_g.size() ||
        count != proof.left_p.size() || count != proof.right_p.size()) {
        is.setstate(std::ios::failbit);
        return is;
    }
    for (std::size_t i = 0; i < proof.left_g.size() && is; ++i) {
        is >> proof.left_g[i];
    }
    for (std::size_t i = 0; i < proof.right_g.size() && is; ++i) {
        is >> proof.right_g[i];
    }
    for (std::size_t i = 0; i < proof.left_p.size() && is; ++i) {
        is >> proof.left_p[i];
    }
    for (std::size_t i = 0; i < proof.right_p.size() && is; ++i) {
        is >> proof.right_p[i];
    }
    if (is) {
        is >> proof.a;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    const std::size_t rounds =
        folding_rounds(pp.vector_length);
    require(is_pow2(pp.vector_length) &&
            pp.g.size() == pp.vector_length &&
            pp.p.size() == pp.vector_length &&
            pp.rounds == rounds,
            "multi-exponentiation-equality parameter dimensions mismatch");
    require(witness.a.size() == pp.vector_length,
            "multi-exponentiation-equality witness length mismatch");

    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();
    Proof proof{
        std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
        std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
        std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
        std::vector<ECPoint>(pp.rounds, ECPoint(pp.group_ctx)),
        ZnElement(pp.ring_ctx)
    };

    std::vector<ECPoint> current_g = pp.g;
    std::vector<ECPoint> current_p = pp.p;
    ScalarVector current_a = witness.a;

    auto transcript = initial_transcript(pp, statement, context);

    for (std::size_t round = 0; round < pp.rounds; ++round) {
        const std::size_t half = current_g.size() / 2;
        std::vector<const ECPoint*> points(half, nullptr);
        ScalarVector scalars(half, zero);

        // Compute L_g = <g_L, a_R> and R_g = <g_R, a_L>, 
        // and the corresponding cross terms for p using the same halves of a.
        for (std::size_t i = 0; i < half; ++i) {
            points[i] = &current_g[i];
            scalars[i] = current_a[half + i];
        }
        proof.left_g[round] = ec_point_msm(points, scalars);
        for (std::size_t i = 0; i < half; ++i) {
            points[i] = &current_g[half + i];
            scalars[i] = current_a[i];
        }
        proof.right_g[round] = ec_point_msm(points, scalars);
        for (std::size_t i = 0; i < half; ++i) {
            points[i] = &current_p[i];
            scalars[i] = current_a[half + i];
        }
        proof.left_p[round] = ec_point_msm(points, scalars);
        for (std::size_t i = 0; i < half; ++i) {
            points[i] = &current_p[half + i];
            scalars[i] = current_a[i];
        }
        proof.right_p[round] = ec_point_msm(points, scalars);

        // The common challenge x depends on all four cross commitments.
        transcript << proof.left_g[round] << proof.right_g[round]
                   << proof.left_p[round] << proof.right_p[round];
        const ZnElement x = nonzero_challenge(transcript.str(), *pp.ring_ctx);

        // For either generator basis, the new point is x times the old point plus x^2*L + R. 
        // Folding a just once gives the common exponent vector of both new points.
        std::vector<ECPoint> next_g(half, ECPoint(pp.group_ctx));
        std::vector<ECPoint> next_p(half, ECPoint(pp.group_ctx));
        ScalarVector next_a(half, zero);
        for (std::size_t i = 0; i < half; ++i) {
            next_g[i] = ec_point_msm(
                current_g[i], x, current_g[half + i], one);
            next_p[i] = ec_point_msm(
                current_p[i], x, current_p[half + i], one);
            next_a[i] = current_a[i] + x * current_a[half + i];
        }
        current_g = std::move(next_g);
        current_p = std::move(next_p);
        current_a = std::move(next_a);
    }
    // The same final scalar opens both folded points.
    proof.a = current_a[0];
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    const std::size_t rounds = folding_rounds(pp.vector_length);
    if (!is_pow2(pp.vector_length) ||
        pp.g.size() != pp.vector_length ||
        pp.p.size() != pp.vector_length ||
        pp.rounds != rounds ||
        proof.left_g.size() != pp.rounds || proof.right_g.size() != pp.rounds ||
        proof.left_p.size() != pp.rounds || proof.right_p.size() != pp.rounds) {
        return false;
    }

    auto transcript = initial_transcript(pp, statement, context);

    // The two bases have the same folding coefficients because both relations use the same challenges.
    const ZnElement one = pp.ring_ctx->get_one();
    ScalarVector challenges(pp.rounds, one);
    ScalarVector weights(1, one);
    for (std::size_t round = 0; round < pp.rounds; ++round) {
        transcript << proof.left_g[round] << proof.right_g[round]
                   << proof.left_p[round] << proof.right_p[round];
        const ZnElement x = nonzero_challenge(transcript.str(), *pp.ring_ctx);
        challenges[round] = x;

        // Expanding x*g_L + g_R replaces each coefficient w by (x*w, w).
        const std::size_t previous = weights.size();
        weights.resize(2 * previous, one);
        for (std::size_t i = previous; i > 0; --i) {
            weights[2 * i - 1] = weights[i - 1];
            weights[2 * i - 2] = weights[i - 1] * x;
        }
    }

    // Each pair x_r^2*L_r + R_r is multiplied by the product of the challenges after round r. 
    // G and P acquire the product of all challenges.
    ScalarVector suffix(pp.rounds + 1, one);
    for (std::size_t round = pp.rounds; round > 0; --round) {
        suffix[round - 1] = suffix[round] * challenges[round - 1];
    }
    std::vector<const ECPoint*> points(pp.vector_length + 2 * pp.rounds + 1,
                                       nullptr);
    ScalarVector scalars(points.size(), pp.ring_ctx->get_zero());
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        points[i] = &pp.g[i];
        scalars[i] = weights[i] * proof.a;
    }
    for (std::size_t round = 0; round < pp.rounds; ++round) {
        points[pp.vector_length + 2 * round] = &proof.left_g[round];
        scalars[pp.vector_length + 2 * round] =
            -challenges[round] * challenges[round] * suffix[round + 1];
        points[pp.vector_length + 2 * round + 1] = &proof.right_g[round];
        scalars[pp.vector_length + 2 * round + 1] = -suffix[round + 1];
    }
    points.back() = &statement.g;
    scalars.back() = -suffix[0];
    if (!ec_point_msm(points, scalars).is_at_infinity()) {
        return false;
    }

    // Use the same final scalar and folding coefficients in the second MSM.
    for (std::size_t i = 0; i < pp.vector_length; ++i) {
        points[i] = &pp.p[i];
    }
    for (std::size_t round = 0; round < pp.rounds; ++round) {
        points[pp.vector_length + 2 * round] = &proof.left_p[round];
        points[pp.vector_length + 2 * round + 1] = &proof.right_p[round];
    }
    points.back() = &statement.p;
    return ec_point_msm(points, scalars).is_at_infinity();
}

} // namespace taihang::zkp::nizk::multi_exponentiation_equality
