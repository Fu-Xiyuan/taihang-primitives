/****************************************************************************
 * @file      groth_kohlweiss_proof.cpp
 * @brief     Groth-Kohlweiss 1-out-of-n proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>

#include <algorithm>
#include <bit>
#include <ios>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {
namespace {

using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::folding_rounds;

namespace linear_binary = nizk::linear_binary_vector;
using Scalars = std::vector<ZnElement>;

bool valid_point(const PublicParameters& pp, const ECPoint& point) {
    return point.group_ctx == pp.group_ctx.get() && point.pt_ptr != nullptr &&
           point.is_on_curve();
}

bool valid_scalar(const PublicParameters& pp, const ZnElement& scalar) {
    return scalar.ring_ctx == pp.ring_ctx.get() && scalar.value.bn_ptr != nullptr &&
           scalar.value.is_non_negative() && scalar.value < pp.ring_ctx->modulus;
}

bool valid_parameters(const PublicParameters& pp) {
    return pp.group_ctx && pp.ring_ctx && pp.group_ctx->cofactor == BigInt(1) &&
           pp.ring_ctx->modulus == pp.group_ctx->order &&
           pp.statement_count >= 2 && std::has_single_bit(pp.statement_count) &&
           pp.index_g.size() == folding_rounds(pp.statement_count) &&
           valid_point(pp, pp.g) && !pp.g.is_at_infinity() &&
           std::all_of(pp.index_g.begin(), pp.index_g.end(), [&](const ECPoint& point) {
               return valid_point(pp, point) && !point.is_at_infinity();
           });
}

bool valid_statement(const PublicParameters& pp, const Statement& statement) {
    return statement.commitments.size() == pp.statement_count &&
           std::all_of(statement.commitments.begin(), statement.commitments.end(),
                       [&](const ECPoint& point) { return valid_point(pp, point); });
}

/** The bit proof and the final commitment equation use the same challenge x. */
ZnElement derive_challenge(const PublicParameters& pp,
                           const Statement& statement,
                           const Proof& proof,
                           std::string_view context) {
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    transcript << "taihang/groth-kohlweiss/zero-opening/v1/"
               << pp.group_ctx->curve_id << ':' << pp.statement_count << ':'
               << context.size() << ':';
    transcript.write(context.data(), static_cast<std::streamsize>(context.size()));
    transcript << pp.g;
    for (const ECPoint& point : pp.index_g) {
        transcript << point;
    }
    for (const ECPoint& point : statement.commitments) {
        transcript << point;
    }
    transcript << proof.index_commitment << proof.linear_binary.a
               << proof.linear_binary.c << proof.linear_binary.d;
    for (const ECPoint& point : proof.correction_commitments) {
        transcript << point;
    }
    const ZnElement x = hash_to_zn(transcript.str(), *pp.ring_ctx);
    return x.value.is_zero() ? pp.ring_ctx->get_one() : x;
}

std::size_t selector_count(std::size_t bits) {
    if (bits == 0 || bits >= std::numeric_limits<std::size_t>::digits) {
        throw std::invalid_argument("invalid GK index width");
    }
    return std::size_t{1} << bits;
}

} // namespace

namespace detail {

std::vector<Scalars> selector_coefficients(std::span<const ZnElement> bits,
                                          std::span<const ZnElement> masks) {
    const auto m = bits.size();
    const auto n = selector_count(m);
    if (masks.size() != m) {
        throw std::invalid_argument("GK selector mask length mismatch");
    }
    const auto& ring = *bits.front().ring_ctx;
    std::vector<Scalars> coefficients(m, Scalars(n, ring.get_zero()));
    coefficients[0][0] = ring.get_one();

    // After b iterations, column j contains the product P(X) 
    // for the b least significant bits of j. 
    // For the next bit the two products are
    //
    //   P(X) * (X - f_b(X))     at j,
    //   P(X) * f_b(X)           at j + 2^b.
    //
    // Update the coefficients in descending degree order 
    // so both products use the original coefficients of P.
    for (std::size_t b = 0; b < m; ++b) {
        const auto width = std::size_t{1} << b;
        const auto highest = std::min(b + 1, m - 1);
        for (std::size_t j = 0; j < width; ++j) {
            for (std::size_t d = highest; d > 0; --d) {
                const auto& previous = coefficients[d - 1][j];
                auto& right = coefficients[d][j + width];
                right = coefficients[d][j] * masks[b] + previous * bits[b];
                coefficients[d][j] = previous - right;
            }
            coefficients[0][j + width] = coefficients[0][j] * masks[b];
            coefficients[0][j] = -coefficients[0][j + width];
        }
    }
    return coefficients;
}

Scalars selector_weights(std::span<const ZnElement> responses, const ZnElement& x) {
    Scalars weights(selector_count(responses.size()), x.ring_ctx->get_zero());
    weights[0] = x.ring_ctx->get_one();
    std::size_t width = 1;

    // Evaluate the same products at x. 
    // The verifier needs only f_b(x) and x - f_b(x) for each bit.
    for (const auto& response : responses) {
        const auto complement = x - response;
        for (std::size_t j = 0; j < width; ++j) {
            weights[j + width] = weights[j] * response;
            weights[j] *= complement;
        }
        width *= 2;
    }
    return weights;
}

} // namespace detail

PublicParameters setup(int curve_id, std::size_t statement_count) {
    if (statement_count < 2 || !std::has_single_bit(statement_count)) {
        throw std::invalid_argument("GK statement count must be a power of two at least two");
    }

    auto group = std::make_shared<ECGroup>(curve_id);
    if (group->cofactor != BigInt(1)) {
        throw std::invalid_argument("GK requires a prime-order curve group");
    }
    PublicParameters pp{statement_count, group, std::make_shared<Zn>(group->order),
                        group->get_generator(), {}};
    const std::size_t bits = folding_rounds(statement_count);
    pp.index_g.reserve(bits);
    for (std::size_t bit = 0; bit < bits; ++bit) {
        const std::string label = "taihang/groth-kohlweiss/zero-opening/index-g/" +
                                  std::to_string(bit);
        pp.index_g.push_back(derive_generator(label, *group));
    }
    return pp;
}

Proof initialize_proof(const PublicParameters& pp) {
    if (!valid_parameters(pp)) {
        throw std::invalid_argument("invalid GK parameters");
    }
    const ECPoint identity = pp.group_ctx->get_infinity();
    const ZnElement zero = pp.ring_ctx->get_zero();
    const std::size_t bits = pp.index_g.size();
    return {identity,
            {identity, identity, identity, Scalars(bits, zero), zero, zero},
            std::vector<ECPoint>(bits, identity),
            zero};
}

bool Proof::operator==(const Proof& other) const {
    return index_commitment == other.index_commitment && linear_binary == other.linear_binary &&
           correction_commitments == other.correction_commitments && z == other.z;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    os << proof.index_commitment << proof.linear_binary;
    for (const ECPoint& point : proof.correction_commitments) {
        os << point;
    }
    return os << proof.z;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    Proof decoded = proof;
    try {
        is >> decoded.index_commitment >> decoded.linear_binary;
        for (ECPoint& point : decoded.correction_commitments) {
            if (!(is >> point)) {
                return is;
            }
        }
        if (is >> decoded.z) {
            proof = std::move(decoded);
        }
    } catch (const CryptoException&) {
        is.setstate(std::ios::failbit);
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    if (!valid_parameters(pp) || !valid_statement(pp, statement) ||
        witness.index >= pp.statement_count || !valid_scalar(pp, witness.randomness)) {
        throw std::invalid_argument("invalid GK parameters, statement, or witness");
    }

    if (statement.commitments[witness.index] != pp.g * witness.randomness) {
        throw std::invalid_argument("selected GK commitment does not open to zero");
    }

    const std::size_t m = pp.index_g.size();
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();

    // The constant term of f_i(X) is the mask alpha_i from the bit proof.
    // Reusing it allows the verifier to evaluate p_j(x) from the responses.
    linear_binary::Witness index{Scalars(m, zero), pp.ring_ctx->gen_random()};
    for (std::size_t bit = 0; bit < m; ++bit) {
        index.a[bit] = ((witness.index >> bit) & 1U) != 0 ? one : zero;
    }
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.g, pp.index_g);
    auto state = linear_binary::detail::commit(linear_pp, index);
    Proof proof{ec_point_msm(pp.index_g, index.a) + pp.g * index.r,
                {state.a, state.c, state.d, {}, zero, zero}, {}, zero};

    // Only p_l(X) has leading coefficient one. The coefficient of X^m in sum_j
    // C_j*p_j(X) is therefore C_l.
    auto coefficients = detail::selector_coefficients(index.a, state.alpha);
    std::vector<const ECPoint*> points;
    points.reserve(pp.statement_count + 1);
    for (const auto& point : statement.commitments) {
        points.push_back(&point);
    }

    // The d-th correction term commits to the coefficient of X^d 
    // with fresh blinding factor rho_d.
    points.push_back(&pp.g);
    proof.correction_commitments.reserve(m);
    for (Scalars& row : coefficients) {
        row.push_back(pp.ring_ctx->gen_random());
        proof.correction_commitments.push_back(ec_point_msm(points, row));
    }

    // Include all m correction terms in the Fiat-Shamir input before deriving x.
    const ZnElement x = derive_challenge(pp, statement, proof, context);
    proof.linear_binary = linear_binary::detail::respond(linear_pp, index, std::move(state), x);

    // Subtracting the correction terms leaves z = r*x^m - sum_d rho_d*x^d.
    ZnElement power = one;
    for (const Scalars& row : coefficients) {
        proof.z -= row.back() * power;
        power *= x;
    }
    proof.z += witness.randomness * power;
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_parameters(pp) || !valid_statement(pp, statement) ||
        proof.correction_commitments.size() != pp.index_g.size() ||
        proof.linear_binary.f.size() != pp.index_g.size()) {
        return false;
    }
    const auto point_ok = [&](const ECPoint& point) { return valid_point(pp, point); };
    const auto scalar_ok = [&](const ZnElement& scalar) { return valid_scalar(pp, scalar); };
    const auto& bit_proof = proof.linear_binary;
    if (!point_ok(proof.index_commitment) || !point_ok(bit_proof.a) ||
        !point_ok(bit_proof.c) || !point_ok(bit_proof.d) ||
        !std::all_of(proof.correction_commitments.begin(), proof.correction_commitments.end(),
                     point_ok) ||
        !std::all_of(bit_proof.f.begin(), bit_proof.f.end(), scalar_ok) ||
        !scalar_ok(bit_proof.z_a) || !scalar_ok(bit_proof.z_c) || !scalar_ok(proof.z)) {
        return false;
    }

    // Verify the bit responses before using them to evaluate the index polynomials.
    const ZnElement x = derive_challenge(pp, statement, proof, context);
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.g, pp.index_g);
    if (!linear_binary::detail::verify_with_challenge(
            linear_pp, {proof.index_commitment}, bit_proof, x)) {
        return false;
    }

    // The remaining commitment must open to zero with randomness z,
    //
    //   sum_j C_j*p_j(x) - sum_d D_d*x^d = g*z.
    std::vector<const ECPoint*> points;
    const std::size_t size = pp.statement_count + pp.index_g.size() + 1;
    points.reserve(size);
    Scalars scalars = detail::selector_weights(bit_proof.f, x);
    scalars.reserve(size);
    for (const ECPoint& point : statement.commitments) {
        points.push_back(&point);
    }
    ZnElement power = pp.ring_ctx->get_one();
    for (const ECPoint& point : proof.correction_commitments) {
        points.push_back(&point);
        scalars.push_back(-power);
        power *= x;
    }
    points.push_back(&pp.g);
    scalars.push_back(-proof.z);
    return ec_point_msm(points, scalars).is_at_infinity();
}

} // namespace taihang::zkp::koon::groth_kohlweiss
