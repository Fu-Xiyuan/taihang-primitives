/****************************************************************************
 * @file      groth_kohlweiss_proof.cpp
 * @brief     Groth-Kohlweiss one-out-of-many proof of an opening to zero.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>

#include <openssl/obj_mac.h>

#include <algorithm>
#include <bit>
#include <ios>
#include <istream>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include <taihang/common/check.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {
namespace {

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
           pp.index_g.size() == static_cast<std::size_t>(std::bit_width(pp.statement_count) - 1) &&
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

/** The same challenge drives the index bit proof and the opening equation. */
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

/** Expand p_j(X) = product_b(f_b(X) or X - f_b(X)) for public index j. */
Scalars selector_polynomial(const Scalars& bits, const Scalars& masks,
                            std::size_t index, const Zn& ring) {
    Scalars coefficients(bits.size() + 1, ring.get_zero());
    const ZnElement one = ring.get_one();
    coefficients[0] = one;
    for (std::size_t bit = 0; bit < bits.size(); ++bit) {
        const bool right = ((index >> bit) & 1U) != 0;
        const ZnElement constant = right ? masks[bit] : -masks[bit];
        const ZnElement linear = right ? bits[bit] : one - bits[bit];
        for (std::size_t degree = bit + 1; degree > 0; --degree) {
            coefficients[degree] = coefficients[degree] * constant +
                                   coefficients[degree - 1] * linear;
        }
        coefficients[0] *= constant;
    }
    return coefficients;
}

/** Expand all p_j(x) in index order, reusing products of lower bits. */
Scalars selector_weights(const Scalars& f, const ZnElement& x, std::size_t count) {
    Scalars weights(count, x.ring_ctx->get_zero());
    weights[0] = x.ring_ctx->get_one();
    std::size_t prefix_count = 1;
    for (const ZnElement& response : f) {
        const ZnElement complement = x - response;
        for (std::size_t j = 0; j < prefix_count; ++j) {
            weights[j + prefix_count] = weights[j] * response;
            weights[j] *= complement;
        }
        prefix_count *= 2;
    }
    return weights;
}

} // namespace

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
    const std::size_t bits = std::bit_width(statement_count) - 1;
    pp.index_g.reserve(bits);
    for (std::size_t bit = 0; bit < bits; ++bit) {
        const std::string label = "taihang/groth-kohlweiss/zero-opening/index-g/" +
                                  std::to_string(bit);
        pp.index_g.push_back(curve_id == NID_X9_62_prime256v1
            ? hash_to_curve_standard(label, "TAIHANG-PROTOCOLS-V01-P256_XMD:SHA-256_SSWU_RO_",
                                     *group)
            : hash_to_curve_fast(label, *group));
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
    linear_binary::Witness index{Scalars(m, zero), pp.ring_ctx->gen_random()};
    for (std::size_t bit = 0; bit < m; ++bit) {
        index.a[bit] = ((witness.index >> bit) & 1U) != 0 ? one : zero;
    }
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.g, pp.index_g);
    auto state = linear_binary::detail::commit(linear_pp, index);
    Proof proof{ec_point_msm(pp.index_g, index.a) + pp.g * index.r,
                {state.a, state.c, state.d, {}, zero, zero}, {}, zero};

    // The leading coefficient of p_j is 1 for j = index and 0 otherwise.
    // Commit to each lower coefficient of the weighted commitment sum.
    std::vector<Scalars> coefficients(m, Scalars(pp.statement_count + 1, zero));
    std::vector<const ECPoint*> points;
    points.reserve(pp.statement_count + 1);
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        points.push_back(&statement.commitments[j]);
        const Scalars polynomial = selector_polynomial(index.a, state.alpha, j, *pp.ring_ctx);
        for (std::size_t degree = 0; degree < m; ++degree) {
            coefficients[degree][j] = polynomial[degree];
        }
    }
    points.push_back(&pp.g);
    proof.correction_commitments.reserve(m);
    for (Scalars& row : coefficients) {
        row.back() = pp.ring_ctx->gen_random();
        proof.correction_commitments.push_back(ec_point_msm(points, row));
    }

    const ZnElement x = derive_challenge(pp, statement, proof, context);
    proof.linear_binary = linear_binary::detail::respond(linear_pp, index, std::move(state), x);

    // z = r * x^m - sum_d rho_d * x^d.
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

    const ZnElement x = derive_challenge(pp, statement, proof, context);
    const auto linear_pp = linear_binary::setup(pp.group_ctx, pp.ring_ctx, pp.g, pp.index_g);
    if (!linear_binary::detail::verify_with_challenge(
            linear_pp, {proof.index_commitment}, bit_proof, x)) {
        return false;
    }

    // sum_j C_j * p_j(x) - sum_d D_d * x^d = g * z.
    std::vector<const ECPoint*> points;
    const std::size_t size = pp.statement_count + pp.index_g.size() + 1;
    points.reserve(size);
    Scalars scalars = selector_weights(bit_proof.f, x, pp.statement_count);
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
