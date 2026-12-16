/****************************************************************************
 * @file      attema_cramer_fehr_proof.cpp
 * @brief     Attema-Cramer-Fehr k-out-of-n proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/attema_cramer_fehr_proof.hpp>

#include <openssl/obj_mac.h>

#include <cstdint>
#include <istream>
#include <limits>
#include <ostream>
#include <string>
#include <utility>

#include <taihang/utility/arithmetic.hpp>
#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::attema_cramer_fehr {
namespace {

using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::folding_rounds;
using nizk::multi_exponentiation::detail::require;

using taihang::arithmetic::is_pow2;
using ScalarVector = std::vector<ZnElement>;
namespace amortized = taihang::zkp::nizk::amortized_homomorphism;

bool valid_dimensions(const PublicParameters& pp) {
    return is_pow2(pp.statement_count) &&
           pp.statement_count <= std::numeric_limits<std::size_t>::max() / 2 &&
           pp.threshold > 0 && pp.threshold <= pp.statement_count &&
           pp.rounds == folding_rounds(2 * pp.statement_count) &&
           pp.vector_g.size() == 2 * pp.statement_count - pp.threshold;
}

/** The last k entries extend the commitment basis from 2*n-k to 2*n. */
amortized::PublicParameters amortized_parameters(const PublicParameters& pp) {
    std::vector<ECPoint> generators = pp.vector_g;
    generators.resize(2 * pp.statement_count, pp.group_ctx->get_infinity());
    return amortized::setup(pp.group_ctx, pp.ring_ctx, pp.statement_count,
                            pp.threshold, pp.g, pp.h, generators);
}

/** Construct q(X) = product_{j outside S} (1 - X/(j+1)) for zero-based indices j. */
ScalarVector selection_polynomial(const PublicParameters& pp,
                                  const std::vector<bool>& selected) {
    const ZnElement zero = pp.ring_ctx->get_zero();
    const ZnElement one = pp.ring_ctx->get_one();
    const std::size_t degree = pp.statement_count - pp.threshold;
    ScalarVector coefficients(degree + 1, zero);
    coefficients[0] = one;
    std::size_t current_degree = 0;
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        if (selected[j]) {
            continue;
        }

        // The roots j+1 are nonzero, so q(0) remains one. 
        // Multiply in descending order of degree to preserve the coefficients 
        // needed in the next iteration.
        const ZnElement root(pp.ring_ctx, BigInt(uint64_t{j + 1}));
        const ZnElement factor = -root.inv();
        for (std::size_t i = current_degree + 1; i > 0; --i) {
            coefficients[i] += coefficients[i - 1] * factor;
        }
        ++current_degree;
    }
    // For k = n the empty product is q(X) = 1.
    return coefficients;
}

ZnElement evaluate_polynomial(const ScalarVector& coefficients, const ZnElement& x) {
    ZnElement result = x.ring_ctx->get_zero();
    for (std::size_t i = coefficients.size(); i > 0; --i) {
        result = result * x + coefficients[i - 1];
    }
    return result;
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold) {
    require(is_pow2(statement_count) &&
            statement_count <= std::numeric_limits<std::size_t>::max() / 2,
            "ACF statement count must be a positive power of two");
    require(threshold > 0 && threshold <= statement_count,
            "ACF threshold out of range");

    PublicParameters pp;
    pp.curve_id = curve_id;
    pp.statement_count = statement_count;
    pp.threshold = threshold;
    pp.rounds = folding_rounds(2 * statement_count);
    pp.group_ctx = std::make_shared<ECGroup>(curve_id);
    pp.ring_ctx = std::make_shared<Zn>(pp.group_ctx->order);

    // The root bound requires n distinct nonzero evaluation points in the scalar field.
    require(BigInt(uint64_t{statement_count}) < pp.ring_ctx->modulus,
            "ACF evaluation points must be distinct and nonzero");
    pp.g = pp.group_ctx->get_generator();
    pp.h = derive_generator("taihang/attema-cramer-fehr/base-h", *pp.group_ctx);
    pp.vector_g = std::vector<ECPoint>(2 * statement_count - threshold, ECPoint(pp.group_ctx));
    for (std::size_t i = 0; i < pp.vector_g.size(); ++i) {
        pp.vector_g[i] = derive_generator(
            "taihang/attema-cramer-fehr/vector-g/" + std::to_string(i), *pp.group_ctx);
    }
    return pp;
}

Proof initialize_proof(const PublicParameters& pp) {
    return {ECPoint(pp.group_ctx), amortized::initialize_proof(amortized_parameters(pp))};
}

bool Proof::operator==(const Proof& other) const {
    return p == other.p && amortized_homomorphism == other.amortized_homomorphism;
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.p << proof.amortized_homomorphism;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    is >> proof.p;
    if (is) {
        is >> proof.amortized_homomorphism;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_dimensions(pp), "ACF parameter dimensions mismatch");
    require(statement.points.size() == pp.statement_count,
            "ACF statement length mismatch");
    require(witness.indices.size() == pp.threshold &&
            witness.secrets.size() == pp.threshold,
            "ACF witness length mismatch");

    std::vector<bool> selected(pp.statement_count, false);
    for (const std::size_t index : witness.indices) {
        require(index < pp.statement_count, "ACF witness index out of range");
        require(!selected[index], "ACF witness indices must be distinct");
        selected[index] = true;
    }
    const ScalarVector coefficients = selection_polynomial(pp, selected);
    const std::size_t degree = pp.statement_count - pp.threshold;
    const ZnElement zero = pp.ring_ctx->get_zero();

    // The commitment opens to y = (q_1, ..., q_{n-k}, b_1, ..., b_n, 0^k). 
    // The constant q_0 = 1 is public.
    ScalarVector y(2 * pp.statement_count, zero);
    for (std::size_t i = 0; i < degree; ++i) {
        y[i] = coefficients[i + 1];
    }
    for (std::size_t i = 0; i < pp.threshold; ++i) {
        const std::size_t index = witness.indices[i];
        const ZnElement x(pp.ring_ctx, BigInt(uint64_t{index + 1}));
        y[degree + index] = witness.secrets[i] * evaluate_polynomial(coefficients, x);
    }

    // For a selected index j, b_{j+1} = q(j+1)*secrets[i]. 
    // At the remaining indices both q(j+1) and b_{j+1} are zero.
    const ZnElement tau = pp.ring_ctx->gen_random();
    const amortized::PublicParameters amortized_pp = amortized_parameters(pp);
    Proof proof{
        ec_point_msm(amortized_pp.vector_g, y) + pp.h * tau,
        {ECPoint(pp.group_ctx), ECPoint(pp.group_ctx), ZnElement(pp.ring_ctx),
         {{}, {}, {}, {}, ZnElement(pp.ring_ctx)}}
    };

    // Substituting q(0) = 1 gives the homomorphism equation
    //
    //   c_j * sum_i q_i*j^i - g*b_j = -c_j,     j = 1, ..., n.
    //
    // All n equations refer to the same commitment P.
    const amortized::Statement amortized_statement{proof.p, statement.points};
    proof.amortized_homomorphism = amortized::prove(
        amortized_pp, amortized_statement, {std::move(y), tau},
        context);
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_dimensions(pp) || statement.points.size() != pp.statement_count ||
        proof.amortized_homomorphism.equality_proof.left_g.size() != pp.rounds ||
        proof.amortized_homomorphism.equality_proof.right_g.size() != pp.rounds ||
        proof.amortized_homomorphism.equality_proof.left_p.size() != pp.rounds ||
        proof.amortized_homomorphism.equality_proof.right_p.size() != pp.rounds) {
        return false;
    }

    // The public points and the degree bound determine the homomorphisms. 
    // The verifier needs neither q nor its roots.
    const amortized::PublicParameters amortized_pp = amortized_parameters(pp);
    const amortized::Statement amortized_statement{proof.p, statement.points};
    return amortized::verify(
        amortized_pp, amortized_statement, proof.amortized_homomorphism,
        context);
}

} // namespace taihang::zkp::koon::attema_cramer_fehr
