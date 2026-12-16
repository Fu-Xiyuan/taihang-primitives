/****************************************************************************
 * @file      heterogeneous_noon_proof.cpp
 * @brief     Heterogeneous n-out-of-n proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_noon_proof.hpp>

#include <bit>
#include <limits>
#include <locale>
#include <sstream>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_noon {
namespace {

using nizk::multi_exponentiation::detail::commit_vector;
using nizk::multi_exponentiation::detail::derive_generator;
using nizk::multi_exponentiation::detail::nonzero_challenge;
using nizk::multi_exponentiation::detail::powers;
using nizk::multi_exponentiation::detail::require;

namespace evaluation = nizk::homomorphism_evaluation;

bool valid_shape(std::size_t n, std::size_t width, std::size_t height) {
    constexpr auto limit = std::numeric_limits<std::size_t>::max();
    return n > 0 && width > 0 && height > 0 && n <= (limit / 4) / width &&
           height <= limit / width && height <= limit / n;
}

bool valid_statement(const PublicParameters& pp, const Statement& statement) {
    const std::size_t n = pp.statement_count;
    if (!valid_shape(n, pp.opening_length, pp.output_length) ||
        pp.commitment.vector_length != std::bit_ceil(n * pp.opening_length) ||
        pp.commitment.vector_g.size() != pp.commitment.vector_length ||
        statement.bases.size() != n || statement.outputs.size() != n) {
        return false;
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (statement.bases[j].size() != pp.opening_length * pp.output_length ||
            statement.outputs[j].size() != pp.output_length) {
            return false;
        }
    }
    return true;
}

evaluation::Statement relation(const PublicParameters& pp,
                               const Statement& statement,
                               const ECPoint& p,
                               std::string& transcript) {
    const auto& cp = pp.commitment;
    const std::size_t n = pp.statement_count;

    // The Fiat-Shamir challenge rho binds all n homomorphisms, their images,
    // and the commitment P to the preimages.
    std::ostringstream input;
    input.imbue(std::locale::classic());
    input << "taihang/heterogeneous-noon/v1/" << cp.curve_id << '/' << n << '/'
          << pp.opening_length << '/' << pp.output_length << '/'
          << transcript.size() << '/' << transcript << p;
    for (std::size_t j = 0; j < n; ++j) {
        for (const auto& base : statement.bases[j]) {
            input << base;
        }
        for (const auto& output : statement.outputs[j]) {
            input << output;
        }
    }
    transcript = input.str();
    const auto rho = powers(n * pp.output_length,
        nonzero_challenge(transcript, *cp.ring_ctx));
    const ECPoint zero = cp.group_ctx->get_infinity();
    evaluation::Statement result{p, zero, std::vector<ECPoint>(cp.vector_length, zero)};
    std::vector<const ECPoint*> outputs(rho.size());
    std::vector<const ECPoint*> column(pp.output_length);
    std::vector<ZnElement> weights(pp.output_length, cp.ring_ctx->get_zero());
    for (std::size_t j = 0; j < n; ++j) {
        // Row q of F_j has coefficient rho^(q*n+j). 
        // For a twisted-ElGamal ciphertext these coefficients are rho^j and rho^(n+j).
        for (std::size_t q = 0; q < pp.output_length; ++q) {
            outputs[q * n + j] = &statement.outputs[j][q];
            weights[q] = rho[q * n + j];
        }

        // The same input coordinate occurs in every output row of F_j. 
        // Sum the weighted bases in that column to obtain its coefficient in the aggregate homomorphism.
        for (std::size_t a = 0; a < pp.opening_length; ++a) {
            for (std::size_t q = 0; q < pp.output_length; ++q) {
                column[q] = &statement.bases[j][q * pp.opening_length + a];
            }
            result.bases[a * n + j] = ec_point_msm(column, weights);
        }
    }

    // The corresponding linear combination of the public images gives Q.
    result.q = ec_point_msm(outputs, rho);
    return result;
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t opening_length,
                       std::size_t output_length) {
    const auto group = std::make_shared<ECGroup>(curve_id);
    return setup(group, std::make_shared<Zn>(group->order), statement_count,
                 opening_length, output_length);
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       std::size_t statement_count,
                       std::size_t opening_length,
                       std::size_t output_length) {
    require(group_ctx && ring_ctx && ring_ctx->modulus == group_ctx->order &&
                valid_shape(statement_count, opening_length, output_length),
            "invalid heterogeneous noon parameters");
    const std::size_t length = std::bit_ceil(statement_count * opening_length);
    std::vector<ECPoint> bases;
    bases.reserve(length);
    for (std::size_t i = 0; i < length; ++i) {
        bases.push_back(derive_generator(
            "taihang/heterogeneous-noon/vector-g/" + std::to_string(i), *group_ctx));
    }
    const auto u = derive_generator("taihang/heterogeneous-noon/u", *group_ctx);
    return {statement_count, opening_length, output_length,
            evaluation::setup(group_ctx, ring_ctx, u, bases)};
}

Proof initialize_proof(const PublicParameters& pp) {
    return {ECPoint(pp.commitment.group_ctx), evaluation::initialize_proof(pp.commitment)};
}

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    return os << proof.p << proof.evaluation;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    return is >> proof.p >> proof.evaluation;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    require(valid_statement(pp, statement) && witness.openings.size() == pp.statement_count,
            "heterogeneous noon dimension mismatch");
    const auto& cp = pp.commitment;

    // Arrange the inputs by coordinate, with a[i*n+j] = x_j[i]. 
    // Zero padding extends the vector to a power of two without changing the n public homomorphisms.
    std::vector<ZnElement> a(cp.vector_length, cp.ring_ctx->get_zero());
    for (std::size_t j = 0; j < pp.statement_count; ++j) {
        require(witness.openings[j].size() == pp.opening_length,
                "heterogeneous noon opening length mismatch");
        for (std::size_t i = 0; i < pp.opening_length; ++i) {
            a[i * pp.statement_count + j] = witness.openings[j][i];
        }
    }
    const auto r = cp.ring_ctx->gen_random();
    const auto p = commit_vector(cp.vector_g, cp.u, a, r);
    std::string transcript(context);
    const auto batched = relation(pp, statement, p, transcript);
    return {p, evaluation::prove(cp, batched, {std::move(a), r}, transcript)};
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_statement(pp, statement)) {
        return false;
    }

    // Reconstruct the aggregate homomorphism and its image from the public statement and P.
    std::string transcript(context);
    const auto batched = relation(pp, statement, proof.p, transcript);
    return evaluation::verify(pp.commitment, batched, proof.evaluation, transcript);
}

} // namespace taihang::zkp::koon::heterogeneous_noon
