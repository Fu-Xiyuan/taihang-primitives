/****************************************************************************
 * @file      homogeneous_koon_range_proof.cpp
 * @brief     Homogeneous k-out-of-n range proof.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/homogeneous_koon_range_proof.hpp>

#include <locale>
#include <sstream>
#include <string>
#include <utility>

#include <taihang/zkp/sigma_protocols/multi_exponentiation_proof.hpp>

namespace taihang::zkp::koon::homogeneous_range {
namespace {

using nizk::multi_exponentiation::detail::nonzero_challenge;
using nizk::multi_exponentiation::detail::powers;

namespace selection = homogeneous::detail;
namespace range = range_proofs::aggregate_range;

PublicParameters parameters(homogeneous::PublicParameters subset,
                            std::size_t range_bits,
                            Interval interval) {
    // Only the k selected values require bit decompositions. 
    // Pad the inner-product vectors to the next power of two.
    auto range_pp = range::setup(subset.group_ctx, subset.ring_ctx, range_bits,
                                 subset.threshold, subset.g, subset.h, subset.inner_product_u);
    return {std::move(subset), std::move(range_pp), interval};
}

detail::Rounds first_round(const PublicParameters& pp,
                           const Statement& statement,
                           const Proof& proof,
                           std::string_view context,
                           std::ostringstream& transcript) {
    transcript << "taihang/homogeneous-koon-range/v1/";
    selection::append_first(transcript, pp.subset, statement, proof.subset, context);
    return detail::first_round(pp.range, proof.range, proof.shifted, transcript);
}

ZnElement final_round(const PublicParameters& pp,
                      const Proof& proof,
                      detail::Rounds& rounds,
                      std::ostringstream& transcript) {
    // In Figure 5 both lists of correction terms 
    // and the polynomial commitments T1 and T2 precede the challenges x_1 and x_2.
    selection::append_corrections(transcript, proof.subset);
    detail::final_round(pp.range, proof.range, proof.shifted, rounds, transcript);
    return powers(pp.subset.index_bits + 1, rounds.selector_x).back().inv();
}

} // namespace

PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits,
                       Interval interval) {
    return parameters(homogeneous::setup(curve_id, statement_count, threshold),
                      range_bits, interval);
}

PublicParameters setup(const std::shared_ptr<ECGroup>& group_ctx,
                       const std::shared_ptr<Zn>& ring_ctx,
                       const ECPoint& g,
                       const ECPoint& h,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits,
                       Interval interval) {
    return parameters(homogeneous::setup(group_ctx, ring_ctx, g, h, statement_count, threshold),
                      range_bits, interval);
}

Proof initialize_proof(const PublicParameters& pp) {
    Proof proof{selection::initialize(pp.subset), range::initialize_proof(pp.range), std::nullopt};
    if (pp.interval == Interval::Positive) {
        proof.shifted = range::initialize_proof(pp.range);
    }
    return proof;
}

bool Proof::operator==(const Proof& other) const = default;

std::ostream& operator<<(std::ostream& os, const Proof& proof) {
    selection::write_commitments(os, proof.subset)
        << proof.subset.z_p << proof.subset.logarithmic_binary << proof.range;
    if (proof.shifted) {
        os << *proof.shifted;
    }
    return os;
}

std::istream& operator>>(std::istream& is, Proof& proof) {
    selection::read_commitments(is, proof.subset)
        >> proof.subset.z_p >> proof.subset.logarithmic_binary >> proof.range;
    if (is && proof.shifted) {
        is >> *proof.shifted;
    }
    return is;
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    Proof proof = initialize_proof(pp);
    auto state = selection::commit(pp.subset, statement, witness, proof.subset);
    auto masks = detail::prepare(pp.range, witness.values, proof.range, proof.shifted);

    // The index and bit commitments determine the common challenge z.
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    auto rounds = first_round(pp, statement, proof, context, transcript);

    // The random multiple of g hides the blinding factor. 
    // Omitting the multiple of h preserves the value coefficient for the range equation.
    selection::correct(pp.subset, statement, rounds.weights, state, proof.subset, false);
    auto poly = detail::commit(pp.range, std::move(masks), rounds,
                               proof.range, proof.shifted);

    // The leading coefficient of each index polynomial contributes x_1^m.
    // Dividing z_g by this factor gives the blinding factor gamma in Figure 5.
    const ZnElement normalization = final_round(pp, proof, rounds, transcript);
    const ZnElement z_g = selection::respond(
        pp.subset, witness, std::move(state), rounds.weights, rounds.selector_x,
        proof.subset, transcript.str());
    transcript << proof.subset.linear_binary << proof.subset.z_p;
    detail::respond(pp.range, std::move(poly), rounds, z_g * normalization,
                    proof.range, proof.shifted, transcript.str());
    return proof;
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!selection::valid(pp.subset, statement, proof.subset) ||
        pp.range.value_count != pp.subset.threshold ||
        pp.range.g != pp.subset.g || pp.range.h != pp.subset.h ||
        proof.shifted.has_value() != (pp.interval == Interval::Positive)) {
        return false;
    }
    std::ostringstream transcript;
    transcript.imbue(std::locale::classic());
    auto rounds = first_round(pp, statement, proof, context, transcript);
    const ZnElement normalization = final_round(pp, proof, rounds, transcript);
    selection::Aggregate aggregate;
    if (!selection::verify_and_aggregate(pp.subset, statement, proof.subset, rounds.weights,
                                         rounds.selector_x, aggregate, transcript.str())) {
        return false;
    }

    // Scale the MSM by x_1^(-m). 
    // The coefficient of h is now sum_i w_i*v_i and the coefficient of g is gamma.
    for (auto& scalar : aggregate.scalars) {
        scalar *= normalization;
    }
    transcript << proof.subset.linear_binary << proof.subset.z_p;
    return detail::verify(pp.range, rounds, aggregate.points, aggregate.scalars,
                          proof.range, proof.shifted, transcript.str());
}

namespace detail {

namespace {

ZnElement next(std::ostringstream& transcript, const Zn& ring) {
    const ZnElement result = nonzero_challenge(transcript.str(), ring);
    transcript << result;
    return result;
}

} // namespace

Masks prepare(const range::PublicParameters& pp,
              const ScalarVector& values,
              range::Proof& proof,
              std::optional<range::Proof>& shifted) {
    Masks masks{range::detail::prepare(pp, values, proof), std::nullopt};

    // The first proof bounds v above. Requiring v-1 to lie in the same interval excludes v = 0.
    if (shifted) {
        ScalarVector decremented = values;
        for (auto& value : decremented) {
            value -= pp.ring_ctx->get_one();
        }
        masks.shifted = range::detail::prepare(pp, decremented, *shifted);
    }
    return masks;
}

Rounds first_round(const range::PublicParameters& pp,
                   const range::Proof& proof,
                   const std::optional<range::Proof>& shifted,
                   std::ostringstream& transcript) {
    // Commit to both bit decompositions before deriving the weights for the selected values.
    transcript << pp.range_bits << '/' << pp.value_count << '/'
               << (shifted ? "positive/" : "range/") << proof.a << proof.s;
    if (shifted) {
        transcript << shifted->a << shifted->s;
    }
    const auto& ring = *pp.ring_ctx;
    Rounds rounds;
    rounds.value.y = next(transcript, ring);
    rounds.value.z = next(transcript, ring);
    if (shifted) {
        rounds.shifted = Challenges{next(transcript, ring), next(transcript, ring),
                                    ring.get_zero()};
    }

    // The first z determines the weights w_i in both proofs. 
    // Each inner-product polynomial uses its own y and z, 
    // including its own factor z^2 on the aggregate commitment.
    rounds.weights = powers(pp.value_count, rounds.value.z);
    return rounds;
}

Polynomials commit(const range::PublicParameters& pp,
                   Masks&& masks,
                   const Rounds& rounds,
                   range::Proof& proof,
                   std::optional<range::Proof>& shifted) {
    const auto& c = rounds.value;
    Polynomials polynomials{range::detail::commit(
        pp, std::move(masks.value), rounds.weights, c.y, c.z, c.z * c.z, proof), std::nullopt};
    if (shifted) {
        const auto& d = *rounds.shifted;
        polynomials.shifted = range::detail::commit(
            pp, std::move(*masks.shifted), rounds.weights, d.y, d.z, d.z * d.z, *shifted);
    }
    return polynomials;
}

void final_round(const range::PublicParameters& pp,
                 const range::Proof& proof,
                 const std::optional<range::Proof>& shifted,
                 Rounds& rounds,
                 std::ostringstream& transcript) {
    transcript << proof.t1 << proof.t2;
    if (shifted) {
        transcript << shifted->t1 << shifted->t2;
    }

    // Derive x_1 for the index polynomials, followed by x_2 for the range polynomial. 
    // A second range proof has its own evaluation challenge.
    rounds.selector_x = next(transcript, *pp.ring_ctx);
    rounds.value.x = next(transcript, *pp.ring_ctx);
    if (shifted) {
        rounds.shifted->x = next(transcript, *pp.ring_ctx);
    }
}

void respond(const range::PublicParameters& pp,
             Polynomials&& polynomials,
             const Rounds& rounds,
             const ZnElement& blinding,
             range::Proof& proof,
             std::optional<range::Proof>& shifted,
             std::string_view context) {
    const auto& c = rounds.value;
    range::detail::respond(pp, std::move(polynomials.value), blinding, c.y, c.z, c.x,
                           proof, std::string(context) + "/value");
    if (shifted) {
        const auto& d = *rounds.shifted;
        range::detail::respond(pp, std::move(*polynomials.shifted), blinding, d.y, d.z,
                               d.x, *shifted, std::string(context) + "/shifted");
    }
}

bool verify(const range::PublicParameters& pp,
            const Rounds& rounds,
            std::vector<const ECPoint*>& points,
            ScalarVector& scalars,
            const range::Proof& proof,
            const std::optional<range::Proof>& shifted,
            std::string_view context) {
    const auto& c = rounds.value;
    if (!range::detail::verify_embedded(pp, points, scalars, rounds.weights, c.y, c.z,
                                        c.x, proof, std::string(context) + "/value")) {
        return false;
    }
    if (!shifted) {
        return true;
    }

    // Subtracting h*sum_i w_i gives
    //
    //   V' = g*gamma + h*sum_i w_i*(v_i - 1).
    //
    // The shifted commitment has the same blinding factor gamma.
    ZnElement sum = pp.ring_ctx->get_zero();
    for (const auto& weight : rounds.weights) {
        sum += weight;
    }
    points.push_back(&pp.h);
    scalars.push_back(-sum);
    const auto& d = *rounds.shifted;
    return range::detail::verify_embedded(pp, points, scalars, rounds.weights, d.y, d.z,
                                          d.x, *shifted, std::string(context) + "/shifted");
}

} // namespace detail

} // namespace taihang::zkp::koon::homogeneous_range
