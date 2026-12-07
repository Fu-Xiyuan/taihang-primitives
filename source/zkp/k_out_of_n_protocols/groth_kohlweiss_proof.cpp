/****************************************************************************
 * @file      groth_kohlweiss_proof.cpp
 * @brief     Standard GK one-out-of-many proof for commitment openings.
 *****************************************************************************/

#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>

#include <stdexcept>

#include <taihang/utility/arithmetic.hpp>

namespace taihang::zkp::koon::groth_kohlweiss {
namespace {

bool valid_parameters(const PublicParameters& pp) {
    const homogeneous::PublicParameters& core = pp.homogeneous_koon;
    return core.statement_count >= 2 &&
           taihang::arithmetic::is_pow2(core.statement_count) &&
           core.threshold == 1 && core.index_bits > 0 &&
           core.vector_g.size() == core.statement_count &&
           core.vector_h.size() == core.statement_count;
}

} // namespace

PublicParameters setup(int curve_id, std::size_t statement_count) {
    return {homogeneous::setup(curve_id, statement_count, 1)};
}

Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context) {
    if (!valid_parameters(pp)) {
        throw std::invalid_argument("GK one-out-of-many parameters must have threshold one");
    }
    homogeneous::Witness core_witness{
        {witness.index}, {witness.value}, {witness.randomness}
    };
    return homogeneous::prove(
        pp.homogeneous_koon, statement, core_witness, context);
}

bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context) {
    if (!valid_parameters(pp)) {
        return false;
    }
    return homogeneous::verify(
        pp.homogeneous_koon, statement, proof, context);
}

} // namespace taihang::zkp::koon::groth_kohlweiss
