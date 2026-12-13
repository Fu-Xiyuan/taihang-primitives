/****************************************************************************
 * @file      heterogeneous_koon_range_proof.hpp
 * @brief     Heterogeneous Koon range proof with one delayed bridge aggregate.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP

#include <iosfwd>
#include <string_view>
#include <vector>

#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_proof.hpp>
#include <taihang/zkp/sigma_protocols/aggregate_range_proof.hpp>

namespace taihang::zkp::koon::heterogeneous_range {

/** @brief Core heterogeneous Koon parameters and its aggregate range parameters. */
struct PublicParameters {
    /// Core opening length includes one extra coordinate for bridge randomness.
    heterogeneous::PublicParameters core;
    nizk::aggregate_range::PublicParameters range;
};

using Statement = heterogeneous::Statement;
/** @brief Selected openings and their caller-supplied bridge randomness. */
struct Witness {
    std::vector<std::size_t> indices;
    std::vector<std::vector<ZnElement>> openings;
    std::vector<ZnElement> randomness;
};

/** @brief Heterogeneous Koon proof and delayed aggregate range proof. */
struct Proof {
    heterogeneous::Proof core;
    nizk::aggregate_range::DelayedProof range;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Initialize core with output_length+1 evaluations for the extra bridge equation. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Set up range constraints for coordinate zero of each selected opening.
 * @note statement_count must be a power of two. threshold is in
 * [1, statement_count], dimensions are positive, and range_bits is a power of two.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t opening_length,
                       std::size_t output_length,
                       std::size_t range_bits);

/**
 * @brief Prove the selected openings and range-constrain each first coordinate.
 * @note The witness must provide one bridge-randomness scalar per selected index.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the core selection proof and its delayed aggregate range bridge. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::heterogeneous_range
#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HETEROGENEOUS_KOON_RANGE_PROOF_HPP
