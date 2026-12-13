/****************************************************************************
 * @file      homogeneous_koon_range_proof.hpp
 * @brief     Homogeneous Koon proof of commitment openings in a prescribed range.
 *****************************************************************************/

#ifndef TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP
#define TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP

#include <iosfwd>
#include <string_view>
#include <vector>

#include <taihang/zkp/sigma_protocols/aggregate_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/subset_aggregation_proof.hpp>

namespace taihang::zkp::koon::homogeneous_range {

/** @brief Parameters for hidden subset selection followed by aggregate range proof. */
struct PublicParameters {
    /// Parameters for selecting and aggregating the hidden commitment subset.
    nizk::subset_aggregation::PublicParameters subset;

    /// Parameters proving the selected values lie in the configured range.
    nizk::aggregate_range::PublicParameters range;
};

/** @brief Public commitment list in the same order as the subset indices. */
struct Statement {
    std::vector<ECPoint> commitments;
};

/** @brief Openings for the selected commitments, in indices order. */
struct Witness {
    /// Distinct zero-based positions selected from Statement::commitments.
    std::vector<std::size_t> indices;

    /// Values and commitment randomness corresponding to indices.
    std::vector<ZnElement> values;
    std::vector<ZnElement> randomness;
};

/** @brief Hidden subset proof composed with the aggregate range proof. */
struct Proof {
    nizk::subset_aggregation::Proof subset;
    nizk::aggregate_range::Proof range;
    bool operator==(const Proof& other) const;
    bool operator!=(const Proof& other) const { return !(*this == other); }
    friend std::ostream& operator<<(std::ostream& os, const Proof& proof);
    /** @note Preinitialize both subproofs using their expected dimensions and contexts. */
    friend std::istream& operator>>(std::istream& is, Proof& proof);
};

/**
 * @brief Set up the hidden-subset range proof.
 * @note statement_count must be a power of two at least two. The threshold
 * lies in [1, statement_count], and range_bits must be a power of two.
 */
PublicParameters setup(int curve_id,
                       std::size_t statement_count,
                       std::size_t threshold,
                       std::size_t range_bits);

/**
 * @brief Prove the selected commitment openings lie in [0, 2^range_bits).
 * @note Witness indices, values, and randomness must have matching lengths.
 */
Proof prove(const PublicParameters& pp,
            const Statement& statement,
            const Witness& witness,
            std::string_view context = {});

/** @brief Verify the hidden subset selection and its aggregate range proof. */
bool verify(const PublicParameters& pp,
            const Statement& statement,
            const Proof& proof,
            std::string_view context = {});

} // namespace taihang::zkp::koon::homogeneous_range
#endif // TAIHANG_PROTOCOLS_ZKP_KOON_HOMOGENEOUS_KOON_RANGE_PROOF_HPP
