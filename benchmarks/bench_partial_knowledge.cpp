/****************************************************************************
 * @file      bench_partial_knowledge.cpp
 * @brief     Benchmark suite for proofs of partial knowledge.
 *
 * The benchmark measures proof generation and verification separately.
 * Public-parameter setup, statement construction, and serialization 
 * are outside the timed regions.
 *****************************************************************************/

#include <omp.h>
#include <openssl/obj_mac.h>

#include <bit>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <taihang/common/config.hpp>
#include <taihang/pke/twisted_elgamal.hpp>
#include <taihang/zkp/k_out_of_n_protocols/any_out_of_many_proof.hpp>
#include <taihang/zkp/k_out_of_n_protocols/groth_kohlweiss_proof.hpp>
#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_1oon_range_proof.hpp>
#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_range_proof.hpp>
#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_noon_proof.hpp>
#include <taihang/zkp/k_out_of_n_protocols/homogeneous_1oon_range_proof.hpp>
#include <taihang/zkp/range_proofs/aggregate_range_proof.hpp>
#include <taihang/zkp/sigma_protocols/fixed_weight_binary_vector_proof.hpp>
#include <taihang/zkp/sigma_protocols/twisted_elgamal_batch_well_formedness_proof.hpp>

namespace {

using namespace taihang;
namespace binary = zkp::nizk::fixed_weight_binary_vector;
namespace gk = zkp::koon::groth_kohlweiss;
namespace any = zkp::koon::any_out_of_many;
namespace debit = zkp::koon::homogeneous_1oon_range;
namespace sender = zkp::koon::heterogeneous_1oon_range;
namespace maps = zkp::koon::heterogeneous_range;
namespace all = zkp::koon::heterogeneous_noon;
namespace aggregate = zkp::range_proofs::aggregate_range;
namespace formation = zkp::nizk::twisted_elgamal_batch_well_formedness;
namespace encryption = pke::twisted_elgamal;
using Clock = std::chrono::steady_clock;
using Milliseconds = std::chrono::duration<double, std::milli>;

constexpr int kCurve = NID_X9_62_prime256v1;
constexpr std::size_t kBits = 32;

struct Benchmark {
    std::size_t iterations;
    std::size_t n;
    std::size_t k;

    template <class Parameters, class Statement, class Witness>
    void run(std::string_view name,
             std::optional<std::size_t> selected,
             std::optional<std::size_t> range_values,
             const Parameters& pp,
             const Statement& statement,
             const Witness& witness) const {
        double prove_ms = 0;
        double verify_ms = 0;
        auto proof = initialize_proof(pp);
        for (std::size_t i = 0; i < iterations; ++i) {
            const auto start = Clock::now();
            proof = prove(pp, statement, witness, name);
            const auto generated = Clock::now();
            const bool valid = verify(pp, statement, proof, name);
            const auto verified = Clock::now();
            if (!valid) {
                throw std::runtime_error("proof verification failed");
            }
            prove_ms += Milliseconds(generated - start).count();
            verify_ms += Milliseconds(verified - generated).count();
        }
        std::stringstream wire;
        auto decoded = initialize_proof(pp);
        if (!(wire << proof) || !(wire >> decoded) || decoded != proof ||
            wire.peek() != std::char_traits<char>::eof() || !verify(pp, statement, decoded, name)) {
            throw std::runtime_error("proof round trip failed");
        }
        // The number of selected indices and the number of range proof inputs need not equal the threshold k.
        std::cout << name << ',' << n << ',' << k << ',';
        if (selected) {
            std::cout << *selected;
        }
        std::cout << ',';
        if (range_values) {
            std::cout << *range_values;
        }
        const auto samples = static_cast<double>(iterations);
        std::cout << ',' << prove_ms / samples << ',' << verify_ms / samples << ','
                  << wire.view().size() << ",PASS\n";
    }
};

void zero_openings(const Benchmark& bench) {
    const auto gk_pp = gk::setup(kCurve, bench.n);
    const gk::Witness one{bench.n - 1, gk_pp.ring_ctx->gen_random()};
    gk::Statement points{gk_pp.group_ctx->gen_random(bench.n)};
    points.commitments[one.index] = gk_pp.g * one.randomness;
    bench.run("groth_kohlweiss", 1, std::nullopt, gk_pp, points, one);

    const auto pp = any::setup(kCurve, bench.n);
    any::Statement statement{pp.group_ctx->gen_random(bench.n), bench.k};
    any::Witness witness;
    witness.bits.assign(bench.n, pp.ring_ctx->get_zero());
    witness.randomness = gen_random_znelement_vector(pp.ring_ctx, bench.k);
    for (std::size_t i = 0; i < bench.k; ++i) {
        witness.bits[i] = pp.ring_ctx->get_one();
        statement.commitments[i] = pp.g * witness.randomness[i];
    }
    bench.run("any_out_of_many", bench.k, std::nullopt, pp, statement, witness);
}

// The two 1-out-of-n range proofs take the same commitment S as public input.
// Neither serialized proof includes S.
void one_out_of_n(const Benchmark& bench) {
    const auto pp = debit::setup(kCurve, bench.n, kBits, debit::Interval::Positive);
    const auto& sp = pp.selector;
    const auto [selector, opening] = binary::commit_selector(sp, bench.n - 1);
    const ZnElement amount(sp.ring_ctx, BigInt(std::uint64_t{17}));
    debit::Witness payment{opening, amount, sp.ring_ctx->gen_random()};
    debit::Statement commitments{sp.group_ctx->gen_random(bench.n), selector};
    commitments.commitments[opening.index] = ec_point_msm(sp.g, payment.randomness, sp.h, amount);
    bench.run("homogeneous_1oon_range", 1, 1, pp, commitments, payment);

    const auto sender_pp = sender::setup(sp, kBits, 1);
    sender::Statement statement;
    statement.selector = selector;
    const sender::Witness witness{opening, {sp.ring_ctx->gen_random(), amount}};
    for (std::size_t i = 0; i < bench.n; ++i) {
        statement.bases.push_back({sp.vector_g[i], sp.vector_h[i], sp.g, sp.h});
        statement.outputs.push_back({sp.h, sp.g});
    }
    const auto& row = statement.bases[opening.index];
    for (std::size_t j = 0; j < 2; ++j) {
        statement.outputs[opening.index][j] = ec_point_msm(
            row[2 * j], witness.preimage[0], row[2 * j + 1], amount);
    }
    bench.run("heterogeneous_1oon_range", 1, 1, sender_pp, statement, witness);
}

void linear_maps(const Benchmark& bench) {
    const auto pp = maps::setup(kCurve, bench.n, bench.k, 2, 2, kBits, 1);
    const auto& cp = pp.core.commitment;
    const auto noon_pp = all::setup(cp.group_ctx, cp.ring_ctx, bench.n, 2, 2);
    maps::Statement statement;
    maps::Witness selected;
    all::Witness every;

    // The k-out-of-n proof bounds the second input of each selected homomorphism. 
    // The n-out-of-n proof uses all preimages of the same homomorphisms.
    for (std::size_t i = 0; i < bench.n; ++i) {
        const auto row = cp.group_ctx->gen_random(4);
        const auto value = cp.ring_ctx->get_one();
        const auto mask = cp.ring_ctx->gen_random();
        statement.bases.push_back(row);
        statement.outputs.push_back({ec_point_msm(row[0], mask, row[1], value),
                                     ec_point_msm(row[2], mask, row[3], value)});
        every.openings.push_back({mask, value});
        if (i < bench.k) {
            selected.indices.push_back(i);
            selected.openings.push_back({mask, value});
            selected.randomness.push_back(cp.ring_ctx->gen_random());
        }
    }
    bench.run("heterogeneous_koon_range", bench.k, bench.n, pp, statement, selected);
    bench.run("heterogeneous_noon", bench.n, std::nullopt, noon_pp, statement, every);
}

void subproofs(const Benchmark& bench) {
    // With unit weights the aggregate commits to the sum of k ones.
    const auto range = aggregate::setup(kCurve, kBits, bench.k);
    const auto one = range.ring_ctx->get_one();
    const aggregate::Witness opening{std::vector<ZnElement>(bench.k, one),
                                     range.ring_ctx->gen_random()};
    aggregate::Statement sum{range.g * opening.randomness, {}};
    for (std::size_t i = 0; i < bench.k; ++i) {
        sum.weights.push_back(one);
        sum.aggregate = sum.aggregate + range.h;
    }
    bench.run("aggregate_range", std::nullopt, bench.k, range, sum, opening);

    const auto enc = encryption::setup(kCurve, kBits);
    const auto pp = formation::setup(enc, bench.n);
    formation::Statement statement;
    formation::Witness witness;
    for (std::size_t i = 0; i < bench.n; ++i) {
        const auto key = encryption::keygen(enc).first;
        statement.public_keys.push_back(key.y);
        witness.values.push_back(enc.ring_ctx->get_one());
        witness.randomness.push_back(enc.ring_ctx->gen_random());
        statement.transfers.push_back(encryption::encrypt(
            enc, key, witness.values.back(), witness.randomness.back()));
    }
    bench.run("batch_well_formedness", bench.n, std::nullopt, pp, statement, witness);
}

std::size_t number(std::string_view input) {
    std::size_t result = 0;
    const auto end = input.data() + input.size();
    const auto parsed = std::from_chars(input.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result == 0) {
        throw std::invalid_argument("expected a positive integer");
    }
    return result;
}

} // namespace

int main(int argc, char** argv) {
    try {
        const auto iterations = argc > 1 ? number(argv[1]) : 1;
        const auto n = argc > 2 ? number(argv[2]) : 16;
        const auto k = argc > 3 ? number(argv[3]) : n / 2;
        if (argc > 4 || n < 2 || !std::has_single_bit(n) || k > n) {
            throw std::invalid_argument("Usage: bench_partial_knowledge [iterations] [n] [k]");
        }
        config::thread_num = 1;
        omp_set_dynamic(0);
        omp_set_num_threads(1);
        const Benchmark bench{iterations, n, k};
        std::cout << std::fixed << std::setprecision(3)
                  << "protocol,n,input_k,selected_count,range_values,"
                     "prove_ms,verify_ms,proof_bytes,result\n";
        zero_openings(bench);
        one_out_of_n(bench);
        linear_maps(bench);
        subproofs(bench);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
