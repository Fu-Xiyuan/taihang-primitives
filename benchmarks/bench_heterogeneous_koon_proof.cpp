/****************************************************************************
 * @file      bench_heterogeneous_koon_proof.cpp
 * @brief     Benchmark suite for heterogeneous k-out-of-n proofs.
 *
 * Each homomorphism has one input and one output. 
 * Setup and statement generation are outside the timed region. 
 * The same statement and witness are used for all thread counts.
 *****************************************************************************/

#include <omp.h>
#include <openssl/obj_mac.h>

#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include <taihang/common/config.hpp>
#include <taihang/system/cpu.hpp>
#include <taihang/zkp/k_out_of_n_protocols/heterogeneous_koon_proof.hpp>

namespace {

using namespace taihang;
namespace protocol = zkp::koon::heterogeneous;

using Clock = std::chrono::steady_clock;
using Milliseconds = std::chrono::duration<double, std::milli>;

constexpr int kCurveId = NID_X9_62_prime256v1;
constexpr std::string_view kContext = "koon-benchmark";
constexpr std::array<std::size_t, 3> kStatementCounts = {32, 64, 128};
constexpr std::array<std::size_t, 3> kThresholds = {1, 4, 8};
constexpr std::array<int, 4> kThreadCounts = {1, 2, 4, 8};

struct Workload {
    protocol::Witness witness;
    protocol::Statement statement;
};

struct Result {
    double prove_ms;
    double verify_ms;
    std::size_t proof_bytes;
};

std::size_t parse_count(std::string_view value, bool allow_zero) {
    std::size_t count = 0;
    const auto end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, count);
    if (parsed.ec != std::errc{} || parsed.ptr != end || (!allow_zero && count == 0)) {
        throw std::invalid_argument(allow_zero ? "warmups must be a nonnegative integer"
                                               : "iterations must be a positive integer");
    }
    return count;
}

void set_threads(int count) {
    config::thread_num = count;
    omp_set_dynamic(0);
    omp_set_num_threads(count);
}

// The ACF benchmark uses the same discrete-log statements.
Workload make_workload(const protocol::PublicParameters& pp) {
    const std::size_t n = pp.statement_count;
    const std::size_t k = pp.threshold;
    const auto& group = pp.commitment.group_ctx;
    const auto& ring = pp.commitment.ring_ctx;
    const ECPoint base = group->get_generator();
    protocol::Witness witness;
    protocol::Statement statement;

    // Setting F_j(x) = g*x gives the common-base discrete-log relation. The
    // prover knows the last k preimages.
    for (std::size_t j = 0; j < n; ++j) {
        statement.bases.push_back({base});
        statement.outputs.push_back({hash_to_curve_standard(
            "taihang/koon-benchmark/point/" + std::to_string(j),
            "TAIHANG-PROTOCOLS-V01-P256_XMD:SHA-256_SSWU_RO_", *group)});
    }
    for (std::size_t i = 0; i < k; ++i) {
        const std::size_t index = n - 1 - i;
        witness.indices.push_back(index);
        witness.openings.push_back({hash_to_zn(
            "taihang/koon-benchmark/secret/" + std::to_string(index), *ring)});
        statement.outputs[index][0] = base * witness.openings.back()[0];
    }
    return {std::move(witness), std::move(statement)};
}

// Verify each generated proof outside the timed region. The verification
// benchmark uses the last proof on the same public statement.
Result measure(const protocol::PublicParameters& pp,
               const Workload& inputs,
               std::size_t iterations,
               std::size_t warmups) {
    auto proof = protocol::initialize_proof(pp);
    auto check = [&] {
        if (!protocol::verify(pp, inputs.statement, proof, kContext)) {
            throw std::runtime_error("proof verification failed");
        }
    };
    auto generate = [&] {
        proof = protocol::prove(pp, inputs.statement, inputs.witness, kContext);
    };
    for (std::size_t i = 0; i < warmups; ++i) {
        generate();
        check();
    }
    double prove_ms = 0;
    for (std::size_t i = 0; i < iterations; ++i) {
        const auto start = Clock::now();
        generate();
        prove_ms += Milliseconds(Clock::now() - start).count();
        check();
    }
    for (std::size_t i = 0; i < warmups; ++i) {
        check();
    }
    const auto start = Clock::now();
    for (std::size_t i = 0; i < iterations; ++i) {
        check();
    }
    const double verify_ms = Milliseconds(Clock::now() - start).count();

    // Include the length fields in the serialized proof size.
    auto decoded = protocol::initialize_proof(pp);
    std::stringstream stream;
    if (!(stream << proof) || !(stream >> decoded) || decoded != proof ||
        stream.peek() != std::char_traits<char>::eof() ||
        !protocol::verify(pp, inputs.statement, decoded, kContext)) {
        throw std::runtime_error("proof round trip failed");
    }
    const auto samples = static_cast<double>(iterations);
    return {prove_ms / samples, verify_ms / samples, stream.view().size()};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc > 3) {
        std::cerr << "Usage: " << argv[0] << " [iterations] [warmups]\n";
        return EXIT_FAILURE;
    }
    try {
        const auto iterations = argc > 1 ? parse_count(argv[1], false) : 10;
        const auto warmups = argc > 2 ? parse_count(argv[2], true) : 1;
        std::cout << "Taihang Heterogeneous Koon benchmark on P-256\n"
                  << "Common-base discrete logarithms, one input and one output per map\n"
                  << "Physical CPU cores  " << system::get_physical_core_count() << '\n'
                  << "Warmups per operation  " << warmups << '\n'
                  << "Measured calls per operation  " << iterations << '\n'
                  << "Proof size includes stream framing. Times exclude setup and encoding.\n\n"
                  << std::setw(6) << "n" << std::setw(6) << "k" << std::setw(10) << "Threads"
                  << std::setw(14) << "Prove(ms)" << std::setw(12) << "Prove(x)"
                  << std::setw(14) << "Verify(ms)" << std::setw(12) << "Verify(x)"
                  << std::setw(16) << "Proof(bytes)" << std::setw(10) << "Status" << '\n'
                  << std::fixed << std::setprecision(3);
        for (const auto n : kStatementCounts) {
            for (const auto k : kThresholds) {
                set_threads(1);
                const auto pp = protocol::setup(kCurveId, n, k, 1, 1);
                const auto inputs = make_workload(pp);
                Result baseline{};
                for (const auto threads : kThreadCounts) {
                    set_threads(threads);
                    const auto result = measure(pp, inputs, iterations, warmups);
                    if (threads == 1) {
                        baseline = result;
                    }
                    std::cout << std::setw(6) << n << std::setw(6) << k << std::setw(10) << threads
                              << std::setw(14) << result.prove_ms
                              << std::setw(12) << baseline.prove_ms / result.prove_ms
                              << std::setw(14) << result.verify_ms
                              << std::setw(12) << baseline.verify_ms / result.verify_ms
                              << std::setw(16) << result.proof_bytes
                              << std::setw(10) << "PASS" << '\n';
                }
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
