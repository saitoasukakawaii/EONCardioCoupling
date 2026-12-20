// Standalone microbenchmark for FullFieldOperator::apply in the default
// static library. Build separately so allocation tracking cannot affect the
// solver or its tests. Example from the repository root after a Release build:
// c++ -std=c++17 -O2 -Iinclude tools/benchmark_full_field.cpp build/libeoncardiocoupling.a -pthread -o build/benchmark_full_field
//
// Counts cumulative bytes requested via ordinary scalar operator new on this
// thread, including synthetic domain callbacks and the returned vector. This
// does not measure peak memory, native backend cost or Newton solve time.
// Compare builds using the same toolchain and standard library.
#include <eoncardiocoupling/full_field.hpp>
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <new>

using namespace eon::cardio::coupling;
namespace li = eon::cardio::coupling::linearization;
namespace {
struct Allocations {
    std::size_t bytes = 0, calls = 0;
};
thread_local Allocations totals;
constexpr std::size_t domains = 32, states = 8192;

li::FullFieldOperator make_operator() {
    li::DomainActions d;
    d.residual = Vector(states);
    d.volume = {0.};
    d.A = [](const Vector& x) { return x; };
    d.B = [](const Vector& p) { return Vector(states, p.at(0)); };
    d.C = [](const Vector& x) { return Vector{x.at(0)}; };
    d.D = [](const Vector& p) { return p; };
    return li::FullFieldOperator(
        std::vector<li::DomainActions>(domains, d),
        std::vector<std::vector<std::size_t>>(domains, {0}), 1,
        std::vector<FullFieldInitial>(domains, {Vector(states), Vector(states, 2.), Vector(states, 4.)}),
        5., 7.);
}

void verify(const Vector& y) {
    // Unit input scales to x=2, p=5. Each state row is (2+5)/4.
    // All ports share one pressure and contribute (2+5)/7 each.
    if (y.size() != domains * states + 1 || y.back() != static_cast<double>(domains) ||
        !std::all_of(y.begin(), y.end() - 1, [](double v) { return v == 1.75; }))
        throw std::runtime_error("Unexpected scaled full-field product");
}
} // namespace

void* operator new(std::size_t bytes) {
    auto* p = std::malloc(bytes ? bytes : 1);
    if (!p) throw std::bad_alloc();
    totals.bytes += bytes;
    ++totals.calls;
    return p;
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

int main() try {
    using Clock = std::chrono::steady_clock;
    constexpr int repeats = 40;
    const auto op = make_operator();
    const Vector input(op.size(), 1.);
    verify(op.apply(input));
    std::cout << "round,domains,states_per_domain,repeats,bytes_per_apply,calls_per_apply,ms_per_apply\n"
              << std::fixed << std::setprecision(3);
    for (int round = 1; round <= 4; ++round) {
        Allocations sum;
        std::chrono::duration<double, std::milli> elapsed{};
        for (int i = 0; i < repeats; ++i) {
            auto start = Clock::now();
            totals = {};
            const auto y = op.apply(input);
            sum.bytes += totals.bytes;
            sum.calls += totals.calls;
            elapsed += Clock::now() - start;
            verify(y);
        }
        std::cout << round << ',' << domains << ',' << states << ',' << repeats << ','
                  << static_cast<double>(sum.bytes) / repeats << ','
                  << static_cast<double>(sum.calls) / repeats << ','
                  << elapsed.count() / repeats << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
