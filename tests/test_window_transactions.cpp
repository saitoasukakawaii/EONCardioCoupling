#include <eoncardiocoupling/coupling.hpp>
#include <cmath>
#include <iostream>
#include <locale>
#include <sstream>
#include <utility>

using namespace eon::cardio::coupling;
namespace {
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template<class Exception, class F>
void rejects(F f, const char* message) {
    try { f(); } catch (const Exception&) { return; }
    throw std::runtime_error(message);
}

enum class Fault { none, stale_clone, wrong_end, ports, retry, second_half };
class Probe final : public Model {
    Fault fault_;
    int* clones_;
    double rate_, time_ = 0.;
    std::size_t ports_ = 1;
public:
    Probe(Fault fault, int* clones, double rate) : fault_(fault), clones_(clones), rate_(rate) {}
    std::size_t port_count() const noexcept override { return ports_; }
    std::unique_ptr<Model> clone() const override {
        if (clones_) ++*clones_;
        auto copy = std::make_unique<Probe>(*this);
        if (fault_ == Fault::stale_clone) copy->time_ += 1.;
        return copy;
    }
    void validate_checkpoint_time(double t) const override {
        if (t != time_) throw std::invalid_argument("Probe clock");
    }
    Vector advance(double t, double h, const Vector&) override {
        if (fault_ == Fault::retry || (fault_ == Fault::second_half && t > 0.))
            throw TrialFailure("Probe rejected step");
        if (fault_ == Fault::ports) ++ports_;
        time_ = t + h + (fault_ == Fault::wrong_end ? 1. : 0.);
        return {h * rate_};
    }
    std::string checkpoint() const override { return std::to_string(time_); }
    void restore_checkpoint(const std::string& payload) override {
        if (payload == "resize") { ++ports_; time_ = .25; }
        else time_ = std::stod(payload);
    }
};

Coupler pair_of_probes(Fault a, Fault b, int* clones = nullptr, double time = 0.) {
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<Probe>(a, clones, 1e-5));
    models.push_back(std::make_unique<Probe>(b, clones, -1e-5));
    return Coupler(std::move(models), {{"joint", {{0,0},{1,0}}, 1.5}}, time);
}

void unchanged(const Coupler& c) {
    require(c.time_s() == 0. && c.pressure_pa() == Vector{1.5}, "Changed outer state");
    for (int i = 0; i < 2; ++i) {
        c.model(i).validate_checkpoint_time(0.);
        require(c.model(i).port_count() == 1, "Changed port map");
    }
}

void check_trials() {
    rejects<std::invalid_argument>([] { pair_of_probes(Fault::none, Fault::none, nullptr, 1.); },
                                   "Wrong initial clock accepted");
    for (auto fault : {Fault::ports, Fault::stale_clone, Fault::wrong_end}) {
        auto c = pair_of_probes(Fault::none, fault);
        rejects<std::logic_error>([&] { c.step_with_retry(1., .1); }, "Invalid trial published");
        unchanged(c);
    }

    auto c = pair_of_probes(Fault::retry, Fault::ports);
    Options options;
    options.parallel_models = 2;
    rejects<std::logic_error>([&] { c.step_with_retry(1., .1, options); },
                              "Retryable failure hid concurrent port change");
    unchanged(c);
}

void check_adaptive() {
    int clones = 0;
    auto c = pair_of_probes(Fault::none, Fault::none, &clones);
    const auto report = c.step_adaptive(1., 1.);
    require(clones == 6 && report.model_trials == 6 && report.trial_evaluations == 3,
            "Expected only the six required trial clones");
    require(report.start_s == 0. && report.end_s == 1. && report.inward_volume_m3[0][0] == 1e-5,
            "Wrong aggregate adaptive report");
    for (int i = 0; i < 2; ++i) c.model(i).validate_checkpoint_time(1.);
    auto fail = pair_of_probes(Fault::none, Fault::second_half);
    rejects<TrialFailure>([&] { fail.step_adaptive(1., .5); }, "Failed half step published");
    unchanged(fail);
}

// Both ports alias one junction. The initial pressure lies on the upper
// admissible boundary, so each local FD column needs a negative perturbation.
class BoundedPair final : public Model {
public:
    std::size_t port_count() const noexcept override { return 2; }
    std::unique_ptr<Model> clone() const override { return std::make_unique<BoundedPair>(*this); }
    Vector advance(double, double h, const Vector& p) override {
        if (p[0] > 10000. || p[1] > 10000.) throw TrialFailure("Above range");
        return {h * (2. * p[0] - p[1] - 6000.) / 1e8,
                h * (2. * p[1] - p[0] - 8000.) / 1e8};
    }
};

void check_local_columns() {
    for (auto method : {LinearSolver::dense, LinearSolver::sparse_gmres}) {
        std::vector<std::unique_ptr<Model>> models;
        models.push_back(std::make_unique<BoundedPair>());
        Coupler c(std::move(models), {{"alias", {{0,0},{0,1}}, 10000.}});
        Options o;
        o.linear_solver = method;
        const auto r = c.step(.01, o);
        require(std::abs(r.pressure_pa[0] - 7000.) < 1e-5 && r.model_trials == 6 &&
                r.trial_evaluations == 2, "Incorrect local FD fallback or repeated-port assembly");
    }
}

void check_published_sum() {
    // Adding the tiny contribution between the two large ones rounds it away
    // in model order, but it survives in the declared junction order.
    std::vector<std::unique_ptr<Model>> models;
    for (double v : {1., 1e-17, -1.}) models.push_back(std::make_unique<Probe>(Fault::none, nullptr, v));
    Coupler c(std::move(models), {{"cancellation", {{0,0},{2,0},{1,0}}, 1.5}});
    Options o;
    o.abs_flow_tol = 1e-18;
    o.rel_flow_tol = 0.;
    rejects<TrialFailure>([&] { c.step(1., o); }, "Published an out-of-budget ledger");
    unchanged(c);
}

class Comma : public std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
};
void check_restart() {
    auto c = pair_of_probes(Fault::none, Fault::none);
    auto source = c.clone();
    source.step(.25);
    std::ostringstream out;
    out.width(200);
    source.save_checkpoint(out);
    const auto text = out.str();
    require(text.find("EONCOUPLE 1 0.25 ") == 0, "Output formatting broke checkpoint");
    const std::locale comma(std::locale::classic(), new Comma);
    auto reject = [&](std::string data) {
        std::istringstream in(data);
        in.imbue(comma);
        rejects<std::invalid_argument>([&] { c.load_checkpoint(in); }, "Bad restart accepted");
        require(in.getloc() == comma, "Failed restore changed stream locale");
        unchanged(c);
    };
    auto malformed = text;
    malformed.replace(text.find("\"joint\""), 7, "joint");
    reject(malformed);
    malformed = text;
    malformed.replace(text.rfind("\"0.250000\""), 10, "0.250000");
    reject(malformed);
    malformed = text;
    malformed.replace(text.rfind("\"0.250000\""), 10, "\"resize\"");
    reject(malformed);
    reject(text + "extra");
    std::istringstream in(text);
    in.imbue(comma);
    c.load_checkpoint(in);
    require(in.getloc() == comma && c.time_s() == .25 && c.pressure_pa() == source.pressure_pa(),
            "Valid restart under non-classic locale failed");
    c.model(1).validate_checkpoint_time(.25);
}
} // namespace

int main() try {
    check_trials();
    check_adaptive();
    check_local_columns();
    check_published_sum();
    check_restart();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
