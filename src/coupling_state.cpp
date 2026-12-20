#include <eoncardiocoupling/full_field.hpp>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <utility>

namespace eon::cardio::coupling {
namespace {
using Models = std::vector<std::unique_ptr<Model>>;
using PortMap = std::vector<std::vector<std::size_t>>;

void initialize(const Models& models, const std::vector<Junction>& junctions,
                double time, PortMap& map, Vector& pressures) {
    if (models.empty() || junctions.empty() || !std::isfinite(time) || time < 0)
        throw std::invalid_argument("Empty coupling topology or invalid start time");
    const auto missing = junctions.size();
    map.reserve(models.size());
    for (const auto& model : models) {
        if (!model || !model->port_count()) throw std::invalid_argument("Null or portless model");
        model->validate_checkpoint_time(time);
        map.emplace_back(model->port_count(), missing);
    }
    pressures.reserve(junctions.size());
    std::set<std::string> names;
    for (std::size_t j = 0; j < junctions.size(); ++j) {
        const auto& node = junctions[j];
        if (node.name.empty() || !names.insert(node.name).second ||
            node.ports.size() < 2 || !std::isfinite(node.initial_pressure_pa))
            throw std::invalid_argument("Invalid junction name, degree or pressure");
        pressures.push_back(node.initial_pressure_pa);
        for (auto p : node.ports) {
            if (p.model >= map.size() || p.port >= map[p.model].size())
                throw std::invalid_argument("Junction endpoint out of range");
            auto& index = map[p.model][p.port];
            if (index != missing) throw std::invalid_argument("Port connected more than once");
            index = j;
        }
    }
    for (const auto& ports : map)
        for (auto j : ports) if (j == missing) throw std::invalid_argument("Unconnected coupling port");
}

Models clone_models(const Models& models, const PortMap& map, double time) {
    Models copies;
    copies.reserve(models.size());
    for (std::size_t i = 0; i < models.size(); ++i) {
        auto copy = models[i]->clone();
        if (!copy || copy->port_count() != map[i].size() ||
            (dynamic_cast<const FullFieldModel*>(models[i].get()) &&
             !dynamic_cast<const FullFieldModel*>(copy.get())))
            throw std::logic_error("Model clone contract violated");
        copy->validate_checkpoint_time(time);
        copies.push_back(std::move(copy));
    }
    return copies;
}

// The two solvers share the outer record layout, but their payloads are
// intentionally distinguished by the original format tags.
void save(std::ostream& out, const char* tag, const std::vector<Junction>& junctions,
          const Models& models, const Vector& pressures, double time) {
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s << std::setprecision(std::numeric_limits<double>::max_digits10);
    s << tag << " 1 " << time << ' ' << junctions.size() << ' ' << models.size() << '\n';
    for (std::size_t j = 0; j < junctions.size(); ++j) {
        const auto& x = junctions[j];
        s << std::quoted(x.name) << ' ' << pressures[j] << ' ' << x.ports.size();
        for (auto p : x.ports) s << ' ' << p.model << ' ' << p.port;
        s << '\n';
    }
    for (const auto& model : models) {
        model->validate_checkpoint_time(time);
        s << std::quoted(model->checkpoint()) << '\n';
    }
    if (!s) throw std::runtime_error("Checkpoint serialization failed");
    const auto data = s.str();
    out.write(data.data(), static_cast<std::streamsize>(data.size()));
    if (!out) throw std::runtime_error("Checkpoint write failed");
}

bool read_quoted(std::istream& in, std::string& value) {
    // std::quoted alone also accepts an unquoted whitespace-delimited token.
    in >> std::ws;
    return in.peek() == '"' && (in >> std::quoted(value));
}

void restore(std::istream& in, const char* tag, const std::vector<Junction>& junctions,
             const PortMap& map, Models& models, Vector& pressures, double& time) {
    struct LocaleGuard {
        std::istream& stream;
        std::locale previous;
        ~LocaleGuard() noexcept { try { stream.imbue(previous); } catch (...) {} }
    } guard{in, in.getloc()};
    in.imbue(std::locale::classic());
    std::string magic;
    int version = 0;
    double t = 0;
    std::size_t nj = 0, nm = 0;
    if (!(in >> magic >> version >> t >> nj >> nm) || magic != tag || version != 1 ||
        !std::isfinite(t) || t < 0 || nj != junctions.size() || nm != models.size())
        throw std::invalid_argument("Incompatible coupling checkpoint");
    Vector pressure(nj);
    for (std::size_t j = 0; j < nj; ++j) {
        std::string name;
        std::size_t count = 0;
        const auto& x = junctions[j];
        if (!read_quoted(in, name) || !(in >> pressure[j] >> count) || name != x.name ||
            !std::isfinite(pressure[j]) || count != x.ports.size())
            throw std::invalid_argument("Checkpoint junction mismatch");
        for (auto expected : x.ports) {
            Endpoint p{};
            if (!(in >> p.model >> p.port) || p.model != expected.model || p.port != expected.port)
                throw std::invalid_argument("Checkpoint topology mismatch");
        }
    }

    auto candidate = clone_models(models, map, time);
    for (std::size_t i = 0; i < nm; ++i) {
        auto& model = candidate[i];
        std::string payload;
        if (!read_quoted(in, payload)) throw std::invalid_argument("Invalid checkpoint payload");
        model->restore_checkpoint(payload);
        if (model->port_count() != map[i].size())
            throw std::invalid_argument("Checkpoint changed port count");
        model->validate_checkpoint_time(t);
    }
    in >> std::ws;
    if (in.bad() || !in.eof()) throw std::invalid_argument("Trailing or unreadable checkpoint data");
    models.swap(candidate);
    pressures.swap(pressure);
    time = t;
}
} // namespace

Coupler::Coupler(Models models, std::vector<Junction> junctions, double time)
    : models_(std::move(models)), junctions_(std::move(junctions)), time_(time) {
    initialize(models_, junctions_, time_, port_to_junction_, pressure_);
}

FullFieldCoupler::FullFieldCoupler(Models models, std::vector<Junction> junctions, double time)
    : models_(std::move(models)), junctions_(std::move(junctions)), time_(time) {
    for (const auto& model : models_)
        if (!dynamic_cast<const FullFieldModel*>(model.get()))
            throw std::invalid_argument("Backend does not expose full-field equations");
    initialize(models_, junctions_, time_, map_, pressure_);
}

Coupler Coupler::clone() const {
    Coupler copy(clone_models(models_, port_to_junction_, time_), junctions_, time_);
    copy.pressure_ = pressure_;
    return copy;
}

FullFieldCoupler FullFieldCoupler::clone() const {
    FullFieldCoupler copy(clone_models(models_, map_, time_), junctions_, time_);
    copy.pressure_ = pressure_;
    return copy;
}

void Coupler::save_checkpoint(std::ostream& out) const {
    save(out, "EONCOUPLE", junctions_, models_, pressure_, time_);
}
void FullFieldCoupler::save_checkpoint(std::ostream& out) const {
    save(out, "EONFULLFIELD", junctions_, models_, pressure_, time_);
}
void Coupler::load_checkpoint(std::istream& in) {
    restore(in, "EONCOUPLE", junctions_, port_to_junction_, models_, pressure_, time_);
}
void FullFieldCoupler::load_checkpoint(std::istream& in) {
    restore(in, "EONFULLFIELD", junctions_, map_, models_, pressure_, time_);
}
} // namespace eon::cardio::coupling
