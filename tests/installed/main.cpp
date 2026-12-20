#include <eoncardiocoupling/csr_field.hpp>
#include <eoncardiocoupling/fsi_field_partition.hpp>
#include <eoncardiocoupling/storage_port.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <eoncardiocoupling/full_field_periodic.hpp>
#include <cmath>
#include <utility>
#ifdef TEST_DISTRIBUTED
#include <eoncardiocoupling/team_coupler.hpp>
#include <eoncardiocoupling/distributed_full_field.hpp>
#endif

int main() {
    using namespace eon::cardio::coupling;
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<Resistor>(1e8, 10000.));
    models.push_back(std::make_unique<Resistor>(1e8, 6000.));
    Coupler c(std::move(models), {{"j", {{0,0},{1,0}}, 5000.}});
    auto step = c.step(.01);
    return std::abs(step.pressure_pa.at(0) - 8000.) < 1e-6 ? 0 : 1;
}
