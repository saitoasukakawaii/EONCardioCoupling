#include <eoncardiocoupling/reference_models.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace eon::cardio::coupling;
int main() {
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<Resistor>(2e7,12000));
    models.push_back(std::make_unique<LinearTube>(0.3,3e-4,1060,5,60,10000));
    models.push_back(std::make_unique<Windkessel>(2e7,1e-8,9e7,5000,10000));
    Coupler c(std::move(models),{{"inlet",{{0,0},{1,0}},10000},
                                 {"outlet",{{1,1},{2,0}},10000}});
    std::cout<<std::setprecision(12)<<"time_s,inlet_Pa,outlet_Pa,inlet_mL_s,outlet_mL_s,total_mass_error_mL\n";
    double max_error=0;
    for(int i=0;i<200;++i) {
        const auto r=c.step(0.001);
        const auto& a=dynamic_cast<const Resistor&>(c.model(0));
        const auto& b=dynamic_cast<const LinearTube&>(c.model(1));
        const auto& d=dynamic_cast<const Windkessel&>(c.model(2));
        const double residual=b.storage_change_m3()+d.storage_change_m3()+a.reservoir_volume_m3()+d.reservoir_volume_m3();
        max_error=std::max(max_error,std::abs(residual));
        const double h=r.end_s-r.start_s;
        std::cout<<r.end_s<<','<<r.pressure_pa[0]<<','<<r.pressure_pa[1]<<','
                 <<r.inward_volume_m3[1][0]/h/m3_per_ml<<','<<-r.inward_volume_m3[1][1]/h/m3_per_ml<<','
                 <<residual/m3_per_ml<<'\n';
    }
    std::cerr<<"max total mass error (mL): "<<max_error/m3_per_ml<<'\n';
    return std::isfinite(max_error)&&max_error<1e-11 ? 0:1;
}
