// Replay native 1D operators only. No full-field Newton or reduced solve.
#include "complex_continuation/flux.hpp"
#include <type_traits>

namespace {
template<class T> T read(std::istream& input) {
    T x{};
    require(bool(input>>x),"missing replay input");
    if constexpr(std::is_floating_point_v<T>) require(std::isfinite(x),"nonfinite replay input");
    return x;
}
using Network=eon::cardio1d::CoupledNetwork;
using Networks=std::map<std::size_t,std::unique_ptr<Network>>;

void replay_domain(Network& net,const Layout& l,std::size_t i,std::size_t k,
                   const char* side,double t,double end,std::istream& input,
                   std::ostream& cells,std::ostream& faces) {
    require(read<std::size_t>(input)==i && net.time()==t,"replay domain/clock");
    std::vector<eon::cardio1d::PortCommand> commands;
    Vector pressures,volumes,work;
    for(const auto& port:net.ports()) {
        require(read<std::size_t>(input)==port.node,"replay pressure port");
        pressures.push_back(read<double>(input));
        volumes.push_back(read<double>(input));
        work.push_back(read<double>(input));
        commands.push_back({port.node,eon::cardio1d::Control::pressure,pressures.back()});
    }
    Vector next,q;
    for(const auto& v:net.committedFields()) {
        require(read<std::string>(input)==v.label && v.area.size()==l.cells[i].at(v.label),"replay vessel order");
        for(std::size_t j=0;j<v.area.size();++j) {
            require(read<double>(input)==v.area[j] && read<double>(input)==v.flow[j],"unexpected predecessor");
            next.push_back(read<double>(input));
            q.push_back(read<double>(input));
        }
    }
    next.insert(next.end(),q.begin(),q.end());
    const double dt=end-t;
    const auto r=net.trialStepWithFvLedger(dt,commands);
    require(r.startTime==t && r.endTime==end && r.substeps==1 &&
            r.fvLedger.size()==l.cells[i].size() && r.ports.size()==commands.size(),"replay coverage");
    for(std::size_t j=0;j<r.ports.size();++j) {
        require(r.ports[j].node==net.ports()[j].node &&
                std::abs(r.ports[j].outwardVolume+volumes[j])<=1e-15 &&
                std::abs(r.ports[j].outwardPressureWork+work[j])<=1e-12,"replay port exchange");
    }
    write_flux(r,l,i,k,side,cells,faces);
    net.rollback();
    // The production fixed-field acceptance checks closeness to its own
    // ordinary FV update before installing the actual coupled endpoint.
    net.acceptFixedFieldStep(dt,next,pressures,1.);
    require(net.time()==end && !net.hasTrial(),"replay commit");
}
}

int main(int argc,char** argv)try {
    require(argc==5,"usage: replay_complex_fv manifest.json seed.chk input.txt NEW_OUTPUT");
    const auto doc=YAML::LoadFile(argv[1]);
    const auto l=load(doc).layout;
    std::ifstream chk(argv[2],std::ios::binary),input(argv[3]);
    require(bool(chk)&&bool(input),"open replay inputs");
    std::ostringstream bytes;bytes<<chk.rdbuf();
    auto seed=restore(doc,bytes.str());
    std::map<std::string,Networks> nets;
    for(auto side:{"full","reduced"})
        for(std::size_t i=0;i<l.dimensions.size();++i)
            if(l.dimensions[i]=="1d")nets[side].emplace(i,one(seed,i).network().cloneCommitted());
    const fs::path out(argv[4]);require(fs::create_directory(out),"new replay directory required");
    std::ofstream cells(out/"cells.csv"),faces(out/"faces.csv");
    for(auto* s:{&cells,&faces}){s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    headers(cells,faces);
    const auto count=read<std::size_t>(input);
    require(count>0 && count<=phases*phase_step_budget,"window budget");
    double t=seed.time_s();
    for(std::size_t k=1;k<=count;++k) {
        require(read<std::size_t>(input)==k && read<double>(input)==t,"replay sequence");
        const double end=read<double>(input);
        require(end>t,"nonpositive replay interval");
        for(auto side:{"full","reduced"}) {
            require(read<std::string>(input)==side,"trajectory label");
            for(auto& [i,net]:nets.at(side))
                replay_domain(*net,l,i,k,side,t,end,input,cells,faces);
        }
        t=end;
    }
    input>>std::ws;
    require(input.eof() && !input.bad(),"extra replay input");
    for(auto* s:{&cells,&faces}){s->close();require(bool(*s),"write flux evidence");}
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
