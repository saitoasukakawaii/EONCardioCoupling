#pragma once
#include "fixture.hpp"

namespace {
void headers(std::ostream& cells,std::ostream& faces) {
    cells<<"window,side,domain,vessel,j,a0,q0,a1,q1,ap,qp,al,ql,ar,qr,ra,rq\n";
    faces<<"window,side,domain,vessel,end,node,external,a,p,q\n";
}

void write_flux(const auto& r, const Layout& l, std::size_t i, std::size_t window,
                const char* side, std::ostream& cells, std::ostream& faces) {
    for(const auto& f:r.fvLedger) {
        const auto prefix=std::to_string(window)+","+side+","+std::to_string(i)+","+f.label+",";
        const auto m=l.cells[i].at(f.label);
        for(std::size_t j=0;j<m;++j)
            cells<<prefix<<j<<','<<f.areaBefore.at(j)<<','<<f.flowBefore.at(j)<<','
                 <<f.areaAfter.at(j)<<','<<f.flowAfter.at(j)<<','<<f.predictorArea.at(j)<<','<<f.predictorFlow.at(j)<<','
                 <<f.faceAreaFlux.at(j)<<','<<f.faceMomentumFlux.at(j)<<','<<f.faceAreaFlux.at(j+1)<<','
                 <<f.faceMomentumFlux.at(j+1)<<','<<f.rhsArea.at(j)<<','<<f.rhsMomentum.at(j)<<'\n';
        faces<<prefix<<"in,"<<f.leftNode<<','<<int(f.leftExternal)<<','<<f.leftArea<<','<<f.leftPressure<<','<<f.leftFlow<<'\n'
             <<prefix<<"out,"<<f.rightNode<<','<<int(f.rightExternal)<<','<<f.rightArea<<','<<f.rightPressure<<','<<f.rightFlow<<'\n';
    }
}
}
