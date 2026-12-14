"""Discrete energy contraction for a uniform elastic FV cell (SI)."""
import math


def pressure(a, ref, beta, offset, venous):
    r = a/ref
    return offset + beta*(r**10-r**(-1.5) if venous else math.sqrt(r)-1.)


def potential(a, ref, beta, offset, venous):
    z = math.log(a/ref)
    if venous:
        return offset*(a-ref)+beta*ref*(math.expm1(11*z)/11+2*math.expm1(-.5*z))
    return offset*(a-ref)+beta*ref*((2/3)*math.expm1(1.5*z)-math.expm1(z))


def energy(a,q,ref,beta,offset,rho,venous):
    return rho*q*q/(2*a)+potential(a,ref,beta,offset,venous)


def gradient(a0,q0,a1,q1,ref,beta,offset,rho,venous):
    # Coordinate-increment discrete gradient: change A at fixed old Q,
    # then change Q at fixed new A. Use a stable potential secant.
    da=a1-a0
    if da==0.:
        sec=pressure(a0,ref,beta,offset,venous)
    else:
        r=a0/ref; z=math.log1p(da/a0)
        if venous:
            du=offset*da+beta*ref*(r**11*math.expm1(11*z)/11+2*r**(-.5)*math.expm1(-.5*z))
        else:
            du=offset*da+beta*((2/3)*a0*math.sqrt(r)*math.expm1(1.5*z)-da)
        sec=du/da
    return sec-rho*q0*q0/(2*a0*a1),rho*(q0+q1)/(2*a1)


def cell(dt,dx,rho,ref,beta,offset,venous,a0,q0,a1,q1,fa_l,fq_l,fa_r,fq_r,source):
    data=(dt,dx,rho,ref,beta,offset,a0,q0,a1,q1,fa_l,fq_l,fa_r,fq_r,source)
    if not all(math.isfinite(x) for x in data) or min(dt,dx,rho,ref,beta,a0,a1)<=0.:
        raise ValueError("invalid FV cell evidence")
    ga,gq=gradient(a0,q0,a1,q1,ref,beta,offset,rho,venous)
    change=dx*(energy(a1,q1,ref,beta,offset,rho,venous)-energy(a0,q0,ref,beta,offset,rho,venous))
    left=dt*(ga*fa_l+gq*fq_l)
    right=dt*(ga*fa_r+gq*fq_r)
    sw=dt*dx*gq*source
    return dict(energy_change=change,gradient_area=ga,gradient_flow=gq,left=left,right=right,source=sw,
                area_residual=a1-a0-dt*(fa_l-fa_r)/dx,
                flow_residual=q1-q0-dt*((fq_l-fq_r)/dx+source),
                energy_residual=change-left+right-sw)


def self_test():
    max_energy=max_area=max_flow=0.;n=0
    for venous in (False,True):
        ref=math.pi*(.005 if venous else .003)**2
        beta=7.777777777777779 if venous else 93333.33333333333
        offset=0. if venous else 10000.
        rho=1060.; dx=.025
        for ratio in (.7,.9,1.,1.1,1.3):
            for u in (-.3,0.,.2):
                for dt in (1e-5,1e-4,.0005):
                    for direction in (-1.,0.,1.):
                        a0=ratio*ref;q0=a0*u
                        fa_l=q0+direction*1e-7;fa_r=q0-direction*1e-7
                        fq_l=q0*u+1e-5;fq_r=q0*u-2e-5
                        source=-.001*u
                        a1=a0+dt*(fa_l-fa_r)/dx
                        q1=q0+dt*((fq_l-fq_r)/dx+source)
                        r=cell(dt,dx,rho,ref,beta,offset,venous,a0,q0,a1,q1,fa_l,fq_l,fa_r,fq_r,source)
                        max_energy=max(max_energy,abs(r['energy_residual']))
                        max_area=max(max_area,abs(r['area_residual']))
                        max_flow=max(max_flow,abs(r['flow_residual']));n+=1
                        assert abs(r['energy_residual'])<1e-14
                        assert abs(r['area_residual'])<1e-18 and abs(r['flow_residual'])<1e-18
                        bad=cell(dt,dx,rho,ref,beta,offset,venous,a0,q0,a1,q1,fa_l+1e-3,fq_l,fa_r,fq_r,source)
                        assert abs(bad['area_residual'])>1e-8
    print(f"FV manufactured cases={n}; max energy residual={max_energy:.12g} J; max area residual={max_area:.12g} m2; max flow residual={max_flow:.12g} m3/s; corrupted flux rejected in every case")


if __name__=='__main__':
    self_test()
