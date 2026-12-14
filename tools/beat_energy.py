"""Source-bound energy postprocessing for the held, ideal-valve BE/FV beat."""
import math

PA = 133.322387415
ML = 1e-6
C = PA * ML
RHO = 1060.
DX = .025


def domain_energy(dt, e0, e1, v0, v1, p, q, edges, port_p, port_v):
    """Native mmHg/mL inputs; port pressures/volumes in SI, inward positive."""
    n = len(e0)
    if not (dt > 0. and len(e1) == len(v0) == len(v1) == len(p) == n
            and len(q) == len(edges) and len(port_p) == len(port_v)):
        raise ValueError("invalid BE energy shape or interval")
    if not all(math.isfinite(x) for v in (e0, e1, v0, v1, p, q, port_p, port_v) for x in v):
        raise ValueError("nonfinite BE energy sample")
    delta, active, numerical, pv = [], [], [], []
    for a, b, u, v, pressure in zip(e0, e1, v0, v1, p):
        if min(a, b, u, v) < 0. or (a == 0.) != (b == 0.):
            raise ValueError("invalid storage coefficient or volume")
        if b == 0.:
            if u != 0. or v != 0.:
                raise ValueError("pressure port contains storage")
            delta.append(0.); active.append(0.); numerical.append(0.); pv.append(0.)
            continue
        x, y = u-20., v-20.
        delta.append(.5*C*(b*y*y-a*x*x))
        active.append(.5*C*(b-a)*x*x)
        numerical.append(.5*C*b*(v-u)**2)
        pv.append(C*pressure*(v-u))
    resistive = []
    momentum_work = []
    for (i, j, resistance, diode), flow in zip(edges, q):
        if not (0 <= i < n and 0 <= j < n and resistance > 0.) or (diode and flow < 0.):
            raise ValueError("invalid ideal branch")
        resistive.append(C*dt*resistance*flow*flow)
        momentum_work.append(C*dt*(p[i]-p[j])*flow)
    work = math.fsum(a*b for a, b in zip(port_p, port_v))
    dU, act, be, loss, pv_work = map(math.fsum, (delta, active, numerical, resistive, pv))
    return {"storage_delta_j":dU, "active_input_j":act, "be_dissipation_j":be,
            "resistive_dissipation_j":loss, "port_work_j":work, "storage_pv_j":pv_work,
            "energy_residual_j":dU-act+be+loss-work,
            "max_storage_identity_error_j":max((abs(d-a+b-w) for d,a,b,w in zip(delta,active,numerical,pv)),default=0.),
            "max_branch_work_error_j":max((abs(a-b) for a,b in zip(resistive,momentum_work)),default=0.),
            "active_by_node_j":active, "be_by_node_j":numerical, "loss_by_branch_j":resistive}


def wall_energy_density(area, vessel):
    """Integral of absolute static pressure from A0 to A, J/m; pinned fixture."""
    if not math.isfinite(area) or area <= 0.:
        raise ValueError("invalid FV area")
    if vessel == 0:
        a0 = math.pi*.003**2
        beta = 700000.*.0003/((1.-.5**2)*.003)
        z = math.log(area/a0)
        return a0*(10000.*math.expm1(z)+beta*((2./3.)*math.expm1(1.5*z)-math.expm1(z)))
    if vessel == 1:
        a0 = math.pi*.005**2
        K = 70000./(12.*(1.-.5**2))*(.0005/.005)**3
        z = math.log(area/a0)
        return K*a0*(math.expm1(11.*z)/11.+2.*math.expm1(-.5*z))
    raise ValueError("unsupported vessel")


def fv_storage(area, flow):
    """Cell-centred kinetic and static-wall potential, not an FV flux budget."""
    if len(area) != 8 or len(flow) != 8:
        raise ValueError("unexpected coarse FV grid")
    if not all(math.isfinite(x) for x in (*area,*flow)) or min(area) <= 0.:
        raise ValueError("invalid FV storage sample")
    return (DX*math.fsum(.5*RHO*q*q/a for a,q in zip(area,flow)),
            DX*math.fsum(wall_energy_density(a,i//4) for i,a in enumerate(area)))


def self_test():
    worst = 0.
    cases = 0
    edges = ((0,1,1.,True),(1,2,1.,False))
    for E0 in (.5,1.,2.,4.):
        for E1 in (.5,1.,2.,4.):
            for dt in (.001,.02,.1):
                for qin in (0.,1.,5.):
                    for qout in (-3.,0.,4.):
                        v1 = 25.
                        v0 = v1-dt*(qin-qout)
                        p = E1*(v1-20.)
                        pp = p+qin if qin else p-1.
                        r = domain_energy(dt,[0.,E0,0.],[0.,E1,0.],
                            [0.,v0,0.],[0.,v1,0.],[pp,p,p-qout],[qin,qout],edges,
                            [PA*pp,PA*(p-qout)],[ML*dt*qin,-ML*dt*qout])
                        err=max(abs(r["energy_residual_j"]),r["max_storage_identity_error_j"],r["max_branch_work_error_j"])
                        worst=max(worst,err);cases+=1
                        assert err < 1e-15 and r["be_dissipation_j"]>=0. and r["resistive_dissipation_j"]>=0.
                        assert math.isclose(r["active_input_j"],.5*C*(E1-E0)*(v0-20.)**2,abs_tol=1e-15)
    # Independently differentiate wall primitives and compare pinned pressure laws.
    derivatives=0
    max_dp=0.
    for vessel,radius in enumerate((.003,.005)):
        a0=math.pi*radius**2
        for ratio in (.7,.9,1.,1.1,1.3):
            a=a0*ratio;h=a0*1e-6
            fd=(wall_energy_density(a+h,vessel)-wall_energy_density(a-h,vessel))/(2.*h)
            if vessel==0:
                expected=10000.+700000.*.0003/(.75*.003)*(math.sqrt(ratio)-1.)
            else:
                expected=70000./9.*(.0005/.005)**3*(ratio**10-ratio**(-1.5))
            max_dp=max(max_dp,abs(fd-expected));derivatives+=1
            assert math.isclose(fd,expected,rel_tol=2e-8,abs_tol=2e-5)
        assert abs(wall_energy_density(a0,vessel))<1e-15
    k,u=fv_storage([math.pi*.003**2]*4+[math.pi*.005**2]*4,[0.]*8)
    assert k==0. and abs(u)<1e-15
    for area,flow in (([0.]*8,[0.]*8),([1.]*7,[0.]*8),([1.]*8,[float('nan')]*8)):
        try:
            fv_storage(area,flow)
        except ValueError:
            continue
        raise AssertionError("invalid FV evidence accepted")
    print(f"BE energy cases={cases}, maximum residual={worst:.8g} J; wall derivative checks={derivatives}, max difference={max_dp:.8g} Pa; invalid FV inputs rejected=3")


if __name__ == "__main__":
    self_test()
