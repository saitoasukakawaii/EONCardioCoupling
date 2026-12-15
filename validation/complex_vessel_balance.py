"""Local volume and energy budgets for a contiguous series of native windows."""
import math

from audit_complex_continuation import need
from audit_native_fv_junction import LIMITS

# The same absolute volume guard already used for accepted domain inventory.
VOLUME = LIMITS['accepted_inventory_m3']
ENERGY = LIMITS['storage_telescoping_j']


def endpoint(values, domain, name, v):
    dx = v['L']/v['M']
    return dx*math.fsum(values[f'd{domain}/{name}/{j}/a'] for j in range(v['M']))


def check_mass(name, delta, inward, where):
    residual = delta-inward
    need(math.isfinite(residual) and abs(residual) <= VOLUME,
         f'{where} {name}: local volume residual {residual:.17g} m3')
    return residual


def window(key, v, faces, old, new, dt, terms, phase, local):
    """Integrate both actual star fluxes, including faces at internal nodes."""
    k, side, i, name = key
    before = endpoint(old,i,name,v)
    after = endpoint(new,i,name,v)
    inlet = dt*faces[key+('in',)]['q']
    outlet = dt*faces[key+('out',)]['q']
    # Subtract paired areas before integration. The absolute vessel volume
    # can exceed the change during a window by many orders of magnitude.
    keys = (f'd{i}/{name}/{j}/a' for j in range(v['M']))
    delta = (v['L']/v['M'])*math.fsum(new[x]-old[x] for x in keys)
    residual = check_mass(name,delta,inlet-outlet,
                          f'{side} phase {phase} window {local}')
    return dict(windows=1, start_m3=before, end_m3=after,
                peak=dict(absolute_m3=abs(residual),phase=phase,window=local,global_window=k),
                sums=dict(inlet_m3=inlet,outlet_m3=outlet,signed_volume_residual_m3=residual,
                          inlet_reverse_m3=max(-inlet,0.),outlet_reverse_m3=max(-outlet,0.),
                          absolute_volume_residual_m3=abs(residual),
                          absolute_energy_residual_j=abs(terms['residual_j']),**terms))


def combine(name, blocks, expected):
    """Reconcile endpoints again, so per-window roundoff cannot hide drift."""
    need(blocks and sum(b['windows'] for b in blocks)==expected,'incomplete vessel budget')
    for a,b in zip(blocks,blocks[1:]):
        need(a['end_m3']==b['start_m3'],name+' discontinuous inventory')
    totals = {term:math.fsum(b['sums'][term] for b in blocks) for term in blocks[0]['sums']}
    start,end = blocks[0]['start_m3'],blocks[-1]['end_m3']
    residual = check_mass(name,totals['signed_volume_residual_m3'],0.,'cumulative')
    endpoint_error = check_mass(name,end-start,totals['inlet_m3']-totals['outlet_m3'],'endpoints')
    return dict(windows=expected,start_m3=start,end_m3=end,volume_residual_m3=residual,
                endpoint_residual_m3=endpoint_error,
                peak=max((b['peak'] for b in blocks),key=lambda p:p['absolute_m3']),sums=totals)


def verify(budgets, expected_storage, total):
    need(budgets.keys()==expected_storage.keys(),'wrong vessel budget set')
    for name, report in budgets.items():
        e = expected_storage[name]
        delta = e['kinetic_delta_j']+e['wall_delta_j']
        need(abs(delta-report['sums']['storage_j'])<=ENERGY,name+' storage endpoint mismatch')
    for term in ('friction_j','pressure_j','kinetic_j','flux_defect_j','source_difference_j',
                 'acceptance_correction_j','external_pressure_j','storage_j'):
        s = math.fsum(b['sums'][term] for b in budgets.values())
        need(abs(s-total[term])<=ENERGY,'inconsistent network total '+term)
    correction = math.fsum(b['sums']['absolute_cell_correction_j'] for b in budgets.values())
    need(correction<=LIMITS['acceptance_correction_l1_j'],'cumulative cell acceptance correction')
