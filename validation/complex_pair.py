"""Compare paired native endpoints and mean inward port flows before phase averaging."""
import math

from audit_complex_periodic import REL


class PairComparison:
    def __init__(self, layout, start):
        self.joints = layout['groups']
        self.ports = set(layout['incidence'])
        self.states = layout['states']
        self.tol = layout['tol']
        self.groups = {
            'state': sorted(self.states),
            'junction_pressure': sorted(self.joints),
            'port_flow': sorted(self.ports),
        }
        names = [name for group in self.groups.values() for name in group]
        if len(set(names)) != len(names) or set(names) != set(self.tol):
            raise ValueError('invalid paired channels')
        self.start = self.time = start
        self.count = 0
        self.last = (1, 0)
        self.peaks = {}
        self.phase_peaks = {}
        self.integrals = dict.fromkeys(self.groups, 0.)
        self.volume_l1 = dict.fromkeys(self.groups['port_flow'], 0.)

    def add(self, index, t0, t1, states, pressures, volumes):
        phase, window = index
        p, w = self.last
        dt = t1-t0
        if t0 != self.time or not math.isfinite(dt) or dt <= 0:
            raise ValueError('invalid paired step time')
        if index != (p, w+1) and not (w and index == (p+1, 1)):
            raise ValueError('invalid paired step order')
        samples = []
        for side in range(2):
            row = dict(states[side])
            pressure, volume = pressures[side], volumes[side]
            if row.keys() != self.states or pressure.keys() != self.ports or volume.keys() != self.ports:
                raise ValueError('incomplete paired channels')
            for j, qs in self.joints.items():
                row[j] = pressure[qs[0]]
                if any(pressure[q] != row[j] for q in qs):
                    raise ValueError('unshared junction pressure')
            row.update((q, volume[q]/dt) for q in self.ports)
            samples.append(row)

        for group, names in self.groups.items():
            squared = 0.
            for name in names:
                a, b = samples[0][name], samples[1][name]
                scale = self.tol[name] + REL*max(abs(a), abs(b))
                err = abs(a-b)/scale
                if not math.isfinite(err):
                    raise ValueError('nonfinite paired value at '+name)
                squared += err*err
                group_peak = group not in self.peaks or err > self.peaks[group]['scaled_error']
                phase_peak = phase not in self.phase_peaks or err > self.phase_peaks[phase]['scaled_error']
                if group_peak or phase_peak:
                    record = dict(phase=phase, window=window, t0_s=t0, t1_s=t1,
                                  channel=name, full=a, reduced=b, scale=scale, scaled_error=err)
                    if group_peak:
                        self.peaks[group] = record
                    if phase_peak:
                        self.phase_peaks[phase] = record
                if err > 1.:
                    raise ValueError(f'paired mismatch at phase {phase}, window {window}, '
                                     f't={t1:.17g}, {name}, full={a:.17g}, reduced={b:.17g}, '
                                     f'scaled error={err:.8g}')
            self.integrals[group] += dt*squared/len(names)
        for q in self.ports:
            self.volume_l1[q] += abs(volumes[0][q]-volumes[1][q])
        self.time, self.last = t1, index
        self.count += 1

    def report(self, windows, phases, end):
        if not (self.count == windows > 0 and self.last[0] == phases and self.time == end):
            raise ValueError('incorrect paired comparison coverage')
        return dict(windows=windows, comparisons=windows*len(self.tol),
                    channels={k:len(v) for k,v in self.groups.items()},
                    worst=max(self.peaks.values(), key=lambda r:r['scaled_error']),
                    group_peaks=self.peaks, phase_peaks=list(self.phase_peaks.values()),
                    time_weighted_scaled_rms={k:math.sqrt(v/(end-self.start))
                                              for k,v in self.integrals.items()},
                    cumulative_absolute_port_volume_difference_m3=self.volume_l1)


def compare_records(layout, states, ports, phases):
    """Read global port row numbers and phase-local state indices in lockstep."""
    pair = PairComparison(layout, states[0][1])
    n = len(states)-1
    if len(ports) != 2*n*len(pair.ports):
        raise ValueError('incorrect paired port coverage')
    for k,(index,t1,current) in enumerate(states[1:],1):
        def values(field):
            return [{q:ports[k,s,i,j][field] for i,qs in layout['ports'].items()
                     for j,q in enumerate(qs)} for s in ('full','reduced')]
        pair.add(index,states[k-1][1],t1,current,values('p'),values('v'))
    return pair.report(n,phases,states[-1][1])
