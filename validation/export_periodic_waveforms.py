"""Export the accepted VAL-10c3a sampled beat. No solver or plotting dependency."""
import argparse
import csv
import json
import math
from pathlib import Path

import audit_complex_periodic as base

RECEIPT = '80c4cd80bd8ec575bc2a8ef4d4fe1cc89749d5b2bebaca742f137e208aff581c'
CHAMBERS = ('LV', 'RV', 'LA', 'RA')


def extract(root):
    receipt = (root / 'qualification.json').read_bytes()
    base.need(base.sha(receipt) == RECEIPT, 'unexpected VAL-10c3a receipt')
    expected = base.strict_json(receipt)
    manifest = (root / 'manifest.json').read_bytes()
    raw = {name: (root / 'raw' / name).read_bytes() for name in base.RAW_NAMES}
    report = base.audit(manifest, raw)
    for key in ('manifest_sha256', 'input_sha256'):
        base.need(report[key] == expected[key], 'different periodic evidence: ' + key)

    layout = base.layout(base.strict_json(manifest))
    history = base.rows(raw['full/history.csv'], {'beat', 'phase', 't0_s', 't1_s'} | set(layout['tol']))
    samples = history[-(base.N + 1):]
    rows = []
    for i, sample in enumerate(samples):
        end = sample['t1_s']
        # The previous beat contributes only the initial state, never its flow.
        row = dict(phase_index=i, interval_start_s=sample['t0_s'] if i else None,
                   endpoint_s=end, elapsed_ms=(end - samples[0]['t1_s']) * 1000)
        for site, (q, sign) in layout['sites'].items():
            row[site + '_mmHg'] = sample[layout['incidence'][q]] / base.PA
            row[site + '_mean_mL_s'] = sign * sample[q] * 1e6 if i else None
        for chamber in CHAMBERS:
            v = layout['chambers'][chamber]
            row[chamber + '_mL'] = sample[v] * 1e6
            row[chamber + '_mmHg'] = sample[v[:-1] + 'p'] / base.PA
        rows.append(row)

    net = {}
    for site, target in expected['full_field']['transport_m3'].items():
        net[site] = math.fsum(r[site + '_mean_mL_s'] * (r['endpoint_s'] - r['interval_start_s'])
                              for r in rows[1:])
        base.need(math.isclose(net[site], target * 1e6, rel_tol=1e-12), 'transport: ' + site)
    return dict(rows=rows, net=net, receipt=RECEIPT)


def export(root, destination):
    data = extract(root)
    template = Path(__file__).with_name('periodic_waveforms.html').read_text(encoding='utf8')
    page = template.replace('/*DATA*/', json.dumps(data, allow_nan=False, separators=(',', ':')))
    destination.mkdir(parents=True, exist_ok=True)
    with (destination / 'waveforms.csv').open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=data['rows'][0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data['rows'])
    (destination / 'index.html').write_bytes(page.encode('utf8'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('artifact', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    export(args.artifact, args.output)
