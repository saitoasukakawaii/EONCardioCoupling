# COUPLE-22: published waveform validation protocol

First benchmark source: Boileau et al. (2015), DOI [10.1002/cnm.2732](https://doi.org/10.1002/cnm.2732). The authors compare six 1D numerical schemes on six cases and provide benchmark input/output data, registered by King's College London at [10.6084/m9.figshare.1586944](https://doi.org/10.6084/m9.figshare.1586944). See the [dataset catalog](https://kclpure.kcl.ac.uk/portal/en/datasets/a-benchmark-study-of-numerical-schemes-for-one-dimensional-arteri/). The archive was not accessible in this session; no raw data or numerical reproductions are claimed. Obtain the original files and verify redistribution rights before committing data.

The comparator uses one full period from each waveform. Declare observation site, model and original paper case, waveform units, flow orientation, phase origin, source and digest before computing errors. Use the original geometry/material/terminal conditions, compare at common physical observation locations, and run at least three spatial and time resolutions. No automatic phase shifting, pressure offset fitting, amplitude rescaling or extrapolation. Preserve the actual raw output; do not treat synthetic tests as published results.

```sh
python3 tools/compare_waveforms.py case.json metrics.json
python3 tools/test_compare_waveforms.py
```

Manifest schema (example fields are placeholders to be replaced with verified data, not a runnable case):

```json
{
  "schema": 1,
  "case_id": "boileau2015-case-to-be-selected",
  "reference_doi": "10.6084/m9.figshare.1586944",
  "period_s": 1.0,
  "reference": {"file":"reference.csv","sha256":"verified-digest","source":"original author file path and site","time_column":"t","time_unit":"s","phase_origin_s":0},
  "simulation": {"file":"simulation.csv","sha256":"verified-digest","source":"pinned code, case and resolution","time_column":"time","time_unit":"s","phase_origin_s":0},
  "channels": [
    {"name":"pressure-site", "kind":"pressure",
     "reference":{"column":"P","unit":"mmHg"},
     "simulation":{"column":"P","unit":"Pa"},
     "limits":{"rmse_si": 100.0}}
  ]
}
```

Example period and tolerance above are illustrative, not paper-derived acceptance criteria. Set and document actual limits before looking at the results. Metrics include exact integrals of the piecewise-linear error over the union of the two time grids, RMSE, MAE, bias, maximum error, extrema, peak phase and net integrated flow. Constant-reference peak-to-peak normalized RMSE is undefined and cannot silently pass an NRMSE acceptance gate. Use absolute pressure/flow thresholds for that case.
