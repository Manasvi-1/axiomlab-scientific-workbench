# Local API and automation integration

Start `python -m axiomlab serve`. The base URL is `http://127.0.0.1:8765`.

All POSTs require `X-Axiom-Token`. The current local session's token is embedded in the dashboard HTML in `<meta name="axiom-token" content="...">`; it changes when the server restarts. It is an anti-CSRF measure for this single-user local application, not multi-user authentication. External web origins and unrelated Host headers are refused. Do not expose this server directly to the Internet.

## Python example (standard library only)

```python
import json, re, time
from urllib.request import Request, urlopen

base = 'http://127.0.0.1:8765'
html = urlopen(base).read().decode()
token = re.search(r'name="axiom-token" content="([^"]+)"', html).group(1)

def get(path):
    with urlopen(base + path) as response:
        return json.load(response)

def post(path, payload):
    request = Request(base + path, json.dumps(payload).encode(), headers={
        'Content-Type': 'application/json', 'X-Axiom-Token': token})
    with urlopen(request) as response:
        return json.load(response)

job = post('/api/runs', {'tool':'integrate_polynomial',
    'coefficients':['0','0','1'], 'lower':'0', 'upper':'1'})
for attempt in range(100):
    receipt = get('/api/runs/' + job['id'])
    if receipt['status'] not in ('QUEUED', 'RUNNING'):
        break
    time.sleep(0.1)
else:
    raise TimeoutError('Client polling deadline exceeded')

print(receipt['status'], receipt['report'].get('result'))
print(post('/api/replay', receipt))
```

The same operations can be called from a local n8n installation: fetch the local dashboard/session token, POST the calculation JSON, poll the run ID until terminal, then attach the receipt to a notification. For exact tools, keep numerical values as strings; do not convert them through JavaScript Number. n8n Cloud cannot reach a service on your computer's 127.0.0.1. Remote integration would require a separately designed authenticated gateway; this release does not deploy one.

## Response contracts

`POST /api/runs` returns HTTP 202 with `{id,status:"QUEUED"}`. Poll `GET /api/runs/{id}` for `request`, `status`, timestamps and `report`. Exact results use strings; GW results use finite floating-point numbers. HTTP 400 denotes request parsing errors; mathematical input failures after queue admission appear as terminal reports. HTTP 403 rejects Host/Origin/token violations; 429 means the submission queue or the shared calculation worker is busy. HTTP 413 rejects oversized bodies; 415 rejects non-JSON content types; 503 indicates connection saturation.

`GET /api/runs/{id}/report` returns the same exportable object. `POST /api/replay` accepts that object and returns `reproduced` plus a reason. It does not add a new stored run. `GET /api/audit` returns chain/row consistency status, counts, head hash and any problems.

Calculation input is limited to 64 KiB; replay envelopes allow 1 MiB while the embedded request retains the 64 KiB limit. JSON is capped at 32 nesting levels and 32,768 value nodes. At most 16 HTTP connections and 32 submitted runs are admitted. Queued runs and synchronous replays share one calculation permit; busy replays receive 429 and may retry after the active calculation finishes. Use this as a single-user local endpoint, not an unbounded public compute API.

## Gravitational-wave tools (0.3.0)

The same run/export/replay API accepts `gw_inspiral`, `gw_waveform`, `gw_matched_filter` and `gw_amplitude`. `GET /api/examples/<tool>` returns a runnable input for each GW tool; `GET /api/research` returns the dated curated research snapshot. Numerical tools accept finite real JSON numbers. See [the method and input contracts](../../../docs/GRAVITATIONAL_WAVES.md) and the complete `examples/gw_*.json` fixtures. Requests retain the 64 KiB cap, token requirements and bounded queue. `VERIFIED` for a GW tool means its numerical contract passed, not an exact arithmetic proof or astrophysical detection.

## PSD sensitivity (0.4.0)

`gw_sensitivity` uses the amplitude inputs plus `psd_scales`. Supply 3–9 distinct finite scales from 0.25 to 4, including 1. It returns conditional posteriors, the baseline, a scenario envelope and numerical comparison checks. See [Robustness](../../../docs/ROBUSTNESS.md). `GET /api/health` now reports admission and byte limits. Unknown tool identifiers are rejected before queue admission.

## Observational strain (0.5.0)

`gw_strain_check` accepts `source`, `segment` and `payload_sha256`; the complete schema is illustrated by `examples/gw_strain_check.json`. `GET /api/examples/gw_strain_check` serves the frozen public example. Run, export and replay use the same bounded JSON routes. Source metadata, exact GPS bounds, per-second quality checks, raw descriptive statistics and all preview samples appear in the report. `detection_claim` remains null. A recomputed digest of changed data cannot acquire the bundled-reference label.

The server never downloads the source URL or reads an HDF5 path. Use the CLI-only `import-gwosc` command to produce JSON, then load that file in the dashboard. See [the import guide](../../../docs/OBSERVATIONAL_DATA.md) for supported profiles and refusal behavior.
