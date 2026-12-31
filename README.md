# traj2rp 0.1.0

Build a one-fraction DICOM RT Plan from the expected or actual channel of matched trajectory logs for offline phantom research. The default proxy uses the reference plan's normalized MU control points. The package also retains the full mapped arrays.

**Use only in an isolated nonclinical research environment.** Every exported RP carries `RESEARCH` intent and `UNAPPROVED` status. It can contain real machine names, patient identifiers and treatment beam parameters. Keep it out of clinical charts, treatment queues and delivery systems. No dose calculation, automatic import, network transfer or clinical acceptance is provided.

## Choose the input route

| Starting material | Install | First action |
|---|---|---|
| Local Varian VOSTL v5.0 binary logs | Logs | Create a manifest for the original phantom RP and one binary per beam |
| Original parser outputs | Core or logs | Supply one `trajectory.npz` and its sibling `summary.json` per beam |
| Existing toolkit research proxy | Core or logs | Use `match` with the corresponding phantom reference |
| No data yet | Either | Generate the synthetic demo below |

Use the de-identified verification **RT Plan from the destination study** as the reference. Its CP geometry drives interpolation. Its patient, study, frame and RTSTRUCT references go into the new RP. There is no second association step for new reconstructions. The CT, RTSTRUCT and RTDOSE files are unnecessary for this conversion. The referenced structures and images must be available separately in the destination environment for the intended comparison.

[Replay the four-beam A5 case](docs/A5.md) · [Input requirements](docs/INPUTS.md) · [Installation](docs/INSTALL.md) · [Automation and Monte Carlo](docs/INTEGRATION.md) · [Verification scope](docs/VERIFICATION.md)

## Linux source install

Open Bash in the folder containing this README. Use CPython 3.12 and a new environment. The logs installation handles both binary logs and arrays.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements/logs-py312.txt -e '.[logs]'
python -m pip check
python -m traj2rp doctor --logs
python -m unittest discover -s tests
```

If you use Conda, run `conda create -n traj2rp python=3.12 pip -y` and `conda activate traj2rp` in place of the first two commands. Use the same environment for preview and export. For array-only use see [Installation](docs/INSTALL.md).

## A5 replay

Use a private working folder outside the checkout. This copy of the four-beam manifest expects the de-identified verification RP as `reference.dcm`. Keep the previously matched expected proxy as `baseline.dcm`. See the [beam mapping and placement guide](docs/A5.md) before copying the logs.

```bash
A5="$HOME/data/traj2rp/A5"
mkdir -p -m 700 "$A5/logs"
cp -n examples/a5-bin.json "$A5/a5.json"
# After populating the case folder, verify the beam mapping locally.
python examples/inspect_logs.py "$A5/logs"
python -m traj2rp replay "$A5/a5.json" --baseline "$A5/baseline.dcm" --out "$A5/replay-a5"
```

The expected proxy is the default. Each run needs a fresh output folder. The inspector prints local filenames and numeric summaries. Keep terminal output private if filenames include identifiers.

## Five-minute synthetic exercise

Run the commands below in the activated environment. Each output must be a new directory.

```bash
python -m traj2rp demo --out demo
python -m traj2rp preview demo/npz.json --out demo/review
```

Inspect `demo/review/review.json`. The small example has four beams, 532 snapshots and 102 output control points. The reference represents ten fractions and the RP represents one. After reviewing the synthetic case in an isolated research workspace, run

```bash
python -m traj2rp export demo/npz.json --review demo/review --out demo/output --confirm-phantom --accept-experimental-mapping
python -m traj2rp replay demo/npz.json --baseline demo/output/RP_RESEARCH_TPS_PROXY_expected.dcm --out demo/replay
```

With the logs installation, independently exercise binary decoding against the NPZ result.

```bash
python -m traj2rp replay demo/bin.json --baseline demo/output/RP_RESEARCH_TPS_PROXY_expected.dcm --out demo/from-bin
```

The demo uses generated records, a fictitious machine and a placeholder RTSTRUCT reference. Keep the demo local. Use `demo --large --out large` for 14,373 synthetic snapshots and 472 reference CPs.

## Local case

1. Place the original verification RP in a private working folder. Run `python -m traj2rp init reference.dcm --out case.json` there. For parser folders add `--format npz`. Specify `--group N` when there are multiple groups.
2. Edit `case.json`. Verify each **DICOM BeamNumber** against the delivery record. Relative paths resolve from the JSON file. Log filenames and couch labels alone do not establish identity.
3. Run `python -m traj2rp preview case.json --kind expected --out review-e`. This writes numerical artifacts only. To compare against a known RP instead, use `replay` with `--baseline matched.dcm`.
4. Review the findings, original and reconstructed fraction counts, MU, expected alignment, hold endpoints, negative gaps and proxy residuals. For a new research RP use the export syntax above with the same case and review folder. Export re-reads the inputs and checks that the review still applies.
5. To examine the recorded channel use `python -m traj2rp preview case.json --kind actual --out review-a`. Use a distinct review and output for each channel. No automatic acknowledgement is made on positive MU near a hold.

### Existing research proxy

```bash
python -m traj2rp match --proxy old_proxy.dcm --reference reference.dcm --out matched --confirm-phantom
```

This accepts only the toolkit's labelled, unapproved original-grid research proxies. It checks the common beam geometry and setup, writes new series and SOP instance UIDs, verifies the association and requires identical encoded beam, setup and fraction-group sequences. It cannot establish the source log or absolute registration from two RPs alone.

### Interpret the output

| Result | Contents |
|---|---|
| `review.json` | Input hashes, versions, per-beam diagnostics, representation, warnings and artifact hashes |
| `full/` | Mapped expected and actual snapshots plus a toolkit-compatible full reconstruction summary |
| `proxy/` | Selected interpolated arrays for the default grid |
| `replay.json` | Baseline hash and numerical agreement on successful replay |
| `export.json` and one RP | Recomputed diagnostics, output hash, MU and geometry readback |
| `match.json` and one RP | Existing-proxy association checks and unchanged sequence-byte checks |

Use the per-fraction basis for comparisons. The mapped positions, proxy and full-snapshot representations have different sampling assumptions. An import or numeric round trip alone cannot establish dosimetric agreement.
