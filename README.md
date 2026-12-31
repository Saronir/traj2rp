# traj2rp 0.3.0

Build two one-fraction DICOM RT Plans from the expected and actual channels of matched trajectory logs for offline phantom research. Each proxy uses the reference plan's normalized MU control points. The separate preview and replay workflows also retain the full mapped arrays.

**Use only in an isolated nonclinical research environment.** Every exported RP carries `RESEARCH` intent and `UNAPPROVED` status. It can contain real machine names, patient identifiers and treatment beam parameters. Keep it out of clinical charts, treatment queues and delivery systems. No dose calculation, automatic import, network transfer or clinical acceptance is provided.

## Original RP and a folder of binary logs

In the installed logs environment, give `convert` the two paths. The RP must be the original phantom verification plan from the destination study. The folder must contain one complete binary per beam from a single acquisition. Leave the filenames as recorded.

```bash
python -m traj2rp convert ~/data/traj2rp/A5/reference.dcm ~/projects/dev/logs/SRS_A5
```

Read the beam assignments and warnings in your local terminal. If they agree with the phantom record and you accept the experimental mapping, confirm once with `y`. This also acknowledges any displayed hold findings. Press Enter to cancel.

The command creates **`rp-pair/` beside the original RP** and prints the full output paths. Repeating it uses `rp-pair-2/`, `rp-pair-3/`, and so on. Use `--out NEW_DIRECTORY` for a different location.

| File | Contents |
|---|---|
| `RP_RESEARCH_TPS_PROXY_expected.dcm` | Machine demand on the original control point grid |
| `RP_RESEARCH_TPS_PROXY_actual.dcm` | Recorded feedback on the same grid, using its own MU |
| `conversion.json` | Assignment by beam and file hash, input and output checksums, findings and per-channel numeric readback |

Both RPs contain **one fraction**. Compare per fraction. The two plans inherit the reference patient, study, frame and RTSTRUCT association, with separate new series and instance UIDs. The command reads the logs in place, computes both channels, then publishes both files only after both pass readback. It needs no case JSON, baseline, helper script or separate match step. No dose calculation or import is performed.

**Dose references in 0.3.0.** The same command now preserves reference identity and location, the selected group's explicit reference numbers, and each beam's existing link to a reference UID. Both plans use their own logged MU. No beam doses, dose coefficients, prescription, dose limits or RT Dose links are copied. The conversion report gives counts for both readbacks. Reference descriptions and UIDs can identify local data. Keep the RPs private.

For the previous metadata behavior, append `--omit-dose-references` to `convert`. Compare the two runs in separate folders. See [reference fields](docs/INPUTS.md#dose-reference-metadata) and the [A5 import check](docs/A5.md#check-the-imported-reference). Restoring these links does not establish that a TPS retained the MU or calculated absolute dose.

The search includes subfolders and case-insensitive `.bin` extensions. It uses MU and geometry, independent of filenames or ordering. Extra, missing, duplicate, incompatible or ambiguously matched logs stop conversion. Choose one delivery folder. If the plan has multiple fraction groups, select one with `--group N`. The matching algorithm cannot establish the acquisition date or fraction identity. The terminal shows local filenames, so keep its output private.

[Four-beam A5 example](docs/A5.md) · [Input requirements](docs/INPUTS.md) · [Installation](docs/INSTALL.md) · [Automation and Monte Carlo](docs/INTEGRATION.md) · [Verification scope](docs/VERIFICATION.md)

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

## Other workflows

| Goal | Command |
|---|---|
| Two RP files from a binary directory | `convert` |
| Numeric review for an explicit manifest | `preview` |
| Compare one channel against a prior matched RP | `replay` |
| Write one RP from a reviewed preview or replay | `export` |
| Reassociate an older toolkit proxy with its corresponding phantom reference | `match` |

The explicit manifest route supports binaries or original parser arrays. The reference plan supplies the grid and study context. The CT, RTSTRUCT and RTDOSE files are unnecessary for conversion. Manage the referenced structures and images separately in the destination environment.

## Five-minute synthetic exercise

In the logs environment, try the two-path workflow in a scratch folder.

```bash
python -m traj2rp demo --out sample
python -m traj2rp convert sample/reference.dcm sample/logs
```

The following separate exercise uses parser arrays and works in either environment. Each output must be a new directory.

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

## Explicit manifest workflow

1. Place the original verification RP in a private working folder. Run `python -m traj2rp init reference.dcm --out case.json` there. For parser folders add `--format npz`. Specify `--group N` when there are multiple groups.
2. Edit `case.json`. Verify each **DICOM BeamNumber** against the delivery record. Relative paths resolve from the JSON file. Log filenames and couch labels alone do not establish identity.
3. Run `python -m traj2rp preview case.json --kind expected --out review-e`. This writes numerical artifacts only. To compare against a known RP instead, use `replay` with `--baseline matched.dcm`.
4. Review the findings, original and reconstructed fraction counts, MU, expected alignment, hold endpoints, negative gaps and proxy residuals. For a new research RP use the export syntax above with the same case and review folder. Export re-reads the inputs and checks that the review still applies.
5. To examine the recorded channel use `python -m traj2rp preview case.json --kind actual --out review-a`. Use a distinct review and output for each channel. No automatic acknowledgement is made on positive MU near a hold.

### Existing research proxy

```bash
python -m traj2rp match --proxy old_proxy.dcm --reference reference.dcm --out matched --confirm-phantom
```

This legacy command accepts only the toolkit's labelled, unapproved original-grid research proxies without dose references. Use `convert` with the original RP and logs to rebuild a pair with references. It checks the common beam geometry and setup, writes new series and SOP instance UIDs, verifies the association and requires identical encoded beam, setup and fraction-group sequences. It cannot establish the source log or absolute registration from two RPs alone.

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
