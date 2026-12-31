# Automation and Provincial Monte Carlo

## Paired output in one invocation

Use `python -m traj2rp convert reference.dcm logs` for interactive work. It asks once after both channels are ready for review. Both unapproved proxies and the local `conversion.json` report appear in a fresh directory only after successful readback.

For separately reviewed inputs, `--json convert` never prompts. Noninteractive conversion requires explicit `--confirm-phantom` and `--accept-experimental-mapping`. A positive MU change touching a hold endpoint also requires explicit `--acknowledge-hold` after investigating the indicated beam and channel. Do not automatically retry a failure by adding acknowledgement flags.

The pair report uses `traj2rp.convert.v1`. Under `channels.expected` and `channels.actual`, check `sha256`, `findings`, `hold_acknowledged`, `output_sha256` and `roundtrip`. The CLI JSON returns paths in `expected_rp`, `actual_rp` and `report`. Keep path-bearing output private. Compare against a separate baseline through `replay` when needed.

## Numeric batch workflow

The package exposes a local CLI with separate preparation, review and export. Numeric preview is the best first automation target. It can run without treatment-system credentials. No service, watcher, scheduled task, network transfer or external import is enabled.

```bash
python -m traj2rp --json preview cases/one.json --out runs/one
python examples/batch_preview.py cases/one.json cases/two.json --out runs/batch-01
```

The batch example processes only explicit case paths. It launches a separate preview process per case, numbers output folders in argument order, writes one line of JSON per attempt in `status.jsonl`, continues after an individual failure and exits nonzero if anything failed. It never writes DICOM. Use a fresh batch folder for each attempt.

The global `--json` option precedes the subcommand. Exit 0 means the requested local operation completed. Exit 1 indicates an input, processing or validation failure. Exit 2 indicates CLI usage errors. Treat all other nonzero exits and missing results as failures. Diagnostic messages may contain local context. Keep them within the authorized workspace.

| Stage | Local evidence | Proposed action |
|---|---|---|
| Intake | Explicit manifest, reference RP and complete log set for one acquisition | Verify the source record and paths. Do not infer a beam from filename order |
| Preview | `review.json`, mapped arrays, counts, MU, residuals and findings | Quarantine missing, ambiguous or mismatched cases for review |
| Regression | Successful `replay.json` against an archived matched RP when available | Investigate changes in channel, mapping, grid or environment |
| Reviewed export | `export.json`, new RP, SHA-256 and readback diagnostics | Preserve the input and output records together. Keep transfer separate |
| Backend study | Engine logs, dose, uncertainty, configuration and source identifiers | Record a separate outcome for every combination of plan, engine version and configuration |

A future queue can key an attempt by the input hash set, package version, profile, channel and grid. Prevent concurrent publication to the same path. Keep manual review and external transfer separate. A local hash can detect a changed file. It neither authenticates its author nor records a formal clinical approval.

## First Provincial Monte Carlo experiment

No Provincial Monte Carlo installation, interface specification or output was available for this release. Start with a manual research run before designing a backend adapter.

1. Preserve the exact known-good matched RP and its reference study. Replay locally against that RP before comparing results from newly exported instances. Verify the phantom CT, structure set, frame, table, isocentre, beam numbers, energy, fluence mode, machine mapping and MU in the receiving system.
2. First record whether the backend accepted every beam and interpreted the same CP counts, angular directions, jaws, MLC banks and static geometry. Record warnings and any changes made on import. Separate import success from dose agreement.
3. Hold phantom data, material conversion, machine model, dose quantity, scoring grid and calculation settings fixed. Run the reference and expected proxy first. Then assess the actual proxy separately. Compare one fraction with one fraction. Verify the backend's normalization and fraction handling directly before applying any scaling.
4. Record the number of histories, uncertainty definition, statistical uncertainty and seed strategy. Compare absolute dose at agreed phantom points and aligned profiles or planes. If an RTDOSE is returned, check its RT Plan reference, dose units, dose type, summation type, scaling, frame, origin, orientation, spacing and frame offsets. Preserve the original grids.
5. A later comparison of actual and expected proxies probes recorded changes on the same CP grid. A full-map versus proxy comparison with the same channel probes sampling effects only if the backend independently supports both representations. Neither isolates physical accuracy without independent evidence.

## Interface questions before integration

- Which authorized file import or job API exists, and which DICOM transfer syntaxes, beam parameters and control-point counts are accepted?
- Does the backend select an already registered phantom study or require a CT and RTSTRUCT package? How does it map machine and FFF energy?
- How are per-fraction MU, total dose, local leaf overlap, stationary intervals and direction changes interpreted?
- What associates returned dose and uncertainty with the submitted RP? Which status, failure and retry states are available?

Use a separate adapter only once these details are known. Do not add simulated success, implicit retries that duplicate submissions, automatic approval, tolerance-based treatment decisions or a clinical destination to the converter.

## Technical references

- [DICOM PS3.3, RT General Plan](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.9.html)
- [DICOM PS3.3, fraction scheme](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.13.html)
- [DICOM PS3.3, control points](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.5.html) and [rotation direction](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.8.html)
- [DICOM PS3.3, RT Dose](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.3.html)
- [pylinac 3.51.0](https://pypi.org/project/pylinac/3.51.0/) and [log analyzer](https://pylinac.readthedocs.io/en/latest/log_analyzer.html)
