# Release verification

**traj2rp 0.3.0 · 31 December 2026 · offline research software**

## Dose reference metadata in 0.3.0

| Check | Observed result |
|---|---|
| Linux, CPython 3.12, pinned logs dependencies | 87 tests passed. A fresh offline wheel installation passed the dependency and binary reader checks. |
| Core environment with pydicom 3.0.2 | 75 tests passed and 12 binary-reader tests skipped. |
| Archived phantom expected proxy | Re-encoded the saved CPs with the original verification template in pydicom 2.4.5 and 3.0.2. One coordinate reference and all four explicit beam UID links survived. No beam doses, calculated coefficients or dose limits remained. All 472 CPs and the per-beam MU matched the archived arrays with zero numerical residual on the checked axes. |
| Synthetic paired conversion | Four generated binary logs with 14,373 snapshots, one coordinate reference, a fraction-group link and four explicit beam links. Both channels passed readback. Enabling metadata left the beam and setup sequences identical to the omission run, and fraction group data agreed after removing the reference links. |
| Failure tests | Rejected duplicate definitions, broken links, changed reference data, stale doses and misplaced references. A failed pair produced no partial output. Replay accepted a legacy baseline without references. |
| DICOM IOD checks | dicom-validator 0.9.1 using DICOM 2026e reported no errors on eight test outputs. These covered the archived expected re-encoding in both environments and both large synthetic channels, each with metadata enabled and omitted. |

The earlier matched A5 proxy imported into Eclipse, but the operator reported blank MU fields immediately after import and in the preset dialog. No Eclipse import of 0.3.0 or absolute-dose check was performed here. The archived check uses previously sampled points. The original A5 trajectory logs remain local to the operator. See the [controlled import comparison](A5.md#check-the-imported-reference).


## Paired conversion in 0.2.0

The new `convert` command uses the existing profile and paired log channels to write two separate one-fraction proxy RPs. The logs and reference plan remain in place. A console confirmation covers the phantom inputs, experimental mapping and displayed hold findings. The existing preview, replay, export and match commands are available independently.

| Check | Observed result |
|---|---|
| Linux x86-64, CPython 3.12.16 | An isolated environment with the pinned binary reader upgraded from the 0.1.0 wheel to 0.2.0 without changing dependencies. All 78 tests passed. The environment and dependency checks passed |
| Core environment without binary reader | 68 tests passed and 10 binary tests skipped |
| Directory discovery | Shuffled names with spaces, uppercase extensions and subfolders resolved to the correct synthetic beams. Equal-MU candidates required geometric agreement. Ambiguity, duplicate data, missing and extra inputs and wrong geometry were rejected |
| Paired publication | Changing a file during review, declining the prompt or simulating failure on the second writer left no output pair. An existing explicitly named destination was preserved |
| Synthetic case with 14,373 snapshots | The new expected and actual plans each had four beams and 472 CPs. Both beam sequences and fraction group sequences matched the corresponding 0.1.0 outputs. The two output series and instance UIDs were distinct |
| Additional synthetic stress case | Simulated positive MU adjacent to hold endpoints triggered the review prompt. A planted negative actual leaf gap remained negative in the output and appeared in the findings |
| DICOM IOD check | dicom-validator with DICOM 2026e reported no errors on both channels from both large synthetic cases |

These checks exercise software behavior using generated inputs. The original A5 binaries remain local to the operator. A unique assignment cannot confirm that a particular fraction was recorded. The new outputs have not been tested with the original files, imported into a TPS or run through Provincial Monte Carlo here.

## Historical evidence from 0.1.0

This package extracts the RT Plan reconstruction and trajectory analysis code from dosimetry-toolkit v0.8.0, including the v0.4.0 writer and joint HD120 profile. The historical A5 proxy was produced by the v0.3.2 writer. This release supplies an installable package, manifest workflow, patient-context checks, reviewed export, baseline replay, synthetic fixtures and batch preview. The original project and source DICOM files remain unchanged.

### 0.1.0 results

| Check | Observed result |
|---|---|
| Linux x86-64, CPython 3.12.16, installed core wheel | 66 tests passed, one binary-reader test skipped as expected. pip check passed |
| Same host, new logs environment installed offline from built wheels | 67 tests passed. pip check and doctor --logs passed |
| Windows x64, CPython 3.12 wheelhouse | All 41 wheels including the application resolved locally with hash checking in a pip dry run. Target dependency markers reviewed. No Windows execution |
| Existing A5 proxy and de-identified verification RP | The match command preserved beam, setup and fraction group bytes in both environments. The four-beam RP retained 472 control points and 6,660.17016601 MU |
| Comparison to the previously imported matched RP | Matching dataset fields agreed apart from newly generated plan and series UIDs and creation or modification times. Re-encoding the existing CP arrays with the reference template gave a maximum numerical readback difference of zero for the checked axes and metersets |
| Synthetic large case | 14,373 snapshots to 472 CPs. Four arcs with both CW and CC motion. Expected binary replay against the NPZ export and actual NPZ replay against the binary export both passed |
| Full snapshot path | Synthetic 532-snapshot case retained all 532 CPs through numerical readback |
| Earlier toolkit compatibility | The existing mapped-input reader loaded all 14,373 synthetic snapshots from a new full-map folder |
| DICOM IOD check | dicom-validator 0.9.1 with DICOM 2026e reported no errors on the rematched RP and three large synthetic proxy outputs, covering both channels and both input routes |
| Batch preview | Two valid cases completed. A mixed run retained the successful case, reported the missing input, returned nonzero and produced no DICOM |
| Source quality | Ruff formatting and configured lint checks passed |

The synthetic case deliberately uses different geometry and MU from A5. The number of snapshots and CPs exercises the same data volume. Largest observed single-value roundtrip discrepancies across the checked synthetic geometry axes and cumulative metersets were below 5.1 × 10⁻⁹ in their respective units. These are numerical checks within the software.

## What remains open

- The original four A5 log files stay on the workstation. [Replay](A5.md) is supplied for local validation. The archived RP re-encoding test starts from already sampled control points and cannot verify log decoding, machine identity or interpolation.
- The previously matched expected proxy imported successfully according to the operator. No new Eclipse import, actual-channel import, full-snapshot import or Provincial Monte Carlo run was performed for this package.
- No machine-specific mapping commissioning, CT registration, dose agreement, physical delivery, treatment safety, independent dosimetry or clinical validation is established.
- All linked patient and imaging identifiers come from the supplied reference. The tool does not de-identify data or verify the physical presence or contents of a referenced structure set.
- The package checks the layout and consistency of the binary and parser inputs. It cannot establish the correctness of two similarly shaped acquisitions, a vendor CRC, or missing machine state between samples.

## Reproduction

Install the source tree or release wheel in a new environment, run `python -m pip check`, and run `python -m unittest discover -s tests -v` in the extracted source folder. Follow the README synthetic exercise, optionally using `--large`. For independent DICOM inspection use the organization's validated tooling or a separate environment for validator dependencies. Keep the machine-specific data and output folders outside the source tree.
