# Input contract and numerical scope

## Before reconstruction

Use a corresponding, authorized nonclinical phantom delivery. Keep files local and read-only. Verify the acquisition record, beam mapping, phantom identity, setup, reference orientation and machine independently. A de-identification export can regenerate UIDs. Where that occurs, link the delivery to the correct study through the authorized local record. The program does not register image sets or assign logs by filename.

| Input | Required form | How it is used |
|---|---|---|
| Reference RT Plan | Conventional DICOM Part 10 RP in the intended study | Defines beam numbers, CP weights, geometry, setup and destination associations |
| Beam assignment | Directory for `convert`, explicit UTF-8 `traj2rp.case.v1` JSON for `preview` and `replay` | Maps the complete selected fraction group to individual log files |
| Trajectories | One complete VOSTL binary or original parser NPZ and sidecar per beam | Supplies expected and recorded samples with preserved hold and beam-off intervals |
| Mapping | Packaged `scale3_v5_hd120_joint_experimental.json` | Fixes one candidate coordinate convention. Joint ranking and per-beam checks must agree |
| Optional baseline | Previously associated unapproved research RP for the same reference, grid and channel | Used by replay to check numerical reproducibility |
| External imaging | CT and the RP's referenced RTSTRUCT | Managed separately for image association and dose evaluation. Neither file is read by the converter |

## Dose reference metadata

For a one-fraction research reconstruction, the writer uses a field list. It never copies a reference sequence wholesale. The source plan, frame and RTSTRUCT association must remain the same. No RTSTRUCT is opened, so the program cannot confirm ROI existence or point location inside a phantom.

| Source location | Preserved by default |
|---|---|
| Plan `DoseReferenceSequence` | Original number, optional UID and description, reference type and structure type. `COORDINATES` keeps three finite patient coordinates. `POINT` and `VOLUME` keep the referenced ROI number. `SITE` has no copied location. |
| Selected fraction group | Each explicit `ReferencedDoseReferenceNumber` in the group's own reference sequence. |
| Group's referenced beams | The original `ReferencedDoseReferenceUID` by `ReferencedBeamNumber` when present and resolvable. The meterset comes from the chosen log channel. |

An OAR stays an OAR. No link is inferred from sequence order, coordinates or a single available reference. When no definitions or links exist, the output has none. Duplicate reference numbers or UIDs, unsupported reference types, missing required locations or dangling retained links stop the run. The review and readback report counts without reference text or identifiers.

The writer omits prescription text and doses, prior doses, delivery limits, optimization constraints, beam doses and their types, alternate beam doses, verification doses, control-point dose references and coefficients, private fields and links to old dose objects. The retired `BeamDoseSpecificationPoint` is omitted. The source point remains in the plan-level definition when encoded as `COORDINATES`. A dose coefficient depends on the dose calculation. A normalized MU weight cannot replace it.

The optional `--omit-dose-references` flag on `convert`, `preview` or `replay` selects the previous output behavior. For a reviewed export the setting comes from the new review. Regenerate reviews made with earlier versions. Replay also accepts a reference-free historical baseline. If a baseline carries reference metadata, it must agree with the source. Legacy `match` continues to require unchanged fraction-group bytes and does not add links.

See DICOM PS3.3 [RT Prescription](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.10.html), [RT Fraction Scheme](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.13.html) and [Cumulative Dose Reference Coefficient](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.7.html).

## Assigning binary logs with convert

Supply the original RP and a directory for just one acquisition. The search is recursive, ignores unrelated extensions and does not follow directory symlinks below that directory. The number of files must equal the number of referenced beams. The tool rejects duplicate bytes and inconsistent log identifiers. Header identifiers remain in memory because the reference can be de-identified.

The tool screens each candidate pair by expected MU, then applies the same profile checks as the explicit workflow. Those checks include the expected gantry, jaw and MLC trajectories, both channel metersets and static angle agreement. A beam with a single candidate fixes that assignment. The log is removed from the remaining choices. If this cannot resolve the entire group uniquely, the command stops without writing either RP. The complete assignment must pass the joint coordinate check. File order, names, couch folder labels and A5-specific snapshot counts never choose a beam.

The interactive summary includes local filenames. The conversion report stores hashes in place of input paths. It is still private research data. Confirming acknowledges the experimental mapping and any displayed hold findings without modifying the geometry. Both outputs use the original CP grid. Use the explicit workflow for a different representation.

## Explicit manifests

The manifest contains exactly `schema`, `reference_plan`, `fraction_group_number` and `beams`. Each row has `beam_number` and `trajectory`. Use positive integer numbers, the original DICOM BeamNumber rather than an array index, and one path per beam. The package rejects missing, extra, duplicate and byte-identical trajectory assignments. File paths resolve relative to the case file. Use `init` to avoid stale beam lists. Do not pass the old full-plan manifest unchanged. Its schema and working-directory path rules differ.

## Supported reference subset

- RT Plan Storage with modality RTPLAN, `PATIENT` geometry, matching file meta, phantom ID, valid distinct study, series, plan, frame and RTSTRUCT UIDs and one referenced RT Structure Set. The supported intents are VERIFICATION, MACHINE_QA or RESEARCH. A phantom intent field cannot verify authorization or alignment.
- One selected non-brachy fraction group with a positive fraction count and at least two distinct beams. The joint fit requires sufficiently asymmetric data to distinguish all candidates. Single-beam, interrupted and auto-sequenced workflows are outside this release.
- Dynamic photon treatment arcs with a positive per-fraction meterset in MU, known treatment machine, SAD, static nominal energy, known constant isocentre, referenced setup and patient position. Limit the study to the machine, beam model and configuration independently established for the experiment.
- Conventional X and Y jaws, symmetric or asymmetric, and MLCX with 60 pairs. The centred HD120 boundaries span −110 to +110 mm. Widths are 14 × 5 mm, 32 × 2.5 mm and 14 × 5 mm. Wedges, compensators, blocks, bolus, applicators and enhanced beam limiting geometry are unsupported.
- Contiguous zero-based CP indices, increasing normalized meterset from 0 to 1, one short-step gantry direction per arc and final direction NONE. The template couch and collimator stay fixed within each beam. The program does not infer a patient-space table translation from the log.

## Binary logs

The pinned pylinac adapter reads the full snapshot stream, including beam-off intervals. It uses an in-memory binary stream and ignores companion text files. Its v5.0 handling is an experimental extension for the observed layout. The [pylinac log analyzer documentation](https://pylinac.readthedocs.io/en/latest/log_analyzer.html) lists earlier trajectory versions. Do not generalize this profile to another software or machine configuration without new evidence.

| Header or content | Required value |
|---|---|
| Signature and version | VOSTL, 5.0 |
| Layout | 1,024-byte header, one 560-byte subbeam record, complete snapshots and zero or two trailer bytes |
| Scale, model, leaves | Axis scale code 3, MLC model code 3, 120 leaves |
| Axis enumeration | 0 through 11, then 40, 41, 42 and 50 |
| Sample counts | Fifteen scalar entries of 1, then 122 for two carriages and 120 leaves |
| Time | At least three snapshots and a positive sample interval. The historical A5 logs recorded 20 ms |
| Completeness | Truncation flag clear. No MU resets, missing snapshots or multiple subbeams |
| Per-channel data | Finite motion and MU values, nondecreasing MU from zero within 1e−6 MU, positive total and hold codes 0 through 3 |

Length checks guard against incomplete data. The reader does not verify a vendor CRC. The program checks binary patient and source plan identifiers for consistency across binary logs in memory. De-identified reference UIDs can differ. It cannot prove which fraction a recording belongs to. Keep all source records and their checksums under local governance.

## Reusing trajectory parser output

Use the **original** `dosimetry.trajectory.v1` outputs. Neither a summary alone, raw CSV, proxy plan nor a `mapped_trajectory.npz` can substitute for the native arrays. Each NPZ requires a distinct sibling `summary.json`. The program loads numeric arrays with pickles disabled.

| Field | Requirements |
|---|---|
| JSON | `schema`, `log_version`, `axis_scale_code`, `mlc_model_code`, `mlc_leaf_count`, `subbeam_count`, `truncated`, `axis_enum`, `samples_per_axis`, `snapshot_count`, `sampling_interval_ms`, and `actual_mu_start`, `actual_mu_end`, `expected_mu_start`, `expected_mu_end` |
| Indices | `snapshot` = 0…N−1, `time_s` = snapshot × interval ÷ 1,000, `leaf_ids` = 1…120 |
| Scalars | For both `_expected` and `_actual`, N-element arrays for `mu`, `beam_hold`, `control_point`, `gantry_deg`, `collimator_deg`, `couch_rotation_deg`, `jaw_x1_mm`, `jaw_x2_mm`, `jaw_y1_mm`, `jaw_y2_mm`, `couch_vertical_mm`, `couch_longitudinal_mm` and `couch_lateral_mm` |
| Optional rotations | `couch_pitch_deg` and `couch_roll_deg` with both channel suffixes when present |
| Leaves | `mlc_expected_mm` and `mlc_actual_mm`, shape N × 120 in ascending original pylinac leaf order |

## Representation and diagnostics

Binary lengths are converted from cm to mm. The fixed profile maps gantry, collimator and couch candidate angles to (180° − native angle) modulo 360°. It negates the first jaw of each axis, negates native leaf bank 2 for DICOM bank 1 and uses native bank 1 for DICOM bank 2. Leaf-pair order stays unchanged. The collimator and table use the static reference geometry in the output. Logged values serve as checks. A constant reference dose rate is a planned setpoint.

The following are **software screening parameters** inherited from the project. They do not establish clinical acceptance.

| Screen | Configured value |
|---|---:|
| Unambiguous aligned reference CPs | At least 3 and at least 90% |
| Relative total MU discrepancy for each channel | ≤ 0.001 |
| Expected gantry RMS | ≤ 0.1° |
| Expected jaw RMS per axis | ≤ 0.2 mm |
| Expected MLC RMS | ≤ 0.25 mm |
| Static angle discrepancy | ≤ 0.2° |
| Native static translation variation or channel discrepancy | ≤ 0.5 mm |

The default channel is **expected**, the machine's logged demand. **Actual** means recorded machine feedback. Neither channel independently measures dose. The default CP proxy scales the original normalized weights by logged MU and interpolates each moving axis in MU. It uses the last initial zero-MU sample and first final-MU sample. It rejects ambiguous exact interior plateaus, stationary or reversed proxy intervals and conflicting arc directions. Interpolation can omit short reversals and motion during holds. Reported residuals describe geometry at the compared points, without dose weighting.

The optional `--grid full` preview retains one point per log snapshot. Export from such a review produces a separate full-snapshot RP. Zero-MU motion and changes of direction can prevent import. Only the original-grid expected proxy has the reported A5 import result. Keep the full maps as the higher-resolution research record.

Positive MU touching a hold endpoint requires explicit review before the existing `--acknowledge-hold` option may be appropriate. It records the decision without altering samples. Negative leaf gaps are reported both before and after resampling, with no clipping. Investigate discrepancies locally before downstream use.
