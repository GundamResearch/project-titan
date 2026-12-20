# Shared support in Acrocanthosaurus

Supplementary Material 2 accompanies the research article draft and Supplementary Material 1. The numerical release preserves early findings that were superseded by a correction. Start with S33–S36 before using the initial measurements. An acquired scan of consecutive original dorsal and sacral elements of the target animal was unavailable. The series, bands, geometry changes and pelvic springs are testable assumptions.

## An offline first pass

Extract the ZIP to a writable folder with a short path. Use CPython 3.12 x64. In an existing environment with the pinned requirements-core.txt packages run these commands from the extracted directory.

```text
python -B reproduce.py --quick
python -B experiments/transmission/run.py --verify
python -B experiments/sacrum/run.py --verify
python -B experiments/lateral/run.py
python -B experiments/material/run.py --verify
python -B experiments/interaction/run.py --verify
```

The first checks the SHA-256 manifest and archived checkpoints, performs numerical claim checks and repeats selected smaller calculations, including a negative transfer to crocodile data. The next two check the separate transmission and sacrum studies. The fourth reconstructs the angular analysis from stored operators. The fifth checks the material reallocation and pooled-budget tables. The sixth verifies their extension to simultaneous translation and finite rotation. All six work without access to a generative model, a GPU or the original image archives. If packages are absent, add --setup to install into the local work/env. Installation uses the network. On Windows Reproduce.cmd --quick also supports automatic setup. New execution logs and calculated tables are isolated from the reference data.

On Windows **ReproduceAll.cmd --quick** runs those six checks. With no arguments ReproduceAll.cmd runs the six numerical suites in full on the CPU. It needs the separate source archives and a C compiler for the transmission test as detailed below. Set TITAN_MODEL_DIR to the directory that contains Source, with Source/M3 and Source/YPM57100 inside it. Windows setup can install the pinned Zig compiler locally. The --accelerate option requires the additional host tools. The five addenda read specified archived intermediate results, even when launched after a full replay. The comparison stage checks the main replay against those archived results. To reuse completed core stages with a compatible configuration, append --resume RUN_ID after --cpu or --accelerate. All five addenda then run again.

## Rebuild the main results

1. Read evidence/Licences.md. Observe the file-specific access terms, collection attributions, research-only limits and publication notification obligations. The full replay uses third-party data. No account, password, or confidential location information is supplied here.
2. Supply a reference folder with Source/M3/M3_44.zip through M3_48.zip plus M3_705.zip, M3_706.zip and M3_1082.zip. Preserve the original archive contents. The digital-model identifiers and source links are in data/source/M3.json and M3_south.json. Add Source/YPM57100/YPM_57100_D9-D12_S1_CT_DICOM.zip and YPM_57100_sacrum_CT_DICOM.zip. See [the original Dryad deposit](https://doi.org/10.5061/dryad.ghx3ffbjm), [mirror](https://zenodo.org/records/5018262) and src/archive_ct.py.
3. Run `python -B reproduce.py --full --cpu --model-dir PATH`. Replace PATH by the quoted reference folder. Where allowed, add --fetch to retrieve missing archives. Reuse existing files to limit traffic. A complete run is computationally intensive. Use --jobs 2 --serial on smaller machines. The optional --accelerate path is specific to the recorded Windows host with the requirements-acceleration.txt dependencies.
4. Check work/replays/RUN/status.json for completion and comparison.json for table-level results. Stage output is in the adjacent logs directory. The --resume RUN option reuses a compatible partial run. The run ID is the final directory name. Never mix stages from different inputs. The script keeps comparison failures visible.
5. For the separate tests in S77–S81 run `python -B experiments/transmission/run.py --jobs 4`. This reads archived intermediate operators from the main study. See [the experiment guide](experiments/transmission/README.md). Windows users may also use ReproduceSupport.cmd.
6. For S82–S88 run `python -B experiments/sacrum/run.py --jobs 4` or ReproducePelvis.cmd. See [the sacrum guide](experiments/sacrum/README.md).
7. For S89–S93 run `python -B experiments/lateral/run.py --full --model-dir PATH --jobs 3`. See [the directional guide](experiments/lateral/README.md). Omit --full to use the released matrices.
8. For S94–S106 run `python -B experiments/material/run.py --jobs 4`. See [the pooled material guide](experiments/material/README.md).
9. For S107–S108 run `python -B experiments/interaction/run.py --jobs 4` or ReproduceJoint.cmd. See [the combined test](experiments/interaction/README.md).

The comparison enforces categorical equality, shapes, missingness and numeric tolerances, with separate checks for decision brackets. See tests/compare.py for the absolute floors and exact exceptions. Values near a sign change deserve closer inspection than a rounded ratio. Timings and device identifiers are observations on the original machine. Recomputing a model from an assigned geometry cannot verify the assignment itself.

## Where each finding comes from

| Supplement | Records | Topic |
|---|---|---|
| S1–S10 | data, evidence, results | Specimen and image provenance, geometric controls, comparison data, crocodile transfer |
| S11–S20 | results, extension, robust | Early post and chain models, component sensitivity and passive support |
| S21–S32 | history, tests, continuous | Predictions, replication and checks between samples |
| S33–S44 | probe | Window correction, alternate registration, sharing, mass and restraint |
| S45–S56 | views | Profile pairs, substitutions, exchanges and breadth bounds |
| S57–S68 | pathways | Loaded boundary, support count and rotation extrema |
| S69–S76 | junction | Unilateral links, independent height windows and material |
| S77–S81 | experiments/transmission | Coupling, extremum and exact interval tests |
| S82–S88 | experiments/sacrum | Projected spacing, mobile joints, passive supports and unpaired positions |
| S89–S93 | experiments/lateral | New off-axis loads, directions and three-dimensional sign tests |
| S94–S106 | experiments/material | Material allocation, minimum counts, entry exchanges, geometry and finite rotation |
| S107–S108 | experiments/interaction | Displacement and load together with finite rotations and independent physical equilibrium |

Rows within a sweep are calculated conditions on the same assumptions. They are not specimens. In numeric tables, `focal` is the D1 refit, `all` the full refit, `trace` the earlier trace and `high` the tall form. Level 1 is the principal discretization. In the loaded chain mask, bit zero represents D1. A set bit retains the two-face interaction. When the study varies it continuously, c or r gives the retained fraction. Unless labeled differently, positions are dimensionless, force is N, length is m, angles are radians, rotational stiffness is N m/rad, moments are N m, and W is twice elastic strain energy in joules. Check the column labels and tables for exceptions. Some early CT and anatomy measurements use millimeters, and some comparative measurements use degrees. The common 0.02 moment scale is a tangent-load convention.

## Scope and preservation

* The ZIP includes the numerical reference, code, derived inputs, study logs and record of tests. The supplied README and the integrity manifest are local review materials. The manuscript, nine figures, tables and Supplementary Material 1 are separate items. The research history records when specific challenges were written within this project. It is not a public registration.
* Use src/plates.py for main figures. A fresh B40s sacrum volume is needed for Figure 2. Set TITAN_OUT to a completed full replay for its decoded scan. Use src/si_panels.py, src/late_panels.py, src/window_panels.py, src/pelvis_panels.py, src/lateral_panels.py, src/material_panels.py, src/swap_panels.py and src/joint_panels.py for supplementary figures. The optional requirements-production.txt lists production tools. Numerical replay is independent of these tools.
* Historical search metadata, measurement choices and scale readings require human inspection. No regeneration of separate third-party articles, research-note photographs, original proprietary surfaces or presentation artwork is implied. The archive contains no affiliation, signed statement or authorization to redistribute the data. Confirm rights and collection conditions before external use.
* Specific links and attribution are in [the evidence review](evidence/Record.md), [the preparation note](evidence/Raleigh.md) and [the rights record](evidence/Licences.md). The review usage of each source is described there.


## Matching the different release stages

There are 108 numbered technical sections. The accelerated core checked 24,059,992 entries in 324 tables. An early five-suite run included a 12-table material study. The version here includes all 21 tables and a separate sixth study containing two further tables. The six-suite check in the extracted package resumed the completed accelerated core, rechecked all 324 tables and reran all five addenda including the 8,820 joint comparisons. A distinct full CPU run of the core is archived. See the exact timestamps below. This record does not count the resume as another full core solve.

Use `python -B tests/replay_fingerprint.py` to match the sources and inputs recorded in twelve selected logs to the present files. There are 544 matches including repeated files. Each comparison checks the recorded hashes and exit status. Dependencies absent from a launcher's hash list are outside this test. The archive-wide manifest separately covers the shipped files. The run logs in history/verification document the investigations. Earlier runs may intentionally differ from the corrected release.

Motion tests use the finite rotations of rigid joint bases with linearly elastic local responses. At fixed k the two energy measures need not agree. Read S104–S108 before comparing these values with the linear work in other files.

## Selected replay records

| Suite | First run (UTC identifier) | Second run (UTC identifier) |
|---|---|---|
| Core | 20261218T115659567339Z | 20261218T124125555843Z |
| Transmission | support_20261218T130724280400Z | support_20261218T140532911069Z |
| Sacrum | pelvis_20261218T130922045936Z | pelvis_20261218T140728965084Z |
| Lateral | angles_20261218T131111894492Z | angles_20261218T140847441275Z |
| Material | material_20261218T132441392798Z | material_20261218T141434663994Z |
| Combined | joint_20261218T140444204485Z | joint_20261218T141840475188Z |
