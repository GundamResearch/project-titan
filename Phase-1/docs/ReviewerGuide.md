# PROJECT TITAN · review and replication

**How attachment geometry limits the mechanical benefit of tall neural spines in *Acrocanthosaurus atokensis***

This is a local review release. It contains enough data and code to regenerate the numerical analyses and the 14 scientific plates without contacting external databases. Authorship, formal submission and repository identifiers are pending. Software assistance is described in Supplementary Material 1 and docs/ResearchBrief.md.

## Inspect the result

Open **lab/TITAN-Lite.html** in a recent desktop or mobile browser. Select English in the exhibit or append `?en#bend`. Use the source button to inspect the underlying rows. This single file contains the numerical experiments and still views. The separately distributed model library includes the full navigable 3D exhibit. A copy of lab/index.html assumes the model library is present at the original relative location. The Lite file has no such dependency.

Start with these checks.

1. Find the shared solid-prism series in results/modal_network.csv. Choose trunk, prism, shared and equal_volume false. High divided by low stiffness changes from 3.740 to 0.322. The same ratio computed on the fitted projection is about 1.232 at the first pattern.
2. In results/controlled.csv choose outline, k_Nm_rad zero and gravity. Effective stiffness for the high route is about 0.815 of low. In results/bridge.csv use shift zero, area, zero background, multiplier one, compliant pelvic support and the extended gravity load. The ratio becomes 1.098.
3. In results/work_resolved_summary.csv use nearest, native and 4800 time steps. Forty-seven of 64 matched counterfactual strides qualify. High minus low positive work is 0.861–1.624 kJ per stride. The uniform mass control changes the sign. These are model-specific mechanical estimates. No measurement of metabolism, survivorship or behavior is claimed.
4. Read the failures in results/B4_score.json, bilateral_forecast.json, restlength_score.json, work_parity_score.json and movement_score.json. The unresolved pitch-inertia prediction is in holdout_score.json. These were retained on purpose.

## Replay

Extract the entire archive to a writable directory. Keep its folder structure. The reference computer uses Python 3.12.14 on 64-bit Windows 11. It has a local environment. For a clean installation use 64-bit CPython 3.12 with venv and pip. Internet is needed only to install missing Python dependencies. No credentials, paid service or AI model are needed for the scientific replay.

On Windows double-click **Reproduce.cmd**. It runs from its own directory. With the standard Python launcher present, the batch file requests 3.12 when a local environment is missing. From a terminal the following alternatives are available.

```powershell
.\Reproduce.cmd --verify
.\Reproduce.cmd --cpu
.\Reproduce.cmd --setup --cpu
.\Reproduce.cmd --accelerated
.\Reproduce.cmd --cpu --tables-only
.\Reproduce.cmd --resume RUN_ID --cpu
```

The verify option checks the frozen file digests, 61 groups of numerical conditions and the available SHA-256 manifest. The CPU option uses a vectorized NumPy scan. Setup provisions work/env with requirements-core.txt. Acceleration requires the native Windows driver, AVX-512, the NVRTC and Zig packages in requirements-lock.txt and a compatible NVIDIA device. The automatic path selects the accelerator only if its dependencies can be found. The native kernel was exercised on the reference workstation. Use the CPU path on other hardware. On systems without a Python launcher, run a suitable interpreter explicitly.

```text
python3.12 -B reproduce.py --setup --cpu
work/env/bin/python -B reproduce.py --verify
```

The second example uses a POSIX environment path. Only Windows was tested. Do not enable Python optimization flags because the validation suite uses assertions. On a headless Windows runner set TITAN_BATCH=1 to suppress the final pause. Use the same backend and target flags to resume an interrupted run. A fresh run is preferable after changing any source or dependency.

## What counts as success

Each full run writes 52 stage logs and an incremental status.json in work/replays/RUN_ID. The original data and reference outputs stay in place. A successful comparison records complete = true and a comparison.json in that run directory. The comparison covers CSV rows, JSON values and numerical arrays. Reference dimensions, labels and nonnumeric data are checked as well. Floating-point tolerances are 10⁻⁸ absolute plus 10⁻⁷ relative. Four device-specific diagnostic files and elapsed clock columns are excluded from cross-device comparisons. Figures are rebuilt from tables. Page rendering, MP4 encoding and visual art are checked separately.

The first 46 computations cover the mechanical models, external comparisons, predictions, movement selection and sensitivity checks. Stage 47 is the broad static scan. The four following stages prepare exhibit data, the single-file viewer and the main and supplementary plates. Stage 52 runs tests/verify.py. The tables-only path omits four exhibit and plate stages. Reference timing is an observation on one machine and depends on concurrent load.

## File map

- docs/MethodsIndex.md maps calculations, assumptions and result files.
- data/dictionary/tables.csv lists row units, producing scripts and digests. fields.csv documents column types, units, missing values, extrema and example categories. arrays.csv covers all NPZ members. records.csv indexes JSON results.
- data/raw contains the computational inputs. See docs/Attribution.md and docs/licenses. No material in a PDF behind an unavailable download is required.
- history/freeze_v1 through freeze_v12 are local snapshots. Numbered notes distinguish exploration, prediction and interpretation. Local hashes cannot prove external priority or blinding.
- paper contains text sources and bibliographic records. Figures and tables are separate for editorial review. The optional paper and video builders need additional assets. See docs/Production.md for the scope of the review archive.
- For an integrity check independent of Python on a POSIX system with GNU coreutils, run `sha256sum -c CHECKSUMS.sha256` from the extracted TITAN folder.

No personal system configuration needs to be changed. The replica automatically uses a local work directory for transient files. The original laboratory setting places shared package caches on its designated data drive.

## Numerical crosswalk

The 18 entries in docs/HeadlineValues.csv identify the selected records, filters, unrounded fields and conversions used for headline results. Record numbers start at one after the header. Run `python tests/claims.py` for a read-only check. The zero accepted pairs for tail removal do not imply zero work. Distributions for different mass controls may include different paired motions. Use the same-row matched comparisons in the paper for causal interpretation.

The launcher supplies a worker limit for memory-intensive stages. `python tests/memory_policy.py` checks how the suggested limit changes with system resources without allocating the modeled amounts of memory. The limit is advisory for code paths with a fixed-size process pool. Availability at stage start cannot guarantee that other software will leave that memory free.