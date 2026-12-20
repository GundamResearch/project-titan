# Rebuilding materials

The single command at the root covers the mathematical, numerical and data-to-figure chain. A clean CPU replica requires no original model library, Blender, browser, speech generator, AI account or author documents. The stand-alone Lite exhibit is rebuilt from exact result rows and the included browser bundle. The original workstation also contains the following optional production stages.

## Text and figures

In a **working copy**, with Python 3.12 and the versions in requirements-lock.txt, run `python src/paper_build.py` to generate the manuscript, two editable tables and bibliographic files. Run `python src/supplement.py` after generating both sets of figures. The sources are paper/Manuscript.source.md, paper/Captions.source.md and src/supplement.py. On the review copy, missing Crossref or DataCite files are replaced by the checked fields in paper/References.json. A network refresh is not required. WPS Writer for Windows was used for native document pagination and PDF export. Local fonts, printer metrics and versions can change pagination.

Use `python src/plates.py` followed by `python src/supplement_plates.py` to regenerate vector PDF plates and 600 dpi PNG copies. See the original article and data credits in docs/Attribution.md. The computational archive includes vector versions. Raster copies are regenerated. These commands assume the solved results are already present. Do not edit the validated reference tree in place. To direct these builders to an existing replay, set TITAN_OUTPUT to that replay’s absolute path.

## Optional local models and illustrated reports

The model library is distributed separately. Set TITAN_ROOT to the project root and TITAN_3D to the dated model version. The library contains precomputed source arrays, Blender 5.3 projects, model exports, previews, texture and validation records. Its README gives commands to regenerate the scenes from the supplied array sets. To recalculate the specifications from the research data, set TITAN_3D to a new working version and run `python src/model_spec.py` and `python src/atlas_fields.py --model`. Use the project’s src folder, including its scientific imports. Do this in a working copy with no reference manifest.

The web scripts are in lab/assets/bench.js and src/lab_view.js. The core viewer is already bundled in lab/assets/view.js. Optional browser development uses the Node packages pinned in src/package.json and pnpm-lock.yaml. The Blender import and Khronos reports reside in the model library under QA. Running `python src/lab_data.py` from the reference project with the model library configured refreshes its local browser transport. Then run `python src/pack_lab.py`. The 3D off-line build goes to the model library. Use `python tests/test_lab.py lab/TITAN-Lite.html --poster` for the reduced build.

The reports use src/reader_text.py, reader.css and reader.py. The latter needs Playwright, Chromium, pypdf, the model previews and both sets of figure files. It paginates via the browser and places the mathematical vector plates over space reserved for them. It also creates a parallel web reading edition. The article sources, compact numerical data and original media are kept separate.

## Optional video production

Use the animated Blender file and src/film_shots.py in background mode with arguments `-- walk intro orbit out compare`. The script writes shots into work/renders, with 33, 225, 210, 312 and 145 unique frames respectively. The 33-frame profile strip repeats a single modeled stride. Relative timing, graphics, captions and the narration are in outreach/edit.json, outreach/script.json and outreach/voice. With FFMPEG set to the available executable, run `python src/film_audio.py` and then `python src/film.py --encode`. The audio builder normalizes in two passes. The film includes magnified schematic beam deformation, separate from the true-scale post fields in the Flexure project.

The saved local narration segments are sufficient for the edit. Speech generation is optional. The original voice was created using Qwen3-TTS VoiceDesign and Base under local PyTorch. No recording of a real person was used as a voice reference. Source weights, speech environment, large visual projects, temporary frame sequences, editor documents and the final MP4 are outside the computational archive. The main workspace retains the finished materials and synthesized segments. The video presents the principal comparison. The later supplementary analyses are documented separately.

## Integrity

Archive assembly is in src/archive.py. Model release and project verification have separate checksums. The numerical comparison ignores volatile elapsed-time fields. Exact byte equality of PDF, DOCX, compressed animation or hardware timings is not a scientific acceptance criterion.