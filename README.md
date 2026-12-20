# PROJECT TITAN · The mountain on its back

**Can two attachment points change what a tall back does?** In a mechanical model of *Acrocanthosaurus*, exchanging attachment heights at the pelvis reversed which back stored less elastic energy. The effect became much less consistent when we matched the loads and material.

[Working paper · PDF](TITAN.pdf) · [Read online](Paper.md) · [Numerical replay](https://github.com/GundamResearch/project-titan/releases/download/v1.0.0/Numerical-Supplement.zip) · [Interactive lab](https://github.com/GundamResearch/project-titan/releases/download/v1.0.0/TITAN-Lab.zip) · [All downloads](https://github.com/GundamResearch/project-titan/releases/tag/v1.0.0)

![Two arrangements across the pelvis and the dorsal series](ReviewKit/Fig1.png)

## The comparison

We modeled 13 elastic posts. At the junction between the sacrum and the last dorsal post, one attachment sat at 90% of local spine height and the other at 87%. With the higher attachment on the sacral side, the tall model stored less energy under reference conditions. Swapping the heights made the shortened model store less.

Of 49 sampled offsets, how many showed this reversal in **both geometric fits on all three meshes**?

| Test at 90% and 87% | Offsets | Key in the data |
|---|---:|---|
| Reconstruction-specific moments and dorsal allocation | 49 | archive |
| Identical moments | 38 | common |
| Identical moments and matched material per gap | 20 | common_gap |
| Reference conditions, remove coupling across the last dorsal post | 1 | D1_split |
| Keep coupling only at that post | 0 | only_D1 |

[Individual comparisons](ReviewKit/pairs.csv) · [Counts at three height differences](ReviewKit/counts.csv) · [Sensitivity test](ReviewKit/corner_summary.csv). Seven of ten selected offsets passed all 32 perturbations. Offsets are design points sharing inputs. These fractions do not estimate a probability in living animals. Elastic storage alone cannot establish muscle work, metabolic savings or the actual attachment heights.

## Try it

1. Download the numerical replay and extract it to a **writable copy**. In ReviewKit, use Python 3.12 in a fresh environment. Run these commands with assertions enabled.

~~~sh
python -m pip install -r requirements.txt
python -B run.py
~~~

The run verifies inputs, rebuilds finite elements, compares predictions and regenerates tables and figures. Look for the final PASS. It overwrites derived files in that copy. [Methods, sources and platform limits](ReviewKit/README.md) · [Exploratory plan](ReviewKit/protocol.md). For a quick independent tally, run `python -B tally.py` from the repository root using only the standard library.

2. Extract the lab separately. In Lab, run `python -m http.server 8000 --bind 127.0.0.1` and open http://127.0.0.1:8000/ in a WebGL browser. The earlier exhibit covers standing, walking and attachment exchange. It uses different settings from the paper. Use the numerical replay for the table above.

## Earlier work and scope

* [Phase I English report](Reports/TITAN-EN.pdf) · [中文图文报告](Reports/TITAN-ZH.pdf) · [Source](Phase-1/src) · [Data and code](https://github.com/GundamResearch/project-titan/releases/download/v1.0.0/TITAN-1.zip). Install requirements-core.txt and run `python -B reproduce.py --verify` inside TITAN-1. See PUBLIC.txt for local path removal, including a redacted intake note with its original checkpoint digest retained.
* [Phase II source](Phase-2/src) · [Selected numerical archive](https://github.com/GundamResearch/project-titan/releases/download/v1.0.0/TITAN-2.zip) · [Exclusions](Phase-2/PUBLIC.txt). Selected results and code for inspection. Some source measurements, contours, historical snapshots and discovery records are excluded. Full historical replay requires additional inputs. The current paper's standalone kit has no such dependency.
* Source credits and reuse conditions apply separately to [Phase I](Phase-1/docs/Attribution.md), [Phase II](Phase-2/evidence/Licences.md) and [the paper](ReviewKit/README.md). Lab geometry adapts [M. Dempsey (2025), v2](https://doi.org/10.6084/m9.figshare.27283401.v2), CC BY 4.0. See the lab footer for changes, Three.js and font notices. No blanket license is granted.

**Research status** · AI-assisted working paper, awaiting peer review. OpenAI Codex assisted with design, code, analysis, checks, figures and drafting. Local numerical checks share assumptions. Independent replication and biological validation remain open. Archive labels such as internal review describe their preparation stage. Code snapshots in Phase-1 and Phase-2 are for browsing. Use the corresponding downloads for input files.
