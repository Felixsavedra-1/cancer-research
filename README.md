# Vela

<p align="center">
  <img src="docs/demo.gif" alt="Vela: hovering and clicking residues on the TP53 AlphaFold structure, a guided story, and live re-ranking with the What if? weights" width="860">
</p>

> **Vela** is a research and education tool from Vedra Research. It uses Google DeepMind's
> **AlphaFold** structures to show where cancer strikes a protein, and ranks the mutated spots
> a drug could plausibly target, with every score explained in plain English. It runs on a laptop.

<p align="center">
  <img src="https://github.com/Felixsavedra-1/Cancer-Research-tool/actions/workflows/ci.yml/badge.svg" alt="Tests">
  <img src="https://img.shields.io/badge/Python-3.11-3776AB?logo=python&logoColor=white" alt="Python 3.11">
  <img src="https://img.shields.io/badge/AlphaFold-powered-0B3D91" alt="AlphaFold-powered">
  <img src="https://img.shields.io/badge/AlphaMissense-pathogenicity-0B3D91" alt="AlphaMissense">
  <img src="https://img.shields.io/badge/use-research%20%2F%20education-informational" alt="Research / Education use">
</p>

Type a gene, say `TP53`, `KRAS` or `BRAF`. Vela fetches its real AlphaFold structure, marks the
spots mutated again and again in patients' tumours, scores how damaging each change is likely to
be, finds pockets a drug could bind, and ranks it all into a short, explainable list of
candidate targets. No GPU, no install.

*Vela is Spanish for candle, and the name of a southern constellation.*

## Quickstart

```bash
python3 -m http.server      # then open http://localhost:8000/cancer-explorer.html
```

Vela is one self-contained HTML file, so you can also just `open cancer-explorer.html`. New
here? Click **Stories → How to read Vela** for a one-minute tour, or jump straight into a story
with a link like `cancer-explorer.html?story=kras-g12`.

---

<details>
<summary><b>What you can do in Vela</b></summary>

<br>

**Explore the protein in 3D**
- **Hover** anywhere on the fold to identify a residue, its rank, tumour count and AlphaFold confidence.
- **Click** it for a full explanation in the Residue spotlight.
- Colour the structure by **AlphaFold confidence (pLDDT)**, **flexibility** (folding dynamics) or **target priority**.
- Show **druggable pockets** and fly the camera to any of them.

**Understand every score**
- Each score is drawn as a stacked bar showing where its points come from, e.g. R273 in p53:
  `35.3 recurrence + 41.0 pathogenicity + 23.5 druggability = 99.8`.
- **What if? Re-weight:** drag three sliders to decide how much each kind of evidence counts. The
  list re-ranks live, ▲▼ arrows show moves against Vela's ranking, and the 3D colouring follows.

**Learn with guided stories**

Short walkthroughs that move the camera, highlight the mutations that matter and explain each step:

| Story | Gene | What it shows |
|---|---|---|
| How to read Vela | TP53 | A one-minute tour of the page |
| p53: the guardian loses its grip | TP53 | DNA-contact (R248, R273) vs structural (R175) mutants |
| KRAS G12: the switch that sticks on | KRAS | Why KRAS was "undruggable", and how G12C changed that |
| BRAF V600E: a kinase locked on | BRAF | The mutation behind half of melanomas |
| EGFR: drugs, and how tumours escape them | EGFR | L858R, the T790M resistance mutation, and osimertinib |

**Layered for students and researchers**
- Plain English by default. A **Show the science** expander under each explanation gives the exact
  values, the formula, AlphaFold confidence, flexibility percentile and data provenance.
- A **?** on every panel and a built-in glossary for the jargon.
- Export the ranking as **CSV** or **JSON**. Exports always keep Vela's official scores; custom
  weights are added as extra columns, never silently swapped in.

</details>

<details>
<summary><b>How the ranking works</b></summary>

<br>

Every recurrent hotspot residue gets one transparent **Target Priority Score** (0–100):

```
score = 100 × (0.35·recurrence + 0.41·pathogenicity + 0.24·druggability)
```

| Axis | What it measures | Source |
|---|---|---|
| **Recurrence** | How often the spot is mutated in patient tumours | [cancerhotspots.org](https://www.cancerhotspots.org) |
| **Pathogenicity** | How damaging AI predicts a change here is | DeepMind [AlphaMissense](https://alphafold.ebi.ac.uk) |
| **Druggability** | Whether it lines a pocket a drug could bind | LIGSITE-style pocket scan on the AlphaFold model |

**Folding dynamics** (Elastic Network Model normal-mode analysis with ProDy) is computed for every
residue and drives the flexibility colouring and hinge marks, but it is *not* a scored term: the
benchmark found it added no ranking signal.

Sanity check: with no hints, the ranking rediscovers known cancer biology: TP53 → R273/R248/R175,
KRAS → G12, BRAF → V600, EGFR → L858/T790.

The full method (weights, ENM parameters, pocket caveats) is in [`docs/METHODS.md`](docs/METHODS.md).

</details>

<details>
<summary><b>Benchmark</b></summary>

<br>

Across 27 genes and 440 recurrent hotspot residues, scored against curated known drivers
(OncoKB/COSMIC):

| Ranking | AUROC | AUPRC | Precision@5 |
|---|---|---|---|
| **Composite (shipped)** | 0.828 | 0.683 | 0.800 |
| Recurrence only | 0.874 | 0.702 | 1.000 |
| Random baseline | 0.500 | 0.221 | n/a |

Caveat: on this benchmark, recurrence alone scores slightly higher, because every candidate
is already a recurrent hotspot and the gold labels were partly found by recurrence. The weights
were deliberately not tuned to it. The composite's value is cross-checking that signal with
pathogenicity and druggability, and explaining each rank. Full results:
[`benchmark/REPORT.md`](benchmark/REPORT.md).

</details>

<details>
<summary><b>Data sources</b> (all free and public)</summary>

<br>

| Data | Source |
|------|--------|
| Gene → protein + sequence | [UniProt](https://www.uniprot.org) |
| 3D structures (with pLDDT confidence) | [AlphaFold DB](https://alphafold.ebi.ac.uk) |
| Per-variant pathogenicity | [AlphaMissense](https://alphafold.ebi.ac.uk) (DeepMind) |
| Recurrent cancer mutation hotspots | [cancerhotspots.org](https://www.cancerhotspots.org) |
| Target tractability & disease links | [Open Targets](https://platform.opentargets.org) |
| Folding dynamics (ENM/NMA) | computed locally with [ProDy](http://prody.csb.pitt.edu) |
| Druggable pockets | computed locally (LIGSITE-style geometric scan) |

**How it runs on a laptop:** predicting structures with AlphaFold needs big GPUs, but DeepMind
already ran it on ~200 million proteins and made the results free. Vela **downloads finished
structures** instead of computing them, so no GPU is needed.

</details>

<details>
<summary><b>Limitations</b></summary>

<br>

Read the rankings with these in mind:

- **Not clinically validated.** The weights are expert-set, not trained on outcome data. Treat
  the score as a research and education heuristic, meaningful *within* one protein.
- **Single chain only.** Analysis runs on the AlphaFold monomer; assemblies such as the p53
  tetramer are not modelled.
- **Pockets are geometric.** The scan finds enclosed cavities by shape; it does not assess true
  ligandability.
- **Predictions, not experiments.** Low-confidence regions carry more uncertainty than the score
  shows. Vela flags low AlphaFold confidence in the spotlight.
- **Featured genes are precomputed.** The 27 benchmark genes have full results built in; other
  genes need the optional live-analysis API (see below).

</details>

---

<details>
<summary><b>For developers: Streamlit app, live-analysis API, refreshing data</b></summary>

<br>

**Streamlit app.** A Python version of the same engine, for local development:

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

**Live-analysis API (any gene).** The precomputed `data/` covers the 27 featured genes. To analyse
any human gene from Vela, run the service; it executes the same Python engine, returns the same
JSON and caches results under `data/cache/`:

```bash
pip install ".[api]"
uvicorn api.main:app --port 8100          # then GET http://localhost:8100/analyze/PIK3CA
# or, containerised:
docker compose up                          # builds the image and serves on :8100
```

Point Vela at it with `?api=` (or set `window.EXPLORER_API_BASE`):

```
http://localhost:8000/cancer-explorer.html?api=http://localhost:8100
```

Vela tries the precomputed data first and only falls back to the API for other genes.

**Refreshing precomputed data** (hits live APIs):

```bash
python scripts/precompute.py            # all featured genes
python scripts/precompute.py TP53 KRAS  # specific genes
python scripts/embed_data.py            # re-embed data/ into cancer-explorer.html
```

**Re-recording the demo GIF:** serve the repo on port 8766, then run `scripts/record_demo.cjs`
(Playwright) and `scripts/make_demo_gif.sh` (ffmpeg + gifski).

</details>

<details>
<summary><b>Testing</b></summary>

<br>

```bash
pytest
```

The suite needs no network. It covers the scoring formula, ENM/NMA dynamics (on a synthetic
fixture), AlphaMissense parsing, the ranking metrics, a full-pipeline reproducibility check (KRAS →
G12 replayed from captured API responses), and a check that every precomputed score equals its
weighted sum, so Vela's on-screen breakdown always adds up. CI also lints with `ruff` and enforces
a coverage floor across Python 3.11/3.12.

To re-run the benchmark against live data:

```bash
pip install ".[benchmark]"
python scripts/benchmark.py         # -> benchmark/results.json + REPORT.md
```

</details>

<details>
<summary><b>Project layout</b></summary>

<br>

```
cancer-explorer.html   Vela: the zero-install explorer (3Dmol.js + vanilla JS, data embedded)
app.py                 Streamlit dev app
cancer_tool/
  uniprot.py           gene symbol -> UniProt accession + sequence
  structures.py        fetch AlphaFold structure (PDB text)
  mutations.py         parse/validate mutations + fetch hotspots
  dynamics.py          ENM/NMA folding dynamics (flexibility, hinges, modes)
  pathogenicity.py     DeepMind AlphaMissense per-variant pathogenicity
  pockets.py           druggable-pocket detection (LIGSITE-style / fpocket)
  scoring.py           Target Priority Score (pure, unit-tested)
  metrics.py           pure-NumPy ranking metrics (AUROC/AUPRC/P@k)
  targets.py           Open Targets tractability + disease links
  viewer.py            py3Dmol view for the Streamlit app
  pipeline.py          analyze_gene(): shared engine for precompute + the API
api/main.py            FastAPI live-analysis service (/health, /analyze/{gene})
scripts/               precompute, embed_data, benchmark, demo GIF recording
data/                  precomputed per-gene results (powers Vela)
benchmark/             gold standard + committed results and REPORT.md
docs/METHODS.md        scoring formula, ENM parameters, pocket caveats
tests/                 network-free unit tests
```

**Tech stack:** Python 3.11 · NumPy/SciPy · ProDy · pandas · 3Dmol.js · Streamlit · FastAPI · pytest

</details>

---

<table align="center" width="100%">
<tr>
<td width="50%" align="center" valign="middle">
  <img src="VRcompany.png" width="92%" alt="Vedra Research" />
</td>
<td width="50%" align="center" valign="middle">
  <img src="vr01-helix.gif" width="92%" alt="VR-01: animated double-helix visual, crimson and bone strands winding with base-pair rungs, evoking the protein-structure science at the core of Vela" />
</td>
</tr>
</table>
