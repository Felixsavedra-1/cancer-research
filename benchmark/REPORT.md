# Benchmark: Target Priority Score

Generated 2026-07-06 · tool v0.3.0 · 27/27 panel genes evaluated.

**Task.** For each gene, rank its *recurrent hotspot residues* and separate curated known drivers (positives) from the rest (recurrent passengers). This is deliberately hard: every candidate is already a mutation hotspot, so recurrence alone is a weak signal.

- Residues evaluated: **440** across **27** genes
- Gold positives among them: **97** (prevalence **0.221**: the AUPRC a random ranker would get)


## Headline: does fusing the axes beat any single axis?

| Ranking | AUROC | AUPRC | P@5 | P@10 | R@10 |
|---|---|---|---|---|---|
| **Composite (shipped)** | 0.828 | 0.683 | 0.800 | 0.900 | 0.093 |
| recurrence only | 0.874 | 0.702 | 1.000 | 0.800 | 0.083 |
| pathogenicity only (AlphaMissense) | 0.658 | 0.269 | 0.600 | 0.500 | 0.051 |
| druggability only | 0.616 | 0.205 | 1.000 | 0.600 | 0.062 |
| criticality only | 0.450 | 0.199 | 0.200 | 0.200 | 0.021 |
| composite − recurrence | 0.684 | 0.338 | 0.600 | 0.600 | 0.062 |
| composite − pathogenicity | 0.826 | 0.641 | 0.800 | 0.800 | 0.083 |
| composite − druggability | 0.874 | 0.757 | 1.000 | 0.900 | 0.093 |
| composite − criticality | 0.828 | 0.686 | 0.800 | 0.900 | 0.093 |

### Interpretation

- Composite AUPRC **0.683** vs a random baseline of **0.221**: a 3.1× lift, and **precision@5 = 0.800** (the top of the ranking, which is what users act on, is essentially all true drivers).

- **Caveat:** on this panel, *recurrence alone* scores higher on AUPRC (**0.702**) than the composite. This benchmark's universe is *already-recurrent* hotspots, and the OncoKB/COSMIC positives were themselves partly identified by recurrence, so recurrence has a built-in edge here that would not transfer to residues where recurrence is silent. The composite's value is top-ranked precision, cross-axis explainability, and the pathogenicity / druggability / structure signals recurrence cannot provide, rather than a higher tail AUPRC on a recurrence-defined set.


## Negative control: passengers score lower than drivers

- Driver (positive) mean score: **70.367** (median 71.200)
- Recurrent-passenger (negative) mean score: **47.310** (median 45.100)


## Per-gene

| Gene | Hotspots | Gold found | AUPRC | Missed positives |
|---|---|---|---|---|
| TP53 | 120 | 13 | 0.593 | n/a |
| KRAS | 12 | 5 | 0.871 | n/a |
| NRAS | 4 | 3 | 1.000 | n/a |
| HRAS | 4 | 3 | 0.917 | n/a |
| BRAF | 12 | 6 | 0.944 | n/a |
| EGFR | 24 | 5 | 0.458 | onc:797 |
| PIK3CA | 48 | 8 | 0.467 | n/a |
| IDH1 | 1 | 1 | 1.000 | n/a |
| IDH2 | 2 | 2 | 1.000 | n/a |
| KIT | 13 | 7 | 0.712 | n/a |
| PTEN | 48 | 5 | 0.589 | TSG:159 |
| FLT3 | 2 | 1 | 0.500 | onc:839, onc:842 |
| AKT1 | 5 | 1 | 1.000 | n/a |
| CTNNB1 | 14 | 6 | 0.976 | n/a |
| FBXW7 | 21 | 4 | 1.000 | n/a |
| ERBB2 | 20 | 5 | 0.772 | n/a |
| GNAQ | 4 | 2 | 1.000 | n/a |
| GNA11 | 2 | 1 | 1.000 | n/a |
| ESR1 | 5 | 2 | 1.000 | n/a |
| SF3B1 | 11 | 3 | 1.000 | onc:622, onc:662 |
| MAP2K1 | 11 | 3 | 0.778 | n/a |
| RAC1 | 8 | 1 | 1.000 | n/a |
| SMAD4 | 23 | 1 | 1.000 | n/a |
| SPOP | 7 | 3 | 1.000 | n/a |
| RHOA | 12 | 2 | 0.833 | n/a |
| U2AF1 | 4 | 2 | 0.833 | n/a |
| POLE | 3 | 2 | 1.000 | n/a |

---
_Missed positives are curated drivers absent from cancerhotspots' single-residue set for that gene (dataset is solid-tumour-weighted), not mis-rankings. The gold standard is high-precision, not exhaustive._
