# Cut-matched background distribution for AlphaFold-Multimer fragment pairs

Data, code and preregistration for the manuscript:

> **High ipTM for protein fragment pairs is a geometric artefact: a preregistered background
> distribution from 24 polytopic plant transporters**
> Nguyen Bang Phi, Institute of Green and Sustainable Technology, Thu Dau Mot University,
> Ho Chi Minh City, Vietnam · ORCID [0000-0002-9385-312X](https://orcid.org/0000-0002-9385-312X)

## What this is about

When the two halves of a polytopic membrane transporter are co-folded with AlphaFold-Multimer,
a high ipTM is the **default behaviour of the cut geometry**, not evidence of an interaction.
Without a background distribution built at the same cut geometry, "these two fragments bind"
cannot be told apart from "the model reassembled the protein it was trained on".

The case that produced this result: a hypothesis that two alternatively spliced OsNRAMP6
isoforms complement each other to rebuild a functional metal-binding site.

**Headline numbers.** Across 24 arbitrary fragment pairs cut at the same chain-length fractions:
24/24 reach ipTM ≥ 0.60, 9/24 (37.5 %) reach ≥ 0.75 — while 21/24 (87.5 %) fall below the
pDockQ2 acceptance threshold of 0.23. Two metrics, one set of models, opposite conclusions.
The real isoform pair sits at percentile 70.8 on both metrics: indistinguishable from background.

## Layout

| Path | Contents |
|---|---|
| `preregistration/` | The frozen preregistration documents (in Vietnamese, the author's working language) |
| `data/` | The locked background set, per-job interface metrics, manuscript tables |
| `notebooks/` | ColabFold notebooks for every run, including the three superseded versions |
| `figures/` | Manuscript figures 1–4 |
| `manuscript/` | Manuscript source, English and Vietnamese |

### Preregistration

`01_step3a_background_distribution_vi.md` — written before a single background job was folded.
It fixes the selection rules for the background set, the cut geometry, the metrics, the decision
table, the stopping rule, and a written-down prediction.

**That prediction was wrong**, and the document says so. The author predicted the isoform pair
would fall below the 50th percentile on pDockQ2; it landed at 70.8.

`02_step3_declared_thresholds_vi.md` — thresholds and two invalidation conditions declared
before the step-3 run. The second condition fired: an arbitrary cut of the same protein at
residue 275 reached ipTM 0.773, which is what moved this work from a biological question to a
methodological one.

### Data

| File | Contents |
|---|---|
| `background_set_24_proteins.csv` | The 24 locked proteins: accession, name, organism, length, TM count, family |
| `background_metrics_24_jobs.csv` | ipTM, pDockQ2, interface pLDDT, interface PAE for each background job |
| `background_set_locked.json` | The background set as frozen before folding |
| `background_candidates_prescreened.json` | The full pre-screened candidate pool the 24 were drawn from |
| `table1`–`table3`, `tableS1` | Manuscript tables |

All background proteins are reviewed Swiss-Prot Viridiplantae entries with exactly 12
transmembrane segments, 501–597 residues, spanning 12 transporter families, with no NRAMP/SLC11
member included.

## Reproducing

The notebooks run on Google Colab with a T4 GPU, ColabFold 1.6.3 and AlphaFold2-Multimer v3,
with `--num-recycle 3 --num-models 3 --num-seeds 1 --use-gpu-relax`. Use
`step3a_background_distribution.ipynb` for the background run and
`step3_cofolding_v4_final.ipynb` for the four step-3 jobs. The earlier versions are kept because
two of them lost their output files to Colab runtime timeouts; the final version writes straight
to Google Drive.

The background run took about 6.5 GPU-hours, not the 2.5–3.5 hours estimated in the
preregistration.

## Not included

Full texts of cited papers are not redistributed here. Protein sequences come from UniProt under
the accessions listed in `background_set_24_proteins.csv`.

## Use of AI

Claude (Anthropic) assisted with pipeline code, metric extraction, statistical analysis, figure
generation, and with drafting and editing the manuscript. All computational results were produced
by the deposited scripts. The author verified every numerical value, checked every cited
reference against its primary source, and takes full responsibility for the content.

## License

Code and data in this repository: CC BY 4.0.
