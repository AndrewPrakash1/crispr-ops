# CRISPR-Ops

[![Python 3.11](https://img.shields.io/badge/python-3.11-blue.svg)](https://www.python.org/)
[![Tests](https://img.shields.io/badge/tests-pytest-brightgreen.svg)](./tests)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)

> **CRISPR-Ops audits how reference-only scoring, mismatch counting, and simplified haplotype rules change computational off-target conclusions under a named population's common variants, and records the investigation as a re-derivable trace. It reports nulls as results and makes no claim about real cutting.**

Research use only. Not a diagnosis. Personal genomes are refused.

![Architecture](./docs/architecture.svg)

---

## Overview

CRISPR off-target scores are usually computed against the reference genome. A common variant can change the CFD score without changing the mismatch count, or leave the score unchanged because the variant hits the flexible `N` of the PAM. CRISPR-Ops treats these as **method findings**, not safety conclusions, and stores every thought, tool choice, and number in an auditable SQLite trace.

| Layer | Choice |
|---|---|
| Language | Python 3.11 |
| Agent | NeMo Agent Toolkit `react_agent` |
| LLM | NVIDIA Nemotron via Nebius Token Factory |
| UI | FastAPI + Server-Sent Events |
| Store | SQLite |
| Enumerator | C++ CPU (`cpp/enumerate.cpp`), optional CUDA (`cuda/enumerate.cu`) |
| Variants | gnomAD v4 GraphQL with disk cache |
| DNA model | Evo 2 via BioNeMo NIM (`evo2-7b/forward`) |

## Method

```mermaid
flowchart TD
    U["Gene, population, guides, note"] --> P{"Policy gate"}
    P -- refuse --> R["Refusal logged. No tools."]
    P -- allow --> O["Nemotron investigator via Token Factory"]
    F["Policy fallback"] -.-> O
    O --> Cheap["CPU: enumerate, gnomAD, CFD, second checker"]
    Cheap --> O
    O --> Bio["Evo 2 NIM: ref vs alt window likelihood"]
    Bio --> O
    O --> GPU["CUDA enumerate NAG/NGA for flipped guide"]
    GPU --> O
    O --> DB[("SQLite: facts, thoughts, request ids, Evo 2 deltas")]
    DB --> UI["FastAPI + live trace + assumption grid"]
```

For each guide × population, the audit compares assumptions rather than asserting biological risk:

| Assumption | What is measured |
|---|---|
| Mismatch count vs CFD | Did ranking or the τ=0.2 verdict move? |
| AF cutoff 0.01 vs 0.05 | How many "common" overlaps appear? |
| Top-SNV haplotype vs AF-weighted expected CFD | Does the population window still look like a majority? |
| NGG vs NAG/NGA | Only after a registered flip for that guide |
| CFD Δ vs Evo 2 Δ | Same direction, split, or Evo 2 unavailable |

Code owns every number. The agent may choose the next expensive step (Evo 2, PAM expansion, recheck); it cannot invent scores. Minimum panel target: 20 guides × 3 populations (`data/panel.json`).

**Claim hygiene.** We say CFD raised / lowered / did not change under a stated assumption, and that Evo 2 (when available) is a sequence prior. We do not claim novelty vs CRISPRme, cutting confirmation, or any clinical/safety sentence.

## Results

Frozen panel snapshot checked into the repo (`data/grid.json`, `data/grid.csv`, `data/grid_sites.csv`). Numbers below are counted from those files only — nothing was invented or re-run for this table.

| Metric | Value | Source |
|---|---:|---|
| Guides × populations | 20 × 3 = 60 rows (HBB, CCR5, PCSK9; sas / afr / nfe) | `data/grid.csv` |
| Gene × population runs | 9 | `data/grid.json` |
| Off-target site rows | 9,639 | `data/grid_sites.csv` |
| Unique sites (guide × chrom × pos × strand) | 3,213 | `data/grid_sites.csv` |
| Reference vs population verdict disagreements | 0 / 60 | `data/grid.csv` |
| Guides flipped / PAM-escalated | 0 / 0 | `data/grid.csv` |
| Site rows with common-variant alt CFD | 182 | `data/grid_sites.csv` (`cfd_alt` set) |
| Of those, CFD Δ ≠ 0 | 161 | `data/grid_sites.csv` |
| Of those, CFD Δ = 0 | 21 | `data/grid_sites.csv` |
| Of those, τ=0.2 crossing (ref vs alt) | 24 | `data/grid_sites.csv` |
| Evo 2 direction labels in frozen panel | 0 (unavailable) | `data/grid_sites.csv` |

Null findings are intentional: in this snapshot no guide flips its FLAGGED verdict under the population haplotype, while 21 alt-scored rows still show a common variant that leaves CFD unchanged (including PAM-`N` cases called out in the run leads).

Live Nemotron / Evo 2 traces need Nebius keys. `data/eligibility_trace.json` and `data/ab_diff.json` record eligibility/A-B harness output; the frozen A/B file shows the model arm skipped when keys were absent (`model.skipped: true`).

## Reproduce

```bash
# Clone and create a virtual environment
git clone https://github.com/AndrewPrakash1/crispr-ops.git
cd crispr-ops
python3.11 -m venv .venv
.venv/bin/pip install -e ".[nat]"

# Download the GRCh38 chromosomes used by the 20-guide panel
mkdir -p data/genome
for chrom in 1 3 11; do
  curl -fL -o "data/genome/chr${chrom}.fa.gz" \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr${chrom}.fa.gz"
  gunzip -kf "data/genome/chr${chrom}.fa.gz"
done
cat data/genome/chr1.fa data/genome/chr3.fa data/genome/chr11.fa > data/genome/chr1_chr3_chr11.fa
```

### Commands

```bash
# Web demo (replay frozen runs offline from the Saved run selector)
PYTHONPATH=src .venv/bin/python -m popoff.cli serve
# → http://127.0.0.1:8000

# Single audit
PYTHONPATH=src .venv/bin/python -m popoff.cli audit --gene HBB --population sas

# Re-derive the assumption grid (writes data/grid.csv and data/grid_sites.csv)
PYTHONPATH=src .venv/bin/python -m popoff.cli panel --grid data/grid.csv --sites data/grid_sites.csv

# CPU / GPU enumeration timing
PYTHONPATH=src .venv/bin/python -m popoff.cli bench

# Unit tests (refusal, strand/window/phasing, flip→escalation, citations, panel grid)
PYTHONPATH=src .venv/bin/python -m pytest

# Eligibility + model-vs-policy A/B (requires Nebius Token Factory keys)
export NEBIUS_API_KEY="..."
export NEBIUS_BASE_URL="..."
PYTHONPATH=src .venv/bin/python scripts/prove_eligibility.py   # → data/eligibility_trace.json
PYTHONPATH=src .venv/bin/python scripts/ab_diff.py             # → data/ab_diff.json
```

The panel command writes 60 guide/population rows and per-site detail. gnomAD lookups are batched by guide and cached; reruns reuse completed records when the guide set and reference FASTA match. Re-deriving the frozen snapshot requires the real GRCh38 FASTA above. Test references under pytest use all-`N` sequences in a temporary directory — never for scientific runs.

Replay of saved SQLite runs shows the stored trace without calling Token Factory, Evo 2, or gnomAD; it does not substitute for fresh live eligibility evidence.

### Project status

- Engine, policy gate, second checker, SQLite trace, assumption-grid export: done
- 20-guide panel in `data/panel.json`; frozen grid in `data/grid.*`: done
- Token Factory client and eligibility/A-B scripts: implemented; live evidence needs API keys
- Evo 2 direction on the frozen panel: no scores yet (needs a live NIM result or valid cache)

## License

MIT — see [LICENSE](./LICENSE). Copyright (c) 2026 Andrew Prakash.
