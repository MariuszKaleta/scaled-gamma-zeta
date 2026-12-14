# `source/` — research manuscript and working log

This directory contains the **Markdown source of the research manuscript** behind the
compiled papers in this repository, plus the **working log** (`WORKLOG.md`).

## Status disclaimer

This is a **research manuscript, work in progress**. It is **not peer-reviewed**.
Statements are labeled by their status:

- `[twierdzenie]` — proved / verified rigorously,
- `[numeryka]` — verified numerically only,
- `[negatywne]` — attempted and refuted (a recorded dead end),
- `[otwarte]` — open.

**No Riemann Hypothesis claim is made or implied anywhere** in this material.

## Conventions

- **Chapters** (`01…15`, `A1–A3`) are the research narrative. The compiled `.tex`
  papers at the repository root are the authoritative merged version; labels and
  theorem numbering may differ between the two sides (the monograph merges them).
- **`WORKLOG.md`** is the dated session log: results, errata, corrections, and
  numerical traps. It is the highest-density record of what was actually verified.
- **Script citations.** Chapters and the log cite scripts as
  `numerics/<script>.py`; in this repository the same scripts live under
  `numerics/` at the root with **dateless filenames** (e.g. a citation
  `ch_D_proof_2026-12-13.py` corresponds to `numerics/ch_D_proof.py`).
- **Internal references.** Paths beginning with `notes/`, `Thrash/`,
  `PromiseWay/`, `MainScripts/`, or references to `.nb`/`.wl` notebooks point to
  the author's internal working archive, which is **not part of this repository**;
  such links are dangling here by design.
- Cross-links between chapters are relative and resolve within `source/`.
