# 🧬 RNAfold — RNA Structure Predictor

A web application for predicting RNA secondary structure, classifying RNA families, and visualizing 3D molecular structures in the browser.

---

## Overview

RNAfold takes an RNA nucleotide sequence as input and returns:

- **Secondary structure** in dot-bracket notation, computed with the Nussinov dynamic programming algorithm
- **RNA family classification** (tRNA, mRNA, rRNA, miRNA, snRNA, siRNA, ncRNA) using heuristic rules based on length, GC content, and structural features
- **3D structure visualization** using a real PDB file fetched from RCSB PDB, rendered interactively in the browser via NGL Viewer

---

## Tech Stack

| Layer | Technology |
|---|---|
| Backend | Python · FastAPI · Uvicorn |
| Algorithm | Nussinov Dynamic Programming (custom implementation) |
| 3D Viewer | NGL Viewer v2.0.0 (loaded from CDN) |
| External API | RCSB PDB REST API (free, no key required) |
| Frontend | Vanilla HTML · CSS · JavaScript |

---

## APIs Used

### 1. RCSB PDB — Protein Data Bank

- **What it does:** Provides real experimental 3D structure files (`.pdb` format) for known RNA molecules
- **Endpoint:** `https://files.rcsb.org/download/{PDB_ID}.pdb`
- **Authentication:** None — completely free and open
- **Rate limits:** None for standard use
- **Fallback:** If the network is unavailable or the fetch fails, the app generates a mock helical PDB structure locally

The app maps each predicted RNA family to a curated PDB ID:

| RNA Family | PDB ID | Description |
|---|---|---|
| tRNA | 4TNA | Yeast tRNA-Phe crystal structure |
| 5S rRNA | 1C2X | E. coli 5S ribosomal RNA |
| snRNA | 2LKR | U1 snRNA hairpin |
| miRNA/siRNA | 2F8S | siRNA duplex |
| mRNA | 2HOJ | mRNA cap structure |
| ncRNA (unknown) | 1KD5 | Generic RNA hairpin |

### 2. NGL Viewer (CDN)

- **What it does:** Renders 3D molecular structures in a WebGL canvas directly in the browser
- **Loaded from:** `https://cdnjs.cloudflare.com/ajax/libs/ngl/2.0.0-dev.37/ngl.js`
- **Authentication:** None
- **Docs:** http://nglviewer.org/ngl/api/

---

## Project Structure

```
rna_app/
├── main.py        # FastAPI backend — Nussinov algorithm, family classifier, PDB fetcher
├── index.html     # Single-page frontend UI
├── app.js         # Frontend JavaScript — API calls, NGL viewer control
├── style.css      # Dark biotech theme styling
└── README.md      # This file
```

---

## Getting Started

### Prerequisites

- Python 3.8+
- pip

### Installation

```bash
pip install fastapi uvicorn requests
```

### Run the backend

```bash
uvicorn main:app --reload
```

The API will be available at `http://127.0.0.1:8000`.
Interactive API docs are auto-generated at `http://127.0.0.1:8000/docs`.

### Open the frontend

Open `index.html` in your browser, or serve it locally:

```bash
python -m http.server 5500
# then visit http://localhost:5500
```

---

## API Endpoints

All endpoints accept `POST` requests with JSON body `{ "sequence": "AUGCGU..." }`.

| Endpoint | Description |
|---|---|
| `GET /` | Health check |
| `POST /predict-secondary` | Returns dot-bracket structure, GC content, pair count |
| `POST /predict-family` | Returns RNA family, confidence level, and description |
| `POST /get-structure` | Returns PDB file as plain text |
| `POST /predict-all` | Returns all of the above in one call (used by the UI) |

---

## Algorithm — Nussinov Dynamic Programming

The secondary structure is predicted using the **Nussinov algorithm**, a classic O(n³) dynamic programming method taught in bioinformatics courses.

**How it works:**

1. Build a score matrix `dp[i][j]` = maximum base pairs achievable in the subsequence from position `i` to `j`
2. Valid base pairs: A–U, G–C, G–U (Watson-Crick + wobble)
3. Minimum loop length of 3 nucleotides (avoids steric clashes)
4. Traceback through the matrix to reconstruct the dot-bracket string

**Output format:**

```
Sequence:  GCGGAUUUAGCUCAGU
Structure: ((((....))))....
           ↑              ↑
           ( = pair open  ) = pair close  . = unpaired
```

> Note: Nussinov maximises base pairs but does not model thermodynamic free energy. For research-grade predictions, tools like RNAfold (Vienna package) or Mfold are recommended.

---

## RNA Family Classification

Classification uses heuristic rules — not a trained ML model. Rules are based on:

- Sequence length
- GC content percentage
- Ratio of paired to unpaired bases
- Presence of specific motifs (e.g. 3′ CCA tail for tRNA)

| Family | Length range | Key features |
|---|---|---|
| tRNA | 60–100 nt | ~50–60% GC, often ends in CCA |
| 5S rRNA | 100–140 nt | High GC (≥55%), high pair ratio |
| miRNA/siRNA | 15–30 nt | Short, partially structured |
| snRNA | 80–300 nt | Moderate GC, high pair ratio |
| mRNA | >150 nt | Low pair ratio, may contain AUG start codon |
| ncRNA | (default) | Does not match above criteria |

---

## Sequence Input Rules

- Valid bases: `A`, `U`, `G`, `C`
- DNA sequences (containing `T`) are automatically converted — `T → U`
- Minimum length: 4 nucleotides
- Maximum length: 500 nucleotides (demo limit)
- Whitespace and newlines are stripped automatically

---

## License

MIT License — see `LICENSE` file.