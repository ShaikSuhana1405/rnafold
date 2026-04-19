"""
RNA Structure Prediction - Backend API
=======================================
This is the main FastAPI server.
It handles 3 tasks:
  1. Predict secondary structure (dot-bracket notation)
  2. Classify RNA family (tRNA, rRNA, mRNA, etc.)
  3. Fetch a real PDB structure OR return a mock one

FastAPI automatically creates API docs at: http://localhost:8000/docs
"""

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import PlainTextResponse
from pydantic import BaseModel
import re
import requests
import logging

# ─────────────────────────────────────────────
# Setup logging so we can see what's happening
# ─────────────────────────────────────────────
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# ─────────────────────────────────────────────
# Create the FastAPI app
# ─────────────────────────────────────────────
app = FastAPI(
    title="RNA Structure Predictor API",
    description="Predict secondary structure, family, and 3D structure of RNA sequences",
    version="1.0.0"
)

# ─────────────────────────────────────────────
# Allow the frontend (HTML page) to call this API
# CORS = Cross-Origin Resource Sharing
# Without this, browsers block the request
# ─────────────────────────────────────────────
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],       # Allow all origins (fine for local dev)
    allow_methods=["*"],       # Allow GET, POST, etc.
    allow_headers=["*"],       # Allow all headers
)


# ─────────────────────────────────────────────
# Data model: what the frontend sends us
# Pydantic validates the input automatically
# ─────────────────────────────────────────────
class RNAInput(BaseModel):
    sequence: str   # e.g., "AUGCGUAUGCGU"


# ═══════════════════════════════════════════════════════════════
# HELPER: Validate RNA sequence
# RNA only contains A, U, G, C (unlike DNA which has T instead of U)
# ═══════════════════════════════════════════════════════════════
def validate_rna(sequence: str) -> str:
    """
    Clean and validate the RNA sequence.
    - Convert to uppercase
    - Replace T with U (in case user pastes DNA)
    - Check only valid RNA bases remain
    """
    seq = sequence.upper().strip().replace("T", "U")  # DNA → RNA
    seq = seq.replace(" ", "").replace("\n", "")       # Remove spaces/newlines

    invalid = set(seq) - set("AUGC")
    if invalid:
        raise HTTPException(
            status_code=400,
            detail=f"Invalid characters in sequence: {invalid}. Only A, U, G, C allowed."
        )
    if len(seq) < 4:
        raise HTTPException(
            status_code=400,
            detail="Sequence too short. Please enter at least 4 nucleotides."
        )
    if len(seq) > 500:
        raise HTTPException(
            status_code=400,
            detail="Sequence too long (max 500 nt for this demo)."
        )
    return seq


# ═══════════════════════════════════════════════════════════════
# HELPER: Predict Secondary Structure (Nussinov Algorithm)
# 
# What is secondary structure?
# RNA folds on itself. Bases pair up (A-U, G-C, G-U).
# We represent this as dot-bracket notation:
#   '.' = unpaired base
#   '(' = base pairs with a ')' somewhere to the right
#   ')' = base pairs with a '(' somewhere to the left
#
# Example: "(((...)))" means the first 3 and last 3 bases pair up
#
# The Nussinov algorithm is a classic dynamic programming method.
# It's simple and beginner-friendly (used in bioinformatics courses).
# ═══════════════════════════════════════════════════════════════
def can_pair(b1: str, b2: str) -> bool:
    """Check if two RNA bases can form a Watson-Crick or wobble pair."""
    pairs = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
    return (b1, b2) in pairs


def nussinov(seq: str) -> str:
    """
    Nussinov RNA secondary structure prediction.
    
    Returns dot-bracket string like: "(((...)))"
    
    How it works:
    1. Build a score matrix dp[i][j] = max base pairs in seq[i..j]
    2. Traceback to find which bases pair up
    """
    n = len(seq)
    
    # dp[i][j] = maximum number of base pairs in the subsequence from i to j
    dp = [[0] * n for _ in range(n)]

    # Fill the table diagonally (from short subsequences to longer ones)
    for length in range(4, n + 1):          # Min loop length of 3 (gap ≥ 3)
        for i in range(n - length + 1):
            j = i + length - 1

            # Option 1: base j is unpaired
            best = dp[i][j - 1]

            # Option 2: base j pairs with some base k
            for k in range(i, j - 3):       # At least 3 bases between k and j
                if can_pair(seq[k], seq[j]):
                    score = (dp[i][k - 1] if k > i else 0) + dp[k + 1][j - 1] + 1
                    best = max(best, score)

            dp[i][j] = best

    # Traceback to build the dot-bracket string
    structure = ["."] * n

    def traceback(i, j):
        if i >= j:
            return
        # Check if j is unpaired
        if dp[i][j] == dp[i][j - 1]:
            traceback(i, j - 1)
        else:
            # Find the k that j pairs with
            for k in range(i, j - 3):
                if can_pair(seq[k], seq[j]):
                    left  = dp[i][k - 1] if k > i else 0
                    right = dp[k + 1][j - 1]
                    if left + right + 1 == dp[i][j]:
                        structure[k] = "("
                        structure[j] = ")"
                        traceback(i, k - 1)
                        traceback(k + 1, j - 1)
                        return

    traceback(0, n - 1)
    return "".join(structure)


def calculate_gc_content(seq: str) -> float:
    """GC content = fraction of G and C bases. Higher = more stable structure."""
    gc = seq.count("G") + seq.count("C")
    return round(gc / len(seq) * 100, 1)


# ═══════════════════════════════════════════════════════════════
# HELPER: Classify RNA Family
# 
# In real life this would use a trained ML model (like Infernal/BLAST).
# Here we use simple heuristic rules based on:
#   - Sequence length
#   - GC content
#   - Presence of known motifs
#
# This is a SIMPLIFIED version for educational purposes.
# ═══════════════════════════════════════════════════════════════
def classify_rna_family(seq: str, structure: str) -> dict:
    """
    Classify RNA into common families using heuristic rules.
    Returns the family name, confidence, and reasoning.
    """
    length = len(seq)
    gc     = calculate_gc_content(seq)
    pairs  = structure.count("(")
    dots   = structure.count(".")
    pair_ratio = pairs / length if length > 0 else 0

    # ── tRNA (Transfer RNA) ──────────────────────────────
    # tRNAs are ~70-90 nt, have ~50-60% GC, cloverleaf structure
    # They have the CCA tail at 3' end and often start with G
    if 60 <= length <= 100:
        has_cca = seq.endswith("CCA")
        has_anticodon_like = gc >= 45
        if has_cca and has_anticodon_like:
            return {
                "family": "tRNA",
                "confidence": "High",
                "description": "Transfer RNA — carries amino acids to ribosomes during translation.",
                "features": [f"Length: {length} nt (typical 73-93)", f"GC: {gc}%", "3' CCA tail detected"]
            }
        elif 65 <= length <= 95 and gc >= 50:
            return {
                "family": "tRNA",
                "confidence": "Medium",
                "description": "Transfer RNA — likely based on length and GC content.",
                "features": [f"Length: {length} nt", f"GC: {gc}%", "tRNA-like length range"]
            }

    # ── 5S rRNA ──────────────────────────────────────────
    # Very short ribosomal RNA, ~120 nt, high GC, very structured
    if 100 <= length <= 140 and gc >= 55 and pair_ratio >= 0.35:
        return {
            "family": "5S rRNA",
            "confidence": "Medium",
            "description": "5S Ribosomal RNA — structural component of the large ribosomal subunit.",
            "features": [f"Length: {length} nt (typical ~120)", f"GC: {gc}%", f"Pair ratio: {pair_ratio:.2f}"]
        }

    # ── snRNA (Small Nuclear RNA) ─────────────────────────
    # ~100-300 nt, involved in splicing, moderate GC
    if 100 <= length <= 300 and 40 <= gc <= 65:
        return {
            "family": "snRNA",
            "confidence": "Low-Medium",
            "description": "Small Nuclear RNA — involved in pre-mRNA splicing in the spliceosome.",
            "features": [f"Length: {length} nt", f"GC: {gc}%", "Moderate length and GC"]
        }

    # ── miRNA / siRNA ─────────────────────────────────────
    # Very short, ~18-25 nt, often low GC
    if 15 <= length <= 30:
        return {
            "family": "miRNA/siRNA",
            "confidence": "Medium",
            "description": "Micro/Small Interfering RNA — regulates gene expression post-transcriptionally.",
            "features": [f"Length: {length} nt (typical 18-25)", f"GC: {gc}%", "Short RNA signature"]
        }

    # ── mRNA ─────────────────────────────────────────────
    # Long, mostly unpaired, low pair ratio, often starts with AUG
    has_start_codon = "AUG" in seq
    if length > 150 and pair_ratio < 0.25:
        return {
            "family": "mRNA",
            "confidence": "Medium",
            "description": "Messenger RNA — encodes protein sequences, translated by ribosomes.",
            "features": [
                f"Length: {length} nt",
                f"Low pair ratio: {pair_ratio:.2f}",
                "AUG codon: " + ("Yes" if has_start_codon else "No")
            ]
        }

    # ── Default: ncRNA ────────────────────────────────────
    return {
        "family": "ncRNA (unknown)",
        "confidence": "Low",
        "description": "Non-coding RNA — exact family unclear with current sequence length/composition.",
        "features": [f"Length: {length} nt", f"GC: {gc}%", f"Pair ratio: {pair_ratio:.2f}"]
    }


# ═══════════════════════════════════════════════════════════════
# HELPER: Fetch PDB structure
# 
# We search RCSB PDB (the global protein/RNA structure database)
# for an RNA structure similar to the predicted family.
# If not found, we return a hardcoded minimal mock PDB.
# ═══════════════════════════════════════════════════════════════

# Known PDB IDs for common RNA families (curated list)
FAMILY_TO_PDB = {
    "tRNA":       "4TNA",   # Classic yeast tRNA-Phe structure
    "5S rRNA":    "1C2X",   # E. coli 5S rRNA
    "snRNA":      "2LKR",   # U1 snRNA hairpin
    "miRNA/siRNA":"2F8S",   # siRNA duplex
    "mRNA":       "2HOJ",   # mRNA cap structure
    "ncRNA (unknown)": "1KD5",  # Generic RNA hairpin
}

def fetch_pdb_structure(family: str, sequence: str) -> str:
    """
    Try to fetch a real PDB file for the RNA family.
    Falls back to a mock PDB if network is unavailable.
    """
    pdb_id = FAMILY_TO_PDB.get(family, "1KD5")

    try:
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        logger.info(f"Fetching PDB: {url}")
        response = requests.get(url, timeout=10)

        if response.status_code == 200:
            logger.info(f"Successfully fetched {pdb_id}.pdb")
            return response.text
        else:
            logger.warning(f"PDB fetch failed ({response.status_code}), using mock")
            return generate_mock_pdb(sequence, pdb_id)

    except Exception as e:
        logger.warning(f"Network error fetching PDB: {e}, using mock")
        return generate_mock_pdb(sequence, pdb_id)


def generate_mock_pdb(sequence: str, pdb_id: str = "MOCK") -> str:
    """
    Generate a minimal PDB file for visualization.
    
    PDB format: fixed-width columns
    ATOM records define each atom's position in 3D space.
    
    We place each nucleotide's phosphorus atom in a helix shape.
    This is purely for visualization — not real coordinates!
    """
    import math

    lines = [
        f"HEADER    RNA STRUCTURE                           MOCK  {pdb_id}",
        f"TITLE     PREDICTED RNA STRUCTURE ({len(sequence)} NT)",
        "REMARK  1 MOCK STRUCTURE FOR VISUALIZATION - NOT REAL COORDINATES",
        "REMARK  2 GENERATED BY RNA PREDICTOR APP",
    ]

    # Base name mapping (NGL recognizes single-letter RNA residue names)
    base_map = {"A": "A", "U": "U", "G": "G", "C": "C"}

    atom_num = 1
    for i, base in enumerate(sequence[:50]):  # Limit to 50 nt for mock
        # Place atoms in a helix (like real RNA A-form helix)
        angle   = i * 32.7 * (math.pi / 180)   # ~32.7° twist per residue
        radius  = 9.0                            # Angstroms
        rise    = i * 2.81                       # 2.81 Å rise per residue

        # Phosphorus atom (backbone)
        px = radius * math.cos(angle)
        py = radius * math.sin(angle)
        pz = rise

        # C1' atom (sugar, slightly offset)
        cx = (radius - 3.0) * math.cos(angle + 0.3)
        cy = (radius - 3.0) * math.sin(angle + 0.3)
        cz = rise + 1.5

        res_name = base_map.get(base, "N")
        chain    = "A"
        res_num  = i + 1

        # PDB ATOM format — strict 80-column fixed-width format
        # NGL requires correct column positions or it silently fails to render
        rname = base.ljust(3)   # e.g. "A  " -> use 3-char right-padded name
        # Standard PDB: cols 18-20 = residue name (right-justified in 3 chars)
        rname3 = f"  {base}"   # right-justify in 3 chars: "  A"

        lines.append(
            f"ATOM  {atom_num:5d}  P  {rname3} {chain}{res_num:4d}    "
            f"{px:8.3f}{py:8.3f}{pz:8.3f}  1.00 20.00           P  "
        )
        atom_num += 1

        lines.append(
            f"ATOM  {atom_num:5d}  C1'{rname3} {chain}{res_num:4d}    "
            f"{cx:8.3f}{cy:8.3f}{cz:8.3f}  1.00 20.00           C  "
        )
        atom_num += 1

    lines.append("END")
    return "\n".join(lines)


# ═══════════════════════════════════════════════════════════════
# API ENDPOINTS
# These are the URLs the frontend will call
# ═══════════════════════════════════════════════════════════════

@app.get("/")
def root():
    """Health check — visit this to confirm the server is running."""
    return {"message": "RNA Structure Predictor API is running!", "docs": "/docs"}


@app.post("/predict-secondary")
def predict_secondary(data: RNAInput):
    """
    Endpoint 1: Predict RNA secondary structure
    
    Input:  { "sequence": "AUGCGU..." }
    Output: { "sequence": "...", "structure": "((...))", "gc_content": 50.0, "pairs": 3 }
    """
    seq = validate_rna(data.sequence)
    logger.info(f"Predicting secondary structure for: {seq[:20]}...")

    structure = nussinov(seq)
    gc        = calculate_gc_content(seq)
    pairs     = structure.count("(")

    return {
        "sequence":   seq,
        "structure":  structure,
        "length":     len(seq),
        "gc_content": gc,
        "pairs":      pairs,
        "algorithm":  "Nussinov (Dynamic Programming)"
    }


@app.post("/predict-family")
def predict_family(data: RNAInput):
    """
    Endpoint 2: Classify RNA family
    
    Input:  { "sequence": "AUGCGU..." }
    Output: { "family": "tRNA", "confidence": "High", "description": "...", "features": [...] }
    """
    seq       = validate_rna(data.sequence)
    structure = nussinov(seq)
    result    = classify_rna_family(seq, structure)
    logger.info(f"Family predicted: {result['family']}")
    return result


@app.post("/get-structure")
def get_structure(data: RNAInput):
    """
    Endpoint 3: Get PDB structure for 3D visualization
    
    Input:  { "sequence": "AUGCGU..." }
    Output: PDB file content as plain text
    """
    seq       = validate_rna(data.sequence)
    structure = nussinov(seq)
    family    = classify_rna_family(seq, structure)["family"]
    pdb_data  = fetch_pdb_structure(family, seq)

    logger.info(f"Returning PDB structure ({len(pdb_data)} chars)")
    return PlainTextResponse(content=pdb_data, media_type="text/plain")


@app.post("/predict-all")
def predict_all(data: RNAInput):
    """
    Convenience endpoint: returns ALL predictions in one call.
    The frontend uses this to reduce the number of network requests.
    """
    seq       = validate_rna(data.sequence)
    structure = nussinov(seq)
    gc        = calculate_gc_content(seq)
    pairs     = structure.count("(")
    family    = classify_rna_family(seq, structure)
    pdb_data  = fetch_pdb_structure(family["family"], seq)

    return {
        "secondary": {
            "sequence":   seq,
            "structure":  structure,
            "length":     len(seq),
            "gc_content": gc,
            "pairs":      pairs,
        },
        "family":    family,
        "pdb":       pdb_data
    }