/**
 * RNA Structure Predictor — Frontend JavaScript
 * ===============================================
 * This file handles:
 *  1. Reading user input
 *  2. Calling the FastAPI backend
 *  3. Displaying results (secondary structure, family, 3D)
 *  4. Controlling the NGL 3D viewer
 *
 * Written in VANILLA JavaScript (no frameworks needed).
 */

// ──────────────────────────────────────────────────────────────────
// CONFIG: Change this if your backend runs on a different port
// ──────────────────────────────────────────────────────────────────
const API_BASE = "http://127.0.0.1:8000";

// ──────────────────────────────────────────────────────────────────
// GLOBAL STATE
// These variables hold data we need across multiple functions
// ──────────────────────────────────────────────────────────────────
let nglStage      = null;   // The NGL viewer stage object
let currentComp   = null;   // The currently loaded molecule component
let isSpinning    = false;  // Whether the molecule is auto-rotating
let currentPDB    = "";     // Raw PDB text (for download)
let currentRepres = "cartoon";   // Current representation type
let currentColor  = "residueindex"; // Current color scheme


// ──────────────────────────────────────────────────────────────────
// EXAMPLE SEQUENCES
// Pre-loaded sequences for quick testing
// ──────────────────────────────────────────────────────────────────
const EXAMPLES = {
  trna: "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA",
  hairpin: "GGGGCUUCGGAAAGAAGCCCC",
  mirna: "UGAGGUAGUAGGUUGUAUAGUU",
  random: () => {
    const bases = "AUGC";
    const len   = 40 + Math.floor(Math.random() * 40);
    return Array.from({length: len}, () => bases[Math.floor(Math.random() * 4)]).join("");
  }
};


// ──────────────────────────────────────────────────────────────────
// INITIALIZATION
// Runs when the page loads
// ──────────────────────────────────────────────────────────────────
document.addEventListener("DOMContentLoaded", () => {
  // NOTE: We do NOT init NGL here because #ngl-viewport is inside
  // #results which is display:none — NGL would measure 0x0 and
  // never render correctly. We init lazily in load3DStructure instead.

  if (typeof NGL === "undefined") {
    console.error("NGL library failed to load! 3D viewer will not work.");
  }

  // Live-update sequence info as user types
  const input = document.getElementById("rna-input");
  input.addEventListener("input", updateSeqInfo);
});


// ──────────────────────────────────────────────────────────────────
// LOAD EXAMPLE SEQUENCES
// Called by the example buttons in HTML
// ──────────────────────────────────────────────────────────────────
function loadExample(type) {
  const seq = type === "random" ? EXAMPLES.random() : EXAMPLES[type];
  document.getElementById("rna-input").value = seq;
  updateSeqInfo();   // Update the info bar
}


// ──────────────────────────────────────────────────────────────────
// LIVE SEQ INFO BAR
// Shows length and GC content as the user types
// ──────────────────────────────────────────────────────────────────
function updateSeqInfo() {
  const raw = document.getElementById("rna-input").value.trim();
  const seq = raw.toUpperCase().replace(/T/g, "U").replace(/\s/g, "");

  const infoBar  = document.getElementById("seq-info");
  const lenEl    = document.getElementById("seq-length");
  const gcEl     = document.getElementById("seq-gc");
  const validEl  = document.getElementById("seq-valid");

  if (seq.length === 0) {
    infoBar.classList.add("hidden");
    return;
  }

  infoBar.classList.remove("hidden");
  lenEl.textContent = `Length: ${seq.length} nt`;

  const gc = seq.split("").filter(b => b === "G" || b === "C").length;
  const gcPct = seq.length > 0 ? ((gc / seq.length) * 100).toFixed(1) : 0;
  gcEl.textContent = `GC: ${gcPct}%`;

  // Validate
  const invalid = seq.replace(/[AUGC]/g, "");
  if (invalid.length > 0) {
    validEl.textContent = `✗ Invalid chars: ${[...new Set(invalid)].join(",")}`;
    validEl.style.color = "var(--error)";
  } else {
    validEl.textContent = "✓ Valid RNA";
    validEl.style.color = "var(--accent2)";
  }
}


// ──────────────────────────────────────────────────────────────────
// MAIN PREDICT FUNCTION
// Called when the user clicks "Predict Structure"
// ──────────────────────────────────────────────────────────────────
async function predict() {
  const sequence = document.getElementById("rna-input").value.trim();

  // 1. Basic client-side check
  if (!sequence) {
    showError("Please enter an RNA sequence before predicting.");
    return;
  }

  // 2. Hide old results, show loading
  hideError();
  document.getElementById("results").classList.add("hidden");
  showLoading(true);
  setButtonDisabled(true);

  try {
    // 3. Call the backend /predict-all endpoint
    //    This returns secondary structure, family, AND pdb in one request
    setLoadingStep(1);
    const response = await fetch(`${API_BASE}/predict-all`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ sequence })   // Send the sequence as JSON
    });

    // 4. Handle HTTP errors
    if (!response.ok) {
      const err = await response.json();
      throw new Error(err.detail || `Server error: ${response.status}`);
    }

    // 5. Parse the JSON response
    const data = await response.json();
    setLoadingStep(2);

    // Small delay so users can see the loading steps animate
    await sleep(400);
    setLoadingStep(3);
    await sleep(300);

    // 6. Display all results
    displaySecondaryStructure(data.secondary);
    displayFamily(data.family);

    // 7. Load PDB into NGL viewer
    // load3DStructure reveals #results itself (must happen before NGL init)
    await load3DStructure(data.pdb_structure || data.pdb, data.family.family);

    // 8. Show loading done
    showLoading(false);

    // 9. Add fade-in and scroll
    const resultsEl = document.getElementById("results");
    resultsEl.classList.add("fade-in");
    resultsEl.scrollIntoView({ behavior: "smooth", block: "start" });

  } catch (err) {
    // Handle errors gracefully
    showLoading(false);
    showError(
      `Prediction failed: ${err.message}. ` +
      `Make sure the backend is running at ${API_BASE}`
    );
    console.error("Prediction error:", err);
  } finally {
    setButtonDisabled(false);
  }
}


// ──────────────────────────────────────────────────────────────────
// DISPLAY: Secondary Structure
// ──────────────────────────────────────────────────────────────────
function displaySecondaryStructure(data) {
  /*
   * data = {
   *   sequence:  "AUGCGU...",
   *   structure: "((..))",
   *   length:    20,
   *   gc_content: 55.0,
   *   pairs:     3
   * }
   */

  // Format sequence in chunks of 10 for readability
  document.getElementById("res-sequence").textContent  = chunkString(data.sequence, 10);
  document.getElementById("res-structure").textContent = chunkString(data.structure, 10);

  document.getElementById("stat-length").textContent = data.length;
  document.getElementById("stat-pairs").textContent  = data.pairs;
  document.getElementById("stat-gc").textContent     = `${data.gc_content}%`;
}


// ──────────────────────────────────────────────────────────────────
// DISPLAY: RNA Family
// ──────────────────────────────────────────────────────────────────
function displayFamily(data) {
  /*
   * data = {
   *   family:      "tRNA",
   *   confidence:  "High",
   *   description: "Transfer RNA...",
   *   features:    ["Length: 73 nt", "GC: 55%", ...]
   * }
   */

  document.getElementById("res-family").textContent      = data.family;
  document.getElementById("res-confidence").textContent  = data.confidence;
  document.getElementById("res-description").textContent = data.description;

  // Set the confidence bar width based on level
  const fill = document.getElementById("confidence-fill");
  const widthMap = { "High": "90%", "Medium": "60%", "Low-Medium": "45%", "Low": "25%" };
  fill.style.width = widthMap[data.confidence] || "30%";

  // Build feature tags
  const featuresEl = document.getElementById("res-features");
  featuresEl.innerHTML = "";
  (data.features || []).forEach(f => {
    const div = document.createElement("div");
    div.className = "feature-item";
    div.textContent = f;
    featuresEl.appendChild(div);
  });
}


// ──────────────────────────────────────────────────────────────────
// NGL VIEWER SETUP & 3D STRUCTURE LOADING
// NGL Viewer is a JavaScript library for 3D molecular visualization.
// Docs: http://nglviewer.org/ngl/api/
// ──────────────────────────────────────────────────────────────────

function initNGLViewer() {
  /**
   * Create the NGL Stage (the 3D canvas container).
   * We attach it to the #ngl-viewport div.
   */
  nglStage = new NGL.Stage("ngl-viewport", {
    backgroundColor: "#060a14",  // Match our dark theme
    quality: "medium",
    fogNear: 100,
    fogFar: 100
  });

  // Make the viewer responsive to window resizes
  window.addEventListener("resize", () => nglStage.handleResize());
}


async function load3DStructure(pdbText, familyName) {
  currentPDB = pdbText;

  if (!pdbText || pdbText.trim().length === 0) {
    console.error("Empty PDB data received");
    document.getElementById("pdb-source-info").textContent = "⚠ No PDB data received from server";
    return;
  }

  if (typeof NGL === "undefined") {
    document.getElementById("pdb-source-info").textContent = "⚠ NGL library not available";
    return;
  }

  // ── KEY FIX: make #results visible BEFORE creating the NGL stage ──
  // NGL reads the container's pixel dimensions at creation time.
  // If the div is hidden (display:none), it measures 0x0 and the
  // canvas never sizes correctly even after you show it later.
  const resultsEl = document.getElementById("results");
  resultsEl.classList.remove("hidden");

  // Wait one animation frame so the browser actually lays out the
  // newly-visible div and gives it real pixel dimensions.
  await new Promise(r => requestAnimationFrame(r));
  await new Promise(r => requestAnimationFrame(r)); // two frames to be safe

  // ── (Re)create the NGL stage now that the viewport has real size ──
  if (nglStage) {
    nglStage.dispose();
    nglStage = null;
    currentComp = null;
  }
  initNGLViewer();

  // Force NGL to read the new dimensions
  nglStage.handleResize();

  console.log("Loading PDB structure, length:", pdbText.length, "chars");
  const blob = new Blob([pdbText], { type: "text/plain" });

  try {
    currentComp = await nglStage.loadFile(blob, { ext: "pdb" });

    currentComp.addRepresentation(currentRepres, {
      colorScheme: currentColor,
      roughness: 0.4,
      metalness: 0.1
    });

    // Small delay then autoView so NGL has finished its internal layout
    await sleep(100);
    nglStage.handleResize();
    nglStage.autoView();

    document.getElementById("pdb-source-info").textContent =
      `${detectPDBId(pdbText)} — ${familyName}`;

  } catch (err) {
    console.error("NGL loading error:", err);
    document.getElementById("pdb-source-info").textContent =
      "⚠ Could not render 3D structure — check console";
  }
}


// ──────────────────────────────────────────────────────────────────
// VIEWER CONTROLS
// Called by buttons in the control panel
// ──────────────────────────────────────────────────────────────────

function setRepresentation(type, btn) {
  /**
   * Change how the molecule looks:
   * - cartoon:    ribbon/tube representation (good for RNA)
   * - ball+stick: atoms as balls, bonds as sticks
   * - spacefill:  atoms as large spheres (van der Waals radii)
   * - licorice:   thin sticks for bonds
   */
  currentRepres = type;
  if (!currentComp) return;

  currentComp.removeAllRepresentations();
  currentComp.addRepresentation(type, {
    colorScheme: currentColor,
    roughness: 0.4,
    metalness: 0.1
  });

  // Update button active state within the same ctrl-group
  if (btn) {
    btn.closest(".ctrl-group").querySelectorAll(".ctrl-btn").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
  }
}


function setColor(scheme, btn) {
  /**
   * Change the molecule coloring:
   * - residueindex: rainbow from N to C terminus
   * - element:      CPK colors (C=gray, N=blue, O=red, P=orange)
   * - bfactor:      blue-to-red by flexibility
   */
  currentColor = scheme;
  if (!currentComp) return;

  currentComp.removeAllRepresentations();
  currentComp.addRepresentation(currentRepres, {
    colorScheme: scheme,
    roughness: 0.4,
    metalness: 0.1
  });

  if (btn) {
    btn.closest(".ctrl-group").querySelectorAll(".ctrl-btn").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
  }
}


function resetView() {
  /** Zoom and center back to the default view. */
  if (nglStage) nglStage.autoView();
}


function toggleSpin() {
  /** Start/stop the molecule spinning animation. */
  isSpinning = !isSpinning;
  if (nglStage) nglStage.setSpin(isSpinning);
}


function downloadPDB() {
  /** Download the PDB text as a file. */
  if (!currentPDB) {
    alert("No PDB data to download yet.");
    return;
  }

  const blob = new Blob([currentPDB], { type: "text/plain" });
  const url  = URL.createObjectURL(blob);
  const a    = document.createElement("a");
  a.href     = url;
  a.download = "rna_structure.pdb";
  a.click();
  URL.revokeObjectURL(url);
}


// ──────────────────────────────────────────────────────────────────
// UI HELPER FUNCTIONS
// Small utility functions for common UI tasks
// ──────────────────────────────────────────────────────────────────

function showLoading(show) {
  const el = document.getElementById("loading");
  if (show) {
    el.classList.remove("hidden");
    // Reset loading steps
    document.querySelectorAll(".lstep").forEach(s => s.classList.remove("active"));
  } else {
    el.classList.add("hidden");
  }
}

function setLoadingStep(step) {
  /** Highlight the current loading step (1, 2, or 3). */
  for (let i = 1; i <= 3; i++) {
    const el = document.getElementById(`lstep-${i}`);
    if (i <= step) el.classList.add("active");
    else el.classList.remove("active");
  }
}

function showError(message) {
  const box  = document.getElementById("error-box");
  const text = document.getElementById("error-text");
  text.textContent = message;
  box.classList.remove("hidden");
}

function hideError() {
  document.getElementById("error-box").classList.add("hidden");
}

function setButtonDisabled(disabled) {
  document.getElementById("predict-btn").disabled = disabled;
}

function sleep(ms) {
  /** Pause execution for `ms` milliseconds (used for animation timing). */
  return new Promise(resolve => setTimeout(resolve, ms));
}

function chunkString(str, size) {
  /**
   * Split a long string into chunks separated by spaces.
   * Makes dot-bracket notation easier to read.
   * 
   * Example: "AUGCAUGCAUGC" → "AUGCAUGCA UGCAUGCAUG"
   *          with size=10
   */
  const chunks = [];
  for (let i = 0; i < str.length; i += size) {
    chunks.push(str.slice(i, i + size));
  }
  return chunks.join(" ");
}

function detectPDBId(pdbText) {
  /**
   * Try to extract the PDB ID from the HEADER line of a PDB file.
   * PDB files have a fixed format where the ID is at columns 62-66 of HEADER.
   */
  const match = pdbText.match(/^HEADER.{54}(\S+)/m);
  return match ? match[1] : "MOCK";
}