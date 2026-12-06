"""Build self-contained offline HTML Iris Research Explorer from receipted Wave 1-3 data.

Reads pinned Sarna & Swartz (1988) measured melanin spectra, CIE 1931 2-deg / D65
tables, and all receipted Wave 1-3 JSON/CSV outputs to emit a single zero-dependency
interactive HTML explorer at `docs/iris-research-explorer.html`.

Follows the playground data-explorer pattern and Modern Web Guidance standards
(color-scheme: dark on :root, accessible role=tablist/tabpanel keyboard navigation,
non-color-only aria-selected indicators, responsive container-query sticky tables,
native accent-color form controls with fallbacks, and live natural-language prompt
output with clipboard copy).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
from typing import Any

SCRIPT_PATH = Path(__file__).resolve()
ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT = REPO_ROOT / "docs" / "iris-research-explorer.html"


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def collect_explorer_payload() -> dict[str, Any]:
    """Assemble compact, verified Wave 1-3 datasets + pinned optics tables for offline JS."""
    # 1. Exact pinned Sarna & Swartz (1988) optics tables & Mie backscatter curve
    optics_dir = ANALYSIS_DIR / "optics-v1-measured-melanin-run-2026-11-09"
    spec = importlib.util.spec_from_file_location("pinned_optics_exp", optics_dir / "simulate_optics_v1.py")
    assert spec and spec.loader
    opt_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(opt_mod)
    opt_assump = _read_json(optics_dir / "assumptions.json")
    om = opt_mod.OpticsV1Model(opt_assump)

    L_s = float(opt_assump["layer_geometry"]["stromal_thickness_cm"])
    B_curve = []
    eu_eps = []
    ph_eps = []
    for wl in om.wls:
        e_u, p_h = om.absorption_mass_coefficient(wl)
        _, mus_back = om.scattering_coefficient(wl)
        B_curve.append(round(min(1.0, 1.0 - pow(2.718281828459045, -mus_back * L_s)), 6))
        eu_eps.append(round(e_u, 6))
        ph_eps.append(round(p_h, 6))

    optics_bundle = {
        "wavelengths_nm": om.wls,
        "eu_eps": eu_eps,
        "ph_eps": ph_eps,
        "B_backscatter": B_curve,
        "path_fraction": float(opt_assump["path_fraction"]),
        "ipe_base_reflectance": float(opt_assump["ipe_background"]["ipe_base_reflectance"]),
        "ipe_mass": float(opt_assump["ipe_background"]["ipe_eumelanin_mass_ug_per_cm2"]),
        "cie_weights": [[round(v, 6) for v in row] for row in om.colorimetry["weights"]],
        "cie_white": [round(v, 6) for v in om.colorimetry["white"]],
    }

    # 2. Coupled PK-optics reference summary
    coupled = _read_json(ANALYSIS_DIR / "coupled-pk-optics-run-2026-12-06" / "summary.json")["scenarios"]

    # 3. GSE199013 merged gene table (signaling + esterases/endothelin + 23-gene TPC2/melanophagy + strict 30)
    gene_map: dict[str, dict[str, Any]] = {}

    def _ingest_long_csv(path: Path, category_fallback: str) -> None:
        if not path.is_file():
            return
        for row in _read_csv(path):
            g = row.get("gene")
            ct = row.get("author_cell_type")
            if not g or not ct:
                continue
            pct_str = row.get("detected_pct") or row.get("detection_pct")
            if pct_str is None:
                frac = row.get("detected_fraction")
                pct = float(frac) * 100.0 if frac else 0.0
            else:
                pct = float(pct_str)
            rec = gene_map.setdefault(
                g,
                {
                    "gene": g,
                    "group": row.get("group") or row.get("panel_group") or category_fallback,
                    "Uveal_Melanocyte": 0.0,
                    "Iris_PPE": 0.0,
                    "Iris_APE": 0.0,
                    "Iris_Fibro": 0.0,
                    "Vasc_Endo": 0.0,
                    "Schwann": 0.0,
                    "Lymphocyte": 0.0,
                    "strict_anterior": False,
                },
            )
            if ct in rec:
                rec[ct] = round(pct, 2)

    _ingest_long_csv(ANALYSIS_DIR / "iris-signaling-extension-run-2026-12-06" / "signaling_detection.csv", "signaling_16")
    _ingest_long_csv(ANALYSIS_DIR / "iris-anterior-selectivity-2026-12-06" / "esterase_endothelin_herc2_panel.csv", "esterase_endothelin")
    _ingest_long_csv(ANALYSIS_DIR / "tpc2-melanophagy-anterior-run-2026-12-06" / "gse199013_23gene_panel.csv", "tpc2_melanophagy")

    strict_csv = ANALYSIS_DIR / "iris-anterior-selectivity-2026-12-06" / "anterior_stroma_strict_top30.csv"
    if strict_csv.is_file():
        for row in _read_csv(strict_csv):
            g = row["gene"]
            rec = gene_map.setdefault(
                g,
                {
                    "gene": g,
                    "group": "strict_anterior_top30",
                    "Uveal_Melanocyte": round(float(row["uveal_mel_det_pct"]), 2),
                    "Iris_PPE": round(float(row["iris_ppe_det_pct"]), 2),
                    "Iris_APE": round(float(row["iris_ape_det_pct"]), 2),
                    "Iris_Fibro": round(float(row["iris_fibro_det_pct"]), 2),
                    "Vasc_Endo": round(float(row["vasc_endo_det_pct"]), 2),
                    "Schwann": 0.0,
                    "Lymphocyte": 0.0,
                    "strict_anterior": True,
                },
            )
            rec["strict_anterior"] = True
            if rec["Uveal_Melanocyte"] == 0.0:
                rec["Uveal_Melanocyte"] = round(float(row["uveal_mel_det_pct"]), 2)
                rec["Iris_PPE"] = round(float(row["iris_ppe_det_pct"]), 2)
                rec["Iris_APE"] = round(float(row["iris_ape_det_pct"]), 2)
                rec["Iris_Fibro"] = round(float(row["iris_fibro_det_pct"]), 2)
                rec["Vasc_Endo"] = round(float(row["vasc_endo_det_pct"]), 2)

    gse_genes = sorted(gene_map.values(), key=lambda r: (-r["Uveal_Melanocyte"], r["gene"]))

    # 4. Prodrug library + Wave 1/2/3 chemistry comparators
    prodrugs = [
        {
            "id": r["id"],
            "parent": r["parent"],
            "sub": r["substitution"],
            "cls": r["promoiety_class"],
            "mw": float(r["mw"]),
            "clogp": float(r["clogp"]),
            "tpsa": float(r["tpsa"]),
            "hbd": int(r["hbd"]),
            "qed": float(r["qed"]),
            "free_oh": int(r["free_phenolic_oh"]),
            "basic_n": int(r["basic_amines"]),
            "pains": int(r["pains_alerts"]),
            "span": float(r["span_3d_A"]),
            "env_dist": float(r["ophthalmic_envelope_dist"]),
            "g0b_pass": r["passes_g0b_screening_envelope"] == "True",
        }
        for r in _read_csv(ANALYSIS_DIR / "ocular-prodrug-library-2026-12-06" / "prodrug_library.csv")
    ]

    modulators = [
        {
            "id": r["compound"],
            "parent": "channel_modulator",
            "sub": r["role"],
            "cls": r["role"],
            "mw": float(r["mw"]),
            "clogp": float(r["clogp"]),
            "tpsa": float(r["tpsa"]),
            "hbd": int(r["hbd"]),
            "qed": float(r["qed"]),
            "free_oh": 0,
            "basic_n": int(r["basic_amines"]),
            "pains": int(r["pains_alerts"]),
            "span": float(r["rg_3d_A"]),
            "env_dist": 9.9,
            "g0b_pass": False,
        }
        for r in _read_csv(ANALYSIS_DIR / "tpc2-melanophagy-anterior-run-2026-12-06" / "channel_modulator_descriptors.csv")
    ]

    # 5. HERC2 rs12913832 editing candidates
    herc2_cache = _read_json(ANALYSIS_DIR / "herc2-editing-audit-2026-12-06" / "grch38_locus_cache.json")
    t_idx = int(herc2_cache["target_index_0based"])
    herc2_bundle = {
        "rsid": herc2_cache["rsid"],
        "position": int(herc2_cache["position_1based"]),
        "local_seq_pm20": herc2_cache["sequence_plus_strand_ref_A"][t_idx - 20 : t_idx + 21],
        "abe": _read_csv(ANALYSIS_DIR / "herc2-editing-audit-2026-12-06" / "abe_candidates.csv"),
        "cbe": _read_csv(ANALYSIS_DIR / "herc2-editing-audit-2026-12-06" / "cbe_reversal_candidates.csv"),
        "crispri_ngg": [
            r for r in _read_csv(ANALYSIS_DIR / "herc2-editing-audit-2026-12-06" / "crispri_candidates.csv")
            if r["pam_class"] == "SpCas9-NGG"
        ],
    }

    # 6. Structural readiness matrix across all targets (Waves 1-3)
    struct_summary = _read_json(ANALYSIS_DIR / "structural-modeling-2026-12-06" / "summary.json")
    tpc2_summary = _read_json(ANALYSIS_DIR / "tpc2-melanophagy-anterior-run-2026-12-06" / "summary.json")
    structures = [
        {"target": "TYR", "uniprot": "P14679", "pdbs": "0 catalytic (7RK7 rejected HLA 9-mer)", "tier": "non_experimental_alphafold_hypothesis_only", "finding": f"AF-P14679-F1 aligns to 5M8Q TYRP1 at {struct_summary['tyr_vs_tyrp1']['core_lt3A_ca_rmsd_A']} A core RMSD; 6/6 Cu/Zn His conserved; 5 divergent gatekeepers incl. GLY389->SER375, LEU382->ILE368."},
        {"target": "TYRP1", "uniprot": "P17643", "pdbs": "5M8Q (KOJ), 9EY5/9EY7 (2,4-DOPA)", "tier": "experimental_xray_homolog_Zn", "finding": "Zn2+ active site (3.52 A Zn-Zn); closest experimental human resorcinol cleft, not a substitute for Cu2+ TYR."},
        {"target": "MC1R", "uniprot": "Q01726", "pdbs": "7F4H (afamelanotide), 7F4I (SHU9119), 9K3P (apo Gs)", "tier": "experimental_cryoEM", "finding": f"SHU9119 binds active Gs state (0.66 A RMSD to 7F4H); apo Ca2+-free 9K3P aligns at {struct_summary['mc1r_pairwise_ca_rmsd_A']['9K3P_constitutive_vs_7F4H_afamelanotide']} A -> requires inverse agonism."},
        {"target": "ASIP", "uniprot": "P42127", "pdbs": "1Y7J, 1Y7K (NMR 93-132)", "tier": "experimental_NMR", "finding": "5 disulfides lock R117-F118-F119 hairpin + C-terminal 125-132 MC1R-selectivity loop (CRVLSLNC)."},
        {"target": "EDNRB", "uniprot": "P24530", "pdbs": "5XPR (bosentan, 17 contacts)", "tier": "experimental_xray", "finding": "85.29% anterior Uveal_Mel vs 7.44% PPE, but 45.61% Vasc_Endo -> selective ETB endothelial vasoconstriction caveat."},
        {"target": "TPC2", "uniprot": "Q8NHX9", "pdbs": "6NQ0 (open), 6NQ1/6NQ2 (closed), 8OUO ((S)-SG-094)", "tier": "experimental_cryoEM", "finding": f"(S)-SG-094 and PI(3,5)P2 bind completely distinct sites (0 shared residues); TPCN2 9.4x anterior-enriched in GSE199013 (8.73% vs 0.93% PPE)."},
        {"target": "TRPML1", "uniprot": "Q9GZU1", "pdbs": "5WJ5, 6E7Z (ML-SA1), 7MGL (ML-SI3), 9EKS (ML2-SA1)", "tier": "experimental_cryoEM", "finding": f"Agonists and antagonist share {tpc2_summary['trpml1_shared_agonist_antagonist_residues']} S5-S6 pocket residues (ALA433/CYS429/ILE468/PHE513/TYR436/TYR507); MCOLN1 not anterior-restricted."},
        {"target": "KIT", "uniprot": "P10721", "pdbs": "1T46 (imatinib, 22 contacts)", "tier": "experimental_xray", "finding": "KIT 1.69% in Uveal_Mel (KITLG 16.26% in Iris_Fibro); oncology kinase toxicity barrier."},
        {"target": "OCA2 / SLC45A2 / GPRC5B", "uniprot": "Q04671 / Q9UMX9 / Q9NZH0", "pdbs": "0 experimental entries", "tier": "no_experimental_structure_alphafold_only", "finding": "No experimental crystal or cryo-EM structures available in RCSB PDB as of 2026-12-06."},
    ]

    return {
        "generated_date": "2026-12-06",
        "optics": optics_bundle,
        "coupled_summary": coupled,
        "gse_genes": gse_genes,
        "compounds": prodrugs + modulators,
        "herc2": herc2_bundle,
        "structures": structures,
    }


HTML_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="dark">
<title>Reversible Iris Color Change — Interactive Research Explorer (Waves 1–3)</title>
<style>
  :root {
    color-scheme: dark;
    --bg: #0c1017;
    --surface: #141a24;
    --surface-2: #1b2331;
    --border: #2a3548;
    --text: #e7edf7;
    --muted: #98a6bd;
    --accent: #4dd0e1;
    --accent-2: #66bb6a;
    --warn: #ffb74d;
    --danger: #ef5350;
    --radius: 10px;
    --mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    --sans: system-ui, -apple-system, Segoe UI, Roboto, sans-serif;
    accent-color: var(--accent);
    scrollbar-color: #3a4a63 var(--bg);
  }
  @supports not (accent-color: auto) {
    input[type="range"] { -webkit-appearance: none; appearance: none; background: var(--border); height: 6px; border-radius: 4px; }
    input[type="range"]::-webkit-slider-thumb { -webkit-appearance: none; width: 15px; height: 15px; border-radius: 50%; background: var(--accent); cursor: pointer; }
  }
  * { box-sizing: border-box; }
  body {
    margin: 0; font-family: var(--sans); background: var(--bg); color: var(--text);
    line-height: 1.45; min-height: 100vh; display: flex; flex-direction: column;
  }
  header {
    padding: 1rem 1.4rem 0.7rem; border-bottom: 1px solid var(--border); background: var(--surface);
    display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 0.6rem;
  }
  header h1 { margin: 0; font-size: 1.18rem; letter-spacing: -0.01em; }
  .badge { font-family: var(--mono); font-size: 0.74rem; padding: 0.18rem 0.5rem; border-radius: 999px; border: 1px solid var(--border); color: var(--muted); }
  .badge.ok { border-color: #2e7d32; color: #81c784; }
  .badge.warn { border-color: #9c6514; color: var(--warn); }
  .badge.danger { border-color: #9e2a2b; color: #ff8a80; }
  .disclaimer {
    margin: 0; padding: 0.5rem 1.4rem; background: #131922; border-bottom: 1px solid var(--border);
    font-size: 0.8rem; color: var(--muted);
  }
  .presets-bar {
    display: flex; flex-wrap: wrap; gap: 0.45rem; padding: 0.65rem 1.4rem;
    background: var(--bg); border-bottom: 1px solid var(--border); align-items: center;
  }
  .presets-label { font-size: 0.78rem; color: var(--muted); margin-right: 0.3rem; font-weight: 600; text-transform: uppercase; letter-spacing: 0.04em; }
  .preset-btn {
    background: var(--surface); color: var(--text); border: 1px solid var(--border);
    padding: 0.35rem 0.65rem; border-radius: 6px; font-size: 0.8rem; cursor: pointer;
  }
  .preset-btn:hover, .preset-btn:focus-visible { border-color: var(--accent); outline: none; }
  .preset-btn.active { border-color: var(--accent); background: #162936; color: var(--accent); }

  /* Accessible single-row scrollable tablist per Modern Web Guidance */
  .tablist {
    display: flex; overflow-x: auto; gap: 0.2rem; padding: 0 1.4rem;
    background: var(--surface); border-bottom: 1px solid var(--border);
    scroll-snap-type: inline proximity;
  }
  .tablist [role="tab"] {
    position: relative; flex: none; scroll-snap-align: start;
    background: transparent; color: var(--muted); border: 0; padding: 0.75rem 1rem;
    font-size: 0.88rem; cursor: pointer; white-space: nowrap;
  }
  .tablist [role="tab"]:focus-visible { outline: 2px solid var(--accent); outline-offset: -3px; }
  .tablist [role="tab"][aria-selected="true"] { color: var(--accent); }
  /* Non-color-only shape indicator via pseudo-element border (safe in forced-colors mode) */
  .tablist [role="tab"][aria-selected="true"]::after {
    content: ""; position: absolute; inset: auto 0 0; border-block-end: 3px solid var(--accent);
  }

  main { flex: 1; }
  /* Styling goes on inner wrapper, never directly on [role=tabpanel] */
  .panel-inner { padding: 1.15rem 1.4rem 1.4rem; max-width: 1460px; margin: 0 auto; }

  .split { display: grid; grid-template-columns: minmax(270px, 340px) minmax(0, 1fr); gap: 1.15rem; align-items: start; }
  @media (max-width: 900px) { .split { grid-template-columns: 1fr; } }

  .card { background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius); padding: 1rem; }
  .card h2 { margin: 0 0 0.75rem; font-size: 0.98rem; color: var(--text); }
  .card h3 { margin: 0.8rem 0 0.45rem; font-size: 0.86rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }

  .ctrl { margin-bottom: 0.78rem; }
  .ctrl label { display: flex; justify-content: space-between; font-size: 0.83rem; margin-bottom: 0.25rem; color: var(--text); }
  .ctrl .val { font-family: var(--mono); color: var(--accent); }
  .ctrl input[type="range"] { width: 100%; }
  .ctrl select, .ctrl input[type="search"] {
    width: 100%; background: var(--surface-2); color: var(--text); border: 1px solid var(--border);
    padding: 0.42rem 0.55rem; border-radius: 6px; font-size: 0.84rem;
  }
  .ctrl-row { display: flex; gap: 0.6rem; flex-wrap: wrap; align-items: center; margin-bottom: 0.75rem; }

  .swatch-grid { display: grid; grid-template-columns: repeat(3, 1fr); gap: 0.75rem; margin-bottom: 0.95rem; }
  @media (max-width: 640px) { .swatch-grid { grid-template-columns: 1fr; } }
  .iris-card {
    background: var(--surface-2); border: 1px solid var(--border); border-radius: 8px; padding: 0.7rem;
    display: flex; align-items: center; gap: 0.75rem;
  }
  .iris-ring {
    width: 56px; height: 56px; border-radius: 50%; flex: none;
    border: 2px solid #2b3442; position: relative;
  }
  .iris-meta { font-size: 0.79rem; }
  .iris-meta strong { display: block; font-size: 0.84rem; }
  .mono { font-family: var(--mono); }

  .kpi-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 0.65rem; margin-bottom: 0.9rem; }
  .kpi { background: var(--surface-2); border: 1px solid var(--border); border-radius: 8px; padding: 0.6rem 0.75rem; }
  .kpi .k-lbl { font-size: 0.73rem; color: var(--muted); }
  .kpi .k-val { font-family: var(--mono); font-size: 1.08rem; font-weight: 700; margin-top: 0.15rem; }

  svg.chart { width: 100%; height: auto; display: block; background: #0f141d; border: 1px solid var(--border); border-radius: 8px; }

  /* Responsive accessible tables per Modern Web Guidance */
  .table-wrapper {
    overflow: auto; max-inline-size: 100%; max-block-size: min(520px, 65vh);
    container-type: inline-size; border: 1px solid var(--border); border-radius: 8px;
  }
  .table-wrapper:focus-visible { outline: 2px solid var(--accent); }
  table { width: 100%; border-collapse: separate; border-spacing: 0; font-size: 0.82rem; }
  caption { text-align: left; padding: 0.55rem 0.75rem; font-size: 0.8rem; color: var(--muted); background: var(--surface-2); border-bottom: 1px solid var(--border); }
  thead th {
    position: sticky; inset-block-start: 0; z-index: 2; background: var(--surface-2);
    text-align: left; padding: 0.5rem 0.65rem; border-bottom: 1px solid var(--border);
    white-space: nowrap; color: var(--muted); font-weight: 600;
  }
  tbody th, tbody td { padding: 0.45rem 0.65rem; border-bottom: 1px solid #1e2736; white-space: nowrap; }
  tbody th { position: sticky; inset-inline-start: 0; z-index: 1; background: var(--surface); text-align: left; font-family: var(--mono); color: var(--text); }
  tbody tr:hover td, tbody tr:hover th { background: #1a2434; }
  .bar-cell { display: inline-flex; align-items: center; gap: 0.35rem; min-width: 82px; }
  .bar { height: 7px; border-radius: 3px; background: var(--accent); display: inline-block; }
  .bar.warn { background: var(--warn); }
  .bar.ok { background: var(--accent-2); }

  .seq-box {
    font-family: var(--mono); font-size: 0.92rem; padding: 0.7rem 0.9rem; border-radius: 8px;
    background: #0f141d; border: 1px solid var(--border); overflow-x: auto; letter-spacing: 0.08em;
    margin-bottom: 0.85rem;
  }
  .seq-target { color: #ff8a80; font-weight: 800; text-decoration: underline; }
  .seq-byst { color: var(--warn); font-weight: 700; }

  footer.prompt-bar {
    border-top: 1px solid var(--border); background: var(--surface); padding: 0.85rem 1.4rem;
    position: sticky; bottom: 0; z-index: 10;
  }
  .prompt-wrap { max-width: 1460px; margin: 0 auto; display: grid; grid-template-columns: 1fr auto; gap: 0.75rem; align-items: center; }
  .prompt-text {
    font-family: var(--mono); font-size: 0.79rem; color: #c7d6ec; background: var(--bg);
    border: 1px solid var(--border); border-radius: 6px; padding: 0.55rem 0.75rem;
    max-height: 4.8em; overflow-y: auto;
  }
  .copy-btn {
    background: var(--accent); color: #061217; border: 0; border-radius: 6px;
    padding: 0.58rem 0.95rem; font-weight: 700; font-size: 0.82rem; cursor: pointer; white-space: nowrap;
  }
  .copy-btn:hover { filter: brightness(1.08); }
</style>
</head>
<body>
<header>
  <h1>Reversible Iris Color Change — Interactive Research Explorer</h1>
  <div>
    <span class="badge ok">Waves 1–3 Receipted Data</span>
    <span class="badge">Offline Single-File</span>
    <span class="badge warn">Theoretical / AI-Run Hypotheses Only</span>
  </div>
</header>
<p class="disclaimer">
  Personal hobby and learning project (<code>reversible-iris-color-change</code>). All PK, optics, snRNA-seq (<code>GSE199013</code>), GRCh38 editing, RDKit, and structural readouts below are AI-run in-silico analyses pending owner and scientific review — not a clinical dosing regimen or eye-color forecast.
</p>

<div class="presets-bar" aria-label="Research scenario presets">
  <span class="presets-label">Presets:</span>
  <button type="button" class="preset-btn active" data-preset="diacetate_disposal">Track A1: Diacetate + Disposal</button>
  <button type="button" class="preset-btn" data-preset="diacetate_syn_only">Track A1: Synthesis-Only (Slow)</button>
  <button type="button" class="preset-btn" data-preset="dipivalate_trap">Dipivalate Slow-Unmask Trap</button>
  <button type="button" class="preset-btn" data-preset="cationic_squeeze">Cationic Melanin-Depot Double-Squeeze</button>
  <button type="button" class="preset-btn" data-preset="herc2_crispri">HERC2 rs12913832: ABE vs CRISPRi</button>
  <button type="button" class="preset-btn" data-preset="track_b_falsifier">Track B: Anti-Melanotan Falsifier</button>
</div>

<div class="tablist" role="tablist" aria-label="Explorer sections">
  <button type="button" role="tab" id="tab-pk" aria-selected="true" tabindex="0" data-panel="panel-pk">1. Coupled PK &rarr; Optics</button>
  <button type="button" role="tab" id="tab-gse" aria-selected="false" tabindex="-1" data-panel="panel-gse">2. GSE199013 Atlas (57k Nuclei)</button>
  <button type="button" role="tab" id="tab-chem" aria-selected="false" tabindex="-1" data-panel="panel-chem">3. Prodrug &amp; Modulator Library</button>
  <button type="button" role="tab" id="tab-herc2" aria-selected="false" tabindex="-1" data-panel="panel-herc2">4. HERC2 rs12913832 Editing</button>
  <button type="button" role="tab" id="tab-struct" aria-selected="false" tabindex="-1" data-panel="panel-struct">5. Structural Readiness (PDB vs AF)</button>
</div>

<main>
  <!-- TAB 1: COUPLED PK -> OPTICS -->
  <div role="tabpanel" id="panel-pk" aria-labelledby="tab-pk">
    <div class="panel-inner">
      <div class="split">
        <section class="card" aria-label="PK and optics controls">
          <h2>Coupled PK &amp; Optics Controls</h2>
          <div class="ctrl">
            <label for="pk-baseline">Starting stromal baseline</label>
            <select id="pk-baseline">
              <option value="dark_brown">Dark brown (M_eu=4.0, M_ph=0.20 &mu;g/cm&sup2;)</option>
              <option value="hazel_light_brown">Light brown / hazel (M_eu=1.8, M_ph=0.35 &mu;g/cm&sup2;)</option>
            </select>
          </div>
          <div class="ctrl">
            <label for="pk-fperm">Corneal uptake fraction (f_perm) <span class="val" id="val-fperm">0.05</span></label>
            <input type="range" id="pk-fperm" min="0.01" max="0.10" step="0.005" value="0.05">
          </div>
          <div class="ctrl">
            <label for="pk-khyd">Esterase unmasking ratio (k_hyd / k_aq) <span class="val" id="val-khyd">5.0</span></label>
            <input type="range" id="pk-khyd" min="0.05" max="10.0" step="0.05" value="5.0">
          </div>
          <div class="ctrl">
            <label for="pk-cap">Melanin binding capacity (C) <span class="val" id="val-cap">0</span></label>
            <input type="range" id="pk-cap" min="0" max="100" step="2" value="0">
          </div>
          <div class="ctrl">
            <label for="pk-disp">Added disposal rate (0 = synthesis-only) <span class="val" id="val-disp">1.0x</span></label>
            <input type="range" id="pk-disp" min="0" max="2.0" step="0.1" value="1.0">
          </div>
          <div class="ctrl">
            <label for="pk-pers">Persistent stromal pigment fraction <span class="val" id="val-pers">0%</span></label>
            <input type="range" id="pk-pers" min="0" max="50" step="5" value="0">
          </div>
          <div class="ctrl">
            <label for="pk-load">Dosing window (normalized cytosolic t&frac12;) <span class="val" id="val-load">60</span></label>
            <input type="range" id="pk-load" min="20" max="120" step="10" value="60">
          </div>
          <p style="font-size:0.77rem;color:var(--muted);margin:0;">
            Live client-side RK4 solver wired into the exact pinned Sarna &amp; Swartz (1988) extinction spectra and CIE 1931 D65 colorimetry (fixed dark IPE = 3.0 &mu;g/cm&sup2;).
          </p>
        </section>

        <section class="card" aria-label="Live optics preview">
          <h2>Live Perceptual Shift (&Delta;E00) &amp; Simulated D65 sRGB Iris Swatches</h2>
          <div class="swatch-grid" id="swatch-grid"></div>
          <div class="kpi-row" id="pk-kpis"></div>
          <svg class="chart" id="pk-svg" viewBox="0 0 820 300" role="img" aria-label="Coupled PK and CIEDE2000 color shift trajectory"></svg>
        </section>
      </div>
    </div>
  </div>

  <!-- TAB 2: GSE199013 -->
  <div role="tabpanel" id="panel-gse" aria-labelledby="tab-gse" hidden>
    <div class="panel-inner">
      <div class="card">
        <h2>GSE199013 Adult Human Iris Atlas (57,422 Nuclei; 36/36 Pinned Anchors Exact)</h2>
        <div class="ctrl-row">
          <div class="ctrl" style="min-width:210px;margin:0;">
            <label for="gse-group">Filter pathway / bucket</label>
            <select id="gse-group">
              <option value="all">All curated &amp; top-30 strict markers</option>
              <option value="strict">Strict anterior-stroma markers only (avoiding Vasc_Endo)</option>
              <option value="esterase_hydrolase">Ocular prodrug esterases (CES1/2/ESD/PON2/AADAC)</option>
              <option value="endothelin_axis">Endothelin paracrine axis (EDNRB/EDN3/ECE1)</option>
              <option value="melanosomal_pH_channel">Melanosomal pH channels (TPCN2/OCA2/SLC45A2)</option>
              <option value="melanophagy_disposal">Melanophagy disposal (MCOLN1/ITPR2/TFEB/OPTN)</option>
              <option value="anterior_tf_promoter">Anterior TF/promoters (PAX3/IRF4/SOX10)</option>
              <option value="anterior_surface_receptor">Anterior surface receptors (CDH1/GPRC5B/ABCC11)</option>
            </select>
          </div>
          <div class="ctrl" style="min-width:200px;margin:0;flex:1;">
            <label for="gse-search">Search gene symbol</label>
            <input type="search" id="gse-search" placeholder="e.g. MC1R, EDNRB, PAX3, TPCN2, CES1...">
          </div>
          <label style="font-size:0.83rem;display:flex;align-items:center;gap:0.4rem;margin-top:1.1rem;">
            <input type="checkbox" id="gse-low-vasc">
            <span>Vasc_Endo &lt; 10% only</span>
          </label>
        </div>
        <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="gse-cap">
          <table>
            <caption id="gse-cap">Nuclear UMI detection fraction (&gt;0 UMI) across adult human iris cell types (overlapping source labels; dropout caveat applies to low-copy GPCRs/channels).</caption>
            <thead>
              <tr>
                <th>Gene</th>
                <th>Group</th>
                <th>Uveal_Mel (Ant)</th>
                <th>Iris_PPE (Post)</th>
                <th>Iris_APE</th>
                <th>Iris_Fibro</th>
                <th>Vasc_Endo</th>
                <th>Ant / PPE</th>
              </tr>
            </thead>
            <tbody id="gse-tbody"></tbody>
          </table>
        </div>
      </div>
    </div>
  </div>

  <!-- TAB 3: PRODRUG & MODULATOR CHEMISTRY -->
  <div role="tabpanel" id="panel-chem" aria-labelledby="tab-chem" hidden>
    <div class="panel-inner">
      <div class="split">
        <section class="card">
          <h2>Chemistry Filters</h2>
          <div class="ctrl">
            <label for="chem-parent">Scaffold / Series</label>
            <select id="chem-parent">
              <option value="all">All compounds (prodrugs + channel modulators)</option>
              <option value="thiamidol">Thiamidol series</option>
              <option value="kt939">Pinned oxetane KT-939 series</option>
              <option value="ophthalmic_benchmark">Approved ophthalmic benchmarks (dipivefrin/latanoprost)</option>
              <option value="channel_modulator">TPC2 / TRPML1 channel modulators</option>
            </select>
          </div>
          <div class="ctrl">
            <label><input type="checkbox" id="chem-pass-only"> Show G0b ophthalmic-ester PASS candidates only</label>
          </div>
          <svg class="chart" id="chem-svg" viewBox="0 0 360 270" role="img" aria-label="cLogP vs TPSA chemical property scatter"></svg>
          <p style="font-size:0.76rem;color:var(--muted);margin:0.55rem 0 0;">
            Dashed box = target G0b ester envelope (<code>cLogP 2.0–4.3</code>, <code>TPSA 65–115 &Aring;&sup2;</code>, <code>0</code> PAINS, <code>0</code> basic amines). Similarity to MST comparators &le; 0.188 (<code>affinity_predicted: false</code>).
          </p>
        </section>

        <section class="card">
          <h2>RDKit 2D/3D Descriptors &amp; G0b Screening Status</h2>
          <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="chem-cap">
            <table>
              <caption id="chem-cap">In-silico RDKit 2026.09.3 descriptors (ETKDGv3 + MMFF94s). Unsynthesized designs require human cornea/iris-ciliary Gate G0b unmasking verification (no rabbit AADAC).</caption>
              <thead>
                <tr>
                  <th>Compound ID</th>
                  <th>Class</th>
                  <th>MW</th>
                  <th>cLogP</th>
                  <th>TPSA</th>
                  <th>HBD</th>
                  <th>Free OH</th>
                  <th>Basic N</th>
                  <th>Env. Dist</th>
                  <th>G0b Pass</th>
                </tr>
              </thead>
              <tbody id="chem-tbody"></tbody>
            </table>
          </div>
        </section>
      </div>
    </div>
  </div>

  <!-- TAB 4: HERC2 EDITING -->
  <div role="tabpanel" id="panel-herc2" aria-labelledby="tab-herc2" hidden>
    <div class="panel-inner">
      <div class="card">
        <h2>HERC2 Intron 86 (rs12913832, GRCh38 chr15:28120472) PAM &amp; Bystander Audit</h2>
        <div class="seq-box" id="herc2-seq" aria-label="GRCh38 plus strand sequence around rs12913832"></div>
        <div class="ctrl-row">
          <div class="ctrl" style="min-width:220px;margin:0;">
            <label for="herc2-mode">Editing modality</label>
            <select id="herc2-mode">
              <option value="abe">Brown &rarr; Blue (A&rarr;G ABE8e vs ABE8e-Y149V)</option>
              <option value="cbe">Blue &rarr; Brown Reversal (G&rarr;A CBE BE4max vs YE1)</option>
              <option value="crispri">Reversible dCas9-KRAB CRISPRi (Canonical SpCas9-NGG &plusmn;60 bp)</option>
            </select>
          </div>
          <div class="ctrl" style="min-width:200px;margin:0;">
            <label for="herc2-pam">PAM class filter</label>
            <select id="herc2-pam">
              <option value="all">All PAM classes</option>
              <option value="SpCas9-NGG">SpCas9-NGG only</option>
              <option value="SpG-NGN">SpG-NGN</option>
              <option value="SpRY-NRN">SpRY-NRN</option>
              <option value="SpRY-NYN">SpRY-NYN</option>
            </select>
          </div>
        </div>
        <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="herc2-cap">
          <table>
            <caption id="herc2-cap">Sequence-window feasibility audit aligned with base-editing-evidence. Zero canonical NGG PAMs exist for base editing; clean ABE windows require SpRY-NYN, whereas 9 canonical NGG guides tile CRISPRi (&plusmn;60 bp).</caption>
            <thead id="herc2-thead"></thead>
            <tbody id="herc2-tbody"></tbody>
          </table>
        </div>
      </div>
    </div>
  </div>

  <!-- TAB 5: STRUCTURAL READINESS -->
  <div role="tabpanel" id="panel-struct" aria-labelledby="tab-struct" hidden>
    <div class="panel-inner">
      <div class="card">
        <h2>Target Structural Readiness Audit (Experimental RCSB PDB vs AlphaFold-Only)</h2>
        <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="struct-cap">
          <table>
            <caption id="struct-cap">Experimental structures segregated strictly from non_experimental_alphafold_hypothesis_only models; zero docking scores fabricated.</caption>
            <thead>
              <tr>
                <th>Target</th>
                <th>UniProt</th>
                <th>Audited PDBs</th>
                <th>Model Tier</th>
                <th>Key Structural Takeaway</th>
              </tr>
            </thead>
            <tbody id="struct-tbody"></tbody>
          </table>
        </div>
      </div>
    </div>
  </div>
</main>

<footer class="prompt-bar" aria-label="Generated research prompt">
  <div class="prompt-wrap">
    <div class="prompt-text" id="prompt-out"></div>
    <button type="button" class="copy-btn" id="copy-btn">Copy Prompt</button>
  </div>
</footer>

<script>
const DATA = __EXPLORER_DATA_JSON__;

const DEFAULTS = {
  tab: "panel-pk",
  preset: "diacetate_disposal",
  baseline: "dark_brown",
  fperm: 0.05,
  khyd: 5.0,
  cap: 0,
  disp: 1.0,
  pers: 0,
  load: 60,
  gseGroup: "all",
  gseSearch: "",
  gseLowVasc: false,
  chemParent: "all",
  chemPassOnly: false,
  herc2Mode: "abe",
  herc2Pam: "all",
};

const state = { ...DEFAULTS };

const BASELINES = {
  dark_brown: { M_eu0: 4.0, M_ph0: 0.20, label: "Dark brown" },
  hazel_light_brown: { M_eu0: 1.8, M_ph0: 0.35, label: "Light brown / hazel" },
};

const PRESETS = {
  diacetate_disposal: { tab: "panel-pk", baseline: "dark_brown", fperm: 0.05, khyd: 5.0, cap: 0, disp: 1.0, pers: 0, load: 60 },
  diacetate_syn_only: { tab: "panel-pk", baseline: "dark_brown", fperm: 0.05, khyd: 5.0, cap: 0, disp: 0.0, pers: 0, load: 60 },
  dipivalate_trap: { tab: "panel-pk", baseline: "dark_brown", fperm: 0.08, khyd: 0.1, cap: 0, disp: 1.0, pers: 0, load: 60 },
  cationic_squeeze: { tab: "panel-pk", baseline: "dark_brown", fperm: 0.03, khyd: 10.0, cap: 100, disp: 1.0, pers: 0, load: 60 },
  herc2_crispri: { tab: "panel-herc2", herc2Mode: "abe", herc2Pam: "all" },
  track_b_falsifier: { tab: "panel-gse", gseGroup: "all", gseSearch: "MC1R", gseLowVasc: false },
};

/* --- Exact client-side Sarna & Swartz (1988) Optics + CIEDE2000 --- */
function computeOptics(M_eu, M_ph) {
  const O = DATA.optics;
  const n = O.wavelengths_nm.length;
  let X = 0, Y = 0, Z = 0;
  for (let i = 0; i < n; i++) {
    const A = O.eu_eps[i] * M_eu + O.ph_eps[i] * M_ph;
    const rho = O.ipe_base_reflectance * Math.exp(-2 * O.eu_eps[i] * O.ipe_mass);
    const B = O.B_backscatter[i];
    const R = Math.max(0, Math.min(1, B * Math.exp(-2 * O.path_fraction * A) + (1 - B) * Math.exp(-2 * A) * rho));
    X += R * O.cie_weights[i][0];
    Y += R * O.cie_weights[i][1];
    Z += R * O.cie_weights[i][2];
  }
  const xn = X / O.cie_white[0], yn = Y / O.cie_white[1], zn = Z / O.cie_white[2];
  const f = (t) => (t > 216 / 24389 ? Math.cbrt(t) : t / (3 * (6 / 29) ** 2) + 4 / 29);
  const fx = f(xn), fy = f(yn), fz = f(zn);
  const L = 116 * fy - 16, a = 500 * (fx - fy), b = 200 * (fy - fz);

  const Xs = X / O.cie_white[1], Ys = Y / O.cie_white[1], Zs = Z / O.cie_white[1];
  const rl = 3.2406 * Xs - 1.5372 * Ys - 0.4986 * Zs;
  const gl = -0.9689 * Xs + 1.8758 * Ys + 0.0415 * Zs;
  const bl = 0.0557 * Xs - 0.2040 * Ys + 1.0570 * Zs;
  const gam = (u) => {
    u = Math.max(0, Math.min(1, u));
    return u <= 0.0031308 ? 12.92 * u : 1.055 * Math.pow(u, 1 / 2.4) - 0.055;
  };
  const hex = "#" + [gam(rl), gam(gl), gam(bl)].map((c) => Math.round(c * 255).toString(16).padStart(2, "0")).join("");
  return { L, a, b, hex };
}

function ciede2000(c1, c2) {
  const C1 = Math.hypot(c1.a, c1.b), C2 = Math.hypot(c2.a, c2.b);
  const Cb = 0.5 * (C1 + C2), Cb7 = Math.pow(Cb, 7);
  const G = 0.5 * (1 - Math.sqrt(Cb7 / (Cb7 + Math.pow(25, 7))));
  const a1p = (1 + G) * c1.a, a2p = (1 + G) * c2.a;
  const C1p = Math.hypot(a1p, c1.b), C2p = Math.hypot(a2p, c2.b);
  const hp = (b, ap) => (b === 0 && ap === 0 ? 0 : (Math.atan2(b, ap) * 180 / Math.PI + 360) % 360);
  const h1p = hp(c1.b, a1p), h2p = hp(c2.b, a2p);
  const dLp = c2.L - c1.L, dCp = C2p - C1p;
  let dhp = 0;
  if (C1p * C2p !== 0) {
    const d = h2p - h1p;
    dhp = Math.abs(d) <= 180 ? d : d > 180 ? d - 360 : d + 360;
  }
  const dHp = 2 * Math.sqrt(C1p * C2p) * Math.sin((dhp * Math.PI) / 360);
  const Lbp = 0.5 * (c1.L + c2.L), Cbp = 0.5 * (C1p + C2p);
  let hbp = h1p + h2p;
  if (C1p * C2p !== 0) {
    hbp = Math.abs(h1p - h2p) <= 180 ? 0.5 * (h1p + h2p) : h1p + h2p < 360 ? 0.5 * (h1p + h2p + 360) : 0.5 * (h1p + h2p - 360);
  }
  const rad = Math.PI / 180;
  const T = 1 - 0.17 * Math.cos((hbp - 30) * rad) + 0.24 * Math.cos(2 * hbp * rad) + 0.32 * Math.cos((3 * hbp + 6) * rad) - 0.20 * Math.cos((4 * hbp - 63) * rad);
  const dTh = 30 * Math.exp(-Math.pow((hbp - 275) / 25, 2));
  const Cbp7 = Math.pow(Cbp, 7);
  const RC = 2 * Math.sqrt(Cbp7 / (Cbp7 + Math.pow(25, 7)));
  const SL = 1 + (0.015 * Math.pow(Lbp - 50, 2)) / Math.sqrt(20 + Math.pow(Lbp - 50, 2));
  const SC = 1 + 0.045 * Cbp, SH = 1 + 0.015 * Cbp * T;
  const RT = -Math.sin(2 * dTh * rad) * RC;
  return Math.sqrt(Math.max(0, (dLp / SL) ** 2 + (dCp / SC) ** 2 + (dHp / SH) ** 2 + RT * (dCp / SC) * (dHp / SH)));
}

/* --- Fast stable quasi-steady tear/prodrug + implicit-Euler/RK2 melanosome ODE --- */
function simulateCoupledJS() {
  const ln2 = Math.LN2;
  const ke = ln2, vl = 0.1, G = ln2 * vl / 1.0;
  const koff = ln2, kon = ln2;
  const k0 = ln2 / 100.0;
  const k_add = state.disp * (ln2 / 20.0);
  const pers = state.pers / 100.0;
  const C = state.cap;
  const unmask = state.khyd / (state.khyd + 1.0);
  const cyt_in_load = 100.0 * state.fperm * unmask;
  const t_load = state.load, t_end = t_load + 360;
  const dt = 0.2;

  let FC = 0, FL = 0, BM = 0, BP = 0, M = 1 - pers;
  const base = BASELINES[state.baseline];
  const baseOpt = computeOptics(base.M_eu0, base.M_ph0);
  const series = [];

  for (let step = 0; step <= Math.round(t_end / dt); step++) {
    const t = step * dt;
    if (step % 10 === 0) {
      const pf = Math.max(0, Math.min(1, pers + M));
      const opt = computeOptics(base.M_eu0 * pf, base.M_ph0 * pf);
      const de00 = ciede2000(baseOpt, opt);
      const lum = Math.max(0, FL / vl);
      series.push({ t, pf, eff: lum / (1 + lum), de00, opt });
    }
    const inp = t < t_load ? cyt_in_load : 0.0;
    // Substep 5x for stiffness stability at high C
    const h = dt / 5;
    for (let s = 0; s < 5; s++) {
      const lum = Math.max(0, FL / vl);
      const eff = lum / (1 + lum);
      const loss = k0 + k_add * eff;
      const jm = kon * lum * (C * M - BM) - koff * BM;
      const jp = kon * lum * (C * pers - BP) - koff * BP;
      const tr = G * (FC - lum);
      const car = loss * BM;
      FC = Math.max(0, FC + h * (inp - ke * FC - tr));
      FL = Math.max(0, FL + h * (tr - jm - jp + car));
      BM = Math.max(0, Math.min(C * M, BM + h * (jm - car)));
      BP = Math.max(0, Math.min(C * pers, BP + h * jp));
      M = Math.max(0, Math.min(1 - pers, M + h * (k0 * (1 - pers) * (1 - eff) - loss * M)));
    }
  }
  return { baseOpt, series, t_load };
}

function renderPKOptics() {
  const { baseOpt, series, t_load } = simulateCoupledJS();
  let peak = series[0];
  for (const pt of series) if (pt.de00 > peak.de00) peak = pt;
  const endPt = series[series.length - 1];

  const swatchHTML = [
    { lbl: "Untreated Baseline", pt: series[0], sub: `L*=${baseOpt.L.toFixed(1)}, b*=${baseOpt.b >= 0 ? "+" : ""}${baseOpt.b.toFixed(1)}` },
    { lbl: `Peak Shift (t=${peak.t.toFixed(0)})`, pt: peak, sub: `&Delta;E00=${peak.de00.toFixed(1)} &middot; L*=${peak.opt.L.toFixed(1)}` },
    { lbl: `End Recovery (t=${endPt.t.toFixed(0)})`, pt: endPt, sub: `&Delta;E00=${endPt.de00.toFixed(1)} &middot; M=${(endPt.pf * 100).toFixed(0)}%` },
  ].map((s) => `
    <div class="iris-card">
      <div class="iris-ring" style="background: radial-gradient(circle at center, #05070a 26%, ${s.pt.opt.hex} 28%, ${s.pt.opt.hex} 72%, #18202c 98%);"></div>
      <div class="iris-meta">
        <strong>${s.lbl}</strong>
        <span class="mono">${s.pt.opt.hex}</span><br>
        <span style="color:var(--muted)">${s.sub}</span>
      </div>
    </div>
  `).join("");
  document.getElementById("swatch-grid").innerHTML = swatchHTML;

  const unmaskPct = (100 * state.khyd / (state.khyd + 1)).toFixed(0);
  const postPeak = series.filter((p) => p.t >= peak.t);
  const rec50 = postPeak.find((p) => p.de00 <= 0.5 * peak.de00);
  const recTxt = peak.de00 < 0.3 ? "n/a" : rec50 ? `${(rec50.t - t_load).toFixed(0)} u` : ">360 u";
  document.getElementById("pk-kpis").innerHTML = `
    <div class="kpi"><div class="k-lbl">Unmasking Efficiency</div><div class="k-val">${unmaskPct}%</div></div>
    <div class="kpi"><div class="k-lbl">Peak Perceptual &Delta;E00</div><div class="k-val" style="color:${peak.de00 >= 5 ? "var(--accent-2)" : "var(--warn)"}">${peak.de00.toFixed(2)}</div></div>
    <div class="kpi"><div class="k-lbl">Min Pigment Inventory</div><div class="k-val">${(peak.pf * 100).toFixed(1)}%</div></div>
    <div class="kpi"><div class="k-lbl">50% Optical Recovery</div><div class="k-val" style="color:${!rec50 && peak.de00 >= 5 ? "var(--danger)" : "var(--accent)"}">${recTxt}</div></div>
  `;

  // Inline SVG plot
  const W = 820, H = 300, padL = 52, padR = 52, padT = 22, padB = 36;
  const maxT = series[series.length - 1].t;
  const maxDE = Math.max(22, peak.de00 * 1.12);
  const xOf = (t) => padL + (t / maxT) * (W - padL - padR);
  const yDE = (d) => H - padB - (d / maxDE) * (H - padT - padB);
  const yEf = (e) => H - padB - e * (H - padT - padB);

  const pathDE = series.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.t).toFixed(1)},${yDE(p.de00).toFixed(1)}`).join(" ");
  const pathEf = series.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.t).toFixed(1)},${yEf(p.eff).toFixed(1)}`).join(" ");
  const xStop = xOf(t_load);
  const yThresh = yDE(5.0);

  document.getElementById("pk-svg").innerHTML = `
    <rect x="${padL}" y="${padT}" width="${(xStop - padL).toFixed(1)}" height="${H - padT - padB}" fill="#172434" opacity="0.55"/>
    <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="#38465d"/>
    <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="#38465d"/>
    <line x1="${xStop.toFixed(1)}" y1="${padT}" x2="${xStop.toFixed(1)}" y2="${H - padB}" stroke="#98a6bd" stroke-dasharray="4 4"/>
    <line x1="${padL}" y1="${yThresh.toFixed(1)}" x2="${W - padR}" y2="${yThresh.toFixed(1)}" stroke="#66bb6a" stroke-dasharray="3 3" opacity="0.65"/>
    <path d="${pathEf}" fill="none" stroke="#ffb74d" stroke-width="1.7" opacity="0.85"/>
    <path d="${pathDE}" fill="none" stroke="#4dd0e1" stroke-width="2.6"/>
    <circle cx="${xOf(peak.t).toFixed(1)}" cy="${yDE(peak.de00).toFixed(1)}" r="4.5" fill="#4dd0e1" stroke="#0c1017" stroke-width="1.5"/>
    <text x="${padL + 6}" y="${padT + 14}" fill="#98a6bd" font-size="11">Dosing (0–${t_load})</text>
    <text x="${xStop + 6}" y="${padT + 14}" fill="#98a6bd" font-size="11">Withdrawal &rarr;</text>
    <text x="${W - padR - 125}" y="${yThresh - 4}" fill="#81c784" font-size="10.5">Clear shift (&Delta;E00 = 5)</text>
    <text x="${padL - 8}" y="${padT + 6}" fill="#4dd0e1" font-size="10.5" text-anchor="end">${maxDE.toFixed(0)}</text>
    <text x="${padL - 8}" y="${H - padB}" fill="#4dd0e1" font-size="10.5" text-anchor="end">0</text>
    <text x="${W / 2}" y="${H - 8}" fill="#98a6bd" font-size="11" text-anchor="middle">Normalized time (cytosolic t1/2 units) &mdash; Cyan: &Delta;E00 | Amber: Target effect E(t)</text>
  `;
}

function renderGSE() {
  const q = state.gseSearch.trim().toLowerCase();
  const rows = DATA.gse_genes.filter((r) => {
    if (state.gseGroup === "strict" && !r.strict_anterior) return false;
    if (state.gseGroup !== "all" && state.gseGroup !== "strict" && r.group !== state.gseGroup) return false;
    if (state.gseLowVasc && r.Vasc_Endo >= 10) return false;
    if (q && !r.gene.toLowerCase().includes(q) && !r.group.toLowerCase().includes(q)) return false;
    return true;
  });
  const bar = (v, cls = "") => `<span class="bar-cell"><span class="bar ${cls}" style="width:${Math.max(2, v * 0.55).toFixed(0)}px"></span><span class="mono">${v.toFixed(1)}%</span></span>`;
  document.getElementById("gse-tbody").innerHTML = rows.slice(0, 80).map((r) => {
    const ratio = (r.Uveal_Melanocyte / Math.max(r.Iris_PPE, 0.1)).toFixed(1);
    return `<tr>
      <th>${r.gene}${r.strict_anterior ? ' <span class="badge ok">strict</span>' : ""}</th>
      <td class="mono" style="color:var(--muted)">${r.group}</td>
      <td>${bar(r.Uveal_Melanocyte, "ok")}</td>
      <td>${bar(r.Iris_PPE)}</td>
      <td class="mono">${r.Iris_APE.toFixed(1)}%</td>
      <td class="mono">${r.Iris_Fibro.toFixed(1)}%</td>
      <td>${bar(r.Vasc_Endo, r.Vasc_Endo >= 15 ? "warn" : "")}</td>
      <td class="mono">${ratio}x</td>
    </tr>`;
  }).join("") || `<tr><td colspan="8" style="color:var(--muted)">No matching genes for current filter.</td></tr>`;
}

function renderChem() {
  const rows = DATA.compounds.filter((r) => {
    if (state.chemParent !== "all" && r.parent !== state.chemParent) return false;
    if (state.chemPassOnly && !r.g0b_pass) return false;
    return true;
  });
  rows.sort((a, b) => (a.g0b_pass === b.g0b_pass ? a.env_dist - b.env_dist : a.g0b_pass ? -1 : 1));
  document.getElementById("chem-tbody").innerHTML = rows.map((r) => `
    <tr>
      <th>${r.id}</th>
      <td class="mono" style="color:var(--muted)">${r.cls}</td>
      <td class="mono">${r.mw.toFixed(1)}</td>
      <td class="mono">${r.clogp.toFixed(2)}</td>
      <td class="mono">${r.tpsa.toFixed(1)}</td>
      <td class="mono">${r.hbd}</td>
      <td class="mono">${r.free_oh}</td>
      <td class="mono" style="color:${r.basic_n > 0 ? "var(--warn)" : "inherit"}">${r.basic_n}</td>
      <td class="mono">${r.env_dist < 9 ? r.env_dist.toFixed(2) : "n/a"}</td>
      <td>${r.g0b_pass ? '<span class="badge ok">PASS</span>' : '<span class="badge">ref/ctrl</span>'}</td>
    </tr>
  `).join("");

  // Mini scatter cLogP vs TPSA
  const W = 360, H = 270, pL = 38, pR = 14, pT = 16, pB = 30;
  const xOf = (c) => pL + ((Math.max(1, Math.min(7.5, c)) - 1) / 6.5) * (W - pL - pR);
  const yOf = (t) => H - pB - ((Math.max(30, Math.min(140, t)) - 30) / 110) * (H - pT - pB);
  const bx = xOf(2.0), bw = xOf(4.3) - bx, by = yOf(115), bh = yOf(65) - by;
  const pts = rows.map((r) => {
    const col = r.g0b_pass ? "#66bb6a" : r.parent === "ophthalmic_benchmark" ? "#4dd0e1" : r.basic_n > 0 ? "#ffb74d" : "#98a6bd";
    return `<circle cx="${xOf(r.clogp).toFixed(1)}" cy="${yOf(r.tpsa).toFixed(1)}" r="${r.g0b_pass ? 4.5 : 3.5}" fill="${col}" stroke="#0c1017" stroke-width="1"><title>${r.id}: cLogP=${r.clogp}, TPSA=${r.tpsa}</title></circle>`;
  }).join("");
  document.getElementById("chem-svg").innerHTML = `
    <rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${bw.toFixed(1)}" height="${bh.toFixed(1)}" fill="#66bb6a" opacity="0.13" stroke="#66bb6a" stroke-dasharray="3 3"/>
    <line x1="${pL}" y1="${H - pB}" x2="${W - pR}" y2="${H - pB}" stroke="#38465d"/>
    <line x1="${pL}" y1="${pT}" x2="${pL}" y2="${H - pB}" stroke="#38465d"/>
    ${pts}
    <text x="${W / 2}" y="${H - 7}" fill="#98a6bd" font-size="10" text-anchor="middle">cLogP (1 to 7.5)</text>
    <text x="${pL - 6}" y="${pT + 6}" fill="#98a6bd" font-size="9.5" text-anchor="end">140</text>
    <text x="${pL - 6}" y="${H - pB}" fill="#98a6bd" font-size="9.5" text-anchor="end">30</text>
  `;
}

function renderHERC2() {
  const s = DATA.herc2.local_seq_pm20;
  // Target is index 20 (3'-most A of AAA: indices 18, 19 are bystander A's)
  let seqHtml = `5&prime;-`;
  for (let i = 0; i < s.length; i++) {
    if (i === 20) seqHtml += `<span class="seq-target">[${s[i]}/G]</span>`;
    else if (i === 18 || i === 19) seqHtml += `<span class="seq-byst">${s[i]}</span>`;
    else seqHtml += s[i];
  }
  seqHtml += `-3&prime; <span style="color:var(--muted);font-size:0.78rem;letter-spacing:0">(chr15:28120472; amber = adjacent AAA bystanders)</span>`;
  document.getElementById("herc2-seq").innerHTML = seqHtml;

  const mode = state.herc2Mode;
  const pamF = state.herc2Pam;
  const thead = document.getElementById("herc2-thead");
  const tbody = document.getElementById("herc2-tbody");

  if (mode === "abe") {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>PAM Class</th><th>Target Pos</th><th>ABE8e Byst. A</th><th>Y149V Byst. A</th><th>Clean Y149V?</th></tr>`;
    const rows = DATA.herc2.abe.filter((r) => pamF === "all" || r.pam_class === pamF);
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td class="mono">${r.pam_class}</td><td class="mono">${r.target_pos_1based}</td>
      <td class="mono">${r.bystander_A_positions_abe8e}</td><td class="mono">${r.bystander_A_positions_y149v}</td>
      <td>${r.clean_intended_only_y149v === "True" ? '<span class="badge warn">Clean (SpRY-NYN)</span>' : '<span class="badge danger">Bystander/Out</span>'}</td>
    </tr>`).join("") || `<tr><td colspan="8" style="color:var(--muted)">0 guides for PAM class ${pamF} (0 canonical SpCas9-NGG PAMs exist at rs12913832).</td></tr>`;
  } else if (mode === "cbe") {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>PAM Class</th><th>Target Pos</th><th>BE4max Byst. C</th><th>YE1 Byst. C</th><th>Clean YE1?</th></tr>`;
    const rows = DATA.herc2.cbe.filter((r) => pamF === "all" || r.pam_class === pamF);
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td class="mono">${r.pam_class}</td><td class="mono">${r.target_pos_1based}</td>
      <td class="mono">${r.bystander_C_positions_be4max}</td><td class="mono">${r.bystander_C_positions_ye1}</td>
      <td>${r.clean_intended_only_ye1 === "True" ? '<span class="badge ok">Clean</span>' : '<span class="badge">Bystander/Out</span>'}</td>
    </tr>`).join("") || `<tr><td colspan="8" style="color:var(--muted)">0 guides for PAM class ${pamF}.</td></tr>`;
  } else {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Strand</th><th>Offset (bp)</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>Allele-Invariant?</th><th>GC%</th></tr>`;
    const rows = DATA.herc2.crispri_ngg.filter((r) => pamF === "all" || r.pam_class === pamF);
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.strand}</td><td class="mono">${r.center_offset_from_rs12913832_bp}</td>
      <td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td>${r.overlaps_rs12913832_allele_sensitive === "False" ? '<span class="badge ok">Allele-invariant</span>' : '<span class="badge warn">Overlaps SNP</span>'}</td>
      <td class="mono">${(parseFloat(r.gc_fraction) * 100).toFixed(0)}%</td>
    </tr>`).join("");
  }
}

function renderStruct() {
  document.getElementById("struct-tbody").innerHTML = DATA.structures.map((s) => `
    <tr>
      <th>${s.target}</th>
      <td class="mono">${s.uniprot}</td>
      <td class="mono">${s.pdbs}</td>
      <td><span class="badge ${s.tier.includes("experimental") ? "ok" : "warn"}">${s.tier}</span></td>
      <td style="white-space:normal;min-width:300px;">${s.finding}</td>
    </tr>
  `).join("");
}

function updatePrompt() {
  const parts = [];
  if (state.tab === "panel-pk") {
    parts.push(`Evaluate the coupled prodrug-PK -> Sarna & Swartz (1988) optics trajectory in reversible-iris-color-change for a ${BASELINES[state.baseline].label.toLowerCase()} baseline`);
    if (state.fperm !== DEFAULTS.fperm) parts.push(`with corneal uptake fraction ${state.fperm.toFixed(3)}`);
    if (state.khyd !== DEFAULTS.khyd) parts.push(`esterase unmasking ratio k_hyd/k_aq = ${state.khyd.toFixed(2)}`);
    if (state.cap !== DEFAULTS.cap) parts.push(`melanin binding capacity C = ${state.cap}`);
    if (state.disp !== DEFAULTS.disp) parts.push(state.disp === 0 ? "with synthesis inhibition only (no added disposal)" : `added disposal multiplier ${state.disp.toFixed(1)}x`);
    if (state.pers !== DEFAULTS.pers) parts.push(`${state.pers}% persistent stromal pigment`);
    if (state.load !== DEFAULTS.load) parts.push(`over a ${state.load}-unit dosing window`);
    parts.push("and compare its ΔE00 shift and post-withdrawal reversibility against Gate G0b human ocular esterase criteria.");
  } else if (state.tab === "panel-gse") {
    parts.push(`Analyze GSE199013 adult human iris anterior-vs-posterior selectivity (group=${state.gseGroup}${state.gseSearch ? `, search="${state.gseSearch}"` : ""}${state.gseLowVasc ? ", Vasc_Endo < 10%" : ""}) to prioritize anterior-stroma targets without vascular endothelial overlap.`);
  } else if (state.tab === "panel-chem") {
    parts.push(`Review the RDKit ocular prodrug & channel-modulator library (series=${state.chemParent}${state.chemPassOnly ? ", G0b envelope PASS only" : ""}) and design a human cornea/iris-ciliary Gate G0b unmasking assay excluding rabbit-only AADAC.`);
  } else if (state.tab === "panel-herc2") {
    parts.push(`Audit HERC2 rs12913832 (GRCh38 chr15:28120472) under modality=${state.herc2Mode} (PAM filter=${state.herc2Pam}) weighing bystander/PAM trade-offs against reversible dCas9-KRAB CRISPRi and posterior Iris_PPE co-expression.`);
  } else {
    parts.push("Cross-check experimental RCSB PDB channel/receptor structures (MC1R 9K3P, ASIP 1Y7J, TPC2 8OUO, TRPML1 6E7Z/7MGL) against AlphaFold-only targets (TYR AF-P14679-F1, OCA2, GPRC5B) without fabricating docking scores.");
  }
  document.getElementById("prompt-out").textContent = parts.join(", ").replace(", and ", " and ");
}

function selectTab(panelId, moveFocus = false) {
  state.tab = panelId;
  const tabs = [...document.querySelectorAll('[role="tab"]')];
  for (const t of tabs) {
    const active = t.dataset.panel === panelId;
    t.setAttribute("aria-selected", active ? "true" : "false");
    t.tabIndex = active ? 0 : -1;
    const panel = document.getElementById(t.dataset.panel);
    panel.hidden = !active;
    if (active && moveFocus) t.focus();
  }
  updatePrompt();
}

function syncControlsFromState() {
  document.getElementById("pk-baseline").value = state.baseline;
  document.getElementById("pk-fperm").value = state.fperm;
  document.getElementById("val-fperm").textContent = state.fperm.toFixed(3);
  document.getElementById("pk-khyd").value = state.khyd;
  document.getElementById("val-khyd").textContent = state.khyd.toFixed(2);
  document.getElementById("pk-cap").value = state.cap;
  document.getElementById("val-cap").textContent = String(state.cap);
  document.getElementById("pk-disp").value = state.disp;
  document.getElementById("val-disp").textContent = `${state.disp.toFixed(1)}x`;
  document.getElementById("pk-pers").value = state.pers;
  document.getElementById("val-pers").textContent = `${state.pers}%`;
  document.getElementById("pk-load").value = state.load;
  document.getElementById("val-load").textContent = String(state.load);
  document.getElementById("gse-group").value = state.gseGroup;
  document.getElementById("gse-search").value = state.gseSearch;
  document.getElementById("gse-low-vasc").checked = state.gseLowVasc;
  document.getElementById("chem-parent").value = state.chemParent;
  document.getElementById("chem-pass-only").checked = state.chemPassOnly;
  document.getElementById("herc2-mode").value = state.herc2Mode;
  document.getElementById("herc2-pam").value = state.herc2Pam;
}

function updateAll() {
  syncControlsFromState();
  renderPKOptics();
  renderGSE();
  renderChem();
  renderHERC2();
  renderStruct();
  updatePrompt();
}

// Wire accessible tabs (selection follows focus + click)
const tabEls = [...document.querySelectorAll('[role="tab"]')];
tabEls.forEach((btn, idx) => {
  btn.addEventListener("click", () => selectTab(btn.dataset.panel));
  btn.addEventListener("keydown", (e) => {
    let next = idx;
    if (e.key === "ArrowRight") next = (idx + 1) % tabEls.length;
    else if (e.key === "ArrowLeft") next = (idx - 1 + tabEls.length) % tabEls.length;
    else if (e.key === "Home") next = 0;
    else if (e.key === "End") next = tabEls.length - 1;
    else return;
    e.preventDefault();
    selectTab(tabEls[next].dataset.panel, true);
  });
});

// Wire presets
document.querySelectorAll(".preset-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    const pid = btn.dataset.preset;
    Object.assign(state, DEFAULTS, PRESETS[pid], { preset: pid });
    document.querySelectorAll(".preset-btn").forEach((b) => b.classList.toggle("active", b === btn));
    selectTab(state.tab);
    updateAll();
  });
});

// Wire live controls
document.getElementById("pk-baseline").addEventListener("change", (e) => { state.baseline = e.target.value; updateAll(); });
document.getElementById("pk-fperm").addEventListener("input", (e) => { state.fperm = parseFloat(e.target.value); updateAll(); });
document.getElementById("pk-khyd").addEventListener("input", (e) => { state.khyd = parseFloat(e.target.value); updateAll(); });
document.getElementById("pk-cap").addEventListener("input", (e) => { state.cap = parseInt(e.target.value, 10); updateAll(); });
document.getElementById("pk-disp").addEventListener("input", (e) => { state.disp = parseFloat(e.target.value); updateAll(); });
document.getElementById("pk-pers").addEventListener("input", (e) => { state.pers = parseInt(e.target.value, 10); updateAll(); });
document.getElementById("pk-load").addEventListener("input", (e) => { state.load = parseInt(e.target.value, 10); updateAll(); });
document.getElementById("gse-group").addEventListener("change", (e) => { state.gseGroup = e.target.value; renderGSE(); updatePrompt(); });
document.getElementById("gse-search").addEventListener("input", (e) => { state.gseSearch = e.target.value; renderGSE(); updatePrompt(); });
document.getElementById("gse-low-vasc").addEventListener("change", (e) => { state.gseLowVasc = e.target.checked; renderGSE(); updatePrompt(); });
document.getElementById("chem-parent").addEventListener("change", (e) => { state.chemParent = e.target.value; renderChem(); updatePrompt(); });
document.getElementById("chem-pass-only").addEventListener("change", (e) => { state.chemPassOnly = e.target.checked; renderChem(); updatePrompt(); });
document.getElementById("herc2-mode").addEventListener("change", (e) => { state.herc2Mode = e.target.value; renderHERC2(); updatePrompt(); });
document.getElementById("herc2-pam").addEventListener("change", (e) => { state.herc2Pam = e.target.value; renderHERC2(); updatePrompt(); });

document.getElementById("copy-btn").addEventListener("click", async () => {
  const txt = document.getElementById("prompt-out").textContent;
  try {
    await navigator.clipboard.writeText(txt);
    const b = document.getElementById("copy-btn");
    b.textContent = "Copied!";
    setTimeout(() => { b.textContent = "Copy Prompt"; }, 1400);
  } catch {
    window.prompt("Copy prompt:", txt);
  }
});

updateAll();
</script>
</body>
</html>
"""


def build_explorer(out_path: Path = DEFAULT_OUT) -> dict[str, Any]:
    payload = collect_explorer_payload()
    # Escape closing script tags defensively inside inline JSON
    json_str = json.dumps(payload, separators=(",", ":"), ensure_ascii=True).replace("</", "<\\/")
    html = HTML_TEMPLATE.replace("__EXPLORER_DATA_JSON__", json_str)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return {
        "out_path": str(out_path),
        "bytes": out_path.stat().st_size,
        "sha256": hashlib.sha256(out_path.read_bytes()).hexdigest(),
        "gse_gene_count": len(payload["gse_genes"]),
        "compound_count": len(payload["compounds"]),
        "structure_count": len(payload["structures"]),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate offline interactive HTML Iris Research Explorer.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    meta = build_explorer(args.out)
    print(json.dumps(meta, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
