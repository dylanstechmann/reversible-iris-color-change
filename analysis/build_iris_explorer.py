"""Build self-contained offline HTML Iris Research Explorer from receipted Wave 1-8 data.

Reads pinned Sarna & Swartz (1988) measured melanin spectra, CIE 1931 2-deg / D65
tables, and all receipted Wave 1-8 JSON/CSV outputs (including Wave 5 LHS/PRCC
parameter uncertainty and Wave 6 pulsed-dosing, carried-drug recycling q, and
decoupled optical-pathway stress tests) to emit a single zero-dependency interactive
HTML explorer at `docs/iris-research-explorer.html`.

Follows the playground data-explorer pattern and Modern Web Guidance standards
(inline SVG data-URI favicon with zero external network requests, dark/light
color-scheme support with user toggle, accessible role=tablist/tabpanel
roving-tabindex keyboard navigation, aria-live status announcements, non-color-only
aria-selected indicators, responsive container-query sticky tables, native
accent-color form controls with fallbacks, URL-hash state sharing, zero-backend
CSV/JSON export, archetype overlay comparison, and live natural-language prompt output).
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
    """Assemble compact, verified Wave 1-5 datasets + pinned optics tables for offline JS."""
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

    # 2. Coupled PK-optics reference summary + compact receipted SciPy trajectories for overlay
    coupled = _read_json(ANALYSIS_DIR / "coupled-pk-optics-run-2026-12-06" / "summary.json")["scenarios"]
    traj_by_key: dict[str, list[list[float]]] = {}
    traj_csv = ANALYSIS_DIR / "coupled-pk-optics-run-2026-12-06" / "optical_trajectories.csv"
    if traj_csv.is_file():
        grouped: dict[str, list[dict[str, str]]] = {}
        for row in _read_csv(traj_csv):
            key = f"{row['baseline_id']}:{row['scenario_id']}"
            grouped.setdefault(key, []).append(row)
        for key, rows in sorted(grouped.items()):
            peak_idx = max(range(len(rows)), key=lambda i: float(rows[i]["delta_E00"]))
            keep = set(range(0, len(rows), 2)) | {0, len(rows) - 1, peak_idx}
            traj_by_key[key] = [
                [
                    round(float(rows[i]["time"]), 2),
                    round(float(rows[i]["delta_E00"]), 3),
                    round(float(rows[i]["pigment_fraction"]), 4),
                ]
                for i in sorted(keep)
            ]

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

    # 7. Wave 5 LHS parameter uncertainty & PRCC sensitivity
    unc_dir = ANALYSIS_DIR / "pk-optics-uncertainty-run-2026-12-06"
    unc_summary = _read_json(unc_dir / "summary.json")
    unc_quantiles_csv = _read_csv(unc_dir / "regime_quantiles.csv")
    unc_prcc_csv = _read_csv(unc_dir / "sensitivity_prcc.csv")

    def _opt_float(raw: str | None) -> float | None:
        if raw is None or raw == "":
            return None
        return float(raw)

    regime_labels = {
        (q["baseline_id"], q["regimen_id"]): q["regimen_label"]
        for q in unc_summary["regime_quantiles"]
    }
    uncertainty_quantiles = []
    for row in unc_quantiles_csv:
        bid = row["baseline_id"]
        rid = row["regimen_id"]
        uncertainty_quantiles.append(
            {
                "baseline_id": bid,
                "regimen_id": rid,
                "regimen_label": regime_labels.get((bid, rid), rid),
                "sample_count": int(row["sample_count"]),
                "interpretation_scope": row["interpretation_scope"],
                "metrics": {
                    m: {
                        q_key: _opt_float(row[f"{m}_{q_key}"])
                        for q_key in ("p5", "p25", "p50", "p75", "p95")
                    }
                    for m in ("peak_delta_E00", "end_delta_E00", "time_of_peak_delta_E00", "recovery_50pct_time")
                },
                "recovery_50pct_evaluable_count": int(row["recovery_50pct_evaluable_count"]),
                "recovery_50pct_censored_count": int(row["recovery_50pct_censored_count"]),
                "recovery_50pct_censored_fraction": float(row["recovery_50pct_censored_fraction"]),
                "fraction_reaching_clear_shift": float(row["fraction_reaching_clear_shift"]),
            }
        )

    uncertainty_prcc = [
        {
            "baseline_id": row["baseline_id"],
            "regimen_id": row["regimen_id"],
            "output_metric": row["output_metric"],
            "parameter": row["parameter"],
            "spearman_rho": _opt_float(row["spearman_rho"]),
            "prcc": _opt_float(row["prcc"]),
            "abs_prcc": _opt_float(row["abs_prcc"]),
            "status": row["status"],
            "note": row.get("note", ""),
        }
        for row in unc_prcc_csv
    ]

    uncertainty_bundle = {
        "schema": unc_summary["schema"],
        "generated_date": unc_summary["generated_date"],
        "status": unc_summary["status"],
        "caveat": unc_summary["caveat"],
        "seed": int(unc_summary["seed"]),
        "sample_count_per_regimen": int(unc_summary["sample_count_per_regimen"]),
        "ode_integration_count": int(unc_summary["ode_integration_count"]),
        "evaluation_row_count": int(unc_summary["evaluation_row_count"]),
        "max_relative_mass_residual": float(unc_summary["max_relative_mass_residual"]),
        "parameter_order": unc_summary["parameter_order"],
        "regime_quantiles": uncertainty_quantiles,
        "sensitivity_prcc": uncertainty_prcc,
    }

    # 8. Wave 6 structural-assumption & regimen stress tests (pulsed dosing, q-recycling, optical pathways)
    stress_dir = ANALYSIS_DIR / "structural-regimen-stress-run-2026-12-07"
    stress_summary = _read_json(stress_dir / "summary.json")
    structural_stress_bundle = {
        "schema": stress_summary["schema"],
        "generated_date": stress_summary["generated_date"],
        "status": stress_summary["status"],
        "caveat": stress_summary["caveat"],
        "ode_solve_count": int(stress_summary["ode_solve_count"]),
        "pulsed_dosing_row_count": int(stress_summary["pulsed_dosing_row_count"]),
        "recycling_q_row_count": int(stress_summary["recycling_q_row_count"]),
        "optical_pathway_row_count": int(stress_summary["optical_pathway_row_count"]),
        "max_relative_mass_residual": float(stress_summary["max_relative_mass_residual"]),
        "max_c0_q_invariance_drift": float(stress_summary["max_c0_q_invariance_drift"]),
        "pulsed_dosing_sweep": stress_summary["pulsed_dosing_sweep"],
        "recycling_q_sweep": stress_summary["recycling_q_sweep"],
        "optical_pathway_stress": stress_summary["optical_pathway_stress"],
    }

    # 9. Wave 7 corrected-comparator reconciliation (audit medium bugs)
    reconcile_dir = ANALYSIS_DIR / "chemistry-comparator-reconciliation-run-2026-12-08"
    reconcile_summary = _read_json(reconcile_dir / "summary.json")
    reconcile_changed = [
        r for r in _read_csv(reconcile_dir / "comparison_deltas.csv") if r["changed"] == "True"
    ]
    chemistry_reconciliation = {
        "status": reconcile_summary["status"],
        "reference_count": int(reconcile_summary["reference_count"]),
        "library_structure_count": int(reconcile_summary["library_structure_count"]),
        "followup_structure_count": int(reconcile_summary["followup_structure_count"]),
        "changed_metric_count": int(reconcile_summary["changed_metric_count"]),
        "caveat": reconcile_summary["caveat"],
        "changed": [
            {k: r[k] for k in ("panel", "id", "metric", "archived_value", "recomputed_value", "delta")}
            for r in reconcile_changed
        ],
    }

    return {
        "generated_date": "2026-12-08",
        "optics": optics_bundle,
        "coupled_summary": coupled,
        "coupled_trajectories": traj_by_key,
        "uncertainty": uncertainty_bundle,
        "structural_stress": structural_stress_bundle,
        "gse_genes": gse_genes,
        "compounds": prodrugs + modulators,
        "chemistry_reconciliation": chemistry_reconciliation,
        "herc2": herc2_bundle,
        "structures": structures,
    }


HTML_TEMPLATE = """<!doctype html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<meta name="color-scheme" content="dark light">
<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 64'%3E%3Ccircle cx='32' cy='32' r='30' fill='%230c1017' stroke='%234dd0e1' stroke-width='4'/%3E%3Ccircle cx='32' cy='32' r='20' fill='%232e5968' stroke='%23ffb74d' stroke-width='2.5'/%3E%3Ccircle cx='32' cy='32' r='9' fill='%2305070a'/%3E%3Ccircle cx='27' cy='27' r='2.5' fill='%23ffffff' opacity='0.85'/%3E%3C/svg%3E">
<title>Reversible Iris Color Change — Interactive Research Explorer (Waves 1–6)</title>
<style>
  :root {
    color-scheme: dark;
    --bg: #0c1017;
    --surface: #141a24;
    --surface-2: #1b2331;
    --border: #2a3548;
    --row-border: #1e2736;
    --row-hover: #1a2434;
    --text: #e7edf7;
    --muted: #98a6bd;
    --accent: #4dd0e1;
    --accent-contrast: #061217;
    --accent-2: #66bb6a;
    --warn: #ffb74d;
    --danger: #ef5350;
    --compare: #e066ff;
    --chart-bg: #0f141d;
    --chart-dose: #172434;
    --chart-axis: #38465d;
    --preset-active-bg: #162936;
    --disclaimer-bg: #131922;
    --prompt-fg: #c7d6ec;
    --badge-ok-border: #2e7d32;
    --badge-ok-fg: #81c784;
    --badge-warn-border: #9c6514;
    --badge-danger-border: #9e2a2b;
    --badge-danger-fg: #ff8a80;
    --radius: 10px;
    --mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    --sans: system-ui, -apple-system, Segoe UI, Roboto, sans-serif;
    accent-color: var(--accent);
    scrollbar-color: #3a4a63 var(--bg);
  }
  :root[data-theme="light"] {
    color-scheme: light;
    --bg: #f4f7fb;
    --surface: #ffffff;
    --surface-2: #edf2f8;
    --border: #cbd5e1;
    --row-border: #e2e8f0;
    --row-hover: #e6eef7;
    --text: #0f172a;
    --muted: #475569;
    --accent: #00738c;
    --accent-contrast: #ffffff;
    --accent-2: #1b7a3d;
    --warn: #b45309;
    --danger: #b91c1c;
    --compare: #9c17b8;
    --chart-bg: #f8fafc;
    --chart-dose: #dbeafe;
    --chart-axis: #94a3b8;
    --preset-active-bg: #e0f2fe;
    --disclaimer-bg: #f1f5f9;
    --prompt-fg: #1e293b;
    --badge-ok-border: #1b7a3d;
    --badge-ok-fg: #166534;
    --badge-warn-border: #b45309;
    --badge-danger-border: #b91c1c;
    --badge-danger-fg: #991b1b;
    scrollbar-color: #94a3b8 var(--bg);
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
    padding: 0.9rem 1.4rem 0.7rem; border-bottom: 1px solid var(--border); background: var(--surface);
    display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 0.6rem;
  }
  header h1 { margin: 0; font-size: 1.15rem; letter-spacing: -0.01em; }
  .header-right { display: flex; flex-wrap: wrap; align-items: center; gap: 0.45rem; }
  .badge { font-family: var(--mono); font-size: 0.73rem; padding: 0.18rem 0.5rem; border-radius: 999px; border: 1px solid var(--border); color: var(--muted); }
  .badge.ok { border-color: var(--badge-ok-border); color: var(--badge-ok-fg); }
  .badge.warn { border-color: var(--badge-warn-border); color: var(--warn); }
  .badge.danger { border-color: var(--badge-danger-border); color: var(--badge-danger-fg); }
  .disclaimer {
    margin: 0; padding: 0.5rem 1.4rem; background: var(--disclaimer-bg); border-bottom: 1px solid var(--border);
    font-size: 0.8rem; color: var(--muted);
  }
  .presets-bar {
    display: flex; flex-wrap: wrap; gap: 0.45rem; padding: 0.65rem 1.4rem;
    background: var(--bg); border-bottom: 1px solid var(--border); align-items: center;
  }
  .presets-label { font-size: 0.76rem; color: var(--muted); margin-right: 0.25rem; font-weight: 600; text-transform: uppercase; letter-spacing: 0.04em; }
  .preset-btn, .action-btn {
    background: var(--surface); color: var(--text); border: 1px solid var(--border);
    padding: 0.35rem 0.65rem; border-radius: 6px; font-size: 0.8rem; cursor: pointer;
  }
  .preset-btn:hover, .preset-btn:focus-visible, .action-btn:hover, .action-btn:focus-visible { border-color: var(--accent); outline: 2px solid transparent; }
  .preset-btn:focus-visible, .action-btn:focus-visible { outline: 2px solid var(--accent); outline-offset: 1px; }
  .preset-btn.active { border-color: var(--accent); background: var(--preset-active-bg); color: var(--accent); font-weight: 600; }
  .presets-actions { margin-left: auto; display: flex; gap: 0.4rem; flex-wrap: wrap; }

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
  .tablist [role="tab"][aria-selected="true"] { color: var(--accent); font-weight: 600; }
  /* Non-color-only shape indicator via pseudo-element border (safe in forced-colors mode) */
  .tablist [role="tab"][aria-selected="true"]::after {
    content: ""; position: absolute; inset: auto 0 0; border-block-end: 3px solid var(--accent);
  }

  main { flex: 1; }
  /* Styling goes on inner wrapper, never directly on [role=tabpanel] */
  .panel-inner { padding: 1.15rem 1.4rem 1.4rem; max-width: 1460px; margin: 0 auto; }

  .split { display: grid; grid-template-columns: minmax(270px, 350px) minmax(0, 1fr); gap: 1.15rem; align-items: start; }
  @media (max-width: 900px) { .split { grid-template-columns: 1fr; } .presets-actions { margin-left: 0; } }

  .card { background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius); padding: 1rem; min-width: 0; }
  .card-head { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 0.5rem; margin-bottom: 0.75rem; }
  .card h2 { margin: 0; font-size: 0.98rem; color: var(--text); }
  .card h3 { margin: 0.8rem 0 0.45rem; font-size: 0.86rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }

  .ctrl { margin-bottom: 0.78rem; }
  .ctrl label { display: flex; justify-content: space-between; font-size: 0.83rem; margin-bottom: 0.25rem; color: var(--text); }
  .ctrl .val { font-family: var(--mono); color: var(--accent); }
  .ctrl input[type="range"] { width: 100%; }
  .ctrl select, .ctrl input[type="search"] {
    width: 100%; background: var(--surface-2); color: var(--text); border: 1px solid var(--border);
    padding: 0.42rem 0.55rem; border-radius: 6px; font-size: 0.84rem;
  }
  .ctrl-row { display: flex; gap: 0.6rem; flex-wrap: wrap; align-items: flex-end; margin-bottom: 0.75rem; }

  .swatch-grid { display: grid; grid-template-columns: repeat(3, 1fr); gap: 0.75rem; margin-bottom: 0.95rem; }
  @media (max-width: 640px) { .swatch-grid { grid-template-columns: 1fr; } }
  .iris-card {
    background: var(--surface-2); border: 1px solid var(--border); border-radius: 8px; padding: 0.7rem;
    display: flex; align-items: center; gap: 0.75rem;
  }
  .iris-ring {
    width: 56px; height: 56px; border-radius: 50%; flex: none;
    border: 2px solid var(--border); position: relative;
  }
  .iris-meta { font-size: 0.79rem; }
  .iris-meta strong { display: block; font-size: 0.84rem; }
  .mono { font-family: var(--mono); }

  .kpi-row { display: grid; grid-template-columns: repeat(auto-fit, minmax(145px, 1fr)); gap: 0.65rem; margin-bottom: 0.9rem; }
  .kpi { background: var(--surface-2); border: 1px solid var(--border); border-radius: 8px; padding: 0.6rem 0.75rem; }
  .kpi .k-lbl { font-size: 0.73rem; color: var(--muted); }
  .kpi .k-val { font-family: var(--mono); font-size: 1.05rem; font-weight: 700; margin-top: 0.15rem; }
  .kpi.compare-kpi { border-color: var(--compare); }

  svg.chart { width: 100%; height: auto; display: block; background: var(--chart-bg); border: 1px solid var(--border); border-radius: 8px; }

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
  tbody th, tbody td { padding: 0.45rem 0.65rem; border-bottom: 1px solid var(--row-border); white-space: nowrap; }
  tbody th { position: sticky; inset-inline-start: 0; z-index: 1; background: var(--surface); text-align: left; font-family: var(--mono); color: var(--text); }
  tbody tr:hover td, tbody tr:hover th { background: var(--row-hover); }
  .bar-cell { display: inline-flex; align-items: center; gap: 0.35rem; min-width: 82px; }
  .bar { height: 7px; border-radius: 3px; background: var(--accent); display: inline-block; }
  .bar.warn { background: var(--warn); }
  .bar.ok { background: var(--accent-2); }

  .seq-box {
    font-family: var(--mono); font-size: 0.92rem; padding: 0.7rem 0.9rem; border-radius: 8px;
    background: var(--chart-bg); border: 1px solid var(--border); overflow-x: auto; letter-spacing: 0.08em;
    margin-bottom: 0.85rem;
  }
  .seq-target { color: var(--danger); font-weight: 800; text-decoration: underline; }
  .seq-byst { color: var(--warn); font-weight: 700; }

  .status-pill { font-family: var(--mono); font-size: 0.76rem; color: var(--muted); }
  .sr-only {
    position: absolute; width: 1px; height: 1px; padding: 0; margin: -1px;
    overflow: hidden; clip: rect(0, 0, 0, 0); white-space: nowrap; border: 0;
  }

  .caveat-banner {
    margin: 0 0 0.85rem; padding: 0.55rem 0.75rem; border-radius: 6px;
    border: 1px solid var(--badge-warn-border); background: var(--disclaimer-bg);
    color: var(--warn); font-size: 0.81rem;
  }
  .unc-grid { display: grid; grid-template-columns: minmax(0, 1.15fr) minmax(0, 1fr); gap: 1rem; align-items: start; margin-top: 0.75rem; }
  @media (max-width: 980px) { .unc-grid { grid-template-columns: 1fr; } }

  footer.prompt-bar {
    border-top: 1px solid var(--border); background: var(--surface); padding: 0.85rem 1.4rem;
    position: sticky; bottom: 0; z-index: 10;
  }
  .prompt-wrap { max-width: 1460px; margin: 0 auto; display: grid; grid-template-columns: 1fr auto; gap: 0.75rem; align-items: center; }
  .prompt-text {
    font-family: var(--mono); font-size: 0.79rem; color: var(--prompt-fg); background: var(--bg);
    border: 1px solid var(--border); border-radius: 6px; padding: 0.55rem 0.75rem;
    max-height: 4.8em; overflow-y: auto;
  }
  .copy-btn {
    background: var(--accent); color: var(--accent-contrast); border: 0; border-radius: 6px;
    padding: 0.58rem 0.95rem; font-weight: 700; font-size: 0.82rem; cursor: pointer; white-space: nowrap;
  }
  .copy-btn:hover { filter: brightness(1.08); }
  .copy-btn:focus-visible { outline: 2px solid var(--text); outline-offset: 2px; }

  @media print {
    .presets-bar, .tablist, .action-btn, footer.prompt-bar { display: none !important; }
    [role="tabpanel"][hidden] { display: block !important; page-break-before: always; }
    .table-wrapper { max-block-size: none; overflow: visible; }
    body { background: #ffffff; color: #000000; }
  }
</style>
</head>
<body>
<header>
  <h1>Reversible Iris Color Change — Interactive Research Explorer</h1>
  <div class="header-right">
    <span class="badge ok">Waves 1–6 Receipted Data</span>
    <span class="badge">Offline Single-File</span>
    <span class="badge warn">Theoretical / AI-Run Only</span>
    <button type="button" class="action-btn" id="theme-toggle" aria-pressed="false" title="Toggle light/dark color theme">Theme: Dark</button>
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
  <div class="presets-actions">
    <button type="button" class="action-btn" id="copy-link-btn">Copy State Hash</button>
    <button type="button" class="action-btn" id="reset-btn">Reset Defaults</button>
  </div>
</div>

<div class="tablist" role="tablist" aria-label="Explorer sections">
  <button type="button" role="tab" id="tab-pk" aria-selected="true" aria-controls="panel-pk" tabindex="0" data-panel="panel-pk">1. Coupled PK &rarr; Optics</button>
  <button type="button" role="tab" id="tab-gse" aria-selected="false" aria-controls="panel-gse" tabindex="-1" data-panel="panel-gse">2. GSE199013 Atlas (57k Nuclei)</button>
  <button type="button" role="tab" id="tab-chem" aria-selected="false" aria-controls="panel-chem" tabindex="-1" data-panel="panel-chem">3. Prodrug &amp; Modulator Library</button>
  <button type="button" role="tab" id="tab-herc2" aria-selected="false" aria-controls="panel-herc2" tabindex="-1" data-panel="panel-herc2">4. HERC2 rs12913832 Editing</button>
  <button type="button" role="tab" id="tab-struct" aria-selected="false" aria-controls="panel-struct" tabindex="-1" data-panel="panel-struct">5. Structural Readiness (PDB vs AF)</button>
</div>

<main>
  <!-- TAB 1: COUPLED PK -> OPTICS -->
  <div role="tabpanel" id="panel-pk" aria-labelledby="tab-pk">
    <div class="panel-inner">
      <div class="split">
        <section class="card" aria-label="PK and optics controls">
          <div class="card-head">
            <h2>Coupled PK &amp; Optics Controls</h2>
          </div>
          <div class="ctrl">
            <label for="pk-baseline">Starting stromal baseline</label>
            <select id="pk-baseline">
              <option value="dark_brown">Dark brown (M_eu=4.0, M_ph=0.20 &mu;g/cm&sup2;)</option>
              <option value="hazel_light_brown">Light brown / hazel (M_eu=1.8, M_ph=0.35 &mu;g/cm&sup2;)</option>
            </select>
          </div>
          <div class="ctrl">
            <label for="pk-compare">Overlay receipted Wave 3 archetype</label>
            <select id="pk-compare">
              <option value="none">None (live curve only)</option>
              <option value="diacetate_plus_disposal">Ref: diacetate_plus_disposal</option>
              <option value="diacetate_synthesis_only">Ref: diacetate_synthesis_only</option>
              <option value="diacetate_plus_disposal_persistent25">Ref: diacetate_plus_disposal_persistent25</option>
              <option value="dipivalate_slow_unmask_plus_disposal">Ref: dipivalate_slow_unmask_plus_disposal</option>
              <option value="cationic_depot_C10_plus_disposal">Ref: cationic_depot_C10_plus_disposal</option>
              <option value="cationic_depot_C100_plus_disposal">Ref: cationic_depot_C100_plus_disposal</option>
            </select>
          </div>
          <div class="ctrl">
            <label for="pk-fperm">Corneal uptake fraction (f_perm) <span class="val" id="val-fperm">0.050</span></label>
            <input type="range" id="pk-fperm" min="0.01" max="0.10" step="0.005" value="0.05">
          </div>
          <div class="ctrl">
            <label for="pk-khyd">Esterase unmasking ratio (k_hyd / k_aq) <span class="val" id="val-khyd">5.00</span></label>
            <input type="range" id="pk-khyd" min="0.05" max="10.0" step="0.05" value="5.0">
          </div>
          <div class="ctrl">
            <label style="justify-content:flex-start;gap:0.45rem;cursor:pointer;">
              <input type="checkbox" id="pk-direct">
              <span>Direct active drug (no esterase unmasking, 100%)</span>
            </label>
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
            Live client-side solver wired into exact pinned Sarna &amp; Swartz (1988) extinction spectra and CIE 1931 D65 colorimetry (fixed dark IPE = 3.0 &mu;g/cm&sup2;). Dashed magenta overlay plots the receipted Wave 3 SciPy Radau run.
          </p>
        </section>

        <section class="card" aria-label="Live optics preview">
          <div class="card-head">
            <h2>Live Perceptual Shift (&Delta;E00) &amp; Simulated D65 sRGB Iris Swatches</h2>
            <button type="button" class="action-btn" id="export-pk-json">Export Snapshot JSON</button>
          </div>
          <div class="swatch-grid" id="swatch-grid"></div>
          <div class="kpi-row" id="pk-kpis"></div>
          <div class="sr-only" id="pk-live-status" aria-live="polite"></div>
          <svg class="chart" id="pk-svg" viewBox="0 0 820 300" role="img" aria-label="Coupled PK and CIEDE2000 color shift trajectory"></svg>
        </section>
      </div>

      <section class="card" id="uncertainty-section" style="margin-top:1.15rem;" aria-label="Wave 5 parameter uncertainty and PRCC sensitivity">
        <div class="card-head">
          <h2>Wave 5: Parameter Uncertainty &amp; PRCC Sensitivity (LHS, N=128)</h2>
          <div style="display:flex;align-items:center;gap:0.6rem;flex-wrap:wrap;">
            <span class="status-pill" id="unc-meta" aria-live="polite"></span>
            <button type="button" class="action-btn" id="export-uncertainty-csv">Export Uncertainty CSV</button>
          </div>
        </div>
        <p class="caveat-banner" role="note">
          <strong>Synthetic prior LHS sensitivity only — not clinical confidence intervals.</strong>
          Bounded uniform/log-uniform priors across 7 uncalibrated parameters (times normalized to cytosolic t&frac12;; 550 nm melanin absorbance magnitude remains uncalibrated).
        </p>
        <div class="ctrl-row">
          <div class="ctrl" style="min-width:210px;margin:0;">
            <label for="unc-baseline">Optical baseline</label>
            <select id="unc-baseline">
              <option value="dark_brown">Dark brown (M_eu=4.0, M_ph=0.20)</option>
              <option value="hazel_light_brown">Light brown / hazel (M_eu=1.8, M_ph=0.35)</option>
            </select>
          </div>
          <div class="ctrl" style="min-width:250px;margin:0;">
            <label for="unc-regimen">PK regimen</label>
            <select id="unc-regimen">
              <option value="diacetate_plus_disposal">Track A1 prodrug diester + disposal</option>
              <option value="cationic_depot_plus_disposal">Direct cationic melanin depot + disposal</option>
            </select>
          </div>
          <div class="ctrl" style="min-width:220px;margin:0;">
            <label for="unc-sort">Rank PRCC bars by</label>
            <select id="unc-sort">
              <option value="peak_delta_E00">|PRCC| on Peak &Delta;E00</option>
              <option value="end_delta_E00">|PRCC| on End &Delta;E00</option>
            </select>
          </div>
        </div>
        <div class="kpi-row" id="unc-quantiles"></div>
        <div class="unc-grid">
          <div>
            <svg class="chart" id="unc-prcc-svg" viewBox="0 0 640 310" role="img" aria-label="Ranked PRCC sensitivity drivers for Peak delta E00 and End delta E00"></svg>
          </div>
          <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="unc-prcc-cap">
            <table>
              <caption id="unc-prcc-cap">Partial Rank Correlation Coefficients (PRCC) and Spearman &rho; across 128 seeded LHS samples (null / N/A on non-prodrug hydrolysis ratio).</caption>
              <thead>
                <tr>
                  <th>Parameter</th>
                  <th>PRCC (Peak)</th>
                  <th>PRCC (End)</th>
                  <th>Spearman &rho; (Peak)</th>
                </tr>
              </thead>
              <tbody id="unc-prcc-tbody"></tbody>
            </table>
          </div>
        </div>
      </section>

      <section class="card" id="structural-stress-section" style="margin-top:1.15rem;" aria-label="Wave 6 structural-model and regimen stress tests">
        <div class="card-head">
          <h2>Wave 6: Structural-Model &amp; Regimen Stress Tests (Pulsed Dosing &middot; Recycling q &middot; Optical Pathways)</h2>
          <div style="display:flex;align-items:center;gap:0.6rem;flex-wrap:wrap;">
            <span class="status-pill" id="stress-meta" aria-live="polite"></span>
            <button type="button" class="action-btn" id="export-stress-csv">Export Stress CSV</button>
          </div>
        </div>
        <p class="caveat-banner" role="note">
          <strong>Hypothetical structural stress test only — not clinical dosing schedules or safety thresholds.</strong>
          Tests pulsed topical eyedrops at equal total dose, carried-drug recycling <code>q &isin; [0, 1]</code>, continuous <code>brentq</code> vs <code>dt=5</code> recovery quantization, and decoupled eumelanin/pheomelanin + posterior IPE co-depletion on pinned Sarna &amp; Swartz (1988) optics.
        </p>
        <div class="ctrl-row">
          <div class="ctrl" style="min-width:250px;margin:0;">
            <label for="stress-view">Stress test module</label>
            <select id="stress-view">
              <option value="pulsed">1. Pulsed Topical Eyedrops vs Continuous Infusion</option>
              <option value="recycling">2. Carried-Drug Recycling q Sweep (0.0 &rarr; 1.0)</option>
              <option value="optical">3. Decoupled Eumelanin/Pheomelanin &amp; IPE Leakage</option>
            </select>
          </div>
          <div class="ctrl" style="min-width:210px;margin:0;">
            <label for="stress-baseline">Optical baseline</label>
            <select id="stress-baseline">
              <option value="dark_brown">Dark brown (M_eu=4.0, M_ph=0.20)</option>
              <option value="hazel_light_brown">Light brown / hazel (M_eu=1.8, M_ph=0.35)</option>
            </select>
          </div>
          <div class="ctrl" id="stress-scen-wrap" style="min-width:240px;margin:0;" hidden>
            <label for="stress-scenario">PK archetype (optical stress)</label>
            <select id="stress-scenario">
              <option value="diacetate_plus_disposal">Track A1 diacetate + disposal</option>
              <option value="diacetate_plus_disposal_persistent25">Diacetate + disposal (25% persistent)</option>
              <option value="cationic_depot_C100_plus_disposal">Cationic depot C=100 + disposal</option>
            </select>
          </div>
        </div>
        <div class="kpi-row" id="stress-kpis"></div>
        <div class="unc-grid">
          <div>
            <svg class="chart" id="stress-svg" viewBox="0 0 640 310" role="img" aria-label="Wave 6 structural model and regimen stress comparison chart"></svg>
          </div>
          <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="stress-cap">
            <table>
              <caption id="stress-cap">Wave 6 receipted structural stress results (continuous brentq recovery times; censored windows never coerced to 0 or 400).</caption>
              <thead id="stress-thead"></thead>
              <tbody id="stress-tbody"></tbody>
            </table>
          </div>
        </div>
      </section>
    </div>
  </div>

  <!-- TAB 2: GSE199013 -->
  <div role="tabpanel" id="panel-gse" aria-labelledby="tab-gse" hidden>
    <div class="panel-inner">
      <div class="card">
        <div class="card-head">
          <h2>GSE199013 Adult Human Iris Atlas (57,422 Nuclei; 36/36 Pinned Anchors Exact)</h2>
          <div style="display:flex;align-items:center;gap:0.6rem;">
            <span class="status-pill" id="gse-count" aria-live="polite"></span>
            <button type="button" class="action-btn" id="export-gse-csv">Export Filtered CSV</button>
          </div>
        </div>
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
          <label style="font-size:0.83rem;display:flex;align-items:center;gap:0.4rem;padding-bottom:0.35rem;">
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
          <div class="card-head">
            <h2>Chemistry Filters</h2>
          </div>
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
          <div class="card-head">
            <h2>RDKit 2D/3D Descriptors &amp; G0b Screening Status</h2>
            <div style="display:flex;align-items:center;gap:0.6rem;">
              <span class="status-pill" id="chem-count" aria-live="polite"></span>
              <button type="button" class="action-btn" id="export-chem-csv">Export Filtered CSV</button>
            </div>
          </div>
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
      <section class="card" id="chem-reconcile-section" style="margin-top:1.15rem;" aria-label="Wave 7 corrected chemistry comparator reconciliation">
        <div class="card-head">
          <h2>Wave 7 Corrected Comparator Reconciliation</h2>
          <span class="status-pill" id="chem-reconcile-count" aria-live="polite"></span>
        </div>
        <p style="font-size:0.78rem;color:var(--muted);margin:0 0 0.55rem;">
          All <code>11</code> MST references reloaded and canonical oxetane KT-939
          (<code>CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1</code>, <code>21</code> heavy atoms) restored.
          Archived Runs 3 and 2 stay byte-identical; only material deltas are listed.
          Similarity is a 2D structural proxy and spans are single-conformer 3D descriptors &mdash;
          <strong>not affinity, kinetics, or clinical evidence</strong>.
        </p>
        <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="chem-reconcile-cap">
          <table>
            <caption id="chem-reconcile-cap">Audit-corrected values versus archived comparator runs (12 material metric shifts, including <code>dipivefrin_ref</code> nearest <code>0.238 nadolol</code>, <code>kt939_bis_pivalate</code> nearest <code>0.153 timolol</code>, and <code>21</code>/<code>27</code> heavy atoms with <code>12.50</code>/<code>14.74 &Aring;</code> spans).</caption>
            <thead>
              <tr>
                <th>Panel</th>
                <th>ID</th>
                <th>Metric</th>
                <th>Archived</th>
                <th>Recomputed</th>
                <th>Delta</th>
              </tr>
            </thead>
            <tbody id="chem-reconcile-tbody"></tbody>
          </table>
        </div>
      </section>
    </div>
  </div>

  <!-- TAB 4: HERC2 EDITING -->
  <div role="tabpanel" id="panel-herc2" aria-labelledby="tab-herc2" hidden>
    <div class="panel-inner">
      <div class="card">
        <div class="card-head">
          <h2>HERC2 Intron 86 (rs12913832, GRCh38 chr15:28120472) PAM &amp; Bystander Audit</h2>
          <span class="status-pill" id="herc2-count" aria-live="polite"></span>
        </div>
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
        <div class="card-head">
          <h2>Target Structural Readiness Audit (Experimental RCSB PDB vs AlphaFold-Only)</h2>
        </div>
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
  theme: "dark",
  baseline: "dark_brown",
  compare: "none",
  fperm: 0.05,
  khyd: 5.0,
  direct: false,
  cap: 0,
  disp: 1.0,
  pers: 0,
  load: 60,
  uncBaseline: "dark_brown",
  uncRegimen: "diacetate_plus_disposal",
  uncSort: "peak_delta_E00",
  stressView: "recycling",
  stressBaseline: "dark_brown",
  stressScenario: "diacetate_plus_disposal",
  gseGroup: "all",
  gseSearch: "",
  gseLowVasc: false,
  chemParent: "all",
  chemPassOnly: false,
  herc2Mode: "abe",
  herc2Pam: "all",
};

const VALID_TABS = new Set(["panel-pk", "panel-gse", "panel-chem", "panel-herc2", "panel-struct"]);
const VALID_BASELINES = new Set(["dark_brown", "hazel_light_brown"]);
const VALID_UNC_REGIMENS = new Set(["diacetate_plus_disposal", "cationic_depot_plus_disposal"]);
const VALID_UNC_SORTS = new Set(["peak_delta_E00", "end_delta_E00"]);
const VALID_STRESS_VIEWS = new Set(["pulsed", "recycling", "optical"]);
const VALID_STRESS_SCENARIOS = new Set([
  "diacetate_plus_disposal",
  "diacetate_plus_disposal_persistent25",
  "cationic_depot_C100_plus_disposal",
]);
const VALID_COMPARES = new Set([
  "none",
  "diacetate_plus_disposal",
  "diacetate_synthesis_only",
  "diacetate_plus_disposal_persistent25",
  "dipivalate_slow_unmask_plus_disposal",
  "cationic_depot_C10_plus_disposal",
  "cationic_depot_C100_plus_disposal",
]);
const VALID_GSE_GROUPS = new Set([
  "all",
  "strict",
  "esterase_hydrolase",
  "endothelin_axis",
  "melanosomal_pH_channel",
  "melanophagy_disposal",
  "anterior_tf_promoter",
  "anterior_surface_receptor",
]);
const VALID_CHEM_PARENTS = new Set(["all", "thiamidol", "kt939", "ophthalmic_benchmark", "channel_modulator"]);
const VALID_HERC2_MODES = new Set(["abe", "cbe", "crispri"]);
const VALID_HERC2_PAMS = new Set(["all", "SpCas9-NGG", "SpG-NGN", "SpRY-NRN", "SpRY-NYN"]);

const state = { ...DEFAULTS };
let lastPKSnapshot = null;
let lastFilteredGSE = [];
let lastFilteredChem = [];

const BASELINES = {
  dark_brown: { M_eu0: 4.0, M_ph0: 0.20, label: "Dark brown" },
  hazel_light_brown: { M_eu0: 1.8, M_ph0: 0.35, label: "Light brown / hazel" },
};

const PRESETS = {
  diacetate_disposal: { tab: "panel-pk", baseline: "dark_brown", compare: "diacetate_synthesis_only", fperm: 0.05, khyd: 5.0, direct: false, cap: 0, disp: 1.0, pers: 0, load: 60, uncBaseline: "dark_brown", uncRegimen: "diacetate_plus_disposal" },
  diacetate_syn_only: { tab: "panel-pk", baseline: "dark_brown", compare: "diacetate_plus_disposal", fperm: 0.05, khyd: 5.0, direct: false, cap: 0, disp: 0.0, pers: 0, load: 60 },
  dipivalate_trap: { tab: "panel-pk", baseline: "dark_brown", compare: "diacetate_plus_disposal", fperm: 0.08, khyd: 0.1, direct: false, cap: 0, disp: 1.0, pers: 0, load: 60 },
  cationic_squeeze: { tab: "panel-pk", baseline: "dark_brown", compare: "cationic_depot_C100_plus_disposal", fperm: 0.03, khyd: 10.0, direct: true, cap: 100, disp: 1.0, pers: 0, load: 60, uncBaseline: "dark_brown", uncRegimen: "cationic_depot_plus_disposal" },
  herc2_crispri: { tab: "panel-herc2", herc2Mode: "abe", herc2Pam: "all" },
  track_b_falsifier: { tab: "panel-gse", gseGroup: "all", gseSearch: "MC1R", gseLowVasc: false },
};

function clamp(v, lo, hi, fallback) {
  return Number.isFinite(v) ? Math.min(hi, Math.max(lo, v)) : fallback;
}

function applyTheme(theme) {
  const normalized = theme === "light" ? "light" : "dark";
  state.theme = normalized;
  document.documentElement.dataset.theme = normalized;
  const meta = document.querySelector('meta[name="color-scheme"]');
  if (meta) meta.setAttribute("content", normalized === "light" ? "light dark" : "dark light");
  const btn = document.getElementById("theme-toggle");
  if (btn) {
    btn.textContent = normalized === "light" ? "Theme: Light" : "Theme: Dark";
    btn.setAttribute("aria-pressed", normalized === "light" ? "true" : "false");
  }
}

function loadStateFromHash() {
  if (window.matchMedia && window.matchMedia("(prefers-color-scheme: light)").matches) {
    state.theme = "light";
  }
  const raw = (window.location.hash || "").replace(/^#/, "");
  if (!raw) return;
  const p = new URLSearchParams(raw);
  if (VALID_TABS.has(p.get("tab"))) state.tab = p.get("tab");
  if (p.get("theme") === "light" || p.get("theme") === "dark") state.theme = p.get("theme");
  if (VALID_BASELINES.has(p.get("baseline"))) state.baseline = p.get("baseline");
  if (VALID_COMPARES.has(p.get("compare"))) state.compare = p.get("compare");
  if (p.has("fperm")) state.fperm = clamp(parseFloat(p.get("fperm")), 0.01, 0.10, DEFAULTS.fperm);
  if (p.has("khyd")) state.khyd = clamp(parseFloat(p.get("khyd")), 0.05, 10.0, DEFAULTS.khyd);
  if (p.has("direct")) state.direct = p.get("direct") === "1";
  if (p.has("cap")) state.cap = Math.round(clamp(parseFloat(p.get("cap")), 0, 100, DEFAULTS.cap));
  if (p.has("disp")) state.disp = clamp(parseFloat(p.get("disp")), 0, 2.0, DEFAULTS.disp);
  if (p.has("pers")) state.pers = Math.round(clamp(parseFloat(p.get("pers")), 0, 50, DEFAULTS.pers));
  if (p.has("load")) state.load = Math.round(clamp(parseFloat(p.get("load")), 20, 120, DEFAULTS.load));
  if (VALID_BASELINES.has(p.get("uncBaseline"))) state.uncBaseline = p.get("uncBaseline");
  if (VALID_UNC_REGIMENS.has(p.get("uncRegimen"))) state.uncRegimen = p.get("uncRegimen");
  if (VALID_UNC_SORTS.has(p.get("uncSort"))) state.uncSort = p.get("uncSort");
  if (VALID_STRESS_VIEWS.has(p.get("stressView"))) state.stressView = p.get("stressView");
  if (VALID_BASELINES.has(p.get("stressBaseline"))) state.stressBaseline = p.get("stressBaseline");
  if (VALID_STRESS_SCENARIOS.has(p.get("stressScenario"))) state.stressScenario = p.get("stressScenario");
  if (VALID_GSE_GROUPS.has(p.get("gseGroup"))) state.gseGroup = p.get("gseGroup");
  if (p.has("gseSearch")) state.gseSearch = p.get("gseSearch").slice(0, 64);
  if (p.has("gseLowVasc")) state.gseLowVasc = p.get("gseLowVasc") === "1";
  if (VALID_CHEM_PARENTS.has(p.get("chemParent"))) state.chemParent = p.get("chemParent");
  if (p.has("chemPassOnly")) state.chemPassOnly = p.get("chemPassOnly") === "1";
  if (VALID_HERC2_MODES.has(p.get("herc2Mode"))) state.herc2Mode = p.get("herc2Mode");
  if (VALID_HERC2_PAMS.has(p.get("herc2Pam"))) state.herc2Pam = p.get("herc2Pam");
}

function writeHashFromState() {
  const p = new URLSearchParams();
  if (state.tab !== DEFAULTS.tab) p.set("tab", state.tab);
  if (state.theme !== DEFAULTS.theme) p.set("theme", state.theme);
  if (state.baseline !== DEFAULTS.baseline) p.set("baseline", state.baseline);
  if (state.compare !== DEFAULTS.compare) p.set("compare", state.compare);
  if (Math.abs(state.fperm - DEFAULTS.fperm) > 1e-6) p.set("fperm", state.fperm.toFixed(3));
  if (Math.abs(state.khyd - DEFAULTS.khyd) > 1e-6) p.set("khyd", state.khyd.toFixed(2));
  if (state.direct) p.set("direct", "1");
  if (state.cap !== DEFAULTS.cap) p.set("cap", String(state.cap));
  if (Math.abs(state.disp - DEFAULTS.disp) > 1e-6) p.set("disp", state.disp.toFixed(1));
  if (state.pers !== DEFAULTS.pers) p.set("pers", String(state.pers));
  if (state.load !== DEFAULTS.load) p.set("load", String(state.load));
  if (state.uncBaseline !== DEFAULTS.uncBaseline) p.set("uncBaseline", state.uncBaseline);
  if (state.uncRegimen !== DEFAULTS.uncRegimen) p.set("uncRegimen", state.uncRegimen);
  if (state.uncSort !== DEFAULTS.uncSort) p.set("uncSort", state.uncSort);
  if (state.stressView !== DEFAULTS.stressView) p.set("stressView", state.stressView);
  if (state.stressBaseline !== DEFAULTS.stressBaseline) p.set("stressBaseline", state.stressBaseline);
  if (state.stressScenario !== DEFAULTS.stressScenario) p.set("stressScenario", state.stressScenario);
  if (state.gseGroup !== DEFAULTS.gseGroup) p.set("gseGroup", state.gseGroup);
  if (state.gseSearch) p.set("gseSearch", state.gseSearch);
  if (state.gseLowVasc) p.set("gseLowVasc", "1");
  if (state.chemParent !== DEFAULTS.chemParent) p.set("chemParent", state.chemParent);
  if (state.chemPassOnly) p.set("chemPassOnly", "1");
  if (state.herc2Mode !== DEFAULTS.herc2Mode) p.set("herc2Mode", state.herc2Mode);
  if (state.herc2Pam !== DEFAULTS.herc2Pam) p.set("herc2Pam", state.herc2Pam);
  const qs = p.toString();
  const nextHash = qs ? `#${qs}` : "";
  if (window.location.hash !== nextHash) {
    try {
      window.history.replaceState(null, "", nextHash || window.location.pathname + window.location.search);
    } catch {
      /* file:// origins may restrict replaceState */
    }
  }
}

function csvCell(val) {
  const s = String(val ?? "");
  return /[",\\r\\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}

function downloadBlob(filename, mimeType, text) {
  const blob = new Blob([text], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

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

/* --- Fast stable quasi-steady tear/prodrug + stiff-safe sub-stepped melanosome ODE --- */
function simulateCoupledJS() {
  const ln2 = Math.LN2;
  const ke = ln2, vl = 0.1, G = ln2 * vl / 1.0;
  const koff = ln2, kon = ln2;
  const k0 = ln2 / 100.0;
  const k_add = state.disp * (ln2 / 20.0);
  const pers = state.pers / 100.0;
  const C = state.cap;
  const unmask = state.direct ? 1.0 : state.khyd / (state.khyd + 1.0);
  const cyt_in_load = 100.0 * state.fperm * unmask;
  const t_load = state.load, t_end = t_load + 400;
  const dt = 0.2;
  // Melanin-binding stiffness scales as kon * C / vl (~6.93 * C); keep h * lambda <= 0.28 for stability.
  const substeps = Math.max(8, Math.ceil(dt * (20 + 25.0 * C)));
  const h = dt / substeps;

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
    for (let s = 0; s < substeps; s++) {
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

  const refKey = state.compare !== "none" ? `${state.baseline}:${state.compare}` : null;
  const refCurve = refKey && DATA.coupled_trajectories ? DATA.coupled_trajectories[refKey] : null;
  const refSummary = refKey
    ? DATA.coupled_summary.find((s) => s.baseline_id === state.baseline && s.scenario_id === state.compare)
    : null;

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

  const unmaskPct = state.direct ? "100" : (100 * state.khyd / (state.khyd + 1)).toFixed(0);
  const postPeak = series.filter((p) => p.t >= peak.t);
  const rec50 = postPeak.find((p) => p.de00 <= 0.5 * peak.de00);
  const recTxt = peak.de00 < 0.3 ? "n/a" : rec50 ? `${(rec50.t - t_load).toFixed(0)} u` : ">400 u";

  let compareKPI = "";
  let compareDelta = null;
  if (refSummary) {
    compareDelta = peak.de00 - refSummary.peak_delta_E00;
    const sign = compareDelta >= 0 ? "+" : "";
    compareKPI = `
      <div class="kpi compare-kpi">
        <div class="k-lbl">&Delta; Peak vs ${state.compare}</div>
        <div class="k-val" style="color:var(--compare)">${sign}${compareDelta.toFixed(2)} (ref ${refSummary.peak_delta_E00.toFixed(2)})</div>
      </div>
    `;
  }

  document.getElementById("pk-kpis").innerHTML = `
    <div class="kpi"><div class="k-lbl">Unmasking Efficiency</div><div class="k-val">${unmaskPct}%</div></div>
    <div class="kpi"><div class="k-lbl">Peak Perceptual &Delta;E00</div><div class="k-val" style="color:${peak.de00 >= 5 ? "var(--accent-2)" : "var(--warn)"}">${peak.de00.toFixed(2)}</div></div>
    <div class="kpi"><div class="k-lbl">Min Pigment Inventory</div><div class="k-val">${(peak.pf * 100).toFixed(1)}%</div></div>
    <div class="kpi"><div class="k-lbl">50% Optical Recovery</div><div class="k-val" style="color:${!rec50 && peak.de00 >= 5 ? "var(--danger)" : "var(--accent)"}">${recTxt}</div></div>
    ${compareKPI}
  `;

  document.getElementById("pk-live-status").textContent =
    `Peak delta E00 ${peak.de00.toFixed(2)}, minimum pigment ${(peak.pf * 100).toFixed(1)} percent, 50 percent optical recovery ${recTxt}.`;

  lastPKSnapshot = {
    schema: "reversible-iris-color-change/explorer-pk-snapshot/1",
    disclaimer: "Client-side exploratory model wired to pinned Sarna & Swartz (1988) optics; not clinical guidance.",
    parameters: {
      baseline: state.baseline,
      compare_archetype: state.compare,
      fperm: state.fperm,
      khyd_over_kaq: state.direct ? null : state.khyd,
      direct_active_drug: state.direct,
      melanin_capacity_C: state.cap,
      disposal_multiplier: state.disp,
      persistent_fraction_pct: state.pers,
      loading_window: state.load,
    },
    metrics: {
      unmasking_efficiency_pct: Number(unmaskPct),
      baseline_hex: baseOpt.hex,
      peak_time: Number(peak.t.toFixed(2)),
      peak_delta_E00: Number(peak.de00.toFixed(3)),
      peak_hex: peak.opt.hex,
      min_pigment_fraction: Number(peak.pf.toFixed(4)),
      recovery_50_text: recTxt,
      end_delta_E00: Number(endPt.de00.toFixed(3)),
      compare_delta_peak_E00: compareDelta !== null ? Number(compareDelta.toFixed(3)) : null,
    },
    trajectory_points: series.filter((_, idx) => idx % 4 === 0 || idx === series.length - 1).map((p) => ({
      t: Number(p.t.toFixed(2)),
      delta_E00: Number(p.de00.toFixed(3)),
      pigment_fraction: Number(p.pf.toFixed(4)),
      target_effect: Number(p.eff.toFixed(4)),
      hex: p.opt.hex,
    })),
  };

  // Inline SVG plot
  const W = 820, H = 300, padL = 52, padR = 52, padT = 22, padB = 36;
  const maxRefT = refCurve ? refCurve[refCurve.length - 1][0] : 0;
  const maxRefDE = refCurve ? Math.max(...refCurve.map((r) => r[1])) : 0;
  const maxT = Math.max(series[series.length - 1].t, maxRefT);
  const maxDE = Math.max(22, peak.de00 * 1.12, maxRefDE * 1.12);
  const xOf = (t) => padL + (t / maxT) * (W - padL - padR);
  const yDE = (d) => H - padB - (d / maxDE) * (H - padT - padB);
  const yEf = (e) => H - padB - e * (H - padT - padB);

  const pathDE = series.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.t).toFixed(1)},${yDE(p.de00).toFixed(1)}`).join(" ");
  const pathEf = series.map((p, i) => `${i === 0 ? "M" : "L"}${xOf(p.t).toFixed(1)},${yEf(p.eff).toFixed(1)}`).join(" ");
  const pathRef = refCurve
    ? `<path d="${refCurve.map((pt, i) => `${i === 0 ? "M" : "L"}${xOf(pt[0]).toFixed(1)},${yDE(pt[1]).toFixed(1)}`).join(" ")}" fill="none" stroke="var(--compare)" stroke-width="2.1" stroke-dasharray="6 4"/>`
    : "";
  const xStop = xOf(t_load);
  const yThresh = yDE(5.0);
  const legendSuffix = refCurve ? ` | Dashed Magenta: Ref (${state.compare})` : "";

  document.getElementById("pk-svg").innerHTML = `
    <rect x="${padL}" y="${padT}" width="${(xStop - padL).toFixed(1)}" height="${H - padT - padB}" fill="var(--chart-dose)" opacity="0.55"/>
    <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)"/>
    <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="var(--chart-axis)"/>
    <line x1="${xStop.toFixed(1)}" y1="${padT}" x2="${xStop.toFixed(1)}" y2="${H - padB}" stroke="var(--muted)" stroke-dasharray="4 4"/>
    <line x1="${padL}" y1="${yThresh.toFixed(1)}" x2="${W - padR}" y2="${yThresh.toFixed(1)}" stroke="var(--accent-2)" stroke-dasharray="3 3" opacity="0.65"/>
    ${pathRef}
    <path d="${pathEf}" fill="none" stroke="var(--warn)" stroke-width="1.7" opacity="0.85"/>
    <path d="${pathDE}" fill="none" stroke="var(--accent)" stroke-width="2.6"/>
    <circle cx="${xOf(peak.t).toFixed(1)}" cy="${yDE(peak.de00).toFixed(1)}" r="4.5" fill="var(--accent)" stroke="var(--bg)" stroke-width="1.5"/>
    <text x="${padL + 6}" y="${padT + 14}" fill="var(--muted)" font-size="11">Dosing (0–${t_load})</text>
    <text x="${xStop + 6}" y="${padT + 14}" fill="var(--muted)" font-size="11">Withdrawal &rarr;</text>
    <text x="${W - padR - 125}" y="${yThresh - 4}" fill="var(--badge-ok-fg)" font-size="10.5">Clear shift (&Delta;E00 = 5)</text>
    <text x="${padL - 8}" y="${padT + 6}" fill="var(--accent)" font-size="10.5" text-anchor="end">${maxDE.toFixed(0)}</text>
    <text x="${padL - 8}" y="${H - padB}" fill="var(--accent)" font-size="10.5" text-anchor="end">0</text>
    <text x="${W / 2}" y="${H - 8}" fill="var(--muted)" font-size="10.5" text-anchor="middle">Normalized time (cytosolic t1/2) &mdash; Cyan: &Delta;E00 | Amber: Effect E(t)${legendSuffix}</text>
  `;
}

const PARAM_LABELS = {
  corneal_uptake_fraction: "Corneal uptake (f_perm)",
  hydrolysis_to_aqueous_ratio: "Esterase unmask (k_hyd/k_aq)",
  melanin_capacity: "Melanin capacity (C)",
  base_binding_Kd: "Binding Kd",
  hypothetical_native_pigment_half_time: "Native pigment t1/2",
  hypothetical_added_disposal_half_time: "Added disposal t1/2",
  persistent_fraction: "Persistent fraction",
};

function renderUncertainty() {
  const U = DATA.uncertainty;
  if (!U) return;
  const qRow = U.regime_quantiles.find(
    (q) => q.baseline_id === state.uncBaseline && q.regimen_id === state.uncRegimen
  );
  if (!qRow) return;

  const censPct = (qRow.recovery_50pct_censored_fraction * 100).toFixed(1);
  const clearPct = (qRow.fraction_reaching_clear_shift * 100).toFixed(1);
  document.getElementById("unc-meta").textContent =
    `Seed ${U.seed} · N=${qRow.sample_count} LHS · max residual ${U.max_relative_mass_residual.toExponential(2)}`;

  const fmtBand = (m, dec) => {
    if (!m || m.p50 === null) return { mid: "N/A", band: "0 evaluable", iqr: "n/a" };
    return {
      mid: m.p50.toFixed(dec),
      band: `[${m.p5.toFixed(dec)}, ${m.p95.toFixed(dec)}]`,
      iqr: `[${m.p25.toFixed(dec)}, ${m.p75.toFixed(dec)}]`,
    };
  };
  const pkB = fmtBand(qRow.metrics.peak_delta_E00, 2);
  const endB = fmtBand(qRow.metrics.end_delta_E00, 2);
  const tpB = fmtBand(qRow.metrics.time_of_peak_delta_E00, 0);
  const recB = fmtBand(qRow.metrics.recovery_50pct_time, 0);

  document.getElementById("unc-quantiles").innerHTML = `
    <div class="kpi">
      <div class="k-lbl">Peak &Delta;E00 p50 [p5, p95]</div>
      <div class="k-val" style="color:var(--accent)">${pkB.mid} <span style="font-size:0.78rem;font-weight:400;color:var(--muted)">${pkB.band}</span></div>
      <div class="k-lbl" style="margin-top:0.2rem">IQR ${pkB.iqr} &middot; &ge;5 &Delta;E00: ${clearPct}%</div>
    </div>
    <div class="kpi">
      <div class="k-lbl">End &Delta;E00 p50 [p5, p95]</div>
      <div class="k-val" style="color:var(--warn)">${endB.mid} <span style="font-size:0.78rem;font-weight:400;color:var(--muted)">${endB.band}</span></div>
      <div class="k-lbl" style="margin-top:0.2rem">IQR ${endB.iqr}</div>
    </div>
    <div class="kpi">
      <div class="k-lbl">Time of Peak p50 [p5, p95]</div>
      <div class="k-val">${tpB.mid} u <span style="font-size:0.78rem;font-weight:400;color:var(--muted)">${tpB.band}</span></div>
      <div class="k-lbl" style="margin-top:0.2rem">IQR ${tpB.iqr} (normalized t&frac12;)</div>
    </div>
    <div class="kpi">
      <div class="k-lbl">50% Recovery Time p50 [p5, p95]</div>
      <div class="k-val" style="color:${qRow.recovery_50pct_censored_fraction > 0.25 ? "var(--danger)" : "var(--accent-2)"}">${recB.mid} u <span style="font-size:0.78rem;font-weight:400;color:var(--muted)">${recB.band}</span></div>
      <div class="k-lbl" style="margin-top:0.2rem">${qRow.recovery_50pct_evaluable_count}/${qRow.sample_count} evaluable (${censPct}% censored)</div>
    </div>
  `;

  const slice = U.sensitivity_prcc.filter(
    (r) => r.baseline_id === state.uncBaseline && r.regimen_id === state.uncRegimen
  );
  const byParam = {};
  for (const r of slice) {
    if (!Object.hasOwn(byParam, r.parameter)) byParam[r.parameter] = { parameter: r.parameter };
    byParam[r.parameter][r.output_metric] = r;
  }
  const sortMetric = state.uncSort;
  const ranked = Object.values(byParam).toSorted((a, b) => {
    const va = a[sortMetric] && a[sortMetric].abs_prcc !== null ? a[sortMetric].abs_prcc : -1;
    const vb = b[sortMetric] && b[sortMetric].abs_prcc !== null ? b[sortMetric].abs_prcc : -1;
    return vb - va;
  });

  const fmtNum = (val) => (val === null ? "N/A" : (val >= 0 ? "+" : "") + val.toFixed(3));
  document.getElementById("unc-prcc-tbody").innerHTML = ranked.map((row) => {
    const pk = row.peak_delta_E00;
    const en = row.end_delta_E00;
    const isNull = pk.prcc === null;
    return `<tr>
      <th>${PARAM_LABELS[row.parameter] || row.parameter}</th>
      <td class="mono" style="color:${isNull ? "var(--muted)" : pk.prcc >= 0 ? "var(--accent)" : "var(--danger)"}">${isNull ? "N/A (non-prodrug)" : fmtNum(pk.prcc)}</td>
      <td class="mono" style="color:${isNull ? "var(--muted)" : en.prcc >= 0 ? "var(--accent-2)" : "var(--warn)"}">${isNull ? "N/A (non-prodrug)" : fmtNum(en.prcc)}</td>
      <td class="mono">${isNull ? "N/A" : fmtNum(pk.spearman_rho)}</td>
    </tr>`;
  }).join("");

  // Diverging PRCC horizontal bar chart (-1 to +1)
  const W = 640, H = 310, padL = 195, padR = 64, padT = 28, padB = 34;
  const plotW = W - padL - padR;
  const xZero = padL + plotW / 2;
  const xVal = (v) => xZero + (v * plotW) / 2;
  const rowH = (H - padT - padB) / ranked.length;

  const barsSvg = ranked.map((row, i) => {
    const y0 = padT + i * rowH;
    const lbl = PARAM_LABELS[row.parameter] || row.parameter;
    const pk = row.peak_delta_E00;
    const en = row.end_delta_E00;
    const pkNull = pk.prcc === null;
    const barRow = (val, yBar, color) => {
      if (val === null) return "";
      const x1 = Math.min(xZero, xVal(val));
      const bw = Math.max(1.5, Math.abs(xVal(val) - xZero));
      return `<rect x="${x1.toFixed(1)}" y="${yBar.toFixed(1)}" width="${bw.toFixed(1)}" height="9.5" rx="2" fill="${color}"/>`;
    };
    const rightTxt = pkNull
      ? "N/A (non-prodrug)"
      : `${fmtNum(pk.prcc)} / ${fmtNum(en.prcc)}`;
    return `
      <text x="${padL - 8}" y="${(y0 + 18).toFixed(1)}" fill="var(--text)" font-size="11" text-anchor="end">${lbl}</text>
      ${pkNull
        ? `<text x="${xZero + 6}" y="${(y0 + 18).toFixed(1)}" fill="var(--muted)" font-size="10.5">N/A (undefined_zero_variance)</text>`
        : `${barRow(pk.prcc, y0 + 5, "var(--accent)")}${barRow(en.prcc, y0 + 17, "var(--warn)")}`
      }
      <text x="${W - padR + 6}" y="${(y0 + 18).toFixed(1)}" fill="var(--muted)" font-size="10" font-family="var(--mono)">${pkNull ? "N/A" : fmtNum(pk.prcc)}</text>
    `;
  }).join("");

  document.getElementById("unc-prcc-svg").innerHTML = `
    <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="var(--chart-axis)" stroke-dasharray="2 3"/>
    <line x1="${xZero}" y1="${padT}" x2="${xZero}" y2="${H - padB}" stroke="var(--muted)"/>
    <line x1="${W - padR}" y1="${padT}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)" stroke-dasharray="2 3"/>
    <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)"/>
    ${barsSvg}
    <text x="${padL}" y="${H - 14}" fill="var(--muted)" font-size="10" text-anchor="middle">-1.0</text>
    <text x="${xZero}" y="${H - 14}" fill="var(--muted)" font-size="10" text-anchor="middle">0.0</text>
    <text x="${W - padR}" y="${H - 14}" fill="var(--muted)" font-size="10" text-anchor="middle">+1.0</text>
    <text x="${padL}" y="16" fill="var(--accent)" font-size="10.5" font-weight="600">&#9632; Peak &Delta;E00 PRCC</text>
    <text x="${padL + 135}" y="16" fill="var(--warn)" font-size="10.5" font-weight="600">&#9632; End &Delta;E00 PRCC</text>
    <text x="${W - padR + 6}" y="16" fill="var(--muted)" font-size="10">Peak PRCC</text>
  `;
}

function renderStructuralStress() {
  const S = DATA.structural_stress;
  if (!S) return;
  const view = state.stressView;
  const base = state.stressBaseline;
  const scen = state.stressScenario;

  document.getElementById("stress-scen-wrap").hidden = view !== "optical";
  document.getElementById("stress-meta").textContent =
    `${S.ode_solve_count} Radau solves · max residual ${S.max_relative_mass_residual.toExponential(2)} · C=0 drift ${S.max_c0_q_invariance_drift.toExponential(2)}`;

  const kpisEl = document.getElementById("stress-kpis");
  const svgEl = document.getElementById("stress-svg");
  const theadEl = document.getElementById("stress-thead");
  const tbodyEl = document.getElementById("stress-tbody");
  const capEl = document.getElementById("stress-cap");

  const fmtRec = (v, digits = 0) => (v === null || v === undefined ? "censored" : `${v.toFixed(digits)} u`);
  const fmtSigned = (v, digits = 2) => `${v >= 0 ? "+" : ""}${v.toFixed(digits)}`;
  const W = 640, H = 310, padL = 56, padR = 24, padT = 30, padB = 42;
  const plotW = W - padL - padR, plotH = H - padT - padB;

  if (view === "pulsed") {
    const rows = S.pulsed_dosing_sweep.filter((r) => r.baseline_id === base);
    const diacCont = rows.find((r) => r.regimen_id === "diacetate_plus_disposal" && r.dosing_schedule_id === "continuous");
    const diacDt6 = rows.find((r) => r.regimen_id === "diacetate_plus_disposal" && r.dosing_schedule_id === "pulsed_dt_6");
    const depDt6 = rows.find((r) => r.regimen_id === "cationic_depot_C10_plus_disposal" && r.dosing_schedule_id === "pulsed_dt_6");
    kpisEl.innerHTML = `
      <div class="kpi"><div class="k-lbl">Diacetate Cont. &rarr; dt=6 Peak &Delta;E00</div><div class="k-val" style="color:var(--accent)">${diacCont.peak_delta_E00.toFixed(2)} &rarr; ${diacDt6.peak_delta_E00.toFixed(2)}</div><div class="k-lbl">Ratio ${diacDt6.pulsed_vs_continuous_peak_ratio.toFixed(3)} (${diacDt6.pulsed_vs_continuous_peak_delta_E00.toFixed(2)})</div></div>
      <div class="kpi"><div class="k-lbl">Diacetate dt=6 Last-Cycle Trough</div><div class="k-val" style="color:var(--warn)">${diacDt6.trough_loading_effect_last_cycle.toFixed(3)}</div><div class="k-lbl">vs ${diacCont.trough_loading_effect_last_cycle.toFixed(3)} continuous</div></div>
      <div class="kpi"><div class="k-lbl">C=10 Depot dt=6 Peak Retention</div><div class="k-val" style="color:var(--accent-2)">${(depDt6.pulsed_vs_continuous_peak_ratio * 100).toFixed(1)}%</div><div class="k-lbl">Trough ${depDt6.trough_loading_effect_last_cycle.toFixed(3)} (buffered)</div></div>
      <div class="kpi"><div class="k-lbl">Total Instilled Dose</div><div class="k-val">6000 u</div><div class="k-lbl">Conserved across all 5 schedules</div></div>
    `;

    capEl.textContent = "Pulsed topical eyedrop schedules (0.05-unit drop width, exact total dose = 6000) vs continuous infusion; continuous brentq 50% recovery and dt=5.0 grid quantization delta.";
    theadEl.innerHTML = `<tr><th>Regimen</th><th>Schedule</th><th>Peak &Delta;E00</th><th>vs Cont.</th><th>Trough E</th><th>Cont. Rec50</th><th>dt=5 Quant &Delta;</th></tr>`;
    const shortReg = {
      diacetate_plus_disposal: "Diacetate (C=0)",
      direct_parent_no_depot_plus_disposal: "Direct parent (C=0)",
      dipivalate_slow_unmask_plus_disposal: "Slow dipivalate",
      cationic_depot_C10_plus_disposal: "Depot (C=10)",
    };
    tbodyEl.innerHTML = rows.map((r) => `<tr>
      <th>${shortReg[r.regimen_id] || r.regimen_id}</th>
      <td class="mono">${r.dosing_schedule_id}</td>
      <td class="mono">${r.peak_delta_E00.toFixed(2)}</td>
      <td class="mono">${r.pulsed_vs_continuous_peak_delta_E00 >= 0 ? "+" : ""}${r.pulsed_vs_continuous_peak_delta_E00.toFixed(2)}</td>
      <td class="mono">${r.trough_loading_effect_last_cycle.toFixed(3)}</td>
      <td class="mono">${r.recovery_50pct_time_continuous === null ? "censored" : r.recovery_50pct_time_continuous.toFixed(2)}</td>
      <td class="mono">${r.grid_quantization_delta === null ? "n/a" : (r.grid_quantization_delta >= 0 ? "+" : "") + r.grid_quantization_delta.toFixed(2)}</td>
    </tr>`).join("");

    const scheds = ["continuous", "pulsed_dt_1", "pulsed_dt_2", "pulsed_dt_4", "pulsed_dt_6"];
    const xLbls = ["Cont.", "dt=1", "dt=2", "dt=4", "dt=6"];
    const seriesSpec = [
      ["diacetate_plus_disposal", "Diacetate (C=0)", "var(--accent)"],
      ["direct_parent_no_depot_plus_disposal", "Direct (C=0)", "var(--warn)"],
      ["dipivalate_slow_unmask_plus_disposal", "Dipivalate", "var(--compare)"],
      ["cationic_depot_C10_plus_disposal", "Depot (C=10)", "var(--danger)"],
    ];
    const maxY = Math.max(20, ...rows.map((r) => r.peak_delta_E00)) * 1.08;
    const xOf = (idx) => padL + (idx / (scheds.length - 1)) * plotW;
    const yOf = (v) => H - padB - (v / maxY) * plotH;
    const paths = seriesSpec.map(([rid, _lbl, col]) => {
      const pts = scheds.map((sid, i) => {
        const match = rows.find((r) => r.regimen_id === rid && r.dosing_schedule_id === sid);
        return [xOf(i), yOf(match ? match.peak_delta_E00 : 0)];
      });
      const d = pts.map((pt, i) => `${i === 0 ? "M" : "L"}${pt[0].toFixed(1)},${pt[1].toFixed(1)}`).join(" ");
      const dots = pts.map((pt) => `<circle cx="${pt[0].toFixed(1)}" cy="${pt[1].toFixed(1)}" r="3.6" fill="${col}" stroke="var(--bg)" stroke-width="1"/>`).join("");
      return `<path d="${d}" fill="none" stroke="${col}" stroke-width="2.2"/>${dots}`;
    }).join("");
    const legend = seriesSpec.map(([_rid, lbl, col], idx) => `<text x="${padL + idx * 140}" y="16" fill="${col}" font-size="10.2" font-weight="600">&#9632; ${lbl}</text>`).join("");
    const xTicks = xLbls.map((t, i) => `<text x="${xOf(i).toFixed(1)}" y="${H - 18}" fill="var(--muted)" font-size="10.5" text-anchor="middle">${t}</text>`).join("");
    svgEl.innerHTML = `
      <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      <line x1="${padL}" y1="${yOf(5).toFixed(1)}" x2="${W - padR}" y2="${yOf(5).toFixed(1)}" stroke="var(--accent-2)" stroke-dasharray="3 3" opacity="0.6"/>
      ${paths}
      ${legend}
      ${xTicks}
      <text x="${padL - 8}" y="${padT + 6}" fill="var(--muted)" font-size="10" text-anchor="end">${maxY.toFixed(0)}</text>
      <text x="${padL - 8}" y="${H - padB}" fill="var(--muted)" font-size="10" text-anchor="end">0</text>
      <text x="${W / 2}" y="${H - 4}" fill="var(--muted)" font-size="10" text-anchor="middle">Dosing schedule (equal total dose = 6000) &mdash; Y-axis: Peak &Delta;E00</text>
    `;
  } else if (view === "recycling") {
    const rows = S.recycling_q_sweep.filter((r) => r.baseline_id === base);
    const c100q0 = rows.find((r) => r.regimen_id === "cationic_depot_C100_plus_disposal" && r.returned_fraction_q === 0);
    const c100q1 = rows.find((r) => r.regimen_id === "cationic_depot_C100_plus_disposal" && r.returned_fraction_q === 1);
    const c20q0 = rows.find((r) => r.regimen_id === "prodrug_moderate_depot_C20_plus_disposal" && r.returned_fraction_q === 0);
    const c20q1 = rows.find((r) => r.regimen_id === "prodrug_moderate_depot_C20_plus_disposal" && r.returned_fraction_q === 1);
    kpisEl.innerHTML = `
      <div class="kpi"><div class="k-lbl">C=100 Peak &Delta;E00 (q=0 vs q=1)</div><div class="k-val" style="color:var(--danger)">${c100q0.peak_delta_E00.toFixed(2)} vs ${c100q1.peak_delta_E00.toFixed(2)}</div><div class="k-lbl">Self-unloading feedback collapses at q=0</div></div>
      <div class="kpi"><div class="k-lbl">C=100 End &Delta;E00 (q=0 vs q=1)</div><div class="k-val" style="color:var(--warn)">${c100q0.end_delta_E00.toFixed(2)} vs ${c100q1.end_delta_E00.toFixed(2)}</div><div class="k-lbl">&Delta;End = ${fmtSigned(c100q0.delta_end_vs_q1)} (recovery ${fmtRec(c100q0.recovery_50pct_time_continuous, 0)} vs ${fmtRec(c100q1.recovery_50pct_time_continuous, 0)})</div></div>
      <div class="kpi"><div class="k-lbl">Prodrug C=20 End &Delta;E00 (q=0 vs q=1)</div><div class="k-val" style="color:var(--accent)">${c20q0.end_delta_E00.toFixed(2)} vs ${c20q1.end_delta_E00.toFixed(2)}</div><div class="k-lbl">Continuous Rec50: ${fmtRec(c20q0.recovery_50pct_time_continuous, 1)} vs ${fmtRec(c20q1.recovery_50pct_time_continuous, 1)}</div></div>
      <div class="kpi"><div class="k-lbl">C=0 Invariance Control Drift</div><div class="k-val" style="color:var(--accent-2)">${S.max_c0_q_invariance_drift.toExponential(2)}</div><div class="k-lbl">Exact zero q-sensitivity when BM=0</div></div>
    `;

    capEl.textContent = "Carried-drug recycling fraction q (0 = co-cleared with degraded melanin, 1 = 100% returned to free melanosomal pool).";
    theadEl.innerHTML = `<tr><th>Regimen</th><th>C</th><th>q</th><th>Peak &Delta;E00</th><th>End &Delta;E00</th><th>&Delta;End vs q=1</th><th>Cont. Rec50</th><th>Co-Cleared Frac</th></tr>`;
    const shortQ = {
      diacetate_plus_disposal_c0_control: "Diacetate ctrl",
      cationic_depot_C10_plus_disposal: "Cationic C=10",
      prodrug_moderate_depot_C20_plus_disposal: "Prodrug C=20",
      cationic_depot_C100_plus_disposal: "Cationic C=100",
    };
    tbodyEl.innerHTML = rows.map((r) => `<tr>
      <th>${shortQ[r.regimen_id] || r.regimen_id}</th>
      <td class="mono">${r.melanin_capacity.toFixed(0)}</td>
      <td class="mono">${r.returned_fraction_q.toFixed(2)}</td>
      <td class="mono">${r.peak_delta_E00.toFixed(2)}</td>
      <td class="mono">${r.end_delta_E00.toFixed(2)}</td>
      <td class="mono" style="color:${r.delta_end_vs_q1 < -1 ? "var(--accent-2)" : "var(--muted)"}">${r.delta_end_vs_q1 >= 0 ? "+" : ""}${r.delta_end_vs_q1.toFixed(2)}</td>
      <td class="mono">${r.recovery_50pct_time_continuous === null ? "censored" : r.recovery_50pct_time_continuous.toFixed(1)}</td>
      <td class="mono">${r.fraction_dose_cocleared_with_pigment.toFixed(4)}</td>
    </tr>`).join("");

    const qs = [0, 0.25, 0.5, 0.75, 1.0];
    const qSpec = [
      ["diacetate_plus_disposal_c0_control", "Diacetate C=0", "var(--accent)"],
      ["cationic_depot_C10_plus_disposal", "Cationic C=10", "var(--warn)"],
      ["prodrug_moderate_depot_C20_plus_disposal", "Prodrug C=20", "var(--compare)"],
      ["cationic_depot_C100_plus_disposal", "Cationic C=100", "var(--danger)"],
    ];
    const maxY = Math.max(10.5, ...rows.map((r) => r.end_delta_E00)) * 1.1;
    const xOf = (qv) => padL + qv * plotW;
    const yOf = (v) => H - padB - (v / maxY) * plotH;
    const paths = qSpec.map(([rid, _lbl, col]) => {
      const pts = qs.map((qv) => {
        const match = rows.find((r) => r.regimen_id === rid && Math.abs(r.returned_fraction_q - qv) < 1e-6);
        return [xOf(qv), yOf(match ? match.end_delta_E00 : 0)];
      });
      const d = pts.map((pt, i) => `${i === 0 ? "M" : "L"}${pt[0].toFixed(1)},${pt[1].toFixed(1)}`).join(" ");
      const dots = pts.map((pt) => `<circle cx="${pt[0].toFixed(1)}" cy="${pt[1].toFixed(1)}" r="3.8" fill="${col}" stroke="var(--bg)" stroke-width="1"/>`).join("");
      return `<path d="${d}" fill="none" stroke="${col}" stroke-width="2.3"/>${dots}`;
    }).join("");
    const legend = qSpec.map(([_rid, lbl, col], idx) => `<text x="${padL + idx * 140}" y="16" fill="${col}" font-size="10.2" font-weight="600">&#9632; ${lbl}</text>`).join("");
    const xTicks = qs.map((qv) => `<text x="${xOf(qv).toFixed(1)}" y="${H - 18}" fill="var(--muted)" font-size="10.5" text-anchor="middle">${qv.toFixed(2)}</text>`).join("");
    svgEl.innerHTML = `
      <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      ${paths}
      ${legend}
      ${xTicks}
      <text x="${padL - 8}" y="${padT + 6}" fill="var(--muted)" font-size="10" text-anchor="end">${maxY.toFixed(1)}</text>
      <text x="${padL - 8}" y="${H - padB}" fill="var(--muted)" font-size="10" text-anchor="end">0</text>
      <text x="${W / 2}" y="${H - 4}" fill="var(--muted)" font-size="10" text-anchor="middle">Carried-drug recycling fraction q (0=co-cleared, 1=recycled) &mdash; Y-axis: End &Delta;E00</text>
    `;
  } else {
    const rows = S.optical_pathway_stress.filter((r) => r.baseline_id === base && r.scenario_id === scen);
    const prop = rows.find((r) => r.optical_pathway_id === "proportional_fixed_ipe");
    const mc1r = rows.find((r) => r.optical_pathway_id === "mc1r_switch_pheo_enriched_15pct");
    const ipe75 = rows.find((r) => r.optical_pathway_id === "ipe_leakage_75pct");
    const ipeRatio = ipe75.peak_ipe_550nm_transmittance_proxy / prop.peak_ipe_550nm_transmittance_proxy;
    kpisEl.innerHTML = `
      <div class="kpi"><div class="k-lbl">Proportional Peak &Delta;E00</div><div class="k-val" style="color:var(--accent)">${prop.peak_delta_E00.toFixed(2)}</div><div class="k-lbl">L*=${prop.peak_L_star.toFixed(1)}, b*=${fmtSigned(prop.peak_b_star, 1)} (${prop.peak_srgb_hex})</div></div>
      <div class="kpi"><div class="k-lbl">MC1R +15% Pheo Switch</div><div class="k-val" style="color:var(--warn)">${mc1r.peak_delta_E00.toFixed(2)} (${fmtSigned(mc1r.delta_peak_E00_vs_proportional)})</div><div class="k-lbl">&Delta;b* = ${fmtSigned(mc1r.delta_b_star_vs_proportional)} warmer amber (${mc1r.peak_srgb_hex})</div></div>
      <div class="kpi"><div class="k-lbl">75% Posterior IPE Leakage</div><div class="k-val" style="color:var(--danger)">${ipe75.peak_delta_E00.toFixed(2)} (${fmtSigned(ipe75.delta_peak_E00_vs_proportional)})</div><div class="k-lbl">Min M_ipe = ${ipe75.min_M_ipe_ug_per_cm2.toFixed(2)} &mu;g/cm&sup2;</div></div>
      <div class="kpi"><div class="k-lbl">550 nm IPE Transm. Proxy</div><div class="k-val" style="color:var(--danger)">${ipeRatio.toFixed(2)}x</div><div class="k-lbl">${prop.peak_ipe_550nm_transmittance_proxy.toFixed(3)} &rarr; ${ipe75.peak_ipe_550nm_transmittance_proxy.toFixed(3)} (why anterior selectivity matters)</div></div>
    `;

    capEl.textContent = "Decoupled stromal eumelanin/pheomelanin pathways and posterior IPE co-depletion evaluated through untouched pinned OpticsV1Model (Sarna & Swartz 1988).";
    theadEl.innerHTML = `<tr><th>Pathway</th><th>Swatch</th><th>Peak &Delta;E00</th><th>vs Prop.</th><th>Peak L*</th><th>Peak b*</th><th>&Delta;b*</th><th>550nm IPE Proxy</th></tr>`;
    const shortOpt = {
      proportional_fixed_ipe: "Proportional (fixed IPE)",
      eumelanin_selective_pheo_spared: "Pheo spared",
      mc1r_switch_pheo_enriched_15pct: "MC1R switch (+15% pheo)",
      ipe_leakage_25pct: "IPE leakage 25%",
      ipe_leakage_50pct: "IPE leakage 50%",
      ipe_leakage_75pct: "IPE leakage 75%",
    };
    tbodyEl.innerHTML = rows.map((r) => `<tr>
      <th>${shortOpt[r.optical_pathway_id] || r.optical_pathway_id}</th>
      <td class="mono"><span style="display:inline-block;width:13px;height:13px;border-radius:50%;background:${r.peak_srgb_hex};border:1px solid var(--border);vertical-align:middle;margin-right:5px;"></span>${r.peak_srgb_hex}</td>
      <td class="mono">${r.peak_delta_E00.toFixed(2)}</td>
      <td class="mono">${r.delta_peak_E00_vs_proportional >= 0 ? "+" : ""}${r.delta_peak_E00_vs_proportional.toFixed(2)}</td>
      <td class="mono">${r.peak_L_star.toFixed(1)}</td>
      <td class="mono">${r.peak_b_star >= 0 ? "+" : ""}${r.peak_b_star.toFixed(1)}</td>
      <td class="mono">${r.delta_b_star_vs_proportional >= 0 ? "+" : ""}${r.delta_b_star_vs_proportional.toFixed(2)}</td>
      <td class="mono">${r.peak_ipe_550nm_transmittance_proxy.toFixed(4)}</td>
    </tr>`).join("");

    const minB = Math.min(...rows.map((r) => r.peak_b_star)) - 2.0;
    const maxB = Math.max(...rows.map((r) => r.peak_b_star)) + 3.8;
    const minL = Math.min(...rows.map((r) => r.peak_L_star)) - 3.6;
    const maxL = Math.max(...rows.map((r) => r.peak_L_star)) + 3.6;
    const xOf = (bv) => padL + ((bv - minB) / Math.max(1e-6, maxB - minB)) * plotW;
    const yOf = (lv) => H - padB - ((lv - minL) / Math.max(1e-6, maxL - minL)) * plotH;
    const optOffsets = {
      proportional_fixed_ipe: [-36, -50, "start"],
      eumelanin_selective_pheo_spared: [-8, 24, "end"],
      mc1r_switch_pheo_enriched_15pct: [12, 4, "start"],
      ipe_leakage_25pct: [12, 4, "start"],
      ipe_leakage_50pct: [-12, 4, "end"],
      ipe_leakage_75pct: [-12, 4, "end"],
    };
    const pts = rows.map((r) => {
      const cx = xOf(r.peak_b_star);
      const cy = yOf(r.peak_L_star);
      const tag = shortOpt[r.optical_pathway_id] || r.optical_pathway_id;
      let [dx, dy, anc] = optOffsets[r.optical_pathway_id] || [12, 4, "start"];
      if (anc === "start" && cx + dx > W - padR - 135) {
        dx = -12;
        anc = "end";
      } else if (anc === "end" && cx + dx < padL + 85) {
        dx = 12;
        anc = "start";
      }
      const tx = Math.max(padL + 4, Math.min(W - padR - 4, cx + dx));
      const ty = Math.max(padT + 10, Math.min(H - padB - 6, cy + dy));
      return `
        <line x1="${cx.toFixed(1)}" y1="${cy.toFixed(1)}" x2="${tx.toFixed(1)}" y2="${(ty - 3).toFixed(1)}" stroke="var(--muted)" stroke-width="0.8" opacity="0.55"/>
        <circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="7.5" fill="${r.peak_srgb_hex}" stroke="var(--text)" stroke-width="1.5"><title>${tag}: L*=${r.peak_L_star.toFixed(1)}, b*=${r.peak_b_star.toFixed(1)}, ΔE00=${r.peak_delta_E00.toFixed(2)}</title></circle>
        <text x="${tx.toFixed(1)}" y="${ty.toFixed(1)}" fill="var(--text)" font-size="9.8" text-anchor="${anc}">${tag}</text>
      `;
    }).join("");
    svgEl.innerHTML = `
      <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="var(--chart-axis)"/>
      ${pts}
      <text x="${padL}" y="${H - 18}" fill="var(--muted)" font-size="10">${minB.toFixed(1)}</text>
      <text x="${W - padR}" y="${H - 18}" fill="var(--muted)" font-size="10" text-anchor="end">${maxB.toFixed(1)}</text>
      <text x="${padL - 8}" y="${padT + 6}" fill="var(--muted)" font-size="10" text-anchor="end">${maxL.toFixed(0)}</text>
      <text x="${padL - 8}" y="${H - padB}" fill="var(--muted)" font-size="10" text-anchor="end">${minL.toFixed(0)}</text>
      <text x="${W / 2}" y="${H - 4}" fill="var(--muted)" font-size="10" text-anchor="middle">Peak CIELAB b* (higher = warmer/amber) vs Peak L* (dots colored by simulated D65 sRGB)</text>
    `;
  }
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
  lastFilteredGSE = rows;
  document.getElementById("gse-count").textContent = `${rows.length} / ${DATA.gse_genes.length} genes shown`;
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
  lastFilteredChem = rows;
  document.getElementById("chem-count").textContent = `${rows.length} / ${DATA.compounds.length} compounds shown`;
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
  `).join("") || `<tr><td colspan="10" style="color:var(--muted)">No matching compounds for current filter.</td></tr>`;

  // Mini scatter cLogP vs TPSA
  const W = 360, H = 270, pL = 38, pR = 14, pT = 16, pB = 30;
  const xOf = (c) => pL + ((Math.max(1, Math.min(7.5, c)) - 1) / 6.5) * (W - pL - pR);
  const yOf = (t) => H - pB - ((Math.max(30, Math.min(140, t)) - 30) / 110) * (H - pT - pB);
  const bx = xOf(2.0), bw = xOf(4.3) - bx, by = yOf(115), bh = yOf(65) - by;
  const pts = rows.map((r) => {
    const col = r.g0b_pass ? "var(--accent-2)" : r.parent === "ophthalmic_benchmark" ? "var(--accent)" : r.basic_n > 0 ? "var(--warn)" : "var(--muted)";
    return `<circle cx="${xOf(r.clogp).toFixed(1)}" cy="${yOf(r.tpsa).toFixed(1)}" r="${r.g0b_pass ? 4.5 : 3.5}" fill="${col}" stroke="var(--bg)" stroke-width="1"><title>${r.id}: cLogP=${r.clogp}, TPSA=${r.tpsa}</title></circle>`;
  }).join("");
  document.getElementById("chem-svg").innerHTML = `
    <rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${bw.toFixed(1)}" height="${bh.toFixed(1)}" fill="var(--accent-2)" opacity="0.14" stroke="var(--accent-2)" stroke-dasharray="3 3"/>
    <line x1="${pL}" y1="${H - pB}" x2="${W - pR}" y2="${H - pB}" stroke="var(--chart-axis)"/>
    <line x1="${pL}" y1="${pT}" x2="${pL}" y2="${H - pB}" stroke="var(--chart-axis)"/>
    ${pts}
    <text x="${W / 2}" y="${H - 7}" fill="var(--muted)" font-size="10" text-anchor="middle">cLogP (1 to 7.5)</text>
    <text x="${pL - 6}" y="${pT + 6}" fill="var(--muted)" font-size="9.5" text-anchor="end">140</text>
    <text x="${pL - 6}" y="${H - pB}" fill="var(--muted)" font-size="9.5" text-anchor="end">30</text>
  `;
}

function renderHERC2() {
  const s = DATA.herc2.local_seq_pm20;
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
  let rowCount = 0;

  if (mode === "abe") {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>PAM Class</th><th>Target Pos</th><th>ABE8e Byst. A</th><th>Y149V Byst. A</th><th>Clean Y149V?</th></tr>`;
    const rows = DATA.herc2.abe.filter((r) => pamF === "all" || r.pam_class === pamF);
    rowCount = rows.length;
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td class="mono">${r.pam_class}</td><td class="mono">${r.target_pos_1based}</td>
      <td class="mono">${r.bystander_A_positions_abe8e}</td><td class="mono">${r.bystander_A_positions_y149v}</td>
      <td>${r.clean_intended_only_y149v === "True" ? '<span class="badge warn">Clean (SpRY-NYN)</span>' : '<span class="badge danger">Bystander/Out</span>'}</td>
    </tr>`).join("") || `<tr><td colspan="8" style="color:var(--muted)">0 guides for PAM class ${pamF} (0 canonical SpCas9-NGG PAMs exist at rs12913832).</td></tr>`;
  } else if (mode === "cbe") {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>PAM Class</th><th>Target Pos</th><th>BE4max Byst. C</th><th>YE1 Byst. C</th><th>Clean YE1?</th></tr>`;
    const rows = DATA.herc2.cbe.filter((r) => pamF === "all" || r.pam_class === pamF);
    rowCount = rows.length;
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td class="mono">${r.pam_class}</td><td class="mono">${r.target_pos_1based}</td>
      <td class="mono">${r.bystander_C_positions_be4max}</td><td class="mono">${r.bystander_C_positions_ye1}</td>
      <td>${r.clean_intended_only_ye1 === "True" ? '<span class="badge ok">Clean</span>' : '<span class="badge">Bystander/Out</span>'}</td>
    </tr>`).join("") || `<tr><td colspan="8" style="color:var(--muted)">0 guides for PAM class ${pamF}.</td></tr>`;
  } else {
    thead.innerHTML = `<tr><th>Guide ID</th><th>Strand</th><th>Offset (bp)</th><th>Spacer (5'&rarr;3')</th><th>PAM</th><th>Allele-Invariant?</th><th>GC%</th></tr>`;
    const rows = DATA.herc2.crispri_ngg.filter((r) => pamF === "all" || r.pam_class === pamF);
    rowCount = rows.length;
    tbody.innerHTML = rows.map((r) => `<tr>
      <th>${r.guide_id}</th><td class="mono">${r.strand}</td><td class="mono">${r.center_offset_from_rs12913832_bp}</td>
      <td class="mono">${r.spacer_5to3}</td><td class="mono">${r.pam_5to3}</td>
      <td>${r.overlaps_rs12913832_allele_sensitive === "False" ? '<span class="badge ok">Allele-invariant</span>' : '<span class="badge warn">Overlaps SNP</span>'}</td>
      <td class="mono">${(parseFloat(r.gc_fraction) * 100).toFixed(0)}%</td>
    </tr>`).join("") || `<tr><td colspan="7" style="color:var(--muted)">0 CRISPRi guides for PAM filter ${pamF}.</td></tr>`;
  }
  document.getElementById("herc2-count").textContent = `${rowCount} candidate guide(s)`;
}

function renderChemReconcile() {
  const R = DATA.chemistry_reconciliation;
  document.getElementById("chem-reconcile-count").textContent =
    `${R.changed_metric_count} shifted metrics · ${R.reference_count} refs · ${R.library_structure_count}+${R.followup_structure_count} structures`;
  document.getElementById("chem-reconcile-tbody").innerHTML = R.changed.map((r) => `
    <tr>
      <td class="mono" style="color:var(--muted)">${r.panel}</td>
      <th>${r.id}</th>
      <td class="mono">${r.metric}</td>
      <td class="mono" style="color:var(--muted)">${r.archived_value}</td>
      <td class="mono">${r.recomputed_value}</td>
      <td class="mono" style="color:var(--warn)">${r.delta}</td>
    </tr>
  `).join("") || `<tr><td colspan="6" style="color:var(--muted)">No shifted metrics.</td></tr>`;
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
    if (state.compare !== "none") parts.push(`overlaid against receipted archetype ${state.compare}`);
    if (state.fperm !== DEFAULTS.fperm) parts.push(`with corneal uptake fraction ${state.fperm.toFixed(3)}`);
    if (state.direct) parts.push("using direct active drug (100% unmasked)");
    else if (state.khyd !== DEFAULTS.khyd) parts.push(`esterase unmasking ratio k_hyd/k_aq = ${state.khyd.toFixed(2)}`);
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
  state.tab = VALID_TABS.has(panelId) ? panelId : DEFAULTS.tab;
  const tabs = [...document.querySelectorAll('[role="tab"]')];
  for (const t of tabs) {
    const active = t.dataset.panel === state.tab;
    t.setAttribute("aria-selected", active ? "true" : "false");
    t.tabIndex = active ? 0 : -1;
    const panel = document.getElementById(t.dataset.panel);
    panel.hidden = !active;
    if (active && moveFocus) t.focus();
  }
  writeHashFromState();
  updatePrompt();
}

function syncControlsFromState() {
  document.getElementById("pk-baseline").value = state.baseline;
  document.getElementById("pk-compare").value = state.compare;
  document.getElementById("pk-fperm").value = state.fperm;
  document.getElementById("val-fperm").textContent = state.fperm.toFixed(3);
  document.getElementById("pk-khyd").value = state.khyd;
  document.getElementById("pk-khyd").disabled = state.direct;
  document.getElementById("val-khyd").textContent = state.direct ? "N/A (direct)" : state.khyd.toFixed(2);
  document.getElementById("pk-direct").checked = state.direct;
  document.getElementById("pk-cap").value = state.cap;
  document.getElementById("val-cap").textContent = String(state.cap);
  document.getElementById("pk-disp").value = state.disp;
  document.getElementById("val-disp").textContent = `${state.disp.toFixed(1)}x`;
  document.getElementById("pk-pers").value = state.pers;
  document.getElementById("val-pers").textContent = `${state.pers}%`;
  document.getElementById("pk-load").value = state.load;
  document.getElementById("val-load").textContent = String(state.load);
  document.getElementById("unc-baseline").value = state.uncBaseline;
  document.getElementById("unc-regimen").value = state.uncRegimen;
  document.getElementById("unc-sort").value = state.uncSort;
  document.getElementById("stress-view").value = state.stressView;
  document.getElementById("stress-baseline").value = state.stressBaseline;
  document.getElementById("stress-scenario").value = state.stressScenario;
  document.getElementById("gse-group").value = state.gseGroup;
  document.getElementById("gse-search").value = state.gseSearch;
  document.getElementById("gse-low-vasc").checked = state.gseLowVasc;
  document.getElementById("chem-parent").value = state.chemParent;
  document.getElementById("chem-pass-only").checked = state.chemPassOnly;
  document.getElementById("herc2-mode").value = state.herc2Mode;
  document.getElementById("herc2-pam").value = state.herc2Pam;
}

function updateAll() {
  applyTheme(state.theme);
  syncControlsFromState();
  renderPKOptics();
  renderUncertainty();
  renderStructuralStress();
  renderGSE();
  renderChem();
  renderChemReconcile();
  renderHERC2();
  renderStruct();
  selectTab(state.tab);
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

// Theme toggle
document.getElementById("theme-toggle").addEventListener("click", () => {
  applyTheme(state.theme === "dark" ? "light" : "dark");
  writeHashFromState();
});

// Wire presets
document.querySelectorAll(".preset-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    const pid = btn.dataset.preset;
    const savedTheme = state.theme;
    Object.assign(state, DEFAULTS, PRESETS[pid], { preset: pid, theme: savedTheme });
    document.querySelectorAll(".preset-btn").forEach((b) => b.classList.toggle("active", b === btn));
    updateAll();
  });
});

document.getElementById("reset-btn").addEventListener("click", () => {
  const savedTheme = state.theme;
  Object.assign(state, DEFAULTS, { theme: savedTheme });
  document.querySelectorAll(".preset-btn").forEach((b) => b.classList.toggle("active", b.dataset.preset === DEFAULTS.preset));
  updateAll();
});

document.getElementById("copy-link-btn").addEventListener("click", async () => {
  writeHashFromState();
  const b = document.getElementById("copy-link-btn");
  const target = window.location.href;
  try {
    await navigator.clipboard.writeText(target);
    b.textContent = "Hash Copied!";
    setTimeout(() => { b.textContent = "Copy State Hash"; }, 1400);
  } catch {
    b.textContent = "Hash Ready";
    setTimeout(() => { b.textContent = "Copy State Hash"; }, 1400);
  }
});

// Zero-backend client-side exports
document.getElementById("export-pk-json").addEventListener("click", () => {
  if (!lastPKSnapshot) return;
  downloadBlob(
    `iris-pk-optics-${state.baseline}.json`,
    "application/json;charset=utf-8",
    JSON.stringify(lastPKSnapshot, null, 2) + "\\n"
  );
});

document.getElementById("export-gse-csv").addEventListener("click", () => {
  const header = ["gene", "group", "strict_anterior", "Uveal_Melanocyte", "Iris_PPE", "Iris_APE", "Iris_Fibro", "Vasc_Endo", "Ant_to_PPE_ratio"];
  const lines = [header.join(",")];
  for (const r of lastFilteredGSE) {
    const ratio = (r.Uveal_Melanocyte / Math.max(r.Iris_PPE, 0.1)).toFixed(2);
    lines.push([r.gene, r.group, r.strict_anterior, r.Uveal_Melanocyte, r.Iris_PPE, r.Iris_APE, r.Iris_Fibro, r.Vasc_Endo, ratio].map(csvCell).join(","));
  }
  downloadBlob("gse199013-filtered.csv", "text/csv;charset=utf-8", lines.join("\\n") + "\\n");
});

document.getElementById("export-chem-csv").addEventListener("click", () => {
  const header = ["id", "parent", "class", "mw", "clogp", "tpsa", "hbd", "free_phenolic_oh", "basic_amines", "pains_alerts", "ophthalmic_envelope_dist", "g0b_pass"];
  const lines = [header.join(",")];
  for (const r of lastFilteredChem) {
    lines.push([r.id, r.parent, r.cls, r.mw, r.clogp, r.tpsa, r.hbd, r.free_oh, r.basic_n, r.pains, r.env_dist, r.g0b_pass].map(csvCell).join(","));
  }
  downloadBlob("iris-prodrug-library-filtered.csv", "text/csv;charset=utf-8", lines.join("\\n") + "\\n");
});

document.getElementById("export-uncertainty-csv").addEventListener("click", () => {
  const U = DATA.uncertainty;
  if (!U) return;
  const qRow = U.regime_quantiles.find(
    (q) => q.baseline_id === state.uncBaseline && q.regimen_id === state.uncRegimen
  );
  const prccRows = U.sensitivity_prcc.filter(
    (r) => r.baseline_id === state.uncBaseline && r.regimen_id === state.uncRegimen
  );
  const header = [
    "record_type", "baseline_id", "regimen_id", "metric_or_parameter", "output_metric",
    "p5", "p25", "p50", "p75", "p95", "evaluable_count", "censored_fraction",
    "clear_shift_fraction", "spearman_rho", "prcc", "abs_prcc", "status", "note", "interpretation_scope"
  ];
  const lines = [header.join(",")];
  const scope = "Synthetic prior LHS sensitivity only - not clinical confidence intervals.";
  if (qRow) {
    for (const [mName, band] of Object.entries(qRow.metrics)) {
      lines.push([
        "quantile", qRow.baseline_id, qRow.regimen_id, mName, mName,
        band.p5 ?? "", band.p25 ?? "", band.p50 ?? "", band.p75 ?? "", band.p95 ?? "",
        mName === "recovery_50pct_time" ? qRow.recovery_50pct_evaluable_count : qRow.sample_count,
        mName === "recovery_50pct_time" ? qRow.recovery_50pct_censored_fraction : 0,
        mName === "peak_delta_E00" ? qRow.fraction_reaching_clear_shift : "",
        "", "", "", "ok", "", scope
      ].map(csvCell).join(","));
    }
  }
  for (const r of prccRows) {
    lines.push([
      "prcc", r.baseline_id, r.regimen_id, r.parameter, r.output_metric,
      "", "", "", "", "", "", "", "",
      r.spearman_rho ?? "", r.prcc ?? "", r.abs_prcc ?? "", r.status, r.note, scope
    ].map(csvCell).join(","));
  }
  downloadBlob(
    `iris-uncertainty-${state.uncBaseline}-${state.uncRegimen}.csv`,
    "text/csv;charset=utf-8",
    lines.join("\\n") + "\\n"
  );
});

document.getElementById("export-stress-csv").addEventListener("click", () => {
  const S = DATA.structural_stress;
  if (!S) return;
  const view = state.stressView;
  const base = state.stressBaseline;
  let rows = [];
  if (view === "pulsed") {
    rows = S.pulsed_dosing_sweep.filter((r) => r.baseline_id === base);
  } else if (view === "recycling") {
    rows = S.recycling_q_sweep.filter((r) => r.baseline_id === base);
  } else {
    rows = S.optical_pathway_stress.filter((r) => r.baseline_id === base && r.scenario_id === state.stressScenario);
  }
  if (!rows.length) return;
  const header = Object.keys(rows[0]);
  const lines = [header.join(",")];
  for (const r of rows) {
    lines.push(header.map((k) => csvCell(r[k] === null ? "" : r[k])).join(","));
  }
  const suffix = view === "optical" ? `${view}-${base}-${state.stressScenario}` : `${view}-${base}`;
  downloadBlob(
    `iris-wave6-stress-${suffix}.csv`,
    "text/csv;charset=utf-8",
    lines.join("\\n") + "\\n"
  );
});

// Wire live controls
document.getElementById("pk-baseline").addEventListener("change", (e) => { state.baseline = e.target.value; renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-compare").addEventListener("change", (e) => { state.compare = e.target.value; renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-fperm").addEventListener("input", (e) => { state.fperm = parseFloat(e.target.value); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-khyd").addEventListener("input", (e) => { state.khyd = parseFloat(e.target.value); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-direct").addEventListener("change", (e) => { state.direct = e.target.checked; syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-cap").addEventListener("input", (e) => { state.cap = parseInt(e.target.value, 10); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-disp").addEventListener("input", (e) => { state.disp = parseFloat(e.target.value); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-pers").addEventListener("input", (e) => { state.pers = parseInt(e.target.value, 10); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("pk-load").addEventListener("input", (e) => { state.load = parseInt(e.target.value, 10); syncControlsFromState(); renderPKOptics(); writeHashFromState(); updatePrompt(); });
document.getElementById("unc-baseline").addEventListener("change", (e) => { state.uncBaseline = e.target.value; renderUncertainty(); writeHashFromState(); });
document.getElementById("unc-regimen").addEventListener("change", (e) => { state.uncRegimen = e.target.value; renderUncertainty(); writeHashFromState(); });
document.getElementById("unc-sort").addEventListener("change", (e) => { state.uncSort = e.target.value; renderUncertainty(); writeHashFromState(); });
document.getElementById("stress-view").addEventListener("change", (e) => { state.stressView = e.target.value; renderStructuralStress(); writeHashFromState(); });
document.getElementById("stress-baseline").addEventListener("change", (e) => { state.stressBaseline = e.target.value; renderStructuralStress(); writeHashFromState(); });
document.getElementById("stress-scenario").addEventListener("change", (e) => { state.stressScenario = e.target.value; renderStructuralStress(); writeHashFromState(); });
document.getElementById("gse-group").addEventListener("change", (e) => { state.gseGroup = e.target.value; renderGSE(); writeHashFromState(); updatePrompt(); });
document.getElementById("gse-search").addEventListener("input", (e) => { state.gseSearch = e.target.value; renderGSE(); writeHashFromState(); updatePrompt(); });
document.getElementById("gse-low-vasc").addEventListener("change", (e) => { state.gseLowVasc = e.target.checked; renderGSE(); writeHashFromState(); updatePrompt(); });
document.getElementById("chem-parent").addEventListener("change", (e) => { state.chemParent = e.target.value; renderChem(); writeHashFromState(); updatePrompt(); });
document.getElementById("chem-pass-only").addEventListener("change", (e) => { state.chemPassOnly = e.target.checked; renderChem(); writeHashFromState(); updatePrompt(); });
document.getElementById("herc2-mode").addEventListener("change", (e) => { state.herc2Mode = e.target.value; renderHERC2(); writeHashFromState(); updatePrompt(); });
document.getElementById("herc2-pam").addEventListener("change", (e) => { state.herc2Pam = e.target.value; renderHERC2(); writeHashFromState(); updatePrompt(); });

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

window.addEventListener("hashchange", () => {
  Object.assign(state, DEFAULTS);
  loadStateFromHash();
  updateAll();
});

loadStateFromHash();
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
        "trajectory_curve_count": len(payload["coupled_trajectories"]),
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
