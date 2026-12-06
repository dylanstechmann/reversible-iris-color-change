"""Genome-wide GSE199013 anterior-stroma selectivity & ocular esterase/endothelin scan.

Reuses the cached 57,422-nucleus x 59,413-gene adult human iris atlas (GSE199013 /
CZI CellxGene 9a281de7-cee5-4e80-8584-1929f46f152f) to quantify:
  1. Ocular prodrug esterases/hydrolases (CES1, CES2, CES3, AADAC, BCHE, ACHE,
     ESD, PON1, PON2, FAAH), the complete endothelin axis (EDNRB, EDNRA, EDN1/2/3,
     ECE1/2), and HERC2/OCA2 co-detection across all 9 author cell types.
  2. Unbiased genome-wide scan across all 59,413 genes ranking anterior stromal
     Uveal_Melanocyte enrichment vs posterior Iris_PPE/Iris_APE and non-melanocyte
     compartments (explicitly checking whether candidates avoid EDNRB's Vasc_Endo
     vascular overlap).

Strictly additive; verifies exact 36/36 raw-count anchor reproducibility against
the untouched pinned `analysis/iris-atlas-run-2026-10-17/target_detection.csv`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import scipy.sparse as sp

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_H5AD = Path("/workspace/regen-workbench/data/iris-pigment-2026-10-17/human-iris.h5ad")
PINNED_ANCHOR_CSV = Path(__file__).resolve().parent / "iris-atlas-run-2026-10-17" / "target_detection.csv"
DEFAULT_OUT = Path(__file__).resolve().parent / "iris-anterior-selectivity-2026-12-06"

ANCHOR_GENES = ("TYR", "OCA2", "MITF", "MLANA")
TARGETED_PANEL = [
    ("CES1", "esterase_hydrolase"),
    ("CES2", "esterase_hydrolase"),
    ("CES3", "esterase_hydrolase"),
    ("AADAC", "esterase_hydrolase"),
    ("BCHE", "esterase_hydrolase"),
    ("ACHE", "esterase_hydrolase"),
    ("ESD", "esterase_hydrolase"),
    ("PON1", "esterase_hydrolase"),
    ("PON2", "esterase_hydrolase"),
    ("FAAH", "esterase_hydrolase"),
    ("EDNRB", "endothelin_axis"),
    ("EDNRA", "endothelin_axis"),
    ("EDN1", "endothelin_axis"),
    ("EDN2", "endothelin_axis"),
    ("EDN3", "endothelin_axis"),
    ("ECE1", "endothelin_axis"),
    ("ECE2", "endothelin_axis"),
    ("HERC2", "enhancer_locus"),
    ("OCA2", "pigment_anchor"),
    ("TYR", "pigment_anchor"),
]

CELL_TYPE_ORDER = [
    "Uveal_Melanocyte",
    "Iris_PPE",
    "Iris_Fibro",
    "Iris_APE",
    "Iris_Sphincter",
    "Schwann",
    "Macrophage",
    "Lymphocyte",
    "Vasc_Endo",
]


def digest_stream(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def aggregate_by_cell_type(
    adata,
    cell_types: np.ndarray,
    unique_cts: list[str],
    chunk_size: int = 5000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Chunked sparse aggregation returning (det_counts, sum_expr, n_cells_per_ct)."""
    n_obs, n_vars = adata.shape
    ct_to_idx = {ct: i for i, ct in enumerate(unique_cts)}
    ct_codes = np.array([ct_to_idx[c] for c in cell_types], dtype=np.int32)
    n_ct = len(unique_cts)
    n_cells = np.bincount(ct_codes, minlength=n_ct).astype(np.int64)

    det_counts = np.zeros((n_ct, n_vars), dtype=np.int64)
    sum_expr = np.zeros((n_ct, n_vars), dtype=np.float64)

    for start in range(0, n_obs, chunk_size):
        end = min(start + chunk_size, n_obs)
        X = adata.X[start:end]
        if not sp.issparse(X):
            X = sp.csr_matrix(X)
        else:
            X = X.tocsr()
        sub_codes = ct_codes[start:end]
        # Indicator matrix (n_ct x chunk_len)
        rows = sub_codes
        cols = np.arange(end - start, dtype=np.int32)
        G = sp.csr_matrix(
            (np.ones(end - start, dtype=np.float64), (rows, cols)),
            shape=(n_ct, end - start),
        )
        # Sum expression
        sum_expr += (G @ X).toarray()
        # Detection counts (> 0)
        X_bin = X.copy()
        X_bin.data = (X_bin.data > 0).astype(np.float64)
        det_counts += np.rint((G @ X_bin).toarray()).astype(np.int64)

    return det_counts, sum_expr, n_cells


def verify_pinned_anchors(
    det_counts: np.ndarray,
    unique_cts: list[str],
    gene_to_col: dict[str, int],
    anchor_csv: Path,
) -> dict[str, Any]:
    if not anchor_csv.is_file():
        return {"verified": False, "reason": "anchor_csv_missing"}
    ct_idx = {ct: i for i, ct in enumerate(unique_cts)}
    checked = 0
    mismatches = []
    with anchor_csv.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row.get("aggregation", "cell_type") != "cell_type":
                continue
            gene = row["gene"]
            ct = row["author_cell_type"]
            if gene not in ANCHOR_GENES or ct not in ct_idx:
                continue
            expected = int(row["n_detected"])
            observed = int(det_counts[ct_idx[ct], gene_to_col[gene]])
            checked += 1
            if observed != expected:
                mismatches.append({"cell_type": ct, "gene": gene, "expected": expected, "observed": observed})
    if mismatches:
        raise ValueError(f"Anchor mismatch against {anchor_csv}: {mismatches[:5]}")
    return {"verified": checked == 36, "pairs_checked": checked, "mismatches": 0}


def compute_codetection(
    adata,
    cell_types: np.ndarray,
    gene_to_col: dict[str, int],
    pairs: list[tuple[str, str]],
) -> list[dict[str, Any]]:
    needed = sorted({g for pair in pairs for g in pair if g in gene_to_col})
    col_indices = [gene_to_col[g] for g in needed]
    sub = adata.X[:, col_indices]
    if sp.issparse(sub):
        sub = sub.toarray()
    pos = sub > 0
    local_idx = {g: i for i, g in enumerate(needed)}

    rows: list[dict[str, Any]] = []
    for ct in ("Uveal_Melanocyte", "Iris_PPE", "Iris_APE", "Iris_Fibro", "Vasc_Endo"):
        mask = cell_types == ct
        n_ct = int(np.sum(mask))
        for g1, g2 in pairs:
            if g1 not in local_idx or g2 not in local_idx:
                continue
            p1 = pos[mask, local_idx[g1]]
            p2 = pos[mask, local_idx[g2]]
            n1 = int(np.sum(p1))
            n_both = int(np.sum(p1 & p2))
            rows.append(
                {
                    "author_cell_type": ct,
                    "nuclei": n_ct,
                    "anchor_gene": g1,
                    "partner_gene": g2,
                    "anchor_detected": n1,
                    "codetected_nuclei": n_both,
                    "pct_of_cell_type": round(100.0 * n_both / max(1, n_ct), 3),
                    "pct_of_anchor_positive": round(100.0 * n_both / max(1, n1), 3) if n1 else 0.0,
                }
            )
    return rows


def rank_anterior_markers(
    det_pct: np.ndarray,
    mean_expr: np.ndarray,
    gene_names: list[str],
    gene_biotypes: list[str],
    unique_cts: list[str],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    ct_idx = {ct: i for i, ct in enumerate(unique_cts)}
    i_um = ct_idx["Uveal_Melanocyte"]
    i_ppe = ct_idx["Iris_PPE"]
    i_ape = ct_idx["Iris_APE"]
    i_fib = ct_idx["Iris_Fibro"]
    i_sph = ct_idx["Iris_Sphincter"]
    i_ve = ct_idx["Vasc_Endo"]
    non_mel_idxs = [ct_idx[c] for c in unique_cts if c not in {"Uveal_Melanocyte", "Iris_PPE", "Iris_APE"}]

    all_candidate_rows: list[dict[str, Any]] = []
    for j, gname in enumerate(gene_names):
        um = float(det_pct[i_um, j])
        if um < 20.0:
            continue
        ppe = float(det_pct[i_ppe, j])
        ape = float(det_pct[i_ape, j])
        fib = float(det_pct[i_fib, j])
        sph = float(det_pct[i_sph, j])
        ve = float(det_pct[i_ve, j])
        post_max = max(ppe, ape)
        non_mel_max = float(max(det_pct[k, j] for k in non_mel_idxs))
        non_mel_max_ct = unique_cts[max(non_mel_idxs, key=lambda k: det_pct[k, j])]
        other_max = max(post_max, non_mel_max)
        avp_ratio = um / max(post_max, 0.5)
        all_ratio = um / max(other_max, 0.5)

        all_candidate_rows.append(
            {
                "gene": gname,
                "biotype": gene_biotypes[j],
                "uveal_mel_det_pct": round(um, 2),
                "uveal_mel_mean_expr": round(float(mean_expr[i_um, j]), 4),
                "iris_ppe_det_pct": round(ppe, 2),
                "iris_ape_det_pct": round(ape, 2),
                "iris_fibro_det_pct": round(fib, 2),
                "iris_sphincter_det_pct": round(sph, 2),
                "vasc_endo_det_pct": round(ve, 2),
                "posterior_max_det_pct": round(post_max, 2),
                "non_mel_max_det_pct": round(non_mel_max, 2),
                "non_mel_max_cell_type": non_mel_max_ct,
                "anterior_vs_posterior_ratio": round(avp_ratio, 2),
                "anterior_vs_all_other_ratio": round(all_ratio, 2),
                "avoids_vasc_endo_lt_10pct": ve < 10.0,
            }
        )

    top_avp = sorted(
        [r for r in all_candidate_rows if r["uveal_mel_det_pct"] >= 25.0 and r["posterior_max_det_pct"] <= 15.0],
        key=lambda r: (-r["anterior_vs_posterior_ratio"], -r["uveal_mel_det_pct"]),
    )[:50]

    top_strict = sorted(
        [
            r
            for r in all_candidate_rows
            if r["uveal_mel_det_pct"] >= 25.0
            and r["posterior_max_det_pct"] <= 10.0
            and r["non_mel_max_det_pct"] <= 15.0
        ],
        key=lambda r: (-r["anterior_vs_all_other_ratio"], -r["uveal_mel_det_pct"]),
    )[:30]

    return all_candidate_rows, top_avp, top_strict


def make_plot(
    det_pct: np.ndarray,
    unique_cts: list[str],
    gene_to_col: dict[str, int],
    all_candidates: list[dict[str, Any]],
    top_strict: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.4, "svg.hashsalt": "iris-anterior-selectivity-2026-12-06"})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 6.4), gridspec_kw={"width_ratios": [1.18, 1.0]}, layout="constrained")

    # Panel A: Heatmap of targeted esterase + endothelin + HERC2/OCA2/TYR panel
    panel_genes = [g for g, _ in TARGETED_PANEL if g in gene_to_col]
    mat = np.array([[det_pct[i, gene_to_col[g]] for g in panel_genes] for i in range(len(unique_cts))])
    im = ax1.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    for i in range(len(unique_cts)):
        for j in range(len(panel_genes)):
            v = mat[i, j]
            if v >= 1.0:
                ax1.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.6, color="white" if v > 55 else "black")
    ax1.set_xticks(range(len(panel_genes)))
    ax1.set_xticklabels(panel_genes, rotation=55, ha="right")
    ax1.set_yticks(range(len(unique_cts)))
    ax1.set_yticklabels(unique_cts)
    ax1.set_title("A. Ocular esterases, endothelin cascade & HERC2/OCA2 (% detected)")
    fig.colorbar(im, ax=ax1, fraction=0.04, pad=0.02, label="% nuclei (>0 UMI)")

    # Panel B: Genome-wide anterior-stroma selectivity scatter
    xs = [max(r["posterior_max_det_pct"], r["non_mel_max_det_pct"]) for r in all_candidates]
    ys = [r["uveal_mel_det_pct"] for r in all_candidates]
    ax2.scatter(xs, ys, s=8, alpha=0.22, color="#6c757d", label=f"Genes >=20% Uveal_Mel (n={len(all_candidates)})")

    strict_names = {r["gene"] for r in top_strict[:12]}
    sx = [max(r["posterior_max_det_pct"], r["non_mel_max_det_pct"]) for r in top_strict]
    sy = [r["uveal_mel_det_pct"] for r in top_strict]
    ax2.scatter(sx, sy, s=28, color="#1b9e77", edgecolor="black", lw=0.5, label=f"Strict anterior-selective (n={len(top_strict)})", zorder=4)

    highlight = {"EDNRB": "#d95f02", "TYR": "#386cb0", "OCA2": "#7570b3", "HERC2": "#e7298a"}
    by_gene = {r["gene"]: r for r in all_candidates}
    for g, col in highlight.items():
        if g in by_gene:
            r = by_gene[g]
            x = max(r["posterior_max_det_pct"], r["non_mel_max_det_pct"])
            y = r["uveal_mel_det_pct"]
            ax2.scatter([x], [y], s=55, color=col, edgecolor="black", lw=0.8, zorder=6)
            ax2.annotate(g, (x, y), xytext=(5, 4), textcoords="offset points", fontsize=8.0, weight="bold", color=col)

    for r in top_strict[:8]:
        if r["gene"] in highlight:
            continue
        x = max(r["posterior_max_det_pct"], r["non_mel_max_det_pct"])
        y = r["uveal_mel_det_pct"]
        ax2.annotate(r["gene"], (x, y), xytext=(4, 2), textcoords="offset points", fontsize=7.2, color="#0b5d44")

    ax2.axvline(15.0, color="#1b9e77", ls="--", lw=0.9, alpha=0.7)
    ax2.axhline(25.0, color="#1b9e77", ls="--", lw=0.9, alpha=0.7)
    ax2.set_xlabel("Max detection in ANY other iris cell type (%)")
    ax2.set_ylabel("Anterior stromal Uveal_Melanocyte detection (%)")
    ax2.set_title("B. Genome-wide scan (59,413 genes): strict anterior-stroma selectivity")
    ax2.set_xlim(-2, 102)
    ax2.set_ylim(18, 102)
    ax2.legend(fontsize=7.5, loc="lower right")
    ax2.grid(alpha=0.22)

    fig.suptitle(
        "GSE199013 (57,422 Adult Human Iris Nuclei): Ocular Esterases & Unbiased Anterior-Stroma Selectivity Scan\n"
        "Postmortem nuclear UMI detection only — does not establish protein abundance, enzyme kinetics, or in-vivo pharmacology",
        fontsize=10.8,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(
    n_nuclei: int,
    n_genes: int,
    h5ad_sha: str,
    anchor_check: dict[str, Any],
    panel_rows: list[dict[str, Any]],
    codet_rows: list[dict[str, Any]],
    top_avp: list[dict[str, Any]],
    top_strict: list[dict[str, Any]],
) -> str:
    by_g_ct = {(r["gene"], r["author_cell_type"]): r for r in panel_rows}

    def pct(g: str, ct: str) -> str:
        r = by_g_ct.get((g, ct))
        return "n/a" if not r else f"{r['detected_pct']:.2f}%"

    lines = [
        "# GSE199013 Ocular Esterase, Endothelin & Genome-Wide Anterior-Stroma Selectivity Scan (2026-12-06)",
        "",
        f"*Generated 2026-12-06 from cached adult human iris snRNA-seq atlas (`GSE199013`, {n_nuclei:,} primary nuclei x {n_genes:,} genes, SHA-256 `{h5ad_sha[:16]}...`). Personal hobby and learning project; AI-run reanalysis pending owner and scientific review. Exact raw-count anchor verification against pinned `2026-10-17` run: `{anchor_check.get('pairs_checked', 0)}/36` pairs matched with `{anchor_check.get('mismatches', 0)}` mismatches.*",
        "",
        "## 1. Ocular prodrug esterases/hydrolases across iris compartments",
        "",
        "| Gene | Uveal_Melanocyte | Iris_PPE | Iris_APE | Iris_Fibro | Iris_Sphincter | Vasc_Endo |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for g, grp in TARGETED_PANEL:
        if grp != "esterase_hydrolase":
            continue
        lines.append(
            f"| `{g}` | {pct(g, 'Uveal_Melanocyte')} | {pct(g, 'Iris_PPE')} | {pct(g, 'Iris_APE')} | "
            f"{pct(g, 'Iris_Fibro')} | {pct(g, 'Iris_Sphincter')} | {pct(g, 'Vasc_Endo')} |"
        )

    lines.extend(
        [
            "",
            "## 2. Complete Endothelin cascade & HERC2/OCA2 across iris compartments",
            "",
            "| Gene | Group | Uveal_Melanocyte | Iris_PPE | Iris_APE | Iris_Fibro | Iris_Sphincter | Vasc_Endo |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for g, grp in TARGETED_PANEL:
        if grp == "esterase_hydrolase":
            continue
        lines.append(
            f"| `{g}` | `{grp}` | {pct(g, 'Uveal_Melanocyte')} | {pct(g, 'Iris_PPE')} | {pct(g, 'Iris_APE')} | "
            f"{pct(g, 'Iris_Fibro')} | {pct(g, 'Iris_Sphincter')} | {pct(g, 'Vasc_Endo')} |"
        )

    lines.extend(
        [
            "",
            "## 3. Key co-detection checks (`HERC2 & OCA2`, `TYR & esterases`, `TYR & EDNRB`)",
            "",
            "| Cell type | Anchor | Partner | Co-detected nuclei | % of cell type | % of anchor+ |",
            "| --- | --- | --- | ---: | ---: | ---: |",
        ]
    )
    for r in codet_rows:
        if r["author_cell_type"] in {"Uveal_Melanocyte", "Iris_PPE", "Iris_Fibro"}:
            lines.append(
                f"| `{r['author_cell_type']}` | `{r['anchor_gene']}` | `{r['partner_gene']}` | "
                f"{r['codetected_nuclei']:,} | {r['pct_of_cell_type']:.2f}% | {r['pct_of_anchor_positive']:.2f}% |"
            )

    lines.extend(
        [
            "",
            f"## 4. Unbiased genome-wide strict anterior-stroma markers (top 20 of {len(top_strict)} passing strict filter)",
            "",
            "*Filter: `Uveal_Melanocyte >= 25%`, `max(Iris_PPE, Iris_APE) <= 10%`, and `max(non-melanocyte cell types) <= 15%` — explicitly isolating anterior-stroma-restricted genes that avoid `EDNRB`'s `45.61%` `Vasc_Endo` vascular overlap.*",
            "",
            "| Rank | Gene | Biotype | Uveal_Mel% | Iris_PPE% | Iris_APE% | Fibro% | Vasc_Endo% | Max other CT | Ant/All ratio |",
            "| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |",
        ]
    )
    for idx, r in enumerate(top_strict[:20], 1):
        lines.append(
            f"| {idx} | `{r['gene']}` | `{r['biotype']}` | {r['uveal_mel_det_pct']:.1f}% | "
            f"{r['iris_ppe_det_pct']:.1f}% | {r['iris_ape_det_pct']:.1f}% | {r['iris_fibro_det_pct']:.1f}% | "
            f"{r['vasc_endo_det_pct']:.1f}% | `{r['non_mel_max_cell_type']}` ({r['non_mel_max_det_pct']:.1f}%) | "
            f"{r['anterior_vs_all_other_ratio']:.1f}x |"
        )

    lines.extend(
        [
            "",
            "![Ocular esterases and genome-wide anterior-stroma selectivity](anterior_selectivity_overview.svg)",
            "",
            "## Interpretation boundaries",
            "",
            "- Nuclear RNA UMI detection reflects transcription in postmortem adult iris nuclei (6 overlapping source labels, never 6 independent donors) and does not establish corneal epithelial esterase activity (the cornea is not in GSE199013), catalytic kcat/Km for synthetic resorcinol esters, or safe drugability of newly nominated markers.",
            "- Strict anterior-stroma markers discovered here are exploratory transcriptomic leads (e.g., potential cell-type-restricted enhancer/promoter or surface-target hypotheses) that require independent human ocular protein validation.",
        ]
    )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Scan GSE199013 for ocular esterases and anterior-stroma selectivity.")
    parser.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    parser.add_argument("--anchor-csv", type=Path, default=PINNED_ANCHOR_CSV)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--skip-h5ad-hash", action="store_true")
    args = parser.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    h5ad_sha = "skipped" if args.skip_h5ad_hash else digest_stream(args.h5ad)

    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        obs = adata.obs
        if "is_primary_data" in obs.columns:
            primary_mask = obs["is_primary_data"].astype(bool).to_numpy()
            if not np.all(primary_mask):
                raise ValueError("Non-primary rows present; subset before scanning.")
        cell_types = obs["author_cell_type"].astype(str).to_numpy()
        present_cts = [c for c in CELL_TYPE_ORDER if c in set(cell_types)]
        extra_cts = sorted(set(cell_types) - set(present_cts))
        unique_cts = present_cts + extra_cts

        gene_col = "feature_name" if "feature_name" in adata.var.columns else None
        gene_names = list(adata.var[gene_col].astype(str)) if gene_col else list(adata.var_names.astype(str))
        gene_biotypes = (
            list(adata.var["feature_biotype"].astype(str))
            if "feature_biotype" in adata.var.columns
            else ["unknown"] * len(gene_names)
        )
        gene_to_col: dict[str, int] = {}
        for idx, g in enumerate(gene_names):
            if g not in gene_to_col:
                gene_to_col[g] = idx

        det_counts, sum_expr, n_cells = aggregate_by_cell_type(adata, cell_types, unique_cts)
        anchor_check = verify_pinned_anchors(det_counts, unique_cts, gene_to_col, args.anchor_csv)

        codet_pairs = [
            ("HERC2", "OCA2"),
            ("TYR", "HERC2"),
            ("TYR", "CES1"),
            ("TYR", "CES2"),
            ("TYR", "ESD"),
            ("TYR", "PON2"),
            ("TYR", "EDNRB"),
            ("EDNRB", "ECE1"),
        ]
        codet_rows = compute_codetection(adata, cell_types, gene_to_col, codet_pairs)
        n_nuclei, n_genes = adata.shape
    finally:
        adata.file.close()

    det_pct = 100.0 * det_counts / np.maximum(1, n_cells[:, None])
    mean_expr = sum_expr / np.maximum(1, n_cells[:, None])

    panel_rows: list[dict[str, Any]] = []
    for g, grp in TARGETED_PANEL:
        if g not in gene_to_col:
            continue
        col = gene_to_col[g]
        for i, ct in enumerate(unique_cts):
            panel_rows.append(
                {
                    "gene": g,
                    "group": grp,
                    "author_cell_type": ct,
                    "nuclei": int(n_cells[i]),
                    "detected_nuclei": int(det_counts[i, col]),
                    "detected_pct": round(float(det_pct[i, col]), 4),
                    "mean_expr": round(float(mean_expr[i, col]), 5),
                }
            )

    all_candidates, top_avp, top_strict = rank_anterior_markers(det_pct, mean_expr, gene_names, gene_biotypes, unique_cts)

    save_csv(args.out / "esterase_endothelin_herc2_panel.csv", panel_rows)
    save_csv(args.out / "codetection_summary.csv", codet_rows)
    save_csv(args.out / "anterior_vs_posterior_top50.csv", top_avp)
    save_csv(args.out / "anterior_stroma_strict_top30.csv", top_strict)
    make_plot(det_pct, unique_cts, gene_to_col, all_candidates, top_strict, args.out / "anterior_selectivity_overview.svg")

    report = render_report(n_nuclei, n_genes, h5ad_sha, anchor_check, panel_rows, codet_rows, top_avp, top_strict)
    (args.out / "ANTERIOR_SELECTIVITY_REPORT.md").write_text(report, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/iris-anterior-selectivity/1",
        "generated_date": "2026-12-06",
        "input_h5ad_sha256": h5ad_sha,
        "nuclei_analyzed": int(n_nuclei),
        "genes_scanned": int(n_genes),
        "anchor_reproducibility": anchor_check,
        "genes_ge_20pct_uveal_mel": len(all_candidates),
        "top_avp_count": len(top_avp),
        "top_strict_anterior_count": len(top_strict),
        "top_10_strict_genes": [r["gene"] for r in top_strict[:10]],
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    outputs = {}
    for fname in [
        "ANTERIOR_SELECTIVITY_REPORT.md",
        "esterase_endothelin_herc2_panel.csv",
        "codetection_summary.csv",
        "anterior_vs_posterior_top50.csv",
        "anterior_stroma_strict_top30.csv",
        "anterior_selectivity_overview.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest_stream(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/iris-anterior-selectivity-receipt/1",
        "script": "analysis/scan_iris_anterior_selectivity.py",
        "script_sha256": digest_stream(SCRIPT_PATH),
        "input_sha256": h5ad_sha,
        "python": platform.python_version(),
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote GSE199013 anterior selectivity scan to {args.out} (strict markers: {len(top_strict)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
