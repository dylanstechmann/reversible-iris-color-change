#!/usr/bin/env python3
"""Declared 16-gene signaling-axis extension on the cached GSE199013 adult human iris atlas.

Predeclares a 16-gene panel anchored to the 2026-12-06 melanin-inhibition theory sweep:
  - 4 reference pigment anchors (TYR, OCA2, MITF, MLANA) cross-checked against the
    pinned 2026-10-17 run (analysis/iris-atlas-run-2026-10-17/target_detection.csv),
  - 5 melanocortin-axis genes (MC1R, POMC, ASIP, MGRN1, MRAP2) testing the central
    Track B ("opposite of melanotan") iris-receptor falsifier, and
  - 7 non-MC1R signaling receptors / paracrine ligands (KIT, KITLG, EDNRB, EDN1,
    PTGFR, PTGER2, ADRB2).

Personal hobby and learning project; AI-run reanalysis of an existing public atlas.
Transcript detection is not protein abundance, activity, or drug response, and
absence of nuclear UMI counts is not proof of protein absence (GPCR dropout applies).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd
from scipy import sparse

EXPECTED_INPUT_SHA256 = "dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c"
EXPECTED_PRIMARY_NUCLEI = 57422

ANCHOR_GENES: list[str] = ["TYR", "OCA2", "MITF", "MLANA"]
MELANOCORTIN_AXIS: list[str] = ["MC1R", "POMC", "ASIP", "MGRN1", "MRAP2"]
NON_MC1R_SIGNALING: list[str] = ["KIT", "KITLG", "EDNRB", "EDN1", "PTGFR", "PTGER2", "ADRB2"]
PANEL: list[str] = ANCHOR_GENES + MELANOCORTIN_AXIS + NON_MC1R_SIGNALING

CODETECTION_PARTNERS: list[str] = [
    "MC1R", "MGRN1", "KIT", "EDNRB", "PTGFR", "PTGER2", "ADRB2", "OCA2",
]

PANEL_GROUP: dict[str, str] = (
    {g: "anchor_pigment" for g in ANCHOR_GENES}
    | {g: "melanocortin_axis" for g in MELANOCORTIN_AXIS}
    | {g: "non_mc1r_signaling" for g in NON_MC1R_SIGNALING}
)


def save_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def cross_check_anchors(table: pd.DataFrame, prior_csv: Path) -> dict[str, Any]:
    """Verify exact reproducibility of anchor genes against the pinned 2026-10-17 run."""
    prior = pd.read_csv(prior_csv)
    prior_ct = prior.loc[prior["aggregation"] == "cell_type"]
    cur_ct = table.loc[table["aggregation"] == "cell_type"]
    checked = 0
    mismatches: list[str] = []
    for gene in ANCHOR_GENES:
        p_sub = prior_ct.loc[prior_ct["gene"] == gene].set_index("author_cell_type")
        c_sub = cur_ct.loc[cur_ct["gene"] == gene].set_index("author_cell_type")
        if set(p_sub.index) != set(c_sub.index):
            mismatches.append(f"{gene}: cell type sets differ")
            continue
        for ct in sorted(p_sub.index):
            checked += 1
            for col in ("n_nuclei", "n_detected", "selected_raw_count_sum"):
                pv = int(p_sub.loc[ct, col])
                cv = int(c_sub.loc[ct, col])
                if pv != cv:
                    mismatches.append(f"{gene}/{ct}/{col}: prior={pv} vs current={cv}")
    if mismatches:
        raise ValueError("Anchor cross-check failed: " + "; ".join(mismatches[:5]))
    return {
        "prior_reference_csv": str(prior_csv.as_posix()),
        "prior_reference_sha256": hashlib.sha256(prior_csv.read_bytes()).hexdigest(),
        "anchor_genes_checked": ANCHOR_GENES,
        "cell_type_gene_cells_verified": checked,
        "exact_match": True,
    }


def render_heatmap(by_type: pd.DataFrame, cell_counts: dict[str, int], genes: list[str], out_svg: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ordered_types = list(cell_counts.keys())
    pivot = (
        by_type.pivot(index="author_cell_type", columns="gene", values="detected_fraction")
        .reindex(index=ordered_types, columns=genes)
        .fillna(0.0)
    )
    mat = pivot.to_numpy() * 100.0

    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": "iris-signaling-extension-2026-12-06"})
    fig, ax = plt.subplots(figsize=(12.2, 5.2), layout="constrained")
    im = ax.imshow(mat, cmap="viridis", vmin=0.0, vmax=100.0, aspect="auto")
    ax.set_xticks(range(len(genes)), genes, rotation=45, ha="right")
    ax.set_yticks(range(len(ordered_types)), [f"{ct} (n={cell_counts[ct]:,})" for ct in ordered_types])
    ax.set_title("GSE199013 Adult Human Iris snRNA-seq: Raw-Count Detection (%) Across Predeclared 16-Gene Panel")

    # Group separator lines: after 4 anchors and after 5 melanocortin-axis genes
    ax.axvline(len(ANCHOR_GENES) - 0.5, color="white", linewidth=1.6)
    ax.axvline(len(ANCHOR_GENES) + len(MELANOCORTIN_AXIS) - 0.5, color="white", linewidth=1.6)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt = f"{val:.1f}" if val >= 0.05 else ("0" if val == 0 else "<0.1")
            color = "black" if val > 58.0 else "white"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.0, color=color)

    cbar = fig.colorbar(im, ax=ax, shrink=0.88)
    cbar.set_label("Nuclei with raw count > 0 (%)")
    fig.savefig(out_svg, format="svg", metadata={"Date": None})
    plt.close(fig)


def analyze(source: Path, collection_path: Path, prior_detection_csv: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=False)
    source_sha256 = hashlib.file_digest(source.open("rb"), "sha256").hexdigest()
    if source_sha256 != EXPECTED_INPUT_SHA256:
        raise ValueError(f"Input SHA-256 mismatch: observed {source_sha256}, expected {EXPECTED_INPUT_SHA256}")

    adata = anndata.read_h5ad(source, backed="r")
    try:
        if adata.raw is None:
            raise ValueError("The prespecified raw-count layer is unavailable.")
        for column in ("author_cell_type", "donor_id", "is_primary_data"):
            if column not in adata.obs:
                raise ValueError("Required annotation missing: " + column)
        var = adata.raw.var
        if "feature_name" not in var:
            raise ValueError("Gene symbols unavailable.")

        feature_names = var["feature_name"].astype(str).to_numpy()
        features: list[dict[str, Any]] = []
        indexes: list[int] = []
        genes: list[str] = []
        for gene in PANEL:
            matches = np.flatnonzero(feature_names == gene)
            entry: dict[str, Any] = {
                "gene": gene,
                "panel_group": PANEL_GROUP[gene],
                "n_matching_features": int(len(matches)),
                "status": "resolved" if len(matches) == 1 else "unresolved",
            }
            if len(matches) == 1:
                idx = int(matches[0])
                entry.update(
                    feature_id=str(var.index[idx]),
                    feature_is_filtered=bool(var.iloc[idx].get("feature_is_filtered", False)),
                )
                indexes.append(idx)
                genes.append(gene)
            features.append(entry)
        if not indexes:
            raise ValueError("No uniquely resolved targets.")

        selected = adata.raw.X[:, indexes]
        values = selected.toarray() if sparse.issparse(selected) else np.asarray(selected)
        if values.shape != (adata.n_obs, len(genes)):
            raise ValueError("Unexpected matrix shape.")
        if not np.isfinite(values).all() or (values < 0).any() or not np.allclose(values, np.round(values), atol=1e-8):
            raise ValueError("Selected raw panel is not finite nonnegative integer counts.")

        primary = adata.obs["is_primary_data"].to_numpy() == True  # noqa: E712
        obs = adata.obs.loc[primary].copy()
        values = values[primary]
        if len(obs) != EXPECTED_PRIMARY_NUCLEI:
            raise ValueError(f"Primary nuclei count mismatch: {len(obs)} != {EXPECTED_PRIMARY_NUCLEI}")

        positive = values > 0
        positions = {gene: i for i, gene in enumerate(genes)}
        rows: list[dict[str, Any]] = []
        for labels in (["author_cell_type"], ["author_cell_type", "donor_id"]):
            for keys, indices in obs.groupby(labels, observed=True).indices.items():
                keys_t = (keys,) if not isinstance(keys, tuple) else keys
                context = dict(zip(labels, map(str, keys_t)))
                for gene, col in positions.items():
                    vec = values[indices, col]
                    pos_vec = vec[vec > 0]
                    detected = int(len(pos_vec))
                    rows.append({
                        "author_cell_type": context["author_cell_type"],
                        "donor_id": context.get("donor_id", ""),
                        "gene": gene,
                        "panel_group": PANEL_GROUP[gene],
                        "n_nuclei": int(len(indices)),
                        "n_detected": detected,
                        "detected_fraction": detected / len(indices),
                        "selected_raw_count_sum": int(vec.sum()),
                        "nonzero_median_umi": float(np.median(pos_vec)) if detected > 0 else 0.0,
                        "max_umi": int(pos_vec.max()) if detected > 0 else 0,
                        "aggregation": "cell_type" if len(labels) == 1 else "cell_type_by_source_donor_label",
                    })
        table = pd.DataFrame(rows)
        table.to_csv(out / "signaling_detection.csv", index=False)

        anchor_check = cross_check_anchors(table, prior_detection_csv)

        co_rows: list[dict[str, Any]] = []
        tyr_col = positions["TYR"]
        for cell_type, indices in obs.groupby("author_cell_type", observed=True).indices.items():
            n_tyr = int(positive[indices, tyr_col].sum())
            for partner in CODETECTION_PARTNERS:
                if partner not in positions:
                    continue
                p_col = positions[partner]
                n_partner = int(positive[indices, p_col].sum())
                both = int((positive[indices, tyr_col] & positive[indices, p_col]).sum())
                if both > min(n_tyr, n_partner):
                    raise ValueError("Co-detection exceeds marginal detection.")
                co_rows.append({
                    "author_cell_type": str(cell_type),
                    "anchor_gene": "TYR",
                    "partner_gene": partner,
                    "n_nuclei": int(len(indices)),
                    "n_anchor_detected": n_tyr,
                    "n_partner_detected": n_partner,
                    "n_both_detected": both,
                    "both_detected_fraction": both / len(indices),
                    "partner_given_anchor_fraction": (both / n_tyr) if n_tyr > 0 else 0.0,
                })
        pd.DataFrame(co_rows).to_csv(out / "signaling_codetection.csv", index=False)

        cell_counts = {str(k): int(v) for k, v in obs["author_cell_type"].value_counts().items()}
        donor_counts = {str(k): int(v) for k, v in obs["donor_id"].value_counts().items()}
        if sum(cell_counts.values()) != len(obs) or sum(donor_counts.values()) != len(obs):
            raise ValueError("Annotation totals fail to reconcile.")

        by_type = table.loc[table["aggregation"] == "cell_type"]
        for gene in genes:
            if int(by_type.loc[by_type["gene"] == gene, "n_nuclei"].sum()) != len(obs):
                raise ValueError("Gene-summary denominator mismatch.")

        render_heatmap(by_type, cell_counts, genes, out / "signaling_detection_heatmap.svg")

        # Key headline numbers for machine-readable summary
        key_cells = ["Uveal_Melanocyte", "Iris_PPE", "Iris_APE", "Iris_Fibro"]
        headline: dict[str, dict[str, Any]] = {}
        for ct in key_cells:
            sub = by_type.loc[by_type["author_cell_type"] == ct].set_index("gene")
            headline[ct] = {
                gene: {
                    "n_detected": int(sub.loc[gene, "n_detected"]),
                    "n_nuclei": int(sub.loc[gene, "n_nuclei"]),
                    "detected_fraction": round(float(sub.loc[gene, "detected_fraction"]), 6),
                    "raw_count_sum": int(sub.loc[gene, "selected_raw_count_sum"]),
                }
                for gene in genes
            }

        summary = {
            "schema": "reversible-iris-color-change/iris-signaling-extension-summary/1",
            "source_accession": "GSE199013",
            "cellxgene_collection": "63d03351-06be-478e-a0db-f7a653b6b19b",
            "cellxgene_dataset": "9a281de7-cee5-4e80-8584-1929f46f152f",
            "source_bytes": source.stat().st_size,
            "source_sha256": source_sha256,
            "source_shape": list(adata.shape),
            "n_primary_nuclei_analyzed": len(obs),
            "n_nonprimary_excluded": int((~primary).sum()),
            "cell_type_counts": cell_counts,
            "source_donor_label_counts": donor_counts,
            "fixed_panel": features,
            "anchor_reproducibility_check": anchor_check,
            "headline_detection_by_compartment": headline,
            "selected_count_validation": "All selected values finite, nonnegative and integer; whole transcriptome counts not audited.",
            "normalization": "Detection above zero in raw counts; no expression normalization, significance test, or causal estimate.",
            "independence": "Pooled labels overlap individually named donors; the six source donor labels must NEVER be treated as six independent biological replicates.",
            "snrna_seq_dropout_caveat": "10x 3' single-nucleus RNA-seq has substantial dropout for low-abundance GPCR transcripts (including MC1R, PTGFR, PTGER2, ADRB2). Low or zero nuclear UMI detection is informative relative to abundant lineage transcripts in the same nuclei, but is not proof of protein absence or lack of functional signaling in vivo.",
            "interpretation": "Transcript detection and co-detection only; does not establish protein abundance, receptor pharmacology, pigment turnover, clinical safety, or drug efficacy.",
            "evidence_tier_ceiling": "in_silico_or_public_atlas_reanalysis_only",
            "biological_efficacy_established": False,
            "human_intervention_authorized": False,
            "scientific_review": "not_established_by_this_tool",
            "software": {"anndata": anndata.__version__, "numpy": np.__version__, "pandas": pd.__version__},
        }
        save_json(out / "summary.json", summary)

        collection = json.loads(collection_path.read_text(encoding="utf-8"))
        dataset = next(d for d in collection["datasets"] if d["dataset_id"] == summary["cellxgene_dataset"])
        save_json(
            out / "source_metadata.json",
            {
                "collection_id": summary["cellxgene_collection"],
                "collection_name": collection.get("name"),
                "links": collection.get("links"),
                "dataset": dataset,
            },
        )

        # Build human-readable report
        def fmt_pct(ct: str, gene: str) -> str:
            sub = by_type.loc[by_type["author_cell_type"] == ct].set_index("gene")
            if gene not in sub.index:
                return "unresolved"
            n_det = int(sub.loc[gene, "n_detected"])
            frac = 100.0 * float(sub.loc[gene, "detected_fraction"])
            return f"{frac:.2f}% ({n_det})"

        lines = [
            "# Adult human iris signaling-axis snRNA-seq extension (GSE199013)",
            "",
            "*Generated 2026-12-06. Personal hobby and learning project; AI-run reanalysis of an existing public single-nucleus atlas (`GSE199013` / CZI CellxGene dataset `9a281de7-cee5-4e80-8584-1929f46f152f`). The 16-gene panel was declared before inspecting counts. Not owner-reviewed or scientifically validated.*",
            "",
            "## Scope and guardrails",
            "",
            f"- **Primary nuclei analyzed:** {len(obs):,} (excluded non-primary rows: {int((~primary).sum()):,}); input SHA-256 `{source_sha256}`.",
            f"- **Anchor reproducibility check:** Exact raw-count match on all {anchor_check['cell_type_gene_cells_verified']} `(cell_type, gene)` pairs for `TYR`, `OCA2`, `MITF`, and `MLANA` against the pinned `analysis/iris-atlas-run-2026-10-17/target_detection.csv`.",
            "- **Overlapping donors:** The six source labels (`sanes2022_Hu0216/Hu0218/Hu0220/Hu0235` plus two pooled labels) overlap and must **never** be treated as six independent donors.",
            "- **GPCR dropout caveat:** Single-nucleus 10x 3' RNA-seq under-detects short or low-copy-number intronless GPCR transcripts (notably `MC1R`). Low/absent nuclear UMI detection is informative relative to abundant melanocyte transcripts in the same nuclei, but is **not** proof of protein absence in vivo.",
            "",
            "## Melanocortin axis (Track B 'opposite of melanotan' falsifier check)",
            "",
            "| Author cell type | Nuclei | TYR (anchor) | MC1R | POMC | ASIP | MGRN1 | MRAP2 |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
        for ct, n in cell_counts.items():
            cols = [fmt_pct(ct, g) for g in ["TYR", "MC1R", "POMC", "ASIP", "MGRN1", "MRAP2"]]
            lines.append(f"| {ct} | {n:,} | " + " | ".join(cols) + " |")

        lines.extend([
            "",
            "## Non-MC1R signaling receptors & stromal paracrine ligands",
            "",
            "| Author cell type | Nuclei | KIT | KITLG (SCF) | EDNRB (ETB) | EDN1 | PTGFR (FP) | PTGER2 (EP2) | ADRB2 |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        for ct, n in cell_counts.items():
            cols = [fmt_pct(ct, g) for g in ["KIT", "KITLG", "EDNRB", "EDN1", "PTGFR", "PTGER2", "ADRB2"]]
            lines.append(f"| {ct} | {n:,} | " + " | ".join(cols) + " |")

        lines.extend([
            "",
            "![GSE199013 16-gene signaling detection heatmap](signaling_detection_heatmap.svg)",
            "",
            "## Co-detection with TYR in pigment-relevant compartments",
            "",
            "| Author cell type | TYR+ nuclei | TYR & MC1R | TYR & KIT | TYR & EDNRB | TYR & PTGFR | TYR & PTGER2 | TYR & ADRB2 |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ])
        co_df = pd.DataFrame(co_rows)
        for ct in key_cells:
            sub = co_df.loc[co_df["author_cell_type"] == ct].set_index("partner_gene")
            n_tyr = int(sub["n_anchor_detected"].iloc[0])
            c_cells = []
            for partner in ["MC1R", "KIT", "EDNRB", "PTGFR", "PTGER2", "ADRB2"]:
                if partner not in sub.index:
                    c_cells.append("unresolved")
                else:
                    nb = int(sub.loc[partner, "n_both_detected"])
                    frac = 100.0 * float(sub.loc[partner, "partner_given_anchor_fraction"])
                    c_cells.append(f"{frac:.2f}% ({nb})")
            lines.append(f"| {ct} | {n_tyr:,} | " + " | ".join(c_cells) + " |")

        lines.extend([
            "",
            "## Source donor grouping (overlapping — not 6 independent donors)",
            "",
        ])
        lines.extend(f"- `{k}`: {v:,} nuclei" for k, v in donor_counts.items())
        lines.extend([
            "",
            "## Interpretation boundaries",
            "",
            "- Transcript detection and co-detection in postmortem adult iris nuclei do not establish protein surface density, ligand pharmacology, melanin synthesis flux, or in-vivo reversibility.",
            "- Compare `Uveal_Melanocyte` (anterior stroma) against `Iris_PPE` / `Iris_APE` (posterior epithelium) and `Iris_Fibro` (stromal fibroblasts): shared expression across compartments means receptor or enzyme targeting alone does not ensure anterior-iris selectivity.",
        ])
        (out / "IRIS_SIGNALING_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

        outputs = {
            p.name: {"sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "bytes": p.stat().st_size}
            for p in sorted(out.iterdir())
            if p.is_file()
        }
        save_json(
            out / "receipt.json",
            {
                "activity": "declared-panel-16-gene-human-iris-signaling-extension",
                "script": "analysis/check_iris_signaling_extension.py",
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "input_sha256": source_sha256,
                "outputs": outputs,
                "checks": [
                    "input sha256 verification",
                    "selected count values finite nonnegative integer",
                    "gene symbol unique resolution",
                    "anchor exact reconciliation against 2026-10-17 run",
                    "annotation totals reconciliation",
                    "co-detection bounds",
                ],
                "biological_efficacy_established": False,
                "human_intervention_authorized": False,
            },
        )
        print((out / "IRIS_SIGNALING_REPORT.md").read_text(encoding="utf-8"))
    finally:
        adata.file.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--collection", type=Path, required=True)
    parser.add_argument(
        "--prior-detection",
        type=Path,
        default=Path(__file__).resolve().parent / "iris-atlas-run-2026-10-17" / "target_detection.csv",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    analyze(args.input, args.collection, args.prior_detection, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
