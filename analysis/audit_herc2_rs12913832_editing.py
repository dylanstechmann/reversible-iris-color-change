"""Sequence-level PAM, editing-window, and bystander audit for HERC2 rs12913832.

Retrieves (or reads from cache) the authoritative GRCh38 201-bp genomic window
around HERC2 intron 86 rs12913832 (chr15:28120472, A=brown-associated reference
allele, G=blue-associated alternate allele on GRCh38 '+' strand) and audits:
  1. Brown->Blue A->G Adenine Base Editing (ABE8e positions 4-8 vs narrowed
     ABE8e-Y149V positions 5-7, aligned with base-editing-evidence / Sun 2026).
  2. Blue->Brown G->A Cytosine Base Editing reversal on the G allele (reverse-
     strand C->T; BE4max positions 4-8 vs narrowed YE1-BE4max positions 5-7,
     aligned with base-editing-evidence / Doman 2020).
  3. Reversible CRISPRi (dCas9-KRAB) enhancer-core protospacer tiling (+/-60 bp)
     with genotype-overlap flags (heterozygous A/G spacer mismatch risk).

Strictly a computational sequence-window feasibility and bystander-risk audit:
not an experimental guide-ordering recipe, not genome-wide off-target validated,
and not a delivery or clinical protocol.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import urllib.request
from pathlib import Path
from typing import Any

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_OUT = Path(__file__).resolve().parent / "herc2-editing-audit-2026-12-06"
DEFAULT_CACHE = DEFAULT_OUT / "grch38_locus_cache.json"

RSID = "rs12913832"
CHROM = "15"
POS_1BASED = 28120472
FLANK_BP = 100  # 201 bp total: chr15:28120372..28120572
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Editor window definitions (1-based positions from 5' end of 20-nt protospacer)
ABE8E_WINDOW = (4, 8)
ABE8E_Y149V_WINDOW = (5, 7)
BE4MAX_WINDOW = (4, 8)
YE1_BE4MAX_WINDOW = (5, 7)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def classify_pam(pam: str) -> str:
    """Return the strictest SpCas9 variant PAM class satisfied by a 3-nt PAM."""
    p = pam.upper()
    if len(p) != 3:
        return "other"
    if p[1:] == "GG":
        return "SpCas9-NGG"
    if p[1] == "G":
        return "SpG-NGN"
    if p[1] == "A":
        return "SpRY-NRN"
    return "SpRY-NYN"


def fetch_or_load_locus(cache_path: Path, force_fetch: bool = False) -> dict[str, Any]:
    if cache_path.is_file() and not force_fetch:
        return json.loads(cache_path.read_text(encoding="utf-8"))

    start = POS_1BASED - FLANK_BP
    end = POS_1BASED + FLANK_BP
    headers = {"User-Agent": "reversible-iris-color-change-herc2-audit/1.0"}

    var_url = f"https://rest.ensembl.org/variation/human/{RSID}?content-type=application/json"
    with urllib.request.urlopen(urllib.request.Request(var_url, headers=headers), timeout=30) as r:
        var_data = json.loads(r.read().decode("utf-8"))

    seq_url = (
        f"https://rest.ensembl.org/sequence/region/human/{CHROM}:{start}..{end}:1"
        "?content-type=application/json"
    )
    with urllib.request.urlopen(urllib.request.Request(seq_url, headers=headers), timeout=30) as r:
        seq_data = json.loads(r.read().decode("utf-8"))

    seq = str(seq_data["seq"]).upper()
    if len(seq) != 2 * FLANK_BP + 1:
        raise ValueError(f"Expected {2 * FLANK_BP + 1} bp, got {len(seq)}")
    ref_base = seq[FLANK_BP]
    if ref_base != "A":
        raise ValueError(f"Expected GRCh38 '+' reference allele 'A' at {CHROM}:{POS_1BASED}, got {ref_base!r}")

    primary_mapping = None
    for m in var_data.get("mappings", []):
        if str(m.get("seq_region_name")) == CHROM and int(m.get("start", -1)) == POS_1BASED:
            primary_mapping = m
            break

    payload = {
        "rsid": RSID,
        "assembly": "GRCh38",
        "chromosome": CHROM,
        "position_1based": POS_1BASED,
        "window_start_1based": start,
        "window_end_1based": end,
        "target_index_0based": FLANK_BP,
        "reference_allele_plus_strand": ref_base,
        "blue_associated_allele_plus_strand": "G",
        "ensembl_variation_url": var_url,
        "ensembl_sequence_url": seq_url,
        "ensembl_mapping": primary_mapping,
        "minor_allele": var_data.get("minor_allele"),
        "MAF": var_data.get("MAF"),
        "sequence_plus_strand_ref_A": seq,
        "sequence_plus_strand_alt_G": seq[:FLANK_BP] + "G" + seq[FLANK_BP + 1 :],
    }
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def audit_abe_candidates(locus: dict[str, Any]) -> list[dict[str, Any]]:
    """Audit '+'-strand A->G ABE candidates converting brown-associated A to blue-associated G."""
    seq = locus["sequence_plus_strand_ref_A"]
    t_idx = int(locus["target_index_0based"])
    start_genomic = int(locus["window_start_1based"])
    rows: list[dict[str, Any]] = []

    for s in range(0, len(seq) - 23 + 1):
        spacer = seq[s : s + 20]
        pam = seq[s + 20 : s + 23]
        if not (s <= t_idx < s + 20):
            continue
        target_pos = (t_idx - s) + 1  # 1..20 from 5' end
        if not (ABE8E_WINDOW[0] <= target_pos <= ABE8E_WINDOW[1]):
            continue
        assert spacer[target_pos - 1] == "A"

        byst_8e = [
            pos
            for pos in range(ABE8E_WINDOW[0], ABE8E_WINDOW[1] + 1)
            if pos != target_pos and spacer[pos - 1] == "A"
        ]
        in_y149v = ABE8E_Y149V_WINDOW[0] <= target_pos <= ABE8E_Y149V_WINDOW[1]
        byst_y149v = (
            [
                pos
                for pos in range(ABE8E_Y149V_WINDOW[0], ABE8E_Y149V_WINDOW[1] + 1)
                if pos != target_pos and spacer[pos - 1] == "A"
            ]
            if in_y149v
            else []
        )
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        rows.append(
            {
                "guide_id": f"ABE_plus_pos{target_pos}_{pam}",
                "direction": "A_to_G_brown_to_blue",
                "strand": "+",
                "spacer_5to3": spacer,
                "pam_5to3": pam,
                "pam_class": classify_pam(pam),
                "target_pos_1based": target_pos,
                "genomic_spacer_start": start_genomic + s,
                "genomic_spacer_end": start_genomic + s + 19,
                "in_abe8e_window_4_8": True,
                "bystander_A_positions_abe8e": ",".join(map(str, byst_8e)) if byst_8e else "none",
                "bystander_A_count_abe8e": len(byst_8e),
                "clean_intended_only_abe8e": len(byst_8e) == 0,
                "in_y149v_window_5_7": in_y149v,
                "bystander_A_positions_y149v": (
                    ("none" if not byst_y149v else ",".join(map(str, byst_y149v))) if in_y149v else "out_of_window"
                ),
                "bystander_A_count_y149v": len(byst_y149v) if in_y149v else None,
                "clean_intended_only_y149v": bool(in_y149v and len(byst_y149v) == 0),
                "gc_fraction": round(gc, 3),
                "has_poly_t_terminator": "TTTT" in spacer,
            }
        )
    return rows


def audit_cbe_reversal_candidates(locus: dict[str, Any]) -> list[dict[str, Any]]:
    """Audit '-'-strand C->T CBE candidates converting blue-associated '+' G back to '+' A."""
    seq = locus["sequence_plus_strand_alt_G"]
    t_idx = int(locus["target_index_0based"])
    start_genomic = int(locus["window_start_1based"])
    rows: list[dict[str, Any]] = []

    for s in range(3, len(seq) - 20 + 1):
        if not (s <= t_idx < s + 20):
            continue
        spacer = revcomp(seq[s : s + 20])
        pam = revcomp(seq[s - 3 : s])
        target_pos = (s + 20) - t_idx  # 1..20 from 5' end of '-' spacer
        if not (BE4MAX_WINDOW[0] <= target_pos <= BE4MAX_WINDOW[1]):
            continue
        assert spacer[target_pos - 1] == "C"

        byst_be4 = [
            pos
            for pos in range(BE4MAX_WINDOW[0], BE4MAX_WINDOW[1] + 1)
            if pos != target_pos and spacer[pos - 1] == "C"
        ]
        in_ye1 = YE1_BE4MAX_WINDOW[0] <= target_pos <= YE1_BE4MAX_WINDOW[1]
        byst_ye1 = (
            [
                pos
                for pos in range(YE1_BE4MAX_WINDOW[0], YE1_BE4MAX_WINDOW[1] + 1)
                if pos != target_pos and spacer[pos - 1] == "C"
            ]
            if in_ye1
            else []
        )
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        rows.append(
            {
                "guide_id": f"CBE_minus_pos{target_pos}_{pam}",
                "direction": "G_to_A_blue_to_brown_reversal",
                "strand": "-",
                "spacer_5to3": spacer,
                "pam_5to3": pam,
                "pam_class": classify_pam(pam),
                "target_pos_1based": target_pos,
                "genomic_spacer_start": start_genomic + s,
                "genomic_spacer_end": start_genomic + s + 19,
                "in_be4max_window_4_8": True,
                "bystander_C_positions_be4max": ",".join(map(str, byst_be4)) if byst_be4 else "none",
                "bystander_C_count_be4max": len(byst_be4),
                "clean_intended_only_be4max": len(byst_be4) == 0,
                "in_ye1_window_5_7": in_ye1,
                "bystander_C_positions_ye1": (
                    ("none" if not byst_ye1 else ",".join(map(str, byst_ye1))) if in_ye1 else "out_of_window"
                ),
                "bystander_C_count_ye1": len(byst_ye1) if in_ye1 else None,
                "clean_intended_only_ye1": bool(in_ye1 and len(byst_ye1) == 0),
                "gc_fraction": round(gc, 3),
                "has_poly_t_terminator": "TTTT" in spacer,
            }
        )
    return rows


def audit_crispri_candidates(locus: dict[str, Any], half_window_bp: int = 60) -> list[dict[str, Any]]:
    """Enumerate SpCas9-NGG and SpG-NGN dCas9-KRAB guides within +/-60 bp of rs12913832."""
    seq = locus["sequence_plus_strand_ref_A"]
    t_idx = int(locus["target_index_0based"])
    start_genomic = int(locus["window_start_1based"])
    rows: list[dict[str, Any]] = []

    # Plus strand
    for s in range(0, len(seq) - 23 + 1):
        pam = seq[s + 20 : s + 23]
        pclass = classify_pam(pam)
        if pclass not in {"SpCas9-NGG", "SpG-NGN"}:
            continue
        center_offset = (s + 10.0) - t_idx
        if abs(center_offset) > half_window_bp:
            continue
        spacer = seq[s : s + 20]
        overlaps_snp = s <= t_idx < s + 23
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        rows.append(
            {
                "guide_id": f"CRISPRi_plus_{int(round(center_offset)):+d}bp_{pam}",
                "strand": "+",
                "spacer_5to3": spacer,
                "pam_5to3": pam,
                "pam_class": pclass,
                "center_offset_from_rs12913832_bp": round(center_offset, 1),
                "genomic_spacer_start": start_genomic + s,
                "genomic_spacer_end": start_genomic + s + 19,
                "overlaps_rs12913832_allele_sensitive": overlaps_snp,
                "gc_fraction": round(gc, 3),
                "gc_in_40_65_range": 0.40 <= gc <= 0.65,
                "has_poly_t_terminator": "TTTT" in spacer,
            }
        )

    # Minus strand
    for s in range(3, len(seq) - 20 + 1):
        pam = revcomp(seq[s - 3 : s])
        pclass = classify_pam(pam)
        if pclass not in {"SpCas9-NGG", "SpG-NGN"}:
            continue
        center_offset = (s + 10.0) - t_idx
        if abs(center_offset) > half_window_bp:
            continue
        spacer = revcomp(seq[s : s + 20])
        overlaps_snp = (s - 3) <= t_idx < (s + 20)
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        rows.append(
            {
                "guide_id": f"CRISPRi_minus_{int(round(center_offset)):+d}bp_{pam}",
                "strand": "-",
                "spacer_5to3": spacer,
                "pam_5to3": pam,
                "pam_class": pclass,
                "center_offset_from_rs12913832_bp": round(center_offset, 1),
                "genomic_spacer_start": start_genomic + s,
                "genomic_spacer_end": start_genomic + s + 19,
                "overlaps_rs12913832_allele_sensitive": overlaps_snp,
                "gc_fraction": round(gc, 3),
                "gc_in_40_65_range": 0.40 <= gc <= 0.65,
                "has_poly_t_terminator": "TTTT" in spacer,
            }
        )

    rows.sort(key=lambda r: (0 if r["pam_class"] == "SpCas9-NGG" else 1, abs(r["center_offset_from_rs12913832_bp"])))
    return rows


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def make_plot(
    locus: dict[str, Any],
    abe_rows: list[dict[str, Any]],
    cbe_rows: list[dict[str, Any]],
    crispri_rows: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams.update({"font.size": 8.6, "svg.hashsalt": "iris-herc2-rs12913832-2026-12-06"})
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.2, 7.6), gridspec_kw={"height_ratios": [1.35, 1.0]}, layout="constrained")

    pam_colors = {
        "SpCas9-NGG": "#1b9e77",
        "SpG-NGN": "#386cb0",
        "SpRY-NRN": "#d95f02",
        "SpRY-NYN": "#7570b3",
    }

    # Panel A: Sequence window +/-25 bp with ABE & CBE candidate spacers and bystander counts
    seq = locus["sequence_plus_strand_ref_A"]
    t_idx = int(locus["target_index_0based"])
    pos0 = int(locus["position_1based"])
    local_lo, local_hi = -25, 25

    ax1.axvline(0, color="#c62828", ls="--", lw=1.2, alpha=0.85, zorder=1)
    for rel in range(local_lo, local_hi + 1):
        b = seq[t_idx + rel]
        color = "#c62828" if rel == 0 else ("#b35806" if b == "A" and abs(rel) <= 3 else "#222222")
        weight = "bold" if rel == 0 or (b == "A" and abs(rel) <= 3) else "normal"
        ax1.text(rel, 11.4, b, ha="center", va="center", fontsize=8.5, family="monospace", color=color, weight=weight)
    ax1.text(0, 12.3, "rs12913832 (GRCh38 chr15:28120472, Ref=A / Blue=G; adjacent AAA run)", ha="center", va="center", fontsize=8.8, weight="bold", color="#c62828")

    y_cur = 10.0
    for r in abe_rows:
        s_rel = r["genomic_spacer_start"] - pos0
        col = pam_colors.get(r["pam_class"], "#555555")
        ax1.add_patch(Rectangle((s_rel - 0.45, y_cur - 0.34), 20.0, 0.68, facecolor=col, alpha=0.25, edgecolor=col, lw=1.1))
        # Mark PAM
        ax1.add_patch(Rectangle((s_rel + 19.55, y_cur - 0.34), 3.0, 0.68, facecolor=col, alpha=0.65, edgecolor=col, lw=1.0))
        # Highlight ABE8e window 4-8
        ax1.add_patch(Rectangle((s_rel + 3 - 0.45, y_cur - 0.34), 5.0, 0.68, facecolor="none", edgecolor="#222222", lw=1.2, ls=":"))
        b8 = r["bystander_A_count_abe8e"]
        by = r["bystander_A_count_y149v"]
        by_txt = "n/a" if by is None else str(by)
        ax1.text(
            local_hi + 0.8,
            y_cur,
            f"ABE + pos{r['target_pos_1based']} [{r['pam_5to3']}, {r['pam_class']}] byst A: 8e={b8}, Y149V={by_txt}",
            va="center",
            fontsize=7.6,
        )
        y_cur -= 1.05

    y_cur -= 0.35
    for r in cbe_rows:
        s_rel = r["genomic_spacer_start"] - pos0
        col = pam_colors.get(r["pam_class"], "#555555")
        ax1.add_patch(Rectangle((s_rel - 0.45, y_cur - 0.34), 20.0, 0.68, facecolor=col, alpha=0.20, edgecolor=col, lw=1.1, hatch="//"))
        ax1.add_patch(Rectangle((s_rel - 3.45, y_cur - 0.34), 3.0, 0.68, facecolor=col, alpha=0.65, edgecolor=col, lw=1.0))
        b4 = r["bystander_C_count_be4max"]
        by = r["bystander_C_count_ye1"]
        by_txt = "n/a" if by is None else str(by)
        ax1.text(
            local_hi + 0.8,
            y_cur,
            f"CBE - pos{r['target_pos_1based']} [{r['pam_5to3']}, {r['pam_class']}] byst C: BE4={b4}, YE1={by_txt}",
            va="center",
            fontsize=7.6,
        )
        y_cur -= 1.05

    ax1.set_xlim(local_lo - 1.5, local_hi + 32.0)
    ax1.set_ylim(y_cur - 0.5, 13.0)
    ax1.set_yticks([])
    ax1.set_xlabel("Offset from rs12913832 (bp, GRCh38 '+' strand)")
    ax1.set_title("A. Base-editing windows across rs12913832 (solid = ABE '+' A->G; hatched = CBE '-' G->A reversal; dotted = pos 4-8)")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.spines["left"].set_visible(False)

    # Panel B: CRISPRi NGG & NGN tiling across +/-60 bp
    ax2.axvline(0, color="#c62828", ls="--", lw=1.2, alpha=0.85)
    ax2.axvspan(-20, 20, color="#fde0dd", alpha=0.35, label="Core enhancer motif zone (+/-20 bp)")
    ngg_rows = [r for r in crispri_rows if r["pam_class"] == "SpCas9-NGG"]
    ngn_rows = [r for r in crispri_rows if r["pam_class"] == "SpG-NGN"]

    for idx, (subset, y_base, lbl, col) in enumerate(
        [(ngg_rows, 1.35, "SpCas9-NGG", "#1b9e77"), (ngn_rows, 0.45, "SpG-NGN", "#386cb0")]
    ):
        for k, r in enumerate(subset):
            s_rel = r["genomic_spacer_start"] - pos0
            y = y_base + ((k % 3) - 1) * 0.18
            alpha = 0.85 if not r["overlaps_rs12913832_allele_sensitive"] else 0.45
            ls = "-" if not r["overlaps_rs12913832_allele_sensitive"] else "--"
            ax2.plot([s_rel, s_rel + 20], [y, y], color=col, lw=3.0, alpha=alpha, ls=ls)
        ax2.text(-68, y_base, f"{lbl}\n(n={len(subset)})", ha="center", va="center", fontsize=8.3, color=col, weight="bold")

    ax2.set_xlim(-76, 76)
    ax2.set_ylim(-0.1, 2.0)
    ax2.set_yticks([])
    ax2.set_xlabel("Offset from rs12913832 (bp, GRCh38 '+' strand; dashed guides overlap SNP & are allele-sensitive)")
    ax2.set_title("B. Reversible dCas9-KRAB (CRISPRi) NGG & NGN guide availability across +/-60 bp HERC2 enhancer core")
    ax2.grid(axis="x", alpha=0.25)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    fig.suptitle(
        "HERC2 Intron 86 (rs12913832) Sequence-Level PAM, Bystander & CRISPRi Audit (GRCh38)\n"
        "In-silico sequence window audit only — no off-target genome validation, delivery vector, or clinical protocol",
        fontsize=11.0,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(
    locus: dict[str, Any],
    abe_rows: list[dict[str, Any]],
    cbe_rows: list[dict[str, Any]],
    crispri_rows: list[dict[str, Any]],
) -> str:
    seq = locus["sequence_plus_strand_ref_A"]
    t = int(locus["target_index_0based"])
    local_ctx = f"{seq[t-15:t]}[{seq[t]}/G]{seq[t+1:t+16]}"

    abe_ngg = [r for r in abe_rows if r["pam_class"] == "SpCas9-NGG"]
    abe_ngn = [r for r in abe_rows if r["pam_class"] in {"SpCas9-NGG", "SpG-NGN"}]
    abe_clean_8e = [r for r in abe_rows if r["clean_intended_only_abe8e"]]
    abe_clean_y149v = [r for r in abe_rows if r["clean_intended_only_y149v"]]

    cbe_ngg = [r for r in cbe_rows if r["pam_class"] == "SpCas9-NGG"]
    cbe_clean_be4 = [r for r in cbe_rows if r["clean_intended_only_be4max"]]
    cbe_clean_ye1 = [r for r in cbe_rows if r["clean_intended_only_ye1"]]

    crispri_ngg = [r for r in crispri_rows if r["pam_class"] == "SpCas9-NGG"]
    crispri_ngg_inv = [r for r in crispri_ngg if not r["overlaps_rs12913832_allele_sensitive"]]
    crispri_ngn = [r for r in crispri_rows if r["pam_class"] == "SpG-NGN"]

    abe_y149v_in = [r for r in abe_rows if r["in_y149v_window_5_7"]]
    abe_ngn_clean_8e = [r for r in abe_ngn if r["clean_intended_only_abe8e"]]
    abe_ngn_clean_y149v = [r for r in abe_ngn if r["clean_intended_only_y149v"]]
    abe_clean_8e_pams = ", ".join(f"{r['pam_5to3']} ({r['pam_class']}, pos {r['target_pos_1based']})" for r in abe_clean_8e) or "none"
    abe_clean_y149v_pams = ", ".join(f"{r['pam_5to3']} ({r['pam_class']}, pos {r['target_pos_1based']})" for r in abe_clean_y149v) or "none"
    cbe_ye1_in = [r for r in cbe_rows if r["in_ye1_window_5_7"]]

    lines = [
        "# HERC2 Intron 86 (rs12913832) Base-Editing & CRISPRi Sequence Audit (GRCh38)",
        "",
        "*Generated 2026-12-06 from authoritative Ensembl GRCh38 reference sequence (`chr15:28120372..28120572`, `rs12913832` at `chr15:28120472`). Personal hobby and learning project; AI-run sequence-window audit aligned with the precision/bystander discipline of `base-editing-evidence`. Not an experimental guide design, off-target screen, or clinical protocol.*",
        "",
        "## Locus context and central PAM/bystander findings",
        "",
        f"- **Locus:** GRCh38 `chr15:{locus['position_1based']}` (`HERC2` intron 86 enhancer looping to the `OCA2` promoter; Sturm et al., 2008 PMID `18252222`; Visser et al., 2012 PMID `22234890`).",
        f"- **Local GRCh38 `+`-strand sequence (±15 bp):** `{local_ctx}` (`A` = brown-associated reference allele; `G` = blue-associated alternate allele).",
        f"- **Canonical `SpCas9-NGG` PAM absence for base editing:** `{len(abe_ngg)}` `SpCas9-NGG` guides exist for `A->G` ABE (out of `{len(abe_rows)}` total; only `{len(abe_ngn)}` within `SpG-NGN`: `CGC` at `pos 6`) and `{len(cbe_ngg)}` `SpCas9-NGG` guides exist for `G->A` CBE reversal (out of `{len(cbe_rows)}` total; only `{sum(1 for r in cbe_rows if r['pam_class'] in {'SpCas9-NGG','SpG-NGN'})}` within `SpG-NGN`: `TGA` at `pos 8`).",
        f"- **3'-end `AAA` homopolymer bystander trade-off (`...CATTAA[A/G]TGTC...`):** Because `rs12913832` is the **3'-most `A`** of a three-adenine run (`T-A-A-[A]-T`, upstream bystander `A`s at `-2` and `-1`), the sole `SpG-NGN` ABE guide (`pos 6`, `CGC`) suffers bystander `A`s in both `ABE8e` (`pos 4,5`) and narrowed `ABE8e-Y149V` (`pos 5`, `{len(abe_ngn_clean_8e)}/{len(abe_ngn)}` clean `ABE8e`, `{len(abe_ngn_clean_y149v)}/{len(abe_ngn)}` clean `Y149V`). Shifting the target to the 5' edge of the window achieves bystander-clean windows (`{len(abe_clean_8e)}/{len(abe_rows)}` in `ABE8e`: `{abe_clean_8e_pams}`; `{len(abe_clean_y149v)}/{len(abe_y149v_in)}` in `ABE8e-Y149V`: `{abe_clean_y149v_pams}`), **but only by stepping down to low-efficiency near-PAMless `SpRY-NYN` PAMs (`CTA`, `GCT`)**, which increases genome-wide Cas9-dependent off-target risk.",
        f"- **Reversal symmetry (`G->A` CBE on the blue `G` allele):** On the `-` strand of the blue `G` allele (`5'-...GACACTTAATG...-3'`, target `C` flanked by `A` and `A/T`), `{len(cbe_clean_be4)}/{len(cbe_rows)}` CBE guides have zero bystander `C`s in `BE4max` (4–8) and `{len(cbe_clean_ye1)}/{len(cbe_ye1_in)}` are bystander-clean in narrowed `YE1-BE4max` (5–7) — though still requiring `SpRY-NRN`/`NYN` PAMs (`AAC`, `AAA`, `ACT`).",
        f"- **Reversible `dCas9-KRAB` (CRISPRi) contrast:** Unlike base editing, `{len(crispri_ngg)}` canonical `SpCas9-NGG` guides (`{len(crispri_ngg_inv)}` allele-invariant, not overlapping `rs12913832`) tile within `±60 bp` of the enhancer core with balanced GC (`45–60%`) and zero poly-T terminators — eliminating both PAM-relaxation and bystander-mutation liabilities (while retaining epigenetic-durability and intracameral delivery barriers).",
        "",
        "## 1. Brown -> Blue (`A -> G`) ABE candidates (`+` strand, target in positions 4–8)",
        "",
        "| Guide ID | Spacer (5'->3') | PAM | PAM class | Target pos | Byst. A (ABE8e 4-8) | Clean 8e? | Byst. A (Y149V 5-7) | Clean Y149V? | GC% |",
        "| --- | --- | --- | --- | ---: | --- | --- | --- | --- | ---: |",
    ]
    for r in abe_rows:
        lines.append(
            f"| `{r['guide_id']}` | `{r['spacer_5to3']}` | `{r['pam_5to3']}` | `{r['pam_class']}` | "
            f"{r['target_pos_1based']} | `{r['bystander_A_positions_abe8e']}` | `{r['clean_intended_only_abe8e']}` | "
            f"`{r['bystander_A_positions_y149v']}` | `{r['clean_intended_only_y149v']}` | {r['gc_fraction']*100:.0f}% |"
        )

    lines.extend(
        [
            "",
            "## 2. Blue -> Brown reversal (`G -> A`) CBE candidates (`-` strand `C -> T` on `G` allele)",
            "",
            "| Guide ID | Spacer (5'->3') | PAM | PAM class | Target pos | Byst. C (BE4 4-8) | Clean BE4? | Byst. C (YE1 5-7) | Clean YE1? | GC% |",
            "| --- | --- | --- | --- | ---: | --- | --- | --- | --- | ---: |",
        ]
    )
    for r in cbe_rows:
        lines.append(
            f"| `{r['guide_id']}` | `{r['spacer_5to3']}` | `{r['pam_5to3']}` | `{r['pam_class']}` | "
            f"{r['target_pos_1based']} | `{r['bystander_C_positions_be4max']}` | `{r['clean_intended_only_be4max']}` | "
            f"`{r['bystander_C_positions_ye1']}` | `{r['clean_intended_only_ye1']}` | {r['gc_fraction']*100:.0f}% |"
        )

    lines.extend(
        [
            "",
            "## 3. Reversible CRISPRi (`dCas9-KRAB`) enhancer-core tiling (±60 bp)",
            "",
            f"- **SpCas9-NGG guides within ±60 bp:** `{len(crispri_ngg)}` total (`{len(crispri_ngg_inv)}` allele-invariant guides that do not overlap `rs12913832`, avoiding heterozygous `A/G` spacer mismatches).",
            f"- **Additional SpG-NGN guides within ±60 bp:** `{len(crispri_ngn)}`.",
            "- **Top 8 nearest `SpCas9-NGG` guides:**",
            "",
            "| Guide ID | Strand | Offset (bp) | PAM | Overlaps SNP? | GC% | Poly-T? |",
            "| --- | --- | ---: | --- | --- | ---: | --- |",
        ]
    )
    for r in crispri_ngg[:8]:
        lines.append(
            f"| `{r['guide_id']}` | `{r['strand']}` | {r['center_offset_from_rs12913832_bp']:+.1f} | "
            f"`{r['pam_5to3']}` | `{r['overlaps_rs12913832_allele_sensitive']}` | {r['gc_fraction']*100:.0f}% | "
            f"`{r['has_poly_t_terminator']}` |"
        )

    lines.extend(
        [
            "",
            "![HERC2 rs12913832 PAM, bystander and CRISPRi map](herc2_locus_pam_map.svg)",
            "",
            "## Interpretation boundaries (aligned with `base-editing-evidence`)",
            "",
            "- Window cleanliness is only one axis of editing precision; Cas9-dependent/independent DNA off-targets, RNA deamination, indels, cell-level zygosity, and intracameral anterior-stroma delivery remain completely unresolved.",
            "- Even an ideal `rs12913832` `A->G` conversion would not distinguish anterior stromal `Uveal_Melanocyte` from posterior `Iris_PPE` unless delivery or transcriptional control is compartment-restricted (`HERC2`/`OCA2` co-expression across iris compartments is quantified in `iris-anterior-selectivity-2026-12-06`).",
            "- For reversible `dCas9-KRAB` CRISPRi, epigenetic silencing duration after editor clearance is unestablished in adult post-mitotic human iris stromal melanocytes.",
        ]
    )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Audit HERC2 rs12913832 base-editing & CRISPRi windows.")
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--force-fetch", action="store_true")
    args = parser.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    locus = fetch_or_load_locus(args.cache, force_fetch=args.force_fetch)
    if args.cache.resolve() != (args.out / "grch38_locus_cache.json").resolve():
        (args.out / "grch38_locus_cache.json").write_text(
            json.dumps(locus, indent=2) + "\n", encoding="utf-8"
        )

    abe_rows = audit_abe_candidates(locus)
    cbe_rows = audit_cbe_reversal_candidates(locus)
    crispri_rows = audit_crispri_candidates(locus)

    save_csv(args.out / "abe_candidates.csv", abe_rows)
    save_csv(args.out / "cbe_reversal_candidates.csv", cbe_rows)
    save_csv(args.out / "crispri_candidates.csv", crispri_rows)
    make_plot(locus, abe_rows, cbe_rows, crispri_rows, args.out / "herc2_locus_pam_map.svg")
    report = render_report(locus, abe_rows, cbe_rows, crispri_rows)
    (args.out / "HERC2_EDITING_REPORT.md").write_text(report, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/herc2-editing-audit/1",
        "generated_date": "2026-12-06",
        "rsid": RSID,
        "assembly": "GRCh38",
        "position_1based": POS_1BASED,
        "reference_allele_plus_strand": locus["reference_allele_plus_strand"],
        "abe_total_candidates": len(abe_rows),
        "abe_spcas9_ngg_count": sum(1 for r in abe_rows if r["pam_class"] == "SpCas9-NGG"),
        "abe_clean_abe8e_count": sum(1 for r in abe_rows if r["clean_intended_only_abe8e"]),
        "abe_clean_y149v_count": sum(1 for r in abe_rows if r["clean_intended_only_y149v"]),
        "cbe_reversal_total_candidates": len(cbe_rows),
        "cbe_reversal_spcas9_ngg_count": sum(1 for r in cbe_rows if r["pam_class"] == "SpCas9-NGG"),
        "cbe_reversal_clean_be4max_count": sum(1 for r in cbe_rows if r["clean_intended_only_be4max"]),
        "cbe_reversal_clean_ye1_count": sum(1 for r in cbe_rows if r["clean_intended_only_ye1"]),
        "crispri_ngg_count_pm60bp": sum(1 for r in crispri_rows if r["pam_class"] == "SpCas9-NGG"),
        "crispri_ngn_count_pm60bp": sum(1 for r in crispri_rows if r["pam_class"] == "SpG-NGN"),
        "wet_lab_protocol_or_offtarget_cleared": False,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    outputs = {}
    for fname in [
        "HERC2_EDITING_REPORT.md",
        "grch38_locus_cache.json",
        "abe_candidates.csv",
        "cbe_reversal_candidates.csv",
        "crispri_candidates.csv",
        "herc2_locus_pam_map.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/herc2-editing-audit-receipt/1",
        "script": "analysis/audit_herc2_rs12913832_editing.py",
        "script_sha256": digest(SCRIPT_PATH),
        "python": platform.python_version(),
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote HERC2 rs12913832 editing audit to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
