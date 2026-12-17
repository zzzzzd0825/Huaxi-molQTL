#!/usr/bin/env python3
"""Figure 4g: Render AlphaFold 3 bovine MCU-EMRE structural panel against human PDB 6O5B."""
from __future__ import annotations

import itertools
import math
import os
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import pymupdf
from PIL import Image

PROJECT_ROOT = Path(os.environ.get("HUAXI_PROJECT_ROOT", "/path/to/huaxi-molqtl"))
AUX_ROOT = Path(os.environ.get("HUAXI_FIGURE_AUX_DIR", "/path/to/huaxi-molqtl/results/figures/aux"))
AUX_F4 = AUX_ROOT / "fig4_assets"
AF3_BASE = PROJECT_ROOT / "outputs" / "smdt1_structure" / "alphafold_models"
REF_CIF = AF3_BASE / "reference_seed31" / "fold_bovine_mcu4_reference4_full_seed31_20261110_model_0.cif"
ALT_CIF = AF3_BASE / "skip_seed31" / "fold_bovine_mcu4_skip4_full_seed31_20261110_model_0.cif"
OUT_DIR = Path(os.environ.get("HUAXI_FIG_OUT_DIR", str(PROJECT_ROOT / "results" / "figures")))
OUT_DIR.mkdir(parents=True, exist_ok=True)

MM_TO_IN = 1.0 / 25.4
COL_BLUE = "#1D78B5"
COL_SKY = "#7DD3FC"
COL_CRIM = "#E31A1C"
COL_PURP = "#6A3D9A"
COL_MCU = "#CBD5E1"

def parse_cif_atoms(cif_path: Path) -> list[dict]:
    headers: list[str] = []
    atoms: list[dict] = []
    in_atom = False
    with cif_path.open(encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.startswith("_atom_site."):
                headers.append(ln.strip())
                in_atom = True
                continue
            if in_atom and ln.startswith("ATOM "):
                toks = ln.split()
                d = dict(zip(headers, toks))
                ch = d.get("_atom_site.auth_asym_id") or d.get("_atom_site.label_asym_id")
                resseq = int(d["_atom_site.label_seq_id"])
                aname = d["_atom_site.label_atom_id"].strip('"')
                xyz = np.array([
                    float(d["_atom_site.Cartn_x"]),
                    float(d["_atom_site.Cartn_y"]),
                    float(d["_atom_site.Cartn_z"]),
                ], dtype=float)
                atoms.append({"ch": ch, "res": resseq, "name": aname, "xyz": xyz})
            elif in_atom and ln.startswith("#"):
                break
    return atoms

def prepare_canonical_pdbs() -> dict:
    ref_atoms = parse_cif_atoms(REF_CIF)
    alt_atoms = parse_cif_atoms(ALT_CIF)
    ref_ca = {(a["ch"], a["res"]): a["xyz"] for a in ref_atoms if a["name"] == "CA"}
    alt_ca = {(a["ch"], a["res"]): a["xyz"] for a in alt_atoms if a["name"] == "CA"}

    p_cc = np.mean([ref_ca[(c, r)] for c in "ABCD" for r in range(205, 231)], axis=0)
    p_ims = np.mean([ref_ca[(c, r)] for c in "ABCD" for r in range(258, 267)], axis=0)
    y_ax = p_ims - p_cc
    y_ax /= np.linalg.norm(y_ax)

    tm_ref = np.array([ref_ca[(c, r)] for c in "ABCD" for r in range(234, 285)])
    ctr_ref = tm_ref.mean(axis=0)
    x_raw = np.mean([ref_ca[("A", r)] for r in range(234, 285)], axis=0) - ctr_ref
    x_raw -= np.dot(x_raw, y_ax) * y_ax
    x_ax = x_raw / np.linalg.norm(x_raw)
    z_ax = np.cross(x_ax, y_ax)
    z_ax /= np.linalg.norm(z_ax)

    phi = math.radians(26.0)
    tilt = math.radians(7.0)
    B_can = np.vstack([x_ax, y_ax, z_ax])
    Ry = np.array([[math.cos(phi), 0.0, math.sin(phi)], [0.0, 1.0, 0.0], [-math.sin(phi), 0.0, math.cos(phi)]])
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(tilt), -math.sin(tilt)], [0.0, math.sin(tilt), math.cos(tilt)]])
    R_ref = Rx @ Ry @ B_can
    for a in ref_atoms:
        a["xyz"] = R_ref @ (a["xyz"] - ctr_ref)

    ref_ca_rot = {(a["ch"], a["res"]): a["xyz"] for a in ref_atoms if a["name"] == "CA"}
    tgt = np.array([ref_ca_rot[(c, r)] for c in "ABCD" for r in range(234, 285)])
    tgt_ctr = tgt.mean(axis=0)
    best = None
    for perm in itertools.permutations("ABCD"):
        mov = np.array([alt_ca[(c, r)] for c in perm for r in range(234, 285)])
        mov_ctr = mov.mean(axis=0)
        U, _, Vt = np.linalg.svd((mov - mov_ctr).T @ (tgt - tgt_ctr))
        d = np.ones(3)
        d[-1] = np.linalg.det(U @ Vt)
        R_perm = (U * d) @ Vt
        aligned = (mov - mov_ctr) @ R_perm + tgt_ctr
        rms = float(np.sqrt(np.mean(np.sum((aligned - tgt) ** 2, axis=1))))
        if best is None or rms < best[0]:
            best = (rms, R_perm.T, mov_ctr, perm)
    _, R_alt, ctr_alt, _ = best
    for a in alt_atoms:
        a["xyz"] = R_alt @ (a["xyz"] - ctr_alt) + tgt_ctr

    emre_tm_y = [a["xyz"][1] for a in ref_atoms if a["ch"] in "EFGH" and 65 <= a["res"] <= 84 and a["name"] == "CA"]
    vis_ref_xy = [a["xyz"] for a in ref_atoms if (a["ch"] in "ABCD" and 215 <= a["res"] <= 315) or a["ch"] in "EFGH"]
    vis_alt_xy = [a["xyz"] for a in alt_atoms if (a["ch"] in "ABCD" and 215 <= a["res"] <= 315) or a["ch"] in "EFGH"]
    all_xy = np.array(vis_ref_xy + vis_alt_xy)
    x_min, y_min, _ = all_xy.min(axis=0)
    x_max, y_max, _ = all_xy.max(axis=0)
    y_mid = 0.5 * (y_min + y_max)
    half_h = max(0.5 * (y_max - y_min), 0.5 * (x_max - x_min)) + 3.5
    return {
        "imm_y0": float(min(emre_tm_y)),
        "imm_y1": float(max(emre_tm_y)),
        "y_mid": float(y_mid),
        "half_h": float(half_h),
    }

def compose_clean_panel_g(meta: dict) -> None:
    plt.rcParams["font.family"] = "Arial"
    plt.rcParams["pdf.fonttype"] = 42

    y_mid = meta["y_mid"]
    half_h = meta["half_h"]
    y_world_bot = y_mid - half_h
    y_world_top = y_mid + half_h
    span_y = 2.0 * half_h

    fig_w_mm, fig_h_mm = 70.0, 52.4
    fig = plt.figure(figsize=(fig_w_mm * MM_TO_IN, fig_h_mm * MM_TO_IN), dpi=600)
    fig.patch.set_facecolor("white")

    y0_mol, h_mol = 0.165, 0.655
    w_sq_fig = (h_mol * fig_h_mm) / fig_w_mm
    x_ref_fig0 = 0.150
    x_alt_fig0 = 0.520

    ax_bg = fig.add_axes([0.005, y0_mol, 0.990, h_mol])
    ax_bg.set_facecolor("white")
    for sp in ax_bg.spines.values():
        sp.set_visible(False)
    ax_bg.set_xticks([])
    ax_bg.set_yticks([])
    ax_bg.set_xlim(0.005, 0.995)
    ax_bg.set_ylim(y_world_bot, y_world_top)

    imm0, imm1 = meta["imm_y0"], meta["imm_y1"]
    ax_bg.add_patch(Rectangle((0.205, imm0), 0.785, imm1 - imm0,
                              facecolor="#FEDFB8", edgecolor="none", alpha=0.30, zorder=2))
    ax_bg.plot([0.205, 0.990], [imm0, imm0], color="#D97706", linewidth=0.40, alpha=0.65, zorder=3)
    ax_bg.plot([0.205, 0.990], [imm1, imm1], color="#D97706", linewidth=0.40, alpha=0.65, zorder=3)

    ax_bg.text(0.008, imm1 + 0.15 * span_y, "Intermembrane\nspace", fontsize=5.45, fontweight="bold",
               fontfamily="Arial", color="#000000", ha="left", va="center", linespacing=1.22, zorder=50)
    ax_bg.text(0.008, 0.5 * (imm0 + imm1), "Inner\nmitochondrial\nmembrane", fontsize=5.45, fontweight="bold",
               fontfamily="Arial", color="#000000", ha="left", va="center", linespacing=1.18, zorder=50)
    ax_bg.text(0.008, imm0 - 0.14 * span_y, "Matrix", fontsize=5.45, fontweight="bold",
               fontfamily="Arial", color="#000000", ha="left", va="center", zorder=50)

    im_ref = Image.open(meta["png_ref"]).convert("RGBA")
    im_alt = Image.open(meta["png_alt"]).convert("RGBA")
    for x0_f, im_obj in [(x_ref_fig0, im_ref), (x_alt_fig0, im_alt)]:
        ax_m = fig.add_axes([x0_f, y0_mol, w_sq_fig, h_mol])
        ax_m.patch.set_alpha(0.0)
        ax_m.axis("off")
        ax_m.imshow(im_obj, extent=[0, 1, 0, 1], aspect="equal", interpolation="lanczos")

    ax_hdr = fig.add_axes([0.005, 0.825, 0.990, 0.165])
    ax_hdr.patch.set_alpha(0.0)
    ax_hdr.axis("off")
    ax_hdr.set_xlim(0.005, 0.995)
    ax_hdr.set_ylim(0.0, 1.0)
    ax_hdr.text(0.27, 0.55, "Reference (107 aa)\nFull-length (AF3 ipTM = 0.51)", fontsize=5.45, fontweight="bold",
                fontfamily="Arial", color="#000000", ha="center", va="center", linespacing=1.12)
    ax_hdr.text(0.77, 0.55, "Alternative (60 aa)\nTruncated (AF3 ipTM = 0.23)", fontsize=5.45, fontweight="bold",
                fontfamily="Arial", color="#000000", ha="center", va="center", linespacing=1.12)

    ax_leg = fig.add_axes([0.005, 0.005, 0.990, 0.155])
    ax_leg.set_xlim(0.0, 69.3)
    ax_leg.set_ylim(0.0, 8.1)
    ax_leg.set_aspect("equal")
    ax_leg.axis("off")

    row1 = [
        (0.5,  COL_MCU,  "MCU (215\u2013315)"),
        (23.0, COL_BLUE, "EMRE (6O5B)"),
        (46.0, COL_SKY,  "N-term 1\u201347"),
    ]
    row2 = [
        (0.5,  COL_PURP, "34 PDB 6O5B contacts (\u2264 5 \u00c5)"),
        (36.0, COL_CRIM, "Alternative 1\u201360 (frameshift)"),
    ]
    for y_r, items in [(5.8, row1), (2.0, row2)]:
        for xm, col, lbl in items:
            ax_leg.add_patch(FancyBboxPatch((xm, y_r - 0.80), 1.85, 1.60, boxstyle="square,pad=0",
                                            facecolor=col, edgecolor="#000000", linewidth=0.35))
            ax_leg.text(xm + 2.65, y_r, lbl, fontsize=5.45, fontweight="bold", fontfamily="Arial", color="#000000", ha="left", va="center")

    out_pdf = OUT_DIR / "Fig4g.pdf"
    fig.savefig(str(out_pdf), bbox_inches=None, pad_inches=0, facecolor="white")
    plt.close(fig)
    d = pymupdf.open(str(out_pdf))
    print(f"[PyMOL 3D Fig4 Clean OK] {out_pdf.name} imgs={len(d[0].get_images(full=True))}")
    d.close()

if __name__ == "__main__":
    meta = prepare_canonical_pdbs()
    meta["png_ref"] = AUX_F4 / "pymol_g1_ref.png"
    meta["png_alt"] = AUX_F4 / "pymol_g2_alt.png"
    compose_clean_panel_g(meta)
