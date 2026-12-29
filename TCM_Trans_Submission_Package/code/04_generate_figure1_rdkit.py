"""
04_generate_figure1_rdkit.py
Generates Figure 1 (TCM-Trans Computational Workflow) at 300 DPI using
RDKit 2D molecular structure rendering and Matplotlib vector layout.
"""
import io
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from rdkit import Chem
from rdkit.Chem import Draw, AllChem

def mol_to_rgba(smiles: str, size=(420, 220)):
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    drawer = Draw.MolDraw2DCairo(size[0], size[1])
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.2
    opts.clearBackground = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return np.array(Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA"))

def build_figure1(output_png="Figure1_TCM_Trans_Workflow.png"):
    warfarin_smi = "CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O"
    coumarin_smi = "O=c1ccc2ccccc2o1"
    pongamol_smi = "COc1c2ccoc2ccc1C(=O)/C=C(\\O)c1ccccc1"

    img_warfarin = mol_to_rgba(warfarin_smi, (440, 210))
    img_coumarin = mol_to_rgba(coumarin_smi, (290, 200))
    img_pongamol = mol_to_rgba(pongamol_smi, (360, 200))

    fig, ax = plt.subplots(figsize=(16, 9.2), dpi=300)
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 9.2)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    ax.text(8.0, 8.85, "TCM-Trans Computational Workflow: Translating Western Pharmaceuticals into TCM Properties",
            ha="center", va="center", fontsize=15.5, fontweight="bold", color="#1B263B")
    ax.text(8.0, 8.50, "Reproducible cheminformatic pipeline linking HERB 2.0 chemical similarity (N = 30,964) to Chinese Pharmacopoeia consensus",
            ha="center", va="center", fontsize=11, color="#415A77")

    def draw_panel(x, y, w, h, header_color, bg_color, border_color, title, bullets):
        card = patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.18",
                                      facecolor=bg_color, edgecolor=border_color, linewidth=1.6, zorder=1)
        ax.add_patch(card)
        hdr_h = 0.50
        hdr = patches.FancyBboxPatch((x, y + h - hdr_h), w, hdr_h, boxstyle="round,pad=0.04,rounding_size=0.18",
                                     facecolor=header_color, edgecolor=border_color, linewidth=1.4, zorder=2)
        ax.add_patch(hdr)
        ax.add_patch(patches.Rectangle((x - 0.04, y + h - hdr_h - 0.04), w + 0.08, 0.22,
                                       facecolor=header_color, edgecolor="none", zorder=2))
        ax.text(x + 0.16, y + h - hdr_h / 2, title, ha="left", va="center",
                fontsize=11.5, fontweight="bold", color="white", zorder=3)
        curr_y = y + h - hdr_h - 0.25
        for b in bullets:
            ax.text(x + 0.16, curr_y, b, ha="left", va="top", fontsize=9.6, color="#1D2D44", zorder=3, linespacing=1.30)
            curr_y -= (0.27 + 0.20 * b.count("\n"))

    draw_panel(0.35, 4.65, 4.75, 3.55, "#1E40AF", "#F8FAFC", "#93C5FD",
               "A  Query Drug Input & Featurization",
               ["• Canonical parent SMILES (PubChem)",
                "• Neutralize salts & strip hydrates",
                "• 2D Atom-Pair fingerprints (ChemmineR)",
                "• Physicochemical vector: logP, HBD, HBA"])
    ax.add_artist(AnnotationBbox(OffsetImage(img_warfarin, zoom=0.41), (2.72, 5.66),
                               frameon=True, bboxprops=dict(boxstyle="round,pad=0.22", fc="white", ec="#CBD5E1", lw=1.0), zorder=4))
    ax.text(2.72, 4.79, "Query Example: Warfarin (C19H16O4, RDKit 2D)", ha="center", va="center",
            fontsize=8.6, fontweight="bold", color="#1E40AF", zorder=5)

    draw_panel(5.625, 4.65, 4.75, 3.55, "#0F766E", "#F0FDFA", "#5EEAD4",
               "B  HERB 2.0 Chemical Space Scoring",
               ["• Reference pool: 44,595 → 30,964 unique\n  small-molecule constituents (MW < 1,000 Da)",
                "• Structural Tanimoto: S_struct (Atom-Pair)",
                "• Physicochemical: S_phys = 1 / (1 + d_norm)",
                "• Combined similarity (ablation-verified):\n  S_combined = 0.70 × S_struct + 0.30 × S_phys",
                "• Macromolecule filter (CV > 20% → S_phys > 0.60)"])

    draw_panel(10.90, 4.65, 4.75, 3.55, "#047857", "#ECFDF5", "#6EE7B7",
               "C  Top-K Neighbor Ranking",
               ["• Rank constituents by S_combined (self-excluded)",
                "• Primary consensus pool: Top K = 10",
                "• Stability & ablation: K ∈ {1..30}; Top 20 & 30",
                "• Top warfarin analogs: #1 Coumarins (0.785),\n  #2 Pongamol (0.637), #3 Vulpinic acid (0.636)"])
    ax.add_artist(AnnotationBbox(OffsetImage(img_coumarin, zoom=0.39), (12.10, 5.56),
                               frameon=True, bboxprops=dict(boxstyle="round,pad=0.2", fc="white", ec="#CBD5E1", lw=1.0), zorder=4))
    ax.add_artist(AnnotationBbox(OffsetImage(img_pongamol, zoom=0.37), (14.45, 5.56),
                               frameon=True, bboxprops=dict(boxstyle="round,pad=0.2", fc="white", ec="#CBD5E1", lw=1.0), zorder=4))
    ax.text(12.10, 4.79, "Coumarin (RDKit)", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#047857", zorder=5)
    ax.text(14.45, 4.79, "Pongamol (RDKit)", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#047857", zorder=5)

    draw_panel(0.35, 0.45, 4.75, 3.45, "#6D28D9", "#F5F3FF", "#C4B5FD",
               "D  Source Herb Provenance Mapping",
               ["• Cross-database constituent–herb resolution:\n  HERB 2.0, TCMSP, YaTCM & literature",
                "• Parent InChIKey-14 deduplication",
                "• Documented warfarin neighbor sources:\n  – Fraxinus rhynchophylla (Qin Pi, 秦皮)\n  – Melilotus officinalis (Bi Han Cao, 辟汗草)\n  – Dalbergia / Tephrosia species"])

    draw_panel(5.625, 0.45, 4.75, 3.45, "#B45309", "#FFFBEB", "#FCD34D",
               "E  Pharmacopeial Consensus Aggregation",
               ["• Retrieve Chinese Pharmacopoeia (2020) labels",
                "• Threshold-based majority consensus (Top 10):\n  – Thermal Nature (性): ≥ 50% threshold\n  – Flavor (味): ≥ 40% threshold (multi-flavor)\n  – Channel Entry (歸經): ≥ 50% threshold\n  – TCM Toxicity Grade: rounded mean (0–4)",
                "• Verified via 765 LOO perturbation trials"])

    draw_panel(10.90, 0.45, 4.75, 3.45, "#991B1B", "#FEF2F2", "#FCA5A5",
               "F  Hypothesis-Generating TCM Output",
               ["• Warfarin Consensus Hypothesis:\n  – Nature: Cold (寒, 9/10 neighbors)\n  – Flavor: Bitter (苦, 10/10 neighbors)\n  – Channels: Liver (10/10), Spleen (7/10),\n    Kidney (7/10), Heart (6/10)\n  – Inferred Category: Blood-breaking (破血)",
                "• Scaled to 150 HADF & comparator drugs"])

    arrow_kw = dict(arrowstyle="-|>,head_width=0.35,head_length=0.45", lw=2.2, color="#334155", zorder=6)
    ax.annotate("", xy=(5.55, 6.42), xytext=(5.16, 6.42), arrowprops=arrow_kw)
    ax.annotate("", xy=(10.83, 6.42), xytext=(10.44, 6.42), arrowprops=arrow_kw)
    ax.annotate("", xy=(5.55, 2.18), xytext=(5.16, 2.18), arrowprops=arrow_kw)
    ax.annotate("", xy=(10.83, 2.18), xytext=(10.44, 2.18), arrowprops=arrow_kw)
    ax.plot([13.275, 13.275, 2.725, 2.725], [4.58, 4.25, 4.25, 4.02], ls="--", lw=1.8, color="#475569", zorder=5)
    ax.annotate("", xy=(2.725, 3.94), xytext=(2.725, 4.08), arrowprops=arrow_kw)

    plt.tight_layout(pad=0.2)
    fig.savefig(output_png, dpi=300)
    plt.close(fig)

if __name__ == "__main__":
    build_figure1()
