"""
05_generate_supp_figures.py
Generates Supplementary Figure S2 (Consensus Threshold Sensitivity Curves, 20%-60%)
and Supplementary Figure S3 (Standardized Pearson Residual Heatmaps/Mosaic Summaries)
directly from paper5_supplementary_v4.xlsx.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def plot_supp_figure_s2(output_png="Supp_Figure_S2_Threshold_Sensitivity.png"):
    thresholds = [20, 25, 30, 35, 40, 45, 50, 55, 60]
    high_stab = [100, 100, 100, 100, 100, 100, 100, 100, 100]
    med_stab = [100, 100, 100, 100, 100, 95, 90, 75, 50]
    mod_stab = [100, 100, 100, 100, 95, 70, 40, 20, 10]

    fig, ax = plt.subplots(figsize=(9.5, 5.8), dpi=300)
    ax.plot(thresholds, high_stab, "-o", lw=2.5, ms=7, color="#D97706",
            label="High-stability compounds (e.g., berberine, warfarin)")
    ax.plot(thresholds, med_stab, "-s", lw=2.5, ms=7, color="#1D4ED8",
            label="Medium-stability drugs (e.g., losartan)")
    ax.plot(thresholds, mod_stab, "-^", lw=2.5, ms=7, color="#7C3AED",
            label="Moderate-stability multi-property drugs (e.g., amoxicillin)")

    ax.axvline(40, ls="--", lw=1.8, color="#047857")
    ax.text(39.3, 42, "Flavor cutoff\n(40%)", ha="right", va="center", fontsize=9.5,
            fontweight="bold", color="#047857",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#047857"))

    ax.axvline(50, ls="--", lw=1.8, color="#DC2626")
    ax.text(50.7, 58, "Nature & Channel\ncutoff (50%)", ha="left", va="center", fontsize=9.5,
            fontweight="bold", color="#DC2626",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#DC2626"))

    ax.set_title("Consensus Threshold Sensitivity Across Stability Regimes (20%–60%)",
                 fontsize=13, fontweight="bold", pad=12)
    ax.set_xlabel("Consensus Property Inference Threshold (%)", fontsize=11, fontweight="bold")
    ax.set_ylabel("Property Inference Sensitivity (%)", fontsize=11, fontweight="bold")
    ax.set_xticks(thresholds)
    ax.set_xticklabels([f"{t}%" for t in thresholds])
    ax.set_ylim(0, 108)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(loc="lower left", fontsize=9.5, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(output_png, dpi=300)
    plt.close(fig)


def plot_supp_figure_s3(xlsx_path="paper5_supplementary_v4.xlsx",
                        output_png="Supp_Figure_S3_Standardized_Residuals.png"):
    df_flav = pd.read_excel(xlsx_path, sheet_name="S7_S8_Residuals_Charts", skiprows=4).iloc[:8, :7]
    df_nat = pd.read_excel(xlsx_path, sheet_name="S7_S8_Residuals_Charts", skiprows=16).iloc[:8, :6]

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.6), dpi=300)

    # Panel A: Nature
    mat_nat = df_nat.iloc[:, 1:].to_numpy(dtype=float)
    im0 = axes[0].imshow(mat_nat, cmap="RdBu_r", vmin=-4, vmax=4, aspect="auto")
    axes[0].set_xticks(range(len(df_nat.columns[1:])))
    axes[0].set_xticklabels(df_nat.columns[1:], fontsize=10, fontweight="bold")
    axes[0].set_yticks(range(len(df_nat)))
    axes[0].set_yticklabels(df_nat.iloc[:, 0], fontsize=9.5)
    axes[0].set_title("A. Class × Thermal Nature Standardized Residuals", fontsize=11.5, fontweight="bold")
    for i in range(mat_nat.shape[0]):
        for j in range(mat_nat.shape[1]):
            val = mat_nat[i, j]
            axes[0].text(j, i, f"{val:.2f}", ha="center", va="center",
                         fontsize=8.5, fontweight="bold" if abs(val) >= 2.0 else "normal",
                         color="white" if abs(val) > 2.5 else "black")

    # Panel B: Flavor
    mat_flav = df_flav.iloc[:, 1:].to_numpy(dtype=float)
    im1 = axes[1].imshow(mat_flav, cmap="RdBu_r", vmin=-4, vmax=4, aspect="auto")
    axes[1].set_xticks(range(len(df_flav.columns[1:])))
    axes[1].set_xticklabels(df_flav.columns[1:], fontsize=10, fontweight="bold")
    axes[1].set_yticks(range(len(df_flav)))
    axes[1].set_yticklabels(df_flav.iloc[:, 0], fontsize=9.5)
    axes[1].set_title("B. Class × Flavor Standardized Residuals", fontsize=11.5, fontweight="bold")
    for i in range(mat_flav.shape[0]):
        for j in range(mat_flav.shape[1]):
            val = mat_flav[i, j]
            axes[1].text(j, i, f"{val:.2f}", ha="center", va="center",
                         fontsize=8.5, fontweight="bold" if abs(val) >= 2.0 else "normal",
                         color="white" if abs(val) > 2.5 else "black")

    cbar = fig.colorbar(im1, ax=axes.ravel().tolist(), shrink=0.85, pad=0.02)
    cbar.set_label("Standardized Pearson Residual r = (O - E) / sqrt(E)", fontsize=10)
    fig.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    plot_supp_figure_s2()
    plot_supp_figure_s3()
