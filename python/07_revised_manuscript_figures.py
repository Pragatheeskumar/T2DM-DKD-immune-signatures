"""Redraws manuscript Figures 4, 5, 6, 7 and 10 (value-labelled, 600 dpi) from the saved R outputs."""
import os, sys
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import spearmanr, pearsonr

for f in ["LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSans-Italic.ttf"]:
    p = "/usr/share/fonts/truetype/liberation/" + f
    if os.path.exists(p):
        fm.fontManager.addfont(p)
plt.rcParams.update({"font.family": next((f for f in ["Liberation Sans", "Arial"] if f in {x.name for x in fm.fontManager.ttflist}), "DejaVu Sans"), "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.8, "xtick.major.width": 0.8,
                     "ytick.major.width": 0.8, "savefig.dpi": 600, "pdf.fonttype": 42})

# Usage: python 07_revised_manuscript_figures.py <project_root> [output_dir]
# <project_root> contains T2D/T2DM_DEG_Results, DKD/DKD_AdvancedControl_Results_Run01 and
# Integration_Stage06_AdvancedControl_Run01 (outputs of the R scripts).
U = (sys.argv[1] if len(sys.argv) > 1 else ".").rstrip("/\\") + "/"
T2, DK = U + "T2D/T2DM_DEG_Results/", U + "DKD/DKD_AdvancedControl_Results_Run01/"
OUT = (sys.argv[2] if len(sys.argv) > 2 else "figures_out").rstrip("/\\") + "/"
os.makedirs(OUT, exist_ok=True)
ORANGE, BLUE, GREY, AMBER = "#D55E00", "#0072B2", "#BEBEBE", "#E69F00"
INK, SUB = "#1A1A1A", "#4D4D4D"
PANEL = {"Panel_Antigen_presentation": "Antigen presentation",
         "Panel_Leukocyte_activation": "Leukocyte activation", "Panel_Complement": "Complement",
         "Panel_Interferon_response": "Interferon response",
         "Panel_Chemokines_Receptors": "Chemokines and receptors",
         "Panel_Adaptive_B_cell_Ig": "Adaptive B-cell and immunoglobulin",
         "Panel_Innate_sensing_inflammasome": "Innate sensing and inflammasome",
         "Panel_Cytokines_Interleukins": "Cytokines and interleukins",
         "Panel_Adaptive_T_cell": "Adaptive T-cell immunity",
         "Panel_Acute_phase_inflammatory_mediators": "Acute-phase inflammatory mediators",
         "Panel_TNF_NFkB_signalling": "TNF and NF-κB signaling"}


def fmt_q(q):
    if q >= 0.001:
        return f"{q:.3f}"
    m, e = f"{q:.1e}".split("e")
    return f"{m}×10$^{{{int(e)}}}$"


def header(fig, title, subtitle=None, foot=None):
    fig.text(0.012, 0.975, title, fontsize=11, fontweight="bold", color=INK, va="top")
    if subtitle:
        fig.text(0.012, 0.915, subtitle, fontsize=8.5, color=SUB, va="top")
    if foot:
        fig.text(0.012, 0.015, foot, fontsize=7, color=SUB, va="bottom")


# ---------------- Figure 4: sensitivity concordance ----------------
def sens_panel(ax, prim, sens, title, rho_w, r_lfc):
    m = prim[["GeneID", "log2FoldChange", "DEG_primary"]].merge(
        sens[["GeneID", "log2FoldChange", "DEG_primary"]], on="GeneID", suffixes=("_p", "_s")).dropna()
    p, s = m.DEG_primary_p.astype(bool), m.DEG_primary_s.astype(bool)
    cats = [("Neither", ~p & ~s, GREY), ("Sensitivity only", ~p & s, AMBER),
            ("Primary only", p & ~s, BLUE), ("Both", p & s, ORANGE)]
    for lab, msk, col in cats:
        ax.scatter(m.log2FoldChange_p[msk], m.log2FoldChange_s[msk], s=1.2, c=col, lw=0,
                   rasterized=True, label=f"{lab} (n = {int(msk.sum()):,})")
    lim = [min(m.log2FoldChange_p.min(), m.log2FoldChange_s.min()) - 0.3,
           max(m.log2FoldChange_p.max(), m.log2FoldChange_s.max()) + 0.3]
    ax.plot(lim, lim, ls="--", c="black", lw=0.8)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_title(title, fontsize=9.5, fontweight="bold")
    ax.text(0.03, 0.97, f"Spearman ρ (Wald) = {rho_w:.3f}\nPearson r (log$_2$FC) = {r_lfc:.3f}\n"
            f"Primary DEGs in both: {int((p & s).sum()):,}",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlabel("log$_2$FC, primary model (~ group)")
    ax.legend(loc="lower right", fontsize=7, markerscale=5, frameon=False, handletextpad=0.2)
    return m


def fig4():
    pr = pd.read_csv(T2 + "02_DEG/tables/T2DM_DEG_full.csv")
    s1 = pd.read_csv(T2 + "03_sensitivity/tables/T2DM_DEG_full_S1_batch_adjusted.csv")
    s2 = pd.read_csv(T2 + "03_sensitivity/tables/T2DM_DEG_full_S2_ins_filtered_subset.csv")
    con = pd.read_csv(T2 + "03_sensitivity/tables/T2DM_sensitivity_concordance.csv")
    fig, axs = plt.subplots(1, 2, figsize=(734 / 72, 403 / 72))
    for ax, s, row, t in [(axs[0], s1, 0, "S1: library-preparation date + group"),
                         (axs[1], s2, 1, "S2: INS-filtered subset (~ group)")]:
        sens_panel(ax, pr, s, t, con.spearman_rho_Wald[row], con.pearson_r_log2FC[row])
    axs[0].set_ylabel("log$_2$FC, sensitivity model")
    header(fig, "Robustness of T2DM effect sizes to model choice",
           "Each point is a gene tested in both models; dashed line = identity",
           "Concordance statistics as in Table 9. Spearman ρ uses signed Wald statistics; Pearson r uses log$_2$FC. "
           "Primary DEG = BH-adjusted p < 0.05 and |log$_2$FC| ≥ 0.58 in each model.")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.84, bottom=0.14, wspace=0.18)
    fig.savefig(OUT + "F4A.png"); plt.close(fig)

    pr = pd.read_csv(DK + "02_DEG/tables/DKD_advanced_vs_control_full.csv")
    s1 = pd.read_csv(DK + "03_sensitivity/tables/DKD_advanced_vs_control_full_S1_suffix_adjusted.csv")
    s4 = pd.read_csv(DK + "03_sensitivity/tables/DKD_advanced_vs_control_full_S4_suffix_matched_advanced_vs_control.csv")
    con = pd.read_csv(DK + "03_sensitivity/tables/sensitivity_concordance.csv")
    fig, axs = plt.subplots(1, 2, figsize=(734 / 72, 432 / 72))
    for ax, s, row, t in [(axs[0], s1, 0, "S1: title suffix + group (diagnostic)"),
                         (axs[1], s4, 1, "S4: suffix A only; 21 cases vs 2 controls")]:
        sens_panel(ax, pr, s, t, con.spearman_wald[row], con.pearson_log2FC[row])
    axs[0].set_ylabel("log$_2$FC, sensitivity model")
    header(fig, "Robustness of advanced-DKD effect sizes to model choice",
           "Each point is a gene tested in both models (27,456 genes); dashed line = identity",
           "Concordance statistics as in Table 9. Spearman ρ uses signed Wald statistics; Pearson r uses log$_2$FC. "
           "S4 contains only two controls and is diagnostic, not validation.")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.85, bottom=0.13, wspace=0.18)
    fig.savefig(OUT + "F4B.png"); plt.close(fig)


# ---------------- Figure 5: pathway counts by category ----------------
CATS = [("Inflammatory_response", "Inflammatory response"), ("Cytokine_chemokine", "Cytokine/chemokine"),
        ("Complement_innate_immunity", "Complement/innate immunity"),
        ("Antigen_presentation", "Antigen presentation"), ("Leukocyte_activation", "Leukocyte activation"),
        ("Interferon_response", "Interferon response"), ("NFkB_TNF", "NF-κB/TNF"),
        ("Adaptive_immune", "Adaptive immunity")]


def fig5(path, tissue, grp, out, foot):
    d = pd.read_csv(path).set_index("category")
    meth = [("ssGSEA", "ssGSEA_higher", "ssGSEA_lower"), ("GSVA", "GSVA_higher", "GSVA_lower"),
            ("GSEA", "GSEA_positive_NES", "GSEA_negative_NES"), ("ORA (DEG lists)", "ORA_up_sets", "ORA_down_sets")]
    fig, axs = plt.subplots(1, 4, figsize=(820 / 72, 331 / 72), sharey=True)
    y = np.arange(len(CATS))[::-1]
    for ax, (mt, hi, lo) in zip(axs, meth):
        up = np.array([d.loc[c, hi] for c, _ in CATS]); dn = np.array([d.loc[c, lo] for c, _ in CATS])
        ax.barh(y, up, color=ORANGE, height=0.68, label=f"Higher in {grp}")
        ax.barh(y, -dn, color=BLUE, height=0.68, label=f"Lower in {grp}")
        xmax = max(up.max(), 1)
        for yi, u, dd in zip(y, up, dn):
            ax.text(u + xmax * 0.02, yi, str(int(u)), va="center", fontsize=7, color=INK)
            if dd > 0:
                ax.text(-dd - xmax * 0.02, yi, str(int(dd)), va="center", ha="right", fontsize=7, color=BLUE)
        lo_lim = -max(dn.max(), 1) - xmax * 0.14
        ax.set_xlim(lo_lim, xmax * 1.2)
        ax.axvline(0, c="black", lw=0.8)
        ax.set_title(mt, fontsize=9.5, fontweight="bold")
        ax.tick_params(axis="y", length=0)
        ax.set_xticks([t for t in ax.get_xticks() if t >= 0 and t <= xmax * 1.2])
    axs[0].set_yticks(y); axs[0].set_yticklabels([n for _, n in CATS])
    fig.supxlabel("FDR-significant pathways (count; ORA: up-list vs down-list)", fontsize=9, y=0.11)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(0.6, 0.035))
    header(fig, f"Dysregulated immune and inflammatory pathways in {tissue}, by category",
           "Counts of BH-significant pathways in each method; categories overlap (a pathway can match more than one)",
           foot)
    fig.subplots_adjust(left=0.15, right=0.99, top=0.82, bottom=0.25, wspace=0.12)
    fig.savefig(OUT + out); plt.close(fig)


# ---------------- Figures 6 & 7: curated panels ----------------
def panel_bar(df, valcol, qcol, xlabel, title, grp, out, size, foot):
    df = df.copy(); df["lab"] = df.pathway.map(PANEL)
    df = df.sort_values(valcol)
    fig, ax = plt.subplots(figsize=size)
    sig = df[qcol] < 0.05
    cols = np.where(sig, ORANGE, GREY)
    y = np.arange(len(df))
    ax.barh(y, df[valcol], color=cols, height=0.7)
    xmax = df[valcol].max()
    for yi, v, q, sg in zip(y, df[valcol], df[qcol], sig):
        vs = f"{v:.3f}" if xmax < 1 else f"{v:.2f}"
        ax.text(v + xmax * 0.012, yi, f"{vs}   (q = {fmt_q(q)})" + ("" if sg else ", n.s."),
                va="center", fontsize=7.3, color=INK)
    ax.set_yticks(y); ax.set_yticklabels(df.lab); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, xmax * 1.42); ax.axvline(0, c="black", lw=0.8)
    ax.set_xlabel(xlabel)
    from matplotlib.patches import Patch
    ax.legend([Patch(color=ORANGE), Patch(color=GREY)], [f"Higher in {grp} (BH q < 0.05)", "Not significant"],
              loc="lower right", frameon=False, fontsize=7.5)
    header(fig, title, None, foot)
    fig.subplots_adjust(left=0.30, right=0.985, top=0.9, bottom=0.2)
    fig.savefig(OUT + out); plt.close(fig)


def fig6_7():
    t = pd.read_csv(T2 + "06_ssGSEA/tables/T2DM_ssGSEA_comparison.csv"); t = t[t.collection == "Immune_panel"]
    d = pd.read_csv(DK + "06_ssGSEA/tables/advanced_vs_control/DKD_advanced_vs_control_ssGSEA_comparison.csv")
    d = d[d.collection == "Immune_panel"]
    panel_bar(t, "score_diff_T2D_minus_ND", "padj_BH", "Mean ssGSEA score difference (T2DM − non-diabetic)",
              "ssGSEA: curated immune panels in T2DM islets", "T2DM", "F6A.png", (612 / 72, 288 / 72),
              "limma on ssGSEA scores; n = 39 T2DM, 18 non-diabetic; BH within collection. Labels: score difference and BH q.")
    panel_bar(d, "score_diff", "padj_BH", "Mean ssGSEA score difference (advanced DKD − control)",
              "ssGSEA: curated immune panels in advanced-DKD kidney", "advanced DKD", "F6B.png", (612 / 72, 288 / 72),
              "limma on ssGSEA scores; n = 21 advanced DKD, 9 controls; BH within collection. Labels: score difference and BH q.")
    t = pd.read_csv(T2 + "07_GSEA/tables/T2DM_GSEA_Immune_panel.csv")
    d = pd.read_csv(DK + "07_GSEA/tables/advanced_vs_control/DKD_advanced_vs_control_GSEA_Immune_panel.csv")
    panel_bar(t, "NES", "padj_BH", "Normalized enrichment score (NES; positive = higher in T2DM)",
              "GSEA: curated immune panels in T2DM islets", "T2DM", "F7A.png", (612 / 72, 305 / 72),
              "fgsea multilevel on the full DESeq2 signed-Wald ranking (18,956 genes); BH within collection. Labels: NES and BH q.")
    panel_bar(d, "NES", "padj_BH", "Normalized enrichment score (NES; positive = higher in advanced DKD)",
              "GSEA: curated immune panels in advanced-DKD kidney", "advanced DKD", "F7B.png", (612 / 72, 288 / 72),
              "fgsea multilevel on the full DESeq2 signed-Wald ranking (26,330 genes); BH within collection. Labels: NES and BH q.")


# ---------------- Figure 10: module class by gene class ----------------
def fig10():
    d = pd.read_csv(U + "Integration_Stage06_AdvancedControl_Run01/13_cross_disease/tables/module_class_by_gene_class.csv")
    rows = ["Immune module in both", "Immune module in T2DM only", "Immune module in DKD only",
            "Disease-associated immune module, not accepted for gene support",
            "Disease-associated module, not immune-enriched", "Not in a disease-associated module"]
    rlab = ["Immune module in both", "Immune module in T2DM only", "Immune module in DKD only",
            "Disease-associated immune module,\nnot accepted for gene support",
            "Disease-associated module,\nnot immune-enriched", "Not in a disease-associated module"]
    gcls = [("Shared, concordant", "Shared, concordant", "#CC79A7"), ("Shared, discordant", "Shared, discordant", "#F0E442"),
            ("Partially supported", "Partially supported", AMBER),
            ("T2DM-only significant (direction not shared)", "T2DM-only significant", "#56B4E9"),
            ("DKD-only significant (direction not shared)", "DKD-only significant", "#009E73"),
            ("Not significant in either", "Not significant in either", "#D9D9D9")]
    p = d.pivot(index="module_class", columns="gene_class", values="n_genes").reindex(rows).fillna(0)
    fig, ax = plt.subplots(figsize=(576 / 72, 316 / 72))
    y = np.arange(len(rows))[::-1]; left = np.zeros(len(rows))
    tot = p[[g for g, _, _ in gcls]].sum(axis=1).values
    last_small = {}
    for g, lab, col in gcls:
        v = p[g].values
        ax.barh(y, v, left=left, color=col, height=0.56, label=lab, edgecolor="white", linewidth=0.6)
        for k, (yi, l0, vi) in enumerate(zip(y, left, v)):
            if 0 < vi < 12:
                xs = l0 + vi / 2
                if xs - last_small.get(k, -99) < 11:
                    xs = last_small[k] + 11
                ax.text(xs, yi + 0.42, str(int(vi)), ha="center", va="center", fontsize=6, color=INK)
                last_small[k] = xs
            if vi >= 12:
                ax.text(l0 + vi / 2, yi, str(int(vi)), ha="center", va="center", fontsize=6.5,
                        color="white" if col in ("#009E73", "#CC79A7") else INK)
        left += v
    for yi, tt in zip(y, tot):
        ax.text(tt + 6, yi, f"n = {int(tt)}", va="center", fontsize=7, color=SUB)
    ax.set_yticks(y); ax.set_yticklabels(rlab, fontsize=8); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, tot.max() * 1.13)
    ax.set_xlabel("Genes present in both networks (1,618-gene common-network universe)", fontsize=8.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.36, -0.2), ncol=3, frameon=False, fontsize=7,
              title="Cross-disease DEG class", title_fontsize=7.5, handlelength=1.2, columnspacing=1.0)
    header(fig, "WGCNA-supported integration: module class by DEG class",
           "Immune module = FDR-associated, immune-enriched, not-unstable module with gene kME ≥ 0.50; "
           "numbers give genes per segment",
           "Both networks are exploratory; the DKD network uses 30 advanced-DKD/control samples. Module support is not validation.")
    fig.subplots_adjust(left=0.30, right=0.985, top=0.86, bottom=0.33)
    fig.savefig(OUT + "F10.png"); plt.close(fig)
    return p, tot


if __name__ == "__main__":
    fig4()
    fig5(T2 + "11_signature/tables/T2DM_immune_inflammatory_category_dysregulation.csv", "T2DM islets", "T2DM", "F5A.png",
         "T2DM (GSE164416): 18,956 tested genes; DEG = BH-adjusted p < 0.05 and |log$_2$FC| ≥ 0.58. Bar labels are pathway counts.")
    fig5(DK + "11_signature/tables/DKD_immune_inflammatory_category_dysregulation.csv", "advanced-DKD kidney biopsies",
         "advanced DKD", "F5B.png",
         "DKD (GSE142025), advanced vs control: 26,330 tested genes; DEG = BH-adjusted p < 0.05 and |log$_2$FC| ≥ 0.58. Bar labels are pathway counts.")
    fig6_7()
    print(fig10())
