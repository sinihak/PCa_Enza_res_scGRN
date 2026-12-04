import pandas as pd         
import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from statsmodels.stats.multitest import multipletests
from scipy import stats
from pathlib import Path
datadir = Path.cwd() 

# The normalized data contains the confluence values across time points (0 - 96h) normalized to time point 0 (per technical replicate/sample) 
# # The normalized data contains the raw confluence values across time points (0 - 96h)

normalized_br1 = pd.read_csv(f'{datadir}/sox4_incucyte_proliferation_results_normalized_confluence_09102026.csv', sep=';',decimal=",")
unnormalized_br1 = pd.read_csv(f'{datadir}/sox4_incucyte_proliferation_results_unnormalized_confluence_09102026.csv', sep=';', decimal=",")
normalized_br2 = pd.read_csv(f'{datadir}/sox4_incucyte_proliferation_results_normalized_confluence_26102026.csv', sep=';',decimal=",")
unnormalized_br2 = pd.read_csv(f'{datadir}/sox4_incucyte_proliferation_results_unnormalized_confluence_26102026.csv', sep=';', decimal=",")


condition_colors = {
    "LNCaP_DMSO": "#2F629C",
    "LNCaP_Enza10": "#C96F20",
    "ResA_Enza10": "#3E6B51",
    "LAPC4_DMSO": "#2F629C",
    "LAPC4_Enza10": "#C96F20",
    "LAPC4EnzaR_Enza10": "#3E6B51",
    "PC3": "#3E6B51"
}

celllines = [
    "LNCaP_DMSO",
    "LNCaP_Enza10",
    "ResA_Enza10",
    "LAPC4_DMSO",
    "LAPC4_Enza10",
    "LAPC4EnzaR_Enza10",
    "PC3",
]

# corresponding parental lines of each sample
parent_map = {
    "LNCaP_DMSO": "LNCaP",
    "LNCaP_Enza10": "LNCaP",
    "ResA_Enza10": "LNCaP",
    "LAPC4_DMSO": "LAPC4",
    "LAPC4_Enza10": "LAPC4",
    "LAPC4EnzaR_Enza10": "LAPC4",
    "PC3":"PC3",
}


data_dict = {}

conditions = {
    "normalized_br1": normalized_br1, 
    "unnormalized_br1": unnormalized_br1,
    "normalized_br2": normalized_br2,
    "unnormalized_br2": unnormalized_br2,
}


celllines = [
    "LNCaP_DMSO",
    "LNCaP_Enza10",
    "ResA_Enza10",
    "LAPC4_DMSO",
    "LAPC4_Enza10",
    "LAPC4EnzaR_Enza10",
    "PC3",
]

cell_groups = {
    "parental": ['LNCaP_DMSO','LNCaP_Enza10','LAPC4_DMSO','LAPC4_Enza10'],
    "resistant": ['ResA_Enza10','LAPC4EnzaR_Enza10', 'PC3'],
}
siRNAs = ["CTRL", "SOX4"]

# process data to long format

for name, df in conditions.items():
    long = df.melt(
        id_vars="Elapsed",
        var_name="Sample",
        value_name="Confluence"
    )
    parts = long["Sample"].str.rsplit("_", n=3, expand=True)
    long["Cellline"] = parts[0] + '_' + parts[1]
    long["Treatment"] = parts[1]
    long["siRNA"] = parts[2]
    long["Replicate"] = parts[3].astype(int)
    long["Batch"] = name.split("_")[1]
    # keep the Enza 10 µM samples
    long = long[long["Cellline"].str.contains("10", na=False)]
    data_dict[name] = long

normalized = {k: data_dict[k] for k in ['normalized_br1','normalized_br2']}
unnormalized = {k: data_dict[k] for k in ['unnormalized_br1','unnormalized_br2']}

normalized_df = pd.concat(normalized, names=["Condition", None]).reset_index(level="Condition")
unnormalized_df = pd.concat(unnormalized, names=["Condition", None]).reset_index(level="Condition")


normalized_df["Parental"] = normalized_df["Cellline"].map(parent_map)
unnormalized_df["Parental"] = unnormalized_df["Cellline"].map(parent_map)

parents = ["LNCaP", "LAPC4"]

# Calculate mean and SD across replicates
normalized_summary = (
    normalized_df
    .groupby(["Elapsed", "Cellline", "siRNA", "Batch"]) # within batch
    .agg(
        mean=("Confluence", "mean"),
        sd=("Confluence", "std")
    )
    .reset_index()
)

unnormalized_summary = (
    unnormalized_df
    .groupby(["Elapsed", "Cellline", "siRNA", "Batch"]) # within batch
    .agg(
        mean=("Confluence", "mean"),
        sd=("Confluence", "std")
    )
    .reset_index()
)

normalized_summary["Parental"] = normalized_summary["Cellline"].map(parent_map)
unnormalized_summary["Parental"] = unnormalized_summary["Cellline"].map(parent_map)


# -----------------------------------------------
# Growth curves (Fig 5F and Supplementary Fig 6D)
# -----------------------------------------------

def visualize_growth_curve(df, siRNAs, ylabel, parentals=None, panel_size=(3.5, 3)):
    """
    Plot mean growth curves (± SD across technical replicates) with
    batches as columns and parental backgrounds as rows. All cell lines
    sharing a parental background are drawn in the same panel
    Parameters
    ----------
    df : pd.DataFrame
        Summarized data with columns:
        "Batch", "Parental", "Cellline", "siRNA", "Elapsed", "mean", "sd".
        Filter to the cell lines you want to show before calling.
    siRNAs : list of str
        siRNA conditions to draw for each cell line, e.g. ["CTRL", "SOX4"].
        CTRL is drawn dashed, all others solid.
    ylabel : str
        Y-axis label.
    parentals : list of str, optional
        Parental backgrounds to plot, one per row, in plotting order
        (e.g. ["LNCaP", "LAPC4"]). Defaults to the unique values in
        df["Parental"]. Parentals with no data in df are dropped.
    panel_size : tuple of float
        (width, height) in inches of each panel.
    Returns
    -------
    fig : matplotlib.figure.Figure
    """
    # keep only requested parentals, and only those that actually have data
    if parentals is None:
        parentals = list(df["Parental"].unique())
    parentals = [p for p in parentals if (df["Parental"] == p).any()]
    df = df[df["Parental"].isin(parentals)]
    if df.empty:
        raise ValueError("No data left after filtering to the requested parentals.")
    batches = list(df["Batch"].unique())
    nrows, ncols = len(parentals), len(batches)
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(panel_size[0] * ncols, panel_size[1] * nrows),
        sharey=True,
        squeeze=False,  # always a 2D array
    )
    for row, parental in enumerate(parentals):
        for col, batch in enumerate(batches):
            ax = axes[row, col]
            sub_df = df[(df["Parental"] == parental) & (df["Batch"] == batch)]
            # nothing to draw in this panel (e.g. parental absent from this batch)
            if sub_df.empty:
                ax.set_visible(False)
                continue
            for cellline in sub_df["Cellline"].unique():
                color = condition_colors[cellline]
                for sirna in siRNAs:
                    tmp = (
                        sub_df[
                            (sub_df["Cellline"] == cellline)
                            & (sub_df["siRNA"] == sirna)
                        ]
                        .sort_values("Elapsed")
                    )
                    if tmp.empty:  # condition not present in this batch
                        continue
                    linestyle = "--" if sirna == "CTRL" else "-"
                    ax.plot(
                        tmp["Elapsed"],
                        tmp["mean"],
                        color=color,
                        linestyle=linestyle,
                        linewidth=2,
                        label=f"{cellline} {sirna}",
                    )
                    ax.errorbar(
                        tmp["Elapsed"],
                        tmp["mean"],
                        yerr=tmp["sd"],
                        fmt="none",
                        color=color,
                        capsize=3,
                    )
            ax.set_title(f"{parental} | {batch}")
            ax.set_xlabel("Time (h)")
            ax.set_ylabel(ylabel)
            ax.grid(alpha=0.3)
            # only draw a legend if something was actually plotted
            handles, _ = ax.get_legend_handles_labels()
            if handles:
                ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    return fig

parents = ["LNCaP", "LAPC4"]   # parentals to visualize

plot_groups = {
    name: [c for c in cells if parent_map[c] in parents]
    for name, cells in cell_groups.items()
}

df = normalized_summary

with PdfPages(f"{datadir}/lncap_lapc4_sox4_kd_normalized_growth_curves.pdf") as pdf:
    for name, cells in plot_groups.items():
        for cellline in cells:
            sub = df[df["Cellline"] == cellline]
            if sub.empty:
                continue
            fig = visualize_growth_curve(
                sub,
                siRNAs,
                parentals=[parent_map[cellline]],
                ylabel="Normalized confluence (%)",
            )
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)

# -------------------------------------------------------------------------
# SOX4 knockdown-induced average growth inhibition % (Supplementary Fig 6E)
# -------------------------------------------------------------------------

###### Growth effect (last timepoint vs 0 timepoint) ######

wide = unnormalized_df.pivot(
    index=["Cellline", "siRNA", "Replicate", "Batch"],
    columns="Elapsed",
    values="Confluence",
).sort_index(axis=1)  # columns ordered by Elapsed



# Change in confluence: last timepoint minus 0 timepoint
delta = wide.iloc[:, -1] - wide.iloc[:, 0]
delta_results = delta.rename("Delta").reset_index()

# mean delta per cell line, siRNA and batch
mean_deltas = (
    delta_results
    .groupby(["Cellline", "siRNA", "Batch"])["Delta"]
    .mean()
    .unstack("siRNA")
    .reset_index()
)

# Growth inhibition of targeting siRNA vs. neg. control
mean_deltas["Growth_inhibition"] = (
    (mean_deltas["CTRL"] - mean_deltas["SOX4"]) / mean_deltas["CTRL"]
) * 100

# >>> mean_deltas
# siRNA           Cellline Batch       CTRL       SOX4  Growth_inhibition
# 0      LAPC4EnzaR_Enza10   br1  42.837775  20.924225          51.154734
# 1      LAPC4EnzaR_Enza10   br2  41.377130  23.700433          42.720935
# 2             LAPC4_DMSO   br1  38.334980  28.969775          24.429920
# 3             LAPC4_DMSO   br2  40.970920  27.181423          33.656790
# 4           LAPC4_Enza10   br1  40.392710  24.012650          40.552020
# 5           LAPC4_Enza10   br2  40.228493  20.488167          49.070510
# 6             LNCaP_DMSO   br1  61.791905  11.542105          81.321008
# 7             LNCaP_DMSO   br2  47.874737  10.702670          77.644431
# 8           LNCaP_Enza10   br1  51.065045   6.520525          87.230942
# 9           LNCaP_Enza10   br2  42.639017   4.251967          90.027991
# 10              PC3_DMSO   br1  43.615965  24.842325          43.043046
# 11              PC3_DMSO   br2  38.054861  14.765696          61.198922
# 12           ResA_Enza10   br1  45.218110   4.962455          89.025514
# 13           ResA_Enza10   br2  59.301340  23.947723          59.616893


# Welch's t-test on delta, SOX4 vs CTRL, per cell line and batch
stat_rows = []
for (cellline, batch), sub in delta_results.groupby(["Cellline", "Batch"]):
    kd = sub.loc[sub.siRNA == "SOX4", "Delta"]
    ctrl = sub.loc[sub.siRNA == "CTRL", "Delta"]
    p = np.nan
    if len(kd) >= 2 and len(ctrl) >= 2:
        p = stats.ttest_ind(kd, ctrl, equal_var=False).pvalue
    stat_rows.append({"Cellline": cellline, "Batch": batch,
                      "n_SOX4": len(kd), "n_CTRL": len(ctrl), "p": p})

stats_df = pd.DataFrame(stat_rows)

# Benjamini-Hochberg FDR correction across cell lines within each batch
stats_df["p_adj"] = np.nan

# this assumes that there are no NaN values (i.e. at least 2 replicates, see the t-test loop)
for batch, sub in stats_df.groupby("Batch"):
    stats_df.loc[sub.index, "p_adj"] = multipletests(sub["p"], method="fdr_bh")[1]

print(stats_df)
# >>> print(stats_df)
#              Cellline Batch  n_SOX4  n_CTRL         p     p_adj
# 0   LAPC4EnzaR_Enza10   br1       2       2  0.000671  0.004698
# 1   LAPC4EnzaR_Enza10   br2       3       3  0.000347  0.000486
# 2          LAPC4_DMSO   br1       2       2  0.015193  0.021270
# 3          LAPC4_DMSO   br2       3       3  0.000166  0.000291
# 4        LAPC4_Enza10   br1       2       2  0.005394  0.009440
# 5        LAPC4_Enza10   br2       3       3  0.000480  0.000561
# 6          LNCaP_DMSO   br1       2       2  0.023918  0.027904
# 7          LNCaP_DMSO   br2       3       3  0.000073  0.000169
# 8        LNCaP_Enza10   br1       2       2  0.004622  0.009440
# 9        LNCaP_Enza10   br2       3       3  0.000004  0.000031
# 10           PC3_DMSO   br1       2       2  0.138794  0.138794
# 11           PC3_DMSO   br2       3       3  0.002151  0.002151
# 12        ResA_Enza10   br1       2       2  0.003459  0.009440
# 13        ResA_Enza10   br2       3       3  0.000040  0.000142

order = ['LNCaP_DMSO', 'LNCaP_Enza10', 'ResA_Enza10', 'LAPC4_DMSO', 'LAPC4_Enza10', 'LAPC4EnzaR_Enza10']


# one barplot per batch
with PdfPages(f"{datadir}/sox4_incucyte_proliferation_results_unnormalized_growth_effect.pdf") as pdf:
    for batch in mean_deltas["Batch"].unique():
        md = mean_deltas[mean_deltas["Batch"] == batch]
        order_b = [c for c in order if c in md["Cellline"].values]
        fig, ax = plt.subplots(figsize=(4, 4))
        sns.barplot(
            md,
            x="Cellline",
            y="Growth_inhibition",
            color="#2C1440",
            hue="Cellline",
            order=order_b,
            ax=ax,
        )
        plt.title(f"{batch}")
        plt.ylabel("Growth inhibition (%)")
        plt.xlabel("")
        plt.ylim(0, 100) 
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

print(stats_df)  # exact p-values, p_adj and n per group

###### Unnormalized confluence at time point 0 ######

t0 = (
    wide.iloc[:, 0]
    .rename("Confluence_t0")
    .reset_index()
)

# Mean and SD per cell line, siRNA and batch (unnormalized values)
t0_summary = (
    t0.groupby(["Batch", "Cellline", "siRNA"])["Confluence_t0"]
    .agg(mean="mean", sd="std")
    .reset_index()
)

# ---------------------------------------
# Confluence at t0 (Supplementary Fig 6F)
# ---------------------------------------

sirna_colors = {"CTRL": "#C0C0C0", "SOX4": "#71797E"}  # define palette

with PdfPages(f"{datadir}/sox4_incucyte_proliferation_results_confluence_t0.pdf") as pdf:
    for batch in t0["Batch"].unique():
        tb = t0[t0["Batch"] == batch]
        order_b = [c for c in order if c in tb["Cellline"].values]
        fig, ax = plt.subplots(figsize=(4.5, 4))
        sns.barplot(
            tb,
            x="Cellline",
            y="Confluence_t0",
            hue="siRNA",
            hue_order=["CTRL", "SOX4"],
            order=order_b,
            palette=sirna_colors,
            errorbar="sd",      # mean +/- SD across replicates
            capsize=0.1,
            err_kws={"linewidth": 1},
            ax=ax,
        )
        plt.title(f"{batch}")
        plt.ylabel("Confluence at t0 (%)")
        plt.xlabel("")
        plt.xticks(rotation=45, ha="right")
        plt.ylim(0, 100) 
        plt.legend(title="siRNA", frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
        plt.tight_layout()
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

print(t0_summary)  # mean, SD and n per group
# >>> print(t0_summary)  # mean, SD and n per group
#    Batch           Cellline siRNA       mean        sd
# 0    br1  LAPC4EnzaR_Enza10  CTRL  41.210790  1.049332
# 1    br1  LAPC4EnzaR_Enza10  SOX4  35.780385  0.146307
# 2    br1         LAPC4_DMSO  CTRL  54.701925  0.930927
# 3    br1         LAPC4_DMSO  SOX4  45.267735  0.184675
# 4    br1       LAPC4_Enza10  CTRL  54.801240  0.437105
# 5    br1       LAPC4_Enza10  SOX4  46.133195  1.091073
# 6    br1         LNCaP_DMSO  CTRL  23.593385  1.705633
# 7    br1         LNCaP_DMSO  SOX4  20.552960  0.213617
# 8    br1       LNCaP_Enza10  CTRL  26.248190  0.340896
# 9    br1       LNCaP_Enza10  SOX4  22.068660  0.272887
# 10   br1        ResA_Enza10  CTRL  48.598720  0.282263
# 11   br1        ResA_Enza10  SOX4  47.383935  0.892843
# 12   br2  LAPC4EnzaR_Enza10  CTRL  31.153090  0.587637
# 13   br2  LAPC4EnzaR_Enza10  SOX4  27.306503  1.960560
# 14   br2         LAPC4_DMSO  CTRL  44.650453  0.669171
# 15   br2         LAPC4_DMSO  SOX4  40.771673  2.818988
# 16   br2       LAPC4_Enza10  CTRL  45.262030  1.700711
# 17   br2       LAPC4_Enza10  SOX4  41.320440  2.737221
# 18   br2         LNCaP_DMSO  CTRL  51.372767  1.643616
# 19   br2         LNCaP_DMSO  SOX4  48.077890  1.993419
# 20   br2       LNCaP_Enza10  CTRL  51.893017  2.404509
# 21   br2       LNCaP_Enza10  SOX4  48.599277  2.771781
# 22   br2        ResA_Enza10  CTRL  38.492437  0.433847
# 23   br2        ResA_Enza10  SOX4  34.102240  2.984648


### Calculate the dead cel percentage as Red area/Phase area × 100
batches = {
    'br1': ('091026', unnormalized_br1),
    'br2': ('261026', unnormalized_br2),
}
pi_data = {}
for name, (date, unnormalized) in batches.items():
    # load the corresponding PI results
    pi = pd.read_csv(
        f'{datadir}/sox4_incucyte_pi_results_{date}.csv',
        sep=';', decimal=',', header=None, index_col=0,
    ) 
    # Phase area at 96 h, one value per sample (drop the 'Elapsed' row)
    t96 = unnormalized[unnormalized['Elapsed'] == 96].T.iloc[1:]
    t96 = t96.reindex(pi.index)
    pi['phase_area'] = t96.iloc[:, 0]
    pi = pi.rename(columns={1: 'red_area'})
    pi['dead_percent'] = pi['red_area'] / pi['phase_area'] * 100
    pi_data[name] = pi


# Prints min and max across both batches
all_dead = pd.concat(pi_data.values())['dead_percent'].astype(float)
print(f"Min dead_percent: {all_dead.min():.2f} ({all_dead.idxmin()})")
print(f"Max dead_percent: {all_dead.max():.2f} ({all_dead.idxmax()})")