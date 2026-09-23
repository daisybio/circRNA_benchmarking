import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
import os
import json
import sys

from matplotlib.lines import Line2D
import seaborn as sns


MAIN_DATA_DIR = sys.argv[1]

NAME_MAP = { 
    'segemehl': 'Segemehl',
    'circtools': 'circtools',
    'ciri': 'CIRI',
    'circexplorer2': 'CIRCexplorer2',
    'find_circ':'find_circ',
    'circrna_finder':'circRNA_Finder'
}

sns.set_theme(style="ticks", context="paper", palette="colorblind")

tool_order_a = ["total", "polyA"]

sns.set_context(
    "paper",
    rc={
        "font.size": 15,  # base font size
        "axes.titlesize": 17,  # title
        "axes.labelsize": 15,  # axis labels
        "xtick.labelsize": 14,  # x tick labels
        "ytick.labelsize": 14,  # y tick labels
        "legend.fontsize": 12,  # legend
        "lines.linewidth": 1.5,  # line width
        "lines.markersize": 6,  # marker size
    },
)

plt.rcParams["figure.figsize"] = (8, 4.5)  # width x height in inches


palette = {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       
    "total": "#CFD5E8",   # 1st color from seaborn's colorblind palette
    "polya": "#D9E8E5",       

}
edge_colorpalette= {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       # keep your green
    "total": "#324068",   # 1st color from seaborn's colorblind palette
    "polya": "#465553",       # keep your green

}


def plot_corr(total_json_path, polya_json_path):
    with open(total_json_path, "r") as f:
        total_data = json.load(f)

    with open(polya_json_path, "r") as f:
        polya_data = json.load(f)

    out_path = os.path.join(MAIN_DATA_DIR, "dumbbell.corr_bar.png")
    dumbell_plot(total_data, polya_data, out_path)


def bar_plot(data, data_origin):
    sorted_items = sorted(data.items(), key=lambda x: x[1])
    tools = [tool for tool, _ in sorted_items]
    corr_values = [val for _, val in sorted_items]

    plt.figure(figsize=(10, 6))
    plt.bar(tools, corr_values, edgecolor="black")
    plt.ylabel("Correlation")
    plt.title(
        f"Correlation between number of BSJ reads\nand number of rRNA-spanning reads\n(source: {data_origin})"
    )
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.grid(axis="y", linestyle="--", alpha=0.5)
    plt.savefig(f"{data_origin}.corr_bar.png", dpi=300)
    plt.close()


def dumbell_plot(total, polya, output_file):
    dataset_name = MAIN_DATA_DIR.split("/")[-1]
    df = pd.DataFrame(
        {
            "Tool": list(total.keys()),
            "total_r": [total[k]["r"] for k in total.keys()],
            "total_p": [total[k]["p"] for k in total.keys()],
            "polya_r": [polya[k]["r"] for k in total.keys()],
            "polya_p": [polya[k]["p"] for k in total.keys()],
        }
    )
    
    df['Tool'] = df['Tool'].replace(NAME_MAP)

    df = df.sort_values("Tool", ascending=True)


    fig, ax = plt.subplots(figsize=(6, 4))

    def p_to_stars(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        else:
            return "ns"

    # Plot dumbbell lines
    for i, row in df.iterrows():
        ax.plot(
            [row["total_r"], row["polya_r"]],
            [row["Tool"], row["Tool"]],
            color="black",
            linestyle="-",
            linewidth=3,
            zorder=1,
        )

    # Scatter points
    total_scatter = ax.scatter(
        df["total_r"], df["Tool"], label="total", s=100,
        edgecolor=edge_colorpalette["total"], linewidths=2, facecolor=palette["total"], zorder=2, marker ="s"
    )
    polya_scatter = ax.scatter(
        df["polya_r"], df["Tool"], label="polya", s=100,
        edgecolor=edge_colorpalette["polya"], linewidths=2, facecolor=palette["polya"], zorder=2, marker="s"
    )

        # Map tool names to their numeric y positions
    yticks = ax.get_yticks()       # numeric positions
    ylabels = [tick.get_text() for tick in ax.get_yticklabels()]
    tool_to_y = {tool: y for tool, y in zip(ylabels, yticks)}

    # Annotate significance
    for i, row in df.iterrows():
        y_pos = tool_to_y[row["Tool"]]
        if row["total_r"] < row["polya_r"]:
            ax.text(row["total_r"]-0.1, y_pos, p_to_stars(row["total_p"]),
                    va="center", ha="center", fontsize=8, fontweight="bold")
            ax.text(row["polya_r"]+0.1, y_pos, p_to_stars(row["polya_p"]),
                    va="center", ha="center", fontsize=8, fontweight="bold")
        else:
            ax.text(row["total_r"]+0.1, y_pos, p_to_stars(row["total_p"]),
                    va="center", ha="center", fontsize=8, fontweight="bold")
            ax.text(row["polya_r"]-0.1, y_pos, p_to_stars(row["polya_p"]),
                    va="center", ha="center", fontsize=8, fontweight="bold")
            

    legend_handles = [
        total_scatter,
        polya_scatter,
        Line2D([0], [0], color='none', marker='*', markerfacecolor='black',
               markersize=12, label='p<0.05 (*) / p<0.01 (**) / p<0.001 (***)')
    ]

    ax.set_xlabel("Spearman Correlation", fontsize=15)
    ax.set_title(f"Impact of rRNA Reads on BSJ Detection \n in {dataset_name}",
                 fontsize=13)
    ax.grid(axis="x", linestyle="--", alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    #ax.legend(handles=legend_handles, loc="best")
    ax.set_xlim(-1.2, 1.2)
    sns.despine()

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)

    legend_fig = plt.figure(figsize=(5, 1.5))

    
    total_color = palette["total"]
    polya_color = palette["polya"]

    legend_handles = [
        Line2D([0], [0], marker='s', color='w', label='Total',
               markerfacecolor=total_color, markeredgecolor=edge_colorpalette["total"], markersize=10, markeredgewidth=2),
        Line2D([0], [0], marker='s', color='w', label='Poly(A)',
               markerfacecolor=polya_color, markeredgecolor=edge_colorpalette["polya"], markersize=10, markeredgewidth=2),
        Line2D([0], [0], color='none', marker='*', markerfacecolor='black',
               markersize=15, label='Significance: * p<0.05 / ** p<0.01 / *** p<0.001')
    ]

    legend_fig = plt.figure(figsize=(5, 1.5))

    legend_fig.legend(
        handles=legend_handles,
        loc="center",
        ncol=3,
        frameon=True,
        facecolor="white",
        edgecolor="black",
        title="Legend",
        title_fontsize=12,
        fontsize=10,
        framealpha=1
    )

    legend_fig.savefig(
        os.path.join(MAIN_DATA_DIR, "dumbell_legend.png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(legend_fig)

if __name__ == "__main__":
    total_json_path = os.path.join(MAIN_DATA_DIR, "total.rna_rrna_corr.json")
    polya_json_path = os.path.join(MAIN_DATA_DIR, "polya.rna_rrna_corr.json")

    plot_corr(total_json_path, polya_json_path)
