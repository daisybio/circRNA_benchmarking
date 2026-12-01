import json
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import sys
import os



# Directories
DEEP_DATA_DIR = sys.argv[1]
GSE_DATA_DIR = sys.argv[2]
OUT = sys.argv[3]

os.makedirs(OUT, exist_ok=True)

dataset_name_deep = os.path.basename(os.path.normpath(DEEP_DATA_DIR))
dataset_name_gse = os.path.basename(os.path.normpath(GSE_DATA_DIR))


# Colors
palette = {
    "Total": "#CFD5E8",
    "Poly(A)": "#D9E8E5",
    "deep": "#3F78C1",
    "nih": "#D37538"
}

edge_colorpalette = {
    "Total": "#324068",
    "Poly(A)": "#465553",
    "deep": "#13367A",
    "nih": "#72361D"
}


# --------------------------------------------------
# 1. Load datasets
# --------------------------------------------------

def load_dataset(directory):
    with open(os.path.join(directory, "polya.bsj_amount.json")) as f:
        polya_data = json.load(f)

    with open(os.path.join(directory, "total.bsj_amount.json")) as f:
        total_data = json.load(f)

    return polya_data, total_data


deep_polya_data, deep_total_data = load_dataset(DEEP_DATA_DIR)
gse_polya_data, gse_total_data = load_dataset(GSE_DATA_DIR)


datasets = {
    "deep": {
        "polya": deep_polya_data,
        "total": deep_total_data,
        "name": dataset_name_deep,
        "directory": DEEP_DATA_DIR
    },
    "nih": {
        "polya": gse_polya_data,
        "total": gse_total_data,
        "name": dataset_name_gse,
        "directory": GSE_DATA_DIR
    }
}


# --------------------------------------------------
# 2. Combine data into one DataFrame
# --------------------------------------------------

all_data = []

for dataset, data in datasets.items():

    polya_data = data["polya"]
    total_data = data["total"]

    tools = set(polya_data.keys()) | set(total_data.keys())

    for tool in tools:

        for sample, value in polya_data.get(tool, {}).items():
            all_data.append({
                "Dataset": dataset,
                "Tool": tool,
                "Type": "Poly(A)",
                "Sample": sample,
                "Count": value
            })

        for sample, value in total_data.get(tool, {}).items():
            all_data.append({
                "Dataset": dataset,
                "Tool": tool,
                "Type": "Total",
                "Sample": sample,
                "Count": value
            })


df = pd.DataFrame(all_data)


# Rename tools
name_map = {
    'segemehl': 'Segemehl',
    'circtools': 'circtools',
    'ciri': 'CIRI',
    'circexplorer2': 'CIRCexplorer2',
    'find_circ': 'find_circ',
    'circrna_finder': 'circRNA_Finder',
}

df['Tool'] = df['Tool'].replace(name_map)

tool_order = sorted(df["Tool"].unique())


# --------------------------------------------------
# 3. Identify outlier samples for zoom
# --------------------------------------------------

df_raw = df.copy()

# Filtered data
df_filtered = df.copy()

df_filtered = df_filtered[
    ~(
        ((df_filtered["Type"] == "Poly(A)") & (df_filtered["Count"] > 25000)) |
        ((df_filtered["Type"] == "Total") & (df_filtered["Count"] > 150000))
    )
].copy()

df = df_filtered.copy()

    # f"{bsj_type} BSJ Evidence per Tool in {dataset_name}"
    # + (
    #     " (excluding samples > )" + "150.000 BSJ SUM" if bsj_type == "Total" else "25.000 BSJ SUM"
    # ),

# --------------------------------------------------
# 5. Combined comparison: Deep vs NIH
#    Two plots: Total and Poly(A)
#    Save in OUT
# --------------------------------------------------
for bsj_type in ["Total", "Poly(A)"]:

    plot_df = df[df["Type"] == bsj_type].copy()

    plt.figure(figsize=(5, 4))  # slimmer plot

    ax = sns.boxplot(
        data=plot_df,
        x="Tool",
        y="Count",
        hue="Dataset",
        palette={
            "deep": palette["deep"],
            "nih": palette["nih"]
        },
        order=tool_order,
        hue_order=["deep", "nih"],
        showcaps=True,
        showfliers=False,
        boxprops={'edgecolor': 'black'},
        medianprops={'color': 'black'},
        capprops={'color': 'black'},
        whiskerprops={'color': 'black', 'linewidth': 1},
        legend=False,
    )

    # Alternating background bands per tool
    for i in range(len(tool_order)):
        if i % 2 == 0:
            ax.axvspan(
                i - 0.5,
                i + 0.5,
                facecolor="lightgrey",
                alpha=0.35,
                zorder=0
            )

    # Box edge colors
    for dataset, container in zip(["deep", "nih"], ax.containers):
        for box in container.boxes:
            box.set_edgecolor(edge_colorpalette[dataset])
            box.set_linewidth(2)

    # Individual sample points
    sns.stripplot(
        data=plot_df,
        x="Tool",
        y="Count",
        hue="Dataset",
        order=tool_order,
        hue_order=["deep", "nih"],
        dodge=True,
        jitter=True,
        alpha=0.9,
        size=4,
        color="black",
        legend=False,
    )

    ax.yaxis.grid(
        True,
        linestyle='--',
        color='gray',
        alpha=0.7
    )

    thres = "150k" if bsj_type == "Total" else "25k"

    ax.set_title(
        f"{bsj_type} BSJ Evidence per Tool\n"
        f"(excluding samples > {thres})",
        fontsize=14
    )

    ax.set_ylabel("BSJ Evidence Reads per Sample")
    ax.set_xlabel("Tool")

    # Rotate x-axis labels
    ax.tick_params(axis='x', labelrotation=45)

    # Ensure labels are aligned
    plt.setp(ax.get_xticklabels(), ha="center")

    sns.despine()
    plt.tight_layout()

    filename = (
        f"all_tools_bsj_amount_"
        f"{bsj_type.lower().replace('(', '').replace(')', '')}"
        f"_deep_vs_nih.png"
    )

    plt.savefig(
        os.path.join(OUT, filename),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

df = df_raw.copy()
for bsj_type in ["Total", "Poly(A)"]:

    plot_df = df[df["Type"] == bsj_type].copy()

    plt.figure(figsize=(6, 4))  # slimmer plot

    ax = sns.boxplot(
        data=plot_df,
        x="Tool",
        y="Count",
        hue="Dataset",
        palette={
            "deep": palette["deep"],
            "nih": palette["nih"]
        },
        order=tool_order,
        hue_order=["deep", "nih"],
        showcaps=True,
        showfliers=False,
        boxprops={'edgecolor': 'black'},
        medianprops={'color': 'black'},
        capprops={'color': 'black'},
        whiskerprops={'color': 'black', 'linewidth': 1},
        legend=False,
    )

    # Alternating background bands per tool
    for i in range(len(tool_order)):
        if i % 2 == 0:
            ax.axvspan(
                i - 0.5,
                i + 0.5,
                facecolor="lightgrey",
                alpha=0.35,
                zorder=0
            )

    # Box edge colors
    for dataset, container in zip(["deep", "nih"], ax.containers):
        for box in container.boxes:
            box.set_edgecolor(edge_colorpalette[dataset])
            box.set_linewidth(2)

    # Individual sample points
    sns.stripplot(
        data=plot_df,
        x="Tool",
        y="Count",
        hue="Dataset",
        order=tool_order,
        hue_order=["deep", "nih"],
        dodge=True,
        jitter=True,
        alpha=0.9,
        size=4,
        color="black",
        legend=False,
    )

    ax.yaxis.grid(
        True,
        linestyle='--',
        color='gray',
        alpha=0.7
    )


    ax.set_title(
        f"{bsj_type} BSJ Evidence per Tool",
        fontsize=14
    )
    ax.set_yscale("log")

    ax.set_ylabel("BSJ Evidence Reads per Sample \n (log-scale)")
    ax.set_xlabel("Tool")

    # Rotate x-axis labels
    ax.tick_params(axis='x', labelrotation=45)

    # Ensure labels are aligned
    plt.setp(ax.get_xticklabels(), ha="center")

    sns.despine()
    plt.tight_layout()

    filename = (
        f"all_tools_bsj_amount_"
        f"{bsj_type.lower().replace('(', '').replace(')', '')}"
        f"_deep_vs_nih_nofilter.png"
    )

    plt.savefig(
        os.path.join(OUT, filename),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()
# --------------------------------------------------
# 5. Original combined plots (Total + Poly(A))
#    One plot per dataset
#    Save in respective dataset directory
# --------------------------------------------------

for dataset in ["deep", "nih"]:

    dataset_df = df[df["Dataset"] == dataset].copy()

    dataset_name = datasets[dataset]["name"]
    output_dir = datasets[dataset]["directory"]

    plt.figure(figsize=(6, 4))

    ax = sns.boxplot(
        data=dataset_df,
        x="Tool",
        y="Count",
        hue="Type",
        palette=palette,
        order=tool_order,
        hue_order=["Total", "Poly(A)"],
        showcaps=True,
        showfliers=False,
        boxprops={'edgecolor': 'black'},
        medianprops={'color': 'black'},
        capprops={'color': 'black'},
        whiskerprops={'color': 'black', 'linewidth': 1},
        legend=False,
    )

    for hue, container in zip(["Total", "Poly(A)"], ax.containers):
        for box in container.boxes:
            box.set_edgecolor(edge_colorpalette[hue])
            box.set_linewidth(1)

    ax.yaxis.grid(
        True,
        linestyle='--',
        color='gray',
        alpha=0.7
    )

    sns.stripplot(
        data=dataset_df,
        x="Tool",
        y="Count",
        hue="Type",
        order=tool_order,
        hue_order=["Total", "Poly(A)"],
        dodge=True,
        jitter=True,
        alpha=0.9,
        size=2,
        color="black",
        legend=False,
    )

    ax.set_title(
        f"BSJ Evidence per Tool in {dataset_name}",
        fontsize=16
    )

    ax.set_ylabel("BSJ Evidence Reads per Sample")
    ax.set_xlabel("Tool")

    sns.despine()
    plt.tight_layout()

    out = os.path.join(
        output_dir,
        "all_tools_bsj_amount_boxplot_jitter.png"
    )

    plt.savefig(out, dpi=300)
    plt.close()
    # Create a separate legend with only Deep and NIH
    legend_handles = [
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["deep"],
            markeredgecolor=edge_colorpalette["deep"],
            markeredgewidth=2,
            markersize=10,
            label="Deep"),
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["nih"],
            markeredgecolor=edge_colorpalette["nih"],
            markeredgewidth=2,
            markersize=10,
            label="GSE138734"),
    ]

    fig_legend = plt.figure(figsize=(2.5, 1))
    leg = fig_legend.legend(
        title="Legend",
        handles=legend_handles,
        loc="center",
        ncol=2,
        frameon=True,        # draw the box
        fancybox=True,       # rounded corners (matplotlib default)
        framealpha=1.0,      # fully opaque
        facecolor="white",   # white background
        edgecolor="black"      # light gray border (default look)
    
    )

    fig_legend.savefig(
        os.path.join(OUT, "legend_deep_nih.png"),
        dpi=300,
        bbox_inches="tight",
        transparent=False,    # keep the white box background
        # tight bbox is computed around the legend, so the figure
        # background is cropped away
    )
    plt.close(fig_legend)