import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from upsetplot import from_memberships, UpSet
import plotly.graph_objects as go
import numpy as np

import os
import subprocess
import shlex
import sys

from matplotlib.lines import Line2D

TOL = 10 # wiggle room

PLOT_OUT = sys.argv[1]
os.makedirs(PLOT_OUT, exist_ok=True)
DATA_DIR = sys.argv[2]

NAME_MAP = { 'segemehl': 'Segemehl',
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

cb_palette = sns.color_palette("colorblind")

# update your palette
palette = {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       
    "total": "#CFD5E8",   # 1st color from seaborn's colorblind palette
    "polya": "#D9E8E5",       
    "red":"#C84D4C",
    "deep": "#3F78C1",
    "nih": "#D37538"

}
edge_colorpalette= {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       # keep your green
    "total": "#324068",   # 1st color from seaborn's colorblind palette
    "polya": "#465553",       # keep your green
    "red":"#6B1519",
    "deep": "#13367A",
    "nih": "#72361D"

}

def run_jaccard_matrix(tools, data_dir, strict=""):
    # Initialize empty DataFrames (rows=tool1, cols=tool2)
    nih_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    
    nih_df_poly = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df_poly = pd.DataFrame(index=tools, columns=tools, dtype=float)
    
    nih_df_total = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df_total = pd.DataFrame(index=tools, columns=tools, dtype=float)

    # polya vs total
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed -b {data_dir}/GSE138734/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(nih_res[2])  # column 3 = jaccard
            nih_df.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/DEEP/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed -b {data_dir}/DEEP/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(deep_res[2])
            deep_df.loc[tool1, tool2] = jaccard_val
    
    # polya vs polya
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed -b {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool2}_filtered_blacklist.polya.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(nih_res[2])  # column 3 = jaccard
            nih_df_poly.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/DEEP/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed -b {data_dir}/DEEP/merge_concatenated_beds/polya/{tool2}_filtered_blacklist.polya.merged.bed'

            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(deep_res[2])
            deep_df_poly.loc[tool1, tool2] = jaccard_val
    
    # total vs total
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/GSE138734/merge_concatenated_beds/total/{tool1}_filtered_blacklist.total.merged.bed -b {data_dir}/GSE138734/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(nih_res[2])  # column 3 = jaccard
            nih_df_total.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/DEEP/merge_concatenated_beds/total/{tool1}_filtered_blacklist.total.merged.bed -b {data_dir}/DEEP/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(deep_res[2])
            deep_df_total.loc[tool1, tool2] = jaccard_val

    
    name_map = NAME_MAP
    # Apply the mapping to both index and columns
    nih_df = nih_df.rename(index=name_map, columns=name_map)
    deep_df = deep_df.rename(index=name_map, columns=name_map)
    nih_df_total = nih_df_total.rename(index=name_map, columns=name_map)
    deep_df_total = deep_df_total.rename(index=name_map, columns=name_map)
    nih_df_poly = nih_df_poly.rename(index=name_map, columns=name_map)
    deep_df_poly = deep_df_poly.rename(index=name_map, columns=name_map)

    return nih_df, deep_df, nih_df_poly, deep_df_poly, nih_df_total, deep_df_total


def run_jaccard_matrix_of_inter(tools, data_dir, strict=""):
    # Initialize empty DataFrames (rows=tool1, cols=tool2)
    nih_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    nih_deep_df = pd.DataFrame(index=tools, columns=tools, dtype=float)

    # nih
    for tool1 in tools:
        for tool2 in tools:
            cmd = f'bedtools jaccard {strict} -a {data_dir}/GSE138734/intersect_bed_pairs/{tool1}_filtered_blacklist.intersect.bed -b {data_dir}/GSE138734/intersect_bed_pairs/{tool2}_filtered_blacklist.intersect.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(nih_res[2])  # column 3 = jaccard
            nih_df.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bedtools jaccard {strict} -a {data_dir}/DEEP/intersect_bed_pairs/{tool1}_filtered_blacklist.intersect.bed -b {data_dir}/DEEP/intersect_bed_pairs/{tool2}_filtered_blacklist.intersect.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(deep_res[2])
            deep_df.loc[tool1, tool2] = jaccard_val

            cmd = f'bedtools jaccard {strict} -a {data_dir}/GSE138734/intersect_bed_pairs/{tool1}_filtered_blacklist.intersect.bed -b {data_dir}/DEEP/intersect_bed_pairs/{tool2}_filtered_blacklist.intersect.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_deep_res = proc.stdout.strip().split("\n")[-1].split("\t")
            jaccard_val = float(nih_deep_res[2])  # column 3 = jaccard
            nih_deep_df.loc[tool1, tool2] = jaccard_val
    
    name_map = NAME_MAP
    # Apply the mapping to both index and columns
    nih_df = nih_df.rename(index=name_map, columns=name_map)
    deep_df = deep_df.rename(index=name_map, columns=name_map)
    nih_deep_df= nih_deep_df.rename(index=name_map, columns=name_map)

    return nih_df, deep_df, nih_deep_df



def run_compare_matrix(tools, data_dir):
    # Initialize empty DataFrames (rows=tool1, cols=tool2)
    nih_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df = pd.DataFrame(index=tools, columns=tools, dtype=float)
    
    nih_df_poly = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df_poly = pd.DataFrame(index=tools, columns=tools, dtype=float)
    
    nih_df_total = pd.DataFrame(index=tools, columns=tools, dtype=float)
    deep_df_total = pd.DataFrame(index=tools, columns=tools, dtype=float)

    # polya vs total
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bash  ./util/compare.sh {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed {data_dir}/GSE138734/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip()
            print(nih_res)
            jaccard_val = float(nih_res)  # column 3 = jaccard
            if jaccard_val > 1: # hard cap at 1 since some times merging A and B results in smaller file then intersection A B
                print(jaccard_val)
                jaccard_val = 1
            nih_df.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bash  ./util/compare.sh {data_dir}/DEEP/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed {data_dir}/DEEP/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip()
            jaccard_val = float(deep_res)
            deep_df.loc[tool1, tool2] = jaccard_val
    
    # polya vs polya
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bash  ./util/compare.sh {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed {data_dir}/GSE138734/merge_concatenated_beds/polya/{tool2}_filtered_blacklist.polya.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip()
            jaccard_val = float(nih_res)  # column 3 = jaccard
            if jaccard_val > 1: # hard cap at 1 since some times merging A and B results in smaller file then intersection A B
                print(jaccard_val)
                jaccard_val = 1
            nih_df_poly.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bash  ./util/compare.sh {data_dir}/DEEP/merge_concatenated_beds/polya/{tool1}_filtered_blacklist.polya.merged.bed {data_dir}/DEEP/merge_concatenated_beds/polya/{tool2}_filtered_blacklist.polya.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip()
            jaccard_val = float(deep_res)
            if jaccard_val > 1: # hard cap at 1 since some times merging A and B results in smaller file then intersection A B
                jaccard_val = 1
            deep_df_poly.loc[tool1, tool2] = jaccard_val
    
    # total vs total
    for tool1 in tools:
        for tool2 in tools:
            # NIH run
            cmd = f'bash  ./util/compare.sh {data_dir}/GSE138734/merge_concatenated_beds/total/{tool1}_filtered_blacklist.total.merged.bed {data_dir}/GSE138734/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            nih_res = proc.stdout.strip()
            jaccard_val = float(nih_res)  # column 3 = jaccard
            if jaccard_val > 1: # hard cap at 1 since some times merging A and B results in smaller file then intersection A B
                print(jaccard_val)
                jaccard_val = 1
            nih_df_total.loc[tool1, tool2] = jaccard_val

            # DEEP run
            cmd = f'bash  ./util/compare.sh {data_dir}/DEEP/merge_concatenated_beds/total/{tool1}_filtered_blacklist.total.merged.bed  {data_dir}/DEEP/merge_concatenated_beds/total/{tool2}_filtered_blacklist.total.merged.bed'
            proc = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            deep_res = proc.stdout.strip()
            jaccard_val = float(deep_res)
            if jaccard_val > 1: # hard cap at 1 since some times merging A and B results in smaller file then intersection A B
                jaccard_val = 1
            deep_df_total.loc[tool1, tool2] = jaccard_val

    name_map = NAME_MAP
    
    # Apply the mapping to both index and columns
    nih_df = nih_df.rename(index=name_map, columns=name_map)
    deep_df = deep_df.rename(index=name_map, columns=name_map)
    nih_df_total = nih_df_total.rename(index=name_map, columns=name_map)
    deep_df_total = deep_df_total.rename(index=name_map, columns=name_map)
    nih_df_poly = nih_df_poly.rename(index=name_map, columns=name_map)
    deep_df_poly = deep_df_poly.rename(index=name_map, columns=name_map)

    return nih_df, deep_df, nih_df_poly, deep_df_poly, nih_df_total, deep_df_total

def plot_jaccard_heatmaps(nih_df, deep_df, name):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # NIH heatmap
    sns.heatmap(
        nih_df.astype(float), 
        ax=axes[1], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True,
        vmin=0,
        vmax=1

    )
    axes[1].set_title(f"Jaccard Index (GSE138734, {name})")

    # DEEP heatmap
    sns.heatmap(
        deep_df.astype(float), 
        ax=axes[0], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True,
        vmin=0,
        vmax=1

    )
    axes[0].set_title(f"Jaccard Index (DEEP, {name})")

    name = name.replace(" ", "_")
    if name == "Poly(A)_vs_Total":
        axes[0].set_ylabel("Poly(A) BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("Poly(A) BED")
        axes[1].set_xlabel("Total BED")
    elif name == "Poly(A)":
        axes[0].set_ylabel("Poly(A) BED")
        axes[0].set_xlabel("Poly(A) BED")
        axes[1].set_ylabel("Poly(A) BED")
        axes[1].set_xlabel("Poly(A) BED")
    else:
        axes[0].set_ylabel("Total BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("Total BED")
        axes[1].set_xlabel("Total BED")

    axes[0].set_yticklabels(axes[0].get_yticklabels(), rotation=0)
    axes[1].set_yticklabels(axes[1].get_yticklabels(), rotation=0)

    plt.tight_layout()
    out = os.path.join(PLOT_OUT, f"{name}_jaccard_heat.png")
    plt.savefig(out, dpi = 300)


def plot_jaccard_heatmap(df, name):
    fig, ax = plt.subplots(figsize=(7, 6))

    # NIH heatmap
    sns.heatmap(
        df.astype(float), 
        ax=ax, 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True,
        vmin=0,
        vmax=1

    )
    ax.set_title(
        f"Pairwise Overlap of BSJs Shared Between \n Total and Poly(A) RNA-seq \n "
        f"Across Tools ({name})"
    )

    name = name.replace(" ", "_")
    if name == "GSE138734":
        ax.set_ylabel("GSE138734 Intersection BED")
        ax.set_xlabel("GSE138734 Intersection BED")
    elif name == "DEEP":
        ax.set_ylabel("DEEP Intersection BED")
        ax.set_xlabel("DEEP Intersection BED")
    else:
        ax.set_ylabel("DEEP Intersection BED")
        ax.set_xlabel("GSE138734 Intersection BED")

    ax.set_yticklabels(ax.get_yticklabels(), rotation=0)

    plt.tight_layout()
    out = os.path.join(PLOT_OUT, f"{name}_jaccard_heat_intersection_bed.png")
    plt.savefig(out, dpi = 300)

from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

def plot_jaccard_colorbar(output_file):
    fig, ax = plt.subplots(figsize=(0.5, 4))

    norm = Normalize(vmin=0, vmax=1)
    sm = ScalarMappable(norm=norm, cmap="viridis")
    sm.set_array([])

    cbar = fig.colorbar(
        sm,
        cax=ax
    )

    cbar.set_label(
        "Jaccard Similarity",
        fontsize=12
    )

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)


def plot_jaccard_heatmaps_imp(df_deep, df_gse, output_file, title):
    fig, axes = plt.subplots(
        1, 2,
        figsize=(12, 7),
        gridspec_kw={"width_ratios": [1, 1]}
    )

    # ---------------------------------------------------------
    # DEEP
    # ---------------------------------------------------------
    sns.heatmap(
        df_deep.astype(float),
        ax=axes[0],
        cmap="viridis",
        annot=True,
        fmt=".3f",
        cbar=False,
        vmin=0,
        vmax=1
    )

    # ---------------------------------------------------------
    # GSE138734
    # ---------------------------------------------------------
    sns.heatmap(
        df_gse.astype(float),
        ax=axes[1],
        cmap="viridis",
        annot=True,
        fmt=".3f",
        cbar=False,
        vmin=0,
        vmax=1
    )

    # ---------------------------------------------------------
    # Labels
    # ---------------------------------------------------------
    axes[0].set_title("DEEP", fontsize=14)
    axes[0].set_xlabel("Tool")
    axes[0].set_ylabel("Tool")
    axes[0].set_yticklabels(
        axes[0].get_yticklabels(),
        rotation=0
    )

    axes[1].set_title("GSE138734", fontsize=14)
    axes[1].set_xlabel("Tool")
    axes[1].set_ylabel("Tool")
    axes[1].set_yticklabels(
        axes[1].get_yticklabels(),
        rotation=0
    )

    # ---------------------------------------------------------
    # Overall title
    # ---------------------------------------------------------
    fig.suptitle(
        title,
        fontsize=16
    )

    plt.tight_layout(rect=[0, 0, 1, 0.92])

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

def plot_inter_heatmaps(nih_df, deep_df, name):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Row-wise normalization for colors
    def normalize_rows(df):
        return df.div(df.max(axis=1), axis=0)

    # Normalized for coloring
    nih_colors = normalize_rows(nih_df.astype(float))
    deep_colors = normalize_rows(deep_df.astype(float))

    # NIH heatmap
    sns.heatmap(
        nih_colors, 
        ax=axes[0], 
        cmap="viridis", 
        annot=nih_df.astype(float),  # Keep absolute values
        fmt=".0f", 
        cbar=True,
        vmin=0,
        vmax=1
    )
    axes[0].set_title(f"Intersecting BSJs (GSE138734, {name})")

    # DEEP heatmap
    sns.heatmap(
        deep_colors, 
        ax=axes[1], 
        cmap="viridis", 
        annot=deep_df.astype(float),  # Keep absolute values
        fmt=".0f", 
        cbar=True,
        vmin=0,
        vmax=1
    )
    axes[1].set_title(f"Intersecting BSJs (DEEP, {name})")

    name_clean = name.replace(" ", "_")
    if name_clean == "polyA_vs_Total":
        ylabel, xlabel = "polyA BED", "Total BED"
    elif name_clean == "polyA":
        ylabel, xlabel = "polyA BED", "polyA BED"
    else:
        ylabel, xlabel = "Total BED", "Total BED"

    for ax in axes:
        ax.set_ylabel(ylabel)
        ax.set_xlabel(xlabel)
        ax.set_yticklabels(ax.get_yticklabels(), rotation=0)

    plt.tight_layout()
    plt.savefig(f"{name_clean}_int_heat.png", dpi=300)

def _plot_inter_heatmaps(nih_df, deep_df, name):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # NIH heatmap
    sns.heatmap(
        nih_df.astype(float), 
        ax=axes[0], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True
    )
    axes[0].set_title(f"Intersecting BSJs (GSE138734, {name})")

    # DEEP heatmap
    sns.heatmap(
        deep_df.astype(float), 
        ax=axes[1], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True
    )
    axes[1].set_title(f"Intersecting BSJs  (DEEP, {name})")

    name = name.replace(" ", "_")
    if name == "polyA_vs_Total":
        axes[0].set_ylabel("polyA BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("polyA BED")
        axes[1].set_xlabel("Total BED")
    elif name == "polyA":
        axes[0].set_ylabel("polyA BED")
        axes[0].set_xlabel("polyA BED")
        axes[1].set_ylabel("polyA BED")
        axes[1].set_xlabel("polyA BED")
    else:
        axes[0].set_ylabel("Total BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("Total BED")
        axes[1].set_xlabel("Total BED")

    axes[0].set_yticklabels(axes[0].get_yticklabels(), rotation=0)
    axes[1].set_yticklabels(axes[1].get_yticklabels(), rotation=0)

    plt.tight_layout()
    plt.savefig(f"{name}_int_heat.png", dpi = 300)

def plot_comp_heatmaps(nih_df, deep_df, name):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # NIH heatmap
    sns.heatmap(
        nih_df.astype(float), 
        ax=axes[1], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True,
        vmin=0,
        vmax=1

    )
    axes[1].set_title(f"Percentage of Overlapping BSJ \n Between BED Files (GSE138734, {name})")

    # DEEP heatmap
    sns.heatmap(
        deep_df.astype(float), 
        ax=axes[0], 
        cmap="viridis", 
        annot=True, 
        fmt=".3f", 
        cbar=True,
        vmin=0,
        vmax=1

    )
    axes[0].set_title(f"Percentage of Overlapping BSJ \n Between BED Files (DEEP, {name})")

    name = name.replace(" ", "_")
    if name == "polyA_vs_Total":
        axes[0].set_ylabel("Poly(A) BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("Poly(A) BED")
        axes[1].set_xlabel("Total BED")
    elif name == "polyA":
        axes[0].set_ylabel("Poly(A) BED")
        axes[0].set_xlabel("Poly(A) BED")
        axes[1].set_ylabel("Poly(A) BED")
        axes[1].set_xlabel("Poly(A) BED")
    else:
        axes[0].set_ylabel("Total BED")
        axes[0].set_xlabel("Total BED")
        axes[1].set_ylabel("Total BED")
        axes[1].set_xlabel("Total BED")

    axes[0].set_yticklabels(axes[0].get_yticklabels(), rotation=0)
    axes[1].set_yticklabels(axes[1].get_yticklabels(), rotation=0)

    plt.tight_layout()
    out = os.path.join(PLOT_OUT, f"{name}_comp_heat.png")
    plt.savefig(out, dpi = 300)

# I. Plot amount of bsjs in merged beds per dataset
def plot_merged_all(data_dir = "../data_new"):
    NIH_polya = pd.read_csv(f"{data_dir}/GSE138734/merged_all/polya/polya_merged_all.bed"
    , sep = "\t", 
    header=None,
    names=["chrom", "start", "end", "random", "scores", "stand"]
    )
    NIH_total = pd.read_csv(f"{data_dir}/GSE138734/merged_all/total/total_merged_all.bed"
    , sep = "\t", 
    header=None,
    names=["chrom", "start", "end", "random", "scores", "stand"]
    )
    
    DEEP_polya = pd.read_csv(f"{data_dir}/DEEP/merged_all/polya/polya_merged_all.bed"
    , sep = "\t", 
    header=None,
    names=["chrom", "start", "end", "random", "scores", "stand"]
    )
    DEEP_total = pd.read_csv(f"{data_dir}/DEEP/merged_all/total/total_merged_all.bed"
    , sep = "\t", 
    header=None,
    names=["chrom", "start", "end", "random", "scores", "stand"]
    )

    counts = {
        "DEEP": {
            "total": len(DEEP_total),
            "polya": len(DEEP_polya)
        },
        "GSE138734": {
            "total": len(NIH_total),
            "polya": len(NIH_polya)
        }
    }

    df_counts = pd.DataFrame(counts).T.reset_index().rename(columns={"index": "group"})

    fig, ax = plt.subplots(figsize=(8, 4.5))
    plt.subplots_adjust(top=0.85)  # move title higher up

    fig, ax = plt.subplots(figsize=(4.5, 8))
    plt.subplots_adjust(top=0.85)  # move title higher up

    # Custom x positions
    x = np.arange(len(df_counts)) * 0.7

    for i, row in df_counts.iterrows():
        xpos = x[i]

        ax.plot(
            [xpos, xpos],
            [row["total"], row["polya"]],
            color="black",
            lw=3,
            zorder=1
        )

        ax.scatter(
            xpos, row["total"],
            color=palette["total"],
            s=200,
            edgecolors=edge_colorpalette["total"],
            linewidths=2,
            marker="s"
        )

        ax.scatter(
            xpos, row["polya"],
            color=palette["polya"],
            s=200,
            edgecolors=edge_colorpalette["polya"],
            linewidths=2,
            marker="s"
        )

        ax.text(
            xpos + 0.1,
            row["total"],
            f"{row['total']}",
            va="center",
            ha="left",
            fontsize=11
        )

        ax.text(
            xpos + 0.1,
            row["polya"],
            f"{row['polya']}",
            va="center",
            ha="left",
            fontsize=11
        )

    ax.set_xticks(x)
    ax.set_xticklabels(df_counts["group"], ha="center")

    # Control horizontal padding
    ax.set_xlim(-0.4, x[-1] + 0.4)

    ax.yaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    ax.set_ylabel("Unique BSJs")
    ax.set_title("Consensus of BSJs Across\nAll Tools and Samples\n(Strand Specific)")
    ax.set_ylim(0, max(df_counts[["total", "polya"]].max()) * 1.1)


    sns.despine()
    # ax.legend()
    plt.tight_layout()

    out = os.path.join(PLOT_OUT, "overview_1.png")
    plt.savefig(out, dpi=300)


def plot_dataset(base_dir, output_file, dataset):
    base_dir = Path(base_dir)
    output_file = os.path.join(PLOT_OUT, output_file)

    counts = []
    for condition in ["total", "polya"]:
        files = (base_dir / condition).glob("*.bed")
        for f in files:
            tool = f.name.split("_")[0]  # extract tool name (before first "_")
            if tool == "find":
                tool = "find_circ"
            if tool == "circrna":
                tool = "circrna_finder"
            df = pd.read_csv(
                f,
                sep="\t",
                header=None,
                names=["chrom", "start", "end", "random", "scores", "stand"]
            )
            counts.append({"tool": tool, "condition": condition, "count": len(df)})

    df_counts = pd.DataFrame(counts)
    print(df_counts.head())
    
    name_map = NAME_MAP
    df_counts['tool'] =  df_counts["tool"].replace(name_map)

    print(df_counts.head())

    # Pivot so each tool has total and polya side by side
    df_wide = df_counts.pivot(index="tool", columns="condition", values="count").reset_index()

    fig, ax = plt.subplots(figsize=(9, 5))
    plt.subplots_adjust(top=0.85)  # move title higher up

    for i, row in df_wide.iterrows():
        # gray connector line
        ax.plot([row["total"], row["polya"]], [i, i], color="black", lw=3, zorder=1)
        # scatter points with palette colors
        ax.scatter(row["total"], i, color=palette["total"], s=200, label="Total" if i == 0 else "", edgecolors=edge_colorpalette["total"], linewidths=2)
        ax.scatter(row["polya"], i, color=palette["polya"], s=200, label="Poly(A)" if i == 0 else "", edgecolors=edge_colorpalette["polya"], linewidths=2)

        #ax.text(row["total"]-300, i+0.1, f"{row['total']}", va="center", ha="left", fontsize=12)
        #ax.text(row["polya"]+150, i+0.1, f"{row['polya']}", va="center", ha="right", fontsize=12)

    # Formatting
    dataset = "GSE138734" if dataset == "NIH" else dataset
    ax.set_yticks(range(len(df_wide)))
    ax.set_yticklabels(df_wide["tool"])

    ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    ax.set_xlabel("Unique BSJs")
    ax.set_title(f"Unique BSJs per Tool in {dataset}\nAcross All Samples")
    ax.legend()
    sns.despine()

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def plot_dataset_intersection(base_dir, output_file, dataset):
    merged_base_dir = Path(base_dir) / "merge_concatenated_beds"
    output_file = os.path.join(PLOT_OUT, output_file)

    counts = []
    for condition in ["total", "polya"]:
        files = (merged_base_dir / condition).glob("*.bed")
        for f in files:
            tool = f.name.split("_")[0]  # extract tool name (before first "_")
            if tool == "find":
                tool = "find_circ"
            if tool == "circrna":
                tool = "circrna_finder"
            df = pd.read_csv(
                f,
                sep="\t",
                header=None,
                names=["chrom", "start", "end", "random", "scores", "stand"]
            )
            counts.append({"tool": tool, "condition": condition, "count": len(df)})

    counts_interection = []
    files = (Path(base_dir) / "intersect_bed_pairs").glob("*.bed")
    for f in files:
        tool = f.name.split("_")[0]  # extract tool name (before first "_")
        if tool == "find":
            tool = "find_circ"
        if tool == "circrna":
            tool = "circrna_finder"
        df = pd.read_csv(
            f,
            sep="\t",
            header=None,
            names=["chrom", "start", "end", "random", "scores", "stand"]
        )
        counts_interection.append({"tool": tool, "count": len(df)})

    df_counts = pd.DataFrame(counts)
    df_counts_intersection = pd.DataFrame(counts_interection)

    name_map = NAME_MAP
    df_counts['tool'] =  df_counts["tool"].replace(name_map)
    df_counts_intersection['tool'] =  df_counts_intersection["tool"].replace(name_map)

    # Pivot so each tool has total and polya side by side
    df_wide = df_counts.pivot(index="tool", columns="condition", values="count").reset_index()

    fig, ax = plt.subplots(figsize=(9, 5))
    plt.subplots_adjust(top=0.85)  # move title higher up

    for i, row in df_wide.iterrows():
        # gray connector line
        ax.plot([row["total"], df_counts_intersection.loc[df_counts_intersection["tool"] == row["tool"], "count"].iloc[0]], [i, i], color="black", lw=3, zorder=1)
        # scatter points with palette colors
        ax.scatter(row["total"], i, color=palette["total"], s=200, label="Total" if i == 0 else "", edgecolors=edge_colorpalette["total"], linewidths=2,  marker="s")
        ax.scatter(row["polya"], i, color=palette["polya"], s=200, label="Poly(A)" if i == 0 else "", edgecolors=edge_colorpalette["polya"], linewidths=2,  marker="s")

        intersection = df_counts_intersection.loc[df_counts_intersection["tool"] == row["tool"], "count"].iloc[0]
        ax.scatter(intersection, i, color="#C84D4C", s=200, label="Intersection" if i == 0 else "", edgecolors="#6B1519", linewidths=2, marker="v")

        ax.text(
                row["total"], i + 0.2,
                f"{row['total']}",
                color="black",
                ha="center",
                va="bottom",
                fontsize=10
            )
        ax.text(
            row["polya"], i + 0.2,
            f"{row['polya']}",
            color="black",
            ha="center",
            va="bottom",
            fontsize=10
        )
        ax.text(
            intersection, i + 0.2,
            f"{intersection}",
            color="black",
            ha="center",
            va="bottom",
            fontsize=10
        )


    # Formatting
    dataset = "GSE138734" if dataset == "NIH" else dataset
    ax.set_yticks(range(len(df_wide)))
    ax.set_yticklabels(df_wide["tool"])

    ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    ax.set_xlabel("Unique BSJs")
    ax.set_title(f"Unique BSJs per Tool in {dataset} (Strand Specific)", pad=10)
    ax.set_xscale("log")
    # ax.legend()
    sns.despine()

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()

    legend_handles = [
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["total"],
            markeredgecolor=edge_colorpalette["total"],
            markeredgewidth=2,
            markersize=10,
            label="Total"
        ),
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["polya"],
            markeredgecolor=edge_colorpalette["polya"],
            markeredgewidth=2,
            markersize=10,
            label="Poly(A)"
        ),
        Line2D(
            [0], [0],
            marker="v",
            color="none",
            markerfacecolor="#C84D4C",
            markeredgecolor="#6B1519",
            markeredgewidth=2,
            markersize=9,
            label="Intersection (Total ∩ Poly(A))"
        ),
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

    legend_output = output_file.replace(".png", "_legend.png")

    legend_fig.savefig(
        legend_output,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(legend_fig)

    legend_handles = [
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["total"],
            markeredgecolor=edge_colorpalette["total"],
            markeredgewidth=2,
            markersize=10,
            label="Total"
        ),
        Line2D(
            [0], [0],
            marker="s",
            color="none",
            markerfacecolor=palette["polya"],
            markeredgecolor=edge_colorpalette["polya"],
            markeredgewidth=2,
            markersize=10,
            label="Poly(A)"
        )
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

    legend_output = Path(PLOT_OUT) / "default_legend.png"

    legend_fig.savefig(
        legend_output,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(legend_fig)

def build_bsj_union(base_dir, condition="polya"):
    base_dir = Path(base_dir) / condition

    dfs = []
    for f in base_dir.glob("*.bed"):
        tool = f.name.split("_")[0]
        if tool == "find":
            tool = "find_circ"
        if tool == "circrna":
            tool = "circrna_finder"
        df = pd.read_csv(
            f,
            sep="\t",
            header=None,
            names=["chrom", "start", "end", "random", "scores", "strand"]
        )
        df = df[["chrom", "start", "end", "strand"]].copy()
        df["tool"] = tool
        dfs.append(df)

    return pd.concat(dfs, ignore_index=True)

def build_bsj_union_of_intersection_files(base_dir):
    base_dir = Path(base_dir)

    dfs = []
    for f in base_dir.glob("*.bed"):
        tool = f.name.split("_")[0]
        if tool == "find":
            tool = "find_circ"
        if tool == "circrna":
            tool = "circrna_finder"
        df = pd.read_csv(
            f,
            sep="\t",
            header=None,
            names=["chrom", "start", "end", "random", "scores", "strand"]
        )
        df = df[["chrom", "start", "end", "strand"]].copy()
        df["tool"] = tool
        dfs.append(df)

    return pd.concat(dfs, ignore_index=True)


def plot_tool_counts(base_dir, condition="polya", dataset="NIH", output_file="tool_counts.png"):
    df_union = build_bsj_union(base_dir, condition=condition)

    grouped = (
        df_union.groupby(["chrom", "start", "end", "strand"])["tool"]
        .nunique()
        .reset_index(name="tool_count")
    )

    counts = grouped["tool_count"].value_counts().sort_index()


    fig, ax = plt.subplots(figsize=(6, 4))
    sns.barplot(x=counts.index, y=counts.values, ax=ax, color="#66C2A5")

    ax.set_xlabel("Number of Tools Detecting BSJ")
    ax.set_ylabel("Number of Unique BSJs")
    ax.set_title(f"BSJ Detection by Tools in {dataset} ({condition})")

    for i, val in enumerate(counts.values):
        ax.text(i, val, str(val), ha="center", va="bottom")

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def plot_upset(base_dir, condition, dataset, output_file, check_strand=True):
    """
    Create an upset plot showing overlap of BSJs across tools.
    """

    output_file = os.path.join(PLOT_OUT, output_file)
    df_union = build_bsj_union(base_dir, condition=condition)
    name_map = NAME_MAP
    
    df_union['tool'] =  df_union["tool"].replace(name_map)

    # Group by BSJ coordinates and collect tools
    df = df_union.sort_values(["chrom", "strand", "start", "end"]).copy()

    cluster_id = 0
    clusters = [0]

    for i in range(1, len(df)):
        prev = df.iloc[i - 1]
        curr = df.iloc[i]

        same_cluster = (
            curr["chrom"] == prev["chrom"]
            and abs(curr["start"] - prev["start"]) <= TOL
            and abs(curr["end"] - prev["end"]) <= TOL
        )
        if check_strand: 
            same_cluster = (
                curr["chrom"] == prev["chrom"]
                and curr["strand"] == prev["strand"]
                and abs(curr["start"] - prev["start"]) <= TOL
                and abs(curr["end"] - prev["end"]) <= TOL
            )

        if not same_cluster:
            cluster_id += 1

        clusters.append(cluster_id)

    df["cluster"] = clusters

    grouped = (
        df.groupby("cluster")
        .agg(
            chrom=("chrom", "first"),
            start=("start", "median"),  # or min/max/first
            end=("end", "median"),
            strand=("strand", "first"),
            tools=("tool", lambda x: set(x))
        )
        .reset_index(drop=True)
    )
    
    # grouped = (
    #     df_union.groupby(["chrom", "start", "end", "strand"])["tool"]
    #     .apply(set)
    #     .reset_index()
    # )

    # Convert to list for upsetplot
    memberships = grouped["tools"].apply(lambda s: tuple(sorted(s)))


    # Collapse identical tool sets by counting occurrences
    membership_counts = memberships.value_counts()

    membership_counts = membership_counts.sort_values(ascending=False).head(20)


    # Build upset data
    upset_data = from_memberships(membership_counts.index, data=membership_counts.values)

    # Plot
    fig = plt.figure(figsize=(10, 6))
    upset = UpSet(upset_data, show_counts=True, sort_by="cardinality")
    upset.plot(fig=fig)
    plt.subplots_adjust(top=0.75)  # move title higher up
    for ax in fig.axes:
        if ax.get_ylabel() and "Intersection" in ax.get_ylabel():
            for text in ax.texts:
                text.set_rotation(90)
                text.set_ha('center')  # horizontal alignment
                x, y = text.get_position()
                text.set_position((x, y*1.1)) 
    
    cond_title = "Poly(A)" if condition == "polya" else "Total"
    dataset = "GSE138734" if dataset == "NIH" else dataset
    plt.suptitle(f"UpSet Plot of BSJs Across Tools in {dataset} ({cond_title})")
    plt.savefig(output_file, dpi=300)
    plt.close()

    
class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        rx, ry = self.find(x), self.find(y)
        if rx != ry:
            self.parent[ry] = rx


def _cluster_positions(df: pd.DataFrame, tol: int) -> pd.Series:
    """df: single (chrom[, strand]) group, sorted by start. Returns cluster id per row (original index)."""
    df = df.reset_index(drop=False)  # keep original index as a column
    n = len(df)
    uf = UnionFind(n)

    starts = df["start"].to_numpy()
    ends = df["end"].to_numpy()

    for i in range(n):
        for j in range(i + 1, n):
            if starts[j] - starts[i] > tol:
                break
            if abs(int(ends[j]) - int(ends[i])) <= tol:
                uf.union(i, j)

    local_cluster = [uf.find(i) for i in range(n)]
    return pd.Series(local_cluster, index=df["index"])


    
def count_tools(df, check_strand=True):
    df = df.sort_values(["chrom", "start", "end"]).copy()
        

    cluster_id = 0
    clusters = [0]

    for i in range(1, len(df)):
        prev = df.iloc[i - 1]
        curr = df.iloc[i]

        same_cluster = (
            curr["chrom"] == prev["chrom"]
            and abs(curr["start"] - prev["start"]) <= TOL
            and abs(curr["end"] - prev["end"]) <= TOL
        )

        if not same_cluster:
            cluster_id += 1

        clusters.append(cluster_id)

    df["cluster"] = clusters


     # determine the dominant strand within each cluster
    if check_strand:
        def select_dominant_strand(group):
            tool_strand = group[["tool", "strand"]].drop_duplicates()

            counts = tool_strand.groupby("strand")["tool"].nunique()

            dominant_strand = counts.idxmax()

            return group[group["strand"] == dominant_strand]

        df = (
            df.groupby("cluster", group_keys=False)
              .apply(select_dominant_strand)
              .reset_index(drop=True)
        )


    grouped = (
        df.groupby("cluster")
        .agg(
            chrom=("chrom", "first"),
            start=("start", "median"),  # or min/max/first
            end=("end", "median"),
            strand=("strand", "first"),
            tools=("tool", lambda x: set(x))
        )
        .reset_index(drop=True)
    )

    grouped["tool_count"] = grouped["tools"].apply(len)


    # print(grouped[grouped["tool_count"] >= 5])

    return grouped["tool_count"].value_counts().sort_index()


def _cluster_group(df: pd.DataFrame, tol: int) -> pd.DataFrame:
    """df must contain a single (chrom, strand) group, sorted by start."""
    df = df.reset_index(drop=True)
    n = len(df)
    uf = UnionFind(n)

    starts = df["start"].to_numpy()
    ends = df["end"].to_numpy()

    for i in range(n):
        for j in range(i + 1, n):
            if starts[j] - starts[i] > tol:
                break  # sorted by start, no later j can satisfy the tol either
            if abs(int(ends[j]) - int(ends[i])) <= tol:
                uf.union(i, j)

    df["cluster"] = [uf.find(i) for i in range(n)]

    merged = (
        df.groupby("cluster")
        .agg(chrom=("chrom", "first"), start=("start", "min"),
             end=("end", "max"), strand=("strand", "first"))
        .reset_index(drop=True)
    )
    return merged

    
def _cluster_and_count_tools(df: pd.DataFrame, tol: int, check_strand: bool, verbose: bool = False) -> pd.Series:
    group_keys = ["chrom", "strand"] if check_strand else ["chrom"]
    df = df.sort_values(group_keys + ["start", "end"])

    cluster_labels = pd.Series(index=df.index, dtype=object)
    global_offset = 0

    for _, group in df.groupby(group_keys, sort=False):
        group_sorted = group.sort_values("start")
        n = len(group_sorted)
        uf = UnionFind(n)

        starts = group_sorted["start"].to_numpy()
        ends = group_sorted["end"].to_numpy()

        for i in range(n):
            for j in range(i + 1, n):
                if starts[j] - starts[i] > tol:
                    break
                if abs(int(ends[j]) - int(ends[i])) <= tol:
                    uf.union(i, j)

        local_cluster = [uf.find(i) for i in range(n)]
        cluster_labels.loc[group_sorted.index] = [c + global_offset for c in local_cluster]
        global_offset += n  # <-- fix: always advance past every possible raw label in this group

    df = df.copy()
    df["cluster"] = cluster_labels.values

    tool_counts_per_cluster = df.groupby("cluster")["tool"].nunique()

    if verbose:
        valid_clusters = tool_counts_per_cluster[tool_counts_per_cluster >= 6].index

        subset = df[df["cluster"].isin(valid_clusters)]

        reps = (
            subset.groupby("cluster")
            .agg(
                chrom=("chrom", "first"),
                strand=("strand", "first") if check_strand else ("chrom", "first"),
                start=("start", "min"),
                end=("end", "max"),
                tool_count=("tool", "nunique"),
            )
            .sort_values(["chrom", "start"])
        )

        print(reps.to_string())

    return tool_counts_per_cluster.value_counts().sort_index()

def plot_tool_counts_mirrored(base_dir, dataset, output_file, check_starnd=False):
    """
    Create a mirrored horizontal bar plot:
    left = total, right = polya
    categories = number of tools detecting a BSJ (1–5).
    """
    output_file = os.path.join(PLOT_OUT, output_file)
    df_total = build_bsj_union(base_dir, condition="total")
    df_polya = build_bsj_union(base_dir, condition="polya")
    # shape matches concat all
    # print(main_data_dir)
    # print(df_total.shape)
    # print(df_polya.shape)
    
    print(base_dir)
    print(check_starnd)
    print("total")
    counts_total = _cluster_and_count_tools(df_total, check_strand=check_starnd, tol=TOL)
    print("polya")
    counts_polya = _cluster_and_count_tools(df_polya, check_strand=check_starnd, tol=TOL, verbose=True)


    # Align indices so both have 1–6
    all_idx = range(1, 7)
    counts_total = counts_total.reindex(all_idx, fill_value=0)
    counts_polya = counts_polya.reindex(all_idx, fill_value=0)

    fig, ax = plt.subplots(figsize=(9, 5))

    # Draw bars (total goes negative just for plotting)
    ax.barh(all_idx, -counts_total.values, color=palette["total"], label="Total", edgecolor=edge_colorpalette["total"], linewidth=2)
    ax.barh(all_idx, counts_polya.values, color=palette["polya"], label="Poly(A)", edgecolor=edge_colorpalette["polya"], linewidth=2)

    # Formatting
    ax.set_yticks(all_idx)
    ax.set_yticklabels([f"# {i}" for i in all_idx])
    ax.invert_yaxis()  # so 1 tool is at top

    # Symmetric x-axis with 0 in the middle
    max_count = max(counts_total.max(),counts_polya.max() )
    ax.set_xlim(-max_count * 1.1,  counts_polya.max()* 2.1)

    # Custom x-ticks: show positive values both sides
    # xticks = np.linspace(-max_count, counts_polya.max(), 5, dtype=int)
    xticks = np.unique(np.concatenate([np.linspace(-max_count, counts_polya.max(), 3, dtype=int), [0]]))
    ax.set_xticks(xticks)
    ax.set_xticklabels([abs(x) for x in xticks])

    # Add vertical line at x=0
    ax.axvline(0, color="black", linewidth=2)

    # Titles and labels
    dataset = "GSE138734" if dataset == "NIH" else dataset
    plt.subplots_adjust(top=0.85)  # move title higher up
    ax.set_title(f"Distribution of BSJs by Number of Detecting Tools\nin {dataset} (Strand Unspecific)")
    if check_starnd:
        ax.set_title(f"Distribution of BSJs by Number of Detecting Tools\nin {dataset} (Strand Specific)")
    ax.set_xlabel("Unique BSJs")
    ax.set_ylabel("Confidence Level (# Tools)")

    ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    # Add counts as labels (always positive)
    for y, val in zip(all_idx, counts_total.values):
        if val > 0:
            ax.text(-val, y, str(val), va="center", ha="right", color="black", rotation=90)
    for y, val in zip(all_idx, counts_polya.values):
        if val > 0:
            ax.text(val, y, str(val), va="center", ha="left", color="black", rotation=-90)

    sns.despine()

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def plot_tool_counts_intersecton_bed(base_dir, output_file, check_strand=False):
    output_file = os.path.join(PLOT_OUT, output_file)
    base_dir = Path(base_dir)
    df_deep = build_bsj_union_of_intersection_files(base_dir /"DEEP"/"intersect_bed_pairs")
    df_nih = build_bsj_union_of_intersection_files(base_dir / "GSE138734"/"intersect_bed_pairs")

    print("INTERSECT")
    print(check_strand)
    print("DEEP")
    counts_deep = _cluster_and_count_tools(df_deep, check_strand=check_strand, tol=TOL, verbose=True)
    print("NIH")
    counts_nih = _cluster_and_count_tools(df_nih, check_strand=check_strand, tol=TOL, verbose=True)

    # Align indices so both have 1–6
    all_idx = range(1, 7)
    counts_deep = counts_deep.reindex(all_idx, fill_value=0)
    counts_nih = counts_nih.reindex(all_idx, fill_value=0)


    fig, ax = plt.subplots(figsize=(9, 5))

    # Draw bars (total goes negative just for plotting)
    ax.barh(all_idx, -counts_deep.values, color=palette["deep"], label="DEEP", edgecolor=edge_colorpalette["deep"], linewidth=2)
    ax.barh(all_idx, counts_nih.values, color=palette["nih"], label="GSE138734", edgecolor=edge_colorpalette["nih"], linewidth=2)

    # Formatting
    ax.set_yticks(all_idx)
    ax.set_yticklabels([f"# {i}" for i in all_idx])
    ax.invert_yaxis()  # so 1 tool is at top

    # Symmetric x-axis with 0 in the middle
    max_count = max(counts_deep.max(),counts_nih.max() )
    ax.set_xlim(-counts_deep.max() * 1.1,  counts_nih.max()* 1.1)

    # Custom x-ticks: show positive values both sides
    # xticks = np.linspace(-max_count, counts_polya.max(), 5, dtype=int)
    xticks = np.unique(np.concatenate([np.linspace(-counts_deep.max(), counts_nih.max(), 5, dtype=int), [0]]))
    ax.set_xticks(xticks)
    ax.set_xticklabels([abs(x) for x in xticks])

    # Add vertical line at x=0
    ax.axvline(0, color="black", linewidth=2)

    # Titles and labels
    plt.subplots_adjust(top=0.85)  # move title higher up
    if check_strand:
        ax.set_title(
            "Consensus of BSJs Detected in Both Poly(A) and Total RNA-seq\n(Strand Specific)"
        )
    else:
        ax.set_title(
            "Consensus of BSJs Detected in Both Poly(A) and Total RNA-seq\n(Strand Unspecific)"
        )
    ax.set_xlabel("Unique BSJs")
    ax.set_ylabel("Confidence Level (# Tools)")

    ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    # Add counts as labels (always positive)
    for y, val in zip(all_idx, counts_deep.values):
        if val > 0:
            ax.text(-val, y, str(val), va="center", ha="right", color="black", rotation=90)
    for y, val in zip(all_idx, counts_nih.values):
        if val > 0:
            ax.text(val, y, str(val), va="center", ha="left", color="black", rotation=-90)


    sns.despine()

    ax.legend()
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def plot_tool_counts_intersection_bed_stacked(base_dir, output_file, check_strand=False):
    output_file = os.path.join(PLOT_OUT, output_file)
    base_dir = Path(base_dir)
    df_deep = build_bsj_union_of_intersection_files(base_dir / "DEEP" / "intersect_bed_pairs")
    df_nih = build_bsj_union_of_intersection_files(base_dir / "GSE138734" / "intersect_bed_pairs")

    all_idx = list(range(1, 7))

    def per_tool_confidence_shares(df):
        """
        Returns a DataFrame indexed by confidence level (1-6),
        columns = tool names, values = FRACTIONAL contribution
        (1/conf per cluster the tool participates in), so that
        summing across tools at a given confidence level reproduces
        the true total BSJ count at that level.
        """
        group_keys = ["chrom", "strand"] if check_strand else ["chrom"]
        df = df.sort_values(group_keys + ["start", "end"])

        cluster_labels = pd.Series(index=df.index, dtype=object)
        global_offset = 0

        for _, group in df.groupby(group_keys, sort=False):
            group_sorted = group.sort_values("start")
            n = len(group_sorted)
            uf = UnionFind(n)

            starts = group_sorted["start"].to_numpy()
            ends = group_sorted["end"].to_numpy()

            for i in range(n):
                for j in range(i + 1, n):
                    if starts[j] - starts[i] > TOL:
                        break
                    if abs(int(ends[j]) - int(ends[i])) <= TOL:
                        uf.union(i, j)

            local_cluster = [uf.find(i) for i in range(n)]
            cluster_labels.loc[group_sorted.index] = [c + global_offset for c in local_cluster]
            global_offset += n

        df = df.copy()
        df["cluster"] = cluster_labels.values

        cluster_tools = df.groupby("cluster")["tool"].unique()
        cluster_conf = df.groupby("cluster")["tool"].nunique()

        tools_all = sorted(df["tool"].unique())
        counts = pd.DataFrame(0.0, index=all_idx, columns=tools_all)

        for cluster_id, conf in cluster_conf.items():
            share = 1.0 / conf  # each tool in this cluster gets an equal fractional share
            for tool in cluster_tools[cluster_id]:
                counts.loc[conf, tool] += share

        return counts

    counts_deep = per_tool_confidence_shares(df_deep)
    counts_nih = per_tool_confidence_shares(df_nih)

    tools_all = sorted(set(counts_deep.columns) | set(counts_nih.columns))
    counts_deep = counts_deep.reindex(columns=tools_all, fill_value=0.0)
    counts_nih = counts_nih.reindex(columns=tools_all, fill_value=0.0)

    fig, ax = plt.subplots(figsize=(9, 5))

    cmap = plt.get_cmap("tab10")
    tool_colors = {tool: cmap(i % 10) for i, tool in enumerate(tools_all)}

    left_deep = np.zeros(len(all_idx))
    left_nih = np.zeros(len(all_idx))

    for tool in tools_all:
        vals_deep = counts_deep[tool].values
        vals_nih = counts_nih[tool].values

        ax.barh(all_idx, -vals_deep, left=-left_deep, color=tool_colors[tool],
                edgecolor="black", linewidth=0.5, label=tool)
        ax.barh(all_idx, vals_nih, left=left_nih, color=tool_colors[tool],
                edgecolor="black", linewidth=0.5)

        left_deep += vals_deep
        left_nih += vals_nih

    ax.set_yticks(all_idx)
    ax.set_yticklabels([f"# {i}" for i in all_idx])
    ax.invert_yaxis()

    max_count = max(left_deep.max(), left_nih.max())
    ax.set_xlim(-max_count * 1.1, max_count * 1.1)

    xticks = np.unique(np.concatenate(
        [np.linspace(-max_count, max_count, 5, dtype=int), [0]]
    ))
    ax.set_xticks(xticks)
    ax.set_xticklabels([abs(x) for x in xticks])
    ax.axvline(0, color="black", linewidth=2)

    plt.subplots_adjust(top=0.85)
    title_suffix = "(Strand Specific)" if check_strand else "(Strand Unspecific)"
    ax.set_title(f"Tool Contribution to Consensus BSJs by Confidence Level\n{title_suffix}")
    ax.set_xlabel("Unique BSJs")
    ax.set_ylabel("Confidence Level (# Tools)")

    ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
    ax.set_axisbelow(True)

    # Totals at bar ends (now these will exactly match the true BSJ counts per level)
    for y, val in zip(all_idx, left_deep):
        if val > 0:
            ax.text(-val, y, str(int(round(val))), va="center", ha="right", color="black", rotation=90)
    for y, val in zip(all_idx, left_nih):
        if val > 0:
            ax.text(val, y, str(int(round(val))), va="center", ha="left", color="black", rotation=-90)

    sns.despine()
    ax.legend(title="Tool", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()

    
def plot_tool_counts_intersection_bed_stacked_1(
    base_dir,
    output_file,
    check_strand=False
):
    output_file = os.path.join(PLOT_OUT, output_file)
    base_dir = Path(base_dir)

    df_deep = build_bsj_union_of_intersection_files(
        base_dir / "DEEP" / "intersect_bed_pairs"
    )
    df_nih = build_bsj_union_of_intersection_files(
        base_dir / "GSE138734" / "intersect_bed_pairs"
    )

    # ------------------------------------------------------------
    # Calculate counts
    # ------------------------------------------------------------

    all_idx = list(range(1, 7))

    def per_tool_confidence_shares(df):
        """
        Returns a DataFrame indexed by confidence level (1-6),
        columns = tool names, values = fractional contribution.

        For each BSJ cluster, a tool receives 1/confidence as its
        fractional contribution.
        """
        group_keys = ["chrom", "strand"] if check_strand else ["chrom"]
        df = df.sort_values(group_keys + ["start", "end"])

        cluster_labels = pd.Series(index=df.index, dtype=object)
        global_offset = 0

        for _, group in df.groupby(group_keys, sort=False):
            group_sorted = group.sort_values("start")
            n = len(group_sorted)
            uf = UnionFind(n)

            starts = group_sorted["start"].to_numpy()
            ends = group_sorted["end"].to_numpy()

            for i in range(n):
                for j in range(i + 1, n):
                    if starts[j] - starts[i] > TOL:
                        break

                    if abs(int(ends[j]) - int(ends[i])) <= TOL:
                        uf.union(i, j)

            local_cluster = [uf.find(i) for i in range(n)]

            cluster_labels.loc[group_sorted.index] = [
                c + global_offset
                for c in local_cluster
            ]

            global_offset += n

        df = df.copy()
        df["cluster"] = cluster_labels.values

        cluster_tools = df.groupby("cluster")["tool"].unique()
        cluster_conf = df.groupby("cluster")["tool"].nunique()

        tools_all = sorted(df["tool"].unique())

        counts = pd.DataFrame(
            0.0,
            index=all_idx,
            columns=tools_all
        )

        for cluster_id, conf in cluster_conf.items():
            share = 1.0 / conf

            for tool in cluster_tools[cluster_id]:
                counts.loc[conf, tool] += share

        return counts

    counts_deep = per_tool_confidence_shares(df_deep)
    counts_nih = per_tool_confidence_shares(df_nih)

    tools_all = sorted(
        set(counts_deep.columns) |
        set(counts_nih.columns)
    )

    counts_deep = counts_deep.reindex(
        index=all_idx,
        columns=tools_all,
        fill_value=0.0
    )

    counts_nih = counts_nih.reindex(
        index=all_idx,
        columns=tools_all,
        fill_value=0.0
    )

    # ------------------------------------------------------------
    # Viridis palette
    # ------------------------------------------------------------

    viridis = sns.color_palette("Set2")



    confidence_colors = {
        conf: viridis[i]
        for i, conf in enumerate(all_idx)
    }

    # ------------------------------------------------------------
    # Helper for plotting stacked bars
    # ------------------------------------------------------------

    def make_stacked_plot(
        confidence_levels,
        output_path,
        plot_title,
        log=True
    ):
        fig, axes = plt.subplots(
            1,
            2,
            figsize=(12, 6),
            sharey=True
        )

        x = np.arange(len(tools_all))

        for ax, counts, title in zip(
            axes,
            [counts_deep, counts_nih],
            ["DEEP", "GSE138734"]
        ):
            bottom = np.zeros(len(tools_all))

            for conf in confidence_levels:
                values = counts.loc[
                    conf,
                    tools_all
                ].values

                ax.bar(
                    x,
                    values,
                    bottom=bottom,
                    color=confidence_colors[conf],
                    edgecolor="black",
                    linewidth=1.5
                )

                bottom += values

            ax.set_title(title)

            ax.set_xticks(x)
            ax.set_xticklabels(
                [NAME_MAP.get(tool, tool) for tool in tools_all],
                rotation=45,
                ha="right"
            )

            ax.set_xlabel("Tool")

            ax.yaxis.grid(
                True,
                linestyle="--",
                linewidth=1,
                color="lightgray"
            )

            ax.set_axisbelow(True)

        axes[0].set_ylabel("Amount of BSJs")

        title_suffix = (
            "(Strand Specific)"
            if check_strand
            else "(Strand Unspecific)"
        )

        fig.suptitle(
            f"{plot_title}\n{title_suffix}",
            y=1.02
        )

        sns.despine()

        plt.tight_layout()

        # Log scale
        if log:
            axes[0].set_yscale("log")

        plt.savefig(
            output_path,
            bbox_inches="tight"
        )

        plt.close()

    # ------------------------------------------------------------
    # Main plot: confidence 2-6
    # ------------------------------------------------------------

    root, _ = os.path.splitext(output_file)

    main_output = f"{root}.png"

    make_stacked_plot(
        confidence_levels=list(range(3, 7)),
        output_path=main_output,
        plot_title="Tool Contribution to Majority Vote Clusters of Consensus BSJs",
        log=False,
    )

    # ------------------------------------------------------------
    # Singleton plot: confidence 1
    # ------------------------------------------------------------

    singleton_output = f"{root}_singleton.png"

    make_stacked_plot(
        confidence_levels=[1,2],
        output_path=singleton_output,
        plot_title="Tool Contribution to Majority Vote Clusters"
    )

    # ------------------------------------------------------------
    # Separate legend
    # ------------------------------------------------------------

    legend_output = f"{root}_legend.png"

    fig, ax = plt.subplots(
        figsize=(8, 1.2)
    )

    ax.axis("off")

    handles = [
        plt.Rectangle(
            (0, 0),
            1,
            1,
            facecolor=confidence_colors[conf],
            edgecolor="black",
            linewidth=1.5
        )
        for conf in all_idx
    ]

    labels = [
        f"#{conf}"
        for conf in all_idx
    ]

    ax.legend(
        handles,
        labels,
        title="Confidence (# Tools)",
        loc="center",
        ncol=6,                  # wide rather than tall
        frameon=True,
        edgecolor="black",
        handlelength=1.5,
        columnspacing=1.5,
        handletextpad=0.5
    )

    plt.tight_layout()

    plt.savefig(
        legend_output,
        bbox_inches="tight"
    )

    plt.close()


def plot_tool_counts_intersection_bed_stacked_split(base_dir, output_file, check_strand=False):
    output_file = os.path.join(PLOT_OUT, output_file)
    base_dir = Path(base_dir)
    df_deep = build_bsj_union_of_intersection_files(base_dir / "DEEP" / "intersect_bed_pairs")
    df_nih = build_bsj_union_of_intersection_files(base_dir / "GSE138734" / "intersect_bed_pairs")

    all_idx = list(range(1, 7))

    def per_tool_confidence_shares(df):
        group_keys = ["chrom", "strand"] if check_strand else ["chrom"]
        df = df.sort_values(group_keys + ["start", "end"])

        cluster_labels = pd.Series(index=df.index, dtype=object)
        global_offset = 0

        for _, group in df.groupby(group_keys, sort=False):
            group_sorted = group.sort_values("start")
            n = len(group_sorted)
            uf = UnionFind(n)

            starts = group_sorted["start"].to_numpy()
            ends = group_sorted["end"].to_numpy()

            for i in range(n):
                for j in range(i + 1, n):
                    if starts[j] - starts[i] > TOL:
                        break
                    if abs(int(ends[j]) - int(ends[i])) <= TOL:
                        uf.union(i, j)

            local_cluster = [uf.find(i) for i in range(n)]
            cluster_labels.loc[group_sorted.index] = [c + global_offset for c in local_cluster]
            global_offset += n

        df = df.copy()
        df["cluster"] = cluster_labels.values

        cluster_tools = df.groupby("cluster")["tool"].unique()
        cluster_conf = df.groupby("cluster")["tool"].nunique()

        tools_all = sorted(df["tool"].unique())
        counts = pd.DataFrame(0.0, index=all_idx, columns=tools_all)

        for cluster_id, conf in cluster_conf.items():
            share = 1.0 / conf
            for tool in cluster_tools[cluster_id]:
                counts.loc[conf, tool] += share

        return counts

    counts_deep = per_tool_confidence_shares(df_deep)
    counts_nih = per_tool_confidence_shares(df_nih)

    tools_all = sorted(set(counts_deep.columns) | set(counts_nih.columns))
    counts_deep = counts_deep.reindex(columns=tools_all, fill_value=0.0)
    counts_nih = counts_nih.reindex(columns=tools_all, fill_value=0.0)

    cmap = plt.get_cmap("tab10")
    tool_colors = {tool: cmap(i % 10) for i, tool in enumerate(tools_all)}

    # Split into two groups: high confidence (6-4) and low confidence (3-1)
    idx_high = [6, 5, 4]
    idx_low = [3, 2, 1]

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(9, 7),
        gridspec_kw={"height_ratios": [3, 3]}
    )

    def draw_panel(ax, idx_subset):
        left_deep = np.zeros(len(idx_subset))
        left_nih = np.zeros(len(idx_subset))

        for tool in tools_all:
            vals_deep = counts_deep.loc[idx_subset, tool].values
            vals_nih = counts_nih.loc[idx_subset, tool].values

            ax.barh(idx_subset, -vals_deep, left=-left_deep, color=tool_colors[tool],
                    edgecolor="black", linewidth=0.5, label=tool)
            ax.barh(idx_subset, vals_nih, left=left_nih, color=tool_colors[tool],
                    edgecolor="black", linewidth=0.5)

            left_deep += vals_deep
            left_nih += vals_nih

        ax.set_yticks(idx_subset)
        ax.set_yticklabels([f"# {i}" for i in idx_subset])
        ax.invert_yaxis()

        max_count = max(left_deep.max(), left_nih.max())
        pad = max_count * 0.15 if max_count > 0 else 1
        ax.set_xlim(-max_count - pad, max_count + pad)

        xticks = np.unique(np.concatenate(
            [np.linspace(-max_count, max_count, 5, dtype=int), [0]]
        ))
        ax.set_xticks(xticks)
        ax.set_xticklabels([abs(x) for x in xticks])
        ax.axvline(0, color="black", linewidth=2)

        ax.xaxis.grid(True, linestyle="--", linewidth=1, color="lightgray")
        ax.set_axisbelow(True)

        for y, val in zip(idx_subset, left_deep):
            if val > 0:
                ax.text(-val, y, str(int(round(val))), va="center", ha="right", color="black", rotation=90)
        for y, val in zip(idx_subset, left_nih):
            if val > 0:
                ax.text(val, y, str(int(round(val))), va="center", ha="left", color="black", rotation=-90)

        sns.despine(ax=ax)

    draw_panel(ax_top, idx_high)
    draw_panel(ax_bot, idx_low)

    title_suffix = "(Strand Specific)" if check_strand else "(Strand Unspecific)"
    fig.suptitle(f"Tool Contribution to Consensus BSJs by Confidence Level\n{title_suffix}", y=0.98)

    ax_bot.set_xlabel("Unique BSJs")
    fig.text(0.04, 0.5, "Confidence Level (# Tools)", va="center", rotation="vertical")

    handles, labels = ax_top.get_legend_handles_labels()
    fig.legend(handles, labels, title="Tool", bbox_to_anchor=(1.15, 0.9), loc="upper left")

    plt.tight_layout(rect=[0.05, 0, 0.88, 0.95])
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

def annotate_tools(df, check_strand=True):
    df = df.sort_values(["chrom", "strand", "start", "end"]).copy()

    cluster_id = 0
    clusters = [0]

    for i in range(1, len(df)):
        prev = df.iloc[i - 1]
        curr = df.iloc[i]

        same_cluster = (
            curr["chrom"] == prev["chrom"]
            and abs(curr["start"] - prev["start"]) <= TOL
            and abs(curr["end"] - prev["end"]) <= TOL
        )
        if check_strand: 
            same_cluster = (
                curr["chrom"] == prev["chrom"]
                and curr["strand"] == prev["strand"]
                and abs(curr["start"] - prev["start"]) <= TOL
                and abs(curr["end"] - prev["end"]) <= TOL
            )

        if not same_cluster:
            cluster_id += 1

        clusters.append(cluster_id)

    df["cluster"] = clusters

    cluster_info = (
        df.groupby("cluster")
        .agg(
            tool_count=("tool", "nunique"),
            tools=("tool", lambda x: set(x)),
        )
        .reset_index()
    )

    return df.merge(cluster_info, on="cluster")

def compare_to_majority(base_dir, dataset, output_file):
    output_file = os.path.join(PLOT_OUT, output_file)
    df_total = build_bsj_union(base_dir, condition="total")
    df_polya = build_bsj_union(base_dir, condition="polya")
    # majority_total = (
    #     df_total.groupby(["chrom", "start", "end", "strand"])["tool"]
    #     .nunique()
    #     .reset_index(name="tool_count")
    # )

    # majority_polya = (
    #     df_polya.groupby(["chrom", "start", "end", "strand"])["tool"]
    #     .nunique()
    #     .reset_index(name="tool_count")
    # )
    
    majority_total = annotate_tools(df_total)
    majority_polya = annotate_tools(df_polya)
    
    # get all bsjs discovered by at least 2 tools for each lib
    at_leats_2_total = majority_total[majority_total["tool_count"] >= 2]
    at_leats_2_polya = majority_polya[majority_polya["tool_count"] >= 2]

    out_meta_polya = Path(DATA_DIR) / dataset / f"polya_at_least_2.csv"
    out_meta_total = Path(DATA_DIR) / dataset / f"total_at_least_2.csv"

    at_leats_2_polya.to_csv(f"{out_meta_polya.absolute()}", sep="\t")
    at_leats_2_total.to_csv(f"{out_meta_total.absolute()}", sep="\t")

    
    majority_total = majority_total[majority_total["tool_count"] >= 4]
    df_polya_majority = majority_polya.merge(
        majority_total[["chrom", "start", "end", "strand"]],
        on=["chrom", "start", "end", "strand"],
        how="inner"
    )

    grouped = (
        df_polya_majority.groupby(["chrom", "start", "end", "strand"])["tool"]
        .apply(set)
        .reset_index()
    )

    memberships = grouped["tool"].apply(lambda s: tuple(sorted(s)))

    membership_counts = memberships.value_counts()

    upset_data = from_memberships(membership_counts.index, data=membership_counts.values)

    fig = plt.figure(figsize=(14, 8))
    upset = UpSet(upset_data, show_counts=False, sort_by="cardinality")
    upset.plot(fig=fig)
    plt.subplots_adjust(top=0.75)  # move title higher up

    dataset = "GSE138734" if dataset == "NIH" else dataset
    plt.suptitle(f"PolyA BSJs Matching \n TotalRNA Consensus \n ({dataset})")

    plt.savefig(output_file, dpi=300)
    plt.close()


if __name__ == '__main__':
    main_data_dir = "../data_new"
    plot_merged_all(data_dir=main_data_dir)

    # plot_dataset(f"{main_data_dir}/GSE138734/merge_concatenated_beds", "NIH_tools.png", "NIH")
    # plot_dataset(f"{main_data_dir}/DEEP/merge_concatenated_beds", "DEEP_tools.png", "DEEP")

    plot_dataset_intersection(f"{main_data_dir}/GSE138734/", "GSE138734_tools_with_inter.png", "GSE138734")
    plot_dataset_intersection(f"{main_data_dir}/DEEP/", "DEEP_tool_with_inters.png", "DEEP")

    plot_tool_counts_intersecton_bed(
        base_dir=main_data_dir,
        output_file="tool_intersection_intersect.png"
    )
    
    plot_tool_counts_intersection_bed_stacked_1(
        base_dir=main_data_dir,
        check_strand=False,
        output_file="tool_intersection_intersect_stacked_tan.png"
    )
    sys.exit(0)
    # plot_tool_counts_intersection_bed_stacked_split(
    #     base_dir=main_data_dir,
    #     check_strand=False,
    #     output_file="tool_intersection_intersect_stacked_split.png"
    # )
    
    plot_tool_counts_intersecton_bed(
        base_dir=main_data_dir,
        output_file="tool_intersection_intersect_stsp.png",
        check_strand=True,
    )

    plot_tool_counts_mirrored(
        base_dir=f"{main_data_dir}/GSE138734/merge_concatenated_beds",
        dataset="NIH",
        output_file="NIH_tool_intersection.png"
    )
    
    plot_tool_counts_mirrored(
        base_dir=f"{main_data_dir}/DEEP/merge_concatenated_beds",
        dataset="DEEP",
        output_file="DEEP_tool_intersection.png"
    )
    
    plot_tool_counts_mirrored(
        base_dir=f"{main_data_dir}/GSE138734/merge_concatenated_beds",
        dataset="NIH",
        output_file="NIH_tool_intersection_stsp.png",
        check_starnd=True
    )
    
    plot_tool_counts_mirrored(
        base_dir=f"{main_data_dir}/DEEP/merge_concatenated_beds",
        dataset="DEEP",
        output_file="DEEP_tool_intersection_stsp.png",
        check_starnd=True
    )



    tools = ["circexplorer2", "circtools", "segemehl", "ciri", "find_circ", "circrna_finder"] 
    # plotting heatmaps of intersection beds per data set
    n, d, n_d =  run_jaccard_matrix_of_inter(tools, main_data_dir)
    plot_jaccard_heatmaps_imp(
        d,
        n,
        os.path.join(PLOT_OUT, "jaccard_heatmap_intersection_beds.png"),
        title="Pairwise Overlap of BSJs Shared Between Total and Poly(A) RNA-seq\nAcross Tools (Strand Unspecific)",
    )
    plot_jaccard_colorbar(
        os.path.join(PLOT_OUT, "jaccard_colorbar.png")
    )


    n, d, n_p, d_p, n_t, d_t  =  run_jaccard_matrix(tools, main_data_dir)
    # plotting megred total beds
    plot_jaccard_heatmaps_imp(
        d_t,
        n_t,
        os.path.join(PLOT_OUT, "jaccard_heatmap_total_beds.png"),
        title="Pairwise Overlap of BSJs in Total RNA-seq\nAcross Tools (Strand Unspecific)",
    )
    # plotting megred polya beds
    plot_jaccard_heatmaps_imp(
        d_p,
        n_p,
        os.path.join(PLOT_OUT, "jaccard_heatmap_polya_beds.png"),
        title="Pairwise Overlap of BSJs in Poly(A) RNA-seq\nAcross Tools (Strand Unspecific)",
    )

    # plot_upset(
    #     base_dir=f"{main_data_dir}/GSE138734/merge_concatenated_beds",
    #     condition="polya",
    #     dataset="NIH",
    #     output_file="NIH_polya_upset.png"
    # )
    # plot_upset(
    #     base_dir=f"{main_data_dir}/GSE138734/merge_concatenated_beds",
    #     condition="total",
    #     dataset="NIH",
    #     output_file="NIH_total_upset.png"
    # )
    # plot_upset(
    #     base_dir=f"{main_data_dir}/DEEP/merge_concatenated_beds",
    #     condition="polya",
    #     dataset="DEEP",
    #     output_file="DEEP_polya_upset.png"
    # )
    # plot_upset(
    #     base_dir=f"{main_data_dir}/DEEP/merge_concatenated_beds",
    #     condition="total",
    #     dataset="DEEP",
    #     output_file="DEEP_total_upset.png"
    # )
    
    

    # compare_to_majority(f"{main_data_dir}/DEEP/merge_concatenated_beds", "DEEP", "DEEP_gt.png")
    # compare_to_majority(f"{main_data_dir}/GSE138734/merge_concatenated_beds", "GSE138734", "NIH_gt.png")

    
    # n, d, n_p, d_p, n_t, d_t  =  run_jaccard_matrix(tools, main_data_dir, "-s")
    # plot_jaccard_heatmaps(n,d, "Poly(A) vs Total Strict")
    # plot_jaccard_heatmaps(n_p,d_p, "Poly(A) Strict")
    # plot_jaccard_heatmaps(n_t,d_t, "Total Strict")


    
    # # n, d, n_p, d_p, n_t, d_t  =  run_compare_matrix(tools, main_data_dir)
    # # plot_comp_heatmaps(n,d, "Poly(A) vs Total")
    # # plot_comp_heatmaps(n_p,d_p, "Poly(A)")
    # # plot_comp_heatmaps(n_t,d_t, "Total")
