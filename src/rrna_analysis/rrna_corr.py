from adjustText import adjust_text
from collections import defaultdict
import json
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd
import seaborn as sns

import statsmodels.api as sm

from scipy.stats import pearsonr, spearmanr, zscore
from pathlib import Path
import sys



MAIN_DATA_DIR = sys.argv[1]
OUT_DIR = sys.argv[2]
USE_FILER = "" if len(sys.argv) < 4 else sys.argv[3]
DATA_SET = OUT_DIR.split("/")[-1]

CONF_BSJ_POLYA = None
CONF_BSJ_TOTAL = None
if USE_FILER == "strict":
    polya_meta = Path(MAIN_DATA_DIR) / "polya_at_least_2.csv"
    total_meta = Path(MAIN_DATA_DIR) / "total_at_least_2.csv"
    CONF_BSJ_POLYA = pd.read_csv(polya_meta, sep="\t", index_col=0)
    CONF_BSJ_TOTAL = pd.read_csv(total_meta, sep="\t", index_col=0)
    print(CONF_BSJ_POLYA.head())
    print(CONF_BSJ_TOTAL.head())
    

# parse read amount per sample bam
READS_AMOUNT = dict()
RRNA_READS_AMOUNT = dict()

def parse_bed(bed_file_path: str, data_origin: str, use_filer: bool=False):
    """
    Reads bed file using pyranges and returns a two keys and the sum
    of bsj reads from the bed.
    :returns: sample, tool, sum
    """
    # get file name and extract tool and sample
    filename = os.path.basename(bed_file_path)
    # filename needs to be formatted like this: sample.tool.bed
    comp = filename.split(".")
    sample = "_".join(comp[0].split("_")[0:2])

    tool = bed_file_path.split("/")[-2].replace("_filtered_blacklist", "")

    # read bed
    df = pd.read_csv(
        bed_file_path,
        sep="\t",
        header=None,
        usecols=range(6),
        names=[
            "chrom",
            "start",
            "end",
            "name",
            "score",
            "strand",
        ],
        index_col=False,
    )

    if use_filer:
        # get corresponding filter df
        filter_df = None
        if data_origin == "total":
            filter_df = CONF_BSJ_TOTAL
        elif data_origin == "polya":
            filter_df = CONF_BSJ_POLYA
    
        # remove any bsj that was not detected by at least 2 tools 
        if filter_df is not None:
            merge_cols = ["chrom", "start", "end", "strand"]

            df = df.merge(
                filter_df[merge_cols].drop_duplicates(),
                on=merge_cols,
                how="inner",
            )
            

    # sum # of bsj_reads
    num_bsj_reads = df["score"].sum()

    return sample, tool, int(num_bsj_reads)


def parse_featurecount(featurecounts_file_path):
    """
    Reads featurecounts file and returns a key and the sum of rRNA spanning reads per tool.
    :returns: tool, sum
    """
    # get file name and extract tool and sample
    filename = os.path.basename(featurecounts_file_path)
    # filename needs to be formatted like this: sample.origin.featurecounts.txt.summary
    # (Important is that the first element after split(".") is the sample name)
    comp = filename.split(".")
    # sample = comp[0]
    sample = "_".join(comp[0].split("_")[0:2])


    df = pd.read_csv(featurecounts_file_path, sep="\t", header=None, index_col=0)
    df = df.transpose()
    df.iloc[:, 1:] = df.iloc[:, 1:].astype(int)
    # num_rRNA_sp_reads = df["Assigned"] + df["Unassigned_MultiMapping"]
    num_rRNA_sp_reads = df["Assigned"] # now I am calling feature counts correctly (with -M and --fraction)
    return sample, num_rRNA_sp_reads.iloc[0]


def compute_corr(bed_paths, origin, out, use_filer: bool=False):
    bsj_dict = defaultdict(dict)
    bsj_samples = set()
    tools = set()

    # load num_bsj_reads into dict:
    # tools -> samples -> nums
    for bed_file_path in bed_paths:
        sample, tool, num_bsj_reads = parse_bed(bed_file_path.strip("\n"), data_origin=data_origin,use_filer=use_filer)
        bsj_dict[tool][sample] = num_bsj_reads
        bsj_samples.add(sample)
        tools.add(tool)

    if len(bsj_samples & RRNA_READS_AMOUNT.keys()) != len(bsj_samples):
        print(f"Samples missmatching between BED files and rrna_spanning_reads files: \n BED: {bsj_samples} \n vs. \n RRNA: {RRNA_READS_AMOUNT.keys()}")

    # save bsj_dict
    bsj_out = os.path.join(OUT_DIR,f"{origin}.bsj_amount.json")
    with open(bsj_out, "w") as f:
        json.dump(bsj_dict, f, indent=4)


    # compute corr per tool
    correlations = dict()
    for tool in tools:
        X = []
        Y = []

        for sample in bsj_samples:
            bsj = bsj_dict[tool][sample]
            rrna_frac = RRNA_READS_AMOUNT[sample] / READS_AMOUNT[sample]

            X.append(rrna_frac)
            Y.append(bsj)

        X = np.array(X)
        Y = np.array(Y)

        # compute correlation and significance
        # r, p_value = pearsonr(X, Y)
        # r, p_value = spearmanr(X, Y)

        r, p_value, plot_path = plot_tool_correlation(
            X, Y, tool, out, data_origin
        )

        correlations[tool] = {"r": r, "p": p_value}


    return correlations


def rrna_analysis(total_bed_paths, data_origin, use_filer: bool=False):
    json_path = f"{data_origin}.rna_rrna_corr.json"
    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, json_path)
    corr_dict = compute_corr(total_bed_paths, data_origin, OUT_DIR, use_filer)
    with open(out, "w") as f:
        json.dump(corr_dict, f, indent=4)


def read_bam_meta(path_to_meta, read_dict):
    with open(path_to_meta) as f:
        lines = f.readlines()
        for line in lines:
            if "File" in line:
                continue
            sample = "_".join(line.split("\t")[0].split("/")[-1].split(".")[0].split("_")[0:2])
            amount = int(line.split("\t")[-1].strip("\n"))
            read_dict[sample] = amount

            
def plot_tool_correlation(X, Y, tool, out, data_origin):
    X = np.asarray(X)
    Y = np.asarray(Y)

    # Remove invalid values
    mask = np.isfinite(X) & np.isfinite(Y)
    X = X[mask]
    Y = Y[mask]

    # Spearman correlation
    r, p_value = spearmanr(X, Y)

    plot_dir = os.path.join(out, "per_tool_plots", data_origin)
    os.makedirs(plot_dir, exist_ok=True)

    fig, ax = plt.subplots(figsize=(7, 6))

    # Scatter
    ax.scatter(
        X,
        Y,
        alpha=0.7,
        edgecolors="none",
        label="Observations",
    )

    # Linear regression trend
    if len(X) >= 2:
        slope, intercept = np.polyfit(X, Y, 1)

        x_line = np.linspace(X.min(), X.max(), 100)
        y_line = slope * x_line + intercept

        ax.plot(
            x_line,
            y_line,
            linewidth=2,
            label="Linear trend",
        )

    # Labels
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(
        f"{tool}\n"
        f"Spearman ρ = {r:.3f}, p = {p_value:.3g}"
    )

    ax.grid(True, alpha=0.2)
    ax.legend()

    fig.tight_layout()

    # Save
    output_path = os.path.join(plot_dir, f"{tool}.png")
    fig.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    return r, p_value, output_path


if __name__ == "__main__":
    polya_bam_amount = os.path.join(MAIN_DATA_DIR, "polya", "bam_meta", "counts.txt")
    total_bam_amount = os.path.join(MAIN_DATA_DIR, "total", "bam_meta", "counts.txt")
    read_bam_meta(polya_bam_amount, READS_AMOUNT)
    read_bam_meta(total_bam_amount, READS_AMOUNT)
    
    polya_bam_rrna_amount = os.path.join(MAIN_DATA_DIR, "polya", "rrna_reads", "rrna_spanning_reads.tsv")
    total_bam_rrna_amount = os.path.join(MAIN_DATA_DIR, "total", "rrna_reads", "rrna_spanning_reads.tsv")
    read_bam_meta(total_bam_rrna_amount, RRNA_READS_AMOUNT)
    read_bam_meta(polya_bam_rrna_amount, RRNA_READS_AMOUNT)

    if READS_AMOUNT.keys() != RRNA_READS_AMOUNT.keys():
        print(f"Samples missmatching between bam_meta files and rrna_spanning_reads files: \n BAM_META: {READS_AMOUNT.keys()} \n vs. \n RRNA: {RRNA_READS_AMOUNT.keys()}")


    use_filer = False
    if USE_FILER == "strict":
        use_filer = True
        
    for data_origin in ["total", "polya"]:
        bed_files = []
        bed_dir = os.path.join(MAIN_DATA_DIR, data_origin, "filtered_bed_min_blacklist")
        for di, _, files in os.walk(bed_dir):
            for file in files:
                path_to_file = os.path.join(os.path.abspath(di), file)
                bed_files.append(path_to_file)

        rrna_analysis(bed_files, data_origin, use_filer=use_filer)
