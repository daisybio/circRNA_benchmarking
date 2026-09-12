import json
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import sys
import os

MAIN_DATA_DIR = sys.argv[1]
dataset_name = MAIN_DATA_DIR.split("/")[-1]


palette = {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       
    "Total": "#CFD5E8",   # 1st color from seaborn's colorblind palette
    "Poly(A)": "#D9E8E5",       

}
edge_colorpalette= {
    # "total": cb_palette[0],   # 1st color from seaborn's colorblind palette
    # "polya": cb_palette[1],       # keep your green
    "Total": "#324068",   # 1st color from seaborn's colorblind palette
    "Poly(A)": "#465553",       # keep your green

}

sns.set_theme(style="ticks", context="paper", palette="colorblind")

sns.set_context(
    "paper"
)

# Input files
polya_file = os.path.join(MAIN_DATA_DIR, "polya.bsj_amount.json")
total_file = os.path.join(MAIN_DATA_DIR, "total.bsj_amount.json")

# Load JSONs
with open(polya_file) as f:
    polya_data = json.load(f)

with open(total_file) as f:
    total_data = json.load(f)

tools = polya_data.keys()

all_data = []
for tool in tools:
    polya_vals = polya_data[tool]
    total_vals = total_data[tool]

    # Extract per-sample values
    for sample in polya_vals.keys():
        all_data.append({
            "Tool": tool,
            "Type": "polyA",
            "Count": polya_vals.get(sample, 0)
        })
    
    for sample in total_vals.keys():
        all_data.append({
            "Tool": tool,
            "Type": "total",
            "Count": total_vals.get(sample, 0)
        })

df = pd.DataFrame(all_data)


name_map = { 'segemehl': 'Segemehl',
    'circtools': 'circtools',
    'ciri': 'CIRI',
    'circexplorer2': 'CIRCexplorer2',
    'find_circ':'find_circ',
    'circrna_finder':'circRNA_Finder',
    }

name_map_1 = { 'polyA': 'Poly(A)',
'total':'Total'
    }
df['Tool'] = df['Tool'].replace(name_map)
df['Type'] = df['Type'].replace(name_map_1)
tool_order = sorted(df["Tool"].unique())
plt.figure(figsize=(6, 4))
    
ax = sns.boxplot(
    data=df,
    x="Tool", y="Count", hue="Type",
    palette=palette,
    order=tool_order,            # enforce alphabetical order
    hue_order=["Total", "Poly(A)"],
    showcaps=True,showfliers=False, 
    boxprops={'edgecolor': 'black'},       # ⬅ add black edge
    medianprops={'color': 'black'},        # optional: make median line black
    capprops={'color': 'black'},           # optional: black whisker caps
    whiskerprops={'color': 'black', 'linewidth': 1} ,
    legend=False,
)
for hue, container in zip(["Total", "Poly(A)"], ax.containers):
    for box in container.boxes:
        box.set_edgecolor(edge_colorpalette[hue])
        box.set_linewidth(2)

ax.yaxis.grid(True, linestyle='--', color='gray', alpha=0.7)
sns.stripplot(
    data=df,
    x="Tool", y="Count", hue="Type",
    order=tool_order,            # enforce alphabetical order
    hue_order=["Total", "Poly(A)"],
    dodge=True, jitter=True, alpha=0.9, size=4, color="black",
    legend=False,
)


ax.set_title(f"BSJ Evidence per Tool in {dataset_name}", fontsize=16)
ax.set_ylabel("BSJ Evidence Reads per Sample")
ax.set_xlabel("Tool")

# ax.set_yscale("log")
#plt.xticks(rotation=45)
# Fix double legend (boxplot + stripplot)

sns.despine()
plt.tight_layout()
out = os.path.join(MAIN_DATA_DIR, "all_tools_bsj_amount_boxplot_jitter.png")
plt.savefig(out, dpi=300)
plt.close()
