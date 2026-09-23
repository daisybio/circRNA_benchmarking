import os
import subprocess
import sys

MAIN_DATA_DIR = sys.argv[1]
BEDTYPE = "filtered_bed_min_blacklist"


def run_merge(d_type: str):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "merge_concatenated_beds", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)

    for dirpath, _, files in os.walk(
        os.path.join(MAIN_DATA_DIR, "./concatenated_bed_per_tool/", d_type)
    ):
        for file in files:
            in_path = os.path.join(os.path.abspath(dirpath), file)
            tool = file.split(".")[0]
            out_path = f"{outdir_prefix}/{tool}.{d_type}.merged.bed"
    #        cmd = f"bedtools merge -i {in_path} -c 4,5,6 -o distinct -s > {out_path}"

            cmd = (
                f"bedtools merge -i {in_path} -c 6 -o distinct "
                f"| awk 'BEGIN{{OFS=\"\\t\"}} {{print $1,$2,$3,\".\",\".\",$4}}' "
                f"> {out_path}"
            )
            # print(cmd)
            subprocess.run(cmd, shell=True, check=True)


def run_sort_concat(d_type: str):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "concatenated_bed_per_tool", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)

    for dirpath, _, files in os.walk(os.path.join(MAIN_DATA_DIR, d_type, BEDTYPE)):
        if dirpath.endswith("filtered_blacklist"):
            in_path = os.path.abspath(dirpath)
            tool = dirpath.split("/")[-1]
            out_path = f"{outdir_prefix}/{tool}.{d_type}.all.bed"
            cmd = f"sort -k1,1 -k2,2n {in_path}/* > {out_path}"
            subprocess.run(cmd, shell=True, check=True)


def run_sort_concat_all(d_type: str):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "concatenated_all", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)

    in_path = os.path.join(MAIN_DATA_DIR, "merge_concatenated_beds", d_type)
    out_path = f"{outdir_prefix}/{d_type}_concat_all.bed"
    cmd = f"sort -k1,1 -k2,2n {in_path}/* > {out_path}"
    subprocess.run(cmd, shell=True, check=True)

def run_merge_all(d_type: str):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "merged_all", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)
    in_path = os.path.join(MAIN_DATA_DIR, "concatenated_all/", d_type, f"{d_type}_concat_all.bed")
    out_path = f"{outdir_prefix}/{d_type}_merged_all.bed"
    # cmd = f"bedtools merge -i {in_path} -c 4,5,6 -o distinct -s > {out_path}"
    cmd = (
        f"bedtools merge -i {in_path} -c 6 -o distinct "
        f"| awk 'BEGIN{{OFS=\"\\t\"}} {{print $1,$2,$3,\".\",\".\",$4}}' "
        f"> {out_path}"
    )
    subprocess.run(cmd, shell=True, check=True)


def run_intersect(tools):
    os.makedirs(os.path.join(MAIN_DATA_DIR, "intersect_bed_pairs"), exist_ok=True)
    for tool in tools:
        out_path = os.path.join(MAIN_DATA_DIR, "intersect_bed_pairs", f"{tool}.intersect.bed")
        polya_path = os.path.join(MAIN_DATA_DIR, f"merge_concatenated_beds/polya/{tool}.polya.merged.bed")
        total_path = os.path.join(MAIN_DATA_DIR, f"merge_concatenated_beds/total/{tool}.total.merged.bed")

        cmd = f"bedtools intersect -a {polya_path} -b {total_path} | sort -k1,1 -k2,2n > {out_path}"
        subprocess.run(cmd, shell=True, check=True)

        
        
        
import os
import subprocess
import pandas as pd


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


def merge_with_tolerance(d_type: str, tol: int = 10):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "merge_concatenated_beds", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)

    for dirpath, _, files in os.walk(
        os.path.join(MAIN_DATA_DIR, "./concatenated_bed_per_tool/", d_type)
    ):
        for file in files:
            in_path = os.path.join(os.path.abspath(dirpath), file)
            tool = file.split(".")[0]
            out_path = f"{outdir_prefix}/{tool}.{d_type}.merged.bed"

            df = pd.read_csv(
                in_path, sep="\t", header=None,
                usecols=[0, 1, 2, 5],
                names=["chrom", "start", "end", "strand"],
                dtype={"chrom": str, "start": int, "end": int, "strand": str},
            )
            df = df.sort_values(["chrom", "strand", "start"])

            merged_chunks = [
                _cluster_group(group, tol)
                for _, group in df.groupby(["chrom", "strand"], sort=False)
            ]
            merged = pd.concat(merged_chunks, ignore_index=True)
            merged = merged.sort_values(["chrom", "start"])

            merged["name"] = "."
            merged["score"] = "."
            merged = merged[["chrom", "start", "end", "name", "score", "strand"]]
            merged.to_csv(out_path, sep="\t", header=False, index=False)


def merge_with_tolerance_all(d_type: str, tol: int = 10):
    outdir_prefix = os.path.join(MAIN_DATA_DIR, "merged_all", d_type)
    os.makedirs(outdir_prefix, exist_ok=True)

    in_path = os.path.join(MAIN_DATA_DIR, "concatenated_all", d_type, f"{d_type}_concat_all.bed")
    out_path = f"{outdir_prefix}/{d_type}_merged_all.bed"

    df = pd.read_csv(
        in_path, sep="\t", header=None,
        usecols=[0, 1, 2, 5],
        names=["chrom", "start", "end", "strand"],
        dtype={"chrom": str, "start": int, "end": int, "strand": str},
    )
    df = df.sort_values(["chrom", "strand", "start"])

    merged_chunks = [
        _cluster_group(group, tol)
        for _, group in df.groupby(["chrom", "strand"], sort=False)
    ]
    merged = pd.concat(merged_chunks, ignore_index=True)
    merged = merged.sort_values(["chrom", "start"])

    merged["name"] = "."
    merged["score"] = "."
    merged = merged[["chrom", "start", "end", "name", "score", "strand"]]
    merged.to_csv(out_path, sep="\t", header=False, index=False)

    
    
def _read_bed(path: str) -> pd.DataFrame:
    df = pd.read_csv(
        path, sep="\t", header=None,
        usecols=[0, 1, 2, 5],
        names=["chrom", "start", "end", "strand"],
        dtype={"chrom": str, "start": int, "end": int, "strand": str},
    )
    return df


def _match_group(a: pd.DataFrame, b: pd.DataFrame, tol: int) -> pd.DataFrame:
    """a, b: single (chrom, strand) group, each sorted by start."""
    a = a.reset_index(drop=True)
    b = b.reset_index(drop=True)

    b_starts = b["start"].to_numpy()
    b_ends = b["end"].to_numpy()

    keep_mask = []
    j_start = 0  # sliding window lower bound into b (sorted by start)

    for i in range(len(a)):
        a_start = a.at[i, "start"]
        a_end = a.at[i, "end"]

        # advance window past b entries whose start is too far below a_start - tol
        while j_start < len(b) and b_starts[j_start] < a_start - tol:
            j_start += 1

        matched = False
        j = j_start
        while j < len(b) and b_starts[j] <= a_start + tol:
            if abs(int(b_ends[j]) - int(a_end)) <= tol:
                matched = True
                break
            j += 1

        keep_mask.append(matched)

    return a[keep_mask]


def run_intersect_with_tolerance(tools, tol: int = 10):
    outdir = os.path.join(MAIN_DATA_DIR, "intersect_bed_pairs")
    os.makedirs(outdir, exist_ok=True)

    for tool in tools:
        out_path = os.path.join(outdir, f"{tool}.intersect.bed")
        polya_path = os.path.join(
            MAIN_DATA_DIR, f"merge_concatenated_beds/polya/{tool}.polya.merged.bed"
        )
        total_path = os.path.join(
            MAIN_DATA_DIR, f"merge_concatenated_beds/total/{tool}.total.merged.bed"
        )

        a = _read_bed(total_path).sort_values(["chrom", "strand", "start"])
        b = _read_bed(polya_path).sort_values(["chrom", "strand", "start"])

        kept_chunks = []
        for (chrom, strand), a_group in a.groupby(["chrom", "strand"], sort=False):
            b_group = b[(b["chrom"] == chrom) & (b["strand"] == strand)]
            if b_group.empty:
                continue
            kept_chunks.append(_match_group(a_group, b_group, tol))

        if kept_chunks:
            result = pd.concat(kept_chunks, ignore_index=True)
        else:
            result = pd.DataFrame(columns=["chrom", "start", "end", "strand"])

        result = result.sort_values(["chrom", "start"])
        result["name"] = "."
        result["score"] = "."
        result = result[["chrom", "start", "end", "name", "score", "strand"]]
        result.to_csv(out_path, sep="\t", header=False, index=False)


if __name__ == "__main__":
    run_sort_concat("total")
    run_sort_concat("polya")
    print("Sorted and concatenated beds")


    # run_merge("total")
    # run_merge("polya")
    merge_with_tolerance("total")
    merge_with_tolerance("polya")
    print("Merged concatenated beds")

    ## extract tools
    tools = set()
    for dirpath, _, files in os.walk(os.path.join(MAIN_DATA_DIR, "polya", BEDTYPE)):
        if dirpath.endswith("filtered_blacklist"):
            in_path = os.path.abspath(dirpath)
            tool = dirpath.split("/")[-1]
            tools.add(tool)

    # run_intersect(tools)
    run_intersect_with_tolerance(tools)
    print("Intersected merged beds")

    run_sort_concat_all("total")
    run_sort_concat_all("polya")
    print("Merged tool-wise merged beds")
    
    # run_merge_all("total")
    # run_merge_all("polya")
    merge_with_tolerance_all("total")
    merge_with_tolerance_all("polya")
    print("Intersected merged tool-wise merged beds")
