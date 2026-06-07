from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


BASE_DIR = Path("/home/xiuyuan/nfs/xiuyuan/selected_7tissues/scarce")
OUTPUT_DIR = BASE_DIR / "figure"
EPS = 1e-12


def normalize_mixture_index(index):
    normalized = []
    for value in index:
        text = str(value).strip('"')
        if text.startswith("Bulk_") and text[5:].isdigit():
            normalized.append(f"Mixture{text[5:]}")
        else:
            normalized.append(text)
    return pd.Index(normalized)


def ratio_sort_key(path: Path):
    return float(path.name.replace("ratio", ""))


def infer_target_cell_type(case_name: str, cell_types):
    matches = [cell_type for cell_type in cell_types if case_name.endswith(cell_type)]
    if not matches:
        raise ValueError(f"Cannot infer target cell type from case name: {case_name}")
    return max(matches, key=len)


def align_prediction_and_truth(method_path: Path, bulk_ratio_path: Path, target_cell_type: str):
    pred_df = pd.read_csv(method_path, sep="\t", index_col=0)
    true_df = pd.read_csv(bulk_ratio_path, sep="\t", index_col=0)

    pred_df.index = normalize_mixture_index(pred_df.index)
    true_df.index = normalize_mixture_index(true_df.index)
    true_df.columns = normalize_mixture_index(true_df.columns)

    true_t = true_df.T
    common_ct_transposed = pred_df.columns.intersection(true_t.columns)
    common_mix_transposed = pred_df.index.intersection(true_t.index)
    common_ct_original = pred_df.columns.intersection(true_df.columns)
    common_mix_original = pred_df.index.intersection(true_df.index)

    if (
        len(common_ct_original) + len(common_mix_original)
        > len(common_ct_transposed) + len(common_mix_transposed)
    ):
        true_t = true_df

    common_ct = pred_df.columns.intersection(true_t.columns)
    if target_cell_type not in common_ct:
        raise ValueError(f"{target_cell_type} is not present in both files.")

    pred_df = pred_df[[target_cell_type]].apply(pd.to_numeric, errors="coerce")
    true_aligned = true_t[[target_cell_type]].apply(pd.to_numeric, errors="coerce")

    common_mix = pred_df.index.intersection(true_aligned.index)
    if len(common_mix) == 0:
        raise ValueError("No common mixtures/samples between prediction and bulkRatio.")

    pred_df = pred_df.loc[common_mix]
    true_aligned = true_aligned.loc[common_mix]

    if pred_df.isna().any().any() or true_aligned.isna().any().any():
        raise ValueError("Aligned matrices contain non-numeric or missing values.")

    return pred_df, true_aligned


def calculate_relative_error(pred_df: pd.DataFrame, true_df: pd.DataFrame, target_cell_type: str):
    pred = pred_df[target_cell_type].to_numpy(dtype=float)
    true = true_df[target_cell_type].to_numpy(dtype=float)
    rel_error = np.full_like(true, np.nan, dtype=float)
    np.divide(np.abs(pred - true), np.abs(true), out=rel_error, where=np.abs(true) > EPS)
    return pd.Series(rel_error, index=pred_df.index, name="relative_error").dropna()


def save_method_boxplot(
    method_df: pd.DataFrame,
    case_name: str,
    target_cell_type: str,
    method: str,
    output_path: Path,
):
    ratio_order = sorted(method_df["ratio"].unique(), key=float)
    sns.set_theme(style="whitegrid", context="notebook")

    fig, ax = plt.subplots(figsize=(9, 5.5))
    sns.boxplot(
        data=method_df,
        x="ratio",
        y="relative_error",
        order=ratio_order,
        color="#9ecae1",
        linewidth=1,
        fliersize=3,
        ax=ax,
    )
    sns.stripplot(
        data=method_df,
        x="ratio",
        y="relative_error",
        order=ratio_order,
        color="#222222",
        size=2.4,
        alpha=0.45,
        jitter=0.18,
        ax=ax,
    )
    ax.set_xlabel("Ratio")
    ax.set_ylabel(f"Relative error per mixture ({target_cell_type})")
    ax.set_title(f"{case_name} - {method}")
    ax.set_ylim(0, 1)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def mixture_sort_value(value):
    text = str(value)
    if text.startswith("Mixture") and text[7:].isdigit():
        return int(text[7:])
    return 10**9


def calculate_case(case_dir: Path):
    rows = []
    failures = []
    target_cell_type = None

    ratio_dirs = sorted(
        [p for p in case_dir.iterdir() if p.is_dir() and p.name.startswith("ratio")],
        key=ratio_sort_key,
    )

    for ratio_dir in ratio_dirs:
        ratio = ratio_dir.name.replace("ratio", "")
        bulk_ratio_path = ratio_dir / "bulkRatio.txt"
        result_dir = ratio_dir / "result"

        if not bulk_ratio_path.is_file() or not result_dir.is_dir():
            failures.append((ratio_dir.name, "-", "missing input"))
            continue

        for method_path in sorted(result_dir.glob("*.txt")):
            method = method_path.stem
            try:
                if target_cell_type is None:
                    first_pred = pd.read_csv(method_path, sep="\t", index_col=0, nrows=0)
                    target_cell_type = infer_target_cell_type(case_dir.name, first_pred.columns)
                pred_df, true_df = align_prediction_and_truth(
                    method_path, bulk_ratio_path, target_cell_type
                )
                rel_error = calculate_relative_error(pred_df, true_df, target_cell_type)
                for mixture, value in rel_error.items():
                    rows.append(
                        {
                            "case": case_dir.name,
                            "method": method,
                            "ratio": ratio,
                            "mixture": mixture,
                            "cell_type": target_cell_type,
                            "relative_error": float(value),
                        }
                    )
            except Exception as exc:
                failures.append((case_dir.name, ratio_dir.name, method, str(exc)))

    if not rows:
        return [], failures

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    detail_df = pd.DataFrame(rows)
    detail_df["_ratio_sort"] = detail_df["ratio"].astype(float)
    detail_df["_mixture_sort"] = detail_df["mixture"].map(mixture_sort_value)
    detail_df = detail_df.sort_values(["method", "_ratio_sort", "_mixture_sort"]).drop(
        columns=["_ratio_sort", "_mixture_sort"]
    )
    detail_path = OUTPUT_DIR / f"{case_dir.name}_relative_error_by_mixture.tsv"
    detail_df.to_csv(detail_path, sep="\t", index=False)

    plot_paths = []
    for method, method_df in detail_df.groupby("method", sort=True):
        output_path = OUTPUT_DIR / f"{case_dir.name}_{method}_relative_error_boxplot.png"
        save_method_boxplot(method_df, case_dir.name, target_cell_type, method, output_path)
        plot_paths.append(output_path)

    return [detail_path] + plot_paths, failures


def main():
    all_paths = []
    all_failures = []

    case_dirs = sorted(
        [
            p
            for p in BASE_DIR.iterdir()
            if p.is_dir() and p.name != "figure" and any(p.glob("ratio*/bulkRatio.txt"))
        ]
    )

    for case_dir in case_dirs:
        paths, failures = calculate_case(case_dir)
        all_paths.extend(paths)
        all_failures.extend(failures)

    if not all_paths:
        raise SystemExit("No relative errors were calculated.")

    print(f"Saved {len(all_paths)} files:")
    for path in all_paths:
        print(path)

    if all_failures:
        print("\nFailures:")
        for case, ratio, method, message in all_failures:
            print(f"{case}/{ratio}/{method}: {message}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
