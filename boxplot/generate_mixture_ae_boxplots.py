from pathlib import Path
import os

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


BASE_DIR = Path(
    os.environ.get(
        "SELECTED_TISSUES_BASE_DIR",
        "/home/xiuyuan/nfs/xiuyuan/selected_7tissues/new",
    )
)
DETAIL_OUTPUT_PATH = Path(
    os.environ.get(
        "MIXTURE_AE_OUTPUT",
        str(BASE_DIR / "mixture_absolute_error.txt"),
    )
)
PLOT_FOLDER = "MixtureAEBoxplot"


def normalize_mixture_index(index):
    normalized = []
    for value in index:
        text = str(value)
        if text.startswith("Bulk_") and text[5:].isdigit():
            normalized.append(f"Mixture{text[5:]}")
        else:
            normalized.append(text)
    return pd.Index(normalized)


def align_prediction_and_truth(method_path: Path, bulk_ratio_path: Path):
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
    if len(common_ct) == 0:
        raise ValueError("No common cell types between prediction and bulkRatio.")

    pred_df = pred_df[common_ct]
    true_aligned = true_t[common_ct]

    if not pred_df.index.equals(true_aligned.index):
        common_mix = pred_df.index.intersection(true_aligned.index)
        if len(common_mix) == 0:
            raise ValueError("No common mixtures/samples between prediction and bulkRatio.")
        pred_df = pred_df.loc[common_mix]
        true_aligned = true_aligned.loc[common_mix]

    pred_df = pred_df.apply(pd.to_numeric, errors="coerce")
    true_aligned = true_aligned.apply(pd.to_numeric, errors="coerce")
    if pred_df.isna().any().any() or true_aligned.isna().any().any():
        raise ValueError("Aligned matrices contain non-numeric or missing values.")

    return pred_df, true_aligned


def calculate_mixture_absolute_error(pred_df: pd.DataFrame, true_df: pd.DataFrame):
    return (pred_df - true_df).abs().sum(axis=1)


def iter_level_dirs():
    for tissue_dir in sorted(p for p in BASE_DIR.iterdir() if p.is_dir()):
        for level_dir in sorted(
            p for p in tissue_dir.iterdir() if p.is_dir() and p.name.startswith("level")
        ):
            yield tissue_dir, level_dir


def save_boxplot(level_df: pd.DataFrame, output_path: Path):
    methods = sorted(level_df["method"].unique())

    fig_width = max(8, 0.75 * len(methods))
    fig, ax = plt.subplots(figsize=(fig_width, 5))
    sns.boxplot(
        data=level_df,
        x="method",
        y="absolute_error",
        order=methods,
        color="#8fb6d9",
        fliersize=3,
        ax=ax,
    )
    sns.stripplot(
        data=level_df,
        x="method",
        y="absolute_error",
        order=methods,
        color="#333333",
        size=2.5,
        alpha=0.55,
        jitter=0.18,
        ax=ax,
    )
    ax.set_xlabel("Method")
    ax.set_ylabel("AE per mixture")
    ax.set_title(f"{level_df['tissue'].iloc[0]} {level_df['level'].iloc[0]}")
    ax.tick_params(axis="x", rotation=35)
    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    rows = []
    failures = []

    for tissue_dir, level_dir in iter_level_dirs():
        bulk_ratio_path = level_dir / "bulkRatio.txt"
        result_dir = level_dir / "result"

        if not bulk_ratio_path.is_file() or not result_dir.is_dir():
            failures.append((tissue_dir.name, level_dir.name, "-", "missing input"))
            continue

        for method_path in sorted(result_dir.glob("*.txt")):
            method = method_path.stem
            try:
                pred_df, true_df = align_prediction_and_truth(method_path, bulk_ratio_path)
                mixture_ae = calculate_mixture_absolute_error(pred_df, true_df)
                for mixture, absolute_error in mixture_ae.items():
                    rows.append(
                        {
                            "tissue": tissue_dir.name,
                            "level": level_dir.name,
                            "method": method,
                            "mixture": mixture,
                            "absolute_error": float(absolute_error),
                            "n_cell_types": pred_df.shape[1],
                        }
                    )
            except Exception as exc:
                failures.append((tissue_dir.name, level_dir.name, method, str(exc)))

    if not rows:
        raise SystemExit("No mixture absolute errors were calculated.")

    detail_df = pd.DataFrame(rows).sort_values(["tissue", "level", "method", "mixture"])
    DETAIL_OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    detail_df.to_csv(DETAIL_OUTPUT_PATH, sep="\t", index=False)

    plot_paths = []
    for (tissue, level), level_df in detail_df.groupby(["tissue", "level"], sort=True):
        tissue_dir = BASE_DIR / tissue
        output_dir = tissue_dir / PLOT_FOLDER
        output_dir.mkdir(exist_ok=True)
        output_path = output_dir / f"{level}_mixture_AE_boxplot.png"
        save_boxplot(level_df, output_path)
        plot_paths.append(output_path)

    print(f"Saved {len(detail_df)} mixture absolute errors to {DETAIL_OUTPUT_PATH}")
    print(f"Saved {len(plot_paths)} boxplots.")
    for path in plot_paths:
        print(path)

    if failures:
        print("\nFailures:")
        for tissue, level, method, message in failures:
            print(f"{tissue}/{level}/{method}: {message}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
