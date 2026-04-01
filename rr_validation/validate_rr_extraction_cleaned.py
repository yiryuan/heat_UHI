from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.rcParams['svg.fonttype'] = 'none'  # keep SVG text as <text> so extract_one can still read axis labels
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon


# -----------------------------------------------------------------------------
# 1) Load functions from my existing notebooks: extract_one / recenter_to_mmt_for_city
# -----------------------------------------------------------------------------

def load_first_code_cell(nb_path: str | Path) -> dict:
    """Run the first code cell in a notebook and return its namespace."""
    nb_path = Path(nb_path)
    with nb_path.open("r", encoding="utf-8") as f:
        nb = json.load(f)

    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if not code_cells:
        raise ValueError(f"No code cell found in {nb_path}")

    ns: dict = {}
    code = "".join(code_cells[0].get("source", []))
    exec(code, ns, ns)
    return ns


# -----------------------------------------------------------------------------
# 2) Read the ground-truth data and build the temperature axis if needed
# -----------------------------------------------------------------------------

def prepare_truth_curve(
    data_path: str | Path,
    temp_min: Optional[float] = -15.0,
    temp_max: Optional[float] = None,
) -> tuple[pd.DataFrame, float]:
    """
    Read a file like val1.txt and turn it into the truth curve used for validation.

    Two input formats are supported:
    1) the file already has a temp column;
    2) the file only has RR / RRlb / RRub / mmt.

    If there is no temp column:
    - use temp_min as the left edge by default;
    - force the minimum RR point to line up with mmt;
    - back out the temperature step from that.

    This keeps the truth curve lowest at MMT, with RR(MMT)=1.
    """
    data_path = Path(data_path)

    if data_path.suffix.lower() == ".csv":
        df = pd.read_csv(data_path)
    else:
        # val1.txt uses "|" as the separator
        try:
            df = pd.read_csv(data_path, sep="|")
        except Exception:
            df = pd.read_csv(data_path)

    rename_map = {
        "rr": "RR",
        "rrlb": "RRlb",
        "rrub": "RRub",
        "mmt": "mmt",
        "temp": "temp",
    }
    normalized = {}
    for c in df.columns:
        normalized[c] = rename_map.get(c.strip().lower(), c)
    df = df.rename(columns=normalized)

    required = {"RR", "RRlb", "RRub", "mmt"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Input file is missing columns: {sorted(missing)}")

    for c in ["RR", "RRlb", "RRub", "mmt"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    if "temp" in df.columns:
        df["temp"] = pd.to_numeric(df["temp"], errors="coerce")
        if df["temp"].isna().any():
            raise ValueError("Column 'temp' contains non-numeric values.")
    else:
        mmt = float(df["mmt"].iloc[0])
        idx_min = int(df["RR"].idxmin())
        n = len(df)

        if idx_min <= 0 or idx_min >= n - 1:
            raise ValueError(
                "The minimum RR is at the edge of the series. "
                "Please provide an explicit temp column or set temp_min/temp_max manually."
            )

        if temp_min is not None and temp_max is not None:
            temp = np.linspace(float(temp_min), float(temp_max), n)
        elif temp_min is not None:
            step = (mmt - float(temp_min)) / idx_min
            temp = float(temp_min) + np.arange(n) * step
        elif temp_max is not None:
            step = (float(temp_max) - mmt) / (n - 1 - idx_min)
            temp = mmt - idx_min * step + np.arange(n) * step
        else:
            raise ValueError("At least one of temp_min or temp_max must be supplied when temp is absent.")

        df["temp"] = temp

    mmt = float(df["mmt"].iloc[0])

    df = df.sort_values("temp").reset_index(drop=True)
    df["rr_blue"] = df["RR"].where(df["temp"] <= mmt)
    df["rr_red"] = df["RR"].where(df["temp"] >= mmt)

    # This is the truth table I use later for direct comparisons
    truth = df[["temp", "RR", "RRlb", "RRub", "mmt", "rr_blue", "rr_red"]].copy()
    return truth, mmt


# -----------------------------------------------------------------------------
# 3) Render a Gasparrini-style figure
# -----------------------------------------------------------------------------

def make_histogram_sample(
    temp_min: float,
    temp_max: float,
    seed: int = 20260326,
) -> np.ndarray:
    """Create a paper-like temperature histogram just for layout, not for evaluation."""
    rng = np.random.default_rng(seed)
    vals = np.concatenate([
        rng.normal(loc=6.5, scale=6.0, size=8500),
        rng.normal(loc=20.5, scale=3.8, size=5000),
    ])
    vals = vals[(vals >= temp_min) & (vals <= temp_max)]
    return vals


def render_gasparrini_like_figure(
    truth_df: pd.DataFrame,
    city: str,
    country: str,
    out_svg: str | Path,
    out_png: str | Path,
    effective_dpi: int,
    base_dpi: int = 150,
    base_figsize: tuple[float, float] = (4.8, 4.0),
    xticks: Iterable[float] = (-10, 0, 10, 20, 30),
    hist_yticks: Iterable[int] = (0, 200, 400, 600),
    y_limits: tuple[float, float] = (0.5, 2.5),
    ci_facecolor: str = "#d3d3d3",
    ci_edgecolor: str = "black",
    ci_alpha: float = 0.7,
    ci_linewidth: float = 0.4,
    seed: int = 20260326,
) -> dict:
    """
    Render a panel that is close to the Gasparrini style.

    Main idea:
    - scale the SVG canvas linearly by effective_dpi/base_dpi;
    - keep text size and line width unchanged;
    - this lets extract_one work in a bigger SVG coordinate space,
      which acts a bit like a higher-resolution figure.

    PNG is also saved:
    - PNG export always uses base_dpi;
    - because figsize is scaled up first, the final pixel size still tracks
      the requested effective_dpi.
    """
    out_svg = Path(out_svg)
    out_png = Path(out_png)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_png.parent.mkdir(parents=True, exist_ok=True)

    scale = effective_dpi / base_dpi
    figsize = (base_figsize[0] * scale, base_figsize[1] * scale)

    temp_min = float(truth_df["temp"].min())
    temp_max = float(truth_df["temp"].max())
    mmt = float(truth_df["mmt"].iloc[0])

    hist_sample = make_histogram_sample(temp_min, temp_max, seed=seed)
    q01, q99 = np.quantile(hist_sample, [0.01, 0.99])

    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(
        2,
        1,
        height_ratios=[3.2, 1.4],
        hspace=0.03,
        left=0.16,
        right=0.82,
        bottom=0.16,
        top=0.86,
    )
    ax = fig.add_subplot(gs[0])
    axh = fig.add_subplot(gs[1], sharex=ax)

    # Build the CI band as an explicit Polygon so it does not get saved as <use>
    # and slip past the extractor later
    poly_xy = np.column_stack([
        np.r_[truth_df["temp"].values, truth_df["temp"].values[::-1]],
        np.r_[truth_df["RRlb"].values, truth_df["RRub"].values[::-1]],
    ])
    band_patch = Polygon(
        poly_xy,
        closed=True,
        facecolor=ci_facecolor,
        edgecolor=ci_edgecolor,
        linewidth=ci_linewidth,
        alpha=ci_alpha,
    )
    ax.add_patch(band_patch)

    ax.plot(truth_df["temp"], truth_df["rr_blue"], color="#0000ff", lw=2)
    ax.plot(truth_df["temp"], truth_df["rr_red"], color="#ff0000", lw=2)
    ax.axhline(1.0, color="black", lw=1)

    for xpos, ls in [
        (q01, (0, (4, 4))),
        (mmt, (0, (1, 2))),
        (q99, (0, (4, 4))),
    ]:
        ax.axvline(xpos, color="black", lw=1, linestyle=ls)
        axh.axvline(xpos, color="black", lw=1, linestyle=ls)

    ax.set_xlim(temp_min, temp_max)
    ax.set_ylim(*y_limits)
    ax.set_ylabel("RR", fontsize=13)
    ax.set_yticks([0.5, 1.0, 1.5, 2.0, 2.5])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    ax.tick_params(axis="y", labelsize=10)

    bins = np.linspace(temp_min, temp_max, 26)
    axh.hist(hist_sample, bins=bins, color="white", edgecolor="black", linewidth=1)
    axh.spines["top"].set_visible(False)
    axh.spines["left"].set_visible(False)
    axh.spines["right"].set_visible(True)
    axh.tick_params(axis="y", right=True, labelright=True, left=False, labelleft=False)
    axh.tick_params(axis="x", labelsize=11)
    axh.set_xlabel("Temperature (°C)", fontsize=13, labelpad=8)
    axh.set_xticks(list(xticks))
    axh.set_yticks(list(hist_yticks))
    axh.set_xlim(temp_min, temp_max)

    # Put city and country on separate lines so extract_one can pick up the title cleanly
    fig.text(0.49, 0.96, city, ha="center", va="top", fontsize=16, fontweight="bold")
    fig.text(0.49, 0.89, country, ha="center", va="top", fontsize=12)

    # Save both SVG and PNG
    fig.savefig(out_svg)
    fig.savefig(out_png, dpi=base_dpi)
    plt.close(fig)

    return {
        "mmt": mmt,
        "q01": float(q01),
        "q99": float(q99),
        "temp_min": temp_min,
        "temp_max": temp_max,
        "png_width_px": int(round(figsize[0] * base_dpi)),
        "png_height_px": int(round(figsize[1] * base_dpi)),
    }


# -----------------------------------------------------------------------------
# 4) Merge the blue / red segments from extract_one back into one RR curve
# -----------------------------------------------------------------------------

def combine_rr_segments(df: pd.DataFrame) -> pd.DataFrame:
    left = df[["temp", "rr_blue"]].dropna().rename(columns={"rr_blue": "rr"})
    right = df[["temp", "rr_red"]].dropna().rename(columns={"rr_red": "rr"})
    out = pd.concat([left, right], ignore_index=True)
    out = out.sort_values("temp")
    out = out.groupby("temp", as_index=False)["rr"].median()
    return out


# -----------------------------------------------------------------------------
# 5) Compute errors: raw extracted vs recentered vs truth
# -----------------------------------------------------------------------------

def compute_metrics(truth_df: pd.DataFrame, extracted_df: pd.DataFrame) -> dict:
    rr_curve = combine_rr_segments(extracted_df)

    x_truth = truth_df["temp"].to_numpy(dtype=float)
    rr_truth = truth_df["RR"].to_numpy(dtype=float)
    lo_truth = truth_df["RRlb"].to_numpy(dtype=float)
    hi_truth = truth_df["RRub"].to_numpy(dtype=float)

    rr_pred = np.interp(x_truth, rr_curve["temp"].to_numpy(dtype=float), rr_curve["rr"].to_numpy(dtype=float))
    lo_pred = np.interp(x_truth, extracted_df["temp"].to_numpy(dtype=float), extracted_df["lo"].to_numpy(dtype=float))
    hi_pred = np.interp(x_truth, extracted_df["temp"].to_numpy(dtype=float), extracted_df["hi"].to_numpy(dtype=float))

    def metric_block(pred: np.ndarray, truth: np.ndarray, prefix: str) -> dict:
        err = pred - truth
        return {
            f"{prefix}_rmse": float(np.sqrt(np.mean(err ** 2))),
            f"{prefix}_mae": float(np.mean(np.abs(err))),
            f"{prefix}_maxabs": float(np.max(np.abs(err))),
        }

    min_idx = int(rr_curve["rr"].idxmin())
    extracted_mmt = float(rr_curve.loc[min_idx, "temp"])
    extracted_rr_at_min = float(rr_curve.loc[min_idx, "rr"])

    out = {}
    out.update(metric_block(rr_pred, rr_truth, "RR"))
    out.update(metric_block(lo_pred, lo_truth, "RRlb"))
    out.update(metric_block(hi_pred, hi_truth, "RRub"))
    out["extracted_mmt"] = extracted_mmt
    out["extracted_rr_at_min"] = extracted_rr_at_min
    out["n_truth"] = int(len(truth_df))
    return out


# -----------------------------------------------------------------------------
# 6) Save an overlay plot so I can quickly eyeball raw / recentered / truth
# -----------------------------------------------------------------------------

def save_overlay_plot(
    truth_df: pd.DataFrame,
    raw_df: pd.DataFrame,
    recentered_df: pd.DataFrame,
    title: str,
    out_path: str | Path,
):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(6.2, 4.0))

    # truth
    ax.fill_between(truth_df["temp"], truth_df["RRlb"], truth_df["RRub"], alpha=0.20, label="truth CI")
    ax.plot(truth_df["temp"], truth_df["RR"], lw=2, label="truth RR")

    # raw extracted
    raw_rr = combine_rr_segments(raw_df)
    ax.plot(raw_rr["temp"], raw_rr["rr"], lw=1.5, linestyle="--", label="raw extracted RR")

    # recentered
    rec_rr = combine_rr_segments(recentered_df)
    ax.plot(rec_rr["temp"], rec_rr["rr"], lw=1.5, linestyle=":", label="recentered RR")

    ax.axhline(1.0, color="black", lw=1)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("RR")
    ax.set_title(title)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# -----------------------------------------------------------------------------
# 7) Main validation flow
# -----------------------------------------------------------------------------

def run_validation(
    data_path: str | Path,
    extract_nb_path: str | Path,
    recenter_nb_path: str | Path,
    out_dir: str | Path,
    city: str = "Boston, MA",
    country: str = "USA",
    dpis: Iterable[int] = (150, 300, 600, 900),
    temp_min: Optional[float] = -15.0,
    temp_max: Optional[float] = None,
    y_limits: tuple[float, float] = (0.5, 2.5),
):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Pull the functions I need straight from the notebooks
    extract_ns = load_first_code_cell(extract_nb_path)
    recenter_ns = load_first_code_cell(recenter_nb_path)

    if "extract_one" not in extract_ns:
        raise ValueError("extract_one not found in extraction notebook first code cell.")
    if "recenter_to_mmt_for_city" not in recenter_ns:
        raise ValueError("recenter_to_mmt_for_city not found in recenter notebook first code cell.")

    extract_one = extract_ns["extract_one"]
    recenter_to_mmt_for_city = recenter_ns["recenter_to_mmt_for_city"]

    truth_df, mmt = prepare_truth_curve(data_path, temp_min=temp_min, temp_max=temp_max)
    truth_df.to_csv(out_dir / "truth_curve.csv", index=False)

    rows = []
    render_rows = []

    fig_dir = out_dir / "rendered_figures"
    raw_dir = out_dir / "raw_extracted"
    rec_dir = out_dir / "recentered"
    overlay_dir = out_dir / "overlays"
    for p in [fig_dir, raw_dir, rec_dir, overlay_dir]:
        p.mkdir(parents=True, exist_ok=True)

    for dpi in dpis:
        svg_path = fig_dir / f"rr_curve_{dpi}dpi.svg"
        png_path = fig_dir / f"rr_curve_{dpi}dpi.png"

        render_info = render_gasparrini_like_figure(
            truth_df=truth_df,
            city=city,
            country=country,
            out_svg=svg_path,
            out_png=png_path,
            effective_dpi=int(dpi),
            y_limits=y_limits,
        )
        render_rows.append({"dpi": int(dpi), **render_info})

        # Run the existing extraction script directly
        raw_prefix = raw_dir / f"rr_curve_{dpi}dpi_extracted"
        raw_csv_path, raw_sanity_png = extract_one(
            str(svg_path),
            str(raw_prefix),
            y_limits=y_limits,
        )
        raw_df = pd.read_csv(raw_csv_path)

        # Then run the existing recenter step
        rec_df = recenter_to_mmt_for_city(
            raw_df,
            mmt_value=mmt,
            city_name=city,
            do_plot=False,
            y_limits=y_limits,
            save_path=None,
        )
        rec_csv_path = rec_dir / f"rr_curve_{dpi}dpi_recentered.csv"
        rec_df.to_csv(rec_csv_path, index=False)

        # Error summary
        raw_metrics = compute_metrics(truth_df, raw_df)
        rec_metrics = compute_metrics(truth_df, rec_df)
        rows.append({"dpi": int(dpi), "stage": "raw", **raw_metrics})
        rows.append({"dpi": int(dpi), "stage": "recentered", **rec_metrics})

        # Overlay plot
        save_overlay_plot(
            truth_df,
            raw_df,
            rec_df,
            title=f"Validation overlay: {city} | {dpi} dpi",
            out_path=overlay_dir / f"overlay_{dpi}dpi.png",
        )

    metrics_df = pd.DataFrame(rows)
    metrics_df.to_csv(out_dir / "validation_metrics.csv", index=False)
    pd.DataFrame(render_rows).to_csv(out_dir / "render_metadata.csv", index=False)

    # One summary figure for the error trends
    save_metrics_summary_plot(metrics_df, out_dir / "validation_metrics_summary.png")

    print("Validation finished.")
    print(f"Truth curve   : {out_dir / 'truth_curve.csv'}")
    print(f"Metrics table : {out_dir / 'validation_metrics.csv'}")
    print(f"Summary plot  : {out_dir / 'validation_metrics_summary.png'}")


# -----------------------------------------------------------------------------
# 8) Summary error plot
# -----------------------------------------------------------------------------

def save_metrics_summary_plot(metrics_df: pd.DataFrame, out_path: str | Path):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(6.4, 4.2))

    raw = metrics_df[metrics_df["stage"] == "raw"].sort_values("dpi")
    rec = metrics_df[metrics_df["stage"] == "recentered"].sort_values("dpi")

    ax.plot(raw["dpi"], raw["RR_rmse"], marker="o", label="raw RR RMSE")
    ax.plot(rec["dpi"], rec["RR_rmse"], marker="o", label="recentered RR RMSE")
    ax.plot(raw["dpi"], raw["RRub_rmse"], marker="s", linestyle="--", label="raw RRub RMSE")
    ax.plot(rec["dpi"], rec["RRub_rmse"], marker="s", linestyle="--", label="recentered RRub RMSE")

    ax.set_xlabel("effective dpi")
    ax.set_ylabel("RMSE")
    ax.set_title("Validation error across rendered resolutions")
    ax.set_xticks(sorted(metrics_df["dpi"].unique()))
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# -----------------------------------------------------------------------------
# 9) CLI
# -----------------------------------------------------------------------------

def main():
    import argparse

    ap = argparse.ArgumentParser(description="Validate RR curve extraction using Gasparrini-like rendered figures.")
    ap.add_argument("--data", required=True, help="Input truth table, e.g. val1.txt")
    ap.add_argument("--extract-nb", required=True, help="Path to Extracting_Erfs_from_Paper.ipynb")
    ap.add_argument("--recenter-nb", required=True, help="Path to Recenter_Erfs_By_MMT.ipynb")
    ap.add_argument("--out-dir", required=True, help="Output directory")
    ap.add_argument("--city", default="Boston, MA")
    ap.add_argument("--country", default="USA")
    ap.add_argument("--temp-min", type=float, default=-15.0)
    ap.add_argument("--temp-max", type=float, default=None)
    ap.add_argument(
        "--dpis",
        type=int,
        nargs="+",
        default=[150, 300, 600, 900],
        help="Rendered dpi levels to validate",
    )
    args = ap.parse_args()

    run_validation(
        data_path=args.data,
        extract_nb_path=args.extract_nb,
        recenter_nb_path=args.recenter_nb,
        out_dir=args.out_dir,
        city=args.city,
        country=args.country,
        dpis=args.dpis,
        temp_min=args.temp_min,
        temp_max=args.temp_max,
    )


if __name__ == "__main__":
    main()
