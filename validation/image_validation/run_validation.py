from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, Iterable, Optional

import matplotlib as mpl

mpl.rcParams["svg.fonttype"] = "none"  # keep SVG text as <text>; extract_one needs readable labels

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Polygon


# -----------------------------------------------------------------------------
# 1) Load functions from notebooks
# -----------------------------------------------------------------------------

def load_first_code_cell(nb_path: str | Path) -> dict:
    """Run the first code cell in a notebook and return its namespace."""
    nb_path = Path(nb_path)
    with nb_path.open("r", encoding="utf-8") as f:
        nb = json.load(f)

    code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
    if not code_cells:
        raise ValueError(f"No code cell found in {nb_path}")

    ns: dict = {"__name__": f"_loaded_{nb_path.stem}"}
    code = "".join(code_cells[0].get("source", []))
    exec(code, ns, ns)
    return ns


def load_function_from_notebook(nb_path: str | Path, function_name: str) -> Callable:
    """Load one named function from the first code cell of a notebook."""
    ns = load_first_code_cell(nb_path)
    fn = ns.get(function_name)
    if fn is None or not callable(fn):
        raise ValueError(f"{function_name} not found in the first code cell of {nb_path}.")
    return fn


# -----------------------------------------------------------------------------
# 2) Prepare truth curve
# -----------------------------------------------------------------------------

def prepare_truth_curve(
    data_path: str | Path,
    temp_min: Optional[float] = -15.0,
    temp_max: Optional[float] = None,
) -> tuple[pd.DataFrame, float]:
    """
    Read a file like val1.txt and turn it into the truth curve used for validation.

    Supported input formats:
    1) table already has a temp column;
    2) table only has RR / RRlb / RRub / mmt.

    If temp is absent, the minimum RR point is aligned to mmt and the temperature
    axis is inferred from temp_min or temp_max.
    """
    data_path = Path(data_path)

    if data_path.suffix.lower() == ".csv":
        df = pd.read_csv(data_path)
    else:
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
    df = df.rename(columns={c: rename_map.get(c.strip().lower(), c) for c in df.columns})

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

    truth = df[["temp", "RR", "RRlb", "RRub", "mmt", "rr_blue", "rr_red"]].copy()
    return truth, mmt


# -----------------------------------------------------------------------------
# 3) Render Gasparrini-style figure at requested DPI
# -----------------------------------------------------------------------------

def make_histogram_sample(
    temp_min: float,
    temp_max: float,
    seed: int = 20260326,
) -> np.ndarray:
    """Create a paper-like temperature histogram just for layout, not for evaluation."""
    rng = np.random.default_rng(seed)
    vals = np.concatenate(
        [
            rng.normal(loc=6.5, scale=6.0, size=8500),
            rng.normal(loc=20.5, scale=3.8, size=5000),
        ]
    )
    return vals[(vals >= temp_min) & (vals <= temp_max)]


def _draw_panel(
    truth_df: pd.DataFrame,
    city: str,
    country: str,
    figsize: tuple[float, float],
    size_scale: float,
    xticks: Iterable[float],
    hist_yticks: Iterable[int],
    y_limits: tuple[float, float],
    ci_facecolor: str,
    ci_edgecolor: str,
    ci_alpha: float,
    ci_linewidth: float,
    seed: int,
) -> tuple[plt.Figure, dict]:
    """Draw one panel. size_scale scales fonts/lines when needed."""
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

    # Explicit Polygon avoids SVG <use> objects that can be missed by extract_one.
    poly_xy = np.column_stack(
        [
            np.r_[truth_df["temp"].values, truth_df["temp"].values[::-1]],
            np.r_[truth_df["RRlb"].values, truth_df["RRub"].values[::-1]],
        ]
    )
    band_patch = Polygon(
        poly_xy,
        closed=True,
        facecolor=ci_facecolor,
        edgecolor=ci_edgecolor,
        linewidth=ci_linewidth * size_scale,
        alpha=ci_alpha,
    )
    ax.add_patch(band_patch)

    ax.plot(truth_df["temp"], truth_df["rr_blue"], color="#0000ff", lw=2 * size_scale)
    ax.plot(truth_df["temp"], truth_df["rr_red"], color="#ff0000", lw=2 * size_scale)
    ax.axhline(1.0, color="black", lw=1 * size_scale)

    for xpos, ls in [
        (q01, (0, (4 * size_scale, 4 * size_scale))),
        (mmt, (0, (1 * size_scale, 2 * size_scale))),
        (q99, (0, (4 * size_scale, 4 * size_scale))),
    ]:
        ax.axvline(xpos, color="black", lw=1 * size_scale, linestyle=ls)
        axh.axvline(xpos, color="black", lw=1 * size_scale, linestyle=ls)

    ax.set_xlim(temp_min, temp_max)
    ax.set_ylim(*y_limits)
    ax.set_ylabel("RR", fontsize=13 * size_scale)
    ax.set_yticks([0.5, 1.0, 1.5, 2.0, 2.5])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    ax.tick_params(axis="y", labelsize=10 * size_scale)
    for spine in ax.spines.values():
        spine.set_linewidth(1 * size_scale)

    bins = np.linspace(temp_min, temp_max, 26)
    axh.hist(hist_sample, bins=bins, color="white", edgecolor="black", linewidth=1 * size_scale)
    axh.spines["top"].set_visible(False)
    axh.spines["left"].set_visible(False)
    axh.spines["right"].set_visible(True)
    axh.tick_params(axis="y", right=True, labelright=True, left=False, labelleft=False, labelsize=10 * size_scale)
    axh.tick_params(axis="x", labelsize=11 * size_scale)
    axh.set_xlabel("Temperature (°C)", fontsize=13 * size_scale, labelpad=8 * size_scale)
    axh.set_xticks(list(xticks))
    axh.set_yticks(list(hist_yticks))
    axh.set_xlim(temp_min, temp_max)
    for spine in axh.spines.values():
        spine.set_linewidth(1 * size_scale)

    fig.text(0.49, 0.96, city, ha="center", va="top", fontsize=16 * size_scale, fontweight="bold")
    fig.text(0.49, 0.89, country, ha="center", va="top", fontsize=12 * size_scale)

    return fig, {
        "mmt": mmt,
        "q01": float(q01),
        "q99": float(q99),
        "temp_min": temp_min,
        "temp_max": temp_max,
    }


def render_gasparrini_like_figure(
    truth_df: pd.DataFrame,
    city: str,
    country: str,
    out_svg: str | Path,
    out_png: str | Path,
    dpi: int,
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
    Render the same figure at a requested DPI.

    PNG: saved with the actual requested dpi, while base_figsize stays fixed.
    SVG: because SVG has no true dpi, the canvas is scaled by dpi/base_dpi so
         the extractor sees a larger coordinate space. Text/line sizes are kept
         unscaled in the SVG because the existing extract_one uses fixed pixel
         thresholds to detect axis ticks.
    PNG: saved with true requested DPI and fixed base_figsize, so its aspect
         ratio/proportions stay the same while pixel resolution increases.
    """
    if dpi <= 0:
        raise ValueError("dpi must be positive.")
    if base_dpi <= 0:
        raise ValueError("base_dpi must be positive.")

    out_svg = Path(out_svg)
    out_png = Path(out_png)
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_png.parent.mkdir(parents=True, exist_ok=True)

    scale = dpi / base_dpi
    svg_figsize = (base_figsize[0] * scale, base_figsize[1] * scale)

    # SVG for extraction: scaled canvas => larger coordinate space.
    # Keep text/line sizes unscaled so the current extract_one axis-tick detection
    # remains stable at high DPI.
    fig_svg, info = _draw_panel(
        truth_df=truth_df,
        city=city,
        country=country,
        figsize=svg_figsize,
        size_scale=1.0,
        xticks=xticks,
        hist_yticks=hist_yticks,
        y_limits=y_limits,
        ci_facecolor=ci_facecolor,
        ci_edgecolor=ci_edgecolor,
        ci_alpha=ci_alpha,
        ci_linewidth=ci_linewidth,
        seed=seed,
    )
    fig_svg.savefig(out_svg)
    plt.close(fig_svg)

    # PNG for viewing/reporting: real requested dpi metadata + same visual proportions.
    fig_png, _ = _draw_panel(
        truth_df=truth_df,
        city=city,
        country=country,
        figsize=base_figsize,
        size_scale=1.0,
        xticks=xticks,
        hist_yticks=hist_yticks,
        y_limits=y_limits,
        ci_facecolor=ci_facecolor,
        ci_edgecolor=ci_edgecolor,
        ci_alpha=ci_alpha,
        ci_linewidth=ci_linewidth,
        seed=seed,
    )
    fig_png.savefig(out_png, dpi=dpi)
    plt.close(fig_png)

    info.update(
        {
            "dpi": int(dpi),
            "base_dpi": int(base_dpi),
            "scale_factor": float(scale),
            "base_fig_width_in": float(base_figsize[0]),
            "base_fig_height_in": float(base_figsize[1]),
            "svg_fig_width_in": float(svg_figsize[0]),
            "svg_fig_height_in": float(svg_figsize[1]),
            "svg_text_line_scale": 1.0,
            "png_width_px": int(round(base_figsize[0] * dpi)),
            "png_height_px": int(round(base_figsize[1] * dpi)),
        }
    )
    return info


# -----------------------------------------------------------------------------
# 4) Merge blue/red segments and recenter
# -----------------------------------------------------------------------------

def combine_rr_segments(df: pd.DataFrame) -> pd.DataFrame:
    """Merge extract_one's blue/red RR columns into one long RR curve."""
    pieces = []
    if "rr_blue" in df.columns:
        pieces.append(df[["temp", "rr_blue"]].dropna().rename(columns={"rr_blue": "rr"}))
    if "rr_red" in df.columns:
        pieces.append(df[["temp", "rr_red"]].dropna().rename(columns={"rr_red": "rr"}))
    if not pieces:
        return pd.DataFrame(columns=["temp", "rr"])

    out = pd.concat(pieces, ignore_index=True)
    out["temp"] = pd.to_numeric(out["temp"], errors="coerce")
    out["rr"] = pd.to_numeric(out["rr"], errors="coerce")
    out = out.dropna().sort_values("temp")
    out = out.groupby("temp", as_index=False)["rr"].median()
    return out


def default_recenter_to_mmt_for_city(
    raw_df: pd.DataFrame,
    mmt_value: float,
    city_name: str = "",
    do_plot: bool = False,
    y_limits: tuple[float, float] = (0.5, 2.5),
    save_path: Optional[str | Path] = None,
) -> pd.DataFrame:
    """
    Fallback recentering method.

    It divides RR, lower CI, and upper CI by the extracted RR at the target MMT,
    so the recentered curve has RR(MMT) = 1. Use your own notebook recenter function
    if you need the exact method from the project.
    """
    del city_name, do_plot, y_limits, save_path  # kept for signature compatibility

    out = raw_df.copy()
    numeric_cols = ["temp", "lo", "hi", "rr_blue", "rr_red"]
    for col in numeric_cols:
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce")

    rr_curve = combine_rr_segments(out)
    if len(rr_curve) < 2:
        raise ValueError("Cannot recenter: extracted RR curve has fewer than two points.")

    rr_at_mmt = float(
        np.interp(
            float(mmt_value),
            rr_curve["temp"].to_numpy(dtype=float),
            rr_curve["rr"].to_numpy(dtype=float),
        )
    )
    if not np.isfinite(rr_at_mmt) or rr_at_mmt <= 0:
        raise ValueError(f"Cannot recenter: invalid RR at MMT={mmt_value}: {rr_at_mmt}")

    for col in ["lo", "hi", "rr_blue", "rr_red"]:
        if col in out.columns:
            out[col] = out[col] / rr_at_mmt

    out["recenter_mmt"] = float(mmt_value)
    out["recenter_scale_rr_at_mmt"] = rr_at_mmt
    return out


def get_recenter_function(recenter_nb_path: Optional[str | Path]) -> Callable:
    """Load recenter_to_mmt_for_city if provided; otherwise use fallback recentering."""
    if recenter_nb_path:
        return load_function_from_notebook(recenter_nb_path, "recenter_to_mmt_for_city")
    return default_recenter_to_mmt_for_city


# -----------------------------------------------------------------------------
# 5) Metrics and plots: recentered only
# -----------------------------------------------------------------------------

def compute_metrics(truth_df: pd.DataFrame, extracted_df: pd.DataFrame) -> dict:
    rr_curve = combine_rr_segments(extracted_df)
    if len(rr_curve) < 2:
        raise ValueError("Cannot compute metrics: extracted RR curve has fewer than two points.")

    x_truth = truth_df["temp"].to_numpy(dtype=float)
    rr_truth = truth_df["RR"].to_numpy(dtype=float)
    lo_truth = truth_df["RRlb"].to_numpy(dtype=float)
    hi_truth = truth_df["RRub"].to_numpy(dtype=float)

    rr_pred = np.interp(x_truth, rr_curve["temp"].to_numpy(dtype=float), rr_curve["rr"].to_numpy(dtype=float))
    lo_pred = np.interp(x_truth, extracted_df["temp"].to_numpy(dtype=float), extracted_df["lo"].to_numpy(dtype=float))
    hi_pred = np.interp(x_truth, extracted_df["temp"].to_numpy(dtype=float), extracted_df["hi"].to_numpy(dtype=float))

    def metric_block(pred: np.ndarray, truth: np.ndarray, prefix: str) -> dict:
        mask = np.isfinite(pred) & np.isfinite(truth)
        if not mask.any():
            return {f"{prefix}_rmse": np.nan, f"{prefix}_mae": np.nan, f"{prefix}_maxabs": np.nan}
        err = pred[mask] - truth[mask]
        return {
            f"{prefix}_rmse": float(np.sqrt(np.mean(err**2))),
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


def save_overlay_plot(
    truth_df: pd.DataFrame,
    recentered_df: pd.DataFrame,
    title: str,
    out_path: str | Path,
):
    """Overlay truth vs recentered extraction only. Raw/non-recentered curves are intentionally omitted."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ax.fill_between(truth_df["temp"], truth_df["RRlb"], truth_df["RRub"], alpha=0.20, label="truth CI")
    ax.plot(truth_df["temp"], truth_df["RR"], lw=2, label="truth RR")

    rec_rr = combine_rr_segments(recentered_df)
    ax.plot(rec_rr["temp"], rec_rr["rr"], lw=1.6, linestyle=":", label="recentered extracted RR")

    ax.axhline(1.0, color="black", lw=1)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("RR")
    ax.set_title(title)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def save_metrics_summary_plot(metrics_df: pd.DataFrame, out_path: str | Path):
    """Plot validation error vs DPI; only recentered curves are shown."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rec = metrics_df.sort_values("dpi")

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(rec["dpi"], rec["RR_rmse"], marker="o", label="recentered RR RMSE")
    ax.plot(rec["dpi"], rec["RRlb_rmse"], marker="s", linestyle="--", label="recentered RRlb RMSE")
    ax.plot(rec["dpi"], rec["RRub_rmse"], marker="^", linestyle="--", label="recentered RRub RMSE")

    ax.set_xlabel("DPI")
    ax.set_ylabel("RMSE")
    ax.set_title("Validation error across DPI")
    ax.set_xticks(sorted(rec["dpi"].unique()))
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# -----------------------------------------------------------------------------
# 6) Main validation flow
# -----------------------------------------------------------------------------

def run_validation(
    data_path: str | Path,
    extract_nb_path: str | Path,
    out_dir: str | Path,
    recenter_nb_path: Optional[str | Path] = None,
    city: str = "Boston, MA",
    country: str = "USA",
    dpis: Iterable[int] = (150, 300, 600, 900),
    base_dpi: int = 150,
    temp_min: Optional[float] = -15.0,
    temp_max: Optional[float] = None,
    y_limits: tuple[float, float] = (0.5, 2.5),
    keep_raw_sanity_plots: bool = False,
):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    extract_one = load_function_from_notebook(extract_nb_path, "extract_one")
    recenter_to_mmt_for_city = get_recenter_function(recenter_nb_path)

    truth_df, mmt = prepare_truth_curve(data_path, temp_min=temp_min, temp_max=temp_max)
    truth_df.to_csv(out_dir / "truth_curve.csv", index=False)

    rows: list[dict] = []
    render_rows: list[dict] = []

    fig_dir = out_dir / "rendered_figures"
    raw_dir = out_dir / "intermediate_raw_extracted"
    rec_dir = out_dir / "recentered"
    overlay_dir = out_dir / "overlays_recentered_only"
    for p in [fig_dir, raw_dir, rec_dir, overlay_dir]:
        p.mkdir(parents=True, exist_ok=True)

    for dpi in dpis:
        dpi = int(dpi)
        svg_path = fig_dir / f"rr_curve_DPI_{dpi}.svg"
        png_path = fig_dir / f"rr_curve_DPI_{dpi}.png"

        render_info = render_gasparrini_like_figure(
            truth_df=truth_df,
            city=city,
            country=country,
            out_svg=svg_path,
            out_png=png_path,
            dpi=dpi,
            base_dpi=int(base_dpi),
            y_limits=y_limits,
        )
        render_rows.append(render_info)

        # Raw extraction is still needed as an intermediate step for recentering,
        # but it is not included in final plots or validation summary.
        raw_prefix = raw_dir / f"rr_curve_DPI_{dpi}_raw_extracted"
        raw_csv_path, raw_sanity_png = extract_one(
            str(svg_path),
            str(raw_prefix),
            y_limits=y_limits,
        )
        raw_df = pd.read_csv(raw_csv_path)
        if not keep_raw_sanity_plots:
            try:
                Path(raw_sanity_png).unlink(missing_ok=True)
            except Exception:
                pass

        rec_df = recenter_to_mmt_for_city(
            raw_df,
            mmt_value=mmt,
            city_name=city,
            do_plot=False,
            y_limits=y_limits,
            save_path=None,
        )
        rec_csv_path = rec_dir / f"rr_curve_DPI_{dpi}_recentered.csv"
        rec_df.to_csv(rec_csv_path, index=False)

        rec_metrics = compute_metrics(truth_df, rec_df)
        rows.append({"dpi": dpi, "stage": "recentered", **rec_metrics})

        save_overlay_plot(
            truth_df=truth_df,
            recentered_df=rec_df,
            title=f"Validation overlay: {city} | DPI {dpi}",
            out_path=overlay_dir / f"overlay_DPI_{dpi}_recentered_only.png",
        )

    metrics_df = pd.DataFrame(rows).sort_values("dpi")
    metrics_df.to_csv(out_dir / "validation_metrics_recentered_only.csv", index=False)
    pd.DataFrame(render_rows).sort_values("dpi").to_csv(out_dir / "render_metadata_by_dpi.csv", index=False)

    save_metrics_summary_plot(metrics_df, out_dir / "validation_metrics_by_DPI_recentered_only.png")

    print("Validation finished.")
    print(f"Truth curve   : {out_dir / 'truth_curve.csv'}")
    print(f"Metrics table : {out_dir / 'validation_metrics_recentered_only.csv'}")
    print(f"Summary plot  : {out_dir / 'validation_metrics_by_DPI_recentered_only.png'}")
    print(f"Overlays      : {overlay_dir}")
    print(f"Rendered figs : {fig_dir}")


# -----------------------------------------------------------------------------
# 7) CLI
# -----------------------------------------------------------------------------

def parse_y_limits(ymin: float, ymax: float) -> tuple[float, float]:
    if ymin >= ymax:
        raise ValueError("--ymin must be smaller than --ymax")
    return (float(ymin), float(ymax))


def main():
    import argparse

    ap = argparse.ArgumentParser(description="Validate RR curve extraction across DPI using recentered curves only.")
    ap.add_argument("--data", required=True, help="Input truth table, e.g. val1.txt")
    ap.add_argument("--extract-nb", required=True, help="Path to Extracting_Erfs_from_Paper.ipynb")
    ap.add_argument(
        "--recenter-nb",
        default=None,
        help="Optional path to Recenter_Erfs_By_MMT.ipynb. If omitted, a simple fallback recentering is used.",
    )
    ap.add_argument("--out-dir", required=True, help="Output directory")
    ap.add_argument("--city", default="Boston, MA")
    ap.add_argument("--country", default="USA")
    ap.add_argument("--temp-min", type=float, default=-15.0)
    ap.add_argument("--temp-max", type=float, default=None)
    ap.add_argument("--base-dpi", type=int, default=150)
    ap.add_argument("--ymin", type=float, default=0.5)
    ap.add_argument("--ymax", type=float, default=2.5)
    ap.add_argument(
        "--dpis",
        type=int,
        nargs="+",
        default=[150, 300, 600, 900],
        help="DPI levels to validate; the summary plot x-axis is DPI.",
    )
    ap.add_argument(
        "--keep-raw-sanity-plots",
        action="store_true",
        help="Keep the non-recentered sanity-check PNGs produced by extract_one. Default is to delete them.",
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
        base_dpi=args.base_dpi,
        temp_min=args.temp_min,
        temp_max=args.temp_max,
        y_limits=parse_y_limits(args.ymin, args.ymax),
        keep_raw_sanity_plots=args.keep_raw_sanity_plots,
    )


if __name__ == "__main__":
    main()
