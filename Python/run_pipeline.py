from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from src.extract_erfs import extract_one
from src.recenter_erfs import recenter_to_mmt_for_city


def clean_key(value: object) -> str:
    """Create a loose matching key for city names."""
    value = str(value).strip().lower()
    value = re.sub(r"[^a-z0-9]+", "", value)

    aliases = {
        "minneapolisstpaul": "minneapolis",
        "minneapolisstpaulmn": "minneapolis",
        "stlouis": "stlouis",
        "lasvegas": "lasvegas",
        "newyork": "newyork",
    }

    return aliases.get(value, value)


def load_manifest_with_mmt(content_dir: Path) -> pd.DataFrame:
    """
    Load svg_manifest.csv and attach MMT values from mmt_lookup.csv
    if the manifest does not already contain an mmt column.
    """
    manifest_path = content_dir / "svg_manifest.csv"
    mmt_path = content_dir / "mmt_lookup.csv"

    if not manifest_path.exists():
        raise FileNotFoundError(f"Missing manifest file: {manifest_path}")

    manifest = pd.read_csv(manifest_path)
    manifest.columns = manifest.columns.str.strip()

    if "study_city" not in manifest.columns:
        if "location" in manifest.columns:
            manifest = manifest.rename(columns={"location": "study_city"})
        elif "city" in manifest.columns:
            manifest = manifest.rename(columns={"city": "study_city"})

    required_manifest = {"svg_file", "study_city"}
    missing_manifest = required_manifest - set(manifest.columns)
    if missing_manifest:
        raise ValueError(
            f"{manifest_path} is missing required columns: {sorted(missing_manifest)}"
        )

    if "gasparrini_location" not in manifest.columns:
        manifest["gasparrini_location"] = manifest["study_city"]

    if "mmt" in manifest.columns:
        manifest["mmt"] = pd.to_numeric(manifest["mmt"], errors="coerce")
        if manifest["mmt"].isna().any():
            raise ValueError("Manifest has an mmt column, but some values are missing/non-numeric.")
        return manifest

    if not mmt_path.exists():
        raise FileNotFoundError(
            "Manifest does not contain mmt column and mmt_lookup.csv was not found at: "
            f"{mmt_path}"
        )

    mmt = pd.read_csv(mmt_path)
    mmt.columns = mmt.columns.str.strip()

    if "city" in mmt.columns and "study_city" not in mmt.columns:
        mmt = mmt.rename(columns={"city": "study_city"})

    required_mmt = {"study_city", "mmt"}
    missing_mmt = required_mmt - set(mmt.columns)
    if missing_mmt:
        raise ValueError(
            f"{mmt_path} is missing required columns: {sorted(missing_mmt)}"
        )

    manifest["_merge_key"] = manifest["study_city"].map(clean_key)
    mmt["_merge_key"] = mmt["study_city"].map(clean_key)

    merge_cols = ["_merge_key", "mmt"]
    if "mmp" in mmt.columns:
        merge_cols.append("mmp")

    out = manifest.merge(
        mmt[merge_cols],
        on="_merge_key",
        how="left",
    )

    missing = out[out["mmt"].isna()]
    if not missing.empty:
        raise ValueError(
            "Some study cities in svg_manifest.csv did not match mmt_lookup.csv:\n"
            + missing[["svg_file", "study_city"]].to_string(index=False)
        )

    out = out.drop(columns=["_merge_key"])
    out["mmt"] = pd.to_numeric(out["mmt"], errors="coerce")

    return out


def find_svg(content_dir: Path, svg_file: str) -> Path:
    """Find an SVG file listed in the manifest."""
    candidates = [
        content_dir / "all_cities_svg" / svg_file,
        content_dir / svg_file,
    ]

    for candidate in candidates:
        if candidate.exists():
            return candidate

    matches = list(content_dir.rglob(svg_file))
    if matches:
        return matches[0]

    raise FileNotFoundError(f"Could not find SVG file: {svg_file}")


def run_pipeline(
    base_dir: Path,
    expected_n: int | None = 37,
    y_limits: tuple[float, float] = (0.0, 2.5),
) -> None:
    base_dir = base_dir.resolve()
    content_dir = base_dir / "content"

    out_dir = base_dir / "out"
    extracted_dir = out_dir / "extracted_coordinates"
    recentered_dir = out_dir / "recentered_coordinates"
    recentered_png_dir = out_dir / "recentered_png"
    log_dir = out_dir / "logs"
    final_dir = out_dir / "final"

    for folder in [
        extracted_dir,
        recentered_dir,
        recentered_png_dir,
        log_dir,
        final_dir,
    ]:
        folder.mkdir(parents=True, exist_ok=True)

    manifest = load_manifest_with_mmt(content_dir)

    print(f"Base directory: {base_dir}")
    print(f"Number of study-city SVG entries: {len(manifest)}")

    if expected_n is not None and len(manifest) != expected_n:
        print(
            f"WARNING: expected {expected_n} study-city entries, "
            f"but manifest has {len(manifest)} rows."
        )

    all_recentered = []
    log_rows = []

    for i, row in manifest.iterrows():
        svg_file = str(row["svg_file"])
        study_city = str(row["study_city"])
        gasparrini_location = str(row.get("gasparrini_location", study_city))
        mmt_value = float(row["mmt"])

        print(f"[{i + 1}/{len(manifest)}] {study_city}: {svg_file}")

        try:
            svg_path = find_svg(content_dir, svg_file)
            stem = Path(svg_file).stem

            raw_prefix = extracted_dir / stem

            raw_csv_path, raw_png_path = extract_one(
                str(svg_path),
                str(raw_prefix),
                y_limits=y_limits,
                city_name=study_city,
                country_name=str(row.get("country", "USA")),
            )

            raw_df = pd.read_csv(raw_csv_path)

            recentered_png_path = recentered_png_dir / f"{stem}_recentered_to_MMT.png"

            recentered_df = recenter_to_mmt_for_city(
                raw_df,
                mmt_value=mmt_value,
                city_name=study_city,
                do_plot=True,
                y_limits=y_limits,
                save_path=recentered_png_path,
            )

            recentered_df = recentered_df.copy()
            recentered_df["study_city"] = study_city
            recentered_df["gasparrini_location"] = gasparrini_location
            recentered_df["source_svg"] = svg_file
            recentered_df["mmt"] = mmt_value

            recentered_csv_path = recentered_dir / f"{stem}_recentered.csv"
            recentered_df.to_csv(recentered_csv_path, index=False)

            all_recentered.append(recentered_df)

            log_rows.append(
                {
                    "study_city": study_city,
                    "gasparrini_location": gasparrini_location,
                    "svg_file": svg_file,
                    "mmt": mmt_value,
                    "status": "ok",
                    "raw_csv": str(raw_csv_path),
                    "raw_png": str(raw_png_path),
                    "recentered_csv": str(recentered_csv_path),
                    "recentered_png": str(recentered_png_path),
                    "error": "",
                }
            )

        except Exception as e:
            print(f"FAILED: {study_city}: {e}")

            log_rows.append(
                {
                    "study_city": study_city,
                    "gasparrini_location": gasparrini_location,
                    "svg_file": svg_file,
                    "mmt": mmt_value,
                    "status": "failed",
                    "raw_csv": "",
                    "raw_png": "",
                    "recentered_csv": "",
                    "recentered_png": "",
                    "error": repr(e),
                }
            )

    log_df = pd.DataFrame(log_rows)
    log_path = log_dir / "pipeline_log.csv"
    log_df.to_csv(log_path, index=False)

    if all_recentered:
        final_df = pd.concat(all_recentered, ignore_index=True)
        final_path = final_dir / "erf_recentered_study_cities.csv"
        final_df.to_csv(final_path, index=False)
        print(f"\nSaved final combined output:")
        print(final_path)
    else:
        print("\nNo recentered outputs were created.")

    print(f"\nSaved pipeline log:")
    print(log_path)

    failed = log_df[log_df["status"] == "failed"]
    if not failed.empty:
        print(f"\nWARNING: {len(failed)} city/cities failed.")
        print(failed[["study_city", "svg_file", "error"]].to_string(index=False))
    else:
        print("\nPipeline completed successfully.")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run ERF SVG extraction and MMT re-centering pipeline."
    )

    parser.add_argument(
        "--base-dir",
        default=Path(__file__).resolve().parent,
        type=Path,
        help="Path to the Python workflow folder.",
    )

    parser.add_argument(
        "--expected-n",
        default=37,
        type=int,
        help="Expected number of study-city SVG entries. Use 0 to skip this check.",
    )

    parser.add_argument("--ymin", default=0.0, type=float)
    parser.add_argument("--ymax", default=2.5, type=float)

    args = parser.parse_args()

    expected_n = None if args.expected_n == 0 else args.expected_n

    run_pipeline(
        base_dir=args.base_dir,
        expected_n=expected_n,
        y_limits=(args.ymin, args.ymax),
    )


if __name__ == "__main__":
    main()
