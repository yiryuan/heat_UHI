"""
MMT re-centering functions.

This module was exported from the corresponding notebook so the
workflow can be run as a command-line pipeline.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def recenter_to_mmt_for_city(
    df_city,
    mmt_value,
    city_name=None,
    do_plot=True,
    y_limits=(0.0, 2.5),
    save_path=None
):
    """
    Shift and rescale a city's extracted temperature–RR curve so that:
      - the minimum-risk temperature aligns with the given MMT, and
      - the RR at MMT becomes exactly 1.

    The relative shapes of the red curve, blue curve, and CI band stay unchanged.
    Only a horizontal shift and a vertical multiplicative scaling are applied.
    """

    # Work on a copy to avoid modifying the original dataframe
    df = df_city.copy()

    # Make sure numeric columns are actually numeric
    for col in ["temp", "lo", "hi", "rr_blue", "rr_red"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # ------------------------------------------------------------------
    # 1) Combine the blue and red curves to identify the turning point
    #    (the minimum RR value in the entire curve).
    # ------------------------------------------------------------------
    df_b = df[["temp", "rr_blue"]].dropna().rename(columns={"rr_blue": "rr"})
    df_r = df[["temp", "rr_red"]].dropna().rename(columns={"rr_red": "rr"})
    df_rr = (
        pd.concat([df_b, df_r], ignore_index=True)
        .sort_values("temp")
    )

    if df_rr.empty:
        raise ValueError("No rr_blue or rr_red values found for this city.")

    idx_min = df_rr["rr"].idxmin()
    old_mmt_temp = df_rr.loc[idx_min, "temp"]
    RR_mmt = df_rr.loc[idx_min, "rr"]

    print(f"Original turning-point temperature ≈ {old_mmt_temp:.3f} °C, RR ≈ {RR_mmt:.4f}")
    print(f"Target MMT = {mmt_value:.3f} °C")

    # ------------------------------------------------------------------
    # 2) Horizontal shift: move the turning-point temperature to the MMT
    # ------------------------------------------------------------------
    delta_temp = mmt_value - old_mmt_temp
    df["temp"] = df["temp"] + delta_temp

    # ------------------------------------------------------------------
    # 3) Vertical scaling: force RR(MMT) to become exactly 1.
    #    (Multiply every RR and CI by the same factor.)
    # ------------------------------------------------------------------
    scale = 1.0 / RR_mmt
    for col in ["rr_blue", "rr_red", "lo", "hi"]:
        if col in df.columns:
            df[col] = df[col] * scale

    # ------------------------------------------------------------------
    # 4) Sanity check: the adjusted curve should now have RR=1 at MMT
    # ------------------------------------------------------------------
    df_b2 = df[["temp", "rr_blue"]].dropna().rename(columns={"rr_blue": "rr"})
    df_r2 = df[["temp", "rr_red"]].dropna().rename(columns={"rr_red": "rr"})
    df_rr2 = (
        pd.concat([df_b2, df_r2], ignore_index=True)
        .sort_values("temp")
    )

    rr_at_mmt = np.interp(mmt_value, df_rr2["temp"].values, df_rr2["rr"].values)
    print(f"After adjustment: RR({mmt_value:.3f} °C) ≈ {rr_at_mmt:.4f}")

    # ------------------------------------------------------------------
    # 5) Generate a plot and/or save it
    # ------------------------------------------------------------------
    if do_plot:
        fig, ax = plt.subplots(figsize=(4.5, 3.5))

        # CI band
        ci = df[["temp", "lo", "hi"]].dropna()
        if not ci.empty:
            ax.fill_between(ci["temp"], ci["lo"], ci["hi"], alpha=0.3, label="CI")

        # Blue curve
        blue = df[df["rr_blue"].notna()]
        if not blue.empty:
            ax.plot(blue["temp"], blue["rr_blue"], label="Blue")

        # Red curve
        red = df[df["rr_red"].notna()]
        if not red.empty:
            ax.plot(red["temp"], red["rr_red"], label="Red")

        # Reference lines
        ax.axhline(1.0, linestyle="--", linewidth=1)
        ax.axvline(mmt_value, linestyle=":", linewidth=1)

        # RR axis range
        if y_limits is not None:
            ax.set_ylim(*y_limits)

        # Labels
        ax.set_xlabel("Temperature (°C)")
        ax.set_ylabel("RR")

        # Title
        if city_name is None and "city" in df.columns:
            city_name = str(df["city"].iloc[0])
        if city_name:
            ax.set_title(f"{city_name} (MMT={mmt_value:.1f} °C)")

        ax.legend(fontsize=8)
        fig.tight_layout()

        # Save the plot if requested
        if save_path is not None:
            fig.savefig(save_path, dpi=300)
            print(f"Saved plot to: {save_path}")

        plt.show()
        plt.close(fig)

    return df

