"""
SVG-based ERF extraction functions.

This module was exported from the corresponding notebook so the
workflow can be run as a command-line pipeline.
"""

import os
import re
import math
from pathlib import Path

import numpy as np
import pandas as pd
from lxml import etree
from matplotlib import pyplot as plt



NS = {"svg": "http://www.w3.org/2000/svg"}

# ---------- Style / color / matrix utilities ----------

def parse_style(style):
    """Parse a CSS style string into a dict."""
    d = {}
    if not style:
        return d
    for kv in style.split(";"):
        if ":" in kv:
            k, v = kv.split(":", 1)
            d[k.strip().lower()] = v.strip().lower()
    return d


def norm_hex(v):
    """Normalize various color notations into #rrggbb, or None."""
    if not v or v == "none":
        return None
    v = v.strip().lower()
    if v.startswith("#"):
        if len(v) == 4:  # #abc
            return "#" + "".join(ch * 2 for ch in v[1:])
        return v
    m = re.match(r"rgb\(\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,\s*([0-9.]+)\s*\)", v)
    if m:
        r, g, b = [int(float(x)) for x in m.groups()]
        r = max(0, min(255, r))
        g = max(0, min(255, g))
        b = max(0, min(255, b))
        return f"#{r:02x}{g:02x}{b:02x}"
    table = {
        "blue": "#0000ff",
        "red": "#ff0000",
        "black": "#000000",
        "grey": "#808080",
        "gray": "#808080",
        "white": "#ffffff",
    }
    return table.get(v, v)


def hex_to_rgb01(h):
    """Convert #rrggbb to (r,g,b) in [0,1]."""
    if not h or not h.startswith("#") or len(h) != 7:
        return None
    return (
        int(h[1:3], 16) / 255.0,
        int(h[3:5], 16) / 255.0,
        int(h[5:7], 16) / 255.0,
    )


def color_distance(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def approx_color(hexcol, target_hex, tol=0.25):
    """Return True if hexcol is approximately target_hex."""
    c = hex_to_rgb01(hexcol)
    t = hex_to_rgb01(target_hex)
    return c is not None and t is not None and color_distance(c, t) < tol


def mat_mult(A, B):
    return (np.array(A) @ np.array(B)).tolist()


def parse_transform(tr):
    """Parse an SVG transform string into a 3x3 matrix."""
    M = np.eye(3).tolist()
    if not tr:
        return M
    tokens = re.findall(r"(matrix|translate|scale|rotate)\s*\(([^)]+)\)", tr)
    for kind, args in tokens:
        vals = [float(x) for x in re.split(r"[ ,]+", args.strip()) if x != ""]
        if kind == "matrix":
            a, b, c, d, e, f = vals
            T = [[a, c, e], [b, d, f], [0, 0, 1]]
        elif kind == "translate":
            tx = vals[0]
            ty = vals[1] if len(vals) > 1 else 0.0
            T = [[1, 0, tx], [0, 1, ty], [0, 0, 1]]
        elif kind == "scale":
            sx = vals[0]
            sy = vals[1] if len(vals) > 1 else vals[0]
            T = [[sx, 0, 0], [0, sy, 0], [0, 0, 1]]
        elif kind == "rotate":
            th = math.radians(vals[0])
            ct, st = math.cos(th), math.sin(th)
            T = [[ct, -st, 0], [st, ct, 0], [0, 0, 1]]
        else:
            continue
        M = mat_mult(M, T)
    return M


def full_transform(elem):
    """Accumulate transforms from the element up to the root."""
    M = np.eye(3).tolist()
    e = elem
    chain = []
    while e is not None:
        tr = e.get("transform")
        if tr:
            chain.append(tr)
        e = e.getparent()
    for tr in chain[::-1]:
        M = mat_mult(M, parse_transform(tr))
    return M


def apply_mat(M, x, y):
    """Apply a 3x3 matrix to a point (x,y)."""
    v = np.array([x, y, 1.0])
    r = np.array(M) @ v
    return float(r[0]), float(r[1])


def has_clip_path(elem):
    """Return True if this element or any parent has a clip-path."""
    e = elem
    while e is not None:
        if e.get("clip-path"):
            return True
        e = e.getparent()
    return False


# ---------- Path parsing and sampling (supports C/S/Q/T) ----------

def _cubic(p0, p1, p2, p3, t):
    return (
        (1 - t) ** 3 * np.array(p0)
        + 3 * (1 - t) ** 2 * t * np.array(p1)
        + 3 * (1 - t) * t ** 2 * np.array(p2)
        + t ** 3 * np.array(p3)
    )


def _quad(p0, p1, p2, t):
    return (
        (1 - t) ** 2 * np.array(p0)
        + 2 * (1 - t) * t * np.array(p1)
        + t ** 2 * np.array(p2)
    )


def parse_and_sample_path(d, n_per_curve=12):
    """Parse a path 'd' string and sample it into a list of points."""
    tokens = []
    for m in re.finditer(
        r"[AaCcHhLlMmQqSsTtVvZz]|[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?", d
    ):
        tok = m.group(0)
        tokens.append(tok if tok.isalpha() else float(tok))

    i = 0
    cmd = None
    out = []
    cx = cy = 0.0
    sx = sy = None
    prev_ctrl = None
    prev_cmd = None

    def read(n):
        nonlocal i
        vals = tokens[i : i + n]
        i += n
        return vals

    while i < len(tokens):
        t = tokens[i]
        if isinstance(t, str):
            cmd = t
            i += 1
            continue
        if cmd is None:
            cmd = "l"
        rel = cmd.islower()
        c = cmd.lower()

        if c == "m":
            x, y = read(2)
            cx, cy = (cx + x, cy + y) if rel else (x, y)
            out.append((cx, cy))
            sx, sy = cx, cy
            cmd = "l" if rel else "L"
            prev_ctrl = None
            prev_cmd = "m"

        elif c == "l":
            x, y = read(2)
            cx, cy = (cx + x, cy + y) if rel else (x, y)
            out.append((cx, cy))
            prev_ctrl = None
            prev_cmd = "l"

        elif c == "h":
            x, = read(1)
            cx = cx + x if rel else x
            out.append((cx, cy))
            prev_ctrl = None
            prev_cmd = "h"

        elif c == "v":
            y, = read(1)
            cy = cy + y if rel else y
            out.append((cx, cy))
            prev_ctrl = None
            prev_cmd = "v"

        elif c == "c":
            x1, y1, x2, y2, x, y = read(6)
            p0 = (cx, cy)
            p1 = (cx + x1, cy + y1) if rel else (x1, y1)
            p2 = (cx + x2, cy + y2) if rel else (x2, y2)
            p3 = (cx + x, cy + y) if rel else (x, y)
            for k in range(1, n_per_curve + 1):
                t_ = k / n_per_curve
                px, py = _cubic(p0, p1, p2, p3, t_)
                out.append((float(px), float(py)))
            cx, cy = p3
            prev_ctrl = p2
            prev_cmd = "c"

        elif c == "s":
            x2, y2, x, y = read(4)
            p0 = (cx, cy)
            p1 = (
                (2 * cx - prev_ctrl[0], 2 * cy - prev_ctrl[1])
                if prev_cmd in ("c", "s") and prev_ctrl
                else (cx, cy)
            )
            p2 = (cx + x2, cy + y2) if rel else (x2, y2)
            p3 = (cx + x, cy + y) if rel else (x, y)
            for k in range(1, n_per_curve + 1):
                t_ = k / n_per_curve
                px, py = _cubic(p0, p1, p2, p3, t_)
                out.append((float(px), float(py)))
            cx, cy = p3
            prev_ctrl = p2
            prev_cmd = "s"

        elif c == "q":
            x1, y1, x, y = read(4)
            p0 = (cx, cy)
            p1 = (cx + x1, cy + y1) if rel else (x1, y1)
            p2 = (cx + x, cy + y) if rel else (x, y)
            for k in range(1, n_per_curve + 1):
                t_ = k / n_per_curve
                px, py = _quad(p0, p1, p2, t_)
                out.append((float(px), float(py)))
            cx, cy = p2
            prev_ctrl = p1
            prev_cmd = "q"

        elif c == "t":
            x, y = read(2)
            p0 = (cx, cy)
            p1 = (
                (2 * cx - prev_ctrl[0], 2 * cy - prev_ctrl[1])
                if prev_cmd in ("q", "t") and prev_ctrl
                else (cx, cy)
            )
            p2 = (cx + x, cy + y) if rel else (x, y)
            for k in range(1, n_per_curve + 1):
                t_ = k / n_per_curve
                px, py = _quad(p0, p1, p2, t_)
                out.append((float(px), float(py)))
            cx, cy = p2
            prev_ctrl = p1
            prev_cmd = "t"

        elif c == "z":
            if sx is not None:
                cx, cy = sx, sy
                out.append((cx, cy))
            i += 1
            prev_cmd = "z"

        else:
            # 'A'/'a' and other commands are not used here; skip them
            i += 1
            prev_cmd = None

    return np.array(out, dtype=float)


def sample_path_points(el):
    """Sample a path element into global (x,y) coordinates."""
    d = el.get("d")
    if not d:
        return None
    pts = parse_and_sample_path(d)
    if pts is None or len(pts) == 0:
        return None
    M = full_transform(el)
    return np.array([apply_mat(M, x, y) for x, y in pts], dtype=float)


def bbox(points):
    xs, ys = points[:, 0], points[:, 1]
    return float(xs.min()), float(ys.min()), float(xs.max()), float(ys.max())


# ---------- Number parsing helpers ----------

def normalize_number_str(s):
    """
    Normalize a string that should represent a number:
    - strip whitespace
    - replace Unicode minus with '-'
    - replace comma or middle-dot with '.'
    """
    if s is None:
        return ""
    s = s.strip()
    s = s.replace("−", "-")
    s = s.replace("\u00b7", ".")  # middle dot, if any
    s = s.replace(",", ".")      # decimal comma
    return s


def is_number(s):
    """Return True if the string can be parsed as a float (after normalization)."""
    s_num = normalize_number_str(s)
    if s_num in ("", "+", "-"):
        return False
    try:
        float(s_num)
        return True
    except ValueError:
        return False


# ---------- Main extraction function ----------

def extract_one(svg_path, out_prefix, y_limits=(0.0, 2.5), ci_bin=0.05, city_name=None, country_name=None):
    root = etree.parse(svg_path).getroot()

    # ---- 1) Extract all text objects (ticks and titles) ----
    texts = []
    for t in root.findall(".//svg:text", NS):
        x = float((t.get("x") or "0").split()[0])
        y = float((t.get("y") or "0").split()[0])
        raw = (t.text or "") + "".join(
            [child.text or "" for child in t.findall(".//svg:tspan", NS)]
        )
        s = raw.replace("−", "-").strip()
        X, Y = apply_mat(full_transform(t), x, y)
        texts.append((X, Y, s))

    # ---- 1a) Title detection (city & country) ----
    texts_sorted = sorted(texts, key=lambda z: z[1])  # sort by Y from top to bottom
    city = None
    country = None
    for _, _, s in texts_sorted[:12]:
        s_lower = s.lower()
        if is_number(s) or s_lower in ("temperature (°c)", "temperature (c)", "rr", ""):
            continue
        if city is None:
            city = s
            continue
        if country is None:
            country = s
            break
    city = city or "(city)"
    country = country or "(country)"

    # Optional title overrides supplied by the pipeline/manifest.
    # This avoids problems for panels whose title is split across SVG text nodes,
    # such as Minneapolis-St. Paul.
    if city_name is not None:
        city = str(city_name)
    if country_name is not None:
        country = str(country_name)

    # ---- 1b) Tick extraction: bottom (x-axis) and left (y-axis) ----
    bottom_y = max(y for _, y, _ in texts)
    bottom = [
        t for t in texts
        if abs(t[1] - bottom_y) < 22
        and (is_number(t[2]) or t[2].strip() == "-")
    ]
    bottom = sorted(bottom, key=lambda z: z[0])

    x_ticks = []
    i = 0
    while i < len(bottom):
        X, Y, s = bottom[i]
        if s.strip() == "-" and i + 1 < len(bottom) and is_number(bottom[i + 1][2]):
            X2, _, s2 = bottom[i + 1]
            x_ticks.append((X2, -float(normalize_number_str(s2))))
            i += 2
        elif is_number(s):
            x_ticks.append((X, float(normalize_number_str(s))))
            i += 1
        else:
            i += 1

    # Robust y-axis tick extraction.
    # Do not use min(x) over all text, because long titles such as
    # "Tampa-St. Petersburg-Clearwater" can extend farther left than the
    # actual y-axis tick labels. Instead, use numeric labels above the x-axis
    # row and group them by x-position.
    y_numeric_candidates = []
    for X, Y, s in texts:
        if not is_number(s):
            continue
        try:
            v = float(normalize_number_str(s))
        except Exception:
            continue

        # y-axis ticks are above the x-axis row and usually within the RR range.
        if Y < bottom_y - 25 and (y_limits[0] - 0.5) <= v <= (y_limits[1] + 0.5):
            y_numeric_candidates.append((X, Y, v))

    if y_numeric_candidates:
        groups = []
        for item in sorted(y_numeric_candidates, key=lambda z: z[0]):
            placed = False
            for g in groups:
                median_x = float(np.median([x for x, _, _ in g]))
                if abs(item[0] - median_x) < 8:
                    g.append(item)
                    placed = True
                    break
            if not placed:
                groups.append([item])

        groups = [g for g in groups if len(g) >= 2]

        if groups:
            # Choose the densest left-side numeric group.
            left_group = sorted(
                groups,
                key=lambda g: (-len(g), float(np.median([x for x, _, _ in g])))
            )[0]
            y_ticks = [(Y, v) for X, Y, v in sorted(left_group, key=lambda z: z[1])]
        else:
            y_ticks = []
    else:
        y_ticks = []

    if len(x_ticks) >= 2:
        ax, bx = np.polyfit([x for x, _ in x_ticks], [v for _, v in x_ticks], 1)
    else:
        print("Warning: could not detect x-axis ticks reliably; using identity mapping.")
        ax, bx = (1.0, 0.0)

    if len(y_ticks) >= 2:
        ay, by = np.polyfit([y for y, _ in y_ticks], [v for _, v in y_ticks], 1)
    else:
        # This is exactly where Tampa is probably failing:
        # if y_ticks < 2, the mapping falls back to this default.
        print("Warning: could not detect y-axis ticks reliably; using default mapping.")
        ay, by = (-0.002, 1.5)

    x_map = lambda xpx: ax * xpx + bx
    y_map = lambda ypx: ay * ypx + by

    # ---- 2) Search only inside clip-path: blue/red curves and CI polygons ----
    blue_seg, red_seg, band_polys = [], [], []
    for el in root.findall(".//svg:path", NS):
        if not has_clip_path(el):
            continue  # skip legends etc. outside the plot area

        st = parse_style(el.get("style", ""))
        stroke = norm_hex(el.get("stroke") or st.get("stroke"))
        fill = norm_hex(el.get("fill") or st.get("fill"))
        fo = float(st.get("fill-opacity", st.get("opacity", "1")) or 1)
        so = float(st.get("stroke-opacity", st.get("opacity", "1")) or 1)
        sw_txt = st.get("stroke-width", "")
        sw = float(sw_txt.replace("px", "")) if sw_txt else None

        pts = sample_path_points(el)
        if pts is None or len(pts) < 5:
            continue
        x0, y0, x1, y1 = bbox(pts)
        w = x1 - x0
        h = y1 - y0
        area = w * h

        # CI band: filled polygon with reasonable area and height
        if (
            fill is not None
            and fill != "none"
            and fo > 0
            and area > 10
            and h > 5
            and (
                stroke is None
                or stroke == "none"
                or (sw is not None and sw < 0.6)
            )
        ):
            band_polys.append(pts)
            continue

        # Blue / red lines
        if stroke is not None and stroke != "none" and so > 0:
            if approx_color(stroke, "#0000ff", 0.25):
                blue_seg.append(pts)
            elif approx_color(stroke, "#ff0000", 0.25):
                red_seg.append(pts)

    # ---- 3) CI envelopes: vertical slicing over all band polygons ----

    def envelopes_from_polys(poly_list, bin_width=ci_bin):
        if not poly_list:
            return pd.DataFrame(columns=["temp", "lo", "hi"])
        XY = np.vstack(poly_list)
        temps = np.array([x_map(x) for x in XY[:, 0]])
        rrs = np.array([y_map(y) for y in XY[:, 1]])
        df = pd.DataFrame({"temp": temps, "rr": rrs})
        df = df[np.isfinite(df["temp"]) & np.isfinite(df["rr"])]
        if len(df) == 0:
            return pd.DataFrame(columns=["temp", "lo", "hi"])
        df["bin"] = (df["temp"] / bin_width).round().astype(int)
        env = (
            df.groupby("bin", as_index=False)
            .agg(temp=("temp", "mean"), lo=("rr", "min"), hi=("rr", "max"))
            .drop(columns=["bin"])
            .sort_values("temp")
        )
        env["lo"], env["hi"] = np.minimum(env["lo"], env["hi"]), np.maximum(
            env["lo"], env["hi"]
        )
        return env.reset_index(drop=True)

    band_df = envelopes_from_polys(band_polys, bin_width=ci_bin)

    # ---- 4) Blue / red curves: merge segments, bin along x ----

    def merge_and_sort(arrs):
        if not arrs:
            return np.empty((0, 2))
        XY = np.vstack(arrs)
        XY = XY[np.argsort(XY[:, 0])]
        keep = [True]
        for i in range(1, len(XY)):
            dx = abs(XY[i, 0] - XY[i - 1, 0])
            dy = abs(XY[i, 1] - XY[i - 1, 1])
            keep.append(not (dx < 1e-5 and dy < 1e-5))
        return XY[np.array(keep)]

    def to_curve_df(XY, xname="temp", yname="y", binw=0.02):
        if XY.size == 0:
            return pd.DataFrame(columns=[xname, yname])
        x = np.array([x_map(v) for v in XY[:, 0]], dtype=float)
        y = np.array([y_map(v) for v in XY[:, 1]], dtype=float)
        df = pd.DataFrame({xname: x, yname: y})
        df = df[np.isfinite(df[xname]) & np.isfinite(df[yname])]
        if len(df) > 3:
            b = (df[xname] / binw).round().astype(int)
            df = df.groupby(b, as_index=False).agg({xname: "mean", yname: "median"})
        return df.sort_values(xname).reset_index(drop=True)

    df_blue = to_curve_df(merge_and_sort(blue_seg), "temp", "rr_blue")
    df_red = to_curve_df(merge_and_sort(red_seg), "temp", "rr_red")

    # ---- 5) Merge into a wide table, save CSV and plot ----

    temps = sorted(
        set(band_df["temp"]).union(df_blue["temp"]).union(df_red["temp"])
    )
    wide = pd.DataFrame({"temp": temps})
    if len(band_df):
        wide = wide.merge(band_df[["temp", "lo", "hi"]], on="temp", how="left")
    if len(df_blue):
        wide = wide.merge(df_blue[["temp", "rr_blue"]], on="temp", how="left")
    if len(df_red):
        wide = wide.merge(df_red[["temp", "rr_red"]], on="temp", how="left")

    wide.insert(0, "country", country)
    wide.insert(0, "city", city)

    out_dir = os.path.dirname(out_prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    csv_path = f"{out_prefix}.csv"
    wide.to_csv(csv_path, index=False)

    # Plot for sanity check
    plt.figure(figsize=(4.2, 3.2))
    for c in ["temp", "rr_blue", "rr_red", "lo", "hi"]:
        wide[c] = pd.to_numeric(wide[c], errors="coerce")

    x = wide["temp"].values.astype(float)

    mask = (
        np.isfinite(x)
        & np.isfinite(wide["lo"].values)
        & np.isfinite(wide["hi"].values)
    )
    if mask.sum() > 2:
        plt.fill_between(
            x[mask],
            wide["lo"].values[mask],
            wide["hi"].values[mask],
            alpha=0.3,
            color="gray",
            label="CI",
        )

    mb = np.isfinite(x) & np.isfinite(wide["rr_blue"].values)
    if mb.sum() > 1:
        plt.plot(
            x[mb],
            wide["rr_blue"].values[mb],
            color="blue",
            linewidth=2,
            label="Blue",
        )

    mr = np.isfinite(x) & np.isfinite(wide["rr_red"].values)
    if mr.sum() > 1:
        plt.plot(
            x[mr],
            wide["rr_red"].values[mr],
            color="red",
            linewidth=2,
            label="Red",
        )

    plt.axhline(1.0, color="black", linewidth=1)
    plt.ylim(*y_limits)
    plt.xlabel("Temperature (°C)")
    plt.ylabel("RR")
    plt.title(f"{city}, {country}")
    plt.legend(fontsize=8)
    fig_path = f"{out_prefix}.png"
    plt.tight_layout()
    plt.savefig(fig_path, dpi=150)
    plt.close()

    return csv_path, fig_path


# ---------- Command line entry point ----------

def _running_in_notebook():
    try:
        from IPython import get_ipython  # type: ignore
        return get_ipython() is not None
    except Exception:
        return False


def main():
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--svg", required=True, help="Single-panel SVG file")
    ap.add_argument("--out-prefix", required=True, help="Output prefix (no extension)")
    ap.add_argument("--ymin", type=float, default=1.0)
    ap.add_argument("--ymax", type=float, default=2.5)
    ap.add_argument(
        "--ci-bin",
        type=float,
        default=0.05,
        help="Vertical bin width for CI slicing (°C)",
    )
    args = ap.parse_args()
    csv_path, fig_path = extract_one(
        args.svg,
        args.out_prefix,
        (args.ymin, args.ymax),
        ci_bin=args.ci_bin,
    )
    print("CSV:", csv_path)
    print("Figure:", fig_path)


if __name__ == "__main__":
    if not _running_in_notebook():
        main()

