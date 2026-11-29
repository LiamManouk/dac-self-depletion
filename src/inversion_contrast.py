"""Is an inversion good or bad for capture? Net capture vs plant size in
inversion hours (mixing layer < 200 m) vs well-mixed hours (> 1000 m),
2023 weather and CarbonTracker excess (ocean-reference baseline),
W = 1 km, r = 0.5.

Run as: python3 src/inversion_contrast.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_h2 import aligned, load_ct_2023  # noqa: E402
from run_self_depletion import RESULTS_DIR  # noqa: E402
from self_depletion import C_REF_PPM, run_hourly  # noqa: E402

SIZES = np.logspace(3, 7, 81)
WIDTH, R = 1_000, 0.5
GROUPS = {"inversion": lambda h: h < 200, "mixed": lambda h: h > 1000}


def net_capture(weather, excess, size):
    hourly = run_hourly(weather, size, WIDTH, R, c_bg_ppm=C_REF_PPM, excess_ppm=excess)
    return float(hourly["F_actual"].sum() / hourly["F0"].sum())


def main():
    weather_by_site, excess_by_site = load_ct_2023()
    rows, curves = [], {}
    for site in weather_by_site:
        w, e = aligned(weather_by_site[site], excess_by_site[site]["marine"])
        site_curves = {}
        for group, pick in GROUPS.items():
            m = pick(w["boundary_layer_height"])
            site_curves[group] = np.array([net_capture(w[m], e[m], s) for s in SIZES])
            rows.append({"site": site, "hours": group, "n_hours": int(m.sum()), "mean_excess_ppm": e[m].mean()})
        inv, mix = site_curves["inversion"], site_curves["mixed"]
        worse = inv < mix
        rows[-2].update(net_capture_1kt=inv[0], net_capture_500kt=np.interp(np.log10(5e5), np.log10(SIZES), inv),
                        break_even_t_per_year=SIZES[np.argmax(worse)] if worse.any() else np.nan)
        rows[-1].update(net_capture_1kt=mix[0], net_capture_500kt=np.interp(np.log10(5e5), np.log10(SIZES), mix))
        curves[site] = {k: [round(float(v), 4) for v in arr] for k, arr in site_curves.items()}

    table = pd.DataFrame(rows)
    table.to_csv(RESULTS_DIR / "inversion_contrast.csv", index=False)
    (RESULTS_DIR / "inversion_contrast_curves.json").write_text(
        json.dumps({"sizes_t_per_year": [float(s) for s in SIZES], "sites": curves}))
    pd.set_option("display.width", 200)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
