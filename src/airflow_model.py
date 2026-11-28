"""3D airflow model of the measured Stratos contactor bank, 2023 weather.

Steady advection-diffusion of CO2, marched along the wind (x) with turbulent
mixing vertically (z) and sideways (y), solved implicitly each step:
    u(z) dc/dx = d/dz(Kz dc/dz) + Ky d2c/dy2 - contactor uptake
- u(z): power law fitted per hour to ERA5 10 m and 100 m wind.
- Kz: surface-layer similarity, Kz = kappa u* z (1 - z/h)^2 / phi_h(z/L),
  with Obukhov length L from the Pasquill class (Golder 1972, z0 = 0.1 m).
- Ky: from Briggs sigma_y at 100 m downwind, Ky = u10 a^2 * 50.
- Contactors (data/stratos_layout.json): each 5 m piece of row takes in
  V * H * 5 m of air on its intake face, removes 74.5% of its CO2, and puts
  the depleted air back on its exhaust face (or above the unit in the
  "exhaust up" variant). Uptake scales with the CO2 actually arriving.
- Edges of the domain stay at clean background air (c = 1).
Not resolved: fan jets, wakes and recirculation zones behind structures,
plume rise. Hours are grouped into 10-degree wind-direction sectors.

Run as: python3 src/airflow_model.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from estimate_r import DAY, NIGHT, WIND_BINS, plume_based_loss  # noqa: E402
from fetch_weather import DEFAULT_VARIABLES, fetch_weather  # noqa: E402
from run_self_depletion import FIGURES_DIR, RESULTS_DIR, local_hour, retry_on_rate_limit  # noqa: E402
from self_depletion import annual_summary, run_hourly  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LAYOUT = json.loads((ROOT / "data" / "stratos_layout.json").read_text())

KAPPA, Z0 = 0.4, 0.1
INV_L = {"A": -0.125, "B": -0.066, "C": -0.020, "D": 0.0, "E": 0.022, "F": 0.071}  # Golder 1972, z0 = 0.1 m
SIGMA_Y_A = {"A": 0.22, "B": 0.16, "C": 0.11, "D": 0.08, "E": 0.06, "F": 0.04}  # Briggs open country
DAY_CLOUDY = ["B", "C", "C", "D", "D"]

Z_FACES = np.unique(np.r_[np.arange(0, 42, 2.0), 40 * 1.25 ** np.arange(1, 21)])
Z_C = 0.5 * (Z_FACES[1:] + Z_FACES[:-1])
DZ = np.diff(Z_FACES)
DX, DY, PIECE, Y_MARGIN, SECTOR = 2.0, 5.0, 5.0, 250.0, 10


def psi_m(zeta):
    x = (1 - 16 * np.minimum(zeta, 0)) ** 0.25
    unstable = 2 * np.log((1 + x) / 2) + np.log((1 + x ** 2) / 2) - 2 * np.arctan(x) + np.pi / 2
    return np.where(zeta < 0, unstable, -5 * np.minimum(zeta, 1))


def phi_h(zeta):
    return np.where(zeta < 0, (1 - 16 * np.clip(zeta, -2, 0)) ** -0.5, 1 + 5 * np.clip(zeta, 0, 1))


def stability(weather, lon):
    lhour = local_hour(weather.index, lon)
    is_day = np.asarray((lhour >= 6) & (lhour < 18))
    cloudy = weather["cloud_cover"].to_numpy() >= 50
    i = np.digitize(weather["wind_speed_10m"].to_numpy(), WIND_BINS[:-1])
    day = np.where(cloudy, np.array(DAY_CLOUDY)[i], np.array(DAY)[i])
    night = np.where(cloudy, np.array(NIGHT["overcast"])[i], np.array(NIGHT["clear"])[i])
    return np.where(is_day, day, night), is_day


def profiles(weather, classes):
    """Per-hour u(z) at cell centres, Kz at faces, Ky (scalar)."""
    u10 = np.maximum(weather["wind_speed_10m"].to_numpy(), 0.3)
    u100 = np.maximum(weather["wind_speed_100m"].to_numpy(), 0.3)
    h = np.maximum(weather["boundary_layer_height"].to_numpy(), 20.0)
    p = np.clip(np.log(u100 / u10) / np.log(10), 0.05, 0.6)
    zc = np.minimum(np.maximum(Z_C, 1.0), 100.0)
    u = np.maximum(u10[:, None] * (zc[None, :] / 10.0) ** p[:, None], 0.3)

    inv_l = np.array([np.mean([INV_L[c] for c in cls]) for cls in classes])
    a_y = np.array([np.mean([SIGMA_Y_A[c] for c in cls]) for cls in classes])
    ustar = KAPPA * u10 / (np.log(10 / Z0) - psi_m(10 * inv_l))
    zf = Z_FACES[None, :]
    kz = KAPPA * ustar[:, None] * zf * np.clip(1 - zf / h[:, None], 0, 1) ** 2 / phi_h(zf * inv_l[:, None])
    kz = np.maximum(kz, 0.01)
    kz[:, 0] = kz[:, -1] = 0.0  # no flux through ground or domain top
    ky = np.maximum(u10 * a_y ** 2 * 50.0, 0.1)
    return u, kz, ky


def thomas_factor(lo, di, up):
    cp, m = np.empty_like(di), np.empty_like(di)
    m[..., 0] = di[..., 0]
    cp[..., 0] = up[..., 0] / m[..., 0]
    for i in range(1, di.shape[-1]):
        m[..., i] = di[..., i] - lo[..., i] * cp[..., i - 1]
        cp[..., i] = up[..., i] / m[..., i]
    return lo, cp, m


def thomas_solve(fac, d):
    lo, cp, m = fac
    x = np.empty_like(d)
    x[..., 0] = d[..., 0] / m[..., 0]
    for i in range(1, d.shape[-1]):
        x[..., i] = (d[..., i] - lo[..., i] * x[..., i - 1]) / m[..., i]
    for i in range(d.shape[-1] - 2, -1, -1):
        x[..., i] -= cp[..., i] * x[..., i + 1]
    return x


def unit_vec(azimuth_deg):
    a = np.radians(azimuth_deg)
    return np.array([np.sin(a), np.cos(a)])


def contactor_pieces(layout, reverse=False):
    """Centres, intake and exhaust points (east, north metres) of each 5 m piece."""
    axis = unit_vec(layout["row_axis_azimuth_deg"])
    intake_dir = unit_vec(layout["intake_face_azimuth_deg"]) * (-1 if reverse else 1)
    half = layout["slab_depth_m"] / 2 + 1.0
    along = np.arange(-layout["row_length_m"] / 2 + PIECE / 2, layout["row_length_m"] / 2, PIECE)
    rows = []
    for k in range(layout["n_rows"]):
        offset = (k - (layout["n_rows"] - 1) / 2) * layout["row_spacing_m"]
        for s in along:
            c = offset * unit_vec(layout["intake_face_azimuth_deg"]) + s * axis
            rows.append((k, c + half * intake_dir, c - half * intake_dir))
    return rows


def run_sector(weather, classes, wind_from_deg, layout, variant):
    """Returns per-hour actual/nominal uptake and per-row mean intake concentration."""
    u, kz, ky = profiles(weather, classes)
    nh = len(weather)
    to = unit_vec(wind_from_deg + 180)
    cross = np.array([to[1], -to[0]])
    pieces = contactor_pieces(layout, reverse=(variant == "reversed intake"))
    xi = np.array([p[1] @ to for p in pieces]); yi = np.array([p[1] @ cross for p in pieces])
    xe = np.array([p[2] @ to for p in pieces]); ye = np.array([p[2] @ cross for p in pieces])
    row = np.array([p[0] for p in pieces])

    y_edges = np.arange(min(yi.min(), ye.min()) - Y_MARGIN, max(yi.max(), ye.max()) + Y_MARGIN + DY, DY)
    ny = len(y_edges)
    j_i = np.searchsorted(y_edges, yi); j_e = np.searchsorted(y_edges, ye)

    dzf = np.r_[DZ[0], 0.5 * (DZ[1:] + DZ[:-1]), DZ[-1]]  # centre-to-centre distance at each face
    beta = DX / (u * DZ[None, :])
    lo = -beta * kz[:, :-1] / dzf[None, :-1]
    up = -beta * kz[:, 1:] / dzf[None, 1:]
    zfac = thomas_factor(lo[:, None, :], (1 - lo - up)[:, None, :], up[:, None, :])

    gy = (DX / u)[:, :, None] * ky[:, None, None] / DY ** 2 * np.ones((1, 1, ny))
    ylo, yup, ydi = -gy.copy(), -gy.copy(), 1 + 2 * gy
    for arr, val in ((ylo, 0), (yup, 0), (ydi, 1)):
        arr[..., 0] = val; arr[..., -1] = val
    yfac = thomas_factor(ylo, ydi, yup)

    H = layout["slab_height_m"]
    q_piece = layout["fan_velocity_m_s"] * H * PIECE
    f = layout["capture_fraction"]
    slab_cells = Z_FACES[1:] <= H + 1e-9
    col_flux = u * DZ[None, :] * DY
    start = 0 if variant != "exhaust up" else int(slab_cells.sum())
    cum = np.cumsum(col_flux[:, start:], axis=1) - col_flux[:, start:]
    tube = np.zeros_like(col_flux, bool)
    tube[:, start:] = cum < q_piece

    c = np.ones((nh, ny, len(Z_C)))
    actual = np.zeros(nh)
    row_c = np.zeros((nh, layout["n_rows"])); row_n = np.zeros(layout["n_rows"])
    order = np.argsort(xe)
    x, k = min(xi.min(), xe.min()) - 20.0, 0
    while k < len(order):
        x += DX
        c = thomas_solve(zfac, c)
        c = np.moveaxis(thomas_solve(yfac, np.moveaxis(c, 1, 2)), 2, 1)
        c[:, 0, :] = c[:, -1, :] = 1.0
        while k < len(order) and xe[order[k]] <= x:
            p = order[k]; k += 1
            ci = (c[:, j_i[p], slab_cells] * col_flux[:, slab_cells]).sum(1) / col_flux[:, slab_cells].sum(1)
            col = c[:, j_e[p], :]
            avail = (col * col_flux * tube).sum(1)
            removed = np.minimum(f * q_piece * ci, 0.99 * avail)
            c[:, j_e[p], :] = np.where(tube, col * (1 - removed / avail)[:, None], col)
            actual += removed
            row_c[:, row[p]] += ci; row_n[row[p]] += 1
    nominal = f * q_piece * len(pieces)
    return actual / nominal, row_c / row_n


def run_year(weather, lon, layout, variant):
    classes, is_day = stability(weather, lon)
    sector = (np.round(weather["wind_direction_10m"].to_numpy() / SECTOR) % (360 // SECTOR)).astype(int)
    ratio = np.zeros(len(weather)); row_c = np.zeros((len(weather), layout["n_rows"]))
    for s in np.unique(sector):
        idx = np.where(sector == s)[0]
        ratio[idx], row_c[idx] = run_sector(weather.iloc[idx], classes[idx], s * SECTOR, layout, variant)
    return ratio, row_c, is_day


def self_test(layout):
    """Uniform air stays uniform; one piece in strong wind sees clean air."""
    w = pd.DataFrame({"wind_speed_10m": [8.0], "wind_speed_100m": [11.0], "boundary_layer_height": [1200.0],
                      "wind_direction_10m": [164.0], "cloud_cover": [0.0]},
                     index=pd.to_datetime(["2023-06-01 18:00"], utc=True))
    one = dict(layout, n_rows=1, row_length_m=PIECE)
    ratio, _ = run_sector(w, np.array(["D"]), 164.0, one, "baseline")
    assert abs(ratio[0] - 1) < 1e-6, ratio
    print("self-test passed: a single piece in clean air captures 100% of nominal")


def main():
    self_test(LAYOUT)
    lat, lon = LAYOUT["centre_lat"], LAYOUT["centre_lon"]
    variables = DEFAULT_VARIABLES + ["wind_direction_10m", "cloud_cover"]
    weather = retry_on_rate_limit("Stratos plant", fetch_weather, "Stratos plant", lat, lon,
                                  "2023-01-01", "2023-12-31", variables)

    rows, hourly = [], pd.DataFrame(index=weather.index)
    for variant in ["baseline", "reversed intake", "exhaust up"]:
        ratio, row_c, is_day = run_year(weather, lon, LAYOUT, variant)
        loss_h = 1 - ratio
        hourly[f"loss_{variant}"] = loss_h
        if variant == "baseline":
            for r in range(LAYOUT["n_rows"]):
                hourly[f"row{r}_intake_deficit_ppm"] = (1 - row_c[:, r]) * 420
        rows.append({
            "model": f"airflow 3D: {variant}",
            "annual_loss": loss_h.mean(),
            "frac_hours_loss_gt_5pct": (loss_h > 0.05).mean(),
            "night_share_of_lost_capture": loss_h[~is_day].sum() / loss_h.sum(),
            "mean_loss_day": loss_h[is_day].mean(), "mean_loss_night": loss_h[~is_day].mean(),
        })
        print(rows[-1])

    capacity = LAYOUT["n_rows"] * LAYOUT["row_length_m"] * LAYOUT["slab_height_m"] * 22.0
    width = LAYOUT["row_length_m"]
    depth = (LAYOUT["n_rows"] - 1) * LAYOUT["row_spacing_m"] + LAYOUT["slab_depth_m"]
    km2_per_mt = width * depth / 1e6 / (capacity / 1e6)
    plume = [plume_based_loss(weather, lon, capacity, width, km2_per_mt, 15, sky)["annual_loss"] for sky in NIGHT]
    rows.append({"model": "plume estimate, same width and depth (P1 reference)", "annual_loss": float(np.mean(plume))})
    for r in (0.25, 0.5, 1.0):
        rows.append({"model": f"box model, r={r}", **annual_summary(run_hourly(weather, capacity, width, r))})

    summary = pd.DataFrame(rows)
    summary.insert(1, "capacity_t_per_year", capacity)
    summary.to_csv(RESULTS_DIR / "airflow_stratos_summary.csv", index=False)
    hourly.to_csv(RESULTS_DIR / "airflow_stratos_hourly.csv")
    make_figure(weather, hourly, lon)
    pd.set_option("display.width", 220)
    print(summary.round(4).to_string(index=False))


def make_figure(weather, hourly, lon):
    import matplotlib.pyplot as plt

    loss = hourly["loss_baseline"] * 100
    sector = (np.round(weather["wind_direction_10m"] / 30) % 12 * 30).astype(int)
    lhour = np.floor(local_hour(weather.index, lon)).astype(int)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    by_dir = loss.groupby(sector.to_numpy()).mean()
    ax[0].bar(by_dir.index, by_dir.values, width=22, color="#084594")
    ax[0].set_xticks(range(0, 360, 30)); ax[0].set_xlabel("Wind from (degrees)")
    ax[0].set_ylabel("Mean capture loss (%)"); ax[0].set_title("By wind direction", fontsize=10)
    by_hour = loss.groupby(lhour).mean()
    ax[1].plot(by_hour.index, by_hour.values, color="#084594", linewidth=2, marker="o", markersize=4)
    ax[1].set_xticks(range(0, 24, 3)); ax[1].set_xlabel("Local solar hour"); ax[1].set_title("By time of day", fontsize=10)
    for a in ax:
        a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
        a.grid(axis="y", color="#e5e5e5", linewidth=0.8)
    fig.suptitle("Airflow model, measured Stratos contactor bank, 2023", y=1.02)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "airflow_stratos_loss.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
