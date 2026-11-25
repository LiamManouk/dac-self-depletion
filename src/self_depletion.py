"""Hourly box model for DAC plant self-depletion.

See docs/self_depletion_hypothesis.md for H1/H2 and the model this
implements.
"""
import numpy as np

R = 8.314462618  # J/(mol*K)
M_CO2 = 0.044  # kg/mol
SECONDS_PER_YEAR = 365 * 24 * 3600
C_REF_PPM = 420.0


def molar_air_density(temperature_c, surface_pressure_hpa):
    """Ideal-gas molar density of air, mol/m^3."""
    t_k = temperature_c + 273.15
    p_pa = surface_pressure_hpa * 100.0
    return p_pa / (R * t_k)


def effective_wind(wind_speed_10m, wind_speed_100m):
    return (wind_speed_10m + wind_speed_100m) / 2.0


def effective_height(boundary_layer_height, floor_m=20.0):
    return np.maximum(boundary_layer_height, floor_m)


def air_throughput(u_eff, h_eff, width_m, rho_molar):
    """Q: molar flow of air past the plant's crosswind front, mol/s."""
    return u_eff * h_eff * width_m * rho_molar


def nominal_uptake_rate(annual_capture_t_per_year):
    """F0: nameplate CO2 uptake rate, mol/s, from annual capture in t CO2/yr."""
    kg_per_year = annual_capture_t_per_year * 1000.0
    mol_per_year = kg_per_year / M_CO2
    return mol_per_year / SECONDS_PER_YEAR


def inlet_concentration(c_bg_ppm, excess_ppm, f0_mol_s, r, q_mol_s, c_ref_ppm=C_REF_PPM):
    """C_in: steady-state inlet CO2 mixing ratio, ppm.

    C_ref enters this term as a dimensionless mixing-ratio fraction
    (ppm * 1e-6), since F0/(r*Q) is itself a mixing ratio (mol CO2 / mol
    air); using the raw ppm number here would be off by a factor of 1e6.
    """
    c_ref_frac = c_ref_ppm * 1e-6
    denom = 1.0 + f0_mol_s / (r * q_mol_s * c_ref_frac)
    return (c_bg_ppm + excess_ppm) / denom


def hourly_actual_uptake(f0_mol_s, c_in_ppm, c_ref_ppm=C_REF_PPM):
    """F: CO2 uptake rate at the given inlet concentration, mol/s."""
    return f0_mol_s * c_in_ppm / c_ref_ppm


def hourly_loss_fraction(c_in_ppm, c_bg_ppm, excess_ppm):
    return 1.0 - c_in_ppm / (c_bg_ppm + excess_ppm)


def annual_loss_fraction(f_actual, f_nominal):
    return 1.0 - f_actual.sum() / f_nominal.sum()


def run_hourly(weather_df, size_t_per_year, width_m, r, c_bg_ppm=C_REF_PPM, excess_ppm=0.0):
    """Run the box model over an hourly weather dataframe.

    weather_df must have columns: temperature_2m (deg C), surface_pressure
    (hPa), wind_speed_10m (m/s), wind_speed_100m (m/s), boundary_layer_height
    (m). excess_ppm may be a scalar or a same-length Series (H2 use).

    Returns a copy of weather_df with added columns: rho_molar, u_eff,
    h_eff, Q, F0, C_in, F_actual, F_nominal, hourly_loss.
    """
    df = weather_df.copy()
    df["rho_molar"] = molar_air_density(df["temperature_2m"], df["surface_pressure"])
    df["u_eff"] = effective_wind(df["wind_speed_10m"], df["wind_speed_100m"])
    df["h_eff"] = effective_height(df["boundary_layer_height"])
    df["Q"] = air_throughput(df["u_eff"], df["h_eff"], width_m, df["rho_molar"])

    f0 = nominal_uptake_rate(size_t_per_year)
    df["F0"] = f0
    df["C_in"] = inlet_concentration(c_bg_ppm, excess_ppm, f0, r, df["Q"])
    df["F_actual"] = hourly_actual_uptake(f0, df["C_in"])
    df["F_nominal"] = hourly_actual_uptake(f0, c_bg_ppm + excess_ppm)
    df["hourly_loss"] = hourly_loss_fraction(df["C_in"], c_bg_ppm, excess_ppm)
    return df


def annual_summary(hourly_df):
    return {
        "annual_loss": annual_loss_fraction(hourly_df["F_actual"], hourly_df["F_nominal"]),
        "frac_hours_loss_gt_5pct": float((hourly_df["hourly_loss"] >= 0.05).mean()),
    }
