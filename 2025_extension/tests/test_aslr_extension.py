"""
Lightweight regression tests for aslr_extension.

All tests use synthetic data (no dependency on the 96 MB NetCDF output).
The goal is to lock in current numerical behavior, not to validate
scientific correctness.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import xarray as xr

import sys

# Ensure the parent directory (2025_extension/) is importable.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from aslr_extension import (
    Q_HIGH,
    Q_LOW,
    Q_MED,
    Z_Q83,
    FitWindow,
    _norm_ppf,
    compute_inflated_quantiles,
    compute_total_aslr_at_gesla,
    extend_aslr_by_polyfit,
    linear_fit_mean_prediction_sigma,
    linear_fit_prediction_interval_sigma,
    ordered_baseline_quantiles,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_linear_da(
    slope: float = 2.0,
    intercept: float = 10.0,
    start_year: int = 2000,
    end_year: int = 2018,
) -> xr.DataArray:
    """Create a noise-free linear DataArray with integer time."""
    years = np.arange(start_year, end_year + 1, dtype=int)
    values = intercept + slope * (years - start_year).astype(float)
    return xr.DataArray(values, dims="time", coords={"time": years})


def _make_multistation_da(
    n_stations: int = 5,
    start_year: int = 2000,
    end_year: int = 2018,
    seed: int = 42,
) -> xr.DataArray:
    """Create a multi-station DataArray with mild noise."""
    rng = np.random.default_rng(seed)
    years = np.arange(start_year, end_year + 1, dtype=int)
    slopes = rng.uniform(0.5, 3.0, size=n_stations)
    noise = rng.normal(0, 0.5, size=(n_stations, len(years)))
    values = slopes[:, None] * (years - start_year)[None, :] + noise
    return xr.DataArray(
        values,
        dims=("station", "time"),
        coords={"station": np.arange(n_stations), "time": years},
    )


# ---------------------------------------------------------------------------
# Tests: _norm_ppf
# ---------------------------------------------------------------------------


def test_norm_ppf_known_values():
    """Acklam approximation matches known standard-normal quantiles."""
    assert abs(_norm_ppf(0.5)) < 1e-6, "ppf(0.5) should be ~0"
    assert abs(_norm_ppf(0.83) - Z_Q83) < 1e-8, "ppf(0.83) should match Z_Q83"
    assert abs(_norm_ppf(0.975) - 1.96) < 0.001, "ppf(0.975) should be ~1.96"
    assert _norm_ppf(0.01) < -2.0, "ppf(0.01) should be strongly negative"


# ---------------------------------------------------------------------------
# Tests: compute_total_aslr_at_gesla
# ---------------------------------------------------------------------------


def test_compute_total_aslr_sums_components():
    """Total ASLR is the sum of the five budget components."""
    years = np.arange(2000, 2019, dtype=int)
    n = len(years)
    ds = xr.Dataset(
        {
            "AIS_aslr": xr.DataArray(np.ones(n), dims="time", coords={"time": years}),
            "GrIS_aslr": xr.DataArray(2.0 * np.ones(n), dims="time", coords={"time": years}),
            "MtnGlac_aslr": xr.DataArray(3.0 * np.ones(n), dims="time", coords={"time": years}),
            "Nonthermosteric_aslr": xr.DataArray(
                np.full(n, np.nan), dims="time", coords={"time": years}
            ),
            "thermosteric_aslr": xr.DataArray(4.0 * np.ones(n), dims="time", coords={"time": years}),
        }
    )
    total = compute_total_aslr_at_gesla(ds)
    # Nonthermosteric is NaN -> fillna(0) -> contributes 0
    expected = 1.0 + 2.0 + 3.0 + 0.0 + 4.0
    np.testing.assert_allclose(total.values, expected, atol=1e-12)


# ---------------------------------------------------------------------------
# Tests: extend_aslr_by_polyfit
# ---------------------------------------------------------------------------


def test_extend_aslr_linear_preserves_past():
    """Extension does not modify values in the past (<=end_year)."""
    da = _make_linear_da()
    extended, _ = extend_aslr_by_polyfit(da, extend_end_year=2025, degree=1)
    past = extended.sel(time=slice(2000, 2018))
    np.testing.assert_allclose(past.values, da.values, atol=1e-10)


def test_extend_aslr_linear_slope_matches():
    """On perfectly linear data, the fitted slope is recovered exactly."""
    slope = 3.5
    da = _make_linear_da(slope=slope, intercept=100.0)
    extended, coeffs = extend_aslr_by_polyfit(da, extend_end_year=2025, degree=1)
    # coefficients: degree=1 is the slope, degree=0 is intercept (centered time)
    recovered_slope = float(coeffs["polyfit_coefficients"].sel(degree=1).values)
    assert abs(recovered_slope - slope) < 1e-10, f"Expected {slope}, got {recovered_slope}"

    # Future values should extrapolate exactly
    for yr in range(2019, 2026):
        expected = 100.0 + slope * (yr - 2000)
        actual = float(extended.sel(time=yr).values)
        assert abs(actual - expected) < 1e-8, f"Year {yr}: expected {expected}, got {actual}"


def test_extend_aslr_multistation():
    """Extension works on multi-station arrays without error."""
    da = _make_multistation_da()
    extended, _ = extend_aslr_by_polyfit(da, extend_end_year=2025, degree=1)
    assert extended.sizes["station"] == da.sizes["station"]
    assert int(extended.time.max()) == 2025
    # Past preserved
    past = extended.sel(time=slice(2000, 2018))
    np.testing.assert_allclose(past.values, da.values, atol=1e-10)


# ---------------------------------------------------------------------------
# Tests: prediction interval sigma
# ---------------------------------------------------------------------------


def test_prediction_interval_sigma_positive():
    """sigma_pred should be > 0 for all future years on noisy data."""
    da = _make_multistation_da()
    future_years = np.arange(2019, 2026, dtype=int)
    sigma = linear_fit_prediction_interval_sigma(
        da, fit_window=FitWindow(2000, 2018), predict_years=future_years
    )
    assert (sigma.values[np.isfinite(sigma.values)] > 0).all()


def test_prediction_interval_wider_than_mean():
    """Prediction-interval sigma >= mean-prediction sigma at all points."""
    da = _make_multistation_da()
    future_years = np.arange(2019, 2026, dtype=int)
    fw = FitWindow(2000, 2018)
    sigma_mean = linear_fit_mean_prediction_sigma(
        da, fit_window=fw, predict_years=future_years
    )
    sigma_pred = linear_fit_prediction_interval_sigma(
        da, fit_window=fw, predict_years=future_years
    )
    diff = (sigma_pred - sigma_mean).values
    finite = np.isfinite(diff)
    assert (diff[finite] >= -1e-12).all(), "sigma_pred should be >= sigma_mean"


# ---------------------------------------------------------------------------
# Tests: ordered_baseline_quantiles
# ---------------------------------------------------------------------------


def _make_quantile_da(q17_vals, q50_vals, q83_vals):
    """Build a DataArray with quantile dim."""
    t = np.arange(2000, 2003, dtype=int)
    data = np.stack([q17_vals, q50_vals, q83_vals], axis=0)
    return xr.DataArray(
        data,
        dims=("quantile", "time"),
        coords={"quantile": [Q_LOW, Q_MED, Q_HIGH], "time": t},
    )


def test_ordered_baseline_quantiles_idempotent():
    """Already-ordered data is unchanged."""
    da = _make_quantile_da(
        q17_vals=[1.0, 2.0, 3.0],
        q50_vals=[5.0, 6.0, 7.0],
        q83_vals=[9.0, 10.0, 11.0],
    )
    result = ordered_baseline_quantiles(da)
    np.testing.assert_allclose(result.values, da.values)


def test_ordered_baseline_quantiles_swaps_reversed():
    """Reversed q17/q83 get swapped so q17 < q83."""
    da = _make_quantile_da(
        q17_vals=[9.0, 10.0, 11.0],  # "high" values in q17 slot
        q50_vals=[5.0, 6.0, 7.0],
        q83_vals=[1.0, 2.0, 3.0],  # "low" values in q83 slot
    )
    result = ordered_baseline_quantiles(da)
    q_lo = result.sel(quantile=Q_LOW).values
    q_hi = result.sel(quantile=Q_HIGH).values
    assert (q_lo <= q_hi).all(), "After ordering, q17 should be <= q83"
    np.testing.assert_allclose(q_lo, [1.0, 2.0, 3.0])
    np.testing.assert_allclose(q_hi, [9.0, 10.0, 11.0])


# ---------------------------------------------------------------------------
# Tests: compute_inflated_quantiles
# ---------------------------------------------------------------------------


def test_compute_inflated_quantiles_no_narrowing():
    """Inflated envelope should not be narrower than baseline."""
    t = np.arange(2019, 2026, dtype=int)
    q17_vals = np.full(len(t), 1.0)
    q50_vals = np.full(len(t), 5.0)
    q83_vals = np.full(len(t), 9.0)
    y_base = xr.DataArray(
        np.stack([q17_vals, q50_vals, q83_vals], axis=0),
        dims=("quantile", "time"),
        coords={"quantile": [Q_LOW, Q_MED, Q_HIGH], "time": t},
    )
    sigma_ext = xr.DataArray(
        np.full(len(t), 1.5),
        dims="time",
        coords={"time": t},
    )
    q17_new, q83_new = compute_inflated_quantiles(
        y_base=y_base, sigma_ext_q50=sigma_ext, ext_years=t
    )
    # Inflated q83 should be >= baseline q83 (wider envelope)
    assert (q83_new.values >= q83_vals - 1e-12).all()
    # Inflated q17 should be <= baseline q17
    assert (q17_new.values <= q17_vals + 1e-12).all()


# ---------------------------------------------------------------------------
# Tests: load_authoritative_station_ids (data-dependent, skipped if missing)
# ---------------------------------------------------------------------------


@pytest.mark.skipif(
    not (Path(__file__).resolve().parents[2] / "analysis_data" / "GESLA_BudgetClosure.pkl").exists(),
    reason="Pickle files not available in this environment",
)
def test_load_authoritative_station_ids_count():
    """Authoritative set should contain 519 stations."""
    from aslr_extension import load_authoritative_station_ids

    repo_root = Path(__file__).resolve().parents[2]
    ids = load_authoritative_station_ids(repo_root=repo_root)
    assert len(ids) == 519, f"Expected 519 stations, got {len(ids)}"
    assert len(set(ids.tolist())) == len(ids), "Station IDs should be unique"
