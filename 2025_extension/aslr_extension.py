from __future__ import annotations

from dataclasses import dataclass
from math import log, sqrt
from pathlib import Path
from typing import Iterable

import numpy as np
import xarray as xr


@dataclass(frozen=True)
class FitWindow:
    start_year: int = 2000
    end_year: int = 2018

    @property
    def years(self) -> np.ndarray:
        return np.arange(self.start_year, self.end_year + 1)


def load_budget_components_at_gesla(src_dir: str | Path) -> xr.Dataset:
    src_dir = Path(src_dir)
    paths = sorted(src_dir.glob("*_aslr_*_attribution_rel1900.nc"))
    if not paths:
        raise FileNotFoundError(
            f"No '*_aslr_*_attribution_rel1900.nc' files found under {src_dir}"
        )
    return xr.open_mfdataset(paths, combine="by_coords")


def compute_total_aslr_at_gesla(att_budget_component_ds: xr.Dataset) -> xr.DataArray:
    required = [
        "AIS_aslr",
        "GrIS_aslr",
        "MtnGlac_aslr",
        "Nonthermosteric_aslr",
        "thermosteric_aslr",
    ]
    missing = [name for name in required if name not in att_budget_component_ds.data_vars]
    if missing:
        raise KeyError(f"Missing required component(s): {missing}")

    total_aslr = (
        att_budget_component_ds["AIS_aslr"]
        + att_budget_component_ds["GrIS_aslr"]
        + att_budget_component_ds["MtnGlac_aslr"]
        + att_budget_component_ds["Nonthermosteric_aslr"].fillna(0)
        + att_budget_component_ds["thermosteric_aslr"]
    ).rename("total_aslr")
    total_aslr.attrs.update(
        {
            "description": "Total attributable sea level rise at GESLA stations (sum of budget-based components).",
            "units": "mm",
            "baseline": "relative to 1900",
        }
    )
    return total_aslr


def _ensure_year_int_time(da: xr.DataArray) -> xr.DataArray:
    if "time" not in da.dims:
        raise ValueError("Expected a 'time' dimension")
    if not np.issubdtype(da["time"].dtype, np.integer):
        raise ValueError(
            "Expected 'time' coordinate to be integer years (e.g., 1900..2018)."
        )
    return da


def extend_aslr_by_polyfit(
    da: xr.DataArray,
    *,
    fit_window: FitWindow = FitWindow(),
    extend_end_year: int = 2025,
    degree: int = 1,
    center_time: bool = True,
) -> tuple[xr.DataArray, xr.Dataset]:
    da = _ensure_year_int_time(da)

    if fit_window.end_year not in da["time"].values:
        raise ValueError(
            f"fit_window.end_year={fit_window.end_year} not present in time coordinate"
        )
    if extend_end_year <= fit_window.end_year:
        raise ValueError("extend_end_year must be > fit_window.end_year")

    fit_da = da.sel(time=slice(fit_window.start_year, fit_window.end_year))
    if center_time:
        t0 = int(fit_window.start_year)
        fit_da = fit_da.assign_coords(t=("time", fit_da["time"].data - t0)).swap_dims(
            {"time": "t"}
        )
        coeffs = fit_da.polyfit(dim="t", deg=degree, skipna=True)
    else:
        t0 = 0
        coeffs = fit_da.polyfit(dim="time", deg=degree, skipna=True)

    future_years = np.arange(fit_window.end_year + 1, extend_end_year + 1)
    if center_time:
        future_t = future_years - t0
        future_x = xr.DataArray(future_t, dims="t", coords={"t": future_t})
        future_pred = xr.polyval(future_x, coeffs["polyfit_coefficients"])
        future_pred = (
            future_pred.assign_coords(time=("t", future_years))
            .swap_dims({"t": "time"})
            .drop_vars("t")
        )
    else:
        future_x = xr.DataArray(future_years, dims="time", coords={"time": future_years})
        future_pred = xr.polyval(future_x, coeffs["polyfit_coefficients"])

    past = da.sel(time=slice(None, fit_window.end_year))
    extended = xr.concat([past, future_pred], dim="time")
    extended.name = da.name
    extended.attrs.update(da.attrs)
    extended.attrs.update(
        {
            "extension_method": f"polyfit_degree_{degree}",
            "extension_fit_window": f"{fit_window.start_year}-{fit_window.end_year}",
            "extension_years": f"{fit_window.end_year + 1}-{extend_end_year}",
            "extension_time_centering": "start_year" if center_time else "none",
        }
    )
    return extended, coeffs


def backtest_polyfit_station_metrics(
    da: xr.DataArray,
    *,
    train_window: FitWindow,
    test_end_year: int,
    degree: int = 1,
) -> xr.Dataset:
    """
    Backtest a polynomial extrapolation and return station-wise error metrics.

    The error definition is: err = pred - obs (signed, in mm).

    Parameters
    ----------
    da:
        DataArray with dims including ``time`` and typically ``station``.
        May also include other dimensions (e.g., scenario/quantile); those are
        preserved in the returned metrics.
    train_window:
        Fit window for the polynomial.
    test_end_year:
        Last year of the contiguous test window, which starts at
        ``train_window.end_year + 1``.
    degree:
        Polynomial degree (1 = linear, 2 = quadratic, ...).
    """
    da = _ensure_year_int_time(da)
    if test_end_year <= train_window.end_year:
        raise ValueError("test_end_year must be > train_window.end_year")

    test_years = np.arange(train_window.end_year + 1, test_end_year + 1, dtype=int)
    pred_all, _ = extend_aslr_by_polyfit(
        da,
        fit_window=train_window,
        extend_end_year=int(test_years.max()),
        degree=degree,
    )
    pred = pred_all.sel(time=test_years)
    obs = da.sel(time=test_years)
    err = pred - obs

    return xr.Dataset(
        {
            "bias_mm": err.mean("time"),
            "mae_mm": np.abs(err).mean("time"),
            "rmse_mm": np.sqrt((err**2).mean("time")),
        },
        attrs={
            "error_definition": "pred_minus_obs",
            "train_window": f"{train_window.start_year}-{train_window.end_year}",
            "test_window": f"{int(test_years.min())}-{int(test_years.max())}",
            "degree": int(degree),
            "units": "mm",
        },
    )


def linear_fit_mean_prediction_sigma(
    da: xr.DataArray,
    *,
    fit_window: FitWindow,
    predict_years: np.ndarray,
    center_time: bool = True,
) -> xr.DataArray:
    """
    Standard deviation of the linear-fit mean prediction at future years.

    This estimates the regression uncertainty from residuals within the fit
    window, using the classic OLS variance of the mean response:

        Var[ŷ(x*)] = s^2 * (1/n + (x* - x̄)^2 / Sxx)

    where s^2 = SSE/(n-2), n is the count of non-NaN observations in the fit
    window, and Sxx = Σ (x - x̄)^2 over those valid observations.

    Notes
    -----
    - This is the uncertainty of the fitted mean (not including additional
      process/model drift uncertainty).
    - Returns NaN where n <= 2 or insufficient valid data exist.
    """
    da = _ensure_year_int_time(da)
    predict_years = np.asarray(predict_years, dtype=int)

    fit_da = da.sel(time=slice(fit_window.start_year, fit_window.end_year))
    if fit_da.sizes.get("time", 0) < 3:
        raise ValueError("Fit window must contain at least 3 years")

    t0 = int(fit_window.start_year) if center_time else 0
    fit_t = fit_da.assign_coords(t=("time", fit_da["time"].data - t0)).swap_dims(
        {"time": "t"}
    )

    coeffs = fit_t.polyfit(dim="t", deg=1, skipna=True)
    fitted = xr.polyval(fit_t["t"], coeffs["polyfit_coefficients"])

    valid = fit_t.notnull()
    n = valid.sum("t")
    resid = fit_t - fitted
    sse = (resid**2).where(valid).sum("t")

    x = fit_t["t"].broadcast_like(fit_t)
    xbar = x.where(valid).mean("t")
    sxx = ((x - xbar) ** 2).where(valid).sum("t")

    s2 = sse / (n - 2)
    template = fit_da.isel(time=0, drop=True)
    x_star = xr.DataArray(
        predict_years - t0, dims="time", coords={"time": predict_years}
    ).broadcast_like(template.expand_dims(time=predict_years))

    denom_ok = (n > 2) & (sxx > 0)
    var_mean = s2 * (1.0 / n + ((x_star - xbar) ** 2) / sxx)
    sigma = np.sqrt(var_mean).where(denom_ok)
    sigma.name = "linear_fit_mean_prediction_sigma"
    sigma.attrs.update(
        {
            "description": "1-sigma uncertainty of linear-fit mean prediction (OLS).",
            "units": da.attrs.get("units", "mm"),
            "fit_window": f"{fit_window.start_year}-{fit_window.end_year}",
            "time_centering": "start_year" if center_time else "none",
        }
    )
    return sigma


def linear_fit_prediction_interval_sigma(
    da: xr.DataArray,
    *,
    fit_window: FitWindow,
    predict_years: np.ndarray,
    center_time: bool = True,
) -> xr.DataArray:
    """
    Standard deviation of the linear-fit predictive distribution at future years.

    This returns a 1-sigma *prediction-interval* scale for a future realized
    observation, not just the fitted mean. Compared to
    :func:`linear_fit_mean_prediction_sigma`, this adds the residual variance:

        Var[y(x*) - ŷ(x*)] = s^2 * (1 + 1/n + (x* - x̄)^2 / Sxx)

    where s^2 = SSE/(n-2) from residuals in the fit window.
    """
    da = _ensure_year_int_time(da)
    predict_years = np.asarray(predict_years, dtype=int)

    fit_da = da.sel(time=slice(fit_window.start_year, fit_window.end_year))
    if fit_da.sizes.get("time", 0) < 3:
        raise ValueError("Fit window must contain at least 3 years")

    t0 = int(fit_window.start_year) if center_time else 0
    fit_t = fit_da.assign_coords(t=("time", fit_da["time"].data - t0)).swap_dims(
        {"time": "t"}
    )

    coeffs = fit_t.polyfit(dim="t", deg=1, skipna=True)
    fitted = xr.polyval(fit_t["t"], coeffs["polyfit_coefficients"])

    valid = fit_t.notnull()
    n = valid.sum("t")
    resid = fit_t - fitted
    sse = (resid**2).where(valid).sum("t")

    x = fit_t["t"].broadcast_like(fit_t)
    xbar = x.where(valid).mean("t")
    sxx = ((x - xbar) ** 2).where(valid).sum("t")

    s2 = sse / (n - 2)
    template = fit_da.isel(time=0, drop=True)
    x_star = xr.DataArray(
        predict_years - t0, dims="time", coords={"time": predict_years}
    ).broadcast_like(template.expand_dims(time=predict_years))

    denom_ok = (n > 2) & (sxx > 0)
    var_pred = s2 * (1.0 + 1.0 / n + ((x_star - xbar) ** 2) / sxx)
    sigma = np.sqrt(var_pred).where(denom_ok)
    sigma.name = "linear_fit_prediction_interval_sigma"
    sigma.attrs.update(
        {
            "description": "1-sigma predictive uncertainty for a future realized observation (OLS linear fit).",
            "units": da.attrs.get("units", "mm"),
            "fit_window": f"{fit_window.start_year}-{fit_window.end_year}",
            "time_centering": "start_year" if center_time else "none",
        }
    )
    return sigma


def _norm_ppf(p: float) -> float:
    """
    Approximate the standard normal inverse CDF (probit).

    Uses the Acklam approximation; avoids requiring SciPy.
    """
    if not (0.0 < p < 1.0):
        raise ValueError("p must be in (0, 1)")

    a = (
        -3.969683028665376e01,
        2.209460984245205e02,
        -2.759285104469687e02,
        1.383577518672690e02,
        -3.066479806614716e01,
        2.506628277459239e00,
    )
    b = (
        -5.447609879822406e01,
        1.615858368580409e02,
        -1.556989798598866e02,
        6.680131188771972e01,
        -1.328068155288572e01,
    )
    c = (
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e00,
        -2.549732539343734e00,
        4.374664141464968e00,
        2.938163982698783e00,
    )
    d = (
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e00,
        3.754408661907416e00,
    )

    plow = 0.02425
    phigh = 1.0 - plow

    if p < plow:
        q = sqrt(-2.0 * log(p))
        num = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
        den = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        return num / den
    if p > phigh:
        q = sqrt(-2.0 * log(1.0 - p))
        num = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
        den = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        return -(num / den)

    q = p - 0.5
    r = q * q
    num = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q
    den = (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    return num / den


def backtest_linear_prediction_interval(
    da: xr.DataArray,
    *,
    train_window: FitWindow,
    test_end_year: int,
    center_time: bool = True,
) -> xr.Dataset:
    """
    Backtest linear extrapolation with OLS prediction-interval uncertainty.

    Returns per-test-year predictions, predictive 1σ (prediction interval),
    errors, and normalized errors (z-scores).

    Error convention: err = pred - obs.
    """
    da = _ensure_year_int_time(da)
    if test_end_year <= train_window.end_year:
        raise ValueError("test_end_year must be > train_window.end_year")

    test_years = np.arange(train_window.end_year + 1, test_end_year + 1, dtype=int)
    pred_all, _ = extend_aslr_by_polyfit(
        da,
        fit_window=train_window,
        extend_end_year=int(test_years.max()),
        degree=1,
        center_time=bool(center_time),
    )
    pred = pred_all.sel(time=test_years).rename("pred")
    obs = da.sel(time=test_years).rename("obs")
    sigma = linear_fit_prediction_interval_sigma(
        da,
        fit_window=train_window,
        predict_years=test_years,
        center_time=bool(center_time),
    ).rename("sigma_pred")

    err = (pred - obs).rename("err")
    z = (err / sigma).where(np.isfinite(sigma) & (sigma > 0)).rename("z")

    lead = xr.DataArray(
        test_years - int(train_window.end_year),
        dims="time",
        coords={"time": test_years},
        name="lead",
    )
    for v in (pred, obs, sigma, err, z):
        v.coords["lead"] = ("time", lead.data)

    return xr.Dataset(
        {
            "pred": pred,
            "obs": obs,
            "sigma_pred": sigma,
            "err": err,
            "z": z,
            "abs_err": np.abs(err).rename("abs_err"),
            "abs_z": np.abs(z).rename("abs_z"),
        },
        attrs={
            "error_definition": "pred_minus_obs",
            "train_window": f"{train_window.start_year}-{train_window.end_year}",
            "test_window": f"{int(test_years.min())}-{int(test_years.max())}",
            "sigma_definition": "ols_prediction_interval_1sigma",
        },
    )


def summarize_backtest_z(
    z: xr.DataArray,
    *,
    reduce_dims: Iterable[str] | None = None,
    central_quantiles: tuple[float, float] = (0.17, 0.83),
) -> xr.Dataset:
    """
    Summarize z-score calibration overall and by lead.

    By default, reduces over ``station`` if present; otherwise reduces over all
    dims except ``time``.
    """
    if "time" not in z.dims:
        raise ValueError("Expected z to include a 'time' dimension")
    if "lead" not in z.coords:
        raise ValueError("Expected z to include a 'lead' coordinate along time")

    if reduce_dims is None:
        reduce_dims = ("station",) if "station" in z.dims else tuple(
            d for d in z.dims if d != "time"
        )
    else:
        reduce_dims = tuple(reduce_dims)

    abs_z = np.abs(z)
    z_finite = np.isfinite(z)
    abs_z_finite = abs_z.where(z_finite)

    qlo, qhi = central_quantiles
    if not (0.0 < qlo < 0.5 < qhi < 1.0):
        raise ValueError("central_quantiles must satisfy 0<qlo<0.5<qhi<1")
    z_hi = float(_norm_ppf(qhi))

    def _reduce_overall(da: xr.DataArray) -> xr.DataArray:
        return da.mean(
            dim=("time",) + tuple(d for d in reduce_dims if d in da.dims), skipna=True
        )

    def _reduce_by_lead(da: xr.DataArray) -> xr.DataArray:
        dims = tuple(d for d in reduce_dims if d in da.dims)
        out = da.groupby("lead").mean(dim=dims, skipna=True)
        if "time" in out.dims:
            out = out.mean("time", skipna=True)
        return out

    def _coverage_overall(threshold: float) -> xr.DataArray:
        ok = z_finite
        hit = ok & (abs_z <= float(threshold))
        num = hit.sum(dim=("time",) + tuple(d for d in reduce_dims if d in hit.dims))
        den = ok.sum(dim=("time",) + tuple(d for d in reduce_dims if d in ok.dims))
        return (num / den).where(den > 0)

    def _coverage_by_lead(threshold: float) -> xr.DataArray:
        ok = z_finite
        hit = ok & (abs_z <= float(threshold))
        dims = tuple(d for d in reduce_dims if d in hit.dims)
        num = hit.groupby("lead").sum(dim=dims)
        den = ok.groupby("lead").sum(dim=dims)
        if "time" in num.dims:
            num = num.sum("time")
        if "time" in den.dims:
            den = den.sum("time")
        return (num / den).where(den > 0)

    overall = xr.Dataset(
        {
            "frac_finite": _reduce_overall(z_finite.astype(float)).rename("frac_finite"),
            "coverage_1sigma": _coverage_overall(1.0).rename("coverage_1sigma"),
            "coverage_q17_q83": _coverage_overall(z_hi).rename("coverage_q17_q83"),
            "z_mean": z.mean(
                dim=("time",) + tuple(d for d in reduce_dims if d in z.dims), skipna=True
            ).rename("z_mean"),
            "z_std": z.std(
                dim=("time",) + tuple(d for d in reduce_dims if d in z.dims), skipna=True
            ).rename("z_std"),
            "abs_z_median": abs_z_finite.median(
                dim=("time",) + tuple(d for d in reduce_dims if d in abs_z_finite.dims)
            ).rename("abs_z_median"),
        },
        attrs={
            "coverage_1sigma_target": 0.6827,
            "coverage_q17_q83_target": float(qhi - qlo),
            "z_threshold_qhi": z_hi,
        },
    )

    by_lead = xr.Dataset(
        {
            "frac_finite_by_lead": _reduce_by_lead(z_finite.astype(float)).rename(
                "frac_finite_by_lead"
            ),
            "coverage_1sigma_by_lead": _coverage_by_lead(1.0).rename(
                "coverage_1sigma_by_lead"
            ),
            "coverage_q17_q83_by_lead": _coverage_by_lead(z_hi).rename(
                "coverage_q17_q83_by_lead"
            ),
            "z_mean_by_lead": _reduce_by_lead(z).rename("z_mean_by_lead"),
            "abs_z_median_by_lead": _reduce_by_lead(abs_z_finite).rename(
                "abs_z_median_by_lead"
            ),
        }
    )

    out = xr.merge([overall, by_lead])
    out.attrs.update(
        {
            "central_quantiles": f"{qlo},{qhi}",
            "z_threshold_qhi": z_hi,
            "reduced_over_dims": ",".join(reduce_dims),
        }
    )
    return out


def summarize_backtest_z_long(
    z: xr.DataArray,
    *,
    case_dim: str = "case",
    lead_coord: str = "lead",
    central_quantiles: tuple[float, float] = (0.17, 0.83),
) -> xr.Dataset:
    """
    Summarize z-score calibration for a "long" 1D sample dimension.

    Expects ``z`` to have a single dimension (``case_dim``) and a 1D lead
    coordinate (``lead_coord``) along that dimension.
    """
    if case_dim not in z.dims or len(z.dims) != 1:
        raise ValueError(f"Expected z to be 1D with dim {case_dim!r}")
    if lead_coord not in z.coords or z[lead_coord].dims != (case_dim,):
        raise ValueError(f"Expected a 1D {lead_coord!r} coordinate along {case_dim!r}")

    qlo, qhi = central_quantiles
    if not (0.0 < qlo < 0.5 < qhi < 1.0):
        raise ValueError("central_quantiles must satisfy 0<qlo<0.5<qhi<1")
    z_hi = float(_norm_ppf(qhi))

    ok = np.isfinite(z)
    abs_z = np.abs(z)

    def _coverage(threshold: float) -> xr.DataArray:
        hit = ok & (abs_z <= float(threshold))
        num = hit.sum(case_dim)
        den = ok.sum(case_dim)
        return (num / den).where(den > 0)

    def _coverage_by_lead(threshold: float) -> xr.DataArray:
        hit = ok & (abs_z <= float(threshold))
        num = hit.groupby(lead_coord).sum(case_dim)
        den = ok.groupby(lead_coord).sum(case_dim)
        return (num / den).where(den > 0)

    overall = xr.Dataset(
        {
            "frac_finite": (ok.sum(case_dim) / ok.count(case_dim)).rename("frac_finite"),
            "coverage_1sigma": _coverage(1.0).rename("coverage_1sigma"),
            "coverage_q17_q83": _coverage(z_hi).rename("coverage_q17_q83"),
            "z_mean": z.mean(case_dim, skipna=True).rename("z_mean"),
            "z_std": z.std(case_dim, skipna=True).rename("z_std"),
            "abs_z_median": abs_z.where(ok).median(case_dim).rename("abs_z_median"),
        },
        attrs={
            "coverage_1sigma_target": 0.6827,
            "coverage_q17_q83_target": float(qhi - qlo),
            "z_threshold_qhi": z_hi,
            "central_quantiles": f"{qlo},{qhi}",
        },
    )

    by_lead = xr.Dataset(
        {
            "coverage_1sigma_by_lead": _coverage_by_lead(1.0).rename(
                "coverage_1sigma_by_lead"
            ),
            "coverage_q17_q83_by_lead": _coverage_by_lead(z_hi).rename(
                "coverage_q17_q83_by_lead"
            ),
            "z_mean_by_lead": z.groupby(lead_coord).mean(case_dim, skipna=True).rename(
                "z_mean_by_lead"
            ),
            "z_std_by_lead": z.groupby(lead_coord).std(case_dim, skipna=True).rename(
                "z_std_by_lead"
            ),
            "abs_z_median_by_lead": abs_z.where(ok)
            .groupby(lead_coord)
            .median(case_dim)
            .rename("abs_z_median_by_lead"),
        }
    )

    out = xr.merge([overall, by_lead])
    return out


def rolling_origin_backtest_linear_prediction_interval(
    da: xr.DataArray,
    *,
    train_start_year: int = 2000,
    train_end_years: Iterable[int],
    max_test_end_year: int = 2018,
    center_time: bool = True,
) -> xr.Dataset:
    """
    Rolling-origin backtest for linear extrapolation with sigma_pred.

    For each ``train_end_year`` in ``train_end_years``, fits on
    ``[train_start_year, train_end_year]`` and tests on the contiguous future
    window ``[train_end_year+1, max_test_end_year]`` (if any).

    Returns a dataset with dims including ``train_end`` and ``time`` (test
    years). You can then use ``summarize_backtest_z`` on the stacked z-scores
    (or summarize per-train_end, per-lead).
    """
    da = _ensure_year_int_time(da)
    train_end_years = [int(y) for y in train_end_years]
    if not train_end_years:
        raise ValueError("train_end_years must be non-empty")
    max_test_end_year = int(max_test_end_year)

    diag_list: list[xr.Dataset] = []
    for train_end in train_end_years:
        if train_end < int(train_start_year) + 2:
            continue
        if train_end >= max_test_end_year:
            continue
        train_window = FitWindow(start_year=int(train_start_year), end_year=int(train_end))
        diag = backtest_linear_prediction_interval(
            da,
            train_window=train_window,
            test_end_year=max_test_end_year,
            center_time=bool(center_time),
        ).expand_dims(train_end=[train_end])
        diag_list.append(diag)

    if not diag_list:
        raise ValueError("No valid train_end_years produced any test years")

    out = xr.concat(diag_list, dim="train_end")
    out.attrs.update(
        {
            "train_start_year": int(train_start_year),
            "train_end_years": ",".join(str(y) for y in train_end_years),
            "max_test_end_year": int(max_test_end_year),
        }
    )
    return out


def extend_aslr_by_weighted_linear_fit(
    da: xr.DataArray,
    *,
    fit_window: FitWindow = FitWindow(),
    extend_end_year: int = 2025,
    tau_years: float = 5.0,
    center_time: bool = True,
) -> tuple[xr.DataArray, xr.Dataset]:
    """
    Extend ASLR using a *nonstationary* weighted linear fit.

    This performs a weighted least-squares linear regression over the fit window,
    with exponentially increasing weight toward the end of the window:

        w(t) ∝ exp(-(t_end - t) / tau_years)

    which emphasizes the more recent trend when extrapolating.

    Notes
    -----
    - This is still a linear extrapolation, but with time-varying weighting
      intended to reflect possible nonstationarity in the slope.
    - Missing values in the fit window are ignored station-by-station.
    """
    da = _ensure_year_int_time(da)
    if tau_years <= 0:
        raise ValueError("tau_years must be > 0")

    if fit_window.end_year not in da["time"].values:
        raise ValueError(
            f"fit_window.end_year={fit_window.end_year} not present in time coordinate"
        )
    if extend_end_year <= fit_window.end_year:
        raise ValueError("extend_end_year must be > fit_window.end_year")

    fit_da = da.sel(time=slice(fit_window.start_year, fit_window.end_year))
    t0 = int(fit_window.start_year) if center_time else 0

    fit_years = fit_da["time"].data.astype(int)
    t = xr.DataArray(
        fit_years - t0, dims="time", coords={"time": fit_years}, name="t"
    )

    weights = np.exp(-(fit_window.end_year - fit_years) / float(tau_years))
    w = xr.DataArray(
        weights, dims="time", coords={"time": fit_years}, name="w"
    ).broadcast_like(fit_da)

    valid = fit_da.notnull()
    n = valid.sum("time")

    wv = w.where(valid, 0.0)
    tv = t.broadcast_like(fit_da)
    yv = fit_da.fillna(0.0)

    s0 = wv.sum("time")
    s1 = (wv * tv).sum("time")
    s2 = (wv * tv * tv).sum("time")
    sy = (wv * yv).sum("time")
    sty = (wv * tv * yv).sum("time")

    denom = s0 * s2 - s1**2
    slope = (s0 * sty - s1 * sy) / denom
    intercept = (sy - slope * s1) / s0

    ok = (n >= 2) & (s0 > 0) & (denom != 0)
    slope = slope.where(ok)
    intercept = intercept.where(ok)

    future_years = np.arange(fit_window.end_year + 1, extend_end_year + 1, dtype=int)
    template = da.isel(time=0, drop=True)
    t_future = xr.DataArray(
        future_years - t0, dims="time", coords={"time": future_years}
    ).broadcast_like(template.expand_dims(time=future_years))

    future_pred = (intercept + slope * t_future).assign_coords(time=future_years)

    past = da.sel(time=slice(None, fit_window.end_year))
    extended = xr.concat([past, future_pred], dim="time")
    extended.name = da.name
    extended.attrs.update(da.attrs)
    extended.attrs.update(
        {
            "extension_method": "weighted_linear_fit",
            "extension_fit_window": f"{fit_window.start_year}-{fit_window.end_year}",
            "extension_years": f"{fit_window.end_year + 1}-{extend_end_year}",
            "extension_time_centering": "start_year" if center_time else "none",
            "extension_weighting": "exp_increasing_to_end",
            "extension_tau_years": float(tau_years),
        }
    )

    coeffs = xr.Dataset(
        {
            "weighted_linear_intercept_mm": intercept,
            "weighted_linear_slope_mm_per_yr": slope,
        },
        attrs={
            "fit_window": f"{fit_window.start_year}-{fit_window.end_year}",
            "time_centering": "start_year" if center_time else "none",
            "weighting": "exp_increasing_to_end",
            "tau_years": float(tau_years),
            "units": da.attrs.get("units", "mm"),
        },
    )
    return extended, coeffs


def backtest_weighted_linear_station_metrics(
    da: xr.DataArray,
    *,
    train_window: FitWindow,
    test_end_year: int,
    tau_years: float = 5.0,
) -> xr.Dataset:
    """
    Backtest the weighted-linear (nonstationary) extension and return station-wise metrics.

    Error definition: err = pred - obs (signed, in mm).
    """
    da = _ensure_year_int_time(da)
    if test_end_year <= train_window.end_year:
        raise ValueError("test_end_year must be > train_window.end_year")

    test_years = np.arange(train_window.end_year + 1, test_end_year + 1, dtype=int)
    pred_all, _ = extend_aslr_by_weighted_linear_fit(
        da,
        fit_window=train_window,
        extend_end_year=int(test_years.max()),
        tau_years=float(tau_years),
    )
    pred = pred_all.sel(time=test_years)
    obs = da.sel(time=test_years)
    err = pred - obs

    return xr.Dataset(
        {
            "bias_mm": err.mean("time"),
            "mae_mm": np.abs(err).mean("time"),
            "rmse_mm": np.sqrt((err**2).mean("time")),
        },
        attrs={
            "error_definition": "pred_minus_obs",
            "train_window": f"{train_window.start_year}-{train_window.end_year}",
            "test_window": f"{int(test_years.min())}-{int(test_years.max())}",
            "method": "weighted_linear_fit",
            "tau_years": float(tau_years),
            "units": "mm",
        },
    )


def gpr_predict_1d(
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_pred: np.ndarray,
    *,
    kernel,
    alpha: float = 1e-6,
    normalize_y: bool = True,
    n_restarts_optimizer: int = 0,
    random_state: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Fit a Gaussian Process Regression model and predict mean + 1-sigma uncertainty.

    Parameters
    ----------
    x_train, y_train:
        1D training arrays. Any NaNs in y_train are removed (and x_train aligned).
    x_pred:
        1D array of x values where predictions are desired.
    kernel:
        A scikit-learn GP kernel instance.
    alpha:
        Added to the diagonal of the kernel matrix for numerical stability.
    """
    try:
        from sklearn.gaussian_process import GaussianProcessRegressor
    except Exception as exc:  # pragma: no cover
        raise ImportError(
            "scikit-learn is required for GPR; install sklearn to use gpr_predict_1d"
        ) from exc

    x_train = np.asarray(x_train, dtype=float).reshape(-1)
    y_train = np.asarray(y_train, dtype=float).reshape(-1)
    x_pred = np.asarray(x_pred, dtype=float).reshape(-1)

    ok = np.isfinite(y_train) & np.isfinite(x_train)
    x_train = x_train[ok]
    y_train = y_train[ok]
    if x_train.size < 3:
        mean = np.full_like(x_pred, np.nan, dtype=float)
        sigma = np.full_like(x_pred, np.nan, dtype=float)
        return mean, sigma

    gpr = GaussianProcessRegressor(
        kernel=kernel,
        alpha=float(alpha),
        normalize_y=bool(normalize_y),
        n_restarts_optimizer=int(n_restarts_optimizer),
        random_state=int(random_state),
    )
    gpr.fit(x_train.reshape(-1, 1), y_train)
    mean, sigma = gpr.predict(x_pred.reshape(-1, 1), return_std=True)
    return mean.astype(float), sigma.astype(float)


def gpr_kernel_library():
    """
    Return a small, named library of 1D GPR kernels suitable for time-series extension.

    Kernels are designed to be reasonably interpretable and stable:
    - include a linear trend component when appropriate
    - include a smooth residual component (RBF/Matern/RationalQuadratic)
    - include a white-noise term
    """
    try:
        from sklearn.gaussian_process.kernels import (
            ConstantKernel,
            DotProduct,
            Matern,
            RBF,
            RationalQuadratic,
            WhiteKernel,
        )
    except Exception as exc:  # pragma: no cover
        raise ImportError(
            "scikit-learn is required for GPR kernels; install sklearn to use gpr kernels"
        ) from exc

    return {
        "trend+rbf": ConstantKernel(1.0, (1e-3, 1e3))
        * (DotProduct(sigma_0=1.0) + RBF(length_scale=5.0, length_scale_bounds=(1.0, 50.0)))
        + WhiteKernel(noise_level=1.0, noise_level_bounds=(1e-3, 1e2)),
        "matern32": ConstantKernel(1.0, (1e-3, 1e3))
        * Matern(length_scale=5.0, length_scale_bounds=(1.0, 50.0), nu=1.5)
        + WhiteKernel(noise_level=1.0, noise_level_bounds=(1e-3, 1e2)),
        "ratquad": ConstantKernel(1.0, (1e-3, 1e3))
        * RationalQuadratic(length_scale=5.0, alpha=1.0)
        + WhiteKernel(noise_level=1.0, noise_level_bounds=(1e-3, 1e2)),
    }


def backtest_gpr_station_metrics(
    da: xr.DataArray,
    *,
    train_window: FitWindow,
    test_end_year: int,
    kernel,
    alpha: float = 1e-6,
    normalize_y: bool = True,
    n_restarts_optimizer: int = 0,
    random_state: int = 0,
) -> xr.Dataset:
    """
    Backtest GPR and return station-wise error metrics (and median predictive sigma).

    Error definition: err = pred - obs (signed, in mm).
    """
    da = _ensure_year_int_time(da)
    if test_end_year <= train_window.end_year:
        raise ValueError("test_end_year must be > train_window.end_year")

    train_years = np.arange(train_window.start_year, train_window.end_year + 1, dtype=int)
    test_years = np.arange(train_window.end_year + 1, test_end_year + 1, dtype=int)

    x_train = (train_years - train_window.start_year).astype(float)
    x_test = (test_years - train_window.start_year).astype(float)

    stations = da["station"].values.astype(int)
    bias = np.full(stations.shape, np.nan, dtype=float)
    mae = np.full(stations.shape, np.nan, dtype=float)
    rmse = np.full(stations.shape, np.nan, dtype=float)
    sigma_med = np.full(stations.shape, np.nan, dtype=float)

    for i, si in enumerate(stations):
        y_train = da.sel(station=int(si), time=train_years).values
        y_test = da.sel(station=int(si), time=test_years).values
        mean, sigma = gpr_predict_1d(
            x_train,
            y_train,
            x_test,
            kernel=kernel,
            alpha=alpha,
            normalize_y=normalize_y,
            n_restarts_optimizer=n_restarts_optimizer,
            random_state=random_state,
        )
        err = mean - y_test
        if np.isfinite(err).any():
            bias[i] = float(np.nanmean(err))
            mae[i] = float(np.nanmean(np.abs(err)))
            rmse[i] = float(np.sqrt(np.nanmean(err**2)))
            sigma_med[i] = float(np.nanmedian(sigma))

    return xr.Dataset(
        {
            "bias_mm": xr.DataArray(bias, dims="station", coords={"station": stations}),
            "mae_mm": xr.DataArray(mae, dims="station", coords={"station": stations}),
            "rmse_mm": xr.DataArray(rmse, dims="station", coords={"station": stations}),
            "pred_sigma_median_mm": xr.DataArray(
                sigma_med, dims="station", coords={"station": stations}
            ),
        },
        attrs={
            "error_definition": "pred_minus_obs",
            "train_window": f"{train_window.start_year}-{train_window.end_year}",
            "test_window": f"{int(test_years.min())}-{int(test_years.max())}",
            "method": "gpr",
            "alpha": float(alpha),
            "normalize_y": bool(normalize_y),
            "n_restarts_optimizer": int(n_restarts_optimizer),
            "random_state": int(random_state),
            "units": "mm",
        },
    )


def select_stations(
    da: xr.DataArray, station_indices: Iterable[int] | None = None
) -> xr.DataArray:
    if station_indices is None:
        return da
    return da.isel(station=list(station_indices))
