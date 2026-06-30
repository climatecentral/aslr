"""
Gaussian Process Regression (GPR) helpers for ASLR extension exploration.

These functions are used by demo/exploration notebooks (02, 02b, 03) and
are not part of the production extension pipeline.  They are separated from
:mod:`aslr_extension` to keep the core module free of scikit-learn
dependencies.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from aslr_extension import FitWindow, _ensure_year_int_time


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
