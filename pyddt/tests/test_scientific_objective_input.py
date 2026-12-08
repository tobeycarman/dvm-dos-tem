"""Scientific-objective coverage for equilibrium climate-driver ingestion.

The test compares equilibrium ``DRIVINGTAIR`` with an independently
resampled version of the pinned bundle's first 30 years of monthly ``tair``.
Set ``DVMDOSTEM_OBJECTIVE_PLOTS_DIR`` to write diagnostic plots without
changing the pass/fail behavior.
"""

import json
import os
import pathlib
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import netCDF4 as nc
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from pyddt.util import outspec
import pyddt.util.runmask
import pyddt.util.setup_working_directory as swd
from pyddt.util.test_data import ensure_bundle


REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
BUNDLE_LOCK = REPO_ROOT / "testing-data" / "bundle-lock.json"
PIXEL_X = 1
PIXEL_Y = 1
BASELINE_YEARS = 30
PLOT_YEARS = 5


class ObjectiveMismatch(AssertionError):
  """Raised only when model output disagrees with the scientific oracle."""


def _monthly_to_daily(monthly_values):
  """Resample 12 monthly values to one 365-day climatology."""
  monthly_values = np.asarray(monthly_values, dtype=float)
  if monthly_values.shape != (12,):
    raise ValueError("monthly_values must contain exactly 12 values")

  monthly_time = pd.date_range("2001-01-01", periods=13, freq="MS")
  monthly_data = xr.DataArray(
      np.concatenate((monthly_values, [monthly_values[0]])),
      coords={"time": monthly_time},
      dims="time",
  )
  daily_time = pd.date_range("2001-01-01", periods=365, freq="D")
  return monthly_data.interp(time=daily_time).values


def _historic_climate_file(input_directory):
  matches = sorted(input_directory.glob("*historic*climate*.nc"))
  if len(matches) != 1:
    raise AssertionError(
        "Expected exactly one historic climate file, found: {}".format(matches)
    )
  return matches[0]


def _configure_daily_driving_tair(run_directory):
  """Enable only daily DRIVINGTAIR in the copied output specification."""
  output_spec = run_directory / "config" / "output_spec.csv"
  rows = outspec.csv_file_to_data_dict_list(output_spec)
  outspec.all_vars_off(rows)

  found = False
  for row in rows:
    if row["Name"] == "DRIVINGTAIR":
      row["Daily"] = "d"
      found = True

  if not found:
    raise AssertionError("DRIVINGTAIR is missing from the output specification")

  outspec.write_data_to_csv(rows, output_spec)


def _setup_run(tmp_path, bundle_input_directory):
  run_directory = tmp_path / "equilibrium-driving-tair"
  swd.cmdline_run(
      swd.cmdline_parse([
          "--force",
          "--input-data-path",
          str(bundle_input_directory),
          str(run_directory),
      ])
  )
  pyddt.util.runmask.cmdline_run(
      pyddt.util.runmask.cmdline_parse([
          "--reset",
          "--yx",
          str(PIXEL_Y),
          str(PIXEL_X),
          str(run_directory / "run-mask.nc"),
      ])
  )
  _configure_daily_driving_tair(run_directory)
  return run_directory


def _run_equilibrium(run_directory):
  config_file = run_directory / "config" / "config.js"
  with config_file.open(encoding="utf-8") as handle:
    config = json.load(handle)
  config["IO"]["output_dir"] = str(run_directory / "output")
  config["IO"]["output_nc_eq"] = 1
  with config_file.open("w", encoding="utf-8") as handle:
    json.dump(config, handle, indent=2)

  result = subprocess.run(
      [
          "dvmdostem",
          "-f",
          str(config_file),
          "-l",
          "monitor",
          "-p",
          "20",
          "-e",
          "100",
          "-s",
          "0",
          "-t",
          "0",
          "-n",
          "0",
      ],
      cwd=str(run_directory),
      text=True,
      capture_output=True,
  )
  assert result.returncode == 0, result.stdout + result.stderr
  return run_directory / "output" / "DRIVINGTAIR_daily_eq.nc"


def _write_diagnostic_plot(input_values, actual_values, expected_values, path):
  monthly_values = input_values.reshape(-1, 12)
  monthly_climatology = monthly_values.mean(axis=0)
  repeated_climatology = np.tile(monthly_climatology, monthly_values.shape[0])
  output_days = np.arange(actual_values.size)

  figure, axes = plt.subplots(
      4,
      1,
      figsize=(13, 13),
      constrained_layout=True,
      gridspec_kw={"height_ratios": [1, 1, 2, 1]},
  )
  figure.suptitle(
      "Pixel (x={}, y={}): input tair vs equilibrium DRIVINGTAIR".format(
          PIXEL_X, PIXEL_Y
      )
  )

  axes[0].plot(
      input_values,
      color="0.7",
      label="Input tair (first 30 years)",
  )
  axes[0].plot(
      repeated_climatology,
      color="tab:blue",
      linewidth=1.0,
      label="30-year monthly climatology (repeated)",
  )
  axes[0].set(
      title="Monthly input and repeated first-30-year climatology",
      xlabel="Input month index",
      ylabel="Temperature (degree C)",
  )
  axes[0].legend()

  month_numbers = np.arange(12)
  for year_values in monthly_values:
    axes[1].plot(
        month_numbers,
        year_values,
        color="0.7",
        linewidth=0.8,
        alpha=0.7,
    )
  axes[1].plot(
      month_numbers,
      monthly_climatology,
      "o-",
      color="tab:blue",
      markersize=3,
      label="30-year monthly climatology",
  )
  axes[1].set(
      title="Input tair by month of year",
      xlabel="Month",
      ylabel="Temperature (degree C)",
      xticks=month_numbers,
      xticklabels=[
          "Jan", "Feb", "Mar", "Apr", "May", "Jun",
          "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
      ],
  )
  axes[1].legend()

  axes[2].plot(
      output_days,
      actual_values,
      color="tab:orange",
      linewidth=1.5,
      label="DRIVINGTAIR",
  )
  axes[2].plot(
      output_days,
      expected_values,
      color="tab:green",
      linewidth=0.8,
      linestyle="--",
      label="Independent daily interpolation",
  )
  axes[2].set(
      title="Daily equilibrium output compared with monthly climatology",
      xlabel="Output day index",
      ylabel="Temperature (degree C)",
  )
  axes[2].set_xlim(0, 365 * PLOT_YEARS)
  axes[2].legend()

  difference = actual_values - expected_values
  axes[3].plot(
      output_days,
      difference,
      color="tab:red",
      linewidth=0.8,
      label="DRIVINGTAIR - expected",
  )
  axes[3].axhline(0.0, color="black", linewidth=0.7)
  axes[3].set(
      title="Output minus expected daily series",
      xlabel="Output day index",
      ylabel="Difference (degree C)",
  )
  axes[3].set_xlim(0, 365 * PLOT_YEARS)
  axes[3].legend()
  figure.savefig(path)
  plt.close(figure)


@pytest.fixture(scope="session")
def bundle_input_directory():
  """Fetch the locked bundle and return its model-input directory."""
  bundle_directory = ensure_bundle(BUNDLE_LOCK)
  input_directory = bundle_directory / "data" / "apex_2km_buffer"
  assert input_directory.is_dir()
  return input_directory


@pytest.mark.xfail(
    strict=True,
    raises=ObjectiveMismatch,
    reason="Known Climate::monthly2daily interpolation defect",
)
def test_equilibrium_driving_tair_matches_monthly_input(
    bundle_input_directory, tmp_path
):
  """Equilibrium daily air temperature follows the 30-year input climatology."""
  input_file = _historic_climate_file(bundle_input_directory)
  with xr.open_dataset(input_file) as dataset:
    input_values = dataset["tair"].isel(x=PIXEL_X, y=PIXEL_Y).values

  expected_monthly = input_values[: BASELINE_YEARS * 12].reshape(
      BASELINE_YEARS, 12
  ).mean(axis=0)
  expected_daily = _monthly_to_daily(expected_monthly)
  output_file = _run_equilibrium(_setup_run(tmp_path, bundle_input_directory))

  assert output_file.exists()
  with nc.Dataset(output_file) as dataset:
    actual_values = np.asarray(
        dataset.variables["DRIVINGTAIR"][:, PIXEL_Y, PIXEL_X]
    )

  expected_values = np.resize(expected_daily, actual_values.size)
  plot_directory = os.environ.get("DVMDOSTEM_OBJECTIVE_PLOTS_DIR")
  if plot_directory:
    plot_path = pathlib.Path(plot_directory)
    plot_path.mkdir(parents=True, exist_ok=True)
    _write_diagnostic_plot(
        input_values[: BASELINE_YEARS * 12],
        actual_values,
        expected_values,
        plot_path / "equilibrium-driving-tair.png",
    )

  if not np.allclose(actual_values, expected_values, rtol=1e-6, atol=1e-6):
    difference = np.abs(actual_values - expected_values)
    raise ObjectiveMismatch(
        "DRIVINGTAIR differs from the independently resampled input; "
        "maximum absolute difference is {:.6g}".format(np.nanmax(difference))
    )
