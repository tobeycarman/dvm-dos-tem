"""Scientific-objective coverage for equilibrium and spinup climate ingestion.

The tests compare daily ``DRIVINGTAIR`` with independently resampled input
climate and verify the spinup recycling cycle. Set
``DVMDOSTEM_OBJECTIVE_PLOTS_DIR`` to write diagnostic plots without changing
the pass/fail behavior.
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
  """Resample one 12-month series to 365 daily values.

  The independent oracle uses monthly timestamps at the start of each month,
  adds the following January to close the annual cycle, and linearly
  interpolates onto the 365 daily timestamps. This deliberately does not call
  the model's ``Climate::monthly2daily`` implementation.
  """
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


def _monthly_years_to_daily(monthly_values):
  """Resample consecutive monthly years to consecutive daily years.

  For example, two years of monthly values have this shape and flow:

  ``(24,) -> reshape(-1, 12) -> (2, 12)``

  Each row is independently converted from ``(12,)`` to ``(365,)`` by
  ``_monthly_to_daily``. Concatenating the two rows then produces
  ``(365,) + (365,) -> (730,)``. No monthly climatology or averaging occurs.
  """
  return np.concatenate([
      _monthly_to_daily(year_values)
      for year_values in np.asarray(monthly_values).reshape(-1, 12)
  ])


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


def _run_stage(
    run_directory, output_directory, arguments, output_flag, restart_from=""
):
  config_file = run_directory / "config" / "config.js"
  with config_file.open(encoding="utf-8") as handle:
    config = json.load(handle)
  config["IO"]["output_dir"] = str(output_directory)
  config["IO"]["restart_from"] = str(restart_from)
  config["IO"][output_flag] = 1
  with config_file.open("w", encoding="utf-8") as handle:
    json.dump(config, handle, indent=2)

  result = subprocess.run(
      [
          "dvmdostem",
          "-f",
          str(config_file),
          "-l",
          "monitor",
      ] + arguments,
      cwd=str(run_directory),
      text=True,
      capture_output=True,
  )
  assert result.returncode == 0, result.stdout + result.stderr
  return pathlib.Path(output_directory)


def _run_equilibrium(run_directory):
  return _run_stage(
      run_directory,
      run_directory / "output",
      ["-p", "20", "-e", "100", "-s", "0", "-t", "0", "-n", "0"],
      "output_nc_eq",
  ) / "DRIVINGTAIR_daily_eq.nc"


def _run_spinup(run_directory):
  equilibrium_output = _run_stage(
      run_directory,
      run_directory / "spinup-equilibrium",
      ["-p", "1", "-e", "1", "-s", "0", "-t", "0", "-n", "0"],
      "output_nc_eq",
  )
  return _run_stage(
      run_directory,
      run_directory / "output_spinup",
      ["-p", "0", "-e", "0", "-s", "70", "-t", "0", "-n", "0"],
      "output_nc_sp",
      restart_from=equilibrium_output / "restart-eq.nc",
  ) / "DRIVINGTAIR_daily_sp.nc"


def _write_diagnostic_plot(
    input_values,
    actual_values,
    expected_values,
    path,
    stage="equilibrium",
    plot_years=PLOT_YEARS,
    cycle_boundary_years=None,
    use_climatology=True,
    show_monthly_markers=False,
):
  monthly_values = input_values.reshape(-1, 12)
  output_days = np.arange(actual_values.size)
  if use_climatology:
    monthly_climatology = monthly_values.mean(axis=0)
    repeated_climatology = np.tile(
        monthly_climatology, monthly_values.shape[0]
    )

  figure, axes = plt.subplots(
      4,
      1,
      figsize=(13, 13),
      constrained_layout=True,
      gridspec_kw={"height_ratios": [1, 1, 2, 1]},
  )
  figure.suptitle(
      "Pixel (x={}, y={}): input tair vs {} DRIVINGTAIR".format(
          PIXEL_X, PIXEL_Y, stage
      )
  )

  axes[0].plot(
      input_values,
      color="0.7",
      label="Input tair (first 30 years)",
  )
  if use_climatology:
    axes[0].plot(
        repeated_climatology,
        color="tab:blue",
        linewidth=1.0,
        label="30-year monthly climatology (repeated)",
    )
  axes[0].set(
      title=(
          "Monthly input and repeated first-30-year climatology"
          if use_climatology
          else "Monthly input used for spinup recycling"
      ),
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
  if use_climatology:
    axes[1].plot(
        month_numbers,
        monthly_climatology,
        "o-",
        color="tab:blue",
        markersize=3,
        label="30-year monthly climatology",
    )
  axes[1].set(
      title=(
          "Input tair by month of year"
          if use_climatology
          else "Input tair by month and year (no climatology)"
      ),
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
  if show_monthly_markers:
    month_lengths = np.array(
        [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    )
    month_starts = np.concatenate([
        np.cumsum(np.r_[0, month_lengths[:-1]]) + year * 365
        for year in range(plot_years)
    ])
    marker_count = min(month_starts.size, input_values.size)
    axes[2].plot(
        month_starts[:marker_count],
        input_values[:marker_count],
        "o",
        color="black",
        markersize=3,
        label="Original monthly tair",
    )
  axes[2].set(
      title="Daily {} output compared with input-derived expectation".format(
          stage
      ),
      xlabel="Output day index",
      ylabel="Temperature (degree C)",
  )
  axes[2].set_xlim(0, 365 * plot_years)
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
  axes[3].set_xlim(0, 365 * plot_years)
  axes[3].legend()
  if cycle_boundary_years is not None:
    boundary_day = 365 * cycle_boundary_years
    for axis in axes[2:]:
      axis.axvline(
          boundary_day,
          color="black",
          linestyle=":",
          linewidth=0.8,
          label="30-year recycle boundary",
      )
      axis.legend()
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


@pytest.mark.xfail(
    strict=True,
    raises=ObjectiveMismatch,
    reason="Known Climate::monthly2daily interpolation defect",
)
def test_spinup_driving_tair_recycles_first_30_input_years(
    bundle_input_directory, tmp_path
):
  """Spinup repeats the first 30 input climate years."""
  input_file = _historic_climate_file(bundle_input_directory)
  with xr.open_dataset(input_file) as dataset:
    input_values = dataset["tair"].isel(x=PIXEL_X, y=PIXEL_Y).values

  first_30_years = input_values[: BASELINE_YEARS * 12]
  expected_values = _monthly_years_to_daily(first_30_years)
  output_file = _run_spinup(_setup_run(tmp_path, bundle_input_directory))

  assert output_file.exists()
  with nc.Dataset(output_file) as dataset:
    actual_values = np.asarray(
        dataset.variables["DRIVINGTAIR"][:, PIXEL_Y, PIXEL_X]
    )

  cycle_days = BASELINE_YEARS * 365
  assert actual_values.size >= 2 * cycle_days
  assert np.allclose(
      actual_values[:cycle_days],
      actual_values[cycle_days:2 * cycle_days],
      rtol=1e-6,
      atol=1e-6,
  )

  expected_output = np.resize(expected_values, actual_values.size)
  plot_directory = os.environ.get("DVMDOSTEM_OBJECTIVE_PLOTS_DIR")
  if plot_directory:
    plot_path = pathlib.Path(plot_directory)
    plot_path.mkdir(parents=True, exist_ok=True)
    _write_diagnostic_plot(
        first_30_years,
        actual_values,
        expected_output,
        plot_path / "spinup-driving-tair.png",
        stage="spinup",
        plot_years=BASELINE_YEARS * 2,
        cycle_boundary_years=BASELINE_YEARS,
        use_climatology=False,
    )
    _write_diagnostic_plot(
        first_30_years,
        actual_values,
        expected_output,
        plot_path / "spinup-driving-tair-zoom.png",
        stage="spinup",
        plot_years=PLOT_YEARS,
        use_climatology=False,
        show_monthly_markers=True,
    )

  if not np.allclose(actual_values, expected_output, rtol=1e-6, atol=1e-6):
    difference = np.abs(actual_values - expected_output)
    raise ObjectiveMismatch(
        "Spinup DRIVINGTAIR differs from the independently resampled "
        "first-30-year input cycle; maximum absolute difference is {:.6g}"
        .format(np.nanmax(difference))
    )
