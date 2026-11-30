"""Build hourly-lapse-rate forcing and run the three Figure 4 soil simulations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
import pandas as pd
import xarray as xr


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MET = Path("/hdd/snow_hydrology/met_station")
HRRR = MET.parent / "hrrrak/icefield_domain/netcdf"
ARCHIVE = Path("/home/cassie/python/models/run_snowpack/sites")
SNOWPACK = Path("/home/cassie/programs/snowpack/usr/bin/snowpack")
SPAN = "WY2020-WY2025"
BASE_RATE = 6.0
STATIONS = {
    "heen": ("snotel/heenlatinee/heen_met_2018_2022_cleaned_v1.nc",
             "2019-10-01 05:00", "2022-09-30 05:00"),
    "ppsa": ("ppsa2/pppsa_met_station_data_synoptic_2026-03-20",
             "2019-10-01 05:00", "2025-09-30 05:00"),
    "tram": ("tram/tram_met_station_data_synoptic_2026-03-20",
             "2022-10-01 05:00", "2025-09-30 05:00"),
}


def read_smet(path):
    with path.open() as source:
        lines = []
        for line in source:
            lines.append(line)
            if line.strip() == "[DATA]":
                break
        else:
            raise ValueError(f"Missing [DATA] in {path}")
        header = dict(tuple(part.strip() for part in line.split("=", 1))
                      for line in lines if "=" in line)
        data = pd.read_csv(source, sep=r"\s+", names=header["fields"].split(),
                           index_col="timestamp", parse_dates=["timestamp"],
                           na_values=float(header["nodata"]))
    return lines, header, data


def airport_temperature(path):
    with path.open() as stream:
        for line in stream:
            if line.startswith("# ELEVATION [ft]:"):
                elevation = float(line.split(":")[1]) * 0.3048
                break
        else:
            raise ValueError(f"Missing airport elevation in {path}")
    data = pd.read_csv(path, comment="#", dtype="string",
                       usecols=["Date_Time", "air_temp_set_1"])
    time = pd.to_datetime(data["Date_Time"], utc=True, errors="coerce").dt.tz_localize(None)
    temp = pd.to_numeric(data["air_temp_set_1"], errors="coerce").astype(float)
    return elevation, temp.groupby(time).mean().dropna().sort_index()


def temperature(path, units):
    with xr.open_dataset(path) as ds:
        if ds.temp.attrs["units"] != units:
            raise ValueError(f"Unexpected temperature units in {path}")
        series = ds.temp.to_series()
    return series.groupby(level=0).mean().sort_index()


def prepare(site, airport_m, airport_c):
    baseline = f"hrrrak_lapserate_{site}_{SPAN}"
    candidate = f"hrrrak_lapserate_hourly_{site}_{SPAN}"
    input_dir = ARCHIVE / site / "input" / f"hrrrak_lapserate_{SPAN}"
    template = ARCHIVE / site / "output" / f"{baseline}_soil.ini"
    profile = input_dir / f"{baseline}_soil.sno"
    base_path = REPO / "modeling/sites" / site / "input" / input_dir.name / f"{baseline}.smet"
    if base_path.read_bytes() != (input_dir / base_path.name).read_bytes():
        raise ValueError(f"Archived and repository baseline forcing differ for {site}")
    lines, header, forcing = read_smet(base_path)
    hours = forcing.index
    if not hours.equals(pd.date_range(hours[0], hours[-1], freq="h", name=hours.name)):
        raise ValueError(f"Irregular forcing hours for {site}")
    site_m = float(header["altitude"])
    grid_m = float(header["hrrr_elevation"].split()[0])
    dz_km = (site_m - grid_m) / 1000
    station_file, start, end = STATIONS[site]
    met_c = temperature(MET / station_file, "K" if site == "heen" else "C").loc[start:end]
    if site == "heen":
        met_c -= 273.15
    if site == "tram":
        met_c = met_c.where(met_c >= 258 - 273.15)
    paired_airport = airport_c.reindex(hours, method="nearest", tolerance=pd.Timedelta("15min"))
    observed_rate = (paired_airport - met_c.reindex(hours)) / ((site_m - airport_m) / 1000)
    rate_used = observed_rate.fillna(BASE_RATE)
    raw = temperature(HRRR / f"hrrrak_f567_{SPAN}_utm_site_{site}.nc", "K").reindex(hours)
    # Archived constant-case temperatures are rounded to hundredths of a kelvin.
    if not raw.isna().equals(forcing.TA.isna()) or (raw - BASE_RATE * dz_km - forcing.TA).abs().max() > 0.006:
        raise ValueError(f"Raw HRRR-AK temperatures do not reproduce the {site} baseline")
    corrected = (raw - rate_used * dz_km).round(2).where(observed_rate.notna(), forcing.TA)
    if observed_rate.count() == 0:
        raise ValueError(f"No hourly lapse-rate estimates for {site}")

    case = HERE / "runs" / site
    case.mkdir(parents=True, exist_ok=True)
    (case / "output").mkdir(exist_ok=True)
    shutil.copyfile(profile, case / profile.name)
    header_updates = {
        "station_id": candidate,
        "station_name": f"HRRR-AK {site.upper()} Point Forcing with Hourly Lapse Rate",
        "source": "HRRR-AK point extraction; TA corrected using paired PAJN and site temperatures",
        "lapse_rate": "hourly station pair; 6.0 K/km when unavailable",
    }
    with (case / f"{candidate}.smet").open("w") as target, base_path.open() as source:
        for line in lines:
            next(source)
            key = line.partition("=")[0].strip()
            if key in header_updates:
                target.write(f"{key:<17}= {header_updates[key]}\n")
            elif key != "ta_correction":
                target.write(line)
        for line, temp in zip(source, corrected.fillna(float(header["nodata"])), strict=True):
            timestamp, _, remaining = line.split(maxsplit=2)
            target.write(f"{timestamp} {temp:8.2f} {remaining}")

    pd.DataFrame({
        "observed_rate_c_per_km": observed_rate,
        "applied_rate_c_per_km": rate_used,
        "temperature_change_c": corrected - forcing.TA,
    }).to_csv(case / "hourly_rates.csv", float_format="%.5f")

    text = template.read_text()
    text = text.replace(f"../input/{input_dir.name}", ".")
    text = text.replace("METEOPATH = ../output", "METEOPATH = output")
    text = text.replace(f"STATION1 = {baseline}.smet", f"STATION1 = {candidate}.smet")
    text = re.sub(r"(?im)^PROF_WRITE\s*=.*$", "PROF_WRITE = false", text)
    config = case / "io.ini"
    config.write_text(text)
    print(f"{site.upper()}: {observed_rate.count():,}/{len(hours):,} hourly rates; "
          f"largest |TA change| {(corrected - forcing.TA).abs().max():.2f} °C", flush=True)
    return config, candidate, hours


def run(executable, config, candidate, hours):
    start = hours[1].isoformat(timespec="minutes")
    end = hours[-1].isoformat(timespec="minutes")
    log = config.parent / "run.log"
    with log.open("w") as stream:
        process = subprocess.run(
            [str(executable), "-c", config.name, "-b", start, "-e", end],
            cwd=config.parent, stdout=stream, stderr=subprocess.STDOUT,
        )
    if process.returncode:
        raise RuntimeError(f"{candidate} exited with {process.returncode}. See {log}")
    output = config.parent / "output" / f"{candidate}_soil.smet"
    _, _, result = read_smet(output)
    if not result.index.equals(hours[1:]) or not np.isfinite(result.HS_mod).all():
        raise ValueError(f"Incomplete snow-depth output in {output}")
    print(f"Verified {len(result):,} hours in {output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snowpack", type=Path, default=SNOWPACK)
    parser.add_argument("--forcing-only", action="store_true")
    args = parser.parse_args()
    airport = airport_temperature(MET / "airport/PAJN.2026-11-30.csv")
    cases = [prepare(site, *airport) for site in STATIONS]
    if not args.forcing_only:
        with ThreadPoolExecutor(max_workers=len(cases)) as executor:
            jobs = [executor.submit(run, args.snowpack.resolve(), *case) for case in cases]
            for job in jobs:
                job.result()


if __name__ == "__main__":
    main()
