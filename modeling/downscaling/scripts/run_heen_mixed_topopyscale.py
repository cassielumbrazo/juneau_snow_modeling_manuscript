"""Generate the HEEN station-first SMET using lapse-corrected 1,000 m TopoPyScale."""
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd
import xarray as xr

from run_heen_topopyscale_lapserate import SITE, corrected_case, read_smet
from run_figure4_topopyscale import FIELDS, START, write_new

PERIOD = 'WY2020-WY2022'
END = pd.Timestamp('2022-09-30T05:00')
STEP_MINUTES = 30
PREFIX = 'met_topopyscale_1000m_lapserate'
STEM = f'{PREFIX}_heen_{PERIOD}'
CASE = SITE / 'input' / f'{PREFIX}_{PERIOD}' / STEM
OUTPUT = SITE / 'output' / f'{STEM}_soil.smet'
REFERENCE = f'met_hrrrak_lapserate_heen_{PERIOD}'
REFERENCE_GROUP = f'met_hrrrak_lapserate_{PERIOD}'
STATION = Path('/hdd/snow_hydrology/met_station/snotel/heenlatinee/heen_met_2018_2022_cleaned_v1.nc')
OBSERVED = {'temp': 'TA', 'rh': 'RH', 'precip_accum_1hr': 'PSUM', 'pressure': 'PS'}


def prepare():
    topo = corrected_case(1000)
    header, fallback = read_smet(topo.with_suffix('.smet'))
    hours = pd.date_range(START, END, freq='h')
    fallback = fallback.loc[START:END]
    if not fallback.index.equals(hours) or float(header['altitude']) != 640.08:
        raise ValueError('Unexpected TopoPyScale forcing dates or HEEN elevation')
    with xr.open_dataset(STATION) as source:
        station = (source[list(OBSERVED)].sortby('time').sel(time=slice(START, END))
                   .resample(time='1h').asfreq().reindex(time=hours).to_dataframe().rename(columns=OBSERVED))
    if station.RH.max() > 1.5:
        station['RH'] /= 100
    station['PSUM'] = station.PSUM.where(station.PSUM.between(0, 40))
    frame = fallback.copy()
    for field in OBSERVED.values():
        frame[field] = station[field].combine_first(fallback[field])
    if not np.isfinite(frame.to_numpy()).all() or not frame.RH.between(0, 1).all():
        raise ValueError('Invalid mixed forcing')
    changes = dict(station_id=STEM, station_name='HEEN station mixed with TopoPyScale 1000 m lapse rate',
                   source='HEEN TA RH PSUM PS with lapse-corrected TopoPyScale gap fill; TopoPyScale wind and radiation',
                   lapse_rate=header['lapse_rate'], hrrr_elevation=header['hrrr_elevation'],
                   ta_correction=header['ta_correction'])
    CASE.parent.mkdir(exist_ok=True)
    text = ''.join(f'{k:20} = {v}\n' for k, v in (header | changes).items())
    write_new(CASE.with_suffix('.smet'), f'SMET 1.1 ASCII\n[HEADER]\n{text}[DATA]\n' +
              frame[list(FIELDS)].to_csv(sep=' ', header=False, date_format='%Y-%m-%dT%H:%M',
                                          float_format='%.6f'))
    _, written = read_smet(CASE.with_suffix('.smet'))
    pd.testing.assert_frame_equal(written, frame, check_exact=False, rtol=0, atol=5.1e-7)

    ref_sno = SITE / 'input' / REFERENCE_GROUP / f'{REFERENCE}_soil.sno'
    profile = ref_sno.read_text()
    if not re.search(r'(?m)^altitude\s*=\s*640\.08\s*$', profile):
        raise ValueError('Unexpected HEEN reference profile elevation')
    for key, value in changes.items():
        profile = re.sub(rf'(?m)^{key}\s*=.*$', f'{key:20} = {value}', profile)
    write_new(CASE.with_name(f'{STEM}_soil.sno'), profile)
    template = SITE / 'config' / f'met_hrrrak_lapserate_soil_heen_{PERIOD}.ini'
    config = template.read_text().replace(REFERENCE, STEM).replace(
        f'../input/{REFERENCE_GROUP}', f'../input/{CASE.parent.name}')
    config = re.sub(r'(?m)^CALCULATION_STEP_LENGTH = .*$',
                    f'CALCULATION_STEP_LENGTH = {STEP_MINUTES}', config)
    config += (f'\n[Interpolations1D]\nPSUM::resample = accumulate\n'
               f'PSUM::accumulate::period = {STEP_MINUTES * 60}\n')
    write_new(SITE / 'config' / f'{STEM}_soil.ini', config)
    counts = {field: int(station[field].notna().sum()) for field in OBSERVED.values()}
    metadata = dict(observed_hours=counts, forcing_hours=len(frame), station_netcdf=str(STATION),
                    topopyscale_smet=str(topo.with_suffix('.smet')), reference_config=str(template), calculation_step_minutes=STEP_MINUTES)
    write_new(CASE.with_suffix('.json'), json.dumps(metadata, indent=2) + '\n')
    print(f'{len(frame):,} hourly records. Station hours by field: {counts}', flush=True)


def run():
    log = SITE / 'logs' / f'{STEM}_soil.log'
    if not log.exists():
        if OUTPUT.exists():
            raise FileExistsError(OUTPUT)
        with log.open('x') as stream:
            subprocess.run(['snowpack', '-c', f'{STEM}_soil.ini', '-e', END.isoformat(timespec='minutes')],
                           cwd=SITE / 'config', stdout=stream, stderr=subprocess.STDOUT, check=True)
    if 'FINISHED running' not in log.read_text():
        raise RuntimeError(f'Incomplete simulation. See {log}')
    _, modeled = read_smet(OUTPUT, ['timestamp', 'HS_mod', 'SWE'])
    if not modeled.index.equals(pd.date_range(START + pd.Timedelta(hours=1), END, freq='h')) or not np.isfinite(modeled.to_numpy()).all():
        raise ValueError('Incomplete hourly simulation output')
    print(f'Verified {len(modeled):,} hourly outputs', flush=True)


if __name__ == '__main__':
    prepare()
    run()
