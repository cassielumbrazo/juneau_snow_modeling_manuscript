"""Prepare and run the Figure 4 TopoPyScale experiments with SNOWPACK 3.7."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd
import xarray as xr

from run_seasonal_topopyscale import FIELDS, MODEL, PERIOD, RESOLUTIONS, SITES, read_smet

GRID = MODEL.parents[1] / 'run_topopyscale' / 'icefield_domain'
YEARS = range(2020, 2026)
VARIANTS = ('base', 'soil')
START = pd.Timestamp('2019-10-01T05:00')
END = pd.Timestamp('2025-09-01T00:00')
INPUT_END = pd.Timestamp('2025-09-30T05:00')
VARIABLES = ['t', 'rh', 'p', 'u', 'v', 'SW', 'LW', 'tp', 'profile_fallback']


def case_paths(site, resolution):
    parent = MODEL / site
    group = f'topopyscale_{resolution}m_{PERIOD}'
    return parent, parent / 'input' / group / f'topopyscale_{resolution}m_{site}_{PERIOD}'


def select_cell(grid, header, resolution):
    x, y = (float(header[key]) for key in ('easting', 'northing'))
    if header['epsg'] != '32608':
        raise ValueError('Site coordinates must use EPSG:32608')
    with xr.open_dataset(grid / 'terrain.nc') as terrain:
        row = terrain[['cell_id', 'elevation']].sel(x=x, y=y, method='nearest').load()
    cx, cy = float(row.x), float(row.y)
    cell = int(row.cell_id)
    if cell < 0 or abs(cx - x) >= resolution / 2 or abs(cy - y) >= resolution / 2:
        raise ValueError(f'Site {(x, y)} has no unambiguous containing cell in {grid}')
    return dict(cell=cell, cell_easting=cx, cell_northing=cy,
                grid_elevation_m=float(row.elevation), site_elevation_m=float(header['altitude']))


def write_new(path, contents):
    if path.exists():
        if path.read_text() != contents:
            raise FileExistsError(f'Existing file differs: {path}')
        return
    with path.open('x') as stream:
        stream.write(contents)


def write_configuration(parent, case, reference, site, variant, changes):
    suffix = '_soil' if variant == 'soil' else ''
    profile = reference.with_name(reference.name + suffix + '.sno').read_text()
    for key, value in changes.items():
        profile = re.sub(rf'(?m)^{key}\s*=.*$', f'{key:20} = {value}', profile)
    profile = re.sub(r'(?m)^(lapse_rate|hrrr_elevation|ta_correction)\s*=.*\n', '', profile)
    write_new(case.with_name(case.name + suffix + '.sno'), profile)
    template = parent / 'config' / f'hrrrak_lapserate{suffix}_{site}_{PERIOD}.ini'
    config = parent / 'config' / f'{case.name}_{variant}.ini'
    write_new(config, template.read_text().replace(reference.name, case.name).replace(
        f'../input/{reference.parent.name}', f'../input/{case.parent.name}'))
    return str(template)


def prepare(resolution):
    references = {site: MODEL / site / 'input' / f'hrrrak_lapserate_{PERIOD}'
                  / f'hrrrak_lapserate_{site}_{PERIOD}' for site in SITES}
    headers = {site: read_smet(path.with_suffix('.smet'))[0] for site, path in references.items()}
    samples = {site: [] for site in SITES}
    sources = []
    cells = None
    for year in YEARS:
        grid = GRID / f'WY{year}' / f'{resolution}m'
        selected = {site: select_cell(grid, headers[site], resolution) for site in SITES}
        if cells is not None and selected != cells:
            raise ValueError(f'Site cells changed in {grid}')
        cells = selected
        path = grid / 'forcing.nc'
        sources.append(str(path))
        with xr.open_dataset(path) as source:
            block = source[VARIABLES].sel(cell=[cells[site]['cell'] for site in SITES]).load()
        expected = pd.date_range(f'{year - 1}-10-01', f'{year}-10-01', freq='h', inclusive='left')
        if not block.indexes['time'].equals(expected):
            raise ValueError(f'Unexpected timestamps in {path}')
        for i, site in enumerate(SITES):
            samples[site].append(block.isel(cell=i, drop=True))
        print(f'Extracted {resolution} m WY{year} for all sites', flush=True)

    for site in SITES:
        parent, case = case_paths(site, resolution)
        met = xr.concat(samples[site], dim='time').sel(time=slice(START, INPUT_END))
        u, v = met.u.values, met.v.values
        frame = pd.DataFrame(dict(TA=met.t.values, RH=met.rh.values / 100,
                                  VW=np.hypot(u, v), DW=np.rad2deg(np.arctan2(-u, -v)) % 360,
                                  ISWR=met.SW.values, ILWR=met.LW.values,
                                  PSUM=met.tp.values, PS=met.p.values), index=met.indexes['time'])
        if (not frame.index.equals(pd.date_range(START, INPUT_END, freq='h'))
                or not np.isfinite(frame.to_numpy()).all() or not frame.RH.between(0, 1).all()
                or (frame[['ISWR', 'ILWR', 'PSUM', 'PS']] < 0).any().any()):
            raise ValueError(f'Invalid forcing for {case.name}')
        header = headers[site]
        changes = dict(station_id=case.name, station_name=f'{site.upper()} TopoPyScale {resolution} m',
                       source='HRRR-AK TopoPyScale containing grid cell; no additional site lapse rate')
        for key in ('lapse_rate', 'hrrr_elevation', 'ta_correction'):
            header.pop(key, None)
        header.update(changes)
        case.parent.mkdir(exist_ok=True)
        smet_header = 'SMET 1.1 ASCII\n[HEADER]\n' + ''.join(f'{k:20} = {v}\n' for k, v in header.items())
        forcing = smet_header + '[DATA]\n' + frame[list(FIELDS)].to_csv(
            sep=' ', header=False, date_format='%Y-%m-%dT%H:%M', float_format='%.6f')
        write_new(case.with_suffix('.smet'), forcing)
        configs = {variant: write_configuration(parent, case, references[site], site,
                                                 variant, changes) for variant in VARIANTS}
        meta = dict(site=site, resolution_m=resolution, **cells[site], sources=sources,
                    forcing_hours=len(frame), internal_surface_fallback_hours=int(met.profile_fallback.sum()),
                    additional_temperature_lapse_adjustment_K=0, reference_configs=configs,
                    simulation_end_utc=END.isoformat())
        write_new(case.with_suffix('.json'), json.dumps(meta, indent=2) + '\n')
        print(f'{case.name}: cell {meta["cell"]}, elevation {meta["grid_elevation_m"]:.1f} m', flush=True)


def run_case(site, resolution, variant):
    parent, case = case_paths(site, resolution)
    name = f'{case.name}_{variant}'
    (parent / 'logs').mkdir(exist_ok=True)
    log = parent / 'logs' / f'{name}.log'
    output = parent / 'output' / f'{name}.smet'
    expected_start = START + pd.Timedelta(hours=1) if variant == 'soil' or site == 'heen' else START
    if not log.exists():
        if output.exists():
            raise FileExistsError(output)
        command = ['snowpack', '-c', f'{name}.ini', '-e', END.isoformat(timespec='minutes')]
        if variant == 'base':
            command += ['-b', expected_start.isoformat(timespec='minutes')]
        env = os.environ.copy()
        backport = env.get('SNOWPACK_SUBLIMATION_FIX')
        with log.open('x') as stream:
            if backport and variant == 'base' and site in ('tram', 'heen'):
                library = Path(backport).resolve(strict=True)
                env['LD_PRELOAD'] = ' '.join(filter(None, (str(library), env.get('LD_PRELOAD'))))
                print(f'SNOWPACK 3.7.0 last-snow-layer sublimation guard: {library}', file=stream, flush=True)
            subprocess.run(command, cwd=parent / 'config', stdout=stream,
                           stderr=subprocess.STDOUT, env=env, check=True)
    if 'FINISHED running' not in log.read_text():
        raise RuntimeError(f'Incomplete simulation. See {log}')
    _, data = read_smet(output, ['timestamp', 'HS_mod', 'SWE'])
    if (not data.index.equals(pd.date_range(expected_start, END, freq='h'))
            or not np.isfinite(data.to_numpy()).all()):
        raise ValueError(f'Incomplete hourly output for {name}')
    print(f'{name}: {len(data):,} verified hours', flush=True)


if __name__ == '__main__':
    for resolution in RESOLUTIONS:
        prepare(resolution)
    jobs = [(site, res, variant) for site in SITES for res in RESOLUTIONS for variant in VARIANTS]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for task in [pool.submit(run_case, *job) for job in jobs]:
            task.result()
