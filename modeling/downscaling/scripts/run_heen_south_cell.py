"""Generate the two native HRRR-AK south-cell soil simulations at HEEN."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd
from pyproj import CRS, Transformer
import xarray as xr

from run_figure4_topopyscale import END, FIELDS, GRID, INPUT_END, MODEL, PERIOD, START, read_smet, write_new

ARCHIVE = Path('/hdd/snow_hydrology/hrrrak')
GRIB = ARCHIVE / ('large_juneau_domain/f567/WY2025/hrrr.20241025/'
                  'hrrr.t12z.wrfsfcf06.ak.grib2')
SITE = MODEL / 'heen'
REF_GROUP = f'hrrrak_lapserate_{PERIOD}'
REFERENCE = SITE / 'input' / REF_GROUP / f'hrrrak_lapserate_heen_{PERIOD}'
TEMPLATE = SITE / 'config' / f'hrrrak_lapserate_soil_heen_{PERIOD}.ini'
LAPSE_RATE = 0.006
STEP_MINUTES = 30
VARIABLES = ['temp', 'rh', 'swrad', 'lwrad', 'pressure', '10u', '10v', 'precip_rate']
CASES = {'raw': 'hrrrak_south', 'lapse': 'hrrrak_south_lapserate'}
REPAIR_TIME = pd.Timestamp('2024-05-23T03:00')


def surface_grib(short_name, **kwargs):
    with xr.open_dataset(GRIB, engine='cfgrib', backend_kwargs={
        'indexpath': '', 'filter_by_keys': {'shortName': short_name, **kwargs},
        'read_keys': ['DxInMetres', 'DyInMetres', 'LaDInDegrees', 'orientationOfTheGridInDegrees', 'radius'],
    }) as ds:
        return ds[next(iter(ds.data_vars))].load()


def geometry(site_lon, site_lat):
    field = surface_grib('2t', level=2)
    lon, lat = field.longitude.values, field.latitude.values
    g = field.attrs
    native = CRS.from_dict(dict(proj='stere', lat_0=90, lat_ts=g['GRIB_LaDInDegrees'],
                                lon_0=g['GRIB_orientationOfTheGridInDegrees'], R=g['GRIB_radius']))
    to_native = Transformer.from_crs(4326, native, always_xy=True)
    to_utm = Transformer.from_crs(native, 32608, always_xy=True)
    x, y = to_native.transform(lon, lat)
    dx = np.copysign(g['GRIB_DxInMetres'], x[0, -1] - x[0, 0])
    dy = np.copysign(g['GRIB_DyInMetres'], y[-1, 0] - y[0, 0])
    x_edges = x[0, 0] + dx * (np.arange(x.shape[1] + 1) - .5)
    y_edges = y[0, 0] + dy * (np.arange(y.shape[0] + 1) - .5)
    site_x, site_y = to_native.transform(site_lon, site_lat)
    row = int(np.floor((site_y-y_edges[0])/dy))
    col = int(np.floor((site_x-x_edges[0])/dx))
    south = row - int(np.sign(dy))
    if not (0 <= south < y.shape[0] and 0 <= row < y.shape[0] and 0 <= col < x.shape[1]):
        raise ValueError('HEEN or its south neighbor is outside the GRIB grid')
    grid_x, grid_y = to_utm.transform(*np.meshgrid(x_edges, y_edges))
    elevation, vegetation, land = [surface_grib(v, typeOfLevel='surface')
                                   for v in ('orog', 'veg', 'lsm')]
    cells = {}
    for label, j in [('site', row), ('south', south)]:
        corners = ([j, j, j+1, j+1], [col, col+1, col+1, col])
        cells[label] = dict(lat=float(lat[j, col]), lon=float((lon[j, col]+180)%360-180),
                            grib_row=j, grib_col=col,
                            polygon_utm_m=np.column_stack((grid_x[corners], grid_y[corners])).tolist(),
                            reference_elevation_m=float(elevation.values[j, col]),
                            green_vegetation_percent_sample=float(vegetation.values[j, col]),
                            land_mask_sample=int(land.values[j, col]))
    return cells, grid_x, grid_y, to_utm.transform(site_x, site_y)


def archive_indices(ds, cell):
    distances = (ds.latitude.values-cell['lat'])**2 + ((ds.longitude.values-cell['lon']+180)%360-180)**2
    row, col = np.unravel_index(distances.argmin(), distances.shape)
    if distances[row, col] > 1e-12:
        raise ValueError('The selected GRIB cell does not match the native NetCDF grid')
    return dict(y=int(row), x=int(col))


def native_frame(cells):
    paths = []
    pieces = []
    for year in range(2020, 2027):
        path = ARCHIVE / 'icefield_domain/netcdf' / f'hrrrak_merged_grib_f567_WY{year}_raw.nc'
        with xr.open_dataset(path, decode_timedelta=True) as ds:
            for cell in cells.values():
                indices = archive_indices(ds, cell)
                if cell.setdefault('archive_indices', indices) != indices:
                    raise ValueError(f'Native grid indices changed in {path}')
                if year != 2026:
                    fields = ds[['orog', 'vgtyp']].isel(indices).load()
                    cell.setdefault('terrain_and_vegetation_by_wy', {})[str(year)] = {
                        'elevation_m': np.unique(fields.orog.values[np.isfinite(fields.orog.values)]).tolist(),
                        'vegetation_codes': np.unique(fields.vgtyp.values[np.isfinite(fields.vgtyp.values)]).astype(int).tolist(),
                    }
            trace = ds[VARIABLES].isel(cells['south']['archive_indices']).sel(time=slice(START, INPUT_END)).load()
        if trace.sizes['time']:
            paths.append(str(path))
            pieces.append(trace.to_dataframe()[VARIABLES])
        print(f'Extracted native HEEN cells from WY{year}', flush=True)
    frame = pd.concat(pieces)
    hours = pd.date_range(START, INPUT_END, freq='h')
    if frame.index.has_duplicates or not frame.index.is_monotonic_increasing:
        raise ValueError('Duplicate or unordered native forcing hours')
    missing = hours.difference(frame.index)
    if not missing.equals(pd.DatetimeIndex([REPAIR_TIME])) or not frame.index.difference(hours).empty:
        raise ValueError(f'Unexpected native forcing time gaps: {missing}')
    repair = GRID / 'WY2024/surface_native.nc'
    with xr.open_dataset(repair) as ds:
        record = ds.isel(archive_indices(ds, cells['south'])).sel(time=[REPAIR_TIME]).load()
    # This record was paired to the native surface-fill GRIB. Its preceding-hour
    # precipitation is already in mm, while the legacy rate is in mm/s.
    row = record[[*VARIABLES[:-1], 'precip']].to_dataframe()
    row['precip_rate'] = row['precip'] / 3600.0
    frame = pd.concat([frame, row[VARIABLES]]).sort_index()
    u, v = frame['10u'], frame['10v']
    forcing = pd.DataFrame(dict(TA=frame.temp, RH=frame.rh / 100, VW=np.hypot(u, v),
                                DW=(270 - np.rad2deg(np.arctan2(v, u))) % 360,
                                ISWR=frame.swrad, ILWR=frame.lwrad, PSUM=frame.precip_rate * 3600,
                                PS=frame.pressure), index=frame.index)
    if (not forcing.index.equals(hours) or not np.isfinite(forcing.to_numpy()).all()
            or not forcing.RH.between(0, 1).all()
            or (forcing[['ISWR','ILWR','PSUM','PS']] < 0).any().any()):
        raise ValueError('Invalid or incomplete south-cell forcing')
    return forcing, paths, str(repair)


def case_path(kind):
    prefix = CASES[kind]
    return SITE / 'input' / f'{prefix}_{PERIOD}' / f'{prefix}_heen_{PERIOD}'


def prepare():
    reference_header, _ = read_smet(REFERENCE.with_suffix('.smet'))
    lat, lon, altitude = [float(reference_header[key]) for key in ('latitude', 'longitude', 'altitude')]
    if altitude != 640.08:
        raise ValueError(f'Expected corrected HEEN elevation, got {altitude}')
    cells, _, _, _ = geometry(lon, lat)
    values, sources, repair = native_frame(cells)
    reference_elevation = cells['south']['reference_elevation_m']
    correction = -LAPSE_RATE * (altitude - reference_elevation)
    for kind in CASES:
        path = case_path(kind)
        path.parent.mkdir(exist_ok=True)
        delta = correction if kind == 'lapse' else 0.0
        changes = {
            'station_id': path.name,
            'station_name': f'HEEN native HRRR-AK south cell ({kind})',
            'source': 'Native HRRR-AK south neighbor; hourly f05–f07 surface archive',
            'hrrr_elevation': f'{reference_elevation:.6f} m',
            'lapse_rate': f'{LAPSE_RATE if kind == "lapse" else 0:.4f} degC m-1',
            'ta_correction': f'{delta:.6f} K',
        }
        smet_header = '\n'.join(f'{k:20} = {v}' for k, v in (reference_header | changes).items())
        table = values.assign(TA=values.TA + delta)[list(FIELDS)]
        write_new(path.with_suffix('.smet'), f'SMET 1.1 ASCII\n[HEADER]\n{smet_header}\n[DATA]\n' +
                  table.to_csv(sep=' ', header=False, date_format='%Y-%m-%dT%H:%M', float_format='%.6f'))
        profile = REFERENCE.with_name(REFERENCE.name + '_soil.sno').read_text()
        for key, value in changes.items():
            profile = re.sub(rf'(?m)^{key}\s*=.*$', f'{key:20} = {value}', profile)
        write_new(path.with_name(path.name + '_soil.sno'), profile)
        config = TEMPLATE.read_text().replace(REFERENCE.name, path.name).replace(
            f'../input/{REF_GROUP}', f'../input/{path.parent.name}')
        config = re.sub(r'(?m)^CALCULATION_STEP_LENGTH = .*$',
                        f'CALCULATION_STEP_LENGTH = {STEP_MINUTES}', config)
        config += (f'\n[Interpolations1D]\nPSUM::resample = accumulate\n'
                   f'PSUM::accumulate::period = {60 * STEP_MINUTES}\n')
        write_new(SITE / 'config' / f'{path.name}_soil.ini', config)
        provenance = dict(site_lat=lat, site_lon=lon, site_elevation_m=altitude,
                          cells=cells, geometry_grib=str(GRIB), native_netcdfs=sources,
                          repaired_time_utc=REPAIR_TIME.isoformat(), repaired_hour_source=repair,
                          air_temperature_adjustment_K=delta, forcing_hours=len(table),
                          reference_soil_config=str(TEMPLATE), calculation_step_minutes=STEP_MINUTES,
                          simulation_end_utc=END.isoformat())
        write_new(path.with_suffix('.json'), json.dumps(provenance, indent=2) + '\n')
        print(f'{path.name}: {len(table):,} forcing hours, TA adjustment {delta:+.3f} K', flush=True)


def run_case(kind):
    path = case_path(kind)
    name = f'{path.name}_soil'
    log = SITE / 'logs' / f'{name}.log'
    output = SITE / 'output' / f'{name}.smet'
    if not log.exists():
        if output.exists():
            raise FileExistsError(output)
        command = ['snowpack', '-c', f'{name}.ini', '-e', END.isoformat(timespec='minutes')]
        with log.open('x') as stream:
            subprocess.run(command, cwd=SITE / 'config', stdout=stream,
                           stderr=subprocess.STDOUT, check=True)
    restart = output.with_suffix('.sno')
    if not restart.exists() or not re.search(
            rf'(?m)^ProfileDate\s*=\s*{re.escape(END.isoformat())}\s*$', restart.read_text()):
        raise RuntimeError(f'Missing final restart profile. See {log}')
    _, output_data = read_smet(output, ['timestamp', 'HS_mod', 'SWE'])
    start = START + pd.Timedelta(hours=1)
    if (not output_data.index.equals(pd.date_range(start, END, freq='h'))
            or not np.isfinite(output_data.to_numpy()).all()):
        raise ValueError(f'Invalid output in {output}')
    print(f'{name}: verified {len(output_data):,} modeled hours', flush=True)


if __name__ == '__main__':
    prepare()
    with ThreadPoolExecutor(max_workers=2) as pool:
        for _ in pool.map(run_case, CASES):
            pass
