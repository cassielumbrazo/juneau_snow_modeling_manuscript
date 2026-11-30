"""Run the Figure 4 HEEN soil setup with a lapse correction to TopoPyScale air temperature."""
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess

import numpy as np
import pandas as pd

from run_figure4_topopyscale import (
    END, FIELDS, INPUT_END, RESOLUTIONS, START, case_paths, read_smet,
    write_configuration, write_new,
)
from run_heen_south_cell import LAPSE_RATE, REFERENCE, SITE


def corrected_case(resolution):
    _, original = case_paths('heen', resolution)
    group = original.parent.name.replace(f'{resolution}m_', f'{resolution}m_lapserate_')
    name = original.name.replace(f'{resolution}m_', f'{resolution}m_lapserate_')
    return original.parent.with_name(group) / name


def prepare(resolution):
    _, original = case_paths('heen', resolution)
    case = corrected_case(resolution)
    header, forcing = read_smet(original.with_suffix('.smet'))
    meta = json.loads(original.with_suffix('.json').read_text())
    site_height = float(header['altitude'])
    if site_height != 640.08 or site_height != meta['site_elevation_m']:
        raise ValueError('Unexpected HEEN station elevation')
    if not forcing.index.equals(pd.date_range(START, INPUT_END, freq='h')):
        raise ValueError('Incomplete source forcing')
    adjustment = -LAPSE_RATE * (site_height - meta['grid_elevation_m'])
    changes = dict(station_id=case.name, station_name=f'HEEN TopoPyScale {resolution} m lapse rate',
                   source=f'HRRR-AK TopoPyScale {resolution} m with a site air-temperature lapse correction',
                   lapse_rate=f'{LAPSE_RATE:.4f} degC m-1',
                   hrrr_elevation=f'{meta["grid_elevation_m"]:.6f} m',
                   ta_correction=f'{adjustment:+.6f} K')
    case.parent.mkdir(exist_ok=True)
    header.update(changes)
    text = ''.join(f'{key:20} = {value}\n' for key, value in header.items())
    corrected = forcing.assign(TA=forcing.TA + adjustment)
    write_new(case.with_suffix('.smet'), f'SMET 1.1 ASCII\n[HEADER]\n{text}[DATA]\n' +
              corrected[list(FIELDS)].to_csv(sep=' ', header=False, date_format='%Y-%m-%dT%H:%M',
                                              float_format='%.6f'))
    # Retain the Figure 4 initial profile and soil parameters, changing the station ID and input path.
    configuration_changes = {k: changes[k] for k in ('station_id', 'station_name', 'source')}
    template = write_configuration(SITE, case, REFERENCE, 'heen', 'soil', configuration_changes)
    meta.update(source_smet=str(original.with_suffix('.smet')), lapse_rate_K_per_m=LAPSE_RATE,
                additional_temperature_lapse_adjustment_K=adjustment,
                reference_configs={'soil': template}, calculation_step_minutes=60)
    write_new(case.with_suffix('.json'), json.dumps(meta, indent=2) + '\n')
    _, written = read_smet(case.with_suffix('.smet'))
    pd.testing.assert_frame_equal(written.drop(columns='TA'), forcing.drop(columns='TA'))
    np.testing.assert_allclose(written.TA - forcing.TA, adjustment, rtol=0, atol=1e-6)
    print(f'{resolution} m: {len(written):,} forcing hours, TA adjustment {adjustment:+.4f} K', flush=True)


def run_case(resolution):
    case = corrected_case(resolution)
    name = f'{case.name}_soil'
    log = SITE / 'logs' / f'{name}.log'
    output = SITE / 'output' / f'{name}.smet'
    if not log.exists():
        if output.exists():
            raise FileExistsError(output)
        with log.open('x') as stream:
            subprocess.run(['snowpack', '-c', f'{name}.ini', '-e', END.isoformat(timespec='minutes')],
                           cwd=SITE / 'config', stdout=stream, stderr=subprocess.STDOUT, check=True)
    if 'FINISHED running' not in log.read_text():
        raise RuntimeError(f'Incomplete simulation. See {log}')
    _, data = read_smet(output, ['timestamp', 'HS_mod', 'SWE'])
    if (not data.index.equals(pd.date_range(START + pd.Timedelta(hours=1), END, freq='h'))
            or not np.isfinite(data.to_numpy()).all()):
        raise ValueError(f'Invalid output in {output}')
    print(f'{resolution} m: verified {len(data):,} modeled hours', flush=True)


if __name__ == '__main__':
    for resolution in RESOLUTIONS:
        prepare(resolution)
    with ThreadPoolExecutor(max_workers=2) as pool:
        for _ in pool.map(run_case, RESOLUTIONS):
            pass
