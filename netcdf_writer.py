"""Compressed NetCDF output with shared wind and dated filenames."""
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

from forecast_utils import PARAMS

WIND_NAMES = {'10u': 'eastward_wind', '10v': 'northward_wind'}


def output_values_and_units(param, field):
    """Convert total precipitation to mm of liquid-water equivalent."""
    if param != 'tp':
        return field.values, field.units

    units = ''.join(field.units.split()).replace('**', '').replace('^', '')
    if units == 'm':
        return field.values * 1000.0, 'mm'
    if units in ('kgm-2', 'kg/m2', 'mm'):
        return field.values, 'mm'
    raise ValueError(f'tp: unexpected precipitation units {field.units!r}')


def write_step(output, param, field, run, step):
    """Write one field; both wind components share a file and time axis."""
    from netCDF4 import Dataset

    values, units = output_values_and_units(param, field)
    wind = param in WIND_NAMES
    name = WIND_NAMES[param] if wind else PARAMS[param]
    path = output / ('wind.nc' if wind else f'{name}.nc')
    source_name = f'{name}_mean_source' if wind else 'mean_source'
    time_units = f'hours since {run:%Y-%m-%d %H:%M:%S} UTC'
    interval = param in ('tp', '10fg')
    exists = path.exists()
    with Dataset(path, 'a' if exists else 'w', format='NETCDF4') as ds:
        if not exists:
            ds.Conventions = 'CF-1.8'
            ds.source = 'ECMWF IFS Open Data, ensemble mean'
            ds.institution = 'European Centre for Medium-Range Weather Forecasts (ECMWF)'
            ds.license = 'CC BY 4.0; https://creativecommons.org/licenses/by/4.0/'
            ds.forecast_initialization = run.isoformat()
            ds.createDimension('time', None)
            for dim, coord, coord_units in [('latitude', field.lat, 'degrees_north'),
                                ('longitude', field.lon, 'degrees_east')]:
                ds.createDimension(dim, len(coord))
                var = ds.createVariable(dim, 'f8', (dim,))
                var[:] = coord
                var.units, var.standard_name = coord_units, dim
            time = ds.createVariable('time', 'f8', ('time',))
            time.units, time.standard_name, time.calendar = time_units, 'time', 'standard'
            ref = ds.createVariable('forecast_reference_time', 'f8')
            ref.units, ref.standard_name = time_units, 'forecast_reference_time'
            ref.assignValue(0)
            lead = ds.createVariable('forecast_period', 'i4', ('time',))
            lead.units, lead.standard_name = 'hours', 'forecast_period'
            if interval:
                ds.createDimension('nv', 2)
                ds.createVariable('time_bounds', 'f8', ('time', 'nv'))
                time.bounds = 'time_bounds'
        if ds.forecast_initialization != run.isoformat():
            raise ValueError(f'{path}: forecast run mismatch')
        if (not np.array_equal(ds['latitude'][:], field.lat)
                or not np.array_equal(ds['longitude'][:], field.lon)):
            raise ValueError(f'{path}: inconsistent grid')

        if name not in ds.variables:
            source = ds.createVariable(source_name, 'i1', ('time',))
            source.flag_values = np.array([0, 1], dtype='i1')
            source.flag_meanings = 'computed_from_51_members ecmwf_published_mean'
            data = ds.createVariable(name, 'f4', ('time', 'latitude', 'longitude'),
                                     zlib=True, complevel=4, shuffle=True,
                                     chunksizes=(1, min(256, len(field.lat)), min(256, len(field.lon))),
                                     fill_value=np.float32(np.nan))
            data.units, data.long_name = units, f'Ensemble mean of {field.name}'
            if param == 'tp':
                data.long_name = 'Ensemble mean of total precipitation (water equivalent)'
            data.ensemble_statistic = 'mean'
            data.coordinates = 'forecast_reference_time forecast_period'
            data.ancillary_variables = source_name
            if wind:
                data.standard_name = name
            data.grib_step_type = field.step_type
            if interval:
                data.cell_methods = 'time: sum' if param == 'tp' else 'time: maximum'
                data.comment = 'Ensemble mean of member-wise values over time_bounds; no temporal resampling.'
        data = ds[name]
        if data.units != units or data.grib_step_type != field.step_type:
            raise ValueError(f'{name}: inconsistent units or step type')

        # Reuse the current time slot for the second wind component.
        i = len(ds.dimensions['time'])
        if i and ds['time'][i - 1] == step:
            i -= 1
        else:
            if i and ds['time'][i - 1] > step:
                raise ValueError(f'{path}: forecast steps must be in increasing order')
            ds['time'][i] = ds['forecast_period'][i] = step
        ds[source_name][i] = int(field.native)
        if interval:
            ds['time_bounds'][i, :] = field.bounds
        data[i, :, :] = values.astype('float32')


def finalize_files(output):
    """Name completed files from their actual valid times and ECMWF run (UTC)."""
    from netCDF4 import Dataset

    created = datetime.now(timezone.utc).isoformat(timespec='seconds')
    paths = sorted(Path(output).glob('*.nc'))
    if not paths:
        raise ValueError(f'{output}: no NetCDF files to finalize')

    for path in paths:
        with Dataset(path, 'r+') as ds:
            if not len(ds.dimensions['time']):
                raise ValueError(f'{path}: empty time axis')
            run = datetime.fromisoformat(ds.forecast_initialization)
            run = (run.replace(tzinfo=timezone.utc) if run.tzinfo is None
                   else run.astimezone(timezone.utc))
            lead = ds['forecast_period']
            start = run + timedelta(hours=int(lead[0]))
            end = run + timedelta(hours=int(lead[-1]))
            target = path.with_name(
                f'{path.stem}_{start:%Y%m%dT%H%MZ}_{end:%Y%m%dT%H%MZ}'
                f'_run{run:%Y%m%dT%H%MZ}.nc'
            )
            if target.exists():
                raise FileExistsError(target)
            ds.forecast_valid_time_start = start.isoformat()
            ds.forecast_valid_time_end = end.isoformat()
            ds.date_created = created
        path.rename(target)
