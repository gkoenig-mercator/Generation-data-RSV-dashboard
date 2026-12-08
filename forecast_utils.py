"""GRIB retrieval, streaming ensemble reduction and NetCDF writing."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from requests import HTTPError

PARAMS = {'10u': 'u10', '10v': 'v10', 'msl': 'msl', '10fg': 'fg10', '2t': 't2m', 'tp': 'tp'}
PARAM_IDS = {165: '10u', 166: '10v', 151: 'msl', 49: '10fg', 167: '2t', 228: 'tp', 228228: 'tp'}
PARAM_IDS[228028] = '10fg'
NATIVE_MEANS = ['msl']
MEMBERS = set(range(51))  # 50 perturbed members plus control (0)


def crop_indices(lat, lon, area):
    """Select sorted grid coordinates, including dateline-crossing boxes."""
    s, w, n, e = area
    lon = (np.asarray(lon) + 180) % 360 - 180
    lat = np.asarray(lat)
    iy = np.flatnonzero((lat >= s) & (lat <= n))
    inside = (lon >= w) & (lon <= e) if w < e else (lon >= w) | (lon <= e)
    ix = np.flatnonzero(inside)
    iy, ix = iy[np.argsort(lat[iy])], ix[np.argsort(lon[ix])]
    if not len(iy) or not len(ix):
        raise ValueError('Area does not contain any grid points')
    return iy, ix, lat[iy], lon[ix]


@dataclass
class Field:
    values: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    units: str
    name: str
    bounds: tuple
    step_type: str
    members: set
    native: bool

    def add(self, other):
        if (self.members & other.members or self.bounds != other.bounds or
                self.units != other.units or self.step_type != other.step_type or
                not np.array_equal(self.lat, other.lat) or not np.array_equal(self.lon, other.lon)):
            raise ValueError('Duplicate member or inconsistent GRIB metadata/grid')
        self.values += other.values
        self.members.update(other.members)


def read_grib(path, area, run, step, mode, fields, grid_cache):
    """Decode one GRIB message at a time; never load the full ensemble cube."""
    import eccodes as ec

    with Path(path).open('rb') as file:
        while (gid := ec.codes_grib_new_from_file(file)) is not None:
            try:
                get = lambda key: ec.codes_get(gid, key)
                param = PARAM_IDS[get('paramId')]
                if get('dataDate') != int(run.strftime('%Y%m%d')) or get('dataTime') != run.hour * 100:
                    raise ValueError('Unexpected forecast initialization')
                ec.codes_set(gid, 'stepUnits', 'h')
                bounds = (int(get('startStep')), int(get('endStep')))
                if bounds[1] != step:
                    raise ValueError(f'Unexpected forecast lead: {bounds}')
                signature = get('md5GridSection')
                if signature not in grid_cache:
                    if (get('gridType') != 'regular_ll' or get('jPointsAreConsecutive') or get('alternativeRowScanning')):
                        raise ValueError('Expected a regular latitude/longitude grid with row-major scanning')
                    shape = (get('Nj'), get('Ni'))
                    lat = ec.codes_get_array(gid, 'latitudes').reshape(shape)[:, 0]
                    lon = ec.codes_get_array(gid, 'longitudes').reshape(shape)[0, :]
                    grid_cache[signature] = (shape, *crop_indices(lat, lon, area))
                shape, iy, ix, lat, lon = grid_cache[signature]
                values = ec.codes_get_values(gid).reshape(shape)[np.ix_(iy, ix)]
                if get('numberOfMissing'):
                    values[values == get('missingValue')] = np.nan
                member = int(get('perturbationNumber')) if mode == 'pf' else 0
                if mode == 'pf' and not 1 <= member <= 50:
                    raise ValueError(f'Unexpected perturbed member: {member}')
                field = Field(values, lat, lon, get('units').replace('**', ''), get('name'),
                              bounds, get('stepType'), {member}, mode == 'em')
                if param in fields:
                    fields[param].add(field)
                else:
                    fields[param] = field
            finally:
                ec.codes_release(gid)


def download_step(client, run, step, area, work, params):
    """Prefer published means; otherwise calculate the full 51-member mean."""
    request = dict(
        date=run.strftime('%Y%m%d'),
        time=run.hour,
        step=step,
        levtype='sfc'
    )
    grid_cache, native, calculated = {}, {}, {}

    def retrieve(mode, stream, params, fields):
        path = work / f'{mode}.grib2'
        try:
            extra = {'number': list(range(1, 51))} if mode == 'pf' else {}

            if '10fg' in params:
                params = [*params, '10fg3']

            client.retrieve(
                **request, **extra,
                stream=stream, type=mode,
                param=params, target=str(path)
            )
            read_grib(path, area, run, step, mode, fields, grid_cache)
        finally:
            path.unlink(missing_ok=True)

    native_params = [p for p in params if p in NATIVE_MEANS]

    try:
        if native_params:
            retrieve('em', 'enfo', native_params, native)
    except HTTPError as exc:
        if exc.response is None or exc.response.status_code != 404:
            raise
    except ValueError as exc:
        if 'Cannot find index entries' not in str(exc):
            raise

    missing = [p for p in params if p not in native]

    if missing:
        retrieve('pf', 'enfo', missing, calculated)
        retrieve('fc', 'oper', missing, calculated)

        for param in missing:
            if param not in calculated or calculated[param].members != MEMBERS:
                raise ValueError(
                    f'{param}: expected all 51 members at T+{step}h'
                )
            calculated[param].values /= len(MEMBERS)

    return {**native, **calculated}


def write_step(output, param, field, run, step):
    """Append one valid time to a compressed NetCDF4 file."""
    from netCDF4 import Dataset

    name = PARAMS[param]
    path = output / f'{name}.nc'
    time_units = f'hours since {run:%Y-%m-%d %H:%M:%S} UTC'
    interval = param in ('tp', '10fg')
    exists = path.exists()
    with Dataset(path, 'a' if exists else 'w', format='NETCDF4') as ds:
        if not exists:
            ds.Conventions = 'CF-1.8'
            ds.source = "ECMWF IFS Open Data, ensemble mean, 0.1 degree"
            ds.institution = 'European Centre for Medium-Range Weather Forecasts (ECMWF)'
            ds.license = 'CC BY 4.0; https://creativecommons.org/licenses/by/4.0/'
            ds.forecast_initialization = run.isoformat()
            ds.createDimension('time', None)
            for dim, coord, units in [('latitude', field.lat, 'degrees_north'),
                                      ('longitude', field.lon, 'degrees_east')]:
                ds.createDimension(dim, len(coord))
                var = ds.createVariable(dim, 'f8', (dim,))
                var[:] = coord
                var.units, var.standard_name = units, dim
            time = ds.createVariable('time', 'f8', ('time',))
            time.units, time.standard_name, time.calendar = time_units, 'time', 'standard'
            ref = ds.createVariable('forecast_reference_time', 'f8')
            ref.units, ref.standard_name = time_units, 'forecast_reference_time'
            ref.assignValue(0)
            lead = ds.createVariable('forecast_period', 'i4', ('time',))
            lead.units, lead.standard_name = 'hours', 'forecast_period'
            source = ds.createVariable('mean_source', 'i1', ('time',))
            source.flag_values = np.array([0, 1], dtype='i1')
            source.flag_meanings = 'computed_from_51_members ecmwf_published_mean'
            if interval:
                ds.createDimension('nv', 2)
                ds.createVariable('time_bounds', 'f8', ('time', 'nv'))
                time.bounds = 'time_bounds'
            data = ds.createVariable(name, 'f4', ('time', 'latitude', 'longitude'),
                                     zlib=True, complevel=4, shuffle=True,
                                     chunksizes=(1, min(256, len(field.lat)), min(256, len(field.lon))),
                                     fill_value=np.float32(np.nan))
            data.units, data.long_name = field.units, f'Ensemble mean of {field.name}'
            data.ensemble_statistic = 'mean'
            data.coordinates = 'forecast_reference_time forecast_period'
            data.ancillary_variables = 'mean_source'
            data.grib_step_type = field.step_type
            if interval:
                data.cell_methods = 'time: sum' if param == 'tp' else 'time: maximum'
                data.comment = 'Ensemble mean of member-wise values over time_bounds; no temporal resampling.'
        data = ds[name]
        if (not np.array_equal(ds['latitude'][:], field.lat) or not np.array_equal(ds['longitude'][:], field.lon)
                or data.units != field.units or data.grib_step_type != field.step_type):
            raise ValueError(f'{name}: inconsistent grid, units or step type across forecast steps')
        i = len(ds.dimensions['time'])
        ds['time'][i] = ds['forecast_period'][i] = step
        ds['mean_source'][i] = int(field.native)
        if interval:
            ds['time_bounds'][i, :] = field.bounds
        data[i, :, :] = field.values.astype('float32')
