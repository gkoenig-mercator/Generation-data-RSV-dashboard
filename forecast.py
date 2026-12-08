"""Download ECMWF IFS ensemble means, one NetCDF per variable."""
import argparse
from datetime import datetime, timedelta, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from forecast_utils import PARAMS, download_step
from netcdf_writer import write_step, finalize_files

DEFAULT_AREA = (-90, -100, 50, 50)  # south, west, north, east


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hours', type=int, default=360, help='forecast horizon, multiple of 6 (6-360)')
    parser.add_argument('--area', nargs=4, type=float, default=DEFAULT_AREA, metavar=('S', 'W', 'N', 'E'))
    parser.add_argument('--source', choices=['ecmwf', 'aws', 'google', 'azure'], default='ecmwf')
    parser.add_argument('--run', help='UTC forecast initialization YYYYMMDDHH (00 or 12 UTC)')
    parser.add_argument('--output', type=Path, default=Path('forecasts'))
    parser.add_argument('--include-past', action='store_true', help='keep all positive lead times, even if already elapsed')
    parser.add_argument(
    '--vars', nargs='+', choices=list(PARAMS),
    default=list(PARAMS)
)
    args = parser.parse_args()
    s, w, n, e = args.area
    if not (-90 <= s < n <= 90 and -180 <= w <= 180 and -180 <= e <= 180 and w != e):
        parser.error('invalid area; use S W N E, with longitudes in [-180, 180]')
    if not (6 <= args.hours <= 360 and args.hours % 6 == 0):
        parser.error('--hours must be a multiple of 6 between 6 and 360')

    from ecmwf.opendata import Client

    client = Client(source=args.source, model='ifs', resol='0p1', infer_stream_keyword=False)
    if args.run:
        run = datetime.strptime(args.run, '%Y%m%d%H')
        if run.hour not in (0, 12) or run < datetime(2026, 5, 13):
            parser.error('--run requires a 00/12 UTC run on or after 2026-05-13')
    else:
        # Find the most recent 00/12 UTC run with both products at the requested horizon.
        run = max(min(client.latest(time=h, stream=stream, type=kind, step=args.hours)
                      for stream, kind in [('enfo', 'pf'), ('oper', 'fc')]) for h in (0, 12))
    run = run.replace(tzinfo=timezone.utc)
    now = datetime.now(timezone.utc)
    steps = [h for h in range(6, args.hours + 1, 6)
             if args.include_past or run + timedelta(hours=h) > now]
    if not steps:
        parser.error('no future valid times; increase --hours or use --include-past')

    args.output.mkdir(parents=True, exist_ok=True)
    destination = args.output / run.strftime('%Y%m%d_%HZ')
    if destination.exists():
        raise FileExistsError(f'{destination} already exists; choose another --output or remove it')
    print(f'Run: {run:%Y-%m-%d %HZ}; {len(steps)} lead times; area: {args.area}', flush=True)
    with TemporaryDirectory(prefix='.ecmwf-', dir=args.output) as work:
        work = Path(work)
        output = work / 'netcdf'
        output.mkdir()
        for step in steps:
            print(f'T+{step:03d}h', flush=True)
            fields = download_step(
                client, run, step, args.area, work, args.vars)
            for param in args.vars:
                write_step(output, param, fields[param], run, step)
        finalize_files(output)
        output.rename(destination)  # publish only after the full run succeeds
    print(f'Done: {destination}')


if __name__ == '__main__':
    main()
