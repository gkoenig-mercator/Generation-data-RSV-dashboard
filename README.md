# Generation-data-RSV-dashboard

Downloads the ECMWF IFS open-data ensemble forecast (0.1°) and writes the ensemble mean as compressed NetCDF files for the RSV dashboard. When ECMWF publishes the mean (MSLP), the script uses it directly. For every other variable it averages all 51 members.

## Installation

Requires Python 3.8+.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

The `eccodes` pip package includes the ecCodes library, so you don't need a separate system install.

## Usage

```bash
# Latest available run, 15-day horizon, default area, all variables
python forecast.py

# Example: 5-day horizon over a custom box, from the AWS mirror
python forecast.py --hours 120 --area 30 -20 60 20 --source aws
```

Options:

| Option | Default | Description |
|---|---|---|
| `--hours` | `360` | Forecast horizon in hours (multiple of 6, 6–360) |
| `--area S W N E` | `-90 -100 50 50` | Bounding box, longitudes in [-180, 180] |
| `--source` | `ecmwf` | Data mirror: `ecmwf`, `aws`, `google`, `azure` |
| `--run` | latest | Forecast run `YYYYMMDDHH` (00 or 12 UTC, from 2026-05-13) |
| `--vars` | all | Any of `10u 10v msl 10fg 2t tp` |
| `--output` | `forecasts` | Output directory |
| `--include-past` | off | Keep lead times that have already passed |

## Output

Files go to `<output>/<YYYYMMDD_HHZ>/`, one file per variable. The two wind components share `wind.nc`. Each file name gives the valid-time range and the run, for example `t2m_20261208T1800Z_20261223T1200Z_run20261208T1200Z.nc`. Precipitation is in mm.

The output folder appears only after the whole run succeeds.

Data: ECMWF Open Data, CC BY 4.0.

## Common commands

We use the 5 following commands to generate all the data necessary for each update:

1. Wind
```bash
python forecast.py --vars 10u 10v  --hours 360 --include-past --output wind
```
2. Temperature
```bash
python forecast.py --vars 2t  --hours 360 --include-past --output 2t
```
3. Wind Gust
 ```bash
python forecast.py --vars 10fg --hours 360 --include-past --output 10fg
```
4. Sea Level Pressure
 ```bash
python forecast.py --vars msl --hours 360 --include-past --output msl
```
5. Total Precipitation
  ```bash
python forecast.py --vars tp --hours 360 --include-past --output tp
```  