#!/usr/bin/env python3
"""
    fetch-flood-thresholds
    ~~~~~~~~~~~~~~~~~~~~~~

    Fetch NOS and NWS flood thresholds from the CO-OPS API for tide stations
    listed in a CSV file.

    Note: Downstream analysis in this repo treats NWS thresholds as the default
    (missing NWS remains missing; no fallback to NOS).

    :created: 2026-01-14
"""

import argparse
import csv
import logging
import os
import sys
from typing import Dict, List, Optional, Union
from urllib.parse import urljoin

import requests

LOG = logging.getLogger("fetch-flood-thresholds")


def setup_logging(level: str = "INFO") -> None:
    """Configure logging for the script."""
    logging.basicConfig(
        level=getattr(logging, level.upper()),
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    )


def read_station_ids(csv_path: str) -> List[str]:
    """
    Read station IDs from the input CSV file.

    Args:
        csv_path: Path to the input CSV file

    Returns:
        List of station ID strings
    """
    station_ids = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            # Extract NOAA ID from column named "NOAA ID"
            station_id = row.get("NOAA ID", "").strip()
            if station_id:
                station_ids.append(station_id)
    return station_ids


def fetch_datum_values(
    station_data: Dict, meta_data_api: str
) -> Dict[str, Optional[float]]:
    """
    Fetch datum values for a station from the CO-OPS API.

    Args:
        station_data: Station metadata dictionary from the API
        meta_data_api: Base URL for the CO-OPS metadata API

    Returns:
        Dictionary mapping datum names to their values (in meters relative to STND),
        e.g., {'MHHW': 1.255, 'MLLW': 0.697, 'MSL': 0.949}
    """
    datums = {}
    try:
        if "datums" not in station_data or "self" not in station_data["datums"]:
            LOG.warning(f"No datums endpoint for station {station_data.get('id', 'unknown')}")
            return datums

        datum_url = station_data["datums"]["self"]
        metric_params = {"units": "metric"}
        resp = requests.get(datum_url, params=metric_params)
        resp.raise_for_status()
        datum_data = resp.json()

        for datum in datum_data.get("datums", []):
            datum_name = datum.get("name")
            datum_value = datum.get("value")
            if datum_name and datum_value is not None:
                try:
                    datums[datum_name] = float(datum_value)
                except (ValueError, TypeError):
                    LOG.warning(
                        f"Invalid datum value for {datum_name}: {datum_value}"
                    )
    except Exception as e:
        LOG.warning(f"Error fetching datum data: {e}")

    return datums


def convert_to_datum(
    value_stnd: Optional[float], target_datum: str, datums: Dict[str, Optional[float]]
) -> Optional[float]:
    """
    Convert a value from STND to a target datum.

    Args:
        value_stnd: Value relative to STND (in meters), or None
        target_datum: Target datum name (e.g., 'MHHW', 'MLLW', 'MSL')
        datums: Dictionary of datum values relative to STND

    Returns:
        Value relative to target datum, or None if conversion not possible
    """
    if value_stnd is None:
        return None

    if target_datum == "STND":
        # Round to 3 decimal places
        return round(value_stnd, 3)

    if target_datum not in datums:
        return None

    datum_value = datums[target_datum]
    if datum_value is None:
        return None

    # Convert from STND to target datum: value_datum = value_stnd - datum_stnd
    converted_value = value_stnd - datum_value
    # Round to 3 decimal places
    return round(converted_value, 3)


def fetch_flood_levels(
    station_id: str, meta_data_api: str, output_datum: str = "STND"
) -> Dict[str, Optional[Union[float, str]]]:
    """
    Fetch flood level thresholds for a single station from the CO-OPS API.

    Args:
        station_id: NOAA station identifier
        meta_data_api: Base URL for the CO-OPS metadata API
        output_datum: Datum to convert flood levels to (default: 'STND')
                     Options: STND, MHHW, MLLW, MSL, etc.

    Returns:
        Dictionary with keys: station_name, nos_minor_m, nos_moderate_m, nos_major_m,
        nws_minor_m, nws_moderate_m, nws_major_m
        Values are floats (in meters, relative to specified datum) or None if not available
        (station_name is a string)
    """
    result = {
        "station_name": None,
        "nos_minor_m": None,
        "nos_moderate_m": None,
        "nos_major_m": None,
        "nws_minor_m": None,
        "nws_moderate_m": None,
        "nws_major_m": None,
    }

    try:
        # Fetch station metadata
        station_url = urljoin(meta_data_api, f"stations/{station_id}.json")
        resp = requests.get(station_url)
        resp.raise_for_status()
        station_data = resp.json()["stations"][0]

        # Extract station name
        result["station_name"] = station_data.get("name", "")

        # Fetch datum values if we need to convert
        datums = {}
        if output_datum != "STND":
            datums = fetch_datum_values(station_data, meta_data_api)
            if output_datum not in datums:
                LOG.warning(
                    f"Datum {output_datum} not available for station {station_id}, "
                    f"available datums: {list(datums.keys())}"
                )

        # Fetch flood levels (always returned relative to STND)
        if "floodlevels" not in station_data or "self" not in station_data["floodlevels"]:
            LOG.warning(f"No floodlevels endpoint for station {station_id}")
            return result

        floodlevels_url = station_data["floodlevels"]["self"]
        metric_params = {"units": "metric"}
        resp = requests.get(floodlevels_url, params=metric_params)
        resp.raise_for_status()
        floodlevels_data = resp.json()

        # Extract NOS and NWS thresholds and convert to target datum
        for source in ["nos", "nws"]:
            for level in ["minor", "moderate", "major"]:
                api_key = f"{source}_{level}"
                result_key = f"{source}_{level}_m"
                value = floodlevels_data.get(api_key)
                if value is not None:
                    try:
                        value_stnd = float(value)
                        # Convert from STND to target datum
                        value_converted = convert_to_datum(value_stnd, output_datum, datums)
                        # Round to 3 decimal places (also handles STND case)
                        if value_converted is not None:
                            result[result_key] = round(value_converted, 3)
                        else:
                            result[result_key] = None
                    except (ValueError, TypeError):
                        LOG.warning(
                            f"Invalid value for {api_key} for station {station_id}: {value}"
                        )

    except requests.HTTPError as e:
        LOG.warning(f"HTTP error fetching data for station {station_id}: {e}")
    except KeyError as e:
        LOG.warning(f"Missing expected key in API response for station {station_id}: {e}")
    except Exception as e:
        LOG.error(f"Unexpected error fetching data for station {station_id}: {e}")

    return result


def write_output_csv(
    output_path: str, station_data: List[Dict[str, Optional[float]]], datum: str = "STND"
) -> None:
    """
    Write the output CSV file with all threshold data.

    Args:
        output_path: Path to the output CSV file
        station_data: List of dictionaries, each containing station_id and threshold values
        datum: Datum that the values are relative to (for documentation in output)
    """
    fieldnames = [
        "station_id",
        "station_name",
        "nos_minor_m",
        "nos_moderate_m",
        "nos_major_m",
        "nws_minor_m",
        "nws_moderate_m",
        "nws_major_m",
    ]

    with open(output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in station_data:
            writer.writerow(row)
    
    # Add a comment line at the end to document the datum
    if datum != "STND":
        with open(output_path, "a", encoding="utf-8") as f:
            f.write(f"\n# All values are in meters, relative to {datum} datum\n")


def main() -> int:
    """Main entry point for the script."""
    parser = argparse.ArgumentParser(
        description=(
            "Fetch NOS and NWS flood thresholds from CO-OPS API for tide stations "
            "(downstream default: NWS; missing NWS kept missing)."
        )
    )
    parser.add_argument(
        "--input",
        type=str,
        default="stations.csv",
        help="Path to input CSV file with station IDs (default: stations.csv)",
    )
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help="Path to output CSV file (default: flood_thresholds_{datum}.csv)",
    )
    parser.add_argument(
        "--log-level",
        type=str,
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Logging level (default: INFO)",
    )
    parser.add_argument(
        "--datum",
        type=str,
        default="STND",
        help=(
            "Datum to convert flood levels to (default: STND). "
            "Options: STND, MHHW, MLLW, MSL, MHW, MLW, MTL, NAVD, etc. "
            "Note: Flood levels are always fetched relative to STND from the API, "
            "then converted to the specified datum if different."
        ),
    )

    args = parser.parse_args()

    setup_logging(args.log_level)

    # Set default output filename with datum suffix if not specified
    if args.output is None:
        args.output = f"flood_thresholds_{args.datum}.csv"

    # Get API URL from environment or use default
    meta_data_api = os.environ.get(
        "COOPS_META_DATA_API",
        "https://tidesandcurrents.noaa.gov/mdapi/latest/webapi/",
    )

    LOG.info(f"Reading station IDs from {args.input}")
    try:
        station_ids = read_station_ids(args.input)
    except FileNotFoundError:
        LOG.error(f"Input file not found: {args.input}")
        return 1
    except Exception as e:
        LOG.error(f"Error reading input file: {e}")
        return 1

    LOG.info(f"Found {len(station_ids)} station IDs")
    LOG.info(f"Output datum: {args.datum}")

    # Fetch flood levels for each station
    station_data = []
    for i, station_id in enumerate(station_ids, 1):
        LOG.info(f"Processing station {i}/{len(station_ids)}: {station_id}")
        thresholds = fetch_flood_levels(station_id, meta_data_api, args.datum)
        thresholds["station_id"] = station_id
        station_data.append(thresholds)

    # Guard against writing an all-empty output (e.g., when network/DNS fails).
    threshold_keys = [
        "nos_minor_m",
        "nos_moderate_m",
        "nos_major_m",
        "nws_minor_m",
        "nws_moderate_m",
        "nws_major_m",
    ]
    n_success = sum(
        1
        for row in station_data
        if any(row.get(k) is not None for k in threshold_keys)
        or bool((row.get("station_name") or "").strip())
    )
    if n_success == 0:
        LOG.error(
            "No station thresholds were fetched successfully. "
            "Refusing to write an all-empty output CSV. "
            "Check network access and COOPS_META_DATA_API."
        )
        return 2

    # Write output CSV
    LOG.info(f"Writing output to {args.output}")
    try:
        write_output_csv(args.output, station_data, args.datum)
    except Exception as e:
        LOG.error(f"Error writing output file: {e}")
        return 1

    LOG.info(f"Successfully processed {len(station_data)} stations")
    if args.datum != "STND":
        LOG.info(f"All flood levels converted to {args.datum} datum")
    return 0


if __name__ == "__main__":
    sys.exit(main())
