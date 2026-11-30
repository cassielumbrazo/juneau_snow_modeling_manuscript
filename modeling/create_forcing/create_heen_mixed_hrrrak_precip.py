"""Create a HEEN mixed-forcing sensitivity case with HRRR-AK precipitation."""

import argparse
import math
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
INPUT = REPO / "modeling/sites/heen/input"
MIXED_CASE = "met_hrrrak_lapserate_WY2020-WY2022"
HRRR_CASE = "hrrrak_lapserate_WY2020-WY2025"
STATION = "met_hrrrak_lapserate_heen_WY2020-WY2022"
CANDIDATE = "met_hrrrak_lapserate_hrrrak_precip_heen_WY2020-WY2022"


def read_smet(path):
    header, marker, body = path.read_text().partition("[DATA]\n")
    if not marker:
        raise ValueError(f"Missing SMET data marker in {path}")
    fields = next(line for line in header.splitlines() if line.startswith("fields"))
    columns = fields.split("=", 1)[1].split()
    return header, columns.index("PSUM"), body.splitlines()


def create_forcing(output):
    header, mixed_column, mixed_rows = read_smet(INPUT / MIXED_CASE / f"{STATION}.smet")
    _, hrrr_column, hrrr_rows = read_smet(
        INPUT / HRRR_CASE / "hrrrak_lapserate_heen_WY2020-WY2025.smet"
    )

    hrrr_precip = {}
    for row in hrrr_rows:
        fields = row.split()
        time = fields[0]
        if time in hrrr_precip:
            raise ValueError(f"Duplicate HRRR-AK timestamp {time}")
        hrrr_precip[time] = fields[hrrr_column]

    revised_rows = []
    changed = 0
    original_mm = revised_mm = 0.0
    for row in mixed_rows:
        fields = row.split()
        time = fields[0]
        value = hrrr_precip.get(time)
        if value is None or not math.isfinite(float(value)) or float(value) < 0:
            raise ValueError(f"Missing or invalid HRRR-AK precipitation at {time}")
        old_value = float(fields[mixed_column])
        new_value = float(value)
        changed += old_value != new_value
        original_mm += old_value
        revised_mm += new_value
        fields[mixed_column] = value
        revised_rows.append(" ".join(fields))

    source = (
        "source           = MET TA, RH, and PS with HRRR-AK gap fills; "
        "HRRR-AK PSUM, wind, and radiation; "
        "HRRR-AK TA fill lapse-rate corrected to site elevation"
    )
    header = "\n".join(
        source if line.startswith("source ") else line.replace(STATION, CANDIDATE)
        for line in header.splitlines()
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as stream:
        stream.write(header + "\n[DATA]\n" + "\n".join(revised_rows) + "\n")
    print(f"{output}\n{changed:,} of {len(revised_rows):,} hours changed")
    print(f"Total precipitation: {original_mm:,.1f} mm → {revised_mm:,.1f} mm")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=INPUT / "met_hrrrak_lapserate_hrrrak_precip_WY2020-WY2022" / f"{CANDIDATE}.smet",
        help="Write to a new SMET path.",
    )
    create_forcing(parser.parse_args().output)
