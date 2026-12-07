import csv
import io
from pathlib import Path
from typing import Union
from urllib.parse import urlencode
from urllib.request import Request, urlopen


CSV_PATH = "phagedive_data.csv"
PHAGEDIVE_CSV_URL = "https://phagedive.dsmz.de/advsearch/csv"


def download_phagedive_csv(output_path: Union[str, Path] = CSV_PATH) -> str:
    """Download PhageDive records with host species into a CSV file."""
    params = urlencode(
        [
            ("fg[1][gc]", "AND"),
            ("fg[1][fl][1][fd]", "Host species"),
            ("fg[1][fl][1][fo]", "contains"),
            ("fg[1][fl][1][fv]", "*"),
            ("fg[1][fl][1][fvd]", "host-host_species-6"),
        ]
    )
    request = Request(
        f"{PHAGEDIVE_CSV_URL}?{params}",
        headers={"User-Agent": "ResiScan"},
    )

    print("Connecting to PhageDive to download dataset...")
    with urlopen(request, timeout=60) as response:
        content = response.read()

    # PhageDive puts an informational line before the actual CSV header.
    rows = csv.reader(io.StringIO(content.decode("utf-8-sig")))
    next(rows, None)
    headers = next((row for row in rows if row), [])
    if not {"ID", "Name", "Host species"}.issubset(headers):
        raise ValueError("PhageDive returned an unexpected CSV format.")

    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    print(f"Dataset successfully saved to {path}")
    return str(path)


if __name__ == "__main__":
    download_phagedive_csv()
