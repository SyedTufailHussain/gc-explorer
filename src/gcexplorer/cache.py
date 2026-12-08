# download files once into data/

from pathlib import Path

import requests

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def cached_download(url, filename, timeout=300):
    DATA_DIR.mkdir(exist_ok=True)
    path = DATA_DIR / filename
    if path.exists() and path.stat().st_size > 0:
        return path
    print(f"downloading {url}")
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        tmp = path.with_suffix(path.suffix + ".part")
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
        tmp.replace(path)
    return path
