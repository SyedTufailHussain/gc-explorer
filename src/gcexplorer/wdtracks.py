"""Montreal WD cooling tracks (Bedard+2020), DA block of Table_Mass_<M>.

No HST filters in these tables, so V and I are used for F606W and F814W.
Probably ~0.1 mag off in colour - fine as a guide, not for fitting.
"""

import numpy as np
import pandas as pd

from .cache import cached_download

BASE_URL = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables"

# Extinction per unit E(B-V) (Schlegel et al. 1998, Table 6: Landolt V and I)
R_V, R_I = 3.315, 1.940


def load_track(mass):
    fname = f"Table_Mass_{mass:.2f}"
    path = cached_download(f"{BASE_URL}/{fname}", fname)
    lines = path.read_text().splitlines()
    n_rows = int(lines[0].split()[0])  # rows in the DA block
    header = lines[1].split()
    rows = [list(map(float, l.split())) for l in lines[2:2 + n_rows]]
    data = np.array(rows)
    out = pd.DataFrame({
        "Teff": data[:, header.index("Teff")],
        "logg": data[:, header.index("log")],   # 'log g' is split in the header, so -1 after it
        "Mbol": data[:, header.index("Mbol") - 1],
        "V": data[:, header.index("V") - 1],
        "I": data[:, header.index("I") - 1],
        "age_yr": data[:, -1],
    })
    return out


def apparent_track(track, true_dist_mod, ebv):
    v = track["V"] + true_dist_mod + R_V * ebv
    i = track["I"] + true_dist_mod + R_I * ebv
    return v.values, (v - i).values
