"""Cluster parameters from Harris (1996, 2010 ed.), read from mwgc.dat.
The file has 3 fixed-width parts: positions / reddening+dist. mod. / structure (r_c, r_h).
"""

from dataclasses import dataclass

from astropy.coordinates import SkyCoord
import astropy.units as u

from .cache import cached_download

HARRIS_URL = "https://physics.mcmaster.ca/~harris/mwgc.dat"


@dataclass
class Cluster:
    name: str          # e.g. 'NGC 6397'
    hugs_id: str       # e.g. 'ngc6397' (name used by the HUGS archive)
    coord: SkyCoord    # cluster centre
    ebv: float         # reddening E(B-V)
    dist_mod_v: float  # apparent visual distance modulus (m-M)_V
    r_core_arcmin: float
    r_half_arcmin: float

    @property
    def true_dist_mod(self):
        # (m-M)_0 = (m-M)_V - 3.1 E(B-V)
        return self.dist_mod_v - 3.1 * self.ebv

    @property
    def distance_kpc(self):
        return 10 ** (self.true_dist_mod / 5 + 1) / 1000


def hugs_id_from_name(name):
    # HUGS pads to 4 digits: NGC 362 -> ngc0362
    key = name.replace(" ", "").lower()
    if key.startswith("ngc"):
        return "ngc" + key[3:].zfill(4)
    return key


def _norm(s):
    return s.replace(" ", "").upper()


def _find_row(lines, start, stop, name):
    for line in lines[start:stop]:
        if _norm(line[:12]) == _norm(name):
            return line
    raise ValueError(f"{name!r} not found in the Harris catalogue")


def _float(text):
    text = text.strip()
    return float(text) if text else float("nan")


def get_cluster(name):
    path = cached_download(HARRIS_URL, "mwgc.dat")
    lines = path.read_text().splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip().startswith("Part ")]
    p1, p2, p3 = starts[:3]

    row1 = _find_row(lines, p1, p2, name)
    row2 = _find_row(lines, p2, p3, name)
    row3 = _find_row(lines, p3, len(lines), name)

    # column positions checked by hand against the file
    coord = SkyCoord(row1[25:36], row1[38:49], unit=(u.hourangle, u.deg))
    return Cluster(
        name=name,
        hugs_id=hugs_id_from_name(name),
        coord=coord,
        ebv=_float(row2[21:28]),
        dist_mod_v=_float(row2[34:40]),
        r_core_arcmin=_float(row3[58:64]),
        r_half_arcmin=_float(row3[64:70]),
    )
