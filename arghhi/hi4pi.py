"""Cielo di riferimento: survey HI4PI (HI4PI Collaboration 2016, A&A 594, A116).

I cubi sono a tasselli di 20 x 20 gradi in proiezione CAR galattica: lettera = latitudine
(A = -80 ... E = 0 ... I = +80), numero = longitudine (01 = 10 gradi, passo 20).
Se in cache c'e' gia' il cubo CAR_xx.fits completo viene usato quello.
Di ogni tassello si scarica solo l'intervallo di velocita' utile, mediato a pixel di
20 primi: per un fascio di circa 15 gradi e' ampiamente sufficiente.
"""
import re
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord

BASE_URL = "https://vizier.cfa.harvard.edu/vizier/ftp/cats/more/HI4PI/CUBES/GAL/CAR"
V_LIMIT_KMS = 160.0
BEAM_TRUNCATION = 2.0  # il fascio gaussiano e' troncato a 2 sigma
SPATIAL_BIN = 4
PIXEL_DEG = 1 / 12


def tile_name(l_deg, b_deg):
    letter = "ABCDEFGHI"[int(np.clip((b_deg + 90) // 20, 0, 8))]
    return f"{letter}{int((l_deg % 360) // 20) + 1:02d}"


def _unit(lon_deg, lat_deg):
    lon, lat = np.radians(lon_deg), np.radians(lat_deg)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def tiles_for(l_deg, b_deg, radius_deg):
    """Nomi dei tasselli che toccano un cerchio di raggio dato attorno ai punti (l, b)."""
    lg, bg = np.meshgrid(np.arange(0.5, 360, 2.0), np.arange(-89, 90, 2.0))
    points = _unit(lg.ravel(), bg.ravel())
    centres = _unit(np.atleast_1d(l_deg), np.atleast_1d(b_deg))
    near = (points @ centres.T).max(axis=1) >= np.cos(np.radians(radius_deg))
    return sorted({tile_name(l, b) for l, b in zip(lg.ravel()[near], bg.ravel()[near])})


def _read_header(url):
    """Header FITS letto con richieste parziali. Restituisce (chiavi, byte di inizio dati)."""
    text = ""
    for block in range(10):
        text += _get_range(url, block * 2880, 2880).decode("ascii")
        cards = [text[i:i + 80] for i in range(0, len(text), 80)]
        if any(c.startswith("END     ") for c in cards):
            keys = {}
            for card in cards:
                m = re.match(r"([A-Z0-9_-]+)\s*=\s*('[^']*'|[^/]+)", card)
                if m:
                    keys[m.group(1)] = m.group(2).strip().strip("'").strip()
            return keys, (block + 1) * 2880
    raise ValueError(f"header FITS non valido: {url}")


def _get_range(url, start, length):
    """Legge un intervallo di byte da un URL oppure da un file locale."""
    if isinstance(url, Path):
        with url.open("rb") as f:
            f.seek(start)
            return f.read(length)
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + length - 1}",
                                                   "User-Agent": "arghhi"})
    with urllib.request.urlopen(request, timeout=300) as response:
        if response.status != 206:
            raise IOError(f"il server non supporta richieste parziali: {url}")
        return response.read()


def fetch_tile(name, cache_dir, log=print):
    """Scarica (una sola volta) un tassello ridotto e lo salva in .npz."""
    out = Path(cache_dir) / f"CAR_{name}.npz"
    if out.exists():
        return out
    local = Path(cache_dir) / f"CAR_{name}.fits"
    if local.exists():
        url = local
        log(f"leggo HI4PI {name} dal file locale ...")
    else:
        url = f"{BASE_URL}/CAR_{name}.fits"
        log(f"scarico HI4PI {name} ...")
    h, data_start = _read_header(url)
    nx, ny, nv = (int(h[f"NAXIS{i}"]) for i in (1, 2, 3))
    bitpix = int(h["BITPIX"])
    dtype = {-32: ">f4", 16: ">i2", 32: ">i4"}[bitpix]
    k = np.arange(nv)
    v = ((k + 1 - float(h["CRPIX3"])) * float(h["CDELT3"]) + float(h.get("CRVAL3", 0))) / 1000
    sel = np.flatnonzero(np.abs(v) <= V_LIMIT_KMS)
    plane = nx * ny * abs(bitpix) // 8
    raw = _get_range(url, data_start + sel[0] * plane, sel.size * plane)
    values = np.frombuffer(raw, dtype=dtype).reshape(sel.size, ny, nx)
    cube = values.astype(np.float32) * float(h.get("BSCALE", 1)) + float(h.get("BZERO", 0))
    if "BLANK" in h and bitpix > 0:
        cube[values == int(h["BLANK"])] = 0
    cube = np.nan_to_num(cube)

    l0 = float(h["CRVAL1"])
    lon = l0 + (np.arange(nx) + 1 - float(h["CRPIX1"])) * float(h["CDELT1"])
    lat = (np.arange(ny) + 1 - float(h["CRPIX2"])) * float(h["CDELT2"])
    b0 = -80 + 20 * "ABCDEFGHI".index(name[0])
    # solo il quadrato 20x20 proprio del tassello: niente doppi conteggi nelle sovrapposizioni
    ix = np.flatnonzero(np.abs(lon - l0) < 10)[:240]
    iy = np.flatnonzero(np.abs(lat - b0) < 10)[:240]
    cube = cube[:, iy[:, None], ix[None, :]]
    n = SPATIAL_BIN
    ny2, nx2 = iy.size // n, ix.size // n
    cube = cube[:, :ny2 * n, :nx2 * n].reshape(sel.size, ny2, n, nx2, n).mean(axis=(2, 4))
    lon = lon[ix][:nx2 * n].reshape(nx2, n).mean(axis=1)
    lat = lat[iy][:ny2 * n].reshape(ny2, n).mean(axis=1)

    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp.npz")
    np.savez(tmp, cube=cube.astype(np.float32), v=v[sel], lon=lon % 360, lat=lat)
    tmp.replace(out)
    return out


def beam_spectra(tile_paths, l_deg, b_deg, fwhm_deg):
    """Spettri di brillanza (K) visti da un fascio gaussiano centrato in ogni (l, b).

    Restituisce (v, spettri [n_punti, n_v], copertura del fascio fra 0 e 1).
    """
    centres = _unit(np.atleast_1d(l_deg), np.atleast_1d(b_deg))
    sigma = np.radians(fwhm_deg) / 2.3548
    total = den = v = None
    pixel_area_deg2 = (PIXEL_DEG * SPATIAL_BIN) ** 2
    for path in tile_paths:
        with np.load(path) as z:
            cube, v, lon, lat = z["cube"], z["v"], z["lon"], z["lat"]
        lg, lb = np.meshgrid(lon, lat)
        dist = np.arccos(np.clip(centres @ _unit(lg.ravel(), lb.ravel()).T, -1, 1))
        weight = np.exp(-0.5 * (dist / sigma) ** 2) * np.cos(np.radians(lb.ravel()))
        weight[dist > BEAM_TRUNCATION * sigma] = 0
        part = weight @ cube.reshape(len(v), -1).T
        total = part if total is None else total + part
        den = weight.sum(axis=1) if den is None else den + weight.sum(axis=1)
    sigma_deg = fwhm_deg / 2.3548
    ideal = 2 * np.pi * sigma_deg ** 2 * (1 - np.exp(-BEAM_TRUNCATION ** 2 / 2)) / pixel_area_deg2
    return v, total / np.maximum(den, 1e-12)[:, None], den / ideal


class SkyModel:
    """Spettri HI4PI convoluti col fascio su una griglia (ra, dec), poi interpolati.

    Per un puntamento fisso la griglia equatoriale rende immediato provare altri az/el.
    """

    def __init__(self, ra_range, dec_range, fwhm_deg, cache_dir, step_deg=2.0, log=print):
        self.ra = np.arange(ra_range[0], ra_range[1] + step_deg, step_deg)
        self.dec = np.arange(dec_range[0], dec_range[1] + step_deg, step_deg)
        ra, dec = np.meshgrid(self.ra, self.dec, indexing="ij")
        gal = SkyCoord(ra=ra.ravel() % 360 * u.deg, dec=dec.ravel() * u.deg, frame="icrs").galactic
        l, b = gal.l.deg, gal.b.deg
        names = tiles_for(l, b, BEAM_TRUNCATION * fwhm_deg / 2.3548)
        log(f"tasselli HI4PI necessari: {len(names)}")
        with ThreadPoolExecutor(max_workers=8) as pool:
            paths = list(pool.map(lambda n: fetch_tile(n, cache_dir, log), names))
        self.v, spectra, cover = beam_spectra(paths, l, b, fwhm_deg)
        self.min_coverage = float(cover.min())
        self.cube = spectra.reshape(self.ra.size, self.dec.size, -1).astype(np.float32)

    def spectra(self, ra_deg, dec_deg, v_out):
        """Spettri [n, len(v_out)] per le direzioni richieste (interpolazione bilineare)."""
        ra = np.asarray(ra_deg, float)
        mid = 0.5 * (self.ra[0] + self.ra[-1])
        ra = (ra - mid + 180) % 360 - 180 + mid
        fi = np.interp(ra, self.ra, np.arange(self.ra.size))
        fj = np.interp(np.asarray(dec_deg, float), self.dec, np.arange(self.dec.size))
        i = np.minimum(fi.astype(int), self.ra.size - 2)
        j = np.minimum(fj.astype(int), self.dec.size - 2)
        a, c = (fi - i)[:, None], (fj - j)[:, None]
        s = ((1 - a) * (1 - c) * self.cube[i, j] + a * (1 - c) * self.cube[i + 1, j]
             + (1 - a) * c * self.cube[i, j + 1] + a * c * self.cube[i + 1, j + 1])
        return np.array([np.interp(v_out, self.v, row) for row in s])
