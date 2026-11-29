"""Mappa della traccia sul cielo ottico (ESA Gaia DR3) con alcuni oggetti notevoli."""
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Ellipse  # noqa: E402
from matplotlib.patheffects import withStroke  # noqa: E402

from .analysis import is_suspect  # noqa: E402

HIPS_URL = "https://alasky.cds.unistra.fr/hips-image-services/hips2fits"
HIPS_ID = "CDS/P/DM/flux-color-Rp-G-Bp/I/355/gaiadr3"
CREDIT = "Sfondo: ESA/Gaia/DPAC (DR3); HiPS CDS, CNRS/Univ. Strasburgo, ODbL 1.0"

# tipo: (simbolo, colore, etichetta in legenda)
KINDS = {"star": ("*", "#ffffff", "stella"),
         "radio": ("D", "#5fe3ff", "radiosorgente"),
         "pulsar": ("X", "#ff7bd5", "pulsar"),
         "nebula": ("o", "#8dff8a", "nebulosa o ammasso")}

# nome, tipo, l, b (gradi, da SIMBAD), spostamento dell'etichetta in punti
OBJECTS = [
    ("Vega", "star", 67.45, 19.24, (7, 2)),
    ("Altair", "star", 47.74, -8.91, (7, -3)),
    ("Deneb", "star", 84.28, 2.00, (-8, -12)),
    ("Albireo", "star", 62.11, 4.57, (-14, -3)),
    ("Enif", "star", 65.57, -31.46, (7, 2)),
    ("Cygnus A", "radio", 76.19, 5.76, (-14, 8)),
    ("Cygnus X", "radio", 79.50, 1.00, (6, -13)),
    ("W51", "radio", 49.14, -0.60, (2, -13)),
    ("W49", "radio", 43.20, 0.00, (5, 5)),
    ("SS 433 / W50", "radio", 39.69, -2.24, (4, -12)),
    ("PSR B1919+21\n(prima pulsar)", "pulsar", 55.78, 3.50, (-11, 20)),
    ("PSR B1913+16\n(Hulse-Taylor)", "pulsar", 49.97, 2.12, (0, 10)),
    ("Nebulosa Velo", "nebula", 73.98, -8.56, (6, -11)),
    ("M27", "nebula", 60.84, -3.70, (6, -10)),
    ("M57", "nebula", 63.17, 13.98, (7, -3)),
    ("M71", "nebula", 56.75, -4.56, (6, -11)),
    ("M15", "nebula", 65.01, -27.31, (7, -3)),
    ("M2", "nebula", 53.37, -35.77, (7, -3)),
]


def fetch_background(l_center, size_deg, cache_dir, pixels=1800):
    """Scarica (una sola volta) un quadrato di cielo in coordinate galattiche, centrato su b = 0."""
    out = Path(cache_dir) / f"gaia_l{l_center:.0f}_{size_deg:.0f}deg.jpg"
    if out.exists():
        return out
    centre = SkyCoord(l=l_center * u.deg, b=0 * u.deg, frame="galactic").icrs
    query = urllib.parse.urlencode(dict(hips=HIPS_ID, width=pixels, height=pixels, projection="CAR",
                                        coordsys="galactic", fov=size_deg, format="jpg",
                                        ra=f"{centre.ra.deg:.5f}", dec=f"{centre.dec.deg:.5f}"))
    request = urllib.request.Request(f"{HIPS_URL}?{query}", headers={"User-Agent": "arghhi"})
    with urllib.request.urlopen(request, timeout=300) as response:
        content = response.read()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(content)
    return out


def sky_map(result, blocks, out, cfg, cache_dir=None, log=print):
    """Traccia del puntamento. Con cache_dir = None (offline) lo sfondo e' nero."""
    tz = ZoneInfo(cfg.timezone)
    l = np.degrees(np.unwrap(np.radians(result["l"])))
    b = result["b"]
    radius = cfg.beam_fwhm_deg / 2
    l_lo, l_hi = l.min() - 20, l.max() + 20
    b_lo, b_hi = b.min() - 12, b.max() + 14

    fig, ax = plt.subplots(figsize=(12, 12 * (b_hi - b_lo) / (l_hi - l_lo) + 1))
    ax.set_facecolor("#05070d")
    if cache_dir is not None:
        l_center = round((l_lo + l_hi) / 2)
        size = float(np.ceil(max(l_hi - l_lo, 2 * max(abs(b_lo), abs(b_hi))) + 2))
        try:
            image = plt.imread(fetch_background(l_center, size, cache_dir))
        except OSError as exc:
            log(f"ATTENZIONE: sfondo del cielo non disponibile ({exc})")
        else:
            half = size / 2
            # l cresce verso sinistra, come nelle carte astronomiche
            ax.imshow((image * 0.75).astype(image.dtype), origin="upper",
                      extent=[l_center + half, l_center - half, -half, half])
            ax.text(0.995, 0.005, CREDIT, transform=ax.transAxes, color="white", fontsize=7,
                    ha="right", va="bottom", path_effects=[withStroke(linewidth=2, foreground="black")])
    ax.set_xlim(l_hi, l_lo)
    ax.set_ylim(b_lo, b_hi)
    ax.set_aspect("equal")
    halo = [withStroke(linewidth=2.5, foreground="black")]
    ax.axhline(0, color="white", lw=.7, ls=":", alpha=.8)

    # fascio all'inizio, al passaggio sul piano e alla fine
    for i in sorted({0, int(np.abs(b).argmin()), len(b) - 1}):
        width = 2 * radius / np.cos(np.radians(b[i]))
        ax.add_patch(Ellipse((l[i], b[i]), width, 2 * radius, fc="none", ec="#ffd54a", lw=1.3, ls="--"))

    ax.plot(l, b, color="#ffd54a", lw=2.5, path_effects=halo, label="centro del fascio")
    bad = np.array([is_suspect(t, cfg) for t in result["t"]])
    if bad.any():
        ax.plot(np.where(bad, l, np.nan), np.where(bad, b, np.nan), color="#ff5a4f", lw=3,
                label="intervallo disturbato")

    t = result["t"]
    for tick in np.arange(np.ceil(t[0] / 1800) * 1800, t[-1], 1800):
        i = int(np.abs(t - tick).argmin())
        ax.plot(l[i], b[i], "o", ms=5, color="#ffd54a", mec="black")
        ax.annotate(datetime.fromtimestamp(tick, tz).strftime("%H:%M"), (l[i], b[i]),
                    xytext=(-34, -9), textcoords="offset points", color="#ffd54a", fontsize=8,
                    path_effects=halo)

    seen = set()
    for name, kind, ol, ob, offset in OBJECTS:
        ol += 360 * np.round((l.mean() - ol) / 360)
        if not (l_lo + 1 < ol < l_hi - 1 and b_lo + 1 < ob < b_hi - 1):
            continue
        marker, color, label = KINDS[kind]
        ax.plot(ol, ob, marker, ms=11 if kind == "star" else 7, color=color, mec="black", ls="none",
                label=None if kind in seen else label)
        seen.add(kind)
        ax.annotate(name, (ol, ob), xytext=offset, textcoords="offset points", color=color,
                    fontsize=8, path_effects=halo, ha="right" if offset[0] < -10 else "left")

    ax.set_xlabel("longitudine galattica l (gradi)")
    ax.set_ylabel("latitudine galattica b (gradi)")
    day = datetime.fromtimestamp(t[0], tz).strftime("%d/%m/%Y")
    ax.set_title(f"Drift scan del {day}: az {cfg.az_deg:g}, el {cfg.el_deg:g}; "
                 f"cerchi = fascio a meta' potenza ({cfg.beam_fwhm_deg:.1f} gradi)")
    ax.legend(loc="upper left", fontsize=8, facecolor="#10131c", labelcolor="white", framealpha=.85)
    fig.savefig(Path(out) / "05_traccia_galattica.png", dpi=160, bbox_inches="tight")
    plt.close(fig)
