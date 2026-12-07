"""Archivio leggero delle osservazioni e mappe che si completano nel tempo.

Ogni osservazione e' un solo file mappe/dati/<id>.csv: righe di intestazione "# chiave: valore",
poi un profilo per riga (temperatura d'antenna in K su una griglia di velocita' LSR comune).
Per aggiungere o togliere un'osservazione basta aggiungere o togliere il suo file.

Uso:  python -m arghhi.mappe            ricostruisce le mappe dai file presenti
      python -m arghhi raw --aggiungi-mappa   aggiunge l'osservazione appena elaborata
"""
import argparse
import csv
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.patheffects import withStroke  # noqa: E402

from . import __version__  # noqa: E402
from .analysis import R0_KPC, is_suspect, radial_velocity  # noqa: E402
from .sessione import session_id  # noqa: E402

V_GRID = np.arange(-200.0, 201.0)

# Oggetti di riferimento: nome, longitudine (gradi), distanza (kpc), spostamento etichetta (punti).
# Distanze indicative dalla letteratura: servono solo a orientarsi.
LANDMARKS = [
    ("Nebulosa Velo", 74.0, 0.74, (-44, -34)),
    ("Nord America (NGC 7000)", 85.2, 0.8, (22, 34)),
    ("Cygnus X", 79.5, 1.4, (44, 16)),
    ("Cygnus X-1", 71.3, 2.2, (12, -20)),
    ("W3", 133.9, 2.0, (5, 3)),
    ("Cas A", 111.7, 3.4, (5, 3)),
    ("Nebulosa del Granchio", 184.6, 2.0, (6, 0)),
    ("Orione", 209.0, 0.41, (-6, 4)),
    ("SS 433", 39.7, 5.5, (-6, -3)),
    ("W51", 49.5, 5.4, (7, 2)),
    ("W49", 43.2, 11.1, (7, -3)),
]
# costellazioni lungo il piano galattico, come direzioni viste dal Sole
CONSTELLATIONS = [("Sagittario", 5), ("Aquila", 45), ("Cigno", 80), ("Cassiopea", 120), ("Perseo", 150),
                  ("Auriga", 175), ("Orione / Gemelli", 200), ("Cane Maggiore", 235), ("Vele", 265)]
COLUMNS = ["ora_utc", "l_deg", "b_deg", "ra_deg", "dec_deg", "qualita"]
OK = "ok"


@dataclass
class Observation:
    meta: dict
    rows: list          # un dizionario per profilo (colonne di COLUMNS)
    profiles: np.ndarray  # [n_profili, len(V_GRID)] in K, NaN dove non misurato

    @property
    def beam(self):
        return float(self.meta["fascio_fwhm_gradi"])


# ---------------------------------------------------------------- archivio
def write_csv(path, meta, blocks, result, cfg):
    """Scrive (o sostituisce) un file di osservazione: righe di intestazione da meta, poi i profili."""
    v = result["v"]
    low, high = cfg.map_velocity_limits_kms or (v[0], v[-1])
    inside = (V_GRID >= max(v[0], low)) & (V_GRID <= min(v[-1], high))

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        for key, value in meta.items():
            f.write(f"# {key}: {value}\n")
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(COLUMNS + [f"v{x:.0f}" for x in V_GRID])
        for block in blocks:
            values = np.where(inside, np.interp(V_GRID, v, block["profile"] * cfg.tsys_k), np.nan)
            stamp = datetime.fromtimestamp(block["t"], timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            quality = "disturbato" if is_suspect(block["t"], cfg) else OK
            writer.writerow([stamp, f"{block['l']:.2f}", f"{block['b']:.2f}", f"{block['ra']:.2f}",
                             f"{block['dec']:.2f}", quality]
                            + ["" if np.isnan(x) else f"{x:.2f}" for x in values])
    return path


def add_observation(result, blocks, comparison, cfg, root="mappe"):
    """Scrive (o sostituisce) il file dell'osservazione. Restituisce il percorso."""
    if not cfg.tsys_k:
        raise ValueError("per le mappe serve la Tsys misurata: sezione [calibration] di config.toml")
    obs_id = session_id(result["t"][0] - result.get("tint", 0) / 2, cfg.timezone)
    meta = dict(id=obs_id, sito=cfg.site_name, azimut_gradi=cfg.az_deg, elevazione_gradi=cfg.el_deg,
                fascio_fwhm_gradi=round(cfg.beam_fwhm_deg, 2), tsys_k=cfg.tsys_k, tsys_origine=cfg.tsys_source,
                riferimento_corretto_con_hi4pi=result["off_corrected"],
                correlazione_hi4pi=f"{comparison['r']:.3f}" if comparison else "",
                efficienza=f"{cfg.tsys_k / comparison['tsys_k']:.3f}" if comparison else "",
                software=f"arghhi {__version__}")
    return write_csv(Path(root) / "dati" / f"{obs_id}.csv", meta, blocks, result, cfg)


def read_observation(path):
    meta, lines = {}, []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            key, _, value = line[1:].partition(":")
            meta[key.strip()] = value.strip()
        elif line:
            lines.append(line)
    reader = csv.reader(lines)
    header = next(reader)
    velocity = np.array([float(h[1:]) for h in header[len(COLUMNS):]])
    if not np.array_equal(velocity, V_GRID):
        raise ValueError(f"{path}: griglia di velocita' diversa da quella dell'archivio")
    rows, profiles = [], []
    for fields in reader:
        row = dict(zip(COLUMNS, fields))
        for key in ("l_deg", "b_deg", "ra_deg", "dec_deg"):
            row[key] = float(row[key])
        rows.append(row)
        profiles.append([float(x) if x else np.nan for x in fields[len(COLUMNS):]])
    return Observation(meta, rows, np.array(profiles))


def load_db(root="mappe"):
    return [read_observation(p) for p in sorted((Path(root) / "dati").glob("*.csv"))]


def good_profiles(observations):
    """Tutti i profili affidabili: (l, b, fascio, profili)."""
    l, b, beam, profiles = [], [], [], []
    for obs in observations:
        for row, profile in zip(obs.rows, obs.profiles):
            if row["qualita"] == OK:
                l.append(row["l_deg"])
                b.append(row["b_deg"])
                beam.append(obs.beam)
                profiles.append(profile)
    return np.array(l), np.array(b), np.array(beam), np.array(profiles)


# ---------------------------------------------------------------- griglie
def _weighted(values, weights):
    """Media pesata ignorando i NaN; values [n, k], weights [m, n] -> [m, k]."""
    valid = np.isfinite(values)
    total = weights @ np.where(valid, values, 0)
    norm = weights @ valid.astype(float)
    return np.divide(total, norm, out=np.full_like(total, np.nan), where=norm > 1e-6)


def sky_grid(l, b, beam, values, step=2.0):
    """Mappa (b, l) di una grandezza per profilo; NaN dove nessun fascio e' passato."""
    lon = np.arange(0, 360, step) + step / 2
    lat = np.arange(-90, 90, step) + step / 2
    lg, bg = np.meshgrid(lon, lat)
    cos_d = (np.sin(np.radians(bg.ravel()))[:, None] * np.sin(np.radians(b))
             + np.cos(np.radians(bg.ravel()))[:, None] * np.cos(np.radians(b))
             * np.cos(np.radians(lg.ravel()[:, None] - l)))
    dist = np.degrees(np.arccos(np.clip(cos_d, -1, 1)))
    weights = np.where(dist <= beam / 2, np.exp(-4 * np.log(2) * (dist / beam) ** 2), 0)
    return lon, lat, _weighted(values[:, None], weights).reshape(lg.shape)


def lv_grid(l, b, beam, profiles, max_abs_b=5.0, step=1.0):
    """Diagramma longitudine-velocita' dai profili vicini al piano."""
    lon = np.arange(0, 360, step) + step / 2
    near = np.abs(b) <= max_abs_b
    if not near.any():
        return lon, np.full((lon.size, V_GRID.size), np.nan)
    delta = (lon[:, None] - l[near] + 180) % 360 - 180
    weights = np.where(np.abs(delta) <= beam[near] / 4, np.exp(-4 * np.log(2) * (delta / (beam[near] / 2)) ** 2), 0)
    return lon, _weighted(profiles[near], weights)


def plane_grid(l, b, beam, profiles, max_abs_b=10.0, size=18.0, step=0.2, with_seen=False):
    """Vista dall'alto del piano galattico per distanza cinematica (rotazione piatta).

    Ogni cella prende il segnale dei profili che la guardano, alla velocita' attesa in quel punto.
    Le direzioni vicine a l = 0 e 180 gradi sono escluse: li' la velocita' non da' la distanza.
    Con with_seen restituisce anche le celle guardate da un fascio, con o senza valore valido.
    """
    x = np.arange(-size, size, step) + step / 2
    y = np.arange(-size, size, step) + step / 2
    xg, yg = np.meshgrid(x, y)
    dx, dy = xg.ravel(), R0_KPC - yg.ravel()
    dist = np.hypot(dx, dy)
    lon = np.degrees(np.arctan2(dx, dy)) % 360
    radius = np.hypot(xg.ravel(), yg.ravel())
    usable = (radius <= 16) & (radius >= 3) & (np.abs(np.sin(np.radians(lon))) >= 0.25)
    total = np.zeros(xg.size)
    norm = np.zeros(xg.size)
    seen = np.zeros(xg.size, bool)
    for li, bi, width, profile in zip(l, b, beam, profiles):
        if abs(bi) > max_abs_b:
            continue
        delta = (lon - li + 180) % 360 - 180
        cells = np.flatnonzero(usable & (np.abs(delta) <= width / 4))
        seen[cells] = True
        v = radial_velocity(lon[cells], 0.0, dist[cells])[0]
        valid = np.isfinite(profile)
        value = np.interp(v, V_GRID[valid], profile[valid], left=np.nan, right=np.nan)
        weight = np.exp(-4 * np.log(2) * (delta[cells] / (width / 2)) ** 2) * np.exp(-(bi / 5) ** 2)
        keep = np.isfinite(value)
        np.add.at(total, cells[keep], weight[keep] * value[keep])
        np.add.at(norm, cells[keep], weight[keep])
    grid = np.divide(total, norm, out=np.full_like(total, np.nan), where=norm > 1e-9)
    if with_seen:
        return x, y, grid.reshape(xg.shape), seen.reshape(xg.shape)
    return x, y, grid.reshape(xg.shape)


# ---------------------------------------------------------------- figure
def _save(fig, path, attempts=5):
    # su Windows un'immagine aperta in un visualizzatore puo' essere bloccata per un istante
    for attempt in range(attempts):
        try:
            fig.savefig(path, dpi=140, bbox_inches="tight")
            break
        except OSError:
            if attempt == attempts - 1:
                raise
            time.sleep(1)
    plt.close(fig)


def _colormap():
    return plt.get_cmap("inferno").with_extremes(bad="#3a3f4b")  # grigio: non ancora osservato


def plot_sky(observations, out, vmax=None):
    l, b, beam, profiles = good_profiles(observations)
    integral = np.nansum(profiles, axis=1) * (V_GRID[1] - V_GRID[0])
    lon, lat, grid = sky_grid(l, b, beam, integral)
    order = np.argsort((lon + 180) % 360 - 180)
    lon_c = ((lon + 180) % 360 - 180)[order]
    fig, ax = plt.subplots(figsize=(14, 7))
    mesh = ax.pcolormesh(lon_c, lat, np.ma.masked_invalid(grid[:, order]), cmap=_colormap(),
                         vmin=0, vmax=vmax, shading="nearest")
    ax.axhline(0, color="white", lw=.7, ls=":")
    ax.set_xlim(180, -180)
    ax.set_xticks(range(180, -181, -30), [f"{x % 360}" for x in range(180, -181, -30)])
    ax.set_aspect("equal")
    ax.set_xlabel("longitudine galattica l (gradi)")
    ax.set_ylabel("latitudine galattica b (gradi)")
    ax.set_title(f"Idrogeno osservato finora (grigio: da osservare) - {len(observations)} osservazioni")
    fig.colorbar(mesh, ax=ax, label="intensita' integrata (K km/s)", shrink=.75)
    _save(fig, out / "mappa_cielo.png")


def plot_lv(observations, out, max_abs_b=5.0, vmax=None):
    lon, grid = lv_grid(*good_profiles(observations), max_abs_b=max_abs_b)
    fig, ax = plt.subplots(figsize=(14, 6))
    mesh = ax.pcolormesh(lon, V_GRID, np.ma.masked_invalid(grid.T), cmap=_colormap(), vmin=0, vmax=vmax,
                         shading="nearest")
    ax.set_xlim(270, 0)  # arco osservabile dall'Italia: da l = 0 a circa 250
    covered = lon[np.isfinite(grid).any(axis=1)]
    if covered.size and covered.max() > 270:
        ax.set_xlim(360, 0)
    ax.set_ylim(-150, 150)
    ax.set_xlabel("longitudine galattica l (gradi)")
    ax.set_ylabel("velocita' LSR (km/s)")
    ax.set_title(f"Diagramma longitudine-velocita' (|b| <= {max_abs_b:g} gradi)")
    fig.colorbar(mesh, ax=ax, label="temperatura d'antenna (K)")
    _save(fig, out / "mappa_longitudine_velocita.png")


def plot_plane(observations, out, vmax=None):
    x, y, grid, seen = plane_grid(*good_profiles(observations), with_seen=True)
    fig, ax = plt.subplots(figsize=(10, 9))
    mesh = ax.pcolormesh(x, y, np.ma.masked_invalid(grid), cmap=_colormap(), vmin=0, vmax=vmax, shading="nearest")
    ax.set_facecolor("#3a3f4b")
    # guardate dal fascio ma senza dato affidabile (velocita' fuori dall'intervallo valido):
    # nere con tratteggio, per non confonderle con "nessun segnale"
    missing = seen & ~np.isfinite(grid)
    if missing.any():
        ax.pcolormesh(x, y, np.ma.masked_where(~missing, np.zeros_like(grid)), cmap="gray", vmin=0, vmax=1,
                      shading="nearest")
        with plt.rc_context({"hatch.color": "#8a90a0", "hatch.linewidth": 0.6}):
            ax.contourf(x, y, missing.astype(float), levels=[0.5, 1.5], colors="none", hatches=["////"])
        ax.legend(handles=[Patch(facecolor="black", edgecolor="#8a90a0", hatch="////",
                                 label="direzione osservata, ma senza dato affidabile")],
                  loc="lower left", fontsize=8)
    phi = np.linspace(0, 2 * np.pi, 400)
    for radius in (4.0, R0_KPC, 12.0, 16.0):
        ax.plot(radius * np.sin(phi), radius * np.cos(phi), color="white", lw=.8 if radius == R0_KPC else .4,
                ls="-" if radius == R0_KPC else ":")
    ax.plot(0, R0_KPC, "*", color="#ffd54a", ms=15, mec="black")
    ax.plot(0, 0, "+", color="white", ms=12)
    # la longitudine galattica si misura dal Sole, non dal centro
    for l in range(0, 360, 30):
        sin, cos = np.sin(np.radians(l)), np.cos(np.radians(l))
        ax.plot([0, 8.5 * sin], [R0_KPC, R0_KPC - 8.5 * cos], color="white", lw=.4, alpha=.45)
        ax.text(9.4 * sin, R0_KPC - 9.4 * cos, f"l={l}", color="white", fontsize=7, ha="center", va="center")
    ax.set_xlim(-18, 18)
    ax.set_ylim(-18, 18)
    ax.set_aspect("equal")
    ax.set_xlabel("kpc")
    ax.set_ylabel("kpc")
    ax.set_title("La Galassia dall'alto, per quanto osservato (distanze cinematiche, |b| <= 10 gradi)\n"
                 "dentro l'orbita del Sole ogni velocita' vale per due distanze", fontsize=10)
    fig.colorbar(mesh, ax=ax, label="temperatura d'antenna (K)", shrink=.8)
    _save(fig, out / "mappa_galassia.png")


def sun_view(l_deg, distance_kpc):
    """Posizione nella vista dall'alto di un punto a longitudine l e distanza d dal Sole."""
    l = np.radians(l_deg)
    return distance_kpc * np.sin(l), R0_KPC - distance_kpc * np.cos(l)


def plot_references(observations, out, vmax=None):
    """Mappa di orientamento: le zone osservate e dove stanno oggetti e costellazioni note."""
    x, y, grid = plane_grid(*good_profiles(observations))
    halo = [withStroke(linewidth=2.5, foreground="black")]
    fig, (full, near) = plt.subplots(1, 2, figsize=(17, 8.5))
    for ax in (full, near):
        ax.set_facecolor("#262b36")
        ax.pcolormesh(x, y, np.ma.masked_invalid(grid), cmap=_colormap(), vmin=0, vmax=vmax, shading="nearest",
                      alpha=.85)
        phi = np.linspace(0, 2 * np.pi, 400)
        for radius in (4.0, R0_KPC, 12.0, 16.0):
            ax.plot(radius * np.sin(phi), radius * np.cos(phi), color="white",
                    lw=.8 if radius == R0_KPC else .4, ls="-" if radius == R0_KPC else ":", alpha=.7)
        ax.plot(0, R0_KPC, "*", color="#ffd54a", ms=16, mec="black", zorder=5)
        ax.plot(0, 0, "+", color="white", ms=13)
        ax.set_aspect("equal")
        ax.set_xlabel("kpc")
        ax.set_ylabel("kpc")

    def landmark(ax, name, l, d, offset, size=8):
        px, py = sun_view(l, d)
        ax.plot(px, py, "o", ms=5, color="#5fe3ff", mec="black", zorder=4)
        ax.annotate(name, (px, py), xytext=offset, textcoords="offset points", color="white",
                    fontsize=size, ha="right" if offset[0] < 0 else "left", path_effects=halo,
                    annotation_clip=True,
                    arrowprops=dict(arrowstyle="-", color="white", lw=.7) if np.hypot(*offset) > 15 else None)

    for name, l, d, offset in LANDMARKS:
        if d >= 3:
            landmark(full, name, l, d, offset)
        if d < 6:
            landmark(near, name, l, d, offset)

    full.set_xlim(-18, 18)
    full.set_ylim(-18, 18)
    full.text(0, -1.3, "centro galattico", color="white", ha="center", fontsize=8, path_effects=halo)
    full.add_patch(Rectangle((-6, R0_KPC - 6), 12, 12, fill=False, ec="#ffd54a", lw=1, ls="--"))
    for name, l in (("verso il Cigno", 80), ("verso l'Aquila", 45), ("verso Cassiopea", 120),
                    ("verso Orione", 205)):
        px, py = sun_view(l, 9.5)
        full.plot(*zip((0, R0_KPC), (px, py)), color="white", lw=.5, alpha=.4)
        full.text(px, py, name, color="#ffd54a", fontsize=8, ha="center", path_effects=halo)
    full.set_title("Tutta la Galassia (il riquadro e' ingrandito a destra)")

    near.set_xlim(-6, 6)
    near.set_ylim(R0_KPC - 6, R0_KPC + 6)
    for name, l in CONSTELLATIONS:
        px, py = sun_view(l, 5.3)
        near.plot(*zip(sun_view(l, 0.25), sun_view(l, 4.8)), color="white", lw=.5, alpha=.3)
        near.text(px, py, f"{name}\nl={l}", color="#ffd54a", fontsize=8, ha="center", va="center",
                  path_effects=halo, clip_on=True)
    near.set_title("Attorno al Sole: direzioni delle costellazioni e oggetti vicini")
    fig.text(0.5, 0.02, "Cygnus A, la radiosorgente piu' nota del Cigno, non compare: e' un'altra galassia, "
             "a centinaia di milioni di anni luce.   Distanze degli oggetti indicative.",
             ha="center", fontsize=9)
    _save(fig, out / "mappa_riferimenti.png")


def write_index(observations, out):
    keys = ["id", "sito", "azimut_gradi", "elevazione_gradi", "fascio_fwhm_gradi", "tsys_k",
            "correlazione_hi4pi", "efficienza"]
    with (out / "osservazioni.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(keys + ["profili", "profili_affidabili", "b_min", "b_max"])
        for obs in observations:
            b = [row["b_deg"] for row in obs.rows]
            writer.writerow([obs.meta.get(k, "") for k in keys]
                            + [len(obs.rows), sum(r["qualita"] == OK for r in obs.rows), min(b), max(b)])


def build(root="mappe", log=print):
    root = Path(root)
    observations = load_db(root)
    if not observations:
        log(f"nessuna osservazione in {root / 'dati'}")
        return
    write_index(observations, root)
    # in ogni gruppo la scala colore si basa sul valore grezzo (prima dello smoothing del
    # fascio), non sul massimo della mappa gia' sfumata: resta stabile al variare della
    # risoluzione della griglia, e le mappe dello stesso gruppo si possono confrontare a occhio.
    profiles = good_profiles(observations)[3]
    vmax_k = float(np.nanmax(profiles)) if np.isfinite(profiles).any() else None
    integral = np.nansum(profiles, axis=1) * (V_GRID[1] - V_GRID[0])
    vmax_kkms = float(np.nanmax(integral)) if np.isfinite(integral).any() else None
    # mappa_longitudine_velocita', mappa_galassia e mappa_riferimenti sono tutte in temperatura
    # d'antenna (K): condividono la stessa scala colore. mappa_cielo e' invece intensita'
    # integrata (K km/s), un'altra grandezza: resta con la propria scala, a parte.
    plot_sky(observations, root, vmax=vmax_kkms)
    plot_lv(observations, root, vmax=vmax_k)
    plot_plane(observations, root, vmax=vmax_k)
    plot_references(observations, root, vmax=vmax_k)
    log(f"mappe aggiornate in {root.resolve()} ({len(observations)} osservazioni)")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arghhi.mappe", description="Ricostruisce le mappe dall'archivio.")
    ap.add_argument("cartella", nargs="?", default="mappe")
    build(ap.parse_args(argv).cartella)


if __name__ == "__main__":
    main()
