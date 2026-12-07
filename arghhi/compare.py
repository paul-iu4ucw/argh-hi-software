"""Confronto con HI4PI, stima di Tsys e del puntamento."""
import numpy as np

from . import C_KMS, F_HI_HZ
from .geometry import geometry
from .reduce import block_average, remove_baseline
from .reduce import reduce as reduce_spectra

FIT_WINDOW_KMS = (-90.0, 80.0)


def expected_signal(model, result, ra, dec, cfg, d_ra=0.0, d_dec=0.0):
    """Segnale atteso in K, trattato come i dati (stessa linea di base).

    T_on se il riferimento OFF e' stato corretto, altrimenti T_on - T_off.
    """
    v = result["v"]
    t_on = model.spectra(ra + d_ra, dec + d_dec, v)
    if not result["off_corrected"]:
        off_ra, off_dec = off_directions(result)
        t_on = t_on - model.spectra(off_ra + d_ra, off_dec + d_dec, v).mean(axis=0)
    return remove_baseline(t_on, v, cfg.baseline_windows_kms, cfg.baseline_order)


def off_line_function(model, result, tsys_k):
    """Funzione freq -> T_HI/Tsys media dei periodi OFF, nel sistema topocentrico."""
    idx = np.flatnonzero(result["off"])
    idx = idx[::max(1, idx.size // 100)]
    spectra = model.spectra(result["ra"][idx], result["dec"][idx], model.v)
    vcorr = result["vcorr"][idx]

    def line(freq):
        v_topo = C_KMS * (F_HI_HZ - freq) / F_HI_HZ
        shifted = [np.interp(v_topo + dv, model.v, row) for row, dv in zip(spectra, vcorr)]
        return np.mean(shifted, axis=0) / tsys_k

    return line


def _scale(measured, model):
    """Miglior fattore a (misura = a * modello) e correlazione."""
    a = float(np.sum(measured * model) / np.sum(model * model))
    r = float(np.corrcoef(measured.ravel(), model.ravel())[0, 1])
    return a, r


def off_directions(result):
    """Un campione di direzioni OFF (basta circa un centinaio di punti)."""
    idx = np.flatnonzero(result["off"])
    idx = idx[::max(1, idx.size // 100)]
    return result["ra"][idx], result["dec"][idx]


def compare(model, blocks, result, cfg):
    v = result["v"]
    ra = np.array([b["ra"] for b in blocks])
    dec = np.array([b["dec"] for b in blocks])
    diff = expected_signal(model, result, ra, dec, cfg)
    meas = np.array([b["profile"] for b in blocks])
    win = (v >= FIT_WINDOW_KMS[0]) & (v <= FIT_WINDOW_KMS[1])
    a, r = _scale(meas[:, win], diff[:, win])
    tsys = 1 / a if a > 0 else float("nan")
    rows = []
    for block, m, d in zip(blocks, meas, diff):
        ak, rk = _scale(m[win], d[win])
        rows.append(dict(t=block["t"], l=block["l"], b=block["b"], r=rk,
                         tsys_k=1 / ak if ak > 0 else float("nan"),
                         peak_model_k=float(d[win].max()),
                         peak_meas_k=float(m[win].max() * tsys)))
    return dict(tsys_k=tsys, r=r, model=diff, rows=rows)


def refine(model, data, geo, cfg, comparison, result, iterations=2, log=print):
    """Toglie dal riferimento di banda l'idrogeno presente negli OFF, iterando.

    Restituisce (result, blocks, comparison) aggiornati; se la Tsys apparente non e' finita
    si ferma subito e restituisce quanto gia' calcolato (blocks puo' essere None in quel caso).
    """
    blocks = None
    for _ in range(iterations):
        if not np.isfinite(comparison["tsys_k"]):
            break
        off_line = off_line_function(model, result, comparison["tsys_k"])
        result = reduce_spectra(data, geo, cfg, off_line=off_line, log=log)
        blocks = block_average(result, cfg.profile_minutes)
        comparison = compare(model, blocks, result, cfg)
    return result, blocks, comparison


def fit_pointing(model, result, blocks, cfg, az_half=14.0, el_half=12.0, step=2.0):
    """Cerca az/el che massimizzano la correlazione fra dati e HI4PI.

    Si tiene fissa la selezione OFF del puntamento nominale.
    """
    v = result["v"]
    win = (v >= FIT_WINDOW_KMS[0]) & (v <= FIT_WINDOW_KMS[1])
    meas = np.array([b["profile"] for b in blocks])[:, win]
    ra = np.array([b["ra"] for b in blocks])
    dec = np.array([b["dec"] for b in blocks])
    t0 = np.array([blocks[0]["t"]])
    ref = geometry(t0, cfg)

    az = cfg.az_deg + np.arange(-az_half, az_half + step / 2, step)
    el = cfg.el_deg + np.arange(-el_half, el_half + step / 2, step)
    r_map = np.full((el.size, az.size), np.nan)
    scale_map = np.full_like(r_map, np.nan)
    for i, e in enumerate(el):
        for j, a in enumerate(az):
            # a puntamento fisso lo scarto in RA e Dec e' costante nel tempo
            trial = geometry(t0, cfg.with_pointing(a, e))
            d_ra = (trial["ra"][0] - ref["ra"][0] + 180) % 360 - 180
            d_dec = trial["dec"][0] - ref["dec"][0]
            diff = expected_signal(model, result, ra, dec, cfg, d_ra, d_dec)[:, win]
            scale_map[i, j], r_map[i, j] = _scale(meas, diff)
    i, j = np.unravel_index(np.nanargmax(r_map), r_map.shape)
    return dict(az=az, el=el, r=r_map, best_az=float(az[j]), best_el=float(el[i]),
                best_r=float(r_map[i, j]),
                best_tsys_k=float(1 / scale_map[i, j]) if scale_map[i, j] > 0 else float("nan"),
                on_edge=bool(i in (0, el.size - 1) or j in (0, az.size - 1)))


def model_ranges(result, margin_ra=2.0, margin_dec=2.0):
    """Intervalli (ra, dec) che il modello deve coprire.

    Per la stima del puntamento servono margini piu' ampi (circa 20 e 16 gradi).
    """
    ra = np.degrees(np.unwrap(np.radians(result["ra"])))
    dec = result["dec"]
    return ((ra.min() - margin_ra, ra.max() + margin_ra),
            (max(-88.0, dec.min() - margin_dec), min(88.0, dec.max() + margin_dec)))
