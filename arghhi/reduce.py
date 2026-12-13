"""Passo 2: calibrazione di banda, velocita' LSR e profili HI.

Modello: P(nu, t) = G(t) B(nu) [Tsys + T_HI(nu, t)].
- G(t) si elimina dividendo per la potenza nelle zone di banda senza riga;
- B(nu) si elimina dividendo per lo spettro medio dei periodi ad alta latitudine
  galattica (OFF), dove l'idrogeno e' debole.
Il risultato e' r = P_on / P_off - 1, circa (T_on - T_off) / Tsys.
"""
import numpy as np
from scipy.ndimage import median_filter

from . import C_KMS, F_HI_HZ


def remove_dc(spec, halfwidth):
    """Interpola i canali FFT attorno alla frequenza centrale (spike del ricevitore)."""
    out = spec.copy()
    c = out.shape[1] // 2
    lo, hi = c - halfwidth - 1, c + halfwidth + 1
    w = np.linspace(0, 1, hi - lo + 1, dtype=np.float32)
    out[:, lo:hi + 1] = out[:, [lo]] * (1 - w) + out[:, [hi]] * w
    return out


def rebin_spectra(spec, fs, fc, rebin):
    """Media di `rebin` canali adiacenti. Restituisce spettri e frequenze (Hz)."""
    n, nfft = spec.shape
    nch = nfft // rebin
    freq = fc + (np.arange(nfft) - nfft // 2) * fs / nfft
    freq = freq[:nch * rebin].reshape(nch, rebin).mean(axis=1)
    return spec[:, :nch * rebin].reshape(n, nch, rebin).mean(axis=2), freq


def flag_integrations(spec, stats, window=241):
    """True per le integrazioni buone: niente saturazione ne' salti di potenza rapidi."""
    power = np.median(spec, axis=1)
    trend = median_filter(power, size=min(window, len(power)), mode="nearest")
    resid = power / trend - 1
    sigma = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    return (stats[:, 1] < 1e-3) & (np.abs(resid) < np.clip(6 * sigma, 0.02, 0.10))


def find_spurs(mean_spectrum, width=15, threshold=0.03, grow=1):
    """Righe strette e fisse in frequenza: canali che sporgono dalla banda lisciata."""
    smooth = median_filter(mean_spectrum, size=width, mode="nearest")
    mask = np.abs(mean_spectrum / smooth - 1) > threshold
    if grow:
        mask = np.convolve(mask, np.ones(2 * grow + 1), "same") > 0
    return mask


def interpolate_channels(data, mask):
    x = np.arange(data.shape[1])
    if mask.any():
        for row in data:
            row[mask] = np.interp(x[mask], x[~mask], row[~mask])
    return data


def select_off(b_deg, good, min_abs_b, log=print):
    off = good & (np.abs(b_deg) >= min_abs_b)
    if off.sum() < max(10, 0.05 * good.sum()):
        limit = np.percentile(np.abs(b_deg[good]), 80)
        off = good & (np.abs(b_deg) >= limit)
        log(f"ATTENZIONE: pochi dati con |b| >= {min_abs_b:g}; uso come OFF |b| >= {limit:.1f}")
    return off


def local_bandpass(norm, t, off, window_minutes, anchor_minutes=10.0, min_integrations=200, log=print):
    """Riferimento OFF per la banda, eventualmente localizzato nel tempo.

    Con window_minutes=None e' la mediana degli OFF sull'intera sessione (comportamento
    storico). Altrimenti e' calcolato su finestre mobili di +-window_minutes/2 centrate su
    ancore ogni anchor_minutes, cosi' da seguire una deriva lenta del guadagno/della banda
    nel corso di sessioni lunghe (molte ore), invece di usare un unico riferimento fisso
    che puo' essere sistematicamente diverso dalle ore piu' lontane dal centro OFF medio.

    Se la finestra contiene meno di min_integrations OFF (ad esempio durante un lungo
    attraversamento del piano galattico, dove |b| resta sotto la soglia OFF per ore), si
    allarga nel tempo finche' non ce ne sono abbastanza: con poche decine di integrazioni il
    riferimento e' troppo rumoroso, ed essendo condiviso da tutte le righe dello stesso blocco
    quel rumore non si mediera' via nei profili.
    """
    off_idx = np.flatnonzero(off)
    if window_minutes is None:
        bp = np.median(norm[off_idx], axis=0)
        return np.broadcast_to(bp, norm.shape)

    order = np.argsort(t[off_idx])
    off_sorted, t_off = off_idx[order], t[off_idx][order]
    half_s = window_minutes * 60 / 2
    min_count = min(min_integrations, len(t_off))

    anchors = np.arange(t[0], t[-1] + anchor_minutes * 60, anchor_minutes * 60)
    bp_anchors = np.empty((len(anchors), norm.shape[1]))
    for i, ta in enumerate(anchors):
        lo = np.searchsorted(t_off, ta - half_s, side="left")
        hi = np.searchsorted(t_off, ta + half_s, side="right")
        if hi - lo < min_count:
            center = np.searchsorted(t_off, ta)
            lo, hi = max(0, center - min_count), min(len(t_off), center + min_count)
        bp_anchors[i] = np.median(norm[off_sorted[lo:hi]], axis=0)
    log(f"riferimento OFF localizzato: finestra +-{window_minutes / 2:.0f} min, "
        f"{len(anchors)} ancore ogni {anchor_minutes:.0f} min")

    pos = np.searchsorted(anchors, t)
    pos = np.clip(pos, 0, len(anchors) - 1)
    prev = np.clip(pos - 1, 0, len(anchors) - 1)
    use_prev = np.abs(t - anchors[prev]) < np.abs(t - anchors[pos])
    return bp_anchors[np.where(use_prev, prev, pos)]


def remove_baseline(profiles, v, windows, order):
    """Sottrae da ogni riga un polinomio adattato alle finestre senza riga."""
    profiles = np.atleast_2d(profiles)
    sel = np.zeros(v.size, bool)
    for lo, hi in windows:
        sel |= (v >= lo) & (v <= hi)
    sel &= np.isfinite(profiles).all(axis=0)
    if sel.sum() <= order + 1:
        raise ValueError("le finestre di linea di base cadono fuori dalla banda utile")
    coeff = np.polyfit(v[sel] / 100, profiles[:, sel].T, order)
    model = np.vander(v / 100, order + 1) @ coeff
    return profiles - model.T


def velocity_grid(freq, vcorr, halfband_hz, fc):
    """Griglia LSR comune, limitata alle velocita' coperte da tutte le integrazioni."""
    v_topo = C_KMS * (F_HI_HZ - freq) / F_HI_HZ
    edge = v_topo[np.abs(freq - fc) <= halfband_hz]
    vmin = np.ceil(edge.min() + vcorr.max())
    vmax = np.floor(edge.max() + vcorr.min())
    return v_topo, np.arange(vmin, vmax + 0.5, 1.0)


def reduce(data, geo, cfg, off_line=None, log=print):
    """Da spettri grezzi a spettro dinamico calibrato sulla griglia di velocita' LSR.

    off_line: funzione freq -> T_HI/Tsys attesa nei periodi OFF (da HI4PI). Se data,
    l'idrogeno presente nell'OFF viene tolto dal riferimento di banda e il risultato
    diventa circa T_on / Tsys invece di (T_on - T_off) / Tsys.
    """
    spec = remove_dc(data["spec"], cfg.dc_halfwidth_bins)
    spec, freq = rebin_spectra(spec, data["fs"], data["fc"], cfg.rebin)
    keep = np.abs(freq - data["fc"]) <= cfg.usable_halfband_mhz * 1e6
    spec, freq = spec[:, keep].astype(np.float64), freq[keep]

    good = flag_integrations(spec, data["stats"])
    log(f"integrazioni scartate per saturazione o disturbi: {(~good).sum()} su {good.size}")

    spurs = find_spurs(np.median(spec[good], axis=0))
    for lo, hi in cfg.mask_mhz:
        spurs |= (freq >= lo * 1e6) & (freq <= hi * 1e6)
    log(f"canali interpolati (spurie o mascherati): {spurs.sum()} su {spurs.size}")
    spec = interpolate_channels(spec, spurs)

    v_topo, v = velocity_grid(freq, geo["vcorr"], cfg.usable_halfband_mhz * 1e6, data["fc"])

    # guadagno: potenza nelle zone esterne alla riga (finestre in v topocentrica: e' li' che
    # un'eventuale contaminazione fissa in frequenza, come un fantasma da frequency switching,
    # resta davvero ferma; in LSR si sposterebbe con vcorr nel corso della sessione)
    line_free = np.zeros_like(v_topo, dtype=bool)
    for lo, hi in cfg.gain_window_kms:
        line_free |= (v_topo >= lo) & (v_topo <= hi)
    if not line_free.any():
        raise ValueError("banda troppo stretta per la normalizzazione")
    gain = np.median(spec[:, line_free], axis=1)
    norm = spec / gain[:, None]

    off = select_off(geo["b"], good, cfg.off_min_abs_b_deg, log)
    log(f"riferimento OFF: {off.sum()} integrazioni ({off.sum() * data['tint'] / 60:.1f} min)")
    bandpass = local_bandpass(norm, data["t"], off, cfg.off_window_minutes, log=log)
    if off_line is not None:
        bandpass = bandpass / (1 + off_line(freq))
    ratio = norm / bandpass - 1

    # ricampionamento in LSR (v_topo decresce al crescere della frequenza)
    dyn = np.empty((len(ratio), v.size), np.float32)
    for i, row in enumerate(ratio):
        dyn[i] = np.interp(v, v_topo[::-1] + geo["vcorr"][i], row[::-1])
    dyn = remove_baseline(dyn, v, cfg.baseline_windows_kms, cfg.baseline_order).astype(np.float32)

    return dict(t=data["t"], v=v, dyn=dyn, good=good, off=off, gain=gain / np.median(gain[good]),
                rms=data["stats"][:, 0], freq=freq, bandpass=bandpass, spurs=spurs,
                mean_spectrum=np.median(spec[good], axis=0), tint=data["tint"],
                off_corrected=off_line is not None, **geo)


def block_average(result, minutes):
    """Profili mediati su blocchi di tempo. Restituisce una lista di dizionari."""
    t, good = result["t"], result["good"]
    block = ((t - t[0]) // (minutes * 60)).astype(int)
    nominal = minutes * 60 / result["tint"]
    blocks = []
    for k in np.unique(block):
        idx = np.flatnonzero((block == k) & good)
        if idx.size < nominal / 2:
            continue
        l = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(result["l"][idx]))))) % 360
        ra = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(result["ra"][idx]))))) % 360
        blocks.append(dict(idx=idx, t=t[idx].mean(), l=l, b=result["b"][idx].mean(),
                           ra=ra, dec=result["dec"][idx].mean(),
                           profile=result["dyn"][idx].mean(axis=0)))
    return blocks
