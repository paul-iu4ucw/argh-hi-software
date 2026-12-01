"""Ricerca di deriva Doppler (de-doppler search) e test di sensibilita' con segnali sintetici.

tecnofirme.py cerca righe che restano nello stesso canale per piu' di meta' sessione (usa la
mediana nel tempo come riferimento): una portante che deriva in frequenza per tutta la sessione
puo' sfuggirgli, perche' a un dato canale non e' mai presente abbastanza a lungo da emergere
nella mediana. Qui invece si sommano i canali lungo tante rette possibili nel piano tempo-
frequenza, una per ciascuna velocita' di deriva candidata: e' lo stesso principio degli alberi
di de-doppler usati in turboSETI (Breakthrough Listen), semplificato e fatto a forza bruta
(nessun albero ricorsivo) sulla nostra risoluzione nativa (610 Hz / 5 s per i dati di esempio).

``sensitivity_grid`` inietta segnali sintetici a banda stretta e deriva nota nei dati VERI
(stile setigen, la libreria di Berkeley per generare segnali di questo tipo) per rispondere
onestamente a "fino a che SNR/deriva questo metodo, su questi dati, trova davvero qualcosa".
Non e' un limite teorico: dipende dal rumore e dalle RFI della sessione analizzata.
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.ndimage import median_filter  # noqa: E402

from . import F_HI_HZ  # noqa: E402
from .reduce import flag_integrations, remove_dc  # noqa: E402

DEFAULT_HALFBAND_MHZ = 0.5
DEFAULT_DRIFT_MAX_HZ_S = 4.0    # intervallo tipico delle ricerche SETI (es. turboSETI di default)
DEFAULT_DRIFT_STEP_HZ_S = 0.2
DEFAULT_SIGMA = 6.0
LINE_WIDTH = 15


def _frequency_axis(nfft, fs, fc):
    return fc + (np.arange(nfft) - nfft // 2) * fs / nfft


def _robust_sigma(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def _prepare(data, halfband_mhz):
    spec = remove_dc(data["spec"], 4)
    freq = _frequency_axis(spec.shape[1], data["fs"], data["fc"])
    keep = np.abs(freq - data["fc"]) <= halfband_mhz * 1e6
    return spec[:, keep].astype(np.float64), freq[keep]


def _dedrift_sum(norm, t, bin_hz, drift_hz_s):
    """Somma nel tempo lungo la retta di deriva data (vedi il modulo per il principio).

    Restituisce (somma, canali): i canali sono gli indici in ``norm`` dove la retta resta
    dentro la banda analizzata per l'intera sessione (i bordi, dove uscirebbe, sono scartati).
    """
    shift = np.round(drift_hz_s * (t - t[0]) / bin_hz).astype(int)
    n_f = norm.shape[1]
    lo, hi = int(shift.min()), int(shift.max())
    start, stop = max(0, -lo), n_f - max(0, hi)
    if stop <= start:
        return np.array([]), np.array([], dtype=int)
    cols = np.arange(start, stop)
    idx = cols[None, :] + shift[:, None]
    gathered = np.take_along_axis(norm, idx, axis=1)
    return gathered.sum(axis=0), cols


def dedrift_search(data, cfg, drift_max_hz_s=DEFAULT_DRIFT_MAX_HZ_S, drift_step_hz_s=DEFAULT_DRIFT_STEP_HZ_S,
                   halfband_mhz=DEFAULT_HALFBAND_MHZ, sigma_threshold=DEFAULT_SIGMA, log=print):
    """Ricerca su una griglia di velocita' di deriva. Vedi il modulo per il principio e i limiti.

    Una riga forte e FERMA supera comunque la soglia anche a derive vicine ma sbagliate (il
    filtro non e' perfettamente selettivo): nel piano frequenza/deriva questo crea un "ventaglio"
    di punti sopra soglia intorno alla sua posizione, non candidati indipendenti. Per non
    riportarli uno per uno, si raggruppano i punti sopra soglia che si toccano nel piano
    (frequenza, deriva) — una componente connessa, come un'isola in una mappa — e di ciascuna
    si tiene solo il punto piu' significativo: e' cosi' che un ventaglio del genere diventa un
    solo candidato invece di centinaia.

    Restituisce (candidati, extra); candidati ha un elemento per componente connessa, con
    frequenza, deriva e significativita' in sigma robuste. ``extra`` contiene gli array per il
    grafico.
    """
    from scipy.ndimage import generate_binary_structure, label

    spec, freq = _prepare(data, halfband_mhz)
    bin_hz = freq[1] - freq[0]
    good = flag_integrations(spec, data["stats"])
    log(f"ricerca di deriva: {good.sum()} integrazioni buone, banda "
        f"{freq[0] / 1e6:.3f}-{freq[-1] / 1e6:.3f} MHz")
    norm = spec[good] / np.median(spec[good], axis=1, keepdims=True)
    t = data["t"][good]

    drifts = np.arange(-drift_max_hz_s, drift_max_hz_s + drift_step_hz_s / 2, drift_step_hz_s)
    sigma_grid = np.zeros((len(drifts), len(freq)))
    for i, drift in enumerate(drifts):
        total, cols = _dedrift_sum(norm, t, bin_hz, float(drift))
        if total.size < LINE_WIDTH * 4:
            continue
        smooth = median_filter(total, size=LINE_WIDTH * 3, mode="nearest")
        residual = total / smooth - 1
        sigma = _robust_sigma(residual)
        if sigma > 0:
            sigma_grid[i, cols] = residual / sigma

    mask = sigma_grid > sigma_threshold
    labels, n_components = label(mask, structure=generate_binary_structure(2, 2))
    log(f"{int(mask.sum())} punti sopra soglia su {len(drifts)} derive provate "
        f"({-drift_max_hz_s:+.1f} a {drift_max_hz_s:+.1f} Hz/s, passo {drift_step_hz_s:.2f}), "
        f"raggruppati in {n_components} candidati")

    kept = []
    for lbl in range(1, n_components + 1):
        drift_idx, col_idx = np.nonzero(labels == lbl)
        best = np.argmax(sigma_grid[drift_idx, col_idx])
        col, drift_hz_s = int(col_idx[best]), float(drifts[drift_idx[best]])
        freq_hz = float(freq[col])
        kept.append(dict(col=col, drift_hz_s=drift_hz_s, excess_sigma=float(sigma_grid[drift_idx[best], col]),
                         freq_hz=freq_hz,
                         mask_nota=any(lo * 1e6 <= freq_hz <= hi * 1e6 for lo, hi in cfg.mask_mhz)))
    kept.sort(key=lambda c: -c["excess_sigma"])
    return kept, dict(freq=freq, bin_hz=bin_hz, drifts=drifts)


def mark_drift_only(drift_candidates, flat_candidates, tol_channels=3, bin_hz=610.35):
    """Segna quali candidati NON erano gia' nello screening senza deriva (tecnofirme.find_candidates).

    Sono quelli per cui la ricerca di deriva aggiunge davvero qualcosa: un segnale fermo (deriva
    ~0) lo trova gia' lo screening semplice, piu' in fretta.
    """
    freqs = np.array([c["freq_hz"] for c in flat_candidates]) if flat_candidates else np.array([])
    tol_hz = tol_channels * bin_hz
    for c in drift_candidates:
        c["solo_con_deriva"] = not (freqs.size and np.any(np.abs(freqs - c["freq_hz"]) <= tol_hz))
    return drift_candidates


def inject_signal(spec, t, bin_hz, channel, drift_hz_s, amplitude, weights=(1.0, 0.6)):
    """Inietta un tono stretto con deriva costante e duty cycle 100% (stile setigen), in-place.

    ``amplitude`` e' una frazione della potenza della propria integrazione: la stessa unita'
    fisica dell'eccesso misurato dal rivelatore, cosi' i due numeri si confrontano direttamente.
    """
    shift = np.round(drift_hz_s * (t - t[0]) / bin_hz).astype(int)
    cols = channel + shift
    ok = (cols >= 0) & (cols < spec.shape[1] - 1)
    rows = np.flatnonzero(ok)
    spec[rows, cols[rows]] *= 1 + amplitude * weights[0]
    spec[rows, cols[rows] + 1] *= 1 + amplitude * weights[1]


def sensitivity_grid(data, cfg, drift_rates_hz_s, snr_sigma_values, halfband_mhz=DEFAULT_HALFBAND_MHZ,
                     sigma_threshold=DEFAULT_SIGMA, seed=0, log=print):
    """Inietta segnali sintetici a deriva nota e verifica se la ricerca li ritrova.

    Per ciascuna combinazione (deriva vera, SNR iniettato in sigma robuste) inietta un tono con
    duty cycle del 100% a quella deriva, poi cerca ESATTAMENTE a quella deriva (il caso migliore:
    la griglia vera di --deriva-passo e' piu' larga, quindi sul campo serve qualche sigma in piu'
    di margine) e controlla se il picco piu' vicino al canale iniettato supera la soglia.

    Il rumore di fondo NON e' lo stesso a tutte le derive: a deriva diversa da zero le RFI fisse
    (che restano sempre sullo stesso canale) si spalmano su tanti canali candidati invece di
    accumularsi su uno solo, quindi il fondo residuo e' piu' pulito. L'SNR iniettato e' percio'
    calibrato sul rumore proprio DI QUELLA deriva (misurato senza iniezione), non su un unico
    valore globale: altrimenti un'iniezione tarata sul rumore "sporco" di deriva zero risulterebbe
    iniettata a decine di sigma vere a derive piu' pulite, e il test non direbbe nulla di utile.
    """
    spec, freq = _prepare(data, halfband_mhz)
    bin_hz = freq[1] - freq[0]
    good = flag_integrations(spec, data["stats"])
    base_spec = spec[good]
    t = data["t"][good]
    base_norm = base_spec / np.median(base_spec, axis=1, keepdims=True)

    def _noise_floor(drift):
        total, cols = _dedrift_sum(base_norm, t, bin_hz, drift)
        smooth = median_filter(total, size=LINE_WIDTH * 3, mode="nearest")
        residual = total / smooth - 1
        return _robust_sigma(residual), cols, residual

    sigma_by_drift = {drift: _noise_floor(drift) for drift in sorted(set(drift_rates_hz_s) | {0.0})}
    for drift, (sigma, _, _) in sorted(sigma_by_drift.items()):
        log(f"rumore di riferimento a deriva {drift:+.2f} Hz/s (senza iniezione): sigma robusta = {sigma:.6f}")

    # canali "puliti" a deriva zero: lontani da RFI gia' presenti nei dati veri, altrimenti
    # un'iniezione debole finirebbe nascosta sotto una riga reale invece di essere misurata.
    base_sigma, base_cols, base_residual = sigma_by_drift[0.0]
    margin = max(LINE_WIDTH * 4, len(freq) // 10)
    clean = base_cols[(np.abs(base_residual) < 3 * base_sigma) &
                      (base_cols >= margin) & (base_cols < len(freq) - margin)]
    if clean.size == 0:
        raise RuntimeError("nessun canale pulito trovato per l'iniezione: banda troppo piena di RFI")

    # stesso canale per tutta la griglia: cosi' a parita' di deriva il risultato cresce con l'SNR
    # in modo pulito, invece di saltare per via del rumore locale di un canale diverso ogni volta.
    rng = np.random.default_rng(seed)
    channel = int(rng.choice(clean))
    window = 3
    rows = []
    for drift in drift_rates_hz_s:
        sigma_local = sigma_by_drift[drift][0]
        for snr in snr_sigma_values:
            trial = base_spec.copy()
            inject_signal(trial, t, bin_hz, channel, drift, snr * sigma_local)
            norm = trial / np.median(trial, axis=1, keepdims=True)
            total, cols = _dedrift_sum(norm, t, bin_hz, drift)
            smooth = median_filter(total, size=LINE_WIDTH * 3, mode="nearest")
            residual = total / smooth - 1
            sigma = _robust_sigma(residual)
            # la significativita' si valuta AL canale iniettato, non sul massimo di tutta la
            # banda: altrove nella banda possono esserci RFI reali molto piu' forti del segnale
            # sintetico, che non hanno nulla a che fare con la sua recuperabilita'.
            near = np.flatnonzero(np.abs(cols - channel) <= window)
            peak = near[np.argmax(residual[near])] if near.size else int(np.argmax(residual))
            excess_sigma = float(residual[peak] / sigma) if sigma > 0 else float("nan")
            found = bool(excess_sigma > sigma_threshold)
            rows.append(dict(drift_hz_s=float(drift), snr_iniettato=float(snr), trovato=found,
                             eccesso_sigma=excess_sigma))
            log(f"  deriva {drift:+.2f} Hz/s, iniettato a {snr:.0f} sigma -> "
                f"{'TROVATO' if found else 'non trovato'} (eccesso misurato {excess_sigma:.1f} sigma)")
    return rows


def write_drift_csv(candidates, path):
    header = ["frequenza_mhz", "scarto_da_riga_hi_khz", "deriva_hz_s", "eccesso_sigma",
              "nota_disturbo_calibrazione", "solo_con_deriva"]
    rows = [[f"{c['freq_hz'] / 1e6:.6f}", f"{(c['freq_hz'] - F_HI_HZ) / 1e3:+.3f}",
             f"{c['drift_hz_s']:+.3f}", f"{c['excess_sigma']:.1f}", c["mask_nota"],
             c.get("solo_con_deriva", True)] for c in candidates]
    text = "\n".join([",".join(header)] + [",".join(str(x) for x in r) for r in rows])
    Path(path).write_text(text + "\n", encoding="utf-8", newline="\n")


def plot_drift(candidates, extra, title, path, max_shown=60):
    """Disegna solo i ``max_shown`` candidati piu' significativi.

    Una riga forte e ferma resta sopra soglia anche a derive sbagliate ma vicine: la
    clusterizzazione in ``dedrift_search`` la riduce gia' a pochi candidati per isola connessa,
    ma vicino a una riga molto forte puo' restarne comunque un numero elevato (sidelobe separati
    da buchi sotto soglia). Qui si mostrano solo i piu' significativi, per restare leggibile.
    """
    fig, ax = plt.subplots(figsize=(10, 6))
    freq_mhz = extra["freq"] / 1e6
    shown = sorted(candidates, key=lambda c: -c["excess_sigma"])[:max_shown]
    if shown:
        sizes = 20 + 60 * np.sqrt(np.clip([c["excess_sigma"] for c in shown], 0, None) /
                                  max(c["excess_sigma"] for c in shown))
        nuovi = [(c, s) for c, s in zip(shown, sizes) if c.get("solo_con_deriva")]
        noti = [(c, s) for c, s in zip(shown, sizes) if not c.get("solo_con_deriva")]
        for group, marker, color, label in ((noti, "o", "C0", "visto anche senza deriva"),
                                            (nuovi, "*", "C3", "solo con la ricerca di deriva")):
            if group:
                gc, gs = zip(*group)
                ax.scatter([c["freq_hz"] / 1e6 for c in gc], [c["drift_hz_s"] for c in gc], s=gs,
                          marker=marker, color=color, label=label, zorder=3, edgecolors="k", linewidths=.4)
    ax.axvline(F_HI_HZ / 1e6, color="gray", ls="--", lw=.8, label="riga HI a riposo")
    ax.set_xlim(freq_mhz[0], freq_mhz[-1])
    ax.set_ylim(extra["drifts"][0], extra["drifts"][-1])
    ax.set_xlabel("frequenza (MHz)")
    ax.set_ylabel("deriva (Hz/s)")
    ax.set_title(f"Ricerca di deriva Doppler — {title}\n"
                f"(primi {len(shown)} di {len(candidates)} candidati per significativita')")
    ax.legend(fontsize=8)
    ax.grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def write_sensitivity_csv(rows, path):
    header = ["deriva_hz_s", "snr_iniettato_sigma", "trovato", "eccesso_misurato_sigma"]
    out = [[f"{r['drift_hz_s']:+.2f}", f"{r['snr_iniettato']:.0f}", r["trovato"],
           f"{r['eccesso_sigma']:.1f}"] for r in rows]
    text = "\n".join([",".join(header)] + [",".join(str(x) for x in r) for r in out])
    Path(path).write_text(text + "\n", encoding="utf-8", newline="\n")


def plot_sensitivity(rows, title, path):
    drifts = sorted({r["drift_hz_s"] for r in rows})
    snrs = sorted({r["snr_iniettato"] for r in rows})
    grid = np.full((len(snrs), len(drifts)), np.nan)
    for r in rows:
        grid[snrs.index(r["snr_iniettato"]), drifts.index(r["drift_hz_s"])] = r["trovato"]
    fig, ax = plt.subplots(figsize=(8, 5))
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap="RdYlGn", vmin=0, vmax=1,
                   extent=[-.5, len(drifts) - .5, -.5, len(snrs) - .5])
    ax.set_xticks(range(len(drifts)))
    ax.set_xticklabels([f"{d:+.1f}" for d in drifts])
    ax.set_yticks(range(len(snrs)))
    ax.set_yticklabels([f"{s:.0f}" for s in snrs])
    for r in rows:
        ax.text(drifts.index(r["drift_hz_s"]), snrs.index(r["snr_iniettato"]),
               "si'" if r["trovato"] else "no", ha="center", va="center", fontsize=9)
    ax.set_xlabel("deriva iniettata (Hz/s)")
    ax.set_ylabel("SNR iniettato (sigma robuste)")
    ax.set_title(f"Sensibilita' con segnali sintetici (stile setigen) — {title}")
    fig.colorbar(im, ax=ax, label="trovato (1) / non trovato (0)", ticks=[0, 1])
    fig.tight_layout()
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
