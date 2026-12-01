"""Screening di righe strette e persistenti negli spettri gia' estratti (nessun dato grezzo).

NON e' una ricerca di tecnofirme in senso proprio. La ricerca SETI vera cerca portanti
larghe meno di 1 Hz e una deriva Doppler dedotta sui campioni grezzi; qui la risoluzione e'
quella con cui gli spettri sono stati salvati (610 Hz / 5 s per i dati di esempio). Quello
che si trova sono righe strette rispetto alla banda, presenti per buona parte della sessione:
quasi sempre disturbi radio locali (RFI) del sito o del ricevitore, mai una prova di segnali
extraterrestri. Vedi il README per i limiti di sensibilita' di un'antenna da 1 m.

Uso:  python -m arghhi.tecnofirme 20261129-1131 [20261121-1755 ...] -c config.toml [-c altro.toml]
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.ndimage import median_filter  # noqa: E402

from . import F_HI_HZ  # noqa: E402
from . import deriva  # noqa: E402
from .config import load_config  # noqa: E402
from .extract import load_spectra  # noqa: E402
from .geometry import geometry  # noqa: E402
from .reduce import flag_integrations, remove_dc  # noqa: E402
from .sessione import session_folder  # noqa: E402

DEFAULT_HALFBAND_MHZ = 0.7   # banda caratterizzata come piatta nel rapporto del 21/11
DEFAULT_SIGMA = 6.0
CHUNK_MINUTES = 15.0         # finestra per la stima grezza della deriva


def _frequency_axis(nfft, fs, fc):
    return fc + (np.arange(nfft) - nfft // 2) * fs / nfft


def _robust_sigma(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def _group(mask):
    """Indici (inizio, fine esclusa) di ogni gruppo di canali contigui sopra soglia."""
    padded = np.concatenate(([False], np.asarray(mask, bool), [False])).astype(np.int8)
    diff = np.diff(padded)
    return list(zip(np.flatnonzero(diff == 1), np.flatnonzero(diff == -1)))


def _drift_from_centroids(centroids, bin_hz, total_span_s, min_points=3, min_total_drift_channels=2.0):
    """Deriva lineare dai centroidi (tempo, canale) di un candidato nei blocchi di tempo.

    None se i punti sono pochi, o se la deriva prevista sull'intera sessione resta sotto
    la risoluzione (min_total_drift_channels canali): evita di dichiarare una deriva che
    l'estrapolazione da pochi punti rumorosi non giustifica.
    """
    note_none = "nessuna deriva misurabile a questa risoluzione"
    if len(centroids) < min_points:
        return None, note_none
    times, channels = np.asarray(centroids, dtype=float).T
    slope_hz_s = np.polyfit(times - times[0], channels, 1)[0] * bin_hz
    if abs(slope_hz_s) * total_span_s < min_total_drift_channels * bin_hz:
        return None, note_none
    return slope_hz_s, f"{slope_hz_s:+.4f} Hz/s"


def find_candidates(data, cfg, halfband_mhz=DEFAULT_HALFBAND_MHZ, sigma_threshold=DEFAULT_SIGMA,
                     line_width=15, log=print):
    """Righe strette e persistenti nello spettro completo (non solo nella finestra HI).

    Restituisce (candidati, extra); extra contiene gli array usati per il grafico.
    """
    spec = remove_dc(data["spec"], 4)
    freq = _frequency_axis(spec.shape[1], data["fs"], data["fc"])
    keep = np.abs(freq - data["fc"]) <= halfband_mhz * 1e6
    spec, freq = spec[:, keep].astype(np.float64), freq[keep]
    bin_hz = freq[1] - freq[0]

    good = flag_integrations(spec, data["stats"])
    log(f"integrazioni buone: {good.sum()} su {good.size}")
    norm = spec / np.median(spec, axis=1, keepdims=True)

    # baseline = mediana nel tempo: una riga qui dentro e' per forza presente piu' della meta'
    # della sessione. Una portante che deriva rapidamente per tutta la sessione puo' sfuggire:
    # a un dato canale non e' mai presente abbastanza a lungo da emergere nella mediana.
    baseline = np.median(norm[good], axis=0)
    smooth = median_filter(baseline, size=line_width * 3, mode="nearest")
    residual = baseline / smooth - 1
    sigma = _robust_sigma(residual)
    threshold = sigma_threshold * sigma
    mask = residual > threshold
    log(f"soglia {threshold:.4f} ({sigma_threshold:.0f} sigma robusta); "
        f"canali sopra soglia: {mask.sum()} su {mask.size}")

    t = data["t"]
    chunk_s = CHUNK_MINUTES * 60
    chunk_idx = ((t - t[0]) // chunk_s).astype(int)
    half = threshold / 2

    candidates = []
    for c0, c1 in _group(mask):
        span = slice(max(c0 - line_width, 0), min(c1 + line_width, len(freq)))
        peak_excess = norm[:, c0:c1].max(axis=1) / smooth[c0:c1].max() - 1
        on = good & (peak_excess > half)
        persistence = on.sum() / good.sum() if good.sum() else 0.0

        centroids = []
        channels = np.arange(span.start, span.stop)
        for k in np.unique(chunk_idx[on]):
            sel = on & (chunk_idx == k)
            if sel.sum() < 3:
                continue
            rows = norm[sel][:, span] / smooth[span]
            local_centroid = (rows * channels).sum(axis=1) / rows.sum(axis=1)
            weight = np.clip(peak_excess[sel] - half, 1e-9, None)
            centroids.append((t[sel].mean(), np.average(local_centroid, weights=weight)))
        drift_hz_s, drift_note = _drift_from_centroids(
            centroids, bin_hz, t[good][-1] - t[good][0] if good.any() else 0.0)

        center = 0.5 * (freq[c0] + freq[c1 - 1])
        candidates.append(dict(
            freq_hz=center, width_channels=c1 - c0, excess_pct=100 * residual[c0:c1].max(),
            persistence_pct=100 * persistence, drift_hz_s=drift_hz_s, drift_note=drift_note,
            mask_nota=any(lo * 1e6 <= center <= hi * 1e6 for lo, hi in cfg.mask_mhz), c0=c0, c1=c1))
    candidates.sort(key=lambda c: -c["excess_pct"])
    return candidates, dict(freq=freq, residual=residual, threshold=threshold, norm=norm,
                            smooth=smooth, good=good, t=t, bin_hz=bin_hz, tint=data["tint"])


def match_sessions(candidates, other, tol_channels=3):
    """Segna quali candidati ricorrono (stessa frequenza, entro tol_channels) anche in ``other``."""
    freqs = np.array([c["freq_hz"] for c in other]) if other else np.array([])
    for c in candidates:
        tol_hz = tol_channels * 610.35  # risoluzione nativa tipica; solo per il confronto incrociato
        c["altra_sessione"] = bool(freqs.size) and bool(np.any(np.abs(freqs - c["freq_hz"]) <= tol_hz))
    return candidates


def verdict(c):
    if c["mask_nota"]:
        return "coincide con il disturbo gia' noto, mascherato nella calibrazione HI"
    if c.get("altra_sessione"):
        return "stessa frequenza anche nell'altra sessione: origine quasi certamente locale"
    if c["persistence_pct"] > 90:
        return "presente per quasi tutta la sessione: probabile disturbo locale o strumentale"
    return "intermittente: probabile RFI, non escluso con questi soli dati"


def write_csv(candidates, path):
    header = ["frequenza_mhz", "scarto_da_riga_hi_khz", "larghezza_canali", "eccesso_percento",
              "persistenza_percento", "deriva", "nota_disturbo_calibrazione", "altra_sessione", "verdetto"]
    rows = [[f"{c['freq_hz'] / 1e6:.6f}", f"{(c['freq_hz'] - F_HI_HZ) / 1e3:+.3f}", c["width_channels"],
             f"{c['excess_pct']:.2f}", f"{c['persistence_pct']:.1f}", c["drift_note"], c["mask_nota"],
             c.get("altra_sessione", False), verdict(c)] for c in candidates]
    text = "\n".join([",".join(header)] + [",".join(str(x) for x in r) for r in rows])
    Path(path).write_text(text + "\n", encoding="utf-8", newline="\n")


def plot(candidates, extra, title, path):
    freq_mhz = extra["freq"] / 1e6
    fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True,
                             gridspec_kw=dict(height_ratios=[1, 1.6]))
    top = axes[0]
    top.plot(freq_mhz, extra["residual"], lw=.6, color="k")
    top.axhline(extra["threshold"], color="C3", ls="--", lw=.8,
               label=f"soglia ({len(candidates)} candidati)")
    for c in candidates:
        top.annotate(f"{c['freq_hz'] / 1e6:.4f}", (c["freq_hz"] / 1e6, extra["residual"][c["c0"]:c["c1"]].max()),
                    xytext=(0, 8), textcoords="offset points", fontsize=7, ha="center", color="C3")
    top.set_ylabel("eccesso sul fondo (mediana / lisciata - 1)")
    top.set_title(title)
    top.legend(fontsize=8)
    top.grid(alpha=.3)

    good, t, norm, smooth = extra["good"], extra["t"], extra["norm"], extra["smooth"]
    step = max(1, good.sum() // 400)
    rows, order = [], np.flatnonzero(good)
    for i in range(0, len(order), step):
        idx = order[i:i + step]
        rows.append(norm[idx].mean(axis=0))
    grid = np.array(rows) / smooth[None, :] - 1
    im = axes[1].imshow(grid, aspect="auto", origin="upper",
                        extent=[freq_mhz[0], freq_mhz[-1], len(rows), 0],
                        vmin=-0.02, vmax=max(0.02, extra["threshold"] * 3), cmap="inferno")
    axes[1].set_xlabel("frequenza (MHz)")
    axes[1].set_ylabel("tempo (ordine cronologico)")
    fig.colorbar(im, ax=axes[1], label="eccesso sul fondo",
                location="bottom", pad=0.12, fraction=0.05)
    fig.tight_layout()
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="arghhi.tecnofirme",
        description="Screening di righe strette e persistenti negli spettri gia' estratti.")
    ap.add_argument("sessioni", nargs="+", help="una o piu' sessioni (AAAAMMGG-HHMM); con due, "
                    "si controlla anche se gli stessi candidati ricorrono in entrambe")
    ap.add_argument("-c", "--config", action="append",
                    help="file di configurazione; una volta sola o una per sessione, nello stesso ordine")
    ap.add_argument("-o", "--output", default="output")
    ap.add_argument("--sigma", type=float, default=DEFAULT_SIGMA, help="soglia, in deviazioni robuste")
    ap.add_argument("--banda", type=float, default=DEFAULT_HALFBAND_MHZ, help="mezza banda di ricerca (MHz)")
    ap.add_argument("--seti", action="store_true",
                    help="in piu': ricerca di deriva Doppler su una griglia di velocita' (stile "
                         "turboSETI) e test di sensibilita' con segnali sintetici iniettati "
                         "(stile setigen); vedi il README")
    ap.add_argument("--deriva-max", type=float, default=deriva.DEFAULT_DRIFT_MAX_HZ_S,
                    help="con --seti: deriva massima cercata, in Hz/s")
    ap.add_argument("--deriva-passo", type=float, default=deriva.DEFAULT_DRIFT_STEP_HZ_S,
                    help="con --seti: passo della griglia di derive, in Hz/s")
    args = ap.parse_args(argv)

    configs = args.config or ["config.toml"]
    if len(configs) == 1:
        configs = configs * len(args.sessioni)
    elif len(configs) != len(args.sessioni):
        ap.error("-c va dato una volta sola o una volta per sessione")

    runs = []
    for session, config_path in zip(args.sessioni, configs):
        cfg = load_config(config_path)
        folder = session_folder(args.output, session)
        paths = sorted((folder / "spettri").glob("*.npz"))
        if not paths:
            raise FileNotFoundError(f"nessuno spettro in {folder / 'spettri'}")
        data = load_spectra(paths)
        print(f"\n--- {folder.name} ---")
        print(f"risoluzione nativa: {data['fs'] / data['spec'].shape[1]:.1f} Hz / {data['tint']:.0f} s "
              "(non e' una ricerca SETI a sub-Hz: vedi il README)")
        candidates, extra = find_candidates(data, cfg, args.banda, args.sigma, log=print)
        runs.append((folder, cfg, data, candidates, extra))

    for i, (folder, cfg, data, candidates, extra) in enumerate(runs):
        other = runs[1 - i][3] if len(runs) == 2 else []
        match_sessions(candidates, other)
        print(f"\n{folder.name}: {len(candidates)} candidati")
        for c in candidates[:12]:
            print(f"  {c['freq_hz'] / 1e6:.4f} MHz  eccesso {c['excess_pct']:5.1f}%  "
                  f"persistenza {c['persistence_pct']:5.1f}%  {c['drift_note']}  -  {verdict(c)}")
        write_csv(candidates, folder / "14_candidati_banda_stretta.csv")
        plot(candidates, extra, folder.name, folder / "14_candidati_banda_stretta.png")

        if args.seti:
            print(f"\n{folder.name}: ricerca di deriva Doppler (--deriva-max {args.deriva_max:g} Hz/s, "
                  f"passo {args.deriva_passo:g} Hz/s)")
            drift_candidates, drift_extra = deriva.dedrift_search(
                data, cfg, args.deriva_max, args.deriva_passo, log=print)
            deriva.mark_drift_only(drift_candidates, candidates, bin_hz=extra["bin_hz"])
            for c in drift_candidates[:12]:
                tag = "SOLO con la deriva" if c["solo_con_deriva"] else "gia' visto senza deriva"
                print(f"  {c['freq_hz'] / 1e6:.4f} MHz  deriva {c['drift_hz_s']:+.2f} Hz/s  "
                      f"eccesso {c['excess_sigma']:.1f} sigma  -  {tag}")
            deriva.write_drift_csv(drift_candidates, folder / "15_ricerca_deriva.csv")
            deriva.plot_drift(drift_candidates, drift_extra, folder.name, folder / "15_ricerca_deriva.png")

            print(f"\n{folder.name}: test di sensibilita' con segnali sintetici (stile setigen)")
            sens_rows = deriva.sensitivity_grid(
                data, cfg, drift_rates_hz_s=[0.0, args.deriva_max / 2, args.deriva_max],
                snr_sigma_values=[4.0, 6.0, 8.0, 12.0, 20.0], log=print)
            deriva.write_sensitivity_csv(sens_rows, folder / "16_sensibilita_sintetica.csv")
            deriva.plot_sensitivity(sens_rows, folder.name, folder / "16_sensibilita_sintetica.png")
        print(f"risultati in {folder}")


if __name__ == "__main__":
    main()
