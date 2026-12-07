"""Analisi ulteriori sui profili calibrati: panoramica, residui, struttura galattica, rumore."""
from datetime import datetime
from zoneinfo import ZoneInfo

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

R0_KPC, V0_KMS = 8.15, 236.0        # distanza e velocita' di rotazione del Sole (Reid et al. 2019)
TERMINAL_THRESHOLD = 0.005          # soglia sul bordo della riga, in P/P_rif (circa 2 K)
PEAK_THRESHOLD = 0.006
DATA, MODEL = "#2a78d6", "#e34948"


def terminal_velocity(v, profile, threshold=TERMINAL_THRESHOLD, run=3):
    """Massima velocita' positiva a cui il profilo supera la soglia per `run` canali di fila."""
    smooth = np.convolve(profile, np.ones(3) / 3, "same")
    above = smooth >= threshold
    for i in range(len(v) - 1, run - 2, -1):
        if v[i] <= 0:
            break
        if above[i - run + 1:i + 1].all():
            return float(v[i])
    return float("nan")


def rotation_point(l_deg, v_terminal):
    """Metodo del punto tangente (0 < l < 90): raggio galattocentrico (kpc) e velocita' (km/s)."""
    s = np.sin(np.radians(l_deg))
    return R0_KPC * s, v_terminal + V0_KMS * s


def outer_position(l_deg, b_deg, v_lsr):
    """Distanza cinematica di gas esterno all'orbita solare, con rotazione piatta.

    Restituisce (raggio galattocentrico, distanza dal Sole proiettata sul piano, quota z) in kpc,
    oppure None se la velocita' non corrisponde a gas esterno.
    """
    l, b = np.radians(l_deg), np.radians(b_deg)
    proj = V0_KMS * np.sin(l) * np.cos(b)
    if v_lsr >= 0 or v_lsr + proj <= 0:
        return None
    radius = R0_KPC * proj / (v_lsr + proj)
    distance = R0_KPC * np.cos(l) + np.sqrt(radius ** 2 - (R0_KPC * np.sin(l)) ** 2)
    return float(radius), float(distance), float(distance * np.tan(b))


def outer_peak(v, profile, window=(-100.0, -20.0), threshold=PEAK_THRESHOLD):
    """Velocita' del massimo a velocita' negative, solo se e' un vero picco interno alla finestra."""
    smooth = np.convolve(profile, np.ones(7) / 7, "same")
    idx = np.flatnonzero((v >= window[0]) & (v <= window[1]))
    k = idx[np.argmax(smooth[idx])]
    if smooth[k] < threshold or k in (idx[0], idx[-1]):
        return float("nan")
    return float(v[k])


def radial_velocity(l_deg, b_deg, distance_kpc):
    """v_LSR attesa (rotazione piatta) e raggio galattocentrico a una data distanza nel piano."""
    l = np.radians(l_deg)
    d = np.asarray(distance_kpc, float)
    radius = np.sqrt(R0_KPC ** 2 + d ** 2 - 2 * R0_KPC * d * np.cos(l))
    v = V0_KMS * np.sin(l) * (R0_KPC / radius - 1) * np.cos(np.radians(b_deg))
    return v, radius


def noise_vs_time(dyn, channels, selected, sizes):
    """Rumore nei canali senza riga mediando n integrazioni consecutive."""
    data = dyn[selected][:, channels]
    out = []
    for n in sizes:
        blocks = len(data) // n
        if blocks < 4:
            break
        mean = data[:blocks * n].reshape(blocks, n, -1).mean(axis=1)
        # differenze fra blocchi vicini: eliminano le ondulazioni fisse della banda
        out.append((n, float(np.std(np.diff(mean, axis=0)) / np.sqrt(2))))
    return out


def _save(fig, path):
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def _units(cfg):
    if cfg.tsys_k:
        return cfg.tsys_k, "temperatura d'antenna (K)"
    return 1.0, "P / P_riferimento - 1"


def _hhmm(t, cfg):
    return datetime.fromtimestamp(t, ZoneInfo(cfg.timezone)).strftime("%H:%M")


def is_suspect(t, cfg):
    """True se l'istante cade in un intervallo disturbato indicato in configurazione."""
    hhmm = _hhmm(t, cfg)
    return any(start <= hhmm <= end for start, end in cfg.suspect_times)


def _write(path, header, rows):
    text = "\n".join([",".join(header)] + [",".join(str(x) for x in r) for r in rows])
    path.write_text(text + "\n", encoding="utf-8")


def all_profiles(blocks, v, out, cfg):
    scale, unit = _units(cfg)
    cmap = plt.get_cmap("viridis")
    colors = [cmap(x) for x in np.linspace(0, 0.9, len(blocks))]
    fig, (a, b) = plt.subplots(1, 2, figsize=(15, 11), gridspec_kw=dict(width_ratios=[1.3, 1]))
    for color, block in zip(colors, blocks):
        a.plot(v, block["profile"] * scale, color=color, lw=1.2)
    a.set_title("Tutti i profili sovrapposti")
    a.set_xlabel("velocita' LSR (km/s)")
    a.set_ylabel(unit)
    a.grid(alpha=.25)
    hours = [(blk["t"] - blocks[0]["t"]) / 3600 for blk in blocks]
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, hours[-1]),
                                             cmap=matplotlib.colors.ListedColormap(colors)),
                       ax=a, location="bottom", pad=0.07)
    ticks = np.linspace(0, hours[-1], 6)
    bar.set_ticks(ticks, labels=[_hhmm(blocks[0]["t"] + h * 3600, cfg) for h in ticks])
    bar.set_label("ora locale")

    step = 0.22 * max(blk["profile"].max() for blk in blocks) * scale
    for i, (color, block) in enumerate(zip(colors, blocks)):
        offset = -i * step
        b.plot(v, block["profile"] * scale + offset, color=color, lw=1)
        b.text(v[-1] + 4, offset, f"{_hhmm(block['t'], cfg)}  l={block['l']:.0f} b={block['b']:+.0f}",
               fontsize=7, va="center")
    b.set_title("In sequenza temporale (dall'alto in basso)")
    b.set_xlabel("velocita' LSR (km/s)")
    b.set_yticks([])
    b.grid(axis="x", alpha=.25)
    for side in ("left", "right", "top"):
        b.spines[side].set_visible(False)
    fig.subplots_adjust(wspace=0.08)
    _save(fig, out / "08_tutti_i_profili.png")


def residuals(blocks, v, comparison, out, cfg):
    scale, unit = _units(cfg)
    res = np.array([blk["profile"] - m / comparison["tsys_k"]
                    for blk, m in zip(blocks, comparison["model"])]) * scale
    limit = np.percentile(np.abs(res), 99)
    fig, ax = plt.subplots(figsize=(10, 8))
    mesh = ax.pcolormesh(v, np.arange(len(blocks)), res, cmap="RdBu_r", vmin=-limit, vmax=limit,
                         shading="nearest")
    ax.invert_yaxis()
    step = max(1, len(blocks) // 12)
    ax.set_yticks(range(0, len(blocks), step), [_hhmm(b["t"], cfg) for b in blocks[::step]])
    ax.set_xlabel("velocita' LSR (km/s)")
    ax.set_ylabel("ora locale")
    ax.set_title("Residui: misura - modello HI4PI (rosso: la misura e' piu' alta)")
    bad = [i for i, blk in enumerate(blocks) if is_suspect(blk["t"], cfg)]
    if bad:
        for edge in (bad[0] - 0.5, bad[-1] + 0.5):
            ax.axhline(edge, color="k", lw=1.2, ls="--")
        ax.text(v[0] + 3, bad[0] + 0.3, "intervallo disturbato", fontsize=8, va="center")
    fig.colorbar(mesh, label=unit)
    _save(fig, out / "09_residui.png")


def integrated_intensity(blocks, v, comparison, out, cfg):
    scale, _ = _units(cfg)
    unit = "K km/s" if cfg.tsys_k else "km/s"
    win = (v >= -100) & (v <= 90)
    dv = v[1] - v[0]
    b = np.array([blk["b"] for blk in blocks])
    meas = np.array([blk["profile"][win].sum() for blk in blocks]) * dv * scale
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(b, meas, "o-", color=DATA, lw=2, label="misura")
    model = [float("nan")] * len(blocks)
    if comparison:
        model = comparison["model"][:, win].sum(axis=1) * dv * scale / comparison["tsys_k"]
        ax.plot(b, model, "s--", color=MODEL, lw=2, label="HI4PI (riscalata)")
    ax.axvline(0, color="0.5", lw=.8, ls=":")
    bad = [blk["b"] for blk in blocks if is_suspect(blk["t"], cfg)]
    if bad:
        ax.axvspan(min(bad), max(bad), color="0.88", label="misura disturbata")
    ax.invert_xaxis()
    ax.set_xlabel("latitudine galattica b (gradi), nel verso del tempo")
    ax.set_ylabel(f"intensita' integrata ({unit})")
    ax.set_title("Quanto idrogeno si vede attraversando il piano galattico")
    ax.legend()
    ax.grid(alpha=.25)
    _save(fig, out / "10_integrale_vs_latitudine.png")
    _write(out / "intensita_integrata.csv", ["ora", "l_deg", "b_deg", "misura", "modello"],
           [[_hhmm(k["t"], cfg), f"{k['l']:.2f}", f"{k['b']:.2f}", f"{m:.3f}", f"{s:.3f}"]
            for k, m, s in zip(blocks, meas, model)])


def rotation(blocks, v, comparison, out, cfg, max_abs_b=6.0):
    rows = []
    for i, blk in enumerate(blocks):
        if abs(blk["b"]) > max_abs_b or not 0 < blk["l"] < 90 or is_suspect(blk["t"], cfg):
            continue
        v_meas = terminal_velocity(v, blk["profile"])
        v_model = (terminal_velocity(v, comparison["model"][i] / comparison["tsys_k"])
                   if comparison else float("nan"))
        if np.isfinite(v_meas):
            radius, speed = rotation_point(blk["l"], v_meas)
            speed_model = rotation_point(blk["l"], v_model)[1]
            rows.append((blk["t"], blk["l"], blk["b"], v_meas, v_model, radius, speed, speed_model))
    if not rows:
        return
    data = np.array(rows)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(data[:, 5], data[:, 6], "o", color=DATA, ms=8, label="misura")
    if comparison:
        ax.plot(data[:, 5], data[:, 7], "s", color=MODEL, ms=7, mfc="none", label="HI4PI, stesso metodo")
    ax.axhline(V0_KMS, color="0.5", ls=":", label=f"rotazione piatta {V0_KMS:.0f} km/s")
    ax.set_ylim(150, 320)
    ax.set_xlabel("raggio galattocentrico R = R0 sin l (kpc)")
    ax.set_ylabel("velocita' di rotazione (km/s)")
    ax.set_title(f"Punto tangente, |b| <= {max_abs_b:g} gradi (senza correzione per fascio e turbolenza)")
    ax.legend()
    ax.grid(alpha=.25)
    _save(fig, out / "11_rotazione_galattica.png")
    _write(out / "rotazione.csv",
           ["ora", "l_deg", "b_deg", "v_terminale_misura", "v_terminale_modello", "R_kpc",
            "V_misura", "V_modello"],
           [[_hhmm(r[0], cfg)] + [f"{x:.2f}" for x in r[1:]] for r in rows])


def outer_arm(blocks, v, out, cfg):
    """Tabella delle distanze cinematiche del picco a velocita' negative."""
    rows = []
    for blk in blocks:
        vp = outer_peak(v, blk["profile"])
        usable = np.isfinite(vp) and not is_suspect(blk["t"], cfg)
        pos = outer_position(blk["l"], blk["b"], vp) if usable else None
        if pos:
            rows.append((blk["t"], blk["l"], blk["b"], vp, *pos))
    _write(out / "braccio_esterno.csv",
           ["ora", "l_deg", "b_deg", "v_picco", "R_kpc", "distanza_kpc", "z_kpc"],
           [[_hhmm(r[0], cfg)] + [f"{x:.2f}" for x in r[1:]] for r in rows])


def _xy(l_deg, d):
    """Vista dall'alto: centro galattico nell'origine, Sole in (0, R0), l = 90 verso destra."""
    l = np.radians(l_deg)
    return d * np.sin(l), R0_KPC - d * np.cos(l)


def galaxy_map(blocks, v, out, cfg, max_abs_b=10.0, d_max=18.0):
    use = [blk for blk in blocks
           if abs(blk["b"]) <= max_abs_b and 0 < blk["l"] < 90 and not is_suspect(blk["t"], cfg)]
    if len(use) < 2:
        return
    use.sort(key=lambda blk: blk["l"])
    scale, unit = _units(cfg)
    vmax = max(blk["profile"].max() for blk in use) * scale
    norm = plt.Normalize(0, vmax)
    cmap = plt.get_cmap("inferno")

    # punto tangente e picco esterno: calcolati prima di disegnare, cosi' d_max e gli assi
    # possono allargarsi per includerli con margine (altrimenti per certe longitudini cadono
    # appena fuori dal bordo fisso e il ventaglio colorato sembra "tagliato" proprio li')
    ref = min(use, key=lambda blk: abs(blk["b"]))
    l_ref = ref["l"]
    d_tan = R0_KPC * np.cos(np.radians(l_ref))
    marks = {"A": 0.6, "B": d_tan, "C": 2 * d_tan}
    vp = outer_peak(v, ref["profile"])
    pos = outer_position(l_ref, 0.0, vp) if np.isfinite(vp) else None
    if pos:
        marks["D"] = pos[1]
    d_max = max(d_max, max(marks.values()) + 3.0)

    fig = plt.figure(figsize=(16, 9))
    grid = fig.add_gridspec(1, 3, width_ratios=[2.3, 1, 0.55], wspace=0.28)
    ax = fig.add_subplot(grid[0])
    curve = fig.add_subplot(grid[1])
    spec = fig.add_subplot(grid[2], sharey=curve)

    # --- mappa: ogni punto della linea di vista prende il segnale alla velocita' attesa li'
    ax.set_facecolor("#10131c")
    phi = np.linspace(0, 2 * np.pi, 400)
    for radius in (4.0, R0_KPC, 12.0, 16.0):
        sun_orbit = radius == R0_KPC
        ax.plot(radius * np.sin(phi), radius * np.cos(phi), color="white" if sun_orbit else "0.55",
                lw=1.1 if sun_orbit else .7, ls="-" if sun_orbit else ":")
        ax.text(-0.5 * radius, 0.866 * radius, f"{radius:.1f} kpc" + (" (orbita del Sole)" if sun_orbit else ""),
                color="white", fontsize=7.5, ha="center", va="bottom")
    ls = np.array([blk["l"] for blk in use])
    edges = np.concatenate(([ls[0] - 0.6], (ls[1:] + ls[:-1]) / 2, [ls[-1] + 0.6]))
    d = np.linspace(0.05, d_max, 500)
    mid = (d[1:] + d[:-1]) / 2
    corners_x, corners_y = [], []
    for i, blk in enumerate(use):
        v_model = radial_velocity(blk["l"], blk["b"], mid)[0]
        values = np.interp(v_model, v, blk["profile"] * scale, left=np.nan, right=np.nan)
        angle, dist = np.meshgrid(edges[i:i + 2], d)
        x, y = _xy(angle, dist)
        ax.pcolormesh(x, y, values[:, None], cmap=cmap, norm=norm, shading="flat", rasterized=True)
        corners_x.append(x[-1]), corners_y.append(y[-1])  # bordo esterno del ventaglio (d = d_max)
    for l_edge in (ls[0] - cfg.beam_fwhm_deg / 2, ls[-1] + cfg.beam_fwhm_deg / 2):
        x, y = _xy(l_edge, np.array([0, d_max]))
        ax.plot(x, y, color="#5fe3ff", lw=1, ls="--")
    ax.text(*_xy(ls[-1] + cfg.beam_fwhm_deg / 2 + 1.5, 15.5), "bordi del fascio", color="#5fe3ff", fontsize=8)

    for name, dist in marks.items():
        x, y = _xy(l_ref, dist)
        ax.plot(x, y, "o", ms=15, mfc="white", mec="black")
        ax.text(x, y, name, ha="center", va="center", fontsize=9, fontweight="bold")
    ax.plot(0, R0_KPC, "*", color="#ffd54a", ms=17, mec="black")
    ax.text(-0.3, R0_KPC - 0.9, "Sole", color="#ffd54a", ha="right")
    ax.plot(0, 0, "+", color="white", ms=13)
    ax.text(0, -0.9, "centro galattico", color="white", ha="center", fontsize=8)
    # cornice che include sempre tutto il ventaglio disegnato e i punti A-D, con un margine
    margin = 2.0
    all_x = np.concatenate(corners_x + [[0.0], [x for x, _ in (_xy(l_ref, d) for d in marks.values())]])
    all_y = np.concatenate(corners_y + [[0.0, R0_KPC], [y for _, y in (_xy(l_ref, d) for d in marks.values())]])
    ax.set_xlim(min(-7.0, all_x.min() - margin), max(17.0, all_x.max() + margin))
    ax.set_ylim(min(-8.0, all_y.min() - margin), max(13.0, all_y.max() + margin))
    ax.set_aspect("equal")
    ax.set_xlabel("kpc")
    ax.set_ylabel("kpc")
    ax.set_title(f"La Galassia vista dall'alto: dove guardavamo (l = {ls[0]:.0f}-{ls[-1]:.0f} gradi)")
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, location="bottom",
                 fraction=0.045, pad=0.08, label=f"segnale alla velocita' attesa in quel punto: {unit}")

    # --- velocita' attesa lungo la linea di vista
    d_line = np.linspace(0, d_max, 600)
    v_line = radial_velocity(l_ref, 0.0, d_line)[0]
    curve.plot(d_line, v_line, color="k", lw=2)
    curve.axhline(0, color="0.6", lw=.8)
    mark_values = {name: float(radial_velocity(l_ref, 0.0, dist)[0]) for name, dist in marks.items()}
    for name, dist in marks.items():
        value = mark_values[name]
        curve.plot(dist, value, "o", ms=15, mfc="white", mec="black")
        curve.text(dist, value, name, ha="center", va="center", fontsize=9, fontweight="bold")
        spec.axhline(value, color="0.7", lw=.8, ls=":")
    curve.set_xlabel("distanza da noi (kpc)")
    curve.set_ylabel("velocita' LSR (km/s)")
    curve.set_title(f"Velocita' attesa a l = {l_ref:.0f}")
    curve.grid(alpha=.25)
    # il punto tangente puo' superare i +-100 km/s per longitudini lontane da 90 gradi
    v_lim = max(100, max(abs(x) for x in mark_values.values()) + 15)
    curve.set_ylim(-v_lim, v_lim)

    spec.plot(ref["profile"] * scale, v, color=DATA, lw=1.5)
    v_top = float(v_line.max())
    spec.axhspan(v_top, v_lim, color="0.88")
    spec.text(0.97, 0.97, "oltre il massimo\nprevisto", transform=spec.transAxes, ha="right",
              va="top", fontsize=7.5)
    spec.set_xlabel("K" if cfg.tsys_k else "P/P rif.")
    spec.set_title(f"Misura {_hhmm(ref['t'], cfg)}")
    spec.tick_params(labelleft=False)
    spec.grid(alpha=.25)

    fig.text(0.62, 0.015,
             "A: gas vicino a noi (v circa 0)      B: punto piu' interno, massima velocita' positiva\n"
             "C: si riattraversa l'orbita del Sole, di nuovo v circa 0      D: picco a velocita' negativa\n"
             "Fra A e C ogni velocita' corrisponde a due distanze (prima e dopo B): non si possono distinguere.\n"
             "La zona brillante prima di C e' il picco vicino a 0 km/s: in buona parte puo' essere il gas vicino (A).\n"
             "Il buco vicino a B non e' un errore: li' la velocita' prevista supera la banda registrata "
             "(stessa fascia grigia \"oltre il massimo previsto\" a destra), quindi non abbiamo quel dato.",
             fontsize=8.5, ha="center", va="bottom")
    fig.subplots_adjust(bottom=0.17)
    _save(fig, out / "12_mappa_galassia.png")


def noise(result, out, cfg):
    v = result["v"]
    lo, hi = cfg.baseline_windows_kms[0]
    channels = (v >= lo) & (v <= hi)
    sizes = [1, 2, 4, 8, 16, 32, 64, 128, 256]
    values = noise_vs_time(result["dyn"], channels, result["good"], sizes)
    if len(values) < 3:
        return
    n = np.array([x[0] for x in values])
    sigma = np.array([x[1] for x in values])
    scale = _units(cfg)[0]
    tau = n * result["tint"]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.loglog(tau, sigma * scale, "o-", color=DATA, lw=2, label="misurato")
    ax.loglog(tau, sigma[0] * scale / np.sqrt(n), "--", color="0.4", label="ideale: 1/radice del tempo")
    ax.set_xlabel("tempo di integrazione (s)")
    ax.set_ylabel("rumore rms (K)" if cfg.tsys_k else "rumore rms")
    ax.set_title("Il rumore cala mediando di piu'? (canali senza riga)")
    ax.legend()
    ax.grid(alpha=.25, which="both")
    _save(fig, out / "13_rumore.png")


def run_all(result, blocks, comparison, out, cfg):
    v = result["v"]
    all_profiles(blocks, v, out, cfg)
    if comparison and np.isfinite(comparison["tsys_k"]):
        residuals(blocks, v, comparison, out, cfg)
    else:
        comparison = None
    integrated_intensity(blocks, v, comparison, out, cfg)
    rotation(blocks, v, comparison, out, cfg)
    outer_arm(blocks, v, out, cfg)
    galaxy_map(blocks, v, out, cfg)
    noise(result, out, cfg)
