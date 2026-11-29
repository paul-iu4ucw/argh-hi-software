"""Figure."""
from datetime import datetime
from zoneinfo import ZoneInfo

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def _dates(t, tz):
    return mdates.date2num([datetime.fromtimestamp(x, tz) for x in np.atleast_1d(t)])


def _hhmm(t, tz):
    return datetime.fromtimestamp(t, tz).strftime("%H:%M")


def _save(fig, path):
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def _time_axis(axis, tz):
    axis.set_major_formatter(mdates.DateFormatter("%H:%M", tz=tz))


def raw_spectrum(result, out, cfg):
    fig, ax = plt.subplots(figsize=(11, 4))
    mhz = result["freq"] / 1e6
    ax.plot(mhz, 10 * np.log10(result["mean_spectrum"] / np.median(result["mean_spectrum"])),
            lw=.8, color="k", label="mediana di tutta la sessione")
    ax.axvline(1420.405752, color="C3", ls="--", lw=.8, label="riga HI a riposo")
    ax.set_xlabel("frequenza (MHz)")
    ax.set_ylabel("potenza (dB)")
    ax.set_title("Spettro medio non calibrato (banda utile)")
    ax.legend()
    ax.grid(alpha=.3)
    _save(fig, out / "01_spettro_grezzo.png")


def waterfall(result, out, cfg, step_s=60.0):
    tz = ZoneInfo(cfg.timezone)
    t, v, dyn, good = result["t"], result["v"], result["dyn"], result["good"]
    edges = np.arange(t[0] - result["tint"] / 2, t[-1] + step_s, step_s)
    grid = np.full((edges.size - 1, v.size), np.nan)
    index = np.digitize(t, edges) - 1
    for k in np.unique(index[good]):
        grid[k] = dyn[good & (index == k)].mean(axis=0)
    vmax = np.nanpercentile(grid, 99.5)
    fig, ax = plt.subplots(figsize=(10, 8))
    mesh = ax.pcolormesh(np.append(v - .5, v[-1] + .5), _dates(edges, tz), grid,
                         vmin=-0.3 * vmax, vmax=vmax, cmap="inferno", rasterized=True)
    ax.invert_yaxis()
    _time_axis(ax.yaxis, tz)
    ax.set_xlabel("velocita' LSR (km/s)")
    ax.set_ylabel("ora locale")
    ax.set_title(f"Spettro dinamico HI, {datetime.fromtimestamp(t[0], tz):%d/%m/%Y}")
    right = ax.twinx()
    right.set_ylim(ax.get_ylim())
    ticks = np.linspace(t[0], t[-1], 7)
    right.set_yticks(_dates(ticks, tz))
    right.set_yticklabels([f"l={result['l'][np.abs(t - x).argmin()]:.0f} "
                           f"b={result['b'][np.abs(t - x).argmin()]:+.0f}" for x in ticks])
    fig.colorbar(mesh, ax=ax, label="P / P_riferimento - 1", pad=0.14)
    _save(fig, out / "02_spettro_dinamico.png")


def profiles(blocks, result, out, cfg, comparison=None):
    tz = ZoneInfo(cfg.timezone)
    v = result["v"]
    ncols = 4
    nrows = int(np.ceil(len(blocks) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(14, 2.4 * nrows), sharex=True, sharey=True,
                             squeeze=False)
    for ax in axes.flat[len(blocks):]:
        ax.set_visible(False)
    for i, (ax, block) in enumerate(zip(axes.flat, blocks)):
        ax.plot(v, block["profile"], lw=.9, color="C0", label="misura")
        if comparison and np.isfinite(comparison["tsys_k"]):
            ax.plot(v, comparison["model"][i] / comparison["tsys_k"], lw=1, color="C3",
                    ls="--", label="HI4PI")
        ax.set_title(f"{_hhmm(block['t'], tz)}  l={block['l']:.0f} b={block['b']:+.0f}", fontsize=9)
        ax.grid(alpha=.3)
    axes[0, 0].legend(fontsize=7)
    if cfg.tsys_k:
        # asse destro in kelvin sull'ultimo riquadro di ogni riga
        for r in range(nrows):
            last = axes[r, min(ncols, len(blocks) - r * ncols) - 1]
            kelvin = last.secondary_yaxis("right", functions=(lambda y: y * cfg.tsys_k,
                                                             lambda k: k / cfg.tsys_k))
            kelvin.set_ylabel("T antenna (K)", fontsize=8)
            kelvin.tick_params(labelsize=7)
    fig.supxlabel("velocita' LSR (km/s)")
    fig.supylabel("P / P_riferimento - 1")
    title = f"Profili HI mediati su {cfg.profile_minutes:g} minuti"
    if comparison:
        title += f"   (r = {comparison['r']:.2f} con HI4PI)"
    fig.suptitle(title)
    fig.tight_layout()
    _save(fig, out / "03_profili.png")


def stability(result, out, cfg):
    tz = ZoneInfo(cfg.timezone)
    t, good = result["t"], result["good"]
    x = _dates(t, tz)
    v = result["v"]
    area = result["dyn"][:, np.abs(v) <= 60].sum(axis=1)
    fig, axes = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
    series = [(result["gain"], "potenza fuori riga\n(rel. mediana)"),
              (result["rms"], "rms campioni\n(LSB)"),
              (area, "integrale riga\n|v|<60 km/s")]
    for ax, (y, label) in zip(axes, series):
        ax.plot(x[good], y[good], ".", ms=1.5, color="k")
        ax.set_ylabel(label)
    axes[3].plot(x, result["l"], label="l")
    axes[3].plot(x, result["b"], label="b")
    axes[3].set_ylabel("gradi")
    axes[3].legend()
    axes[3].set_xlabel("ora locale")
    for ax in axes:
        ax.grid(alpha=.3)
    _time_axis(axes[3].xaxis, tz)
    _save(fig, out / "04_stabilita.png")


def intensity(comparison, out, cfg):
    tz = ZoneInfo(cfg.timezone)
    rows = comparison["rows"]
    x = _dates([r["t"] for r in rows], tz)
    fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True)
    axes[0].plot(x, [r["peak_meas_k"] for r in rows], "o-", label="misura (scalata con Tsys globale)")
    axes[0].plot(x, [r["peak_model_k"] for r in rows], "s--", color="C3", label="HI4PI")
    axes[0].set_ylabel("picco (K)")
    axes[0].legend()
    axes[1].plot(x, [r["r"] for r in rows], "o-", color="k")
    axes[1].set_ylabel("correlazione r")
    axes[1].set_xlabel("ora locale")
    _time_axis(axes[1].xaxis, tz)
    for ax in axes:
        ax.grid(alpha=.3)
    _save(fig, out / "06_confronto_intensita.png")


def pointing_map(fit, out, cfg):
    fig, ax = plt.subplots(figsize=(8, 6))
    mesh = ax.pcolormesh(fit["az"], fit["el"], fit["r"], cmap="viridis", shading="nearest")
    ax.plot(cfg.az_deg, cfg.el_deg, "w+", ms=12, label="nominale")
    ax.plot(fit["best_az"], fit["best_el"], "rx", ms=11, label="massimo")
    ax.set_xlabel("azimut (gradi)")
    ax.set_ylabel("elevazione (gradi)")
    ax.set_title("Correlazione con HI4PI in funzione del puntamento")
    ax.legend()
    fig.colorbar(mesh, label="r")
    _save(fig, out / "07_stima_puntamento.png")
