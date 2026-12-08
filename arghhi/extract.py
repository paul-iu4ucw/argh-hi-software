"""Passo 1: dai campioni IQ a uno spettro dinamico (tempo x frequenza) per file.

E' l'unico passo che legge i dati grezzi; il risultato e' salvato in cache.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy import fft as sfft

from .sigmf import find_recordings

CHUNK_FRAMES = 512


def spectra_from_recording(rec, integration_s, nfft):
    """Restituisce (spettri [n_int, nfft] float32, statistiche [n_int, 2], durata effettiva).

    statistiche: deviazione standard dei campioni (LSB) e frazione saturata.
    L'ultima integrazione incompleta viene scartata.
    """
    frames_per_int = max(1, int(round(integration_s * rec.sample_rate / nfft)))
    n_int = rec.n_samples // (frames_per_int * nfft)
    window = np.hanning(nfft).astype(np.float32)
    norm = float(np.sum(window ** 2))

    spec = np.zeros((n_int, nfft), np.float32)
    stats = np.zeros((n_int, 2), np.float32)
    with rec.data_path.open("rb") as f:
        for k in range(n_int):
            power = np.zeros(nfft, np.float64)
            sq_sum, clipped, left = 0.0, 0, frames_per_int
            while left:
                n = min(left, CHUNK_FRAMES)
                raw = np.fromfile(f, dtype=np.int8, count=n * nfft * 2)
                clipped += int(np.count_nonzero((raw == 127) | (raw == -128)))
                iq = raw.astype(np.float32).view(np.complex64).reshape(n, nfft)
                iq -= iq.mean()
                sq_sum += float(np.sum(iq.real ** 2 + iq.imag ** 2, dtype=np.float64))
                out = sfft.fft(iq * window, axis=1, overwrite_x=True)
                power += np.sum(out.real ** 2 + out.imag ** 2, axis=0, dtype=np.float64)
                left -= n
            total = frames_per_int * nfft
            spec[k] = np.fft.fftshift(power / (frames_per_int * norm))
            stats[k] = np.sqrt(sq_sum / (2 * total)), clipped / (2 * total)
    return spec, stats, frames_per_int * nfft / rec.sample_rate


def _cache_path(rec, cache_dir, integration_s, nfft):
    return Path(cache_dir) / f"{rec.name}_n{nfft}_t{integration_s:g}.npz"


def _process(args):
    rec, cache_dir, integration_s, nfft = args
    out = _cache_path(rec, cache_dir, integration_s, nfft)
    spec, stats, tint = spectra_from_recording(rec, integration_s, nfft)
    tmp = out.with_suffix(".tmp.npz")
    np.savez(tmp, spec=spec, stats=stats, tint=tint, t0=rec.t0_unix,
             fs=rec.sample_rate, fc=rec.center_hz, size=rec.n_samples)
    tmp.replace(out)
    return f"{rec.name}: {len(spec)} integrazioni"


def _is_cached(rec, cache_dir, integration_s, nfft):
    out = _cache_path(rec, cache_dir, integration_s, nfft)
    if not out.exists():
        return False
    with np.load(out) as z:
        return int(z["size"]) == rec.n_samples


def extract_recordings(recs, cache_dir, integration_s=5.0, nfft=4096, jobs=4, log=print):
    """Come extract(), ma da una lista di Recording gia' selezionata dal chiamante."""
    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    todo = [r for r in recs if not _is_cached(r, cache_dir, integration_s, nfft)]
    log(f"{len(recs)} registrazioni ({sum(r.duration_s for r in recs) / 3600:.2f} h), "
        f"{len(todo)} da elaborare")
    if todo:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(_process, (r, cache_dir, integration_s, nfft)) for r in todo]
            for i, fut in enumerate(as_completed(futures), 1):
                log(f"[{i}/{len(todo)}] {fut.result()}")
    return [_cache_path(r, cache_dir, integration_s, nfft) for r in recs]


def extract(raw_dir, cache_dir, integration_s=5.0, nfft=4096, jobs=4, log=print):
    cache_dir = Path(cache_dir)
    pattern = f"*_n{nfft}_t{integration_s:g}.npz"
    recs = find_recordings(raw_dir)
    if not recs:
        # dati grezzi archiviati altrove: bastano gli spettri gia' estratti
        cached = sorted(cache_dir.glob(pattern))
        if cached:
            log(f"nessun dato grezzo in {raw_dir}: uso {len(cached)} spettri gia' estratti in {cache_dir}")
            return cached
        raise FileNotFoundError(f"nessun file .sigmf-meta in {raw_dir}")
    paths = extract_recordings(recs, cache_dir, integration_s, nfft, jobs, log)
    # alcuni file grezzi di questa stessa sessione possono essere stati cancellati nel frattempo
    # (es. per fare spazio, a meta' sessione): i loro spettri restano validi in cache e vanno
    # tenuti, non solo quelli dei file grezzi ancora presenti in raw_dir.
    extra = sorted(set(cache_dir.glob(pattern)) - set(paths))
    if extra:
        log(f"{len(extra)} spettri gia' estratti in precedenza (file grezzi non piu' presenti) inclusi comunque")
        paths = sorted(set(paths) | set(extra))
    return paths


def load_spectra(paths):
    """Concatena i file di cache in ordine di tempo. Restituisce un dizionario."""
    times, specs, stats = [], [], []
    fs = fc = tint = None
    for p in paths:
        with np.load(p) as z:
            n = len(z["spec"])
            if n == 0:
                continue
            if fs is not None and (float(z["fs"]) != fs or float(z["fc"]) != fc):
                raise ValueError(f"{p}: sample rate o frequenza centrale diversi dagli altri file")
            fs, fc, tint = float(z["fs"]), float(z["fc"]), float(z["tint"])
            times.append(float(z["t0"]) + (np.arange(n) + 0.5) * tint)
            specs.append(z["spec"])
            stats.append(z["stats"])
    t = np.concatenate(times)
    order = np.argsort(t)
    return dict(t=t[order], spec=np.vstack(specs)[order], stats=np.vstack(stats)[order],
                fs=fs, fc=fc, tint=tint)
