"""Calcola Tsys da una coppia di registrazioni caldo/freddo (carico 50 ohm).

Uso:
    .venv\\Scripts\\python.exe calibrazioni\\calcola_tsys.py calibrazioni\\parametri.toml
"""
import sys
import tomllib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arghhi.config import load_config
from arghhi.extract import spectra_from_recording
from arghhi.reduce import remove_dc
from arghhi.sigmf import find_recordings


def potenza_media_banda(raw_dir, cfg):
    """Potenza media nella banda utile (stessa di reduce.py), su tutte le registrazioni della cartella."""
    recs = find_recordings(raw_dir)
    if not recs:
        raise FileNotFoundError(f"nessuna registrazione .sigmf-meta in {raw_dir}")
    potenze = []
    for rec in recs:
        spec, _, _ = spectra_from_recording(rec, cfg.integration_s, cfg.nfft)
        spec = remove_dc(spec, cfg.dc_halfwidth_bins)
        nfft = spec.shape[1]
        freq = rec.center_hz + (np.arange(nfft) - nfft // 2) * rec.sample_rate / nfft
        keep = np.abs(freq - rec.center_hz) <= cfg.usable_halfband_mhz * 1e6
        potenze.append(float(spec[:, keep].mean()))
    return float(np.mean(potenze))


def main():
    params_path = Path(sys.argv[1] if len(sys.argv) > 1 else "calibrazioni/parametri.toml")
    with params_path.open("rb") as f:
        p = tomllib.load(f)
    cfg = load_config(p["config"])

    p_caldo = potenza_media_banda(p["caldo"]["cartella_raw"], cfg)
    p_freddo = potenza_media_banda(p["freddo"]["cartella_raw"], cfg)
    t_caldo = float(p["caldo"]["temperatura_k"])
    t_freddo = float(p["freddo"]["temperatura_k"])

    y = p_caldo / p_freddo
    if y <= 1:
        print(f"ATTENZIONE: Y = {y:.4f} <= 1 (potenza col carico freddo >= potenza col carico caldo), "
              f"controlla le registrazioni e le temperature")
        return
    tsys = (t_caldo - y * t_freddo) / (y - 1)

    print(f"P_caldo = {p_caldo:.6g}, P_freddo = {p_freddo:.6g}")
    print(f"Y = {y:.4f}")
    print(f"Tsys = {tsys:.1f} K  (T_caldo = {t_caldo:.2f} K, T_freddo = {t_freddo:.2f} K)")


if __name__ == "__main__":
    main()
