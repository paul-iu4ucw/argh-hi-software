"""Lettura di config.toml."""
import tomllib
from dataclasses import dataclass, replace
from pathlib import Path

from . import C_KMS, F_HI_HZ


@dataclass(frozen=True)
class Config:
    site_name: str
    lat_deg: float
    lon_deg: float
    height_m: float
    timezone: str
    az_deg: float
    el_deg: float
    diameter_m: float
    beam_fwhm_deg: float
    integration_s: float = 5.0
    nfft: int = 4096
    rebin: int = 8
    dc_halfwidth_bins: int = 4
    usable_halfband_mhz: float = 0.65
    profile_minutes: float = 10.0
    off_min_abs_b_deg: float = 25.0
    off_window_minutes: float | None = None  # se dato, riferimento OFF localizzato nel tempo
    gain_window_kms: tuple = ((-135.0, -90.0), (90.0, 135.0))  # in v topocentrica, non LSR
    baseline_windows_kms: tuple = ((-120.0, -90.0), (95.0, 112.0))
    baseline_order: int = 1
    mask_mhz: tuple = ()
    suspect_times: tuple = ()
    map_velocity_limits_kms: tuple | None = None  # intervallo affidabile
    tsys_source: str = "misurata (caldo/freddo)"
    tsys_k: float | None = None  # misurata (caldo/freddo)
    temperatura_url: str | None = None  # GET sul sensore di temperatura del ricevitore, se presente

    def with_pointing(self, az_deg=None, el_deg=None):
        return replace(self,
                       az_deg=self.az_deg if az_deg is None else az_deg,
                       el_deg=self.el_deg if el_deg is None else el_deg)


def beam_fwhm(diameter_m, factor_deg=70.0):
    """Larghezza a meta' potenza (gradi) alla lunghezza d'onda della riga HI."""
    wavelength_m = C_KMS * 1000.0 / F_HI_HZ
    return factor_deg * wavelength_m / diameter_m


def load_config(path):
    with Path(path).open("rb") as f:
        raw = tomllib.load(f)
    site, point, ant = raw["site"], raw["pointing"], raw["antenna"]
    receiver = raw.get("receiver", {})
    proc = dict(raw.get("processing", {}))
    if "gain_window_kms" in proc:
        proc["gain_window_kms"] = tuple(tuple(w) for w in proc["gain_window_kms"])
    if "baseline_windows_kms" in proc:
        proc["baseline_windows_kms"] = tuple(tuple(w) for w in proc["baseline_windows_kms"])
    if "mask_mhz" in proc:
        proc["mask_mhz"] = tuple(tuple(w) for w in proc["mask_mhz"])
    if "suspect_times" in proc:
        proc["suspect_times"] = tuple(tuple(w) for w in proc["suspect_times"])
    if "map_velocity_limits_kms" in proc:
        proc["map_velocity_limits_kms"] = tuple(proc["map_velocity_limits_kms"])
    fwhm = ant.get("beam_fwhm_deg") or beam_fwhm(ant["diameter_m"], ant.get("beam_factor_deg", 70.0))
    return Config(site_name=site["name"], lat_deg=site["lat_deg"], lon_deg=site["lon_deg"],
                  height_m=site.get("height_m", 0.0), timezone=site.get("timezone", "UTC"),
                  az_deg=point["az_deg"], el_deg=point["el_deg"],
                  diameter_m=ant["diameter_m"], beam_fwhm_deg=float(fwhm),
                  tsys_k=raw.get("calibration", {}).get("tsys_k"),
                  tsys_source=raw.get("calibration", {}).get("source", Config.tsys_source),
                  temperatura_url=receiver.get("temperatura_url"), **proc)
