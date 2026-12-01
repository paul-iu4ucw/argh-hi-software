import numpy as np
import pytest

from arghhi.config import Config
from arghhi.deriva import (dedrift_search, inject_signal, mark_drift_only, sensitivity_grid)

FS = 2_500_000.0
FC = 1420405751.0
NFFT = 4096
BIN_HZ = FS / NFFT

CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=57, diameter_m=1.0, beam_fwhm_deg=14.8,
             mask_mhz=((1419.945, 1420.045),))


def synthetic_data(n=600, dt=20.0, seed=0):
    rng = np.random.default_rng(seed)
    spec = rng.normal(1.0, 0.01, (n, NFFT)).astype(np.float64)
    t = np.arange(n) * dt + 1_795_948_000.0
    return dict(t=t, spec=spec, stats=np.zeros((n, 2)), fs=FS, fc=FC, tint=dt), rng


def test_dedrift_search_finds_a_drifting_tone_absent_tecnofirme():
    data, rng = synthetic_data()
    good = np.ones(len(data["t"]), bool)
    t = data["t"]
    channel = NFFT // 2 + 300
    drift_true = 1.5  # Hz/s: sul canale 610 Hz, deriva di ~5 canali su 600*20s = 12000s
    inject_signal(data["spec"], t, BIN_HZ, channel, drift_true, amplitude=0.4)

    candidates, extra = dedrift_search(data, CFG, drift_max_hz_s=3.0, drift_step_hz_s=0.25, log=lambda *_: None)
    assert candidates, "il tono a deriva non e' stato trovato"
    best = max(candidates, key=lambda c: c["excess_sigma"])
    expected_freq = FC + (channel - NFFT // 2) * BIN_HZ
    assert best["freq_hz"] == pytest.approx(expected_freq, abs=5 * BIN_HZ)
    assert best["drift_hz_s"] == pytest.approx(drift_true, abs=0.3)


def test_dedrift_search_absent_tone_gives_no_candidates():
    data, _ = synthetic_data()
    candidates, _ = dedrift_search(data, CFG, drift_max_hz_s=2.0, drift_step_hz_s=0.5, log=lambda *_: None)
    assert candidates == []


def test_mark_drift_only_flags_candidates_not_in_flat_screening():
    found_also_flat = [dict(freq_hz=1420.1e6, drift_hz_s=0.0, excess_sigma=10.0, mask_nota=False)]
    only_drift = [dict(freq_hz=1420.3e6, drift_hz_s=2.0, excess_sigma=8.0, mask_nota=False)]
    flat_candidates = [dict(freq_hz=1420.1e6 + 50.0)]  # entro la tolleranza di 3 canali
    mark_drift_only(found_also_flat + only_drift, flat_candidates)
    assert found_also_flat[0]["solo_con_deriva"] is False
    assert only_drift[0]["solo_con_deriva"] is True


def test_sensitivity_grid_recovers_strong_signals_and_not_weak_ones():
    data, _ = synthetic_data(n=400, seed=1)
    rows = sensitivity_grid(data, CFG, drift_rates_hz_s=[0.0, 1.0], snr_sigma_values=[1.0, 15.0],
                            seed=2, log=lambda *_: None)
    assert len(rows) == 4
    for row in rows:
        if row["snr_iniettato"] >= 15.0:
            assert row["trovato"], f"segnale forte non trovato: {row}"
        if row["snr_iniettato"] <= 1.0:
            assert not row["trovato"], f"segnale debolissimo trovato per errore: {row}"
