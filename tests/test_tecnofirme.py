import numpy as np
import pytest

from arghhi.config import Config
from arghhi.tecnofirme import _drift_from_centroids, find_candidates, match_sessions, verdict

FS = 2_500_000.0
FC = 1420405751.0
NFFT = 4096
BIN_HZ = FS / NFFT

CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=57, diameter_m=1.0, beam_fwhm_deg=14.8,
             mask_mhz=((1419.945, 1420.045),))


def synthetic_data(tone_channel=None, duty=1.0, amplitude=0.25, n=200, dt=20.0, seed=0):
    rng = np.random.default_rng(seed)
    spec = rng.normal(1.0, 0.01, (n, NFFT)).astype(np.float64)
    if tone_channel is not None:
        on = rng.random(n) < duty
        spec[on, tone_channel] *= 1 + amplitude
        spec[on, tone_channel + 1] *= 1 + amplitude * 0.6
    t = np.arange(n) * dt + 1_795_948_000.0
    return dict(t=t, spec=spec, stats=np.zeros((n, 2)), fs=FS, fc=FC, tint=dt)


def test_strong_persistent_tone_is_detected_at_the_right_frequency():
    offset_channels = 300  # entro la mezza banda di ricerca (0.7 MHz / 610 Hz ~ 1147 canali)
    data = synthetic_data(tone_channel=NFFT // 2 + offset_channels, duty=0.85)
    candidates, _ = find_candidates(data, CFG, log=lambda *_: None)
    assert candidates, "il tono iniettato non e' stato trovato"
    best = candidates[0]
    expected_freq = FC + offset_channels * BIN_HZ
    assert best["freq_hz"] == pytest.approx(expected_freq, abs=2 * BIN_HZ)
    assert 60 < best["persistence_pct"] <= 100  # iniettato all'85%, con margine per la soglia a meta'


def test_absent_tone_gives_no_candidates():
    data = synthetic_data(tone_channel=None)
    candidates, _ = find_candidates(data, CFG, log=lambda *_: None)
    assert candidates == []


def test_known_mask_frequency_is_flagged_and_explained():
    offset_hz = 1420.0e6 - FC  # dentro mask_mhz = (1419.945, 1420.045)
    channel = NFFT // 2 + round(offset_hz / BIN_HZ)
    data = synthetic_data(tone_channel=channel, duty=0.9)
    candidates, _ = find_candidates(data, CFG, log=lambda *_: None)
    assert candidates[0]["mask_nota"]
    assert "disturbo" in verdict(candidates[0])


def test_match_sessions_finds_same_frequency_and_rejects_different_ones():
    a = [dict(freq_hz=1420.1e6, mask_nota=False, persistence_pct=70)]
    same = [dict(freq_hz=1420.1e6 + 100.0)]      # entro la tolleranza di 3 canali (~1.8 kHz)
    different = [dict(freq_hz=1421.0e6)]
    match_sessions(a, same)
    assert a[0]["altra_sessione"] is True
    assert "quasi certamente locale" in verdict(a[0])
    match_sessions(a, different)
    assert a[0]["altra_sessione"] is False


def test_drift_from_centroids_flat_vs_drifting():
    flat = [(0.0, 50.0), (900.0, 50.3), (1800.0, 49.8), (2700.0, 50.1)]
    slope, note = _drift_from_centroids(flat, bin_hz=BIN_HZ, total_span_s=2700.0)
    assert slope is None and "nessuna deriva" in note

    true_slope_hz_s = 0.5
    drifting = [(tm, 50.0 + true_slope_hz_s * tm / BIN_HZ) for tm in (0.0, 900.0, 1800.0, 2700.0)]
    slope, note = _drift_from_centroids(drifting, bin_hz=BIN_HZ, total_span_s=2700.0)
    assert slope == pytest.approx(true_slope_hz_s, rel=0.05)
    assert "Hz/s" in note
