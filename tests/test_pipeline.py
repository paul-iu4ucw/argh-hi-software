"""Test su dati sintetici: non servono registrazioni ne' rete."""
import json
from pathlib import Path

import numpy as np
import pytest

from arghhi import C_KMS, F_HI_HZ
from arghhi.__main__ import update_pointing_toml
from arghhi.config import Config, beam_fwhm, load_config
from arghhi.extract import extract, load_spectra
from arghhi.geometry import geometry
from arghhi.hi4pi import tile_name
from arghhi.reduce import block_average, reduce, remove_dc
from arghhi.sigmf import find_recordings

FS = 2.5e6

CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=50, diameter_m=1.0, beam_fwhm_deg=14.8)


def write_recording(folder, name, tone_hz, seconds=0.2):
    n = int(FS * seconds)
    rng = np.random.default_rng(1)
    t = np.arange(n) / FS
    iq = rng.normal(0, 8, n) + 1j * rng.normal(0, 8, n) + 20 * np.exp(2j * np.pi * tone_hz * t)
    raw = np.empty(2 * n, np.int8)
    raw[0::2] = np.clip(np.round(iq.real), -127, 127)
    raw[1::2] = np.clip(np.round(iq.imag), -127, 127)
    raw.tofile(folder / f"{name}.sigmf-data")
    raw.tofile(folder / f"{name}.cs8")  # doppione: non deve essere contato
    meta = {"global": {"core:datatype": "ci8_le", "core:sample_rate": FS},
            "captures": [{"core:frequency": F_HI_HZ, "core:datetime": "2026-11-29T10:00:00Z"}]}
    (folder / f"{name}.sigmf-meta").write_text(json.dumps(meta))


def test_extract_puts_tone_at_right_frequency(tmp_path):
    write_recording(tmp_path, "a", tone_hz=300e3)
    assert len(find_recordings(tmp_path)) == 1
    paths = extract(tmp_path, tmp_path / "cache", integration_s=0.05, nfft=1024, jobs=1, log=lambda *_: None)
    data = load_spectra(paths)
    assert data["spec"].shape == (4, 1024)
    freq = (np.arange(1024) - 512) * FS / 1024
    assert freq[data["spec"].mean(axis=0).argmax()] == pytest.approx(300e3, abs=FS / 1024)
    assert data["stats"][:, 0] == pytest.approx(np.sqrt(8 ** 2 + 20 ** 2 / 2), rel=0.05)


def test_example_config_loads():
    cfg = load_config(Path(__file__).parents[1] / "config.toml")
    assert cfg.tsys_k == 372
    assert cfg.beam_fwhm_deg == pytest.approx(14.8, abs=0.1)


def test_cached_spectra_work_without_raw(tmp_path):
    write_recording(tmp_path, "a", tone_hz=100e3)
    args = dict(integration_s=0.05, nfft=1024, jobs=1, log=lambda *_: None)
    paths = extract(tmp_path, tmp_path / "cache", **args)
    for f in tmp_path.glob("a.*"):
        f.unlink()
    assert extract(tmp_path, tmp_path / "cache", **args) == paths


def test_cached_spectra_kept_when_some_raw_deleted_mid_session(tmp_path):
    """Un file grezzo puo' essere cancellato (per fare spazio) mentre altri della stessa
    sessione restano: lo spettro gia' estratto non deve sparire dal risultato."""
    write_recording(tmp_path, "a", tone_hz=100e3)
    write_recording(tmp_path, "b", tone_hz=200e3)
    args = dict(integration_s=0.05, nfft=1024, jobs=1, log=lambda *_: None)
    paths = extract(tmp_path, tmp_path / "cache", **args)
    for f in tmp_path.glob("a.*"):
        f.unlink()
    assert sorted(extract(tmp_path, tmp_path / "cache", **args)) == sorted(paths)


def test_remove_dc():
    spec = np.ones((2, 64), np.float32)
    spec[:, 30:35] = 100
    assert remove_dc(spec, 3) == pytest.approx(1)


def test_beam_of_one_metre_dish():
    assert beam_fwhm(1.0) == pytest.approx(14.8, abs=0.1)


@pytest.mark.parametrize("l, b, name", [(50, 0, "E03"), (84, -20, "D05"), (5, 90, "I01"), (359, -90, "A18")])
def test_tile_name(l, b, name):
    assert tile_name(l, b) == name


def test_geometry_drift():
    t = np.array([0.0, 3600.0]) + 1_795_948_200  # 29/11/2026 circa 10:30 UTC
    geo = geometry(t, CFG)
    assert geo["dec"] == pytest.approx(13.4, abs=0.5)
    assert (geo["ra"][1] - geo["ra"][0]) % 360 == pytest.approx(15.04, abs=0.1)
    assert np.all(np.abs(geo["vcorr"]) < 50)


def test_reduce_recovers_injected_line():
    """Una riga gaussiana presente solo a bassa latitudine deve riemergere in LSR."""
    rng = np.random.default_rng(0)
    n, nfft = 600, 4096
    freq = F_HI_HZ + (np.arange(nfft) - nfft // 2) * FS / nfft
    v = C_KMS * (F_HI_HZ - freq) / F_HI_HZ
    bandpass = 1 + 0.3 * np.sin((freq - F_HI_HZ) / 2e5)
    b = np.linspace(0, 60, n)
    vcorr = np.full(n, -15.0)
    amplitude = np.where(b < 10, 0.2, 0.0)
    line = amplitude[:, None] * np.exp(-0.5 * ((v - (10 - vcorr[:, None])) / 6) ** 2)
    gain = 1 + 0.1 * np.sin(np.arange(n) / 50)
    spec = (gain[:, None] * bandpass * (1 + line) * (1 + rng.normal(0, 0.005, (n, nfft)))).astype(np.float32)

    data = dict(t=np.arange(n) * 5.0, spec=spec, stats=np.zeros((n, 2)), fs=FS, fc=F_HI_HZ, tint=5.0)
    geo = dict(b=b, l=np.full(n, 50.0), ra=np.full(n, 290.0), dec=np.full(n, 13.0), vcorr=vcorr)
    result = reduce(data, geo, CFG, log=lambda *_: None)
    profile = block_average(result, 5)[0]["profile"]

    assert result["v"][profile.argmax()] == pytest.approx(10, abs=2)
    assert profile.max() == pytest.approx(0.2, rel=0.1)
    assert np.abs(profile[result["v"] < -60]).max() < 0.02


def test_update_pointing_toml_replaces_only_the_values(tmp_path):
    """Il nominale scritto a mano e' solo un punto di partenza: deve essere sostituito dalla stima
    del fit, senza toccare commenti o altre righe."""
    path = tmp_path / "osservazione.toml"
    path.write_text(
        "[pointing]\n"
        "az_deg = 144.0                  # nominale: invariato (da confermare)\n"
        "el_deg = 60.0                   # nominale: stima di partenza\n"
        "\n"
        "[antenna]\n"
        "diameter_m = 1.0\n",
        encoding="utf-8",
    )
    update_pointing_toml(path, 146.0, 62.0)
    text = path.read_text(encoding="utf-8")
    assert "az_deg = 146                  # nominale: invariato (da confermare)\n" in text
    assert "el_deg = 62                   # nominale: stima di partenza\n" in text
    assert "diameter_m = 1.0\n" in text
