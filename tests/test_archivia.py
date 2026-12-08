"""Test su dati sintetici: non servono registrazioni ne' rete."""
import json
import zipfile

import numpy as np

from arghhi.archivia import ARCHIVE_DIR_DEFAULT, archive_in_chunks, default_archive_dir
from arghhi.config import Config

FS = 2.5e6
CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=50, diameter_m=1.0, beam_fwhm_deg=14.8)


def write_recording(folder, name, t0_iso, seconds=0.2):
    n = int(FS * seconds)
    rng = np.random.default_rng(1)
    raw = np.clip(np.round(rng.normal(0, 8, 2 * n)), -127, 127).astype(np.int8)
    raw.tofile(folder / f"{name}.sigmf-data")
    meta = {"global": {"core:datatype": "ci8_le", "core:sample_rate": FS},
            "captures": [{"core:frequency": 1420.4e6, "core:datetime": t0_iso}]}
    (folder / f"{name}.sigmf-meta").write_text(json.dumps(meta))


def test_default_archive_dir_prefers_env_var(tmp_path, monkeypatch):
    target = tmp_path / "altrove"
    monkeypatch.setenv("ARGH_ARCHIVE_DIR", str(target))
    assert default_archive_dir() == target


def test_default_archive_dir_falls_back_to_local_archivio(monkeypatch):
    monkeypatch.delenv("ARGH_ARCHIVE_DIR", raising=False)
    monkeypatch.setattr("arghhi.archivia.ARCHIVE_DIR_DEFAULT", "Z:\\percorso-inesistente-per-il-test")
    from pathlib import Path
    assert default_archive_dir() == Path("archivio")


def test_archive_in_chunks_splits_and_deletes_source(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    for i, t0 in enumerate(("2026-12-07T16:00:00Z", "2026-12-07T16:05:00Z", "2026-12-07T16:10:00Z")):
        write_recording(raw, f"onair_astro_{i}", t0)
    dest = tmp_path / "archivio"
    size_each = sum(p.stat().st_size for p in raw.glob("*.sigmf-data")) / 3

    paths = archive_in_chunks(raw, dest, CFG, chunk_bytes=int(size_each * 1.5), delete_source=True)

    assert len(paths) >= 2  # non tutto in un unico blocco
    for p in paths:
        with zipfile.ZipFile(p) as z:
            assert "SHA256SUMS" in z.namelist()
    assert not list(raw.glob("*.sigmf-data"))
    assert not list(raw.glob("*.sigmf-meta"))


def test_archive_in_chunks_is_restartable(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    write_recording(raw, "onair_astro_0", "2026-12-07T16:00:00Z")
    dest = tmp_path / "archivio"

    first = archive_in_chunks(raw, dest, CFG, chunk_bytes=10_000_000_000, delete_source=False)
    mtime = first[0].stat().st_mtime
    second = archive_in_chunks(raw, dest, CFG, chunk_bytes=10_000_000_000, delete_source=False)

    assert second == first
    assert second[0].stat().st_mtime == mtime  # non riscritto, solo riverificato
