"""Test su dati sintetici: non servono registrazioni ne' rete."""
import json
import zipfile

import numpy as np

from arghhi.archivia import (ARCHIVE_DIR_DEFAULT, archive_in_chunks, archive_session_incrementally,
                              default_archive_dir)
from arghhi.config import Config
from arghhi.sessione import folder_name, session_id
from arghhi.sigmf import find_recordings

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


def test_default_archive_dir_required_skips_local_fallback(monkeypatch):
    monkeypatch.delenv("ARGH_ARCHIVE_DIR", raising=False)
    monkeypatch.setattr("arghhi.archivia.ARCHIVE_DIR_DEFAULT", "Z:\\percorso-inesistente-per-il-test")
    assert default_archive_dir(required=True) is None


def test_default_archive_dir_required_still_prefers_env_var(tmp_path, monkeypatch):
    target = tmp_path / "altrove"
    monkeypatch.setenv("ARGH_ARCHIVE_DIR", str(target))
    assert default_archive_dir(required=True) == target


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


def test_archive_session_incrementally_reuses_one_folder_and_renames(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    dest = tmp_path / "archivio"
    write_recording(raw, "onair_astro_0", "2026-12-07T16:00:00Z")
    write_recording(raw, "onair_astro_1", "2026-12-07T16:05:00Z")
    recs = find_recordings(raw)
    key = session_id(recs[0].t0_unix, CFG.timezone)

    paths1 = archive_session_incrementally(raw, dest, CFG, key, recs[:1], delete_source=True)
    assert [p.name for p in paths1] == ["parte1.zip"]
    folders = [p for p in dest.iterdir() if p.is_dir()]
    assert len(folders) == 1
    end1 = recs[0].t0_unix + recs[0].duration_s
    assert folders[0].name == folder_name(recs[0].t0_unix, end1, CFG.az_deg, CFG.el_deg, CFG.timezone)

    paths2 = archive_session_incrementally(raw, dest, CFG, key, recs[1:], delete_source=True)
    assert [p.name for p in paths2] == ["parte2.zip"]
    folders = [p for p in dest.iterdir() if p.is_dir()]
    assert len(folders) == 1  # stessa cartella, non una nuova
    assert (folders[0] / "parte1.zip").exists()
    assert (folders[0] / "parte2.zip").exists()
    # rinominata con l'orario di fine piu' recente (dalla seconda registrazione, non piu' la prima)
    end2 = recs[1].t0_unix + recs[1].duration_s
    assert folders[0].name == folder_name(recs[0].t0_unix, end2, CFG.az_deg, CFG.el_deg, CFG.timezone)


def test_archive_session_incrementally_no_recordings_is_noop(tmp_path):
    dest = tmp_path / "archivio"
    assert archive_session_incrementally(tmp_path, dest, CFG, "20261207-1600", []) == []
    assert not dest.exists()


def test_archive_session_incrementally_keeps_source_without_delete(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    dest = tmp_path / "archivio"
    write_recording(raw, "onair_astro_0", "2026-12-07T16:00:00Z")
    recs = find_recordings(raw)
    key = session_id(recs[0].t0_unix, CFG.timezone)

    archive_session_incrementally(raw, dest, CFG, key, recs, delete_source=False)

    assert (raw / "onair_astro_0.sigmf-data").exists()


def test_archive_session_incrementally_splits_and_keeps_numbering_across_calls(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    dest = tmp_path / "archivio"
    for i, t0 in enumerate(("2026-12-07T16:00:00Z", "2026-12-07T16:05:00Z", "2026-12-07T16:10:00Z")):
        write_recording(raw, f"onair_astro_{i}", t0)
    recs = find_recordings(raw)
    key = session_id(recs[0].t0_unix, CFG.timezone)
    size_each = sum(p.stat().st_size for p in raw.glob("*.sigmf-data")) / 3

    first = archive_session_incrementally(raw, dest, CFG, key, recs,
                                           chunk_bytes=int(size_each * 2.5), delete_source=True)
    assert [p.name for p in first] == ["parte1.zip", "parte2.zip"]

    write_recording(raw, "onair_astro_3", "2026-12-07T16:15:00Z")
    more = find_recordings(raw)
    second = archive_session_incrementally(raw, dest, CFG, key, more, delete_source=True)
    assert [p.name for p in second] == ["parte3.zip"]
