import json
import zipfile
from pathlib import Path

import numpy as np
import pytest

from arghhi.archivia import archive_name, archive_session, group_sessions, verify
from arghhi.config import load_config
from arghhi.sigmf import find_recordings
from arghhi.sessione import folder_name, key_of, rename_folder, resolve_session, session_folder


def write_recording(folder, name, when):
    data = np.round(np.random.default_rng(0).normal(0, 1.5, 200_000)).astype(np.int8)
    data.tofile(folder / f"{name}.sigmf-data")
    meta = {"global": {"core:datatype": "ci8_le", "core:sample_rate": 2.5e6},
            "captures": [{"core:frequency": 1.42e9, "core:datetime": when}]}
    (folder / f"{name}.sigmf-meta").write_text(json.dumps(meta))
    return data


def test_archive_is_lossless_and_compact(tmp_path):
    data = write_recording(tmp_path, "a", "2026-11-29T10:00:00Z")
    out = archive_session(tmp_path, tmp_path / "arch" / "s.zip", log=lambda *_: None)
    with zipfile.ZipFile(out) as z:  # un normale ZIP, leggibile senza trucchi
        assert z.read("a.sigmf-data") == data.tobytes()
        assert z.getinfo("a.sigmf-data").compress_size < 0.4 * data.size
    assert verify(out) == 2
    assert (tmp_path / "a.sigmf-data").exists()


def test_archives_are_grouped_and_named_by_session(tmp_path):
    write_recording(tmp_path, "a", "2026-11-29T10:31:00Z")
    write_recording(tmp_path, "b", "2026-12-05T10:00:00Z")
    groups = group_sessions(find_recordings(tmp_path))
    assert [len(g) for g in groups] == [1, 1]
    cfg = load_config(Path(__file__).parents[1] / "config.toml")
    assert archive_name(groups[0], cfg) == "2026-11-29_1131-1131_az132_el57.zip"


def test_session_from_raw_and_from_cache(tmp_path):
    raw, output = tmp_path / "raw", tmp_path / "output"
    raw.mkdir()
    write_recording(raw, "a", "2026-11-29T10:31:00Z")
    assert resolve_session(raw, output, "Europe/Rome") == "20261129-1131"
    write_recording(raw, "b", "2026-12-05T10:00:00Z")
    with pytest.raises(ValueError):
        resolve_session(raw, output, "Europe/Rome")

    (output / "20261129-1131" / "spettri").mkdir(parents=True)
    (output / "20261129-1131" / "spettri" / "x.npz").touch()
    empty = tmp_path / "vuota"
    empty.mkdir()
    assert resolve_session(empty, output, "Europe/Rome") == "20261129-1131"


def test_folder_name_and_rename(tmp_path):
    name = folder_name(1_795_948_200, 1_795_948_200 + 3600, 132.0, 57.0, "Europe/Rome")
    assert name == "2026-11-29_1130-1230_az132_el57"
    assert key_of(name) == "20261129-1130"
    old = session_folder(tmp_path, "20261129-1130")
    (old / "spettri").mkdir(parents=True)
    new = rename_folder(old, name)
    assert new.name == name and (new / "spettri").exists()
    assert session_folder(tmp_path, "20261129-1130") == new
