import json

import numpy as np

from arghhi.pubblica import public_config, publish


def test_public_config_rounds_site_coordinates():
    text = "lat_deg = 45.123456\nlon_deg = 9.987654   # x\naz_deg = 132.123\n"
    assert public_config(text) == "lat_deg = 44.66\nlon_deg = 10.47   # x\naz_deg = 132.123\n"


def test_publish_never_includes_raw_data(tmp_path):
    folder = tmp_path / "output" / "2026-11-29_1131-1644_az132_el57"
    (folder / "spettri").mkdir(parents=True)
    np.savez(folder / "spettri" / "a.npz", spec=np.zeros((2, 8)))
    summary = dict(az_deg=132, el_deg=57, beam_fwhm_deg=14.8, hi4pi=None)
    (folder / "riepilogo.json").write_text(json.dumps(summary))
    (folder / "config_usata.toml").write_text("lat_deg = 45.123456\n")

    root, release = tmp_path / "risultati", tmp_path / "rilascio"
    assert len(publish(tmp_path / "output", root, release, log=lambda *_: None)) == 1
    assert "45.123456" not in (root / folder.name / "config.toml").read_text()
    assert [p.name for p in release.iterdir()] == [f"{folder.name}_spettri.zip"]
    assert not list(tmp_path.rglob("*.sigmf-data"))
