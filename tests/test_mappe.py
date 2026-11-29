from dataclasses import replace

import numpy as np
import pytest

from arghhi.config import Config
from arghhi.mappe import (V_GRID, add_observation, build, good_profiles, load_db, plane_grid,
                          sky_grid)

CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=57, diameter_m=1.0, beam_fwhm_deg=14.8, tsys_k=372.0)
T0 = 1_795_948_200.0


def fake_observation():
    v = np.arange(-120.0, 121.0)
    result = dict(t=np.array([T0, T0 + 600]), v=v, off_corrected=False)
    blocks = [dict(t=T0 + k * 600, l=50.0 + k, b=1.0, ra=290.0, dec=13.0,
                   profile=0.05 * np.exp(-0.5 * (v / 10) ** 2)) for k in range(3)]
    return result, blocks


def test_add_read_and_replace(tmp_path):
    result, blocks = fake_observation()
    add_observation(result, blocks, None, CFG, tmp_path)
    add_observation(result, blocks, None, CFG, tmp_path)  # stessa osservazione: niente doppioni
    (obs,) = load_db(tmp_path)
    assert len(obs.rows) == 3 and obs.beam == 14.8
    assert obs.profiles[0][V_GRID == 0][0] == pytest.approx(0.05 * 372, abs=0.01)
    assert np.isnan(obs.profiles[0][V_GRID == 180][0])


def test_disturbed_profiles_are_excluded(tmp_path):
    result, blocks = fake_observation()
    add_observation(result, blocks, None, replace(CFG, suspect_times=(("00:00", "23:59"),)), tmp_path)
    assert len(good_profiles(load_db(tmp_path))[0]) == 0


def test_needs_measured_tsys(tmp_path):
    result, blocks = fake_observation()
    with pytest.raises(ValueError):
        add_observation(result, blocks, None, replace(CFG, tsys_k=None), tmp_path)


def test_sky_grid_covers_only_the_beam():
    lon, lat, grid = sky_grid(np.array([50.0]), np.array([0.0]), np.array([10.0]), np.array([7.0]))
    covered_lat, covered_lon = np.nonzero(np.isfinite(grid))
    assert np.nanmax(grid) == pytest.approx(7)
    assert np.all(np.abs(lon[covered_lon] - 50) <= 6) and np.all(np.abs(lat[covered_lat]) <= 6)


def test_plane_grid_reports_directions_without_valid_data():
    profile = np.where(V_GRID >= -50, 1.0, np.nan)
    _, _, grid, seen = plane_grid(np.array([90.0]), np.array([0.0]), np.array([14.8]), profile[None],
                                  with_seen=True)
    assert (seen & np.isnan(grid)).any()      # oltre l'intervallo valido
    assert not (~seen & np.isfinite(grid)).any()


def test_build_maps(tmp_path):
    result, blocks = fake_observation()
    add_observation(result, blocks, None, CFG, tmp_path)
    build(tmp_path, log=lambda *_: None)
    for name in ("mappa_cielo.png", "mappa_longitudine_velocita.png", "mappa_galassia.png", "mappa_riferimenti.png",
                 "osservazioni.csv"):
        assert (tmp_path / name).exists()
