"""Test su dati sintetici: non servono registrazioni, rete o tasselli HI4PI veri."""
import json
import subprocess
import time
from argparse import Namespace
from pathlib import Path

import numpy as np
import pytest

from arghhi import F_HI_HZ
from arghhi.config import Config
from arghhi.live import (analyze, commit_and_push, current_session, ensure_worktree,
                          group_sessions, list_closed_recordings, maybe_drop_promoted,
                          read_previous_state, rileva_temperatura, write_live)
from arghhi.mappe import read_observation

FS = 2.5e6
T0 = 1_795_948_200.0  # 29/11/2026 circa 10:30 UTC

CFG = Config(site_name="test", lat_deg=44.66, lon_deg=10.47, height_m=100, timezone="Europe/Rome",
             az_deg=132, el_deg=50, diameter_m=1.0, beam_fwhm_deg=14.8, tsys_k=150.0,
             nfft=1024, rebin=4)


def args_ns(**overrides):
    base = dict(no_stima_puntamento=False, min_profili=12, soglia_correlazione=0.9,
                margine_correlazione=0.01, data="data/hi4pi")
    base.update(overrides)
    return Namespace(**base)


def make_data(n_profiles, t0=T0, extra_integrations=0):
    """Spettri sintetici piatti (rumore bianco): bastano per far girare reduce()/block_average()."""
    tint = 5.0
    n = int(n_profiles * CFG.profile_minutes * 60 / tint) + extra_integrations
    rng = np.random.default_rng(0)
    spec = (1 + 0.02 * rng.normal(0, 1, (n, CFG.nfft))).astype(np.float32)
    return dict(t=t0 + np.arange(n) * tint, spec=spec, stats=np.zeros((n, 2), np.float32),
                fs=FS, fc=F_HI_HZ, tint=tint)


class FlatFakeModel:
    """Modello finto solo per non far incespicare compare()/refine(): la posizione stimata
    viene decisa dal fit_pointing finto iniettato in ogni test, non da questo modello."""

    def __init__(self, *_a, **_k):
        self.v = np.arange(-200.0, 201.0, 1.0)

    def spectra(self, ra_deg, dec_deg, v_out):
        n = np.atleast_1d(np.asarray(ra_deg, float)).size
        row = 0.01 * np.exp(-0.5 * (np.asarray(v_out, float) / 15.0) ** 2)
        return np.tile(row, (n, 1))


def fake_fit_pointing_factory(stable_az, stable_el, r_stable, r_background=0.3, on_edge=False):
    """cmp.fit_pointing finto: stesso risultato qualunque sia `blocks` (stima "stabile")."""
    def fake(model, result, blocks, cfg, az_half=14.0, el_half=12.0, step=2.0):
        az = cfg.az_deg + np.arange(-az_half, az_half + step / 2, step)
        el = cfg.el_deg + np.arange(-el_half, el_half + step / 2, step)
        r = np.full((el.size, az.size), r_background)
        i = int(np.argmin(np.abs(el - stable_el)))
        j = int(np.argmin(np.abs(az - stable_az))) if not on_edge else 0
        r[i, j] = r_stable
        return dict(az=az, el=el, r=r, best_az=float(az[j]), best_el=float(el[i]),
                    best_r=float(r_stable), best_tsys_k=150.0,
                    on_edge=bool(on_edge or i in (0, el.size - 1) or j in (0, az.size - 1)))
    return fake


@pytest.fixture(autouse=True)
def fake_sky_model(monkeypatch):
    monkeypatch.setattr("arghhi.hi4pi.SkyModel", lambda *a, **k: FlatFakeModel())


# ---------------------------------------------------------------- sessione corrente
def write_recording(folder, name, t0_iso, seconds=0.2):
    import json as _json
    rng = np.random.default_rng(1)
    n = int(FS * seconds)
    raw = np.clip(np.round(rng.normal(0, 8, 2 * n)), -127, 127).astype(np.int8)
    raw.tofile(folder / f"{name}.sigmf-data")
    meta = {"global": {"core:datatype": "ci8_le", "core:sample_rate": FS},
            "captures": [{"core:frequency": F_HI_HZ, "core:datetime": t0_iso}]}
    (folder / f"{name}.sigmf-meta").write_text(_json.dumps(meta))


def test_list_closed_recordings_excludes_file_being_written(tmp_path):
    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    write_recording(tmp_path, "onair_astro_1420_b", "2026-12-07T15:08:00Z")
    now = time.time()
    (tmp_path / "onair_astro_1420_a.sigmf-data").touch()  # mtime "vecchio" di default nei test? no: ora
    import os
    old = now - 3600
    os.utime(tmp_path / "onair_astro_1420_a.sigmf-data", (old, old))
    os.utime(tmp_path / "onair_astro_1420_b.sigmf-data", (now, now))
    recs = list_closed_recordings(tmp_path, now=now)
    assert [r.name for r in recs] == ["onair_astro_1420_a"]


def test_list_closed_recordings_ignores_other_files(tmp_path):
    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    (tmp_path / "qualcosa_altro.sigmf-meta").write_text("{}")
    import os
    old = time.time() - 3600
    os.utime(tmp_path / "onair_astro_1420_a.sigmf-data", (old, old))
    recs = list_closed_recordings(tmp_path, now=time.time())
    assert len(recs) == 1


def test_current_session_picks_only_last_group(tmp_path):
    import os
    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-01T10:00:00Z")
    write_recording(tmp_path, "onair_astro_1420_b", "2026-12-07T15:00:00Z")
    write_recording(tmp_path, "onair_astro_1420_c", "2026-12-07T15:08:00Z")
    now = time.time()
    for n in ("a", "b", "c"):
        old = now - 3600
        os.utime(tmp_path / f"onair_astro_1420_{n}.sigmf-data", (old, old))
    session_key, group = current_session(tmp_path, "Europe/Rome", now=now)
    assert [r.name for r in group] == ["onair_astro_1420_b", "onair_astro_1420_c"]


def test_current_session_requested_skips_scan(tmp_path):
    session_key, group = current_session(tmp_path, "Europe/Rome", requested="20261206-1111")
    assert session_key == "20261206-1111" and group == []


def test_current_session_continues_despite_deleted_early_raw(tmp_path):
    """Se il primo file grezzo di una sessione e' stato cancellato (fatto spazio) ma lo
    spettro e' gia' in cache, l'id della sessione non deve cambiare al giro successivo."""
    import os
    from datetime import datetime, timezone

    cache_root = tmp_path / "cache"
    old_session_key = "20261207-1702"
    spettri = cache_root / old_session_key / "spettri"
    spettri.mkdir(parents=True)
    old_t0 = T0
    np.savez(spettri / "onair_astro_old_n1024_t5.npz", spec=np.zeros((10, 1)), stats=np.zeros((10, 2)),
             tint=5.0, t0=old_t0, fs=FS, fc=F_HI_HZ, size=10)

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    new_t0 = old_t0 + 10 * 5.0 + 3600  # dopo la fine della cache, entro MAX_GAP_S
    new_iso = datetime.fromtimestamp(new_t0, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    write_recording(raw_dir, "onair_astro_new", new_iso)
    old_mtime = time.time() - 3600
    os.utime(raw_dir / "onair_astro_new.sigmf-data", (old_mtime, old_mtime))

    session_key, group = current_session(raw_dir, "Europe/Rome", cache_root=cache_root, now=time.time())
    assert session_key == old_session_key
    assert [r.name for r in group] == ["onair_astro_new"]


def test_current_session_dal_unix_forces_new_session(tmp_path):
    """Con dal_unix non si riusa l'id della sessione precedente anche se la pausa di registrazione
    e' troppo corta per separarle da sola (es. puntamento cambiato senza fermare la registrazione
    abbastanza a lungo)."""
    import os
    from datetime import datetime, timezone

    cache_root = tmp_path / "cache"
    old_session_key = "20261207-1702"
    spettri = cache_root / old_session_key / "spettri"
    spettri.mkdir(parents=True)
    old_t0 = T0
    np.savez(spettri / "onair_astro_old_n1024_t5.npz", spec=np.zeros((10, 1)), stats=np.zeros((10, 2)),
             tint=5.0, t0=old_t0, fs=FS, fc=F_HI_HZ, size=10)

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    new_t0 = old_t0 + 10 * 5.0 + 3600  # dopo la fine della cache, entro MAX_GAP_S
    new_iso = datetime.fromtimestamp(new_t0, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    write_recording(raw_dir, "onair_astro_new", new_iso)
    old_mtime = time.time() - 3600
    os.utime(raw_dir / "onair_astro_new.sigmf-data", (old_mtime, old_mtime))

    session_key, group = current_session(raw_dir, "Europe/Rome", cache_root=cache_root, now=time.time(),
                                          dal_unix=new_t0 - 1)
    assert session_key != old_session_key
    assert [r.name for r in group] == ["onair_astro_new"]


def test_current_session_dal_unix_excludes_earlier_recordings(tmp_path):
    import os
    from datetime import datetime

    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    write_recording(tmp_path, "onair_astro_1420_b", "2026-12-07T15:08:00Z")
    now = time.time()
    for n in ("a", "b"):
        old = now - 3600
        os.utime(tmp_path / f"onair_astro_1420_{n}.sigmf-data", (old, old))
    cutoff = datetime.fromisoformat("2026-12-07T15:05:00+00:00").timestamp()
    session_key, group = current_session(tmp_path, "Europe/Rome", now=now, dal_unix=cutoff)
    assert [r.name for r in group] == ["onair_astro_1420_b"]


def test_current_session_ignores_cache_too_far_in_the_past(tmp_path):
    import os
    from datetime import datetime, timezone

    cache_root = tmp_path / "cache"
    spettri = cache_root / "20261201-0000" / "spettri"
    spettri.mkdir(parents=True)
    old_t0 = T0
    np.savez(spettri / "onair_astro_old_n1024_t5.npz", spec=np.zeros((10, 1)), stats=np.zeros((10, 2)),
             tint=5.0, t0=old_t0, fs=FS, fc=F_HI_HZ, size=10)

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    new_t0 = old_t0 + 10 * 5.0 + 20 * 3600  # molto oltre MAX_GAP_S
    new_iso = datetime.fromtimestamp(new_t0, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    write_recording(raw_dir, "onair_astro_new", new_iso)
    old_mtime = time.time() - 3600
    os.utime(raw_dir / "onair_astro_new.sigmf-data", (old_mtime, old_mtime))

    session_key, group = current_session(raw_dir, "Europe/Rome", cache_root=cache_root, now=time.time())
    assert session_key != "20261201-0000"


def test_group_sessions_splits_on_gap():
    class R:
        def __init__(self, t0, dur):
            self.t0_unix, self.duration_s = t0, dur
    recs = [R(0, 100), R(200, 100), R(1_000_000, 100)]
    groups = group_sessions(recs)
    assert [len(g) for g in groups] == [2, 1]


# ---------------------------------------------------------------- fasi e puntamento
def test_few_profiles_stays_in_avvio():
    data = make_data(n_profiles=5)
    args = args_ns()
    state, meta, blocks, result, cfg_final = analyze(data, "sess1", "attivo", CFG, args, prev_pt=None)
    assert state["fase"] == "avvio"
    assert "puntamento" not in state and "ra_deg" not in state
    assert meta is None


def test_low_correlation_stays_in_avvio(monkeypatch):
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(CFG.az_deg, CFG.el_deg, r_stable=0.5))
    data = make_data(n_profiles=16)
    args = args_ns()
    state, meta, blocks, result, cfg_final = analyze(data, "sess2", "attivo", CFG, args, prev_pt=None)
    assert state["fase"] == "avvio"
    assert "messaggio" in state
    assert meta is None


def test_on_edge_stays_in_avvio(monkeypatch):
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(CFG.az_deg, CFG.el_deg, r_stable=0.95, on_edge=True))
    data = make_data(n_profiles=16)
    args = args_ns()
    state, meta, blocks, result, cfg_final = analyze(data, "sess3", "attivo", CFG, args, prev_pt=None)
    assert state["fase"] == "avvio"


def test_stable_estimate_reaches_registrazione(monkeypatch, tmp_path):
    stable_az, stable_el = CFG.az_deg + 4.0, CFG.el_deg + 2.0
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(stable_az, stable_el, r_stable=0.95))
    data = make_data(n_profiles=16)
    args = args_ns()
    state, meta, blocks, result, cfg_final = analyze(data, "sess4", "attivo", CFG, args, prev_pt=None)
    assert state["fase"] == "registrazione"
    assert state["puntamento"]["azimut_gradi"] == pytest.approx(stable_az, abs=0.01)
    assert state["puntamento"]["elevazione_gradi"] == pytest.approx(stable_el, abs=0.01)
    assert "ra_deg" in state and "dec_deg" in state
    assert cfg_final.az_deg == pytest.approx(stable_az) and cfg_final.el_deg == pytest.approx(stable_el)

    write_live(tmp_path, "sess4", state, meta, blocks, result, cfg_final)
    obs = read_observation(tmp_path / "live" / "dati" / "sess4.csv")
    assert float(obs.meta["azimut_gradi"]) == pytest.approx(stable_az, abs=0.01)
    assert obs.meta["stato"] == "provvisorio"
    assert len(obs.rows) == len(blocks)
    assert obs.rows[-1]["ra_deg"] == pytest.approx(state["ra_deg"], abs=2.0)


def test_published_pointing_does_not_worsen(monkeypatch, tmp_path):
    """Nessun controllo di stabilita' (stessa soglia di --fit-pointing): basta correlazione
    sufficiente. L'unica protezione rimasta e' che il puntamento pubblicato non peggiora mai."""
    accepted_az, accepted_el = CFG.az_deg + 4.0, CFG.el_deg + 2.0
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(accepted_az, accepted_el, r_stable=0.95))
    data = make_data(n_profiles=16)
    args = args_ns()
    state1, meta1, blocks1, result1, cfg1 = analyze(data, "sess5", "attivo", CFG, args, prev_pt=None)
    assert state1["fase"] == "registrazione"
    write_live(tmp_path, "sess5", state1, meta1, blocks1, result1, cfg1)
    prev = read_previous_state(tmp_path, "sess5")
    assert prev is not None and prev["puntamento"]["azimut_gradi"] == pytest.approx(accepted_az)

    # un secondo giro con una posizione diversa ma correlazione peggiore (entrambe ben dentro la
    # griglia di ricerca, lontane dal bordo): non deve sostituire quella gia' pubblicata.
    other_az = accepted_az + 6.0
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(other_az, accepted_el, r_stable=0.91))
    data2 = make_data(n_profiles=20)
    state2, meta2, blocks2, result2, cfg2 = analyze(data2, "sess5", "attivo", CFG, args, prev_pt=prev["puntamento"])
    assert state2["fase"] == "registrazione"
    assert state2["puntamento"]["azimut_gradi"] == pytest.approx(accepted_az, abs=0.01)
    assert state2["puntamento"]["elevazione_gradi"] == pytest.approx(accepted_el, abs=0.01)

    # un terzo giro con la stessa posizione ma correlazione migliore: stavolta aggiorna, anche se
    # la posizione e' diversa dalla precedente (nessun vincolo di stabilita', solo che non
    # peggiori la correlazione).
    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(other_az, accepted_el, r_stable=0.97))
    state3, meta3, blocks3, result3, cfg3 = analyze(data2, "sess5", "attivo", CFG, args, prev_pt=prev["puntamento"])
    assert state3["fase"] == "registrazione"
    assert state3["puntamento"]["azimut_gradi"] == pytest.approx(other_az, abs=0.01)


def test_published_pointing_ignores_improvement_within_margin(monkeypatch):
    """Un miglioramento di correlazione piu' piccolo di --margine-correlazione non sostituisce il
    puntamento gia' pubblicato: altrimenti, su una cresta piatta della griglia az/el, il
    puntamento accettato rincorrerebbe il rumore da un giro all'altro."""
    accepted_az, accepted_el = CFG.az_deg + 4.0, CFG.el_deg + 2.0
    other_az = accepted_az + 6.0
    args = args_ns()
    prev_pt = dict(azimut_gradi=accepted_az, elevazione_gradi=accepted_el, correlazione=0.95,
                   profili_usati=16, incertezza_gradi=2.0)

    monkeypatch.setattr("arghhi.compare.fit_pointing",
                         fake_fit_pointing_factory(other_az, accepted_el, r_stable=0.955))
    data = make_data(n_profiles=20)
    state, meta, blocks, result, cfg = analyze(data, "sess6", "attivo", CFG, args, prev_pt=prev_pt)
    assert state["fase"] == "registrazione"
    assert state["puntamento"]["azimut_gradi"] == pytest.approx(accepted_az, abs=0.01)
    assert state["puntamento"]["correlazione"] == pytest.approx(0.95, abs=1e-6)


# ---------------------------------------------------------------- scrittura e idempotenza
def test_write_live_rewrites_fully(tmp_path):
    data = make_data(n_profiles=16)
    accepted_az, accepted_el = CFG.az_deg, CFG.el_deg
    import arghhi.compare as cmp_module
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(cmp_module, "fit_pointing", fake_fit_pointing_factory(accepted_az, accepted_el, 0.95))
        args = args_ns()
        state_a, meta_a, blocks_a, result_a, cfg_a = analyze(data, "sess6", "attivo", CFG, args, prev_pt=None)
        write_live(tmp_path, "sess6", state_a, meta_a, blocks_a, result_a, cfg_a)
        n_rows_first = len(read_observation(tmp_path / "live" / "dati" / "sess6.csv").rows)

        data_more = make_data(n_profiles=20)
        state_b, meta_b, blocks_b, result_b, cfg_b = analyze(data_more, "sess6", "attivo", CFG, args,
                                                               prev_pt=state_a["puntamento"])
        write_live(tmp_path, "sess6", state_b, meta_b, blocks_b, result_b, cfg_b)
        obs = read_observation(tmp_path / "live" / "dati" / "sess6.csv")
    assert len(obs.rows) > n_rows_first
    assert len(obs.rows) == len(blocks_b)


# ---------------------------------------------------------------- pubblicazione (ramo live)
def _git(args, cwd, check=True):
    return subprocess.run(["git"] + args, cwd=cwd, capture_output=True, text=True, check=check)


@pytest.fixture
def repo_with_origin(tmp_path):
    origin = tmp_path / "origin.git"
    origin.mkdir()
    _git(["init", "--bare"], origin)
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(["init", "-b", "main"], repo)
    _git(["config", "user.email", "test@test"], repo)
    _git(["config", "user.name", "test"], repo)
    (repo / "readme.txt").write_text("x")
    _git(["add", "readme.txt"], repo)
    _git(["commit", "-m", "init"], repo)
    _git(["remote", "add", "origin", str(origin)], repo)
    return repo, origin


def test_publish_round_trip_no_history_accumulation(repo_with_origin):
    repo, origin = repo_with_origin
    worktree = repo / "live_worktree"
    ensure_worktree(repo, worktree)
    (worktree / "live").mkdir(exist_ok=True)
    (worktree / "live" / "stato.json").write_text('{"a": 1}')
    commit_and_push(worktree, push=True)

    (worktree / "live" / "stato.json").write_text('{"a": 2}')
    commit_and_push(worktree, push=True)

    # "live" e' sia il nome del ramo sia (dentro il checkout) una cartella al primo livello:
    # refs/heads/live toglie l'ambiguita' nei comandi che seguono.
    clone = repo.parent / "check"
    _git(["clone", "--branch", "live", str(origin), str(clone)], repo.parent)
    out = _git(["ls-tree", "-r", "--name-only", "refs/heads/live"], clone).stdout.split()
    assert all(name.startswith("live/") or name == "live" for name in out)
    assert "live/stato.json" in out
    count = _git(["rev-list", "--count", "refs/heads/live"], clone).stdout.strip()
    assert count == "1"
    assert json.loads((clone / "live" / "stato.json").read_text())["a"] == 2


def test_no_push_leaves_only_local(repo_with_origin):
    repo, origin = repo_with_origin
    worktree = repo / "live_worktree"
    ensure_worktree(repo, worktree)
    (worktree / "live").mkdir(exist_ok=True)
    (worktree / "live" / "stato.json").write_text('{"a": 1}')
    commit_and_push(worktree, push=False)
    out = _git(["ls-remote", "--heads", str(origin), "live"], repo).stdout
    assert out.strip() == ""


def test_maybe_drop_promoted_removes_csv_present_on_main(repo_with_origin):
    repo, origin = repo_with_origin
    (repo / "mappe").mkdir()
    (repo / "mappe" / "dati").mkdir()
    (repo / "mappe" / "dati" / "20261206-1111.csv").write_text("# id: 20261206-1111\n")
    _git(["add", "mappe"], repo)
    _git(["commit", "-m", "promossa"], repo)

    worktree = repo / "live_worktree"
    ensure_worktree(repo, worktree)
    (worktree / "live" / "dati").mkdir(parents=True, exist_ok=True)
    (worktree / "live" / "dati" / "20261206-1111.csv").write_text("x")
    (worktree / "live" / "dati" / "20261207-1602.csv").write_text("y")

    maybe_drop_promoted(repo, worktree, "20261206-1111")
    assert not (worktree / "live" / "dati" / "20261206-1111.csv").exists()
    assert (worktree / "live" / "dati" / "20261207-1602.csv").exists()


# ---------------------------------------------------------------- temperatura del ricevitore
def test_rileva_temperatura_senza_url_non_fa_nulla(tmp_path):
    cfg = CFG  # temperatura_url non impostato
    assert rileva_temperatura(cfg, tmp_path / "temperatura.jsonl", timeout=5.0) == {}


def test_rileva_temperatura_registra_e_pubblica_statistiche(monkeypatch, tmp_path):
    from dataclasses import replace
    cfg = replace(CFG, temperatura_url="http://sensore/api/temperature")
    monkeypatch.setattr("arghhi.live.temp.leggi", lambda url, timeout: [("28-abc", 21.5)])

    stats = rileva_temperatura(cfg, tmp_path / "temperatura.jsonl", timeout=5.0)
    assert stats["28-abc"]["ultimo_celsius"] == 21.5
    assert stats["28-abc"]["campioni"] == 1


def test_rileva_temperatura_sensore_irraggiungibile_mantiene_le_statistiche_precedenti(monkeypatch, tmp_path):
    from dataclasses import replace
    cfg = replace(CFG, temperatura_url="http://sensore/api/temperature")
    log = tmp_path / "temperatura.jsonl"

    monkeypatch.setattr("arghhi.live.temp.leggi", lambda url, timeout: [("28-abc", 20.0)])
    rileva_temperatura(cfg, log, timeout=5.0)

    def fallisce(url, timeout):
        raise OSError("sensore irraggiungibile")
    monkeypatch.setattr("arghhi.live.temp.leggi", fallisce)
    stats = rileva_temperatura(cfg, log, timeout=5.0)
    assert stats["28-abc"]["ultimo_celsius"] == 20.0
    assert stats["28-abc"]["campioni"] == 1


# ---------------------------------------------------------------- archiviazione automatica
SESSION_KEY = "20261207-1458"


def test_archivia_se_possibile_senza_registrazioni_non_fa_nulla(monkeypatch, tmp_path):
    from arghhi.live import archivia_se_possibile
    monkeypatch.setattr("arghhi.live.default_archive_dir", lambda required: None)
    archivia_se_possibile(tmp_path, [], CFG, SESSION_KEY, blocco_gb=10.0)  # non deve sollevare


def test_archivia_se_possibile_salta_se_nessun_disco(monkeypatch, tmp_path):
    from arghhi.live import archivia_se_possibile
    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    import os
    os.utime(tmp_path / "onair_astro_1420_a.sigmf-data", (time.time() - 1000, time.time() - 1000))
    recs = list_closed_recordings(tmp_path)

    monkeypatch.setattr("arghhi.live.default_archive_dir", lambda required: None)
    chiamato = []
    monkeypatch.setattr("arghhi.live.archive_session_incrementally", lambda *a, **k: chiamato.append(True))

    archivia_se_possibile(tmp_path, recs, CFG, SESSION_KEY, blocco_gb=10.0)
    assert not chiamato
    assert (tmp_path / "onair_astro_1420_a.sigmf-data").exists()


def test_archivia_se_possibile_comprime_e_cancella(monkeypatch, tmp_path):
    from arghhi.live import archivia_se_possibile
    raw = tmp_path / "raw"
    raw.mkdir()
    dest = tmp_path / "D"
    dest.mkdir()
    write_recording(raw, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    import os
    os.utime(raw / "onair_astro_1420_a.sigmf-data", (time.time() - 1000, time.time() - 1000))
    recs = list_closed_recordings(raw)

    monkeypatch.setattr("arghhi.live.default_archive_dir", lambda required: dest)
    archivia_se_possibile(raw, recs, CFG, SESSION_KEY, blocco_gb=10.0)

    assert not (raw / "onair_astro_1420_a.sigmf-data").exists()
    assert any(dest.glob("*/parte1.zip"))


def test_archivia_se_possibile_ignora_errori(monkeypatch, tmp_path):
    from arghhi.live import archivia_se_possibile
    write_recording(tmp_path, "onair_astro_1420_a", "2026-12-07T15:00:00Z")
    import os
    os.utime(tmp_path / "onair_astro_1420_a.sigmf-data", (time.time() - 1000, time.time() - 1000))
    recs = list_closed_recordings(tmp_path)

    monkeypatch.setattr("arghhi.live.default_archive_dir", lambda required: tmp_path / "D")

    def fallisce(*a, **k):
        raise OSError("disco scollegato a meta' scrittura")
    monkeypatch.setattr("arghhi.live.archive_session_incrementally", fallisce)

    archivia_se_possibile(tmp_path, recs, CFG, SESSION_KEY, blocco_gb=10.0)  # non deve propagare
    assert (tmp_path / "onair_astro_1420_a.sigmf-data").exists()
