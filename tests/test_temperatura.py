"""Test su dati sintetici: nessuna rete vera."""
import json

import pytest

from arghhi import temperatura as temp


class FakeResponse:
    def __init__(self, payload):
        self._payload = payload

    def read(self):
        return json.dumps(self._payload).encode("utf-8")

    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        return False


def test_leggi_estrae_le_letture(monkeypatch):
    payload = {"timestamp": 1700000000, "sensors": [{"id": "28-abc", "celsius": 21.44}]}
    monkeypatch.setattr(temp.urllib.request, "urlopen", lambda url, timeout: FakeResponse(payload))
    assert temp.leggi("http://sensore/api/temperature") == [("28-abc", 21.44)]


def test_leggi_piu_sensori(monkeypatch):
    payload = {"timestamp": 1700000000,
               "sensors": [{"id": "a", "celsius": 20.0}, {"id": "b", "celsius": 21.0}]}
    monkeypatch.setattr(temp.urllib.request, "urlopen", lambda url, timeout: FakeResponse(payload))
    assert temp.leggi("http://sensore/api/temperature") == [("a", 20.0), ("b", 21.0)]


def test_registra_e_statistiche(tmp_path):
    log = tmp_path / "temperatura.jsonl"
    temp.registra(log, [("28-abc", 20.0)], quando_unix=1000)
    temp.registra(log, [("28-abc", 22.0)], quando_unix=2000)
    temp.registra(log, [("28-abc", 21.0)], quando_unix=3000)

    stats = temp.statistiche(log)["28-abc"]
    assert stats["campioni"] == 3
    assert stats["media_celsius"] == pytest.approx(21.0)
    assert stats["minimo_celsius"] == 20.0
    assert stats["minimo_utc"] == "1970-01-01T00:16:40Z"
    assert stats["massimo_celsius"] == 22.0
    assert stats["massimo_utc"] == "1970-01-01T00:33:20Z"
    assert stats["ultimo_celsius"] == 21.0


def test_statistiche_file_assente(tmp_path):
    assert temp.statistiche(tmp_path / "manca.jsonl") == {}


def test_statistiche_filtra_da_unix(tmp_path):
    log = tmp_path / "temperatura.jsonl"
    temp.registra(log, [("s", 10.0)], quando_unix=100)
    temp.registra(log, [("s", 30.0)], quando_unix=200)

    stats = temp.statistiche(log, da_unix=150)["s"]
    assert stats["campioni"] == 1
    assert stats["ultimo_celsius"] == 30.0


def test_registra_e_in_sola_aggiunta(tmp_path):
    log = tmp_path / "temperatura.jsonl"
    temp.registra(log, [("s", 1.0)], quando_unix=1)
    temp.registra(log, [("s", 2.0)], quando_unix=2)
    assert len(log.read_text(encoding="utf-8").splitlines()) == 2


def test_piu_sensori_restano_separati(tmp_path):
    log = tmp_path / "temperatura.jsonl"
    temp.registra(log, [("a", 10.0), ("b", 20.0)], quando_unix=1)

    stats = temp.statistiche(log)
    assert set(stats) == {"a", "b"}
    assert stats["a"]["ultimo_celsius"] == 10.0
    assert stats["b"]["ultimo_celsius"] == 20.0
