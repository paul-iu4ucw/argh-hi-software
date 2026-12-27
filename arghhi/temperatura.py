"""Monitoraggio della temperatura del ricevitore (sensore letto via HTTP, GET /api/temperature).

Risposta attesa dal sensore: {"timestamp": <unix>, "sensors": [{"id": "...", "celsius": ...}, ...]}.

Il campionamento e' indipendente dalle sessioni di osservazione (la stabilita' termica del
ricevitore/LNA e' una proprieta' del sito, non della singola sessione): il log e' un unico file
che si allunga nel tempo (mai riscritto), separato dalla cache delle sessioni, cosi' il minimo e
il massimo restano quelli di sempre anche quando la sessione corrente cambia.
"""
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

TIMEOUT_S = 5.0


def leggi(url, timeout=TIMEOUT_S):
    """[(id_sensore, gradi_celsius), ...] dall'endpoint. Solleva OSError/ValueError se fallisce."""
    with urllib.request.urlopen(url, timeout=timeout) as response:
        payload = json.loads(response.read())
    return [(s["id"], float(s["celsius"])) for s in payload["sensors"]]


def registra(log_path, letture, quando_unix=None):
    """Accoda un campione per ciascun sensore al log (jsonl, solo in append)."""
    quando = datetime.now(timezone.utc).timestamp() if quando_unix is None else quando_unix
    path = Path(log_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as f:
        for sensore, celsius in letture:
            f.write(json.dumps({"utc": quando, "sensore": sensore, "celsius": celsius}) + "\n")


def statistiche(log_path, da_unix=None):
    """{id_sensore: {ultimo_celsius, ultimo_utc, media_celsius, minimo_celsius, minimo_utc,
    massimo_celsius, massimo_utc, campioni}}, da tutto il log (o da da_unix in poi)."""
    path = Path(log_path)
    if not path.exists():
        return {}
    per_sensore = {}
    with path.open(encoding="utf-8") as f:
        for riga in f:
            riga = riga.strip()
            if not riga:
                continue
            campione = json.loads(riga)
            if da_unix is not None and campione["utc"] < da_unix:
                continue
            per_sensore.setdefault(campione["sensore"], []).append(campione)

    risultato = {}
    for sensore, campioni in per_sensore.items():
        campioni.sort(key=lambda c: c["utc"])
        valori = [c["celsius"] for c in campioni]
        minimo = min(campioni, key=lambda c: c["celsius"])
        massimo = max(campioni, key=lambda c: c["celsius"])
        risultato[sensore] = dict(
            ultimo_celsius=campioni[-1]["celsius"], ultimo_utc=_iso(campioni[-1]["utc"]),
            media_celsius=sum(valori) / len(valori),
            minimo_celsius=minimo["celsius"], minimo_utc=_iso(minimo["utc"]),
            massimo_celsius=massimo["celsius"], massimo_utc=_iso(massimo["utc"]),
            campioni=len(campioni),
        )
    return risultato


def _iso(t_unix):
    return datetime.fromtimestamp(t_unix, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
