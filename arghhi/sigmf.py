"""Lettura delle registrazioni SigMF ci8 (I/Q interi a 8 bit alternati)."""
import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path


@dataclass(frozen=True)
class Recording:
    meta_path: Path
    data_path: Path
    sample_rate: float
    center_hz: float
    t0_unix: float
    n_samples: int

    @property
    def name(self):
        return self.meta_path.name.removesuffix(".sigmf-meta")

    @property
    def duration_s(self):
        return self.n_samples / self.sample_rate


def read_recording(meta_path):
    meta_path = Path(meta_path)
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    glob, capture = meta["global"], meta["captures"][0]
    if glob["core:datatype"] not in ("ci8", "ci8_le"):
        raise ValueError(f"{meta_path.name}: datatype {glob['core:datatype']!r} non gestito (serve ci8)")

    # Nome standard .sigmf-data; in alternativa il file indicato in core:dataset (es. .cs8).
    candidates = [meta_path.with_suffix(".sigmf-data")]
    if glob.get("core:dataset"):
        candidates.append(meta_path.parent / glob["core:dataset"])
    data_path = next((p for p in candidates if p.exists()), None)
    if data_path is None:
        raise FileNotFoundError(f"file dati mancante per {meta_path.name}")

    t0 = datetime.fromisoformat(capture["core:datetime"].replace("Z", "+00:00"))
    if t0.tzinfo is None:
        t0 = t0.replace(tzinfo=timezone.utc)
    return Recording(meta_path, data_path, float(glob["core:sample_rate"]),
                     float(capture["core:frequency"]), t0.timestamp(),
                     data_path.stat().st_size // 2)


def find_recordings(folder):
    """Registrazioni della cartella in ordine cronologico.

    Si parte dai .sigmf-meta, cosi' un eventuale doppione .cs8 dei dati non viene
    contato due volte.
    """
    recs = [read_recording(p) for p in sorted(Path(folder).glob("*.sigmf-meta"))]
    return sorted(recs, key=lambda r: r.t0_unix)
