"""Ogni osservazione ha la sua cartella: data, intervallo orario e puntamento nel nome.

Esempio: 2026-11-29_1131-1644_az132_el57. La sessione e' identificata da data e ora di inizio
(AAAAMMGG-HHMM), che non cambiano se si corregge il puntamento.
"""
import re
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from .sigmf import find_recordings

MAX_GAP_S = 6 * 3600


def session_id(t_unix, timezone):
    return datetime.fromtimestamp(t_unix, ZoneInfo(timezone)).strftime("%Y%m%d-%H%M")


def folder_name(start_unix, end_unix, az_deg, el_deg, timezone):
    tz = ZoneInfo(timezone)
    start, end = datetime.fromtimestamp(start_unix, tz), datetime.fromtimestamp(end_unix, tz)
    return f"{start:%Y-%m-%d_%H%M}-{end:%H%M}_az{az_deg:g}_el{el_deg:g}"


def key_of(name):
    """AAAAMMGG-HHMM dal nome di una cartella di sessione, oppure None."""
    m = re.match(r"(\d{4})-(\d{2})-(\d{2})_(\d{4})-", name)
    if m:
        return f"{m[1]}{m[2]}{m[3]}-{m[4]}"
    return name if re.fullmatch(r"\d{8}-\d{4}", name) else None


def session_folder(output_root, key):
    """Cartella esistente della sessione, altrimenti una provvisoria con il solo identificativo."""
    root = Path(output_root)
    existing = sorted(p for p in root.glob("*") if p.is_dir() and key_of(p.name) == key)
    return existing[0] if existing else root / key


def rename_folder(folder, name):
    """Da' alla cartella il nome definitivo; se non e' possibile la lascia dov'e'."""
    target = folder.with_name(name)
    if folder == target:
        return folder
    if target.exists():
        return target
    try:
        folder.rename(target)
    except OSError as exc:
        print(f"ATTENZIONE: non riesco a rinominare {folder} ({exc}); chiudere i file aperti")
        return folder
    return target


def resolve_session(raw_dir, output_root, timezone, requested=None):
    """Identificativo della sessione da elaborare.

    Dai file grezzi se presenti; altrimenti dall'unica cartella con spettri gia' estratti.
    """
    if requested:
        return requested
    recordings = find_recordings(raw_dir)
    if recordings:
        for previous, current in zip(recordings, recordings[1:]):
            if current.t0_unix - previous.t0_unix - previous.duration_s > MAX_GAP_S:
                raise ValueError(f"{raw_dir} contiene piu' sessioni (pausa prima di {current.name}): "
                                 "mettere ogni sessione in una cartella separata")
        return session_id(recordings[0].t0_unix, timezone)
    found = sorted(key_of(p.parent.name) for p in Path(output_root).glob("*/spettri")
                   if key_of(p.parent.name) and any(p.glob("*.npz")))
    if len(found) == 1:
        return found[0]
    if not found:
        raise FileNotFoundError(f"nessun dato grezzo in {raw_dir} e nessuno spettro in {output_root}")
    raise ValueError("indicare la sessione con --sessione; disponibili: " + ", ".join(found))
