"""Archivia i dati grezzi di una sessione in uno ZIP, senza perdite e con verifica.

I campioni IQ a 8 bit occupano pochi livelli e sono quasi rumore bianco: la sola codifica di
Huffman (DEFLATE senza ricerca di ripetizioni) arriva vicino al limite teorico ed e' molto
piu' veloce della compressione normale. Il risultato e' una serie di file ZIP a blocchi (di
default 10 GB l'uno), cosi' da non dover tenere insieme sul disco i dati grezzi e l'intero
archivio compresso.

I file originali vengono cancellati solo con --cancella, e solo dopo che il blocco relativo e'
stato riverificato.

Uso:  python -m arghhi.archivia raw [-d archivio] [-c config.toml] [--blocco-gb 10] [--cancella]
"""
import argparse
import hashlib
import os
import re
import time
import zipfile
import zlib
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from .config import load_config
from .sessione import MAX_GAP_S, folder_name, rename_folder, session_folder
from .sigmf import find_recordings

CHUNK = 8 * 1024 * 1024
UNLINK_RETRIES = 5
UNLINK_RETRY_DELAY_S = 2.0


def _unlink_with_retry(path):
    """Un file appena letto puo' restare bloccato un istante (antivirus, indicizzazione): si
    riprova invece di far fallire tutto il blocco (i file precedenti sarebbero gia' stati
    cancellati, e lo ZIP di questo blocco e' gia' verificato)."""
    for attempt in range(UNLINK_RETRIES):
        try:
            path.unlink()
            return
        except PermissionError:
            if attempt == UNLINK_RETRIES - 1:
                raise
            time.sleep(UNLINK_RETRY_DELAY_S)
MANIFEST = "SHA256SUMS"
ARCHIVE_DIR_DEFAULT = r"D:\\"


def default_archive_dir(required=False):
    """D:\\, se il disco esiste (dove stanno gli archivi delle sessioni passate); altrimenti
    `archivio/` dentro il progetto. Sovrascrivibile con la variabile d'ambiente ARGH_ARCHIVE_DIR.

    Con required=True restituisce None invece del fallback locale: usato da chi (es. arghhi.live)
    non deve mai scrivere su C:, l'unico disco sempre presente, e preferisce saltare
    l'archiviazione piuttosto che rischiare di riempirlo.
    """
    env = os.environ.get("ARGH_ARCHIVE_DIR")
    if env:
        return Path(env)
    d = Path(ARCHIVE_DIR_DEFAULT)
    if d.exists():
        return d
    return None if required else Path("archivio")


def _add_data(archive, path):
    """Aggiunge un file con codifica di Huffman. Restituisce lo SHA-256 del contenuto originale."""
    info = zipfile.ZipInfo.from_file(path, path.name)
    info.compress_type = zipfile.ZIP_DEFLATED
    digest = hashlib.sha256()
    with path.open("rb") as source, archive.open(info, "w", force_zip64=True) as target:
        # zipfile non permette di scegliere la strategia: si sostituisce il compressore
        target._compressor = zlib.compressobj(6, zlib.DEFLATED, -15, 9, zlib.Z_HUFFMAN_ONLY)
        while block := source.read(CHUNK):
            digest.update(block)
            target.write(block)
    return digest.hexdigest()


def verify(zip_path):
    """Rilegge lo ZIP e confronta ogni file con lo SHA-256 registrato. Errore se qualcosa non torna."""
    with zipfile.ZipFile(zip_path) as archive:
        expected = dict(line.split("  ", 1)[::-1] for line in archive.read(MANIFEST).decode().splitlines())
        for name, wanted in expected.items():
            digest = hashlib.sha256()
            with archive.open(name) as f:
                while block := f.read(CHUNK):
                    digest.update(block)
            if digest.hexdigest() != wanted:
                raise IOError(f"{zip_path}: {name} non corrisponde all'originale")
    return len(expected)


def group_sessions(recordings):
    """Divide le registrazioni (in ordine di tempo) in sessioni, in base alle pause."""
    groups = []
    for rec in recordings:
        last = groups[-1][-1] if groups else None
        if last is None or rec.t0_unix - last.t0_unix - last.duration_s > MAX_GAP_S:
            groups.append([])
        groups[-1].append(rec)
    return groups


def archive_name(recordings, cfg):
    """Come la cartella dei risultati: data, intervallo orario e puntamento."""
    end = recordings[-1].t0_unix + recordings[-1].duration_s
    return folder_name(recordings[0].t0_unix, end, cfg.az_deg, cfg.el_deg, cfg.timezone) + ".zip"


def archive_session(raw_dir, zip_path, extra_files=(), log=print, recordings=None):
    recordings = recordings or find_recordings(raw_dir)
    if not recordings:
        raise FileNotFoundError(f"nessun file .sigmf-meta in {raw_dir}")
    zip_path = Path(zip_path)
    if zip_path.exists():
        log(f"{zip_path} esiste gia': solo verifica")
        verify(zip_path)
        return zip_path
    files = [p for r in recordings for p in (r.meta_path, r.data_path)]
    files += [Path(p) for p in extra_files if Path(p).exists()]
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    partial = zip_path.with_suffix(".zip.parziale")
    original = 0
    with zipfile.ZipFile(partial, "w", allowZip64=True) as archive:
        sums = []
        for i, path in enumerate(files, 1):
            sums.append(f"{_add_data(archive, path)}  {path.name}")
            original += path.stat().st_size
            if path.suffix == ".sigmf-data":
                log(f"[{i}/{len(files)}] {path.name}")
        archive.writestr(MANIFEST, "\n".join(sums) + "\n")
    log("verifica in corso ...")
    verify(partial)
    partial.replace(zip_path)
    size = zip_path.stat().st_size
    log(f"{zip_path}: {size / 1e9:.1f} GB da {original / 1e9:.1f} GB ({size / original:.0%}), verificato")

    others = [p.name for r in recordings for p in [r.data_path.with_suffix(".cs8")]
              if p.exists() and not p.samefile(r.data_path)]
    if others:
        log(f"ATTENZIONE: {len(others)} file .cs8 sono distinti dai .sigmf-data e non sono nell'archivio")
    log("I file originali non sono stati toccati.")
    return zip_path


def _split_into_chunks(recordings, chunk_bytes):
    chunks, current, size = [], [], 0
    for rec in recordings:
        rec_size = rec.data_path.stat().st_size + rec.meta_path.stat().st_size
        if current and size + rec_size > chunk_bytes:
            chunks.append(current)
            current, size = [], 0
        current.append(rec)
        size += rec_size
    if current:
        chunks.append(current)
    return chunks


def _delete_chunk(chunk, log):
    for rec in chunk:
        cs8 = rec.data_path.with_suffix(".cs8")
        if cs8.exists():
            if cs8.samefile(rec.data_path):
                _unlink_with_retry(cs8)
            else:
                log(f"ATTENZIONE: {cs8.name} diverso da {rec.data_path.name}, lasciato intatto")
        _unlink_with_retry(rec.data_path)
        _unlink_with_retry(rec.meta_path)


def archive_in_chunks(raw_dir, zip_dir, cfg, chunk_bytes=10_000_000_000, delete_source=False, log=print,
                       recordings=None):
    """Come archive_session, ma a pezzi: utile quando lo spazio libero non basta a tenere
    insieme i dati grezzi e l'intero archivio compresso.

    Ogni pezzo e' uno ZIP verificato a se stante (stesso formato di archive_session, con il
    suo SHA256SUMS). Con delete_source=True i file grezzi di un pezzo vengono cancellati
    subito dopo la verifica di quel pezzo, cosi' lo spazio si libera mano a mano invece che
    solo alla fine. Riavviabile: un pezzo gia' scritto viene solo riverificato, non rifatto.

    Pensata per un unico batch gia' concluso (il totale dei pezzi e' noto subito, da qui il nome
    parteXXdiYY.zip): per l'archiviazione automatica e incrementale di una sessione ancora in
    corso (un pezzo alla volta, senza sapere quanti ce ne saranno in tutto) vedi invece
    archive_session_incrementally.
    """
    recordings = recordings or find_recordings(raw_dir)
    if not recordings:
        raise FileNotFoundError(f"nessun file .sigmf-meta in {raw_dir}")
    stem = archive_name(recordings, cfg).removesuffix(".zip")
    zip_dir = Path(zip_dir) / stem

    chunks = _split_into_chunks(recordings, chunk_bytes)
    log(f"{len(recordings)} registrazioni, {len(chunks)} pezzi da ~{chunk_bytes / 1e9:.0f} GB l'uno")

    paths = []
    for i, chunk in enumerate(chunks, 1):
        target = zip_dir / f"parte{i:02d}di{len(chunks):02d}.zip"
        log(f"--- pezzo {i}/{len(chunks)}: {len(chunk)} registrazioni, {target.name} ---")
        archive_session(raw_dir, target, recordings=chunk, log=log)
        paths.append(target)
        if delete_source:
            _delete_chunk(chunk, log)
            log(f"pezzo {i}: file grezzi cancellati ({len(chunk)} registrazioni)")
    return paths


_PART_RE = re.compile(r"^parte(\d+)\.zip$")


def _next_part_number(folder):
    n = max((int(m.group(1)) for p in Path(folder).glob("parte*.zip")
             if (m := _PART_RE.match(p.name))), default=0)
    return n + 1


def archive_session_incrementally(raw_dir, archive_root, cfg, session_key, recordings,
                                   chunk_bytes=10_000_000_000, delete_source=False, log=print):
    """Comprime le registrazioni di una sessione ancora in corso (usata da arghhi.live, che gira
    ogni 30-60 minuti): una sola cartella per sessione (trovata o creata da session_key, come
    output/<sessione>/), rinominata con l'orario di fine piu' recente a ogni chiamata invece di
    crearne una nuova ogni volta. I pezzi sono numerati in ordine di arrivo (parte1.zip,
    parte2.zip, ...), senza il totale nel nome: non si sa in anticipo quanti saranno.
    """
    if not recordings:
        return []
    folder = session_folder(archive_root, session_key)
    folder.mkdir(parents=True, exist_ok=True)

    n = _next_part_number(folder)
    paths = []
    for chunk in _split_into_chunks(recordings, chunk_bytes):
        target = folder / f"parte{n}.zip"
        log(f"--- {target.name}: {len(chunk)} registrazioni ---")
        archive_session(raw_dir, target, recordings=chunk, log=log)
        paths.append(target)
        if delete_source:
            _delete_chunk(chunk, log)
            log(f"{target.name}: file grezzi cancellati ({len(chunk)} registrazioni)")
        n += 1

    start_unix = datetime.strptime(session_key, "%Y%m%d-%H%M").replace(
        tzinfo=ZoneInfo(cfg.timezone)).timestamp()
    end_unix = max(r.t0_unix + r.duration_s for r in recordings)
    rename_folder(folder, folder_name(start_unix, end_unix, cfg.az_deg, cfg.el_deg, cfg.timezone))
    return paths


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arghhi.archivia",
                                  description="Comprime i dati grezzi di una sessione, a blocchi.")
    ap.add_argument("raw", nargs="?", default="raw")
    ap.add_argument("-d", "--destinazione", default=None,
                     help="default: D:\\ se esiste, altrimenti archivio/ (o ARGH_ARCHIVE_DIR)")
    ap.add_argument("-c", "--config", default="config.toml")
    ap.add_argument("--blocco-gb", type=float, default=10.0, help="dimensione di ogni blocco ZIP, in GB")
    ap.add_argument("--cancella", action="store_true",
                     help="cancella i file grezzi di ogni blocco dopo la verifica")
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    dest = Path(args.destinazione) if args.destinazione else default_archive_dir()
    sessions = group_sessions(find_recordings(args.raw))
    if not sessions:
        raise SystemExit(f"nessuna registrazione in {args.raw}")
    if len(sessions) > 1:
        print(f"ATTENZIONE: {len(sessions)} sessioni; il puntamento nel nome viene da {args.config} per tutte")
    for recordings in sessions:
        archive_in_chunks(args.raw, dest, cfg, chunk_bytes=int(args.blocco_gb * 1e9),
                           delete_source=args.cancella, recordings=recordings)


if __name__ == "__main__":
    main()
