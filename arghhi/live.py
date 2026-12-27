"""Modalita' "live": stato provvisorio della sessione in corso, per il sito.

Il sito (argh.space) non ha backend: legge file pubblici da raw.githubusercontent.com con
cache di 5-10 minuti. Questo script, lanciato da Utilita' di pianificazione di Windows ogni
30-60 minuti, analizza i dati grezzi non ancora elaborati a mano e pubblica su un ramo `live`
separato (un solo commit, riscritto con --force a ogni giro: non deve accumulare storia; non
tocca mai `main` ne' il comportamento di --aggiungi-mappa).

L'azimut/elevazione del file di configurazione sono solo un punto di partenza, non il
puntamento reale (in passato la stima dai dati contro HI4PI e' differita fino a ~10 gradi in
azimut e ~6 in elevazione). Il sito non deve mai mostrare una posizione finche' non e' stata
stimata dai dati (stessa soglia di correlazione con cui --fit-pointing della pipeline principale
riporta un risultato: i dati pubblicati qui sono comunque provvisori, non l'archivio definitivo):
per questo la sessione passa per fasi (campo "fase" di live/stato.json):

  avvio         dati non ancora sufficienti per una stima affidabile del puntamento:
                si pubblicano solo stato, orari e numero di profili.
  registrazione il puntamento e' stato stimato con affidabilita': si pubblicano puntamento,
                ra_deg/dec_deg e live/dati/<id>.csv (tutti i profili, ricalcolati con il
                puntamento stimato).
  fermo         la registrazione e' finita; restano gli ultimi dati validi.

Se il file di configurazione ha [receiver].temperatura_url, ogni giro legge anche la temperatura
del ricevitore (GET sull'endpoint) e pubblica in stato.json, campo "temperatura", le statistiche
per sensore (ultimo valore, media, minimo e massimo con l'orario) lette dal log locale
(--temperatura-log, mai azzerato): e' una proprieta' del sito, indipendente da fase/sessione.

Ogni giro, appena estratti gli spettri di nuove registrazioni, le comprime e le cancella da --raw
(dopo verifica, come arghhi.archivia --cancella) se c'e' un disco esterno disponibile (mai su C:,
l'unico sempre presente): e' il modo con cui lo spazio si libera da solo, senza aspettare
un'archiviazione manuale. Se il disco non c'e' si salta e si riprova al giro successivo; i dati
restano comunque al sicuro negli spettri gia' estratti in cache. Una sola cartella per sessione
(rinominata con l'orario di fine piu' recente a ogni giro, come output/<sessione>/), con i pezzi
numerati in ordine di arrivo (parte1.zip, parte2.zip, ...: non si sa in anticipo quanti saranno).
--no-archivia disattiva questo comportamento (solo per prove, o per continuare ad archiviare a
mano).

Uso:  python -m arghhi.live --config osservazioni/2026-12-07.toml
"""
import argparse
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np

from . import __version__
from . import compare as cmp
from . import temperatura as temp
from .archivia import archive_session_incrementally, default_archive_dir
from .config import load_config
from .extract import extract_recordings
from .extract import load_spectra
from .geometry import geometry
from .mappe import write_csv
from .reduce import block_average, reduce
from .sessione import MAX_GAP_S, session_id
from .sigmf import read_recording

ONAIR_GLOB = "onair_astro_*.sigmf-meta"
ONAIR_RAW_DEFAULT = r"C:\Users\pamar\AppData\Local\OnAir\recordings"
STILL_WRITING_S = 120           # un file modificato piu' di recente e' ancora in scrittura
RECORDING_RECENT_S = 15 * 60    # oltre questa eta' l'ultima registrazione chiusa, sessione ferma

MIN_PROFILI_DEFAULT = 12                  # 2 ore a 10 min/profilo
SOGLIA_CORRELAZIONE_DEFAULT = 0.9
MARGINE_CORRELAZIONE_DEFAULT = 0.01       # evita di rincorrere una cresta piatta nella griglia

ARCHIVIO_BLOCCO_GB_DEFAULT = 10.0


# ---------------------------------------------------------------- sessione corrente
def list_closed_recordings(raw_dir, now=None):
    """Registrazioni onair_astro_* chiuse, in ordine cronologico.

    L'ultima viene esclusa se il suo file dati e' stato modificato di recente: e' il modo piu'
    semplice e robusto per capire che e' ancora in scrittura, senza dover leggere due volte la
    dimensione di un file da 2 GB su una cartella di rete.
    """
    now = time.time() if now is None else now
    recs = sorted((read_recording(p) for p in Path(raw_dir).glob(ONAIR_GLOB)), key=lambda r: r.t0_unix)
    if recs and now - recs[-1].data_path.stat().st_mtime < STILL_WRITING_S:
        recs = recs[:-1]
    return recs


def group_sessions(recs):
    """Spezza le registrazioni in gruppi contigui (pausa < MAX_GAP_S), in ordine cronologico."""
    groups = []
    for r in recs:
        if groups and r.t0_unix - groups[-1][-1].t0_unix - groups[-1][-1].duration_s <= MAX_GAP_S:
            groups[-1].append(r)
        else:
            groups.append([r])
    return groups


def _cached_session_bounds(spettri_dir):
    """(inizio, fine) coperti dalla cache di una sessione, o None se vuota.

    Legge solo l'intestazione di ogni .npz (gia' fatto altrove in extract.py per _is_cached):
    costa poco anche per un centinaio di file.
    """
    bounds = None
    for p in Path(spettri_dir).glob("*.npz"):
        with np.load(p) as z:
            n = len(z["spec"])
            if n == 0:
                continue
            t0, t1 = float(z["t0"]), float(z["t0"]) + n * float(z["tint"])
        bounds = (t0, t1) if bounds is None else (min(bounds[0], t0), max(bounds[1], t1))
    return bounds


def _continuing_session_key(cache_root, new_start_unix):
    """Id della sessione gia' in cache che si collega a new_start_unix, se c'e'.

    Un file raw piu' vecchio puo' sparire (es. cancellato per fare spazio) prima che la
    registrazione corrente si fermi per davvero: senza questo controllo l'id della sessione
    live cambierebbe (verrebbe ricalcolato dal primo file rimasto) e i profili gia' incorporati
    andrebbero persi dal conteggio. Si considera la stessa sessione se l'ultimo dato in cache
    finisce entro MAX_GAP_S da new_start_unix.
    """
    best = None
    for spettri_dir in Path(cache_root).glob("*/spettri"):
        bounds = _cached_session_bounds(spettri_dir)
        if bounds and new_start_unix - bounds[1] <= MAX_GAP_S:
            if best is None or bounds[1] > best[1]:
                best = (spettri_dir.parent.name, bounds[1])
    return best[0] if best else None


def current_session(raw_dir, timezone_name, requested=None, now=None, cache_root=None, dal_unix=None):
    """(id sessione, registrazioni del gruppo piu' recente).

    Con `requested` i dati vengono solo dalla cache gia' estratta in precedenza (lista vuota):
    serve per rielaborare una sessione passata senza toccare i dati grezzi. Con `cache_root`,
    se la sessione e' gia' iniziata in una cache precedente (vedi _continuing_session_key) si
    riusa il suo id anche se i primi file grezzi non ci sono piu'. Con `dal_unix` si ignorano le
    registrazioni precedenti e non si riusa l'id di una sessione precedente: serve quando il
    puntamento e' cambiato (es. disco riposizionato) senza una pausa di registrazione abbastanza
    lunga da separare le sessioni da sola (MAX_GAP_S), cosa che altrimenti mischierebbe dati con
    puntamento diverso sotto lo stesso id.
    """
    if requested:
        return requested, []
    recs = list_closed_recordings(raw_dir, now)
    if dal_unix is not None:
        recs = [r for r in recs if r.t0_unix >= dal_unix]
    if not recs:
        raise FileNotFoundError(f"nessuna registrazione {ONAIR_GLOB} in {raw_dir}"
                                 + (f" dopo {datetime.fromtimestamp(dal_unix, timezone.utc)}" if dal_unix else ""))
    group = group_sessions(recs)[-1]
    session_key = session_id(group[0].t0_unix, timezone_name)
    if cache_root is not None and dal_unix is None:
        session_key = _continuing_session_key(cache_root, group[0].t0_unix) or session_key
    return session_key, group


# ---------------------------------------------------------------- stima del puntamento
def estimate_pointing(model, result, blocks, cfg, args):
    """(fit, None) se il puntamento e' stimato con affidabilita', altrimenti (None, messaggio).

    Stessa soglia (correlazione minima, niente sul bordo della griglia) con cui --fit-pointing
    della pipeline principale riporta un risultato: live e' automatico e non supervisionato, ma
    i dati pubblicati sono provvisori (il ramo live non accumula storia, non e' l'archivio
    definitivo), quindi non serve un controllo piu' severo di quello che si userebbe a occhio.
    """
    if len(blocks) < args.min_profili:
        return None, f"profili insufficienti ({len(blocks)} < {args.min_profili})"
    fit = cmp.fit_pointing(model, result, blocks, cfg)
    if fit["on_edge"]:
        return None, "il puntamento migliore e' sul bordo della griglia di ricerca"
    if fit["best_r"] < args.soglia_correlazione:
        return None, f"correlazione troppo bassa ({fit['best_r']:.2f} < {args.soglia_correlazione:.2f})"
    return fit, None


# ---------------------------------------------------------------- pubblicazione (ramo live)
def read_previous_state(worktree_dir, session_key):
    path = Path(worktree_dir) / "live" / "stato.json"
    if not path.exists():
        return None
    try:
        state = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return state if state.get("sessione") == session_key else None


def ensure_worktree(repo_root, worktree_dir):
    """Crea la worktree sul ramo live (orfano) se non esiste ancora."""
    worktree_dir = Path(worktree_dir)
    if (worktree_dir / ".git").exists():
        return
    worktree_dir.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "worktree", "add", "--detach", str(worktree_dir), "HEAD"],
                    cwd=repo_root, check=True, capture_output=True, text=True)
    subprocess.run(["git", "branch", "-D", "live"], cwd=worktree_dir, capture_output=True, text=True)
    subprocess.run(["git", "checkout", "--orphan", "live"], cwd=worktree_dir, check=True,
                    capture_output=True, text=True)
    subprocess.run(["git", "rm", "-rf", "--cached", "."], cwd=worktree_dir, capture_output=True, text=True)
    subprocess.run(["git", "clean", "-fdx"], cwd=worktree_dir, check=True, capture_output=True, text=True)
    (worktree_dir / "live").mkdir()


def maybe_drop_promoted(repo_root, worktree_dir, session_key, main_ref="main"):
    """Toglie il CSV live se la sessione e' gia' stata validata a mano (e' in mappe/dati/ su main)."""
    result = subprocess.run(["git", "show", f"{main_ref}:mappe/dati/{session_key}.csv"],
                             cwd=repo_root, capture_output=True)
    if result.returncode == 0:
        path = Path(worktree_dir) / "live" / "dati" / f"{session_key}.csv"
        if path.exists():
            path.unlink()


def commit_and_push(worktree_dir, push=True, log=print):
    worktree_dir = Path(worktree_dir)
    subprocess.run(["git", "add", "-A"], cwd=worktree_dir, check=True, capture_output=True, text=True)
    status = subprocess.run(["git", "status", "--porcelain"], cwd=worktree_dir, check=True,
                             capture_output=True, text=True).stdout
    has_commit = subprocess.run(["git", "rev-parse", "--verify", "HEAD"], cwd=worktree_dir,
                                 capture_output=True).returncode == 0
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    if status.strip() or not has_commit:
        message = f"live: aggiornamento {timestamp}"
        cmd = ["git", "commit", "--amend", "-m", message] if has_commit else ["git", "commit", "-m", message]
        subprocess.run(cmd, cwd=worktree_dir, check=True, capture_output=True, text=True)
    if push:
        result = subprocess.run(["git", "push", "--force", "origin", "live"], cwd=worktree_dir,
                                 capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"push su origin/live fallito: {result.stderr.strip()}")
        log("pubblicato su origin/live")
    else:
        log(f"non pubblicato (--no-push); file in {worktree_dir}")


# ---------------------------------------------------------------- temperatura del ricevitore
def rileva_temperatura(cfg, log_path, timeout, log=print):
    """Statistiche aggiornate di temperatura, o {} se non configurata/non raggiungibile.

    Il campione viene accodato al log solo se la lettura riesce; se il sensore non risponde si
    pubblicano comunque le statistiche gia' in archivio (il log non si azzera mai da solo).
    """
    if not cfg.temperatura_url:
        return {}
    try:
        letture = temp.leggi(cfg.temperatura_url, timeout)
        temp.registra(log_path, letture)
    except (OSError, ValueError, KeyError) as exc:
        log(f"ATTENZIONE: lettura temperatura fallita: {exc}")
    return temp.statistiche(log_path)


# ---------------------------------------------------------------- archiviazione dei grezzi
def archivia_se_possibile(raw_dir, recs, cfg, session_key, blocco_gb, log=print):
    """Comprime e cancella (dopo verifica) le registrazioni appena estratte, se c'e' un disco
    esterno disponibile. Mai su C: (l'unico sempre presente): se il disco esterno non c'e', si
    salta l'archiviazione invece di rischiare di riempire il sistema; le registrazioni restano
    nella cartella di OnAir e vengono riprovate al giro successivo (restano comunque gia' al
    sicuro negli spettri estratti in cache).

    Una sola cartella per sessione (vedi archive_session_incrementally): niente cartella nuova
    a ogni giro.
    """
    if not recs:
        return
    dest = default_archive_dir(required=True)
    if dest is None:
        log("archiviazione saltata: nessun disco esterno disponibile")
        return
    try:
        archive_session_incrementally(raw_dir, dest, cfg, session_key, recs,
                                       chunk_bytes=int(blocco_gb * 1e9), delete_source=True, log=log)
    except Exception as exc:
        log(f"ATTENZIONE: archiviazione fallita: {exc}")


# ---------------------------------------------------------------- orchestrazione
def _iso(t_unix):
    return datetime.fromtimestamp(t_unix, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def build_state(cfg, args, log=print):
    """Rileva la sessione corrente, estrae gli spettri mancanti e ne analizza lo stato."""
    session_key, recs = current_session(args.raw, cfg.timezone, args.sessione, cache_root=args.cache,
                                         dal_unix=args.dal_unix)
    cache_dir = Path(args.cache) / session_key / "spettri"
    if recs:
        extract_recordings(recs, cache_dir, cfg.integration_s, cfg.nfft, args.jobs, log)
        end_unix = recs[-1].t0_unix + recs[-1].duration_s
        stato = "attivo" if time.time() - end_unix < RECORDING_RECENT_S else "fermo"
        if not args.no_archivia:
            archivia_se_possibile(args.raw, recs, cfg, session_key, args.archivio_blocco_gb, log)
    else:
        stato = "fermo"
    # non solo gli spettri di `recs`: un file grezzo puo' essere stato cancellato (per fare
    # spazio) dopo essere stato estratto in un giro precedente, ma lo spettro in cache resta
    # valido e va tenuto nella sessione.
    paths = sorted(cache_dir.glob(f"*_n{cfg.nfft}_t{cfg.integration_s:g}.npz"))
    if not paths:
        raise FileNotFoundError(f"nessuno spettro in cache per la sessione {session_key} ({cache_dir})")

    data = load_spectra(paths)
    prev = read_previous_state(args.worktree, session_key)
    prev_pt = prev.get("puntamento") if prev and prev.get("fase") in ("registrazione", "fermo") else None
    return analyze(data, session_key, stato, cfg, args, prev_pt, log=log)


def analyze(data, session_key, stato, cfg, args, prev_pt, log=print):
    """Da spettri gia' caricati (vedi load_spectra) alla decisione su fase/puntamento.

    prev_pt: il campo "puntamento" dell'ultimo stato.json pubblicato per questa sessione, se gia'
    in "registrazione" o "fermo" (altrimenti None). Restituisce
    (state, meta_o_None, blocks_o_None, result_o_None, cfg_finale).
    """
    geo_nom = geometry(data["t"], cfg)
    result_nom = reduce(data, geo_nom, cfg, log=log)
    blocks_nom = block_average(result_nom, cfg.profile_minutes)

    base = dict(versione=1, sessione=session_key, stato=stato,
                inizio_utc=_iso(data["t"][0] - data["tint"] / 2),
                ultimo_profilo_utc=_iso((blocks_nom[-1]["t"] if blocks_nom else data["t"][-1])),
                profili=len(blocks_nom), provvisorio=True)

    if args.no_stima_puntamento:
        # vietato in produzione: usato solo per provare extract/sessione/CSV in isolamento
        base["fase"] = "fermo" if stato == "fermo" else "avvio"
        base["messaggio"] = "--no-stima-puntamento: stima disattivata (solo per prove interne)"
        return base, None, None, None, cfg

    # prev_pt: puntamento gia' pubblicato in precedenza per questa stessa sessione (se c'e'): una
    # volta stimato con affidabilita' non si torna ad "avvio" solo perche' un giro successivo non
    # conferma una stima migliore (vedi modulo: il puntamento pubblicato cambia solo se la nuova
    # stima migliora la correlazione di piu' di MARGINE_CORRELAZIONE_DEFAULT; la superficie di
    # correlazione vicino al massimo e' spesso piuttosto piatta, quindi senza questo margine az/el
    # accettati oscillano di qualche grado da un giro all'altro solo per rumore).
    messaggio = None
    fit = blocks_ref = model = None
    if len(blocks_nom) < args.min_profili:
        messaggio = f"profili insufficienti ({len(blocks_nom)} < {args.min_profili})"
    else:
        try:
            from .hi4pi import SkyModel
            model = SkyModel(*cmp.model_ranges(result_nom, 18.0, 14.0), cfg.beam_fwhm_deg, args.data, log=log)
        except OSError as exc:
            messaggio = f"tasselli HI4PI non disponibili: {exc}"
        if model is not None:
            comparison = cmp.compare(model, blocks_nom, result_nom, cfg)
            result_ref, blocks_ref, comparison_ref = cmp.refine(model, data, geo_nom, cfg, comparison,
                                                                 result_nom, log=log)
            if blocks_ref is None:
                result_ref, blocks_ref, comparison_ref = result_nom, blocks_nom, comparison
            fit, messaggio = estimate_pointing(model, result_ref, blocks_ref, cfg, args)

    if fit is None and prev_pt is None:
        base["fase"] = "fermo" if stato == "fermo" else "avvio"
        if messaggio:
            base["messaggio"] = messaggio
        return base, None, None, None, cfg

    if fit is not None:
        az, el, r, n = fit["best_az"], fit["best_el"], fit["best_r"], len(blocks_ref)
        incertezza = float(fit["az"][1] - fit["az"][0])
        if prev_pt is not None and r < prev_pt["correlazione"] + args.margine_correlazione:
            az, el, r, n, incertezza = (prev_pt["azimut_gradi"], prev_pt["elevazione_gradi"],
                                         prev_pt["correlazione"], prev_pt["profili_usati"],
                                         prev_pt["incertezza_gradi"])
    else:
        # questo giro non conferma una stima (instabile, tasselli mancanti, ...): si mantiene
        # l'ultimo puntamento accettato, ricalcolato pero' su tutti i profili disponibili ora
        az, el, r, n, incertezza = (prev_pt["azimut_gradi"], prev_pt["elevazione_gradi"],
                                     prev_pt["correlazione"], prev_pt["profili_usati"],
                                     prev_pt["incertezza_gradi"])

    cfg_final = cfg.with_pointing(az, el)
    geo_final = geometry(data["t"], cfg_final)
    result_final = reduce(data, geo_final, cfg_final, log=log)
    blocks_final = block_average(result_final, cfg.profile_minutes)
    comparison_final = None
    if model is not None:
        comparison_final = cmp.compare(model, blocks_final, result_final, cfg_final)
        result_final, blocks_ref2, comparison_final = cmp.refine(model, data, geo_final, cfg_final,
                                                                  comparison_final, result_final, log=log)
        if blocks_ref2 is not None:
            blocks_final = blocks_ref2

    base["fase"] = "fermo" if stato == "fermo" else "registrazione"
    base["puntamento"] = dict(azimut_gradi=round(float(az), 2), elevazione_gradi=round(float(el), 2),
                               origine="stimato dai dati contro HI4PI", correlazione=round(float(r), 3),
                               profili_usati=int(n), incertezza_gradi=float(incertezza))
    base["ra_deg"] = round(float(result_final["ra"][-1]), 2)
    base["dec_deg"] = round(float(result_final["dec"][-1]), 2)
    base["fascio_fwhm_gradi"] = round(cfg.beam_fwhm_deg, 2)
    base["tsys_k"] = cfg.tsys_k
    base["tsys_origine"] = cfg.tsys_source

    meta = dict(id=session_key, sito=cfg.site_name, azimut_gradi=round(float(az), 2),
                elevazione_gradi=round(float(el), 2), puntamento_origine="stimato dai dati contro HI4PI",
                fascio_fwhm_gradi=round(cfg.beam_fwhm_deg, 2), tsys_k=cfg.tsys_k, tsys_origine=cfg.tsys_source,
                riferimento_corretto_con_hi4pi=result_final["off_corrected"],
                correlazione_hi4pi=f"{comparison_final['r']:.3f}" if comparison_final else f"{r:.3f}",
                efficienza=(f"{cfg.tsys_k / comparison_final['tsys_k']:.3f}"
                            if (cfg.tsys_k and comparison_final and np.isfinite(comparison_final["tsys_k"]))
                            else ""),
                software=f"arghhi {__version__}")
    return base, meta, blocks_final, result_final, cfg_final


def write_live(worktree_dir, session_key, state, meta, blocks, result, cfg):
    live_dir = Path(worktree_dir) / "live"
    live_dir.mkdir(parents=True, exist_ok=True)
    state = dict(state)
    state["aggiornato_utc"] = _iso(time.time())
    (live_dir / "stato.json").write_text(json.dumps(state, indent=2, ensure_ascii=False) + "\n",
                                          encoding="utf-8")
    if meta is not None:
        meta = dict(meta)
        meta["stato"] = "provvisorio"
        meta["aggiornato_utc"] = state["aggiornato_utc"]
        write_csv(live_dir / "dati" / f"{session_key}.csv", meta, blocks, result, cfg)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arghhi.live", description="Pubblica lo stato della sessione in corso.")
    ap.add_argument("-c", "--config", required=True)
    ap.add_argument("--raw", default=os.environ.get("ARGH_LIVE_RAW", ONAIR_RAW_DEFAULT))
    ap.add_argument("--sessione", help="rielabora questa sessione dalla sola cache, senza toccare i dati grezzi")
    ap.add_argument("--cache", default="live_cache")
    ap.add_argument("--data", default="data/hi4pi")
    ap.add_argument("--worktree", default="live_worktree")
    ap.add_argument("--repo", default=".", help="radice del repository (resta su main)")
    ap.add_argument("-j", "--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--no-push", action="store_true")
    ap.add_argument("--no-stima-puntamento", action="store_true",
                     help="vietato in produzione: salta la stima del puntamento (solo per prove interne)")
    ap.add_argument("--min-profili", type=int, default=MIN_PROFILI_DEFAULT)
    ap.add_argument("--soglia-correlazione", type=float, default=SOGLIA_CORRELAZIONE_DEFAULT)
    ap.add_argument("--margine-correlazione", type=float, default=MARGINE_CORRELAZIONE_DEFAULT,
                     help="una nuova stima sostituisce quella pubblicata solo se la correlazione "
                          "migliora di piu' di questo margine (evita di rincorrere il rumore su una "
                          "cresta piatta della griglia az/el)")
    ap.add_argument("--dal", help="ignora le registrazioni precedenti a questo istante locale "
                     "(AAAA-MM-GGTHH:MM) e inizia comunque una sessione nuova: serve se il "
                     "puntamento e' cambiato (es. disco riposizionato) senza una pausa di "
                     "registrazione abbastanza lunga da separare le sessioni da sola")
    ap.add_argument("--temperatura-log", default="temperatura.jsonl",
                     help="log (jsonl, solo in append) dei campioni del sensore di temperatura "
                          "del ricevitore, se configurato ([receiver].temperatura_url)")
    ap.add_argument("--temperatura-timeout", type=float, default=temp.TIMEOUT_S)
    ap.add_argument("--no-archivia", action="store_true",
                     help="non comprimere mai i dati grezzi di --raw (per prove, o se si preferisce "
                          "continuare ad archiviare a mano)")
    ap.add_argument("--archivio-blocco-gb", type=float, default=ARCHIVIO_BLOCCO_GB_DEFAULT,
                     help="dimensione di ogni blocco ZIP, in GB (vedi arghhi.archivia)")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    args.dal_unix = (datetime.strptime(args.dal, "%Y-%m-%dT%H:%M").replace(tzinfo=ZoneInfo(cfg.timezone))
                      .timestamp()) if args.dal else None
    ensure_worktree(args.repo, args.worktree)
    temperatura = rileva_temperatura(cfg, args.temperatura_log, args.temperatura_timeout)

    try:
        state, meta, blocks, result, cfg_final = build_state(cfg, args)
    except Exception as exc:
        prev = None
        try:
            prev = json.loads((Path(args.worktree) / "live" / "stato.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            pass
        state = dict(prev) if prev else dict(versione=1, sessione=args.sessione or "", fase="avvio",
                                              provvisorio=True)
        state["stato"] = "errore"
        state["messaggio"] = str(exc)
        meta = blocks = result = None
        cfg_final = cfg
        print(f"ATTENZIONE: analisi fallita: {exc}", file=sys.stderr)

    if temperatura:
        state["temperatura"] = temperatura
    write_live(args.worktree, state["sessione"], state, meta, blocks, result, cfg_final)
    if state["sessione"]:
        maybe_drop_promoted(args.repo, args.worktree, state["sessione"])
    try:
        commit_and_push(args.worktree, push=not args.no_push)
    except RuntimeError as exc:
        print(f"ERRORE: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
