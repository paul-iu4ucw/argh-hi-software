"""Uso: python -m arghhi raw/ [opzioni]"""
import argparse
import json
import os
import shutil
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np

from . import analysis
from . import compare as cmp
from . import mappe, plots, sky
from .archivia import archive_name, archive_session
from .config import load_config
from .extract import extract, load_spectra
from .geometry import geometry
from .reduce import block_average, reduce
from .sessione import folder_name, rename_folder, resolve_session, session_folder
from .sigmf import find_recordings


def write_csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(",".join(header) + "\n")
        for row in rows:
            f.write(",".join(str(x) for x in row) + "\n")


def export(out, result, blocks, comparison, cfg):
    tz = ZoneInfo(cfg.timezone)
    iso = lambda t: datetime.fromtimestamp(t, tz).isoformat(timespec="seconds")
    write_csv(out / "profili.csv",
              ["ora", "l_deg", "b_deg", "ra_deg", "dec_deg"] + [f"v{v:.0f}" for v in result["v"]],
              [[iso(b["t"]), f"{b['l']:.2f}", f"{b['b']:.2f}", f"{b['ra']:.2f}", f"{b['dec']:.2f}"]
               + [f"{x:.6f}" for x in b["profile"]] for b in blocks])
    if cfg.tsys_k:
        write_csv(out / "profili_kelvin.csv",
                  ["ora", "l_deg", "b_deg"] + [f"v{v:.0f}" for v in result["v"]],
                  [[iso(b["t"]), f"{b['l']:.2f}", f"{b['b']:.2f}"]
                   + [f"{x * cfg.tsys_k:.3f}" for x in b["profile"]] for b in blocks])
    if comparison:
        write_csv(out / "confronto_hi4pi.csv",
                  ["ora", "l_deg", "b_deg", "r", "tsys_k", "picco_modello_k", "picco_misura_k"],
                  [[iso(r["t"]), f"{r['l']:.2f}", f"{r['b']:.2f}", f"{r['r']:.3f}", f"{r['tsys_k']:.0f}",
                    f"{r['peak_model_k']:.2f}", f"{r['peak_meas_k']:.2f}"] for r in comparison["rows"]])
    keys = ("t", "v", "dyn", "good", "off", "gain", "rms", "l", "b", "ra", "dec", "vcorr")
    np.savez_compressed(out / "spettro_dinamico.npz", **{k: result[k] for k in keys})


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arghhi", description="Analisi di drift scan della riga HI a 21 cm.")
    ap.add_argument("raw", nargs="?", default="raw", help="cartella con i file SigMF")
    ap.add_argument("-c", "--config", default="config.toml")
    ap.add_argument("-o", "--output", default="output",
                    help="cartella dei risultati; ogni sessione ha la sua sottocartella")
    ap.add_argument("--sessione", help="nome AAAAMMGG-HHMM (serve se non ci sono i dati grezzi)")
    ap.add_argument("--archivia", action="store_true", help="alla fine comprime i dati grezzi in uno ZIP")
    ap.add_argument("--data", default="data/hi4pi", help="cache dei tasselli HI4PI")
    ap.add_argument("-j", "--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--no-survey", action="store_true", help="salta il confronto con HI4PI (offline)")
    ap.add_argument("--fit-pointing", action="store_true", help="stima az/el confrontando con HI4PI")
    ap.add_argument("--az", type=float, help="sostituisce l'azimut del file di configurazione")
    ap.add_argument("--el", type=float, help="sostituisce l'elevazione del file di configurazione")
    ap.add_argument("--aggiungi-mappa", action="store_true",
                    help="salva i profili nell'archivio e aggiorna le mappe")
    ap.add_argument("--mappe", default="mappe", help="cartella dell'archivio delle mappe")
    args = ap.parse_args(argv)
    if args.fit_pointing and args.no_survey:
        ap.error("--fit-pointing richiede il confronto con HI4PI")

    cfg = load_config(args.config).with_pointing(args.az, args.el)
    session = resolve_session(args.raw, args.output, cfg.timezone, args.sessione)
    out = session_folder(args.output, session)
    out.mkdir(parents=True, exist_ok=True)

    paths = extract(args.raw, out / "spettri", cfg.integration_s, cfg.nfft, args.jobs)
    data = load_spectra(paths)
    half = data["tint"] / 2
    name = folder_name(data["t"][0] - half, data["t"][-1] + half, cfg.az_deg, cfg.el_deg, cfg.timezone)
    out = rename_folder(out, name)
    shutil.copyfile(args.config, out / "config_usata.toml")
    print(f"sessione {session}: {out.name}")
    geo = geometry(data["t"], cfg)
    result = reduce(data, geo, cfg)
    blocks = block_average(result, cfg.profile_minutes)
    print(f"{len(blocks)} profili da {cfg.profile_minutes:g} min; "
          f"l {result['l'][0]:.1f} -> {result['l'][-1]:.1f}, b {result['b'][0]:+.1f} -> {result['b'][-1]:+.1f}")

    model = comparison = fit = None
    if not args.no_survey:
        from .hi4pi import SkyModel
        try:
            margins = (18.0, 14.0) if args.fit_pointing else (2.0, 2.0)
            ra_range, dec_range = cmp.model_ranges(result, *margins)
            model = SkyModel(ra_range, dec_range, cfg.beam_fwhm_deg, args.data)
        except OSError as exc:
            print(f"ATTENZIONE: confronto HI4PI saltato ({exc})")

    if model is not None:
        comparison = cmp.compare(model, blocks, result, cfg)
        if np.isfinite(comparison["tsys_k"]):
            # toglie dal riferimento di banda l'idrogeno presente nei periodi OFF
            for _ in range(2):
                off_line = cmp.off_line_function(model, result, comparison["tsys_k"])
                result = reduce(data, geo, cfg, off_line=off_line, log=lambda *_: None)
                blocks = block_average(result, cfg.profile_minutes)
                comparison = cmp.compare(model, blocks, result, cfg)
            plots.intensity(comparison, out, cfg)
            print(f"HI4PI: r = {comparison['r']:.3f}, Tsys apparente = {comparison['tsys_k']:.0f} K")
            if args.fit_pointing:
                fit = cmp.fit_pointing(model, result, blocks, cfg)
                plots.pointing_map(fit, out, cfg)
                print(f"puntamento migliore: az {fit['best_az']:.0f}, el {fit['best_el']:.0f} "
                      f"(r = {fit['best_r']:.3f})")
                if fit["on_edge"]:
                    print("ATTENZIONE: il massimo e' sul bordo della griglia, la stima non e' affidabile")
    plots.raw_spectrum(result, out, cfg)
    plots.waterfall(result, out, cfg)
    plots.stability(result, out, cfg)
    sky.sky_map(result, blocks, out, cfg, None if args.no_survey else Path(args.data).parent / "sky")
    efficiency = None
    if cfg.tsys_k and comparison and np.isfinite(comparison["tsys_k"]):
        # T_antenna / T_brillanza = Tsys misurata / Tsys apparente
        efficiency = cfg.tsys_k / comparison["tsys_k"]
        print(f"Tsys {cfg.tsys_k:.0f} K, {cfg.tsys_source}: efficienza d'antenna rispetto a HI4PI = {efficiency:.2f}")
    plots.profiles(blocks, result, out, cfg, comparison)
    export(out, result, blocks, comparison, cfg)
    analysis.run_all(result, blocks, comparison, out, cfg)

    summary = dict(
        site=cfg.site_name, az_deg=cfg.az_deg, el_deg=cfg.el_deg, beam_fwhm_deg=round(cfg.beam_fwhm_deg, 2),
        start_unix=float(result["t"][0]), end_unix=float(result["t"][-1]),
        integrations=int(result["good"].size), rejected=int((~result["good"]).sum()),
        off_integrations=int(result["off"].sum()),
        velocity_range_kms=[float(result["v"][0]), float(result["v"][-1])],
        l_start_end=[float(result["l"][0]), float(result["l"][-1])],
        b_start_end=[float(result["b"][0]), float(result["b"][-1])],
        median_sample_rms_lsb=float(np.median(result["rms"])),
        off_corrected_with_hi4pi=result["off_corrected"],
        hi4pi=None if not comparison else dict(r=comparison["r"], tsys_apparent_k=comparison["tsys_k"]),
        tsys_measured_k=cfg.tsys_k, antenna_efficiency=efficiency,
        pointing_fit=None if not fit else {k: fit[k] for k in
                                           ("best_az", "best_el", "best_r", "best_tsys_k", "on_edge")})
    (out / "riepilogo.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    plots.report(result, blocks, comparison, cfg, out, summary)
    print(f"risultati in {out.resolve()}")
    if args.aggiungi_mappa:
        path = mappe.add_observation(result, blocks, comparison, cfg, args.mappe)
        print(f"osservazione salvata in {path}")
        mappe.build(args.mappe)
    if args.archivia:
        recordings = find_recordings(args.raw)
        archive_session(args.raw, Path("archivio") / archive_name(recordings, cfg), [args.config])


if __name__ == "__main__":
    main()
