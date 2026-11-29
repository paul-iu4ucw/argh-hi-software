"""Prepara il materiale da pubblicare su GitHub. Non carica nulla.

  risultati/<sessione>/   grafici ridotti, CSV e riepilogo: vanno nel repository
  rilascio/               spettri ogni 5 s: allegati di una GitHub Release

I dati grezzi IQ non vengono pubblicati.

Uso:  python -m arghhi.pubblica
"""
import argparse
import json
import re
import shutil
import zipfile
from pathlib import Path

from PIL import Image

from .sessione import key_of

IMAGE_MAX_SIDE = 1600
IMAGES = {"05_traccia_galattica.png": "Dove puntava l'antenna", "02_spettro_dinamico.png": "Spettro dinamico",
          "08_tutti_i_profili.png": "Tutti i profili", "03_profili.png": "Confronto con HI4PI",
          "12_mappa_galassia.png": "La linea di vista nella Galassia", "09_residui.png": "Residui",
          "10_integrale_vs_latitudine.png": "Intensita' e latitudine", "13_rumore.png": "Rumore",
          "04_stabilita.png": "Stabilita'"}
TABLES = ["profili.csv", "profili_kelvin.csv", "confronto_hi4pi.csv", "intensita_integrata.csv", "riepilogo.json"]


def shrink_image(source, target):
    """Riduce un grafico per il web; JPEG per le immagini fotografiche pesanti."""
    with Image.open(source) as im:
        im = im.convert("RGB")
        im.thumbnail((IMAGE_MAX_SIDE, IMAGE_MAX_SIDE * 2))
        if source.stat().st_size > 1_500_000:
            target = target.with_suffix(".jpg")
            im.save(target, quality=85, optimize=True)
        else:
            im.save(target, optimize=True)
    return target


def public_config(text):
    """Copia della configurazione con le coordinate del sito arrotondate (circa 1 km)."""
    return re.sub(r"(?m)^(lat_deg|lon_deg)(\s*=\s*)(-?\d+(?:\.\d+)?)",
                  lambda m: f"{m[1]}{m[2]}{float(m[3]):.2f}", text)


def publish_session(folder, root):
    """Crea risultati/<sessione>/ e restituisce la voce dell'indice."""
    target = Path(root) / folder.name
    shutil.rmtree(target, ignore_errors=True)
    target.mkdir(parents=True)
    page = [f"# Osservazione {folder.name.split('_')[0]}", ""]
    summary = json.loads((folder / "riepilogo.json").read_text(encoding="utf-8"))
    page += [f"- Puntamento: azimut {summary['az_deg']:g}°, elevazione {summary['el_deg']:g}°",
             f"- Fascio: {summary['beam_fwhm_deg']:g}°"]
    if summary.get("hi4pi"):
        page.append(f"- Correlazione con HI4PI: {summary['hi4pi']['r']:.2f}")
    for name, title in IMAGES.items():
        if (folder / name).exists():
            image = shrink_image(folder / name, target / name)
            page += ["", f"## {title}", "", f"![{title}]({image.name})"]
    tables = [n for n in TABLES if (folder / n).exists()]
    for name in tables:
        shutil.copyfile(folder / name, target / name)
    page += ["", "## Dati", ""] + [f"- [{n}]({n})" for n in tables]
    config = folder / "config_usata.toml"
    if config.exists():
        (target / "config.toml").write_text(public_config(config.read_text(encoding="utf-8")),
                                            encoding="utf-8", newline="\n")
        page.append("- [config.toml](config.toml) (coordinate del sito arrotondate)")
    (target / "README.md").write_text("\n".join(page) + "\n", encoding="utf-8", newline="\n")
    return dict(cartella=folder.name, azimut=summary["az_deg"], elevazione=summary["el_deg"],
                correlazione_hi4pi=(summary.get("hi4pi") or {}).get("r"))


def zip_spectra(folder, release):
    files = sorted((folder / "spettri").glob("*.npz"))
    if not files:
        return None
    out = Path(release) / f"{folder.name}_spettri.zip"
    out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for path in files:
            z.write(path, path.name)
    return out


def publish(output="output", root="risultati", release="rilascio", log=print):
    index = []
    folders = sorted(p for p in Path(output).glob("*") if key_of(p.name) and (p / "riepilogo.json").exists())
    for folder in folders:
        log(f"preparo {folder.name}")
        index.append(publish_session(folder, root))
        path = zip_spectra(folder, release)
        if path:
            log(f"  allegato {path.name}: {path.stat().st_size / 1e6:.1f} MB")
    if not index:
        log(f"nessuna sessione elaborata in {output}")
        return index
    root = Path(root)
    (root / "sessioni.json").write_text(json.dumps(index, indent=2), encoding="utf-8")
    lines = ["# Osservazioni", "", "| Sessione | Azimut | Elevazione | Correlazione con HI4PI |", "|---|---|---|---|"]
    for e in index:
        r = f"{e['correlazione_hi4pi']:.2f}" if e["correlazione_hi4pi"] is not None else "-"
        lines.append(f"| [{e['cartella']}]({e['cartella']}/) | {e['azimut']:g}° | {e['elevazione']:g}° | {r} |")
    lines += ["", "Le mappe che raccolgono tutte le sessioni sono in [mappe/](../mappe/). Gli spettri ogni 5 s",
              "sono allegati alle Release del repository; i dati grezzi non sono pubblicati."]
    (root / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return index


def main(argv=None):
    ap = argparse.ArgumentParser(prog="arghhi.pubblica", description="Prepara il materiale per GitHub.")
    ap.add_argument("--output", default="output")
    args = ap.parse_args(argv)
    publish(args.output)


if __name__ == "__main__":
    main()
