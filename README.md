# arghhi: la riga dell'idrogeno a 21 cm con un drift scan

Software in Python del progetto [A.R.G.H. – Astronomical Radio Ground Hub](https://argh.space)
(Reggio Emilia) per analizzare registrazioni IQ della riga dell'idrogeno neutro (HI,
1420,405752 MHz) fatte in **drift scan**: la parabola resta ferma e il cielo le passa davanti
per effetto della rotazione terrestre.

*English summary: Python pipeline that turns SigMF `ci8` IQ recordings of a 21 cm hydrogen-line
drift scan into LSR-velocity spectra, compares them with the HI4PI survey and estimates the
antenna pointing. Documentation is in Italian.*

![Spettro dinamico HI](docs/spettro_dinamico.png)

## Cosa fa

1. Legge le registrazioni SigMF `ci8` e calcola uno spettro ogni 5 s.
2. Scarta disturbi e canali con righe spurie.
3. Calibra la banda usando come riferimento (OFF) i periodi ad alta latitudine galattica.
4. Converte le frequenze in velocità rispetto al Local Standard of Rest (LSR) e calcola le
   coordinate galattiche puntate.
5. Confronta i profili con la survey [HI4PI](https://doi.org/10.1051/0004-6361/201629178),
   convoluta con il fascio dell'antenna.
6. Su richiesta, stima azimut ed elevazione dai dati stessi.

## Strumento e osservazione di esempio

| | |
|---|---|
| Antenna | parabola offset da 1 m (fascio calcolato circa 14,8°), feed per 1420 MHz |
| Catena di ricezione | feed → Nooelec SAWbird H1 (LNA e filtro) → 5 m di cavo → SDR |
| Guadagno in OnAir | 70, senza saturazione |
| Calibrazione caldo/freddo | Y = 1,765, Tsys circa 372 K |
| Registrazione | OnAir, SigMF `ci8_le`, 2,5 Msps, centro 1420,40575 MHz |
| Data | 29 novembre 2026, circa 11:31–16:45 (ora italiana), 5,2 ore, 44 file |
| Sito | Bibbiano (RE), 44,66° N, 10,47° E |
| Puntamento | azimut 132°; elevazione 57° stimata dai dati (a occhio circa 50°) |
| Accordo con HI4PI | correlazione 0,97 (era 0,80 assumendo 50°) |
| Traccia | da l = 42°, b = +27° a l = 85°, b = −34°, attraverso il piano galattico |

Le registrazioni grezze (circa 95 GB) **non** sono nel repository.

## Installazione

Serve Python 3.11 o successivo.

```bash
python -m venv .venv
# Windows:      .venv\Scripts\activate
# Linux/macOS:  source .venv/bin/activate
pip install -r requirements.txt
```

## Provare con i dati di esempio

Non servono antenna né registrazioni: la [Release dei dati](https://github.com/paul-iu4ucw/argh-hi-software/releases/tag/dati-esempio)
contiene gli spettri ogni 5 s di due sessioni. Dopo l'installazione:

1. scaricare i due file `.zip` dalla Release nella cartella del progetto;
2. estrarli nelle cartelle indicate:

```bash
python -m zipfile -e 2026-11-29_1131-1644_az132_el57_spettri.zip output/20261129-1131/spettri
python -m zipfile -e 2026-11-21_1755-2053_az295_el56_spettri.zip output/20261121-1755/spettri
```

3. lanciare l'analisi (la cartella `raw/` non serve):

```bash
python -m arghhi --sessione 20261129-1131 -c config.toml
python -m arghhi --sessione 20261121-1755 -c osservazioni/2026-11-21.toml
```

I risultati compaiono in `output/`, nella cartella rinominata con data, orari e puntamento.
La prima volta vengono scaricati i tasselli HI4PI (diverse centinaia di MB, anche molti minuti);
per una prova rapida e senza rete aggiungere `--no-survey`: in quel caso mancano il confronto
con la survey e la correzione del riferimento di banda.

Dagli spettri si possono cambiare puntamento, calibrazione e riduzione, ma non la risoluzione
in tempo e frequenza (5 s, 610 Hz): per quello servono i dati grezzi.

## Uso

Mettere nella cartella `raw/` le coppie `nome.sigmf-meta` + `nome.sigmf-data`, controllare
`config.toml` e lanciare:

```bash
python -m arghhi raw
```

| Opzione | Effetto |
|---|---|
| `--fit-pointing` | stima az/el confrontando i dati con HI4PI |
| `--az 126 --el 58` | prova un puntamento diverso da quello di `config.toml` |
| `--no-survey` | niente confronto con HI4PI (funziona offline) |
| `-j 6` | numero di processi per l'estrazione |
| `-c`, `-o` | file di configurazione e cartella dei risultati |
| `--sessione 20261129-1131` | sceglie la sessione quando i dati grezzi non ci sono più |
| `--archivia` | alla fine comprime i dati grezzi in uno ZIP in `archivio/` |
| `--aggiungi-mappa` | salva i profili nell'archivio [`mappe/`](mappe/) e aggiorna le mappe |

La prima esecuzione è la più lunga: legge tutti i dati grezzi e scarica i tasselli HI4PI
necessari in `data/hi4pi/` (dal mirror VizieR di Harvard; alcune centinaia di MB, di più con
`--fit-pointing`). Entrambe le cose restano in cache: le esecuzioni successive sono molto più
rapide. Se si possiede già un cubo completo `CAR_xx.fits`, basta copiarlo in `data/hi4pi/`.

## Pubblicare le osservazioni

```bash
python -m arghhi.pubblica
```

Prepara, senza caricare nulla:

| Cartella | Contenuto | Dove va |
|---|---|---|
| [`risultati/`](risultati/) | grafici ridotti, CSV, riepilogo di ogni sessione | nel repository |
| `rilascio/` | spettri ogni 5 s | allegati di una GitHub Release |

I dati grezzi IQ non vengono pubblicati: restano sul disco di chi osserva.

## Mappe cumulative e spazio su disco

La cartella [`mappe/`](mappe/) raccoglie un piccolo CSV per ogni osservazione e costruisce mappe
che si completano nel tempo: cielo, longitudine-velocità e Galassia vista dall'alto.

Dopo la prima elaborazione i dati grezzi non sono più necessari:

| Livello | Dimensione per la sessione di esempio | Cosa permette |
|---|---|---|
| IQ grezzi (`raw/`) | circa 95 GB | rifare tutto, anche con altra risoluzione |
| spettri ogni 5 s (`output/<sessione>/spettri/`) | circa 60 MB | rifare calibrazione e analisi |
| profili (`mappe/dati/`) | meno di 100 kB | le mappe |

Se `raw/` è vuota, il programma usa gli spettri già estratti nella cartella della sessione.

### Archiviare i dati grezzi

```bash
python -m arghhi.archivia raw
```

Crea in `archivio/` un normale file ZIP per sessione, con il nome della cartella dei risultati
(data, orari, puntamento), con i dati, i metadati, la configurazione
e le impronte SHA-256. La compressione è senza perdite e l'archivio viene riletto e verificato.
Con campioni di circa 1,5 livelli rms occupa circa un terzo (la sola codifica di Huffman è
quasi al limite teorico). Gli originali **non** vengono cancellati. Ogni sessione va tenuta in
una cartella di dati grezzi separata.

## Risultati (in `output/<sessione>/`)

Ogni sessione ha la sua cartella, con data, orari e puntamento nel nome (per esempio
`2026-11-29_1131-1644_az132_el57`); contiene anche una copia della configurazione usata.

| File | Contenuto |
|---|---|
| `01_spettro_grezzo.png` | spettro medio non calibrato, utile per trovare disturbi |
| `02_spettro_dinamico.png` | velocità LSR in funzione del tempo |
| `03_profili.png` | profili da 10 minuti, confrontati con HI4PI |
| `04_stabilita.png` | guadagno, livello dei campioni, intensità della riga |
| `05_traccia_galattica.png` | percorso del fascio sulla Via Lattea, con oggetti notevoli |
| `06_confronto_intensita.png` | intensità misurata e attesa nel tempo |
| `07_stima_puntamento.png` | mappa di correlazione az/el (con `--fit-pointing`) |
| `08_tutti_i_profili.png` | tutti i profili insieme, sovrapposti e in sequenza |
| `09_residui.png` | differenza fra misura e HI4PI: mette in evidenza i disturbi |
| `10_integrale_vs_latitudine.png` | intensità integrata attraversando il piano galattico |
| `11_rotazione_galattica.png` | velocità di rotazione con il metodo del punto tangente |
| `12_mappa_galassia.png` | la Galassia vista dall'alto, con il segnale lungo la linea di vista |
| `13_rumore.png` | il rumore al crescere del tempo di integrazione |
| `profili.csv`, `confronto_hi4pi.csv` | dati numerici |
| `profili_kelvin.csv` | profili in temperatura d'antenna (se `tsys_k` è indicata) |
| `spettro_dinamico.npz`, `riepilogo.json` | per analisi successive |

![Profili confrontati con HI4PI](docs/profili.png)

## Metodo

La potenza ricevuta è modellata come `P(ν,t) = G(t) · B(ν) · [Tsys + T_HI(ν,t)]`.

- **Guadagno G(t):** si divide ogni spettro per la potenza nelle zone di banda senza riga.
- **Banda B(ν):** si divide per lo spettro mediano dei periodi con |b| ≥ 25°.
- **Idrogeno nell'OFF:** anche ad alta latitudine c'è un po' di HI, che altrimenti comparirebbe
  come buco negli altri profili. Il suo contributo atteso viene tolto dal riferimento usando
  HI4PI (due iterazioni). Con `--no-survey` la correzione non è possibile.
- **Linea di base:** retta adattata in due finestre di velocità senza riga.
- **Fascio:** gaussiano, con larghezza `70° · λ/D`, troncato a 2σ.
- **Velocità LSR:** correzione baricentrica di Astropy più moto solare standard (20 km/s).

## Dove puntava l'antenna

![Traccia sulla Via Lattea](docs/traccia_galattica.png)

Lo sfondo è il cielo ottico di ESA Gaia; gli oggetti segnati servono solo da riferimento.
Con un fascio di circa 15° **nessuno di essi viene distinto singolarmente** in queste misure:
la riga HI osservata è la somma di tutto il gas dentro il cerchio. Posizioni da SIMBAD.

## Altre analisi

![Tutti i profili](docs/tutti_i_profili.png)

- **Rotazione galattica (punto tangente).** Per 0° < l < 90° la massima velocità positiva
  viene dal gas più vicino al centro galattico lungo la linea di vista, a R = R0 sin l. Qui si
  ottengono pochi punti, fra R = 6,5 e 6,7 kpc, con V circa 260 km/s: più dei 236 km/s
  assunti per il Sole perché non si corregge la turbolenza del gas e il fascio è largo.
  Applicato a HI4PI, lo stesso metodo dà valori simili. **Non è una curva di rotazione.**
- **Vista dall'alto.** La linea di vista parte dal Sole, entra nell'orbita solare, raggiunge il
  punto più interno, riattraversa l'orbita del Sole e prosegue verso l'esterno:

  ![La Galassia vista dall'alto](docs/mappa_galassia.png)

  Il colore è il segnale alla velocità attesa in quel punto, non la densità del gas. Entro
  l'orbita solare ogni velocità corrisponde a due distanze, che quindi mostrano lo stesso colore.
  Si usano solo i profili con |b| ≤ 10° e non disturbati: il settore coperto è stretto e non
  permette di tracciare la forma dei bracci a spirale.
- **Braccio esterno.** Il picco intorno a −55 km/s corrisponde a gas a circa 11–12 kpc dal
  centro, circa 14 kpc da noi, assumendo rotazione piatta (R0 = 8,15 kpc, V0 = 236 km/s).
  La quota z nel CSV è quella del centro del fascio, non una misura della posizione del gas.
- **Rumore.** Il rumore segue la legge del radiometro fino a circa un minuto; oltre cala
  più lentamente, per le instabilità residue della banda.

## Scala in kelvin

La riduzione produce `r = P / P_riferimento − 1`, cioè il segnale in unità della potenza di
sistema. Se in `config.toml` è indicata la Tsys misurata con il metodo caldo/freddo
(sezione `[calibration]`), la temperatura d'antenna è `T_A = r × Tsys`: compare sull'asse
destro dei profili e in `profili_kelvin.csv`.

HI4PI fornisce temperature di brillanza. Per allinearle ai dati serve un fattore equivalente a
circa 648 K, contro i 372 K misurati: il rapporto, circa **0,57**, è l'efficienza complessiva
con cui l'antenna raccoglie il segnale del cielo. È un valore indicativo, perché dipende dal
modello del fascio e dal fatto che la calibrazione rappresenti le condizioni della sessione.

## Stima del puntamento dell'osservazione di esempio

L'elevazione a occhio era circa 50°. Partendo da quel valore, `--fit-pointing` indica
azimut 126° ed elevazione 58°. Azimut ed elevazione sono però in parte intercambiabili:
tenendo l'azimut a 132° si ottiene un accordo quasi identico con 57°.

| azimut, elevazione | correlazione con HI4PI |
|---|---|
| 132°, 55° | 0,957 |
| 132°, 56° | 0,968 |
| **132°, 57°** | **0,972** |
| 132°, 58° | 0,969 |
| 126°, 58° | 0,974 |

## Limiti: cosa non dicono questi dati

- **La scala in kelvin è approssimata:** si basa su una singola misura di Tsys, assunta
  costante per tutta la sessione.
- **Il confronto non è del tutto indipendente**, perché HI4PI serve anche a correggere il
  riferimento di banda.
- **Il puntamento stimato è un risultato di modello.** Con un fascio di circa 15° e una banda
  stimata dai dati ha un'incertezza di diversi gradi; va verificato con un inclinometro o con
  un transito del Sole. In una parabola offset l'elevazione del fascio **non** coincide con
  l'inclinazione del disco: va considerato l'angolo di offset.
- **Disturbi strumentali:** un gradino intermittente vicino a 1420,0 MHz è mascherato
  (`mask_mhz` in `config.toml`) e lascia tratti interpolati o residui nei profili. Fra circa le
  13:50 e le 14:55 resta un avvallamento a velocità positive (e in parte negative) che non è
  un segnale del cielo: l'intervallo è indicato in `suspect_times`, segnato nei grafici ed
  escluso dall'analisi della rotazione.
  Brevi cali di potenza vengono scartati (righe bianche nello spettro dinamico).
- **Dinamica ridotta:** nei dati di esempio i campioni a 8 bit hanno un rms di circa 1,5
  livelli: il guadagno 70 non saturava, ma lasciava inutilizzata gran parte della scala.
  Per le prossime sessioni conviene puntare a circa 10–20 livelli, controllando che non ci sia
  saturazione.

## Test

```bash
pip install -r requirements-dev.txt
python -m pytest
```

I test usano dati sintetici: non servono registrazioni né rete.

## Struttura

```
arghhi/
  sigmf.py      lettura dei metadati
  extract.py    IQ -> spettri (con cache)
  geometry.py   coordinate e velocità LSR
  reduce.py     calibrazione e profili
  hi4pi.py      survey di riferimento e fascio
  compare.py    confronto e stima del puntamento
  plots.py      figure
  sky.py        mappa del cielo
  analysis.py   analisi ulteriori
  mappe.py      archivio e mappe cumulative
  sessione.py   cartella di ogni osservazione
  archivia.py   compressione dei dati grezzi
  pubblica.py   materiale per GitHub
osservazioni/   configurazioni delle altre sessioni
mappe/          archivio e mappe cumulative
risultati/      grafici e dati pubblicati
config.toml     sito, puntamento, antenna, parametri
```

## Crediti e licenza

Progetto A.R.G.H. ([argh.space](https://argh.space), [wiki](https://wiki.argh.space)),
con il supporto di [ARI Reggio Emilia](https://www.arireggioemilia.it/home).
Autore: Paolo Marzi, IU4UCW.

Dati di riferimento: HI4PI Collaboration 2016, A&A 594, A116, distribuiti da CDS/VizieR.
Sfondo della mappa: ESA/Gaia/DPAC (DR3), immagine HiPS ottenuta con il servizio
[hips2fits](https://alasky.cds.unistra.fr/hips-image-services/hips2fits) del CDS (HiPS © CNRS/Université de
Strasbourg, licenza ODbL 1.0; la licenza MIT del repository non si applica a questo sfondo).
Posizioni degli oggetti: SIMBAD, CDS.
Librerie: NumPy, SciPy, Astropy, Matplotlib.

Licenza [MIT](LICENSE).
