# Mappe

Qui si accumulano le osservazioni. I dati grezzi (decine di GB) non servono più: di ogni
osservazione si conserva un solo file CSV di poche decine di kB in [`dati/`](dati/).

## Aggiungere un'osservazione

```bash
python -m arghhi raw -c config.toml --aggiungi-mappa
```

Scrive `dati/<data-ora>.csv` e rigenera le mappe. Rielaborare la stessa osservazione
sostituisce il suo file, senza creare doppioni.

Per togliere un'osservazione si cancella il suo file e si lancia `python -m arghhi.mappe`.
Per contribuire con la propria stazione basta aggiungere il file in `dati/` con una pull request.

## Le mappe

| File | Contenuto |
|---|---|
| `mappa_cielo.png` | intensità integrata sul cielo in coordinate galattiche |
| `mappa_longitudine_velocita.png` | velocità del gas al variare della longitudine, vicino al piano |
| `mappa_galassia.png` | la Galassia vista dall'alto, con distanze cinematiche |
| `mappa_riferimenti.png` | orientamento: zone osservate, oggetti noti e costellazioni |
| `osservazioni.csv` | elenco generato automaticamente |

In grigio le zone non ancora osservate. Nella vista dall'alto, in nero tratteggiato le zone
guardate dal fascio ma senza un dato affidabile (velocità fuori dall'intervallo valido): non
significa che lì non ci sia idrogeno. Limiti: fascio di circa 15° (con una parabola da 1 m),
rotazione galattica assunta piatta e, dentro l'orbita del Sole, due distanze possibili per la
stessa velocità.

## Osservazioni presenti

| Data | Puntamento (az, el) | Note |
|---|---|---|
| 21/11/2026 | 295°, 56° (stimato; nominale 285°, 60°) | spettri recuperati dalla prima analisi; escluso il primo file; Tsys 207 K **normalizzata**, non misurata |
| 29/11/2026 | 132°, 57° (elevazione stimata) | Tsys 372 K misurata; intervallo 13:50-14:55 scartato |

**Scala in kelvin.** Il 21/11 non c'è una misura di Tsys utilizzabile: si è scelto il valore
(207 K) che dà la stessa efficienza d'antenna del 29/11 rispetto a HI4PI (circa 0,57). Le due
sessioni sono quindi confrontabili, ma la scala del 21/11 dipende dalla survey e non è una
misura indipendente. L'origine del valore è nell'intestazione di ogni file (`tsys_origine`).

## Orientarsi

![Oggetti di riferimento](mappa_riferimenti.png)

Gli oggetti segnati **non sono stati rivelati** da queste misure: servono solo a capire dove si
trovano le zone osservate. Le distanze sono valori indicativi di letteratura.

## Formato dei file

Righe iniziali `# chiave: valore` con strumento e puntamento, poi una riga per profilo:

| Colonna | Significato |
|---|---|
| `ora_utc` | istante centrale della media |
| `l_deg`, `b_deg`, `ra_deg`, `dec_deg` | direzione del centro del fascio |
| `qualita` | `ok` oppure `disturbato` (escluso dalle mappe) |
| `v-200` … `v200` | temperatura d'antenna (K) alla velocità LSR in km/s; vuoto = non misurata |

Per confrontare strumenti diversi serve la Tsys misurata (caldo/freddo): senza, il programma
non aggiunge l'osservazione. Strumenti con efficienze diverse danno comunque scale diverse; il
valore `efficienza` nell'intestazione permette di tenerne conto.
