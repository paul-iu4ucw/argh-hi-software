# Procedura per una sessione di osservazione "live"

Guida operativa passo-passo per seguire una sessione di drift scan dall'avvio alla pubblicazione
definitiva, con gli accorgimenti imparati gestendo la sessione del 7-8/12/2026. Per la
descrizione delle funzionalità (formati, opzioni, perché delle scelte) vedi `README.md`; qui ci
sono solo i comandi giusti, nell'ordine giusto.

## 1. Avvio sessione

1. Crea `osservazioni/<data>.toml` (copialo da una sessione precedente simile). Il puntamento
   nominale (`[pointing]`) può essere impreciso (anche di 10° in azimut, 6° in elevazione): serve
   solo da punto di partenza per la ricerca automatica, non deve essere esatto.
2. Avvia il task pianificato di Windows che lancia, ogni 30-60 minuti:
   ```
   python -m arghhi.live --config osservazioni/<data>.toml
   ```
   Legge da solo dalla cartella delle registrazioni di OnAir (mai da `raw/` del repo, mai
   spostando o cancellando nulla lì) e pubblica su `origin/live`. Non serve nessun intervento
   finché la sessione è in corso.

## 2. Liberare spazio durante la sessione (ogni ~12h)

```
python -m arghhi.archivia raw -c osservazioni/<data>.toml --cancella
```
(dopo aver copiato in `raw/` i file che vuoi archiviare). Scrive blocchi ZIP da 10 GB verificati
su `D:\` (o `ARGH_ARCHIVE_DIR` se impostata), cancellando i raw di ogni blocco subito dopo la
verifica.

**Se il comando si interrompe** (es. un lock temporaneo di Windows appena dopo la lettura di un
file, prima del `--cancella` c'era successo): rilancialo **subito**, senza toccare `raw/` nel
frattempo. I blocchi già scritti vengono solo riverificati, non rifatti. Se invece lasci passare
tempo (o cambi il contenuto di `raw/`) prima di rilanciare, il programma non riconosce più il
lotto interrotto come lo stesso e ne crea uno nuovo con un nome diverso: non si perde niente, ma
i file del blocco interrotto restano duplicati tra le due cartelle su `D:\` (succede soprattutto
se il lock si ripresenta più volte: il retry automatico ora copre quasi tutti i casi).

`arghhi.live` non risente mai di questo: legge dalla cartella di OnAir, non da `raw/`.

## 3. Controllare lo stato / rielaborare a mano durante la sessione

```
python -m arghhi raw --sessione <id> -c osservazioni/<data>.toml --fit-pointing
```

Usa **sempre `--sessione <id>`** esplicito (es. `20261207-1602`) quando la sessione è già
iniziata e conosci l'id: così il programma ritrova la cartella giusta in `output/` per id,
indipendentemente da cosa c'è in quel momento in `raw/` (anche se è vuota o parziale, perché nel
frattempo hai archiviato). Senza `--sessione`, se `raw/` contiene solo una parte della sessione,
il programma può calcolare un id sbagliato partendo dal primo file rimasto: da evitare.

Se vuoi evitare di rifare l'estrazione FFT (lenta), puoi copiare prima gli `.npz` già estratti da
`live_cache/<id>/spettri/` dentro `output/<id>/spettri/`: verranno riconosciuti come già in
cache. Utile solo la primissima volta che lanci la pipeline principale su una sessione già
seguita da `arghhi.live`.

**Non rinominare mai a mano le cartelle dentro `output/`**: il programma le ritrova per id
(`AAAAMMGG-HHMM` all'inizio del nome) leggendo `sessione.key_of()`; se il nome non inizia più con
l'id giusto, la cache per quella sessione diventa irraggiungibile (va rinominata a mano per
recuperarla, facendo attenzione a rimettere l'orario di inizio vero, non quello di un
sottoinsieme di dati).

## 4. Fine registrazione

1. Ultima archiviazione per svuotare `raw/`: `python -m arghhi.archivia raw -c
   osservazioni/<data>.toml --cancella`.
2. Puntamento definitivo: `python -m arghhi raw --sessione <id> -c osservazioni/<data>.toml
   --fit-pointing`.
3. (Facoltativo) aggiorna `az_deg`/`el_deg` nel `.toml` col risultato trovato, poi rilancia senza
   `--fit-pointing`.
4. Pubblica: `python -m arghhi raw --sessione <id> -c osservazioni/<data>.toml --aggiungi-mappa`.
5. Rimuovi il task pianificato della sessione finita.

## Cose da sapere (per chi riprende in mano il progetto)

- `arghhi.live` stima il puntamento in autonomia (ricerca a griglia contro HI4PI), senza mai
  fidarsi del nominale: lo accetta solo sopra una soglia di correlazione (`--soglia-correlazione`,
  default 0,9) e non sul bordo della griglia di ricerca — la stessa soglia con cui
  `--fit-pointing` della pipeline principale riporta un risultato. Non c'è un controllo più severo
  di "quanto è marcato il picco" o "quanto è stabile nel tempo": i dati pubblicati sul ramo `live`
  sono provvisori, non l'archivio definitivo, quindi non serve. L'unica protezione rimasta: il
  puntamento pubblicato non peggiora mai (una stima successiva lo sostituisce solo se la
  correlazione non è inferiore).
- `extract()` (pipeline principale) e `arghhi.live` includono sempre tutti gli spettri già in
  cache per la sessione, anche se il file raw corrispondente è stato cancellato nel frattempo
  (per fare spazio): non serve più preoccuparsi dell'ordine tra archiviazione ed elaborazione.
