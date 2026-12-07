# Calibrazione Tsys con carico 50 ohm (Y-factor)

Misura il rumore della sola catena ricevente (feed escluso), scollegando l'antenna
e collegando al suo posto un carico da 50 ohm a due temperature note. Non dipende
da giorno/notte ne' dal Sole, perche' l'antenna non e' collegata durante la prova.

## Prima di iniziare

Il SAWbird H1 e' montato vicino al feed, all'aperto: conviene quindi
preparare i due riferimenti di temperatura a casa (in due contenitori
isolanti/thermos) e portarli sul posto, invece di spostare il ricevitore.

- Due thermos/contenitori isolanti: uno con **acqua e ghiaccio** (0 degC =
  273.15 K), uno con **acqua calda** (40-50 degC circa; non bollente, per non
  rischiare guarnizioni/connettore) - piu' sono distanti le due temperature,
  piu' la misura e' precisa.
- Un termometro per misurare la temperatura reale dell'acqua appena prima di
  ogni prova (non fidarsi di quanto "dovrebbe" essere).
- Le impostazioni radio devono essere **identiche** a quelle usate nelle
  registrazioni vere: stesso guadagno (36 dB), stesso sample rate (2.4 Msps),
  stessa frequenza centrale, stesso bias-tee, stesso software (OnAir via
  SoapyRemote).
- Un sacchetto richiudibile per proteggere il carico/connettore dall'acqua e
  dalla condensa (tenendo il connettore fuori dall'acqua o ben sigillato).

## Procedura

1. **Scollega l'antenna**
   - Scollega il cavo dell'antenna/feed dall'ingresso del SAWbird H1 (il
     connettore lato feed, non quello lato SDR).

2. **Riferimento caldo**
   - Immergi il carico (nel sacchetto) nel thermos di acqua calda per un paio
     di minuti, cosi' si stabilizza alla temperatura dell'acqua.
   - Misura la temperatura reale dell'acqua con il termometro: e' il tuo
     **T_caldo** (in Kelvin: °C + 273.15).
   - Collega subito il carico al connettore del SAWbird e avvia una
     registrazione IQ (SigMF) breve in OnAir, 1 minuto basta - fai in fretta,
     perche' all'aperto si raffredda rapidamente. Segnati il nome del file:
     e' la registrazione "caldo".

3. **Riferimento freddo**
   - Scollega il carico e immergilo nel thermos di acqua e ghiaccio per
     almeno 5 minuti.
   - Misura la temperatura reale del bagno con il termometro: e' il tuo
     **T_freddo** (di solito vicinissima a 273.15 K se il ghiaccio non si e'
     ancora sciolto).
   - Ricollega rapidamente il carico ancora freddo allo stesso connettore e
     avvia subito un'altra registrazione IQ breve (stesse impostazioni):
     e' la registrazione "freddo".

4. **Richiudi**
   - Ricollega l'antenna/feed al suo posto.

5. **Compila i parametri**
   - Copia le due cartelle di registrazione (ognuna con i suoi file
     `.sigmf-meta`/`.sigmf-data`/`.cs8`) dentro `calibrazioni/raw_caldo/` e
     `calibrazioni/raw_freddo/`.
   - Apri `calibrazioni/parametri.toml` e inserisci le temperature misurate
     (in Kelvin) e la config della sessione da calibrare.

6. **Calcola Tsys**

   ```
   .venv\Scripts\python.exe calibrazioni\calcola_tsys.py calibrazioni\parametri.toml
   ```

   Lo script stampa la potenza media nella banda utile per le due
   registrazioni, il fattore Y = P_caldo / P_freddo e la Tsys risultante.

## Note

- Piu' le due temperature sono distanti, piu' la misura e' precisa (l'errore
  si amplifica quando Y e' vicino a 1). Acqua e ghiaccio (273 K) contro acqua
  calda (313-323 K) da' un salto di 40-50 K, piu' che sufficiente; ghiaccio
  secco (~195 K) al posto del ghiaccio normale, se disponibile, da' una
  misura ancora migliore.
- Se possibile ripeti la misura una seconda volta per controllare che il
  risultato sia stabile.
