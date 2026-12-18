# Riferimento della riga di comando

[English](../en/cli.md) | [README](../../README.it.md)

Si invoca come `circlepack ...` (script di console) oppure `python -m circlepack ...`.
Opzioni globali: `-h/--help`, `--version`.

```
circlepack {run,verify,bench,records,campaign,search,engine,refine} ...
```

`run`, `bench`, `records` e `verify` sono la pipeline di [method.md](method.md);
`campaign` la esegue su molti bersagli ([campaigns/README.md](../../campaigns/README.md))
e contiene il [monitor](#campaign-monitor); `search`, `engine` e `refine`
appartengono al lavoro su n grande e sui rettangoli a rapporto libero descritto
in [large-n.md](large-n.md).

## Scelta del contenitore (`run`, `bench`)

| Opzione | Significato |
|---|---|
| `--container NOME` | uno tra `circle, dodecagon, hexagon, nonagon, pentagon, polygon, quadrant, rectangle, regular_polygon, right_triangle, semicircle, square, triangle` (predefinito `square`) |
| `--param CHIAVE=VALORE` | parametro del contenitore, ripetibile; il valore è interpretato come JSON, ad esempio `--param height=0.5`, `--param k=7` |
| `--spec JSON_O_FILE` | specifica del contenitore come stringa JSON o percorso di un file JSON; ha la precedenza su `--container`. Si veda [containers.md](containers.md) |

Una tabella di record di Packomania viene associata automaticamente a `square`,
`circle`, `right_triangle`, `quadrant`, `semicircle`, ai k-goni regolari con
k = 5..17 (`pentagon`, ..., `regular_polygon --param k=K`, raggio circoscritto
1, rotazione predefinita) e a `rectangle` con base 1 e altezza 0.1, 0.2, ...,
0.8. I contenitori da `--spec` non hanno mai un record. La tabella deve essere
stata scaricata con [`records fetch`](#records); se manca, `run` stampa una
nota e salta il confronto, mentre `bench` si ferma con un errore.

## Opzioni di ricerca (`run`, `bench`)

| Opzione | Predefinito | Significato |
|---|---|---|
| `--starts N` | 32 | avvii indipendenti |
| `--workers N` | `min(10, cpu_count - 2)` | processi worker |
| `--seed S` | 0 | primo seme (l'avvio `i` usa il seme `S + i`) |
| `--hops N` | 20 | mosse di basin hopping per avvio |
| `--patience N` | nessuno | interrompe l'hopping dopo N mosse senza miglioramento |
| `--polish-method M` | `auto` | `auto`, `SLSQP`, `trust-constr`, `sparse`, `slp`, `fast` (`sparse` è un alias di `slp`); `auto` = SLSQP per n <= 60, SLP oltre; `fast` = SLP con avvio a caldo, da scegliere esplicitamente (vedi [large-n.md](large-n.md#rifinitura-e-raffinamento)) |
| `--nice N` | 10 | priorità (nice) del processo e dei worker |
| `--quiet` | disattivo | sopprime l'output di avanzamento |

## `run`

Ricerca multi-start per un singolo `n`.

```
circlepack run --n N [opzioni di contenitore e ricerca] [--out FILE_O_DIR]
```

`--out`: un file `.json` oppure una directory (predefinita `results/`); il nome
del file è `<tabella o custom>_n<N>.json`. Stampa il raggio migliore e, se la
tabella dei record è nella cache, il valore noto, lo scarto e i successi. L'avanzamento va su stderr.

```
$ circlepack run --container square --n 10 --starts 8 --workers 4 --hops 10 --quiet --out results/sq10.json
circlepack 0.1.0: n = 10 in square 1, 8 starts
[total 1.5s]
best r = 0.148204322565229  (seed 3)  known 0.148204322565000  gap -2.287e-13  hits 2/8
wrote results/sq10.json  [1.5s wall]
```

Altri esempi:

```bash
circlepack run --container rectangle --param height=0.5 --n 30
circlepack run --container regular_polygon --param k=7 --n 15
circlepack run --container square --n 300 --starts 8 --polish-method auto
circlepack run --spec '{"type": "polygon", "vertices": [[0,0],[3,0],[2,1],[0,1]]}' --n 10
```

## `verify`

```
circlepack verify FILE [FILE ...] [--tol TOL] [--exact] [--eps EPS]
```

| Opzione | Predefinito | Significato |
|---|---|---|
| `--tol` | 1e-12 | tolleranza della modalità float sul gioco minimo |
| `--exact` | disattivo | esegue anche il controllo razionale esatto |
| `--eps` | 1e-12 | modalità esatta: il raggio è ridotto a `r - eps` |

Stato di uscita 0 se ogni file è VALID, 1 altrimenti. Lo stesso verificatore
funziona in modo autonomo: `python circlepack/verify.py FILE --exact`. Si veda
[verification.md](verification.md).

## `bench`

Esegue `run` per un intervallo di `n` contro la tabella dei record del
contenitore (il contenitore deve averne una e la tabella deve essere nella
cache: `circlepack records fetch --tables NOME`).

```
circlepack bench [opzioni di contenitore e ricerca] [--n INTERVALLO] [--rtol RTOL] [--out DIR]
```

| Opzione | Predefinito | Significato |
|---|---|---|
| `--n` | `10-30` | intervallo o elenco, ad esempio `10-30` oppure `5,7,12` |
| `--rtol` | 1e-9 | tolleranza relativa per un "successo" |
| `--out` | `results/bench_<tabella>` | directory di output (un JSON per n più `summary.json`) |

Stampa una tabella Markdown (`n | known best | ours | gap | hits | s/start`),
segnalando `**NEW?**` quando il raggio supera il record di più di 1e-11 in
relativo; la segnalazione è solo uno stimolo a verificare, non una rivendicazione.

## `records`

Le tabelle di Packomania **non** sono distribuite con circlepack. Vengono
scaricate su richiesta in una cache locale e lette da lì.

```
circlepack records [list]                         # tabelle supportate e stato della cache
circlepack records fetch [--tables NOMI] [...]    # scarica nella cache
circlepack records show NOME [--n INTERVALLO] [--digits]  # stampa "n raggio" (predefinito n = 1-30)
circlepack records NOME [--n INTERVALLO]          # abbreviazione di `records show NOME`
circlepack records path                           # stampa la directory della cache
```

Nomi delle tabelle (codice Packomania tra parentesi): `square` (csq), `circle`
(cci), `right_triangle` (crt), `quadrant` (ccq), `semicircle` (csc),
`rectangle_0.1` ... `rectangle_0.8` (crc_100 ... crc_800), `pentagon` (cpt),
`hexagon` (chx), `heptagon` (chp), `octagon` (coc), `nonagon` (cno),
`decagon` (cdc), `hendecagon` (chd), `dodecagon` (cdd), `tridecagon` (ctd),
`tetradecagon` (crd), `pentadecagon` (cpd), `hexadecagon` (cxd),
`heptadecagon` (ced). Sono accettati sia i nomi sia i codici.

### `records fetch`

| Opzione | Predefinito | Significato |
|---|---|---|
| `--tables NOMI` | tutte | nomi o codici separati da virgole, ripetibile (`all` = tutte le tabelle) |
| `--force` | no | riscarica anche le tabelle già nella cache |
| `--delay S` | 2.5 | secondi tra due richieste; mai meno di 2 |
| `--offline-from DIR` | - | analizza pagine salvate in precedenza in `DIR` (`<codice>.html`, `<codice>_<pagina>.html` o la struttura del sito `<codice>/<pagina>`) invece di scaricarle |
| `--save-html DIR` | - | conserva anche una copia di ogni pagina scaricata |
| `--dest DIR` | cache | scrive in `DIR` invece che nella directory della cache |
| `--timeout S` | 30 | timeout di rete per richiesta |

Viene richiesta solo la pagina riassuntiva di ogni tabella (una richiesta per
tabella, ad esempio `https://www.packomania.com/csq/csq.html`), con uno
`User-Agent` che identifica circlepack. Gli errori di rete sono segnalati
tabella per tabella (codice di uscita 1) e non interrompono le altre tabelle; le
tabelle già nella cache vengono saltate.

**Posizione della cache**: `$CIRCLEPACK_DATA` se definita; altrimenti
`$XDG_CACHE_HOME/circlepack/records` (predefinito `~/.cache/circlepack/records`)
su Linux, `~/Library/Caches/circlepack/records` su macOS e
`%LOCALAPPDATA%\circlepack\Cache\records` su Windows.

**Struttura della cache**: un file `<codice>.json` per tabella, ad esempio
`csq.json`:

```json
{"format": "circlepack-records/1", "name": "square", "code": "csq",
 "source_url": "https://www.packomania.com/csq/csq.html",
 "retrieved_from": "https://www.packomania.com/csq/csq.html",
 "fetched_at": "2026-10-16T14:17:04+00:00", "table_last_update": "10-Sep-2026",
 "normalization": "square of side 1, [-1/2, 1/2]^2", "notes": [],
 "attribution": "...", "n_min": 1, "n_max": 9996, "count": 3147,
 "proven_optimal": [1, 2, ...], "radii": {"1": "0.500000000000", ...}}
```

I raggi sono conservati come stringhe con tutte le cifre stampate sul sito (12
o 30 decimali a seconda della tabella). Normalizzazioni applicate durante
l'analisi (elencate in `notes`): per le righe duplicate dello stesso n si tiene
il raggio maggiore (crt n = 166, 294; crc_100 n = 88); le righe n = 1 di cno e
cdc sono scartate perché incoerenti con la convenzione del raggio circoscritto 1
delle altre righe. `proven_optimal` elenca gli n il cui raggio è stampato in
grassetto sul sito.

Da Python:

```python
from circlepack.records import fetch_records, load_records, known_radius, load_table_meta

fetch_records(["square"])               # come la CLI; restituisce {nome: stato}
known_radius("square", 10)              # float, oppure None se n non è nella tabella
load_records("csq")[10]                 # stringa esatta come stampata
```

Una tabella mancante solleva `RecordTableMissing` ("record table X not found;
run `circlepack records fetch --tables X`").

```
$ circlepack records show square --n 2-4 --digits
2 0.292893218813
3 0.254333095030
4 0.250000000000
```

## `campaign monitor`

Un monitor a tutto schermo, in sola lettura, per un'esecuzione in corso (o
conclusa), nello stile dell'IDE Borland Turbo C++ / Turbo Pascal: desktop blu,
barra dei menu, finestra attiva con doppia cornice e ombre, finestre di
dialogo grigie con pulsanti verdi. Solo libreria standard (`curses`).

`DIR` può essere una cartella dell'uno o dell'altro tipo; il formato è
riconosciuto automaticamente:

| Esecuzione | Riconosciuta da | Che cosa si legge |
|---|---|---|
| `circlepack campaign run` | `state.sqlite` | lo stato SQLite (`mode=ro`), `campaign.log`, `best/<tabella>/<tabella>_n<N>.json` |
| `circlepack search local\|free\|edge` | `results.jsonl`, `state.json`, oppure `best/` + `elite/` | `results.jsonl` (in modo incrementale), `best/*.json` (quando un file cambia), `state.json` (heartbeat), `search.log` se l'output del driver è stato rediretto lì, il file dei riferimenti |

Per un'esecuzione di `search` le finestre mostrano le stesse cose, con queste
differenze. *Runner*: pid, heartbeat, worker previsti e unità in corso vengono
da `state.json`; un'esecuzione di un driver che non lo scriveva (prima della
0.2.0) viene mostrata lo stesso, con il pid dal file `pid`, l'heartbeat
dall'ultima scrittura di `results.jsonl` o `REPORT.md` e senza i dati sui
worker. *Campaign*: non ci sono priorità né budget (una ricerca gira finché
non la si ferma), quindi mostra il tipo di ricerca, i bersagli visitati, le
unità, il tempo di CPU, quanti bersagli sono sopra / pari / sotto il proprio
riferimento e le unità all'ora. *Results*: i bersagli sopra il riferimento di
più di 1e-9 relativo (la regola del driver, lo stesso conteggio di
`REPORT.md`), con il valore e il riferimento dell'esecuzione (raggio, densità
o `1 + risparmio`); non c'è la classe `MARGINAL` né la colonna Moki & Julio. I
bersagli non ancora visitati si conoscono solo se il file dei riferimenti è
leggibile: il percorso registrato in `state.json`, oppure `DIR/ref.json`.
*Verify* riscrive i centri grezzi come file di soluzione in una cartella
temporanea fuori da `DIR`, ricalcola il raggio ed esegue il verificatore in
virgola mobile e quello esatto (i difetti di bordo non sono disposizioni complete:
non si possono verificare né disegnare). *Stop* funziona per entrambi: crea
`DIR/STOP`.

```
circlepack campaign monitor DIR [--interval S] [--once | --plain] [--ascii] [--no-color]
                                [--sealed GLOB ...] [--weak ABS] [--marginal] [--mouse] [--width N]
                                [--fps F]
```

| Opzione | Predefinito | Significato |
|---|---|---|
| `--interval S` | 2 | periodo di aggiornamento; l'istogramma delle 24 h e le liste sigillate si rileggono ogni 30 s |
| `--once`, `--plain` | no | stampa un'istantanea testuale di tutti i pannelli ed esce (script, ssh) |
| `--ascii` | automatico | cornici e barre ASCII (automatico se il terminale non è UTF-8) |
| `--no-color` | no | monocromatico (rispetta anche `NO_COLOR`) |
| `--sealed GLOB` | vedi sotto | file che elencano i file dei migliori sigillati (un percorso per riga, relativo a `DIR` o assoluto); ripetibile |
| `--weak ABS` | 1e-10 | un candidato con guadagno assoluto `<= ABS` è mostrato attenuato come *weak* (la verifica esatta usa `r - 1e-12`) |
| `--marginal` | no | elenca anche le voci `MARGINAL` (il tasto `m` le alterna) |
| `--mouse` | no | clic per attivare una finestra o aprire un menu, rotellina per scorrere |
| `--width N` | terminale | `--once`: larghezza dell'output |
| `--fps F` | 8 | fotogrammi al secondo della finestra Simulation; 2 quando la finestra non ha il fuoco o il terminale l'ha perso; `0` = immagine finale statica |

Finestre (Tab/F6 cambia il fuoco, `1`-`5` ne sceglie una, frecce/PgUp/PgDn scorrono, F5 o `z` ingrandisce):

1. **Runner**: stato del driver (`RUNNING`, `STOPPING`, `STALE` = pid scomparso
   senza arresto pulito oppure nessun heartbeat da 5 min, `STOPPED`), pid, età
   dell'heartbeat, tempo di esecuzione ed età della campagna, worker obiettivo
   e in corso (e l'ultima riga `workers a -> b` del log), carico medio,
   MemAvailable, temperatura della CPU (hwmon `k10temp` Tctl, `coretemp` o una
   thermal zone; giallo sopra 80 °C, rosso sopra 90 °C, con sparkline), il blocco
   della sospensione di `systemd-inhibit`, lo spazio libero su disco (rosso
   sotto il 10%).
2. **Campaign**: una barra di avanzamento per priorità (`▓` fatto, `▒` in
   corso, `░` restante), avvii/budget, tempo CPU, bersagli coperti, riferimenti
   raggiunti, candidati/marginali, totali, avvii e ore CPU dell'ultima ora, una
   sparkline degli avvii per ora nelle ultime 24 h e una stima indicativa del
   tempo restante.
3. **Results**: le voci `RECORD CANDIDATE` (e `MARGINAL` con `m`) con il nostro
   raggio, i riferimenti Packomania e Moki & Julio, guadagno relativo e
   assoluto, ora del ritrovamento e indicatore `SEALED`; `s` cambia
   l'ordinamento (guadagno, ora, tabella). Una coppia `(tabella, n)` è sigillata
   se il suo file dei migliori compare in una lista sigillata (predefinito:
   `sealed/files-*.txt` in `DIR`, nella cartella madre e in quella sopra);
   `SEALED*` significa che il file è stato riscritto dopo la creazione della
   lista. Invio apre i dettagli (tutte le cifre, file, contenitore, lista
   sigillata) con un pulsante **Verify** che esegue in background il
   verificatore in virgola mobile ed esatto.
4. **Log**: la coda di `campaign.log` (`search.log` per un'esecuzione di
   `search`), colorata (candidati in verde, `MARGINAL` in giallo, cambi di
   worker in ciano, `[BELOW]` attenuato, errori in rosso); `f` attiva o
   disattiva lo scorrimento automatico.
5. **Simulation** (F4; ingrandita automaticamente se la finestra è piccola):
   una ricostruzione *illustrativa* della pipeline soft-to-rigid per un
   bersaglio con unità in corso (cambia ogni ~20 s; `[`/`]` o Sinistra/Destra
   per passare all'altro; se non c'è nulla in corso mostra gli ultimi NEW
   BEST). Disegna il contenitore esatto del bersaglio e i cerchi in Braille
   Unicode (2x4 punti per cella, pixel quadrati; `' . :` con `--ascii`) e
   mostra quattro fasi: *soft* (centri casuali, dischi sovrapposti, raggio
   piccolo), *inflate* (il raggio cresce mentre i centri passano dall'avvio
   casuale ai centri migliori, con due passi di repulsione economici per
   fotogramma; i cerchi sovrapposti sono rossi), *basin hopping* (un cerchio
   libero, di preferenza un rattler, salta nel suo buco) e *polish* (i
   contatti si chiudono, `r = r_best`), poi tiene ferma la configurazione
   migliore **reale** letta da `best/<tabella>/<tabella>_n<N>.json`, con i
   contatti cerchio-cerchio e con le pareti, i rattler (in magenta) e lo
   scarto da Packomania / Moki & Julio. La didascalia lo dichiara:
   *illustrative replay - real final configuration of ... ; workers' internal
   state is not visible* (lo stato interno dei worker non è visibile). `p`
   mette in pausa. I fotogrammi sono una funzione pura del tempo, calcolati
   solo quando servono; si ridisegnano soltanto le righe cambiate della
   finestra, e non si anima nulla mentre è aperto un menu o una finestra di
   dialogo o è ingrandita un'altra finestra.

Tasti: F1 aiuto, **F9 o F10** (oppure `.`/apice inverso, oppure Alt+lettera,
oppure Esc e poi la lettera) apre la barra dei menu, F2/F3/F4 attivano
Runner/Results/Simulation, F5 ingrandisce, F6 finestra successiva, Ctrl-R
aggiorna subito, Alt-X o `q` esce.

> Se F10 apre il menu del terminale, usa F9 o Alt+lettera. In GNOME Terminal
> si può disattivare in *Preferenze > Generale*, togliendo la spunta alla voce
> sul tasto acceleratore del menu (in inglese *"Enable the menu accelerator key
> (F10 by default)"*).

**Sola lettura.** In `DIR` non si scrive nulla. `state.sqlite` è aperto con
`mode=ro` (query brevi; la tabella dei bersagli si rilegge solo quando SQLite
segnala una modifica; un database bloccato viene riprovato al successivo
aggiornamento), il log e `results.jsonl` sono letti in modo incrementale,
REPORT.md non viene mai riscritto. L'unica scrittura è
*Run > Stop campaign* che, dopo una finestra di conferma, crea il file `STOP`:
il driver termina o abbandona le unità in corso ed esce in modo pulito. Il
monitor è leggero: misurato su una macchina a 16 thread molto carica, meno
dell'1% di un core con la finestra Simulation a 2 fps (senza fuoco), circa il 2%
con il fuoco a 8 fps e il 2,5-3% con la Simulation ingrandita su tutto lo
schermo 120x40 a 8 fps (con `--fps 0` si torna ben sotto lo 0,5%).

```text
  ≡   File   View   Results   Run   Help                                                camp 10:54
╔═[■]═══════════ Runner ═════════1═[↑]═╗░░┌────────────────────── Campaign ────────────────────2─┐░░
║Driver     ● RUNNING  pid 4242        ║░░│Pri progress                      starts/budget   done│░░
║Campaign   camp, 0 s old              ║░░│P1  ▓▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░     34/300     11.3%│░░
║Heartbeat  20 s ago                   ║░░│P2  ▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░░     10/150      6.7%│░░
║Driver up  2.0 h                      ║░░│P3  ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░      0/10       0.0%│░░
║Workers    target 4  running 2 (8 star║░░│Tot ▓▓▓▒░░░░░░░░░░░░░░░░░░░░░░░░░     44/460      9.6%│░░
║           last change 2 → 4 at 15:26 ║░░│▓ done ▒ in flight ░ left   P3 idle-only              │░░
║Load avg   3.50 2.25 1.00 /16         ║░░│Last hour  44 starts, 0.4 CPU-h/h (busy workers)      │░░
║MemAvail   8.0 GiB                    ║░░│Starts/h   ▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁█ max 44            │░░
║CPU temp   71.2°C k10temp Tctl        ║░░│           -24h                 now                   │░░
║Inhibit    sleep blocked by circlepack║░░│Remaining  ~3 worker-h of budget                      │░░
║Disk free  13.9 GiB (92.0%)           ║░░│ETA        ~47 min at 4.0 workers (budgets are upper b│░░
║State dir  /tmp/cpshot/runs/camp      ║░░│                                                      │░░
║Database   read-only, updated 10:54:54║░░│                                                      │░░
╚══════════════════════════════════════╝░░└──────────────────────────────────────────────────────┘░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
┌────────────────────── Results ─────────────────────3─┐░░┌───────────── Simulation ───────────5─┐░░
│Candidates 2  solid 1  weak 1  sealed 1  unsealed-soli│░░│csq n=2 [2/2]  final                  │░░
│[m] marginal hidden (0)  [s] sort gain  weak: abs gain│░░│r 0.292893 (100.0% of best)  contacts │░░
│table      n our r             rel.gain seal          │░░│               ⡏⠉⠉⡩⠋⠉⠙⢽               │░░
│csq        2 0.292893218813400  3.2e-04 SEALED        │░░│               ⡇⡠⠤⢇   ⣸               │░░
│cxx        2 0.292893218813400  1.4e-12 -       weak  │░░│               ⡏   ⢱⠒⠊⢸               │░░
│                                                      │░░│               ⣗⣄⣀⣠⣊⣀⣀⣸               │░░
│                                                      │░░│illustrative replay — real final best │░░
│                                                      │░░└──────────────────────────────────────┘░░
│                                                      │░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
│                                                      │░░┌──────────── Log (follow) ──────────4─┐░░
│                                                      │░░│10-16 15:27:00 unit 1 csq n=2: 10/10 s│░░
│                                                      │░░│10-16 15:28:00 unit 3 csq n=4: 20/20 s│░░
│                                                      │░░│10-16 15:29:00 unit 4 csq n=5: 10/10 s│░░
└──────────────────────────────────────────────────────┘░░└──────────────────────────────────────┘░░
░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░
 F1 Help  F9/F10 Menu  F4 Sim  F5 Zoom  F6 Next  Alt-X Exit  F2 Runner  F3 Results        follow 2s
```

## `search`

Il driver riprendibile per n grande, rettangoli a rapporto libero ed estremità
di strisce ([large-n.md](large-n.md#il-driver-di-ricerca)).

```
circlepack search local OUT --ref RIF.json [--tables CODICI] [--prio PRIO.json] [opzioni]
circlepack search free  OUT --ref DENSITA.json [opzioni]
circlepack search edge  OUT --ref RISPARMI.json [opzioni]
circlepack search refs  FILE [--tables NOMI] [--n A-B] | --free [--n A-B] | --edge [--rows A-B] [--defects A-B]
circlepack search export OUT DEST [--all]
```

| Tipo | Chiavi dei bersagli nel file dei riferimenti | Valore | Unità |
|---|---|---|---|
| `local` | `"tabella:n"`, ad es. `"crc_700:330"` (codici Packomania; ogni `crc_<h>` è il rettangolo `1 x h/1000`) | raggio | gara di ricotture compilate su semi e reticoli; 1 su 5 prosegue da una soluzione d'élite |
| `free` | `"n"` | densità | famiglie esagonali con vacanze, oppure salti da una soluzione d'élite |
| `edge` | `"profilo:k"`, ad es. `"01010:2"` (rientranze delle file all'estremità di una striscia, cerchi tolti) | `1 + risparmio` | estremità nuove e salti con accettazione a soglia |

Opzioni di esecuzione (`local`, `free`, `edge`):

| Opzione | Predefinito | Significato |
|---|---|---|
| `--ref FILE` | obbligatorio | JSON `{chiave: valore di riferimento}`; le chiavi sono i bersagli |
| `--tables CODICI` | tutte | `local`: solo questi codici Packomania |
| `--prio FILE` | nessuno | JSON `{chiave: peso}`: quota relativa delle unità |
| `--workers MIN:MAX` | `4:10` | processi worker; il numero segue il carico medio |
| `--reserve N` | 2 | CPU lasciate libere |
| `--unit S` | 60 | secondi per unità |
| `--near X` | 3e-4 | un bersaglio più vicino di così al riferimento, da sotto, riceve il triplo delle unità |
| `--nice N` | 15 | priorità (nice) dei worker |
| `--tmax C` | 200 | riduce i worker sopra questa temperatura della CPU |

`OUT` contiene `results.jsonl`, `best/`, `elite/`, `state.json`, `REPORT.md`,
`pid`, `lock`. Il log va sullo standard output: redirigilo in
`OUT/search.log` perché il monitor lo mostri. `touch OUT/STOP` oppure SIGTERM
ferma il driver dopo le unità in corso; lo stesso comando riprende. Due driver
non possono condividere una cartella (lock esclusivo).
`python scripts/search_driver.py ...` accetta gli stessi argomenti.

`search refs` scrive un file dei riferimenti: dalle tabelle Packomania
scaricate (`--tables`, per default tutte quelle in cache; `--n`, per default
da 201 in su), oppure una base di partenza per `free` (la migliore densità
esagonale in forma chiusa) o per `edge` (profili alternati, riferimento 1.0).
`search export` riscrive i file migliori di un'esecuzione `local` o `free`
come [file di soluzione](file-format.md), con il raggio ricalcolato dai
centri: per default solo i bersagli sopra il riferimento di più di 1e-9, con
`--all` tutti. Si controllano con `circlepack verify DEST/*.json --exact`.

```text
$ circlepack search refs refs.json --tables crc_500,ccq --n 60-61
wrote refs.json: 4 targets
$ circlepack search local run --ref refs.json --workers 2:2 --unit 5 > run.log
$ cat run.log
2026-12-18 12:58:02 start local: 4 targets, 0 units done, pid 1109348
2026-12-18 12:58:07 ccq:61 race NEW BEST 0.057337512219 rel -1.11e-15 [MATCH]
...
2026-12-18 12:58:31 stopped cleanly
$ circlepack search export run found --all
        ccq:61  0.057337512219286  ref 0.057337512219286  rel -1.110e-15  found/ccq_n61.json
...
```

## `engine`

```
circlepack engine [info | build]
```

`info` (predefinito) dice se il motore compilato di ricerca locale è
disponibile, quale libreria è caricata, con quali opzioni è stata compilata e
con quale compilatore; `build` la compila subito (stato di uscita 1 se non
riesce). All'installazione non si compila nulla; le variabili d'ambiente sono
in [large-n.md](large-n.md#il-motore-compilato).

```text
$ circlepack engine
compiled engine: available
  library    .../circlepack/_engine.so
  built_with -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared
  flags      -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared
  compiler   gcc
  source     .../circlepack/_engine.c
```

## `refine`

```
circlepack refine SOLUZIONE.json [SOLUZIONE.json ...] --author "Nome Cognome" [--digits 40] [--out DIR] [--name FILE.pck]
```

Raffina ogni soluzione a `--digits` cifre decimali a partire dal suo grafo dei
contatti e scrive `<nome>.pck` (riga 1 il raggio, riga 2 l'autore, poi una riga
`x y` per cerchio) e `<nome>.cert.json` accanto (o in `--out`). Il raggio
stampato è il raggio ammissibile esatto dei centri stampati, arrotondato per
difetto, ed è ricontrollato dal file scritto in aritmetica esatta: lo stato di
uscita è 0 solo se tutti i file passano. Il certificato riporta il numero di
contatti e di incognite, i rattler, quante cifre del raggio coincidono con la
soluzione delle equazioni di contatto e se il limite di esistenza è stato
dimostrato. `python scripts/refine_pck.py ...` accetta gli stessi argomenti.
