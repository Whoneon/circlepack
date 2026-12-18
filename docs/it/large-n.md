# n grande: ricerca locale, motore compilato, semi, rettangoli a rapporto libero

[English](../en/large-n.md) | [README](../../README.it.md)

La pipeline di [method.md](method.md) rilassa tutti gli `n` cerchi dopo ogni
mossa; oltre il centinaio di cerchi è questo a dominarne il costo, e un avvio
finisce dallo 0,1 all'1% sotto i migliori raggi noti. La versione 0.2.0
aggiunge un secondo modo di cercare, pensato per `n` nell'ordine delle
centinaia, e gli strumenti che gli stanno intorno. Tutto ciò che segue è
euristico: l'unica dimostrazione è il verificatore esatto
([verification.md](verification.md)).

| Parte | Modulo | Comando |
|---|---|---|
| Ricerca locale a raggio fissato (numpy) | `circlepack/localsearch.py` | - |
| La stessa in C, caricata con ctypes | `circlepack/_engine.c`, `cengine.py` | `circlepack engine` |
| Semi costruttivi, strisce di faglia, struttura | `seeds.py`, `faults.py`, `structure.py`, `seedrace.py`, `weakness.py`, `fingerprint.py` | `scripts/zigzag_scan.py`, `seed_screen.py`, `seed_hunt.py` |
| Driver riprendibile su molti bersagli | `driver.py` | `circlepack search` |
| Rettangoli a rapporto d'aspetto libero | `freerect.py`, `edges.py` | `circlepack search free`, `search edge`, `scripts/free_edges.py` |
| Rifinitura con avvio a caldo, raffinamento a 40 cifre | `fastpolish.py`, `refine.py` | `circlepack refine` |
| Monitor | `monitor*.py` | `circlepack campaign monitor` |

Le opzioni dei comandi sono in [cli.md](cli.md).

## Ricerca locale a raggio obiettivo fissato

Si fissa un raggio obiettivo `r_t` appena sopra il migliore noto e si porta a
zero l'energia di sovrapposizione

    E(X) = somma sulle coppie (2 r_t - d_ij)_+^2 + somma sulle pareti (violazione)_+^2

`E = 0` significa una disposizione valida di raggio `r_t`. `E` è una somma di
termini locali: una mossa richiede di rilassare solo il proprio intorno, con
tutto il resto congelato, e si giudica dalla differenza di energia locale. Il
costo di una mossa non cresce con `n`. Si provano due tipi di mossa
(`localsearch.anneal`):

- **cerchio nel buco**: un cerchio sovrapposto (estratto con probabilità
  proporzionale alla sua energia) o un cerchio vicino al buco salta in uno dei
  buchi più profondi; si rilassano le zone intorno al buco e al vecchio posto;
- **fusione locale**: una zona di raggio da 2,5 a 7 `r` intorno a un cerchio
  sovrapposto o a un buco viene scossa e rilassata.

Le mosse si accettano in modo avido oppure con la regola di Metropolis. Di
tanto in tanto si rilassano tutti i cerchi insieme, e alla fine la rifinitura
SLP sparsa (`circlepack.slp.polish_slp`) trasforma lo stato in un massimo
locale del raggio. Il raggio riportato è sempre `feasible_radius` dei centri
finali.

In numpy/scipy si fanno da 20 a 50 mosse al secondo: abbastanza per mostrare
che l'idea funziona, troppo poche per essere competitivi.

## Il motore compilato

`circlepack/_engine.c` è la stessa ricerca in C (989 righe, nessuna dipendenza
oltre a `libm`): una griglia di celle aggiornata in modo incrementale, liste
di coppie di Verlet con un margine, un L-BFGS sul posto (c'è anche FIRE, più
lento), differenze di energia calcolate esattamente dai termini che
coinvolgono i cerchi mossi, buchi letti da un reticolo fisso di punti sonda le
cui profondità si aggiornano solo intorno ai cerchi che si sono mossi,
accettazione avida / di Metropolis / a soglia con una temperatura che può
seguire la migliore energia, un budget di tempo o di mosse e un proprio
generatore di numeri casuali (stesso seme e stesso budget di mosse: stesso
risultato sulla stessa macchina e con la stessa compilazione).
`circlepack/cengine.py` lo carica con `ctypes`, che rilascia il GIL durante
ogni chiamata.

**All'installazione di circlepack non si compila nulla.** La wheel e l'sdist
contengono il sorgente C come dato del pacchetto e nessun binario. La libreria
viene compilata accanto a `cengine.py` la prima volta che serve, se c'è `gcc`
(o `$CC`), con un solo comando:

```bash
gcc -O3 -march=x86-64-v3 -ffp-contract=fast -fPIC -shared -o circlepack/_engine.so circlepack/_engine.c -lm
```

`circlepack engine` dice se è disponibile e come è stata compilata;
`circlepack engine build` la compila subito. Senza la libreria (nessun
compilatore, cartella del pacchetto non scrivibile, oppure `CIRCLEPACK_NO_C=1`)
ogni funzione di `cengine` esegue il codice numpy, con un `RuntimeWarning` se
una compilazione è stata tentata ed è fallita: stessa energia, circa cento
volte meno mosse al secondo.

| Variabile | Effetto |
|---|---|
| (predefinito) | `-march=x86-64-v3` (AVX2 + FMA) se la CPU lo supporta, altrimenti la base `-march=x86-64`: una libreria che si può copiare su un'altra macchina della stessa classe |
| `CIRCLEPACK_NATIVE=1` | `-march=native` (è anche la scelta sulle macchine non x86). Una libreria così non va copiata su una CPU più vecchia: termina con SIGILL |
| `CIRCLEPACK_NO_C=1` | non caricare mai la libreria |
| `CC` | compilatore (predefinito `gcc`) |

`_engine.so.tag`, accanto alla libreria, registra le opzioni con cui è stata
compilata; una libreria con un tag diverso dall'obiettivo corrente viene
ricompilata (oppure, senza compilatore, non viene caricata). Entrambi i file
sono prodotti di compilazione specifici della macchina: sono ignorati da git
ed esclusi dalle distribuzioni. Provato su Linux x86-64 con gcc (14.2).

```python
from circlepack import cengine as ce
from circlepack.localsearch import container_for

c = container_for("crc_300")                                   # codice della tabella Packomania -> contenitore
X, E, stats = ce.anneal_c(X0, r_target, c, seed=1, seconds=5.0)    # oppure moves=100000 (deterministico)
X, E = ce.relax_c(X0, r_target, c)                             # rilassamento globale
centres, info = ce.search("crc_300", 245, seed=0, ref=0.0181, seconds=60)   # un'unità intera
```

`ce.DEFAULTS` e `ce.SEARCH` documentano ogni parametro.
`scripts/engine_speed.py` misura le mosse al secondo rispetto al codice numpy.

### Un'unità di ricerca

Una ricottura economica si assesta nel bacino del proprio avvio in circa un
secondo, quindi il budget va a molti avvii invece che a una sola corsa lunga
(`cengine.search`): si rilassano al raggio obiettivo circa cento reticoli
tagliati, ciascuno viene ricotto per una frazione di secondo, sopravvive il
quarto migliore (per energia raggiunta, contando una volta sola le energie
uguali), per tre volte (dimezzamento successivo); ogni volta che un braccio
raggiunge energia zero lo stato viene conservato e il raggio obiettivo si alza
per tutti i bracci; i due candidati migliori ricevono la rifinitura SLP entro
un limite di tempo di CPU.

### Misure

Unità da 60 s su un core, solo avvii nuovi, 17 dicembre 2026 (un desktop
condiviso con altri lavori). Il "riferimento" è il miglior raggio pubblicato
per la cella a quella data; un'unità lo "supera" quando il suo raggio,
ricalcolato dai centri, è sopra il riferimento di più di 1e-9 relativo.

| | Unità sopra il riferimento |
|---|---|
| ricerca locale numpy, 4 bersagli (crt 216, ccq 220, crc_300 245, crc_700 330) x 6 semi | 1 su 24 |
| motore compilato, 12 bersagli (n = 215..400 in crt, ccq, csc e sei rettangoli) x 4 semi | 38 su 48 |

Mosse al secondo: sulla macchina carica di quel giorno la ricerca locale numpy
ne faceva da 20 a 30 e il motore compilato circa 100 volte tante; lo stesso
rapporto di laboratorio riporta 50 volte rispetto al ripiego numpy interno a
`cengine`. Rimisurato per questa versione sullo stesso desktop a riposo
(`anneal_c` dagli stessi avvii, 6 secondi di CPU, i quattro bersagli della
prima riga): da 4.500 a 5.300 mosse al secondo compilato, da 44 a 52 con
`CIRCLEPACK_NO_C=1`.

## Semi costruttivi

Come sono fatte le buone disposizioni per n = 120..600
(`circlepack.structure`): un solo grano esagonale contiene dall'85 al 90% dei
cerchi, le sue file sono parallele a una parete rettilinea, è deformato in
modo uniforme perché un numero intero di file copra il contenitore, e
all'interno non ci sono vacanze. `seeds.py` costruisce punti di partenza di
questo tipo al raggio obiettivo (sovrapposizione nulla dentro il grano) e
corregge il numero di cerchi fino a esattamente `n`:

- **reticoli deformati** per i rettangoli: file a contatto e distribuite sullo
  spazio disponibile, oppure una fila in più di quante ne entrino, pagata con
  spazi dentro le file;
- **strisce di faglia a zig-zag** (`faults.py`): faglie di scorrimento lungo le
  linee compatte, disposte da parete a parete, una costruzione esatta che fa
  entrare una fila in più a un costo minore della deformazione;
  `scripts/zigzag_scan.py` ne confronta la capacità con ogni cella rettangolare
  di un file di riferimenti (una cella in cui la costruzione contiene già `n`
  cerchi al raggio di riferimento è una disposizione migliore per sola
  aritmetica, senza ricerca);
- **reticoli allineati alle pareti e gusci** per gli altri contenitori (i gusci
  seguono un arco di cerchio).

`seedrace.race(..., starts="mixed")` assegna metà dei bracci di un'unità di
ricerca ai semi migliori e metà ai reticoli tagliati. Sull'insieme di 12
bersagli con 3 semi, unità da 60 s: solo reticoli, 27 unità su 36 sopra il
riferimento; solo semi, 31 (falliscono nel semicerchio); misto, 29, meglio dei
reticoli in 19 unità e peggio in 7, con un seme vincitore in 23 su 36. Su 24
celle casuali il misto supera 15 riferimenti e i reticoli 12. Per questo
`race_mixed` è l'unità nuova del driver.

`scripts/seed_screen.py` rilassa i semi di ogni cella di un file di
riferimenti (circa un secondo per cella): l'energia del migliore ha previsto
l'esito di un'unità meglio di qualunque cosa calcolata dai soli raggi
(`weakness.py` documenta quei segnali e quanto valgono: poco). `--harvest`
rifinisce e verifica le celle il cui seme si rilassa già a energia zero.
`scripts/seed_hunt.py` esegue unità con semi su celle scelte.
`fingerprint.py` contiene chiavi strutturali economiche (`family`,
`coarse_family`, `dissimilarity`) per capire se due stati sono la stessa
struttura.

## Il driver di ricerca

`circlepack search local OUT --ref refs.json` esegue unità su tutti i bersagli
di un file di riferimenti finché non viene fermato. Ogni unità conclusa
aggiunge una riga a `OUT/results.jsonl`; `best/` contiene la migliore soluzione
di ogni bersaglio ed `elite/` fino a sei buone soluzioni distinte. I bersagli
si visitano a partire dai meno esplorati; quelli quasi raggiunti (più vicini
di `--near` al riferimento, da sotto, dopo tre unità) ricevono il triplo delle
unità, e `--prio` assegna pesi per bersaglio. Un'unità nuova è
`seedrace.race_mixed`; un'unità su cinque, quando un bersaglio ha soluzioni
d'élite, è una lunga ricottura compilata di una di esse a un raggio appena
sopra il migliore. Senza il motore compilato le unità sono quelle numpy.

```bash
circlepack records fetch --tables ccq,crc_700                    # una volta: i raggi pubblicati
circlepack search refs refs.json --tables ccq,crc_700 --n 201-400   # {"ccq:201": 0.0323..., ...}
nohup circlepack search local runs/big --ref refs.json --workers 2:6 > runs/big/search.log 2>&1 &
circlepack campaign monitor runs/big                             # per seguirlo (sola lettura)
touch runs/big/STOP                                              # arresto: prima finiscono le unità in corso
circlepack search export runs/big found/                         # bersagli sopra il riferimento -> file di soluzione
circlepack verify found/*.json --exact
```

(Prima `mkdir -p runs/big`, se il log viene rediretto lì.) I worker girano a
bassa priorità; il loro numero segue il carico medio tra `MIN:MAX`, scende a
uno quando la memoria scarseggia, a zero a batteria, e di uno sopra `--tmax`
gradi. I file in `best/` sono centri grezzi con il valore calcolato dal
driver: **nulla è un risultato finché `search export` non lo ha riscritto come
file di soluzione e `verify --exact` non lo ha accettato.**

In una campagna del dicembre 2026 (questo driver su due macchine, più gli
esperimenti che vi hanno condotto) la migliore disposizione che avevamo era
sopra il miglior raggio pubblicato in 1.144 delle 1.559 celle con n > 200
visitate nelle tabelle Packomania ccq (n = 201..600), crt (201..299), csc
(201..250) e da crc_200 a crc_800 (201..437). Ciascuna delle 1.144
disposizioni supera il verificatore esatto. Sono state inviate al curatore
di Packomania e sono **in attesa di accettazione**: non rivendichiamo alcun
record prima che vi compaiano, e invii precedenti di altri potrebbero essere
già migliori in alcune celle.

## Rettangoli a rapporto d'aspetto libero

`freerect.py` tratta il problema senza pareti fissate: cerchi unitari, il
rettangolo è quello che serve ai centri, si massimizza la densità (Packomania
`crc_var`). Le migliori disposizioni note sono quasi tutte pezzi di un
reticolo esagonale con qualche vacanza, perciò la ricerca enumera le
disposizioni esagonali in forma chiusa con almeno `n` siti (`families`),
toglie i cerchi in eccesso, rilassa e sposta le vacanze con il basin hopping;
`polish_free` è un LP sequenziale su centri e lati.

`edges.py` sfrutta la struttura ancora di più: una striscia esagonale è rigida
al proprio interno, quindi ciò che accade a un'estremità non dipende né dalla
sua lunghezza né dall'altra estremità. Togliere `k` cerchi vicino a
un'estremità e ridisporre gli altri permette alla parete laterale di rientrare di
un *risparmio*. `circlepack search edge` ottimizza una volta sola il risparmio
di ogni coppia (profilo delle file, `k`); `scripts/free_edges.py` compone poi,
per tutti gli `n` insieme, la migliore striscia da due estremità con sola
aritmetica, la rifinisce per intero e la verifica in modo esatto.

```bash
circlepack search refs free.json --free --n 10-500        # base: la migliore densità esagonale in forma chiusa
circlepack search free runs/free --ref free.json          # oppure un tuo file {"n": densità}
circlepack search refs ends.json --edge --rows 3-12 --defects 1-3
circlepack search edge runs/ends --ref ends.json
python scripts/free_edges.py --ref free.json --out found-free runs/ends/elite
```

`circlepack records fetch` non scarica la tabella `crc_var`: il file dei
riferimenti di un'esecuzione libera lo fornisci tu (`{"n": densità}`), oppure
si usa la base qui sopra. Nella campagna del dicembre 2026, 36 delle 491 celle
con n = 10..500 sono risultate più dense dei valori pubblicati (n = 121..499;
24 dalla libreria delle estremità, 12 dalla ricerca per famiglie), ciascuna
verificata in modo esatto; sono state inviate insieme alle altre e sono
anch'esse in attesa.

## Rifinitura e raffinamento

`fastpolish.polish_fast` è la rifinitura SLP con LP avviati a caldo (tramite
l'HiGHS incluso in SciPy >= 1.15; altrimenti ripiega su `linprog`), Newton
sulla base dell'LP e un arresto sulle condizioni KKT. Nel rifinire uno stato
già vicino a un massimo locale è da 2 a 6 volte più veloce di `polish_slp`,
con lo stesso raggio entro 1e-14 per n <= 200; per n >= 300 i due possono
finire in punti stazionari leggermente diversi (su 18 casi: 9 sotto
`polish_slp` di 7e-12..3e-7, 4 sopra fino a 1e-4). Va **scelta
esplicitamente** (`--polish-method fast`, `polish(method="fast")`): dentro la
pipeline di ricerca la rifinitura non è il collo di bottiglia (8 corse
appaiate con n = 80..200: dall'1% più lenta al 12% più veloce nel complesso; 7
sono finite allo stesso raggio entro 1e-14, una 3e-6 più in basso), quindi
`auto` e il driver restano su `polish_slp`. Per un candidato finale conviene eseguirle entrambe e tenere il
raggio maggiore.

`circlepack refine SOLUZIONE.json --author "Nome Cognome"` porta una soluzione
a 40 cifre: `polish_fast`, il grafo dei contatti, Newton sulle equazioni di
contatto con residui in aritmetica intera a virgola fissa, poi il raggio
ammissibile esatto dei centri *stampati*, arrotondato per difetto e
ricontrollato dal file scritto in aritmetica razionale. Le pareti irrazionali
(poligoni regolari, l'ipotenusa del triangolo rettangolo) sono racchiuse in
intervalli razionali e si usa l'estremo sfavorevole. Per grafi dei contatti
quadrati e non singolari un limite di Newton-Kantorovich dimostra inoltre che
nelle vicinanze esiste una soluzione esatta delle equazioni di contatto.
Risultato: `NOME.pck` (raggio, autore, una riga `x y` per cerchio: il formato
di Packomania) e `NOME.cert.json`.

## Note di ricerca

[docs/research/LITERATURE.md](../research/LITERATURE.md) (metodi della
letteratura e di altri detentori di record) e
[docs/research/DESIGN.md](../research/DESIGN.md) (misure sulle politiche di
ricerca: regole di accettazione, miscele di mosse, perturbazioni, scambio di
repliche, ciò che non ha funzionato) sono gli appunti del lavoro del dicembre
2026, in inglese. Sono conservati come sono stati scritti: i nomi di file che
vi compaiono si riferiscono all'albero di lavoro di quella settimana, e la
maggior parte del codice sperimentale che descrivono non fa volutamente parte
del pacchetto.
