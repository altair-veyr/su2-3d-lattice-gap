# T4 — coda SU(2), toro 3³ (T4 — SU(2) tail, torus 3³)
*English version below: [English version](#english-version)*

GPT, 27 novembre 2026, prosecuzione del codice Opus. Risultati e limiti in
[results/T4-su2-tail.md](../results/T4-su2-tail.md). Nessun pacchetto aggiunto.

## Metodo

`tail.py --mode hybrid` mantiene la compressione P di `su2-beta/extended.py`
(112, 21, 21, 0 stati nei quattro settori). Per C = QBQ si separano
Q₁ = gusci espliciti e Q₂ = complemento. La decomposizione della traccia cubica dà

    Tr B³ = Tr H³ + 3 Tr(HXX*) + 3 Tr(CX*X) + Tr C³,
    Tr(CX*X) ≤ (Tr C³)^(1/3) Tr(XX*).

Si maggiora Tr C³ usando i blocchi Q₁/Q₂: traccia cubica esplicita,
termine misto controllato da Cauchy–Schwarz, Hölder e momento ALT solo su Q₂.
Non si usa più il termine ||C|| derivato dal momento ALT di ordine 2.
Il fattore magnetico ALT rimane sul complemento: non è eliminato interamente.
Le righe di perdita verso i primi gusci sono sommate esplicitamente;
il resto usa il peso elettrico massimo r^E₂.

`--exact` sostituisce gli elementi tra stati rappresentabili come prodotti di
loop con il motore `strands.py`/`strand_states.py`: fusione delle facce in regioni
e contrazione dei proiettori di Haar. Gli stati astratti usano ancora i
maggioranti di `extended.py`. «Exact» si riferisce alla formula magnetica,
non ad aritmetica esatta senza code o arrotondamenti.

I gusci usati sono `8/7/7/6,8`, le righe neutre E=8 e quelle cariche E=7,
con enumerazione elettrica fino a 14. Il vuoto mantiene E=8,10 di T2.
`delta_hi_old` usa il vecchio trattamento della coda **con lo stesso motore
magnetico attivo**; non è il numero di T2 originale.

## Riproduzione sulla workstation

Dalla cartella `~/gap_haldene/su2-tail`, con i file di `su2-beta` disponibili
tramite PYTHONPATH, incluso il già compilato `electric.so` di T2
(sulla workstation esistono anche copie identiche dei moduli):

```bash
export PYTHONPATH=../su2-beta
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 5 ../.venv/bin/python tail.py --exact --beta 1.5 1.75 2 \
  --shells 8/7/7/6,8 --rows 8 --processes 12
nice -n 5 ../.venv/bin/python tail.py --exact --interval --beta 1.5 \
  --shells 8/7/7/6,8 --rows 8 --processes 12
nice -n 5 ../.venv/bin/python test_strands.py 1.5 12
```

Ridurre `--processes` se si condividono i 12 processori con altri calcoli.
Il main-guard è in fondo al file, dopo `hybrid` e le funzioni di riga:
non presenta più il problema di ordine segnalato nel passaggio di consegne.

## Aritmetica e limiti

Il double misura il guadagno; il wrapper restituisce il valore centrale delle
contrazioni e non propaga la loro radius. Non è un certificato.
Con `--interval` si usano gli intervalli interi a 48 cifre di T2, pesi elettrici
controllati e cubo verificato per il maggiorante della radice cubica.
Il motore magnetico continua a contrarre in binary64: aggiunge una radius
`GAMMA=2^-40` volte la contrazione assoluta, più la coda degli spin omessi
entro il cutoff magnetico. La scelta dei cutoff usa float con maggiorazioni.
È quindi una certificazione numerica condizionata alla validità di queste
stime di errore, del ricoppiamento e dei maggioranti ereditati; non una
formalizzazione o una contrazione interamente in aritmetica razionale.
Il test confronta le formule note e i limiti di Cauchy–Schwarz; non prova da
solo tutte le nuove identità del motore.

Accesso in questa sessione: `ssh -F ~/.ssh/config -o BatchMode=yes workstation`;
la configurazione SSH globale locale aveva permessi rifiutati da OpenSSH.
Nessuna configurazione di sistema o servizio è stata modificata.

---

## English version

# T4 — SU(2) tail, 3³ torus

GPT, 27 November 2026, continuation of the Opus code. Results and limits in
[results/T4-su2-tail.md](../results/T4-su2-tail.md). No package added.

## Method

`tail.py --mode hybrid` keeps the P compression of `su2-beta/extended.py`
(112, 21, 21, 0 states in the four sectors). For C = QBQ one separates
Q₁ = explicit shells and Q₂ = complement. The decomposition of the cubic trace gives

    Tr B³ = Tr H³ + 3 Tr(HXX*) + 3 Tr(CX*X) + Tr C³,
    Tr(CX*X) ≤ (Tr C³)^(1/3) Tr(XX*).

One bounds Tr C³ using the Q₁/Q₂ blocks: explicit cubic trace,
mixed term controlled by Cauchy–Schwarz, Hölder and ALT moment only on Q₂.
The term ||C|| derived from the order-2 ALT moment is no longer used.
The ALT magnetic factor remains on the complement: it is not eliminated entirely.
The loss lines towards the first shells are summed explicitly;
the remainder uses the maximum electric weight r^E₂.

`--exact` replaces the entries between states representable as products of
loops with the `strands.py`/`strand_states.py` engine: fusion of faces into regions
and contraction of the Haar projectors. Abstract states still use the
upper bounds of `extended.py`. «Exact» refers to the magnetic formula,
not to exact arithmetic without tails or roundings.

The shells used are `8/7/7/6,8`, the neutral rows E=8 and the charged ones E=7,
with electric enumeration up to 14. The vacuum keeps E=8.10 of T2.
`delta_hi_old` uses the old treatment of the tail **with the same magnetic engine
active**; it is not the original T2 number.

## Reproduction on the workstation

From the folder `~/gap_haldene/su2-tail`, with the files of `su2-beta` available
through PYTHONPATH, including the already compiled `electric.so` of T2
(on the workstation identical copies of the modules also exist):

```bash
export PYTHONPATH=../su2-beta
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 5 ../.venv/bin/python tail.py --exact --beta 1.5 1.75 2 \
  --shells 8/7/7/6,8 --rows 8 --processes 12
nice -n 5 ../.venv/bin/python tail.py --exact --interval --beta 1.5 \
  --shells 8/7/7/6,8 --rows 8 --processes 12
nice -n 5 ../.venv/bin/python test_strands.py 1.5 12
```

Reduce `--processes` if the 12 processors are shared with other computations.
The main guard is at the bottom of the file, after `hybrid` and the row functions:
it no longer has the ordering problem reported in the handover.

## Arithmetic and limits

The double measures the gain; the wrapper returns the central value of the
contractions and does not propagate their radius. It is not a certificate.
With `--interval` one uses the 48-digit integer intervals of T2, controlled
electric weights and a cube verified for the upper bound of the cube root.
The magnetic engine still contracts in binary64: it adds a radius
`GAMMA=2^-40` times the absolute contraction, plus the tail of the omitted spins
within the magnetic cutoff. The choice of cutoffs uses floats with upper bounds.
It is therefore a numerical certification conditional on the validity of these
error estimates, of the recoupling and of the inherited upper bounds; not a
formalization or a contraction entirely in rational arithmetic.
The test compares the known formulas and the Cauchy–Schwarz bounds; it does not prove
by itself all the new identities of the engine.

Access in this session: `ssh -F ~/.ssh/config -o BatchMode=yes workstation`;
the local global SSH configuration had permissions refused by OpenSSH.
No system configuration or service was modified.
