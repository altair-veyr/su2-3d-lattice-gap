# T4 rigoroso — coda SU(2) 3³, aritmetica con raggio d'errore dimostrato

Copia di `su2-tail/` (originali non toccati) che chiude il problema 1 del referee R5
(`GAMMA = 2^-40` non giustificato) e i punti minori 2 e 3. Scelta: via (b) per la
contrazione magnetica (propagazione medio-raggio con bound a priori di Higham, nel codice
stesso) e via (a) per la coda omessa (Fraction esatte con maggioranti razionali).
File cambiati: `strands.py`, `tail.py`, `test_strands.py`; `strand_states.py` invariato.

## Cosa è stato cambiato

1. **Contrazione (`strands.contract`, `network_value`).** Ogni tensore è una coppia
   (mid, rad), `|esatto − mid| ≤ rad` entrata per entrata. Per una tensordot su n termini:

       |fl(a·b) − A·B| ≤ γ_n |a||b| + |a| rb + ra |b| + ra rb = |a|(rb + g|b|) + ra(|b| + rb),

   con γ_n = nu/(1−nu) ≤ 1.02 nu, u = 2^-53 (Higham, Lemma 3.5/Thm 3.1: vale per qualunque
   ordine di sommazione, con o senza FMA, quindi per BLAS). Il membro destro è calcolato
   in binary64 solo con quantità non negative (2 tensordot, 2 somme, 1 prodotto), quindi con
   errore relativo ≤ γ_{n+4}; il raggio calcolato è moltiplicato per `1 + 2(n+5)u` e
   sommato a `1e-300(n+8)` (underflow): ciò domina l'errore del calcolo del raggio. Stessa
   regola per `trace` (n = dimensione) e prodotto esterno (n = 1). Tensori con n·u ≥ 0.005
   sono rifiutati da un `assert`. Non c'è più nessuna costante GAMMA né rete assoluta parallela.
2. **Dati iniziali.** Le matrici di coniugazione C hanno entrate 0, ±1 (esatte, raggio 0).
   Le entrate degli invarianti sono prodotti di k−1 coefficienti `s·sqrt(float(q))` con q
   razionale esatto: `float(q)` correttamente arrotondato (u), sqrt (u + u/2), prodotti (u ciascuno):
   errore relativo < 3ku; si usa il raggio `8ku|entry|`. L'ipotesi "nessuna somma" (ogni entrata è un
   solo prodotto, nessun termine si fonde) è ora verificata da un `assert` in `invariants`.
   Gli zeri strutturali (spazio degli invarianti vuoto) sono decisi in razionali esatti.
3. **Errore totale.** `acc["err"] += Fraction(upper|w|)·Fraction(rad)` in razionali esatti
   (`rad` è un float, conversione esatta); niente `(1+1e-12)`, niente `float()`.
4. **Coda magnetica omessa.** `rup=r(1+1e-12)` e i margini `1e-6`, `1e-9` sono sostituiti,
   in modalità intervallo, da `ru[n]` = maggiorante razionale (griglia 2^-64) dell'estremo
   superiore dell'intervallo di r_n, e da somme/prodotti in `Fraction`:
   `omitted = sdim · Σ_k rest_k Π_{q≠k} full_q`. I cutoff per regione restano scelti in float,
   ma è solo euristica: qualunque cutoff dà un maggiorante valido perché `omitted` è esatto.
5. **CLI (punto 2 R5).** `validate_options`: liste non vuote, senza duplicati, senza buchi
   (ogni guscio non vuoto di energia < max deve essere elencato, per gusci, `--rows` e
   `--charged-rows`); `--rows ''` non lascia più `l0,l1` non definiti (si usa il bound "old");
   `--processes` fino a 16 (default 8).
6. **Arrotondamento (punto 3 R5).** Stampa `RIGOROUS delta_hi <= …` con il maggiorante
   arrotondato **per eccesso** a 7 decimali (calcolato sull'intero `hi`), oltre all'intervallo lungo.

## Verifica

`test_strands.py 1.5 8` (double, nuovo motore): 3712 entrate in forma chiusa, scarto massimo
2.7e-15; 5922 entro Cauchy–Schwarz; raggio rigoroso massimo su tutte le 231 chiavi 6.4e-14.

## Riproduzione (workstation, dalla cartella `~/gap_haldene/su2-tail/rigorous`)

```bash
export PYTHONPATH=../../su2-beta OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 5 ../../.venv/bin/python tail.py --exact --interval --beta 1.5 \
  --shells 8/7/7/6,8 --rows 8 --processes 12 | tee exact-interval-1.5-rigorous.log
nice -n 5 ../../.venv/bin/python tail.py --exact --interval --beta 1.25 \
  --shells 8/7/7/6,8 --rows 8 --processes 8 | tee exact-interval-1.25-rigorous.log
nice -n 5 ../../.venv/bin/python test_strands.py 1.5 8
```

Log: `exact-interval-1.5-rigorous.log`, `exact-interval-1.25-rigorous.log`.

## Risultati

| β | Δ(3) certificato (hi, 14 cifre) | 7 cifre per eccesso | margine vs 0.050 |
|---|---|---|---|
| 1.5 | 0.03419510770906 | **≤ 0.0341952** | 0.01580489229094 |
| 1.25 | 0.00266377135375 | ≤ 0.0026638 | 0.04733622864625 |

β = 1.5: il vecchio certificato (GAMMA) dava 0.03419510773080; il nuovo è più piccolo di 2.2e-11
(il vecchio raggio 2^-40 sull'assoluto era più grande dell'errore reale a priori). Tempo 93 s
(prefill 26 s) con 12 processi, carico condiviso della workstation. β = 1.25: `delta_hi` 0.002664 contro
`delta_hi_old` (vecchio trattamento della coda, stesso motore) 0.002972, coerente con la
tendenza di β = 1.5 (0.0342 vs 0.0597). Non è stato eseguito il vecchio codice GAMMA a β = 1.25
(non c'era un log precedente).

## Cosa resta da verificare / ipotesi

- Modello standard di BLAS (`dgemm` con errore ≤ γ_n per prodotto scalare, senza Strassen) e
  round-to-nearest; nessun overflow (valori ≪ 1e300, non controllato a runtime).
- Il kernel C++ `electric.so` e i maggioranti ereditati (R3/R4), la scelta dei cutoff e la
  correttezza analitica del bound `omitted` restano presupposti come nel certificato precedente.
- Il bound a priori non è stato ricontrollato con un'aritmetica indipendente (es. mpmath) su
  un campione di chiavi; sarebbe un controllo utile ma non necessario alla dimostrazione.
