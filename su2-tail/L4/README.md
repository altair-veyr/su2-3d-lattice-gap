# Seme L=4: adattamento double della coda strand

Tutti i nuovi sorgenti e log sono confinati qui; nessun modulo precedente è modificato.
`strands4.py` è la copia del motore con SIDE=4; `double8.py` è la copia di
`su2-beta/double6.py` con SIDE=8 e potenza temporale 8. Il driver importa i
moduli precedenti e sostituisce **solo nel proprio processo** la geometria,
l'enumerazione, l'installazione strand e il momento elettrico.

## Stima prima della scansione

workstation, 27/11/2026. `feasibility.log`: 131072 grafi di parità;
P=(285,52,52,0), complemento E=8: (64,232,232,280), Q2 da E=10.
L'enumerazione E<=14 visita 41588661 candidati: estrapolazione iniziale 71 s
(136–143 s nei successivi sondaggi con la macchina condivisa).
`probe-engine.log`: 575 chiavi canoniche P, 24 contrazioni a beta=2 in
0.98 s con 12 processi; preparazione chiavi 8.58 s.

Trasferimento elettrico: lato 9^4=6561, una matrice double 344373768 byte,
due matrici principali ~0.69 GB; celle locali 9^4. Shell e cache stimate
entro pochi GB anche con 12 worker; previsione complessiva <10 GB, 0.5–2 ore
per tre beta, inclusi il quoziente 8x8 e margine per condivisione CPU.
Avvio consentito perché sotto 60 GB / 4 h; timeout esplicito 14400 s.
Questi sono preventivi, non misure né garanzie sui tempi.

## Traccia quarta

Non si usa la formula cubica di L=3 per una fetta con estensione temporale 4.
Per B=[H,X;X*,C], Y=XX*, c4 >= Tr C^4, si usa

    Tr B^4 = Tr H^4 + 4 Tr(H^2 Y) + 2 Tr(Y^2)
              + 4 Tr(H X C X*) + 4 Tr(X C^2 X*) + Tr C^4
    <= Tr H^4 + 4 Tr(H^2 Y) + 2 Tr(Y^2)
              + 4 c4^(1/4) Tr(HY) + 4 sqrt(c4) Tr Y + c4.

Segue da C>=0, ||C|| <= (Tr C^4)^(1/4). Gli elementi non noti di H e Y
sono sostituiti da maggioranti del loro valore assoluto;
Tr(Y^2) <= min((Tr Y)^2, sum_ab |Y_ab|^2).
La stessa disuguaglianza si applica a C=QBQ dividendolo in Q1 (E=8) e Q2
(E>=10). Le diagonali della perdita Q1->Q2 usano r^10 W^2, le altre
entrate Cauchy–Schwarz. Per P->Q si sommano le righe E=8 e si limita il
resto con r^10 PWQWP; il vuoto conserva i gusci E=8,10 di T2.
P contiene i loop neutri semplici E=8 e i winding deformati E=6.

Il momento ALT di ordine 4 resta su Q2. Per evitare cancellazione nella
sottrazione elettrica a ordine 4, si calcola la coda a ordine 2 e si usa
r_n <= r_1^n e parità delle energie:

    remainder_4(E>14) <= r_1^32 remainder_2(E>14).

Il nuovo `electric4.cpp` costruisce il trasferimento elettrico corretto
per quattro vertici per riga; il vecchio `electric.cpp` tratta solo L=2,3.
La traccia quarta viene calcolata simmetrizzando R con i pesi verticali:
Tr R^4 = ||(D^(1/2) R D^(-1/2))^2||_F^2.
Si aggiungono la coda spin n>8 ereditata da T2 e un'inflazione double
relativa 2e-12. Non è un arrotondamento diretto verificato.

Il denominatore è un minorante Rayleigh della fetta 8x8, prodotti di
plaquette fino a K=4, dischi e stati s come in T2; la potenza è 8.
Quindi Delta(4)=8 log Z4 - log Z8. La normalizzazione magnetica usa 64,
non 27. La formula strand resta binary64 e il wrapper usa il valore
centrale come T4: il risultato è **esplorativo double**, non certificato.

## Riproduzione (solo workstation)

Dalla presente cartella, con ambiente già disponibile, senza installazioni:

```bash
g++ -O3 -fopenmp -shared -fPIC electric4.cpp -o electric4.so
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=12 MKL_NUM_THREADS=1 \
  nice -n 5 timeout 14400 /usr/bin/time -v ../../.venv/bin/python \
  run_l4.py 1.5 1.75 2 > run-double.log 2> run-double.time
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 5 ../../.venv/bin/python validate_l4.py > validation.log 2>&1
```

I pool strand hanno 12 processi con BLAS a un thread; il kernel elettrico
ha 12 thread OpenMP e viene chiamato dopo la chiusura del pool. Nessun
servizio viene modificato. Non esiste ancora un percorso a intervalli L=4:
va implementato solo se una misura double ha margine sufficiente.

## Affinamento con la coda cubica

`refine_l4.py` conserva tutti i termini delle righe P misurati nella scansione
precedente e ricalcola soltanto Q1, il momento elettrico a t=3 e il nuovo
maggiorante cubico di T4. Usa

    Tr C^3 <= Tr C11^3 + 3 Tr(C11 Y12)
                + 3 (Tr C22^3)^(1/3) Tr Y12 + Tr C22^3,
    Tr C^4 <= (Tr C^3)^(4/3).

Si prende il minimo fra quest'ultimo limite e quello diretto di ordine 4.
Questo evita la grande coda spin del momento elettrico t=2 usata nel
primo percorso: il residuo t=3 viene sottratto direttamente con inflazione
relativa double 2e-12, senza pretendere una certificazione degli arrotondamenti.
L'affinamento non richiede di ricalcolare P né il minorante sulla fetta 8x8.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=12 MKL_NUM_THREADS=1 \
  nice -n 5 timeout 10800 /usr/bin/time -v ../../.venv/bin/python \
  refine_l4.py > refine-double.log 2> refine-double.time
```

Il secondo timeout è inferiore al tempo residuo del budget complessivo di
quattro ore al suo avvio; la scansione diretta era già terminata in circa
14 minuti. `upstream*.sha256` documenta che i moduli locali e remoti ereditati
sono identici.
