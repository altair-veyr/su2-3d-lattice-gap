# seed-v2-analysis — analisi del «piano v2» (14 dic 2026)

Etichetta: **numerico**, *non rivisto*. Nessun commit; nessun lancio sulla workstation (solo lettura/rsync).

## Uso
```
rsync -a --exclude ckpt workstation:mass_gap_YM/osare-astra-6/out/ seed-v2-analysis/data_partial/
.venv/bin/python seed-v2-analysis/analyze.py DATADIR [--jobs osare-astra-6/jobs_v2_combined.txt] [--list-missing]
bash seed-v2-analysis/run_when_done.sh [--wait]     # copia quando c'è out/DONE → data_final/, analyze.py → out_final.txt
```
- **Completo** = esiste `logs/<nome>.done` **e** il file ha esattamente i blocchi/B del lavoro (altrimenti «ANOMALIA»: file troncato da rsync a metà).
- Formule di `osare-astra-6/measure.py`: spline cubica con F(0)=0, errore di quadratura |trapezi − spline| (la «Simpson» del piano è la spline cubica; colonna «dimez.nodi» = differenza usando metà nodi, controllo aggiuntivo non entrato nel verdetto), errori statistici a blocchi con 4 catene (massimo su fusione ×1,×2,×4). Via L: catene 71–74, tori (2n)²×n/2 e (2n)³, fattore 6n³, tetto U(L)=2log(1+cap(L)²). Diretta (n = 4): catene 61–64, (2n)×n×(2n) e (2n)³, fattore 24n³. ℓ_m = 8…11 ↔ β di measure.py.
- **Verdetto** (3σ, U arrotondato per eccesso a 1e-6): via L, U(L+3σ+|quad|) < 0,05 → «e < 0,05 deciso a 3σ»; < 0,0758 → «e < 0,0758 deciso». Diretta: e+3σ+|quad| con le stesse soglie; e−3σ−|quad| > 0,0758 (o > 0,05) → «e > soglia». Altrimenti «indeciso». Il verdetto per (n, ℓ_m) usa il minimo dei limiti superiori e il massimo dei limiti inferiori; se si incrociano → «INCONSISTENTE». Se manca qualcosa: stampa i lavori mancanti e prefissa «PARZIALE».
- Un nodo (geometria, β) conta solo con tutte e 4 le catene complete; l'integrale usa il prefisso contiguo di nodi completi (se la griglia non è completa il risultato è marcato [PARZ]).

## Controllo di validità
1. **Dati vecchi** `coverage-map/data/out_flux` (catene 1–4, `--legacy`): riproduce `osare-astra-6/out.txt` a tutte le cifre stampate, es. n=4 β=2,4216: L=0,090402, σ=0,026209, trap−L=0,002661, e=−0,010211 (σ 0,110576, trap−e −0,036009); β=2,6585: L=0,179651, e=0,033430; n=6 β=3,7032: L=0,132826, e=−0,003137; β=2,4: L=0,005927. Vedi `out_legacy_check.txt`.
2. **Dati sintetici** (`make_synthetic.py`, 592 lavori con `.done`, differenza nota d(β)): L, e recuperati entro σ (n=4 β=2,4216: L 5,183±0,083 vs esatto 5,242; e 41,99±0,18 vs 41,94; n=6: 25,81±0,16 vs 25,93). Ampiezza irrealistica: il test prova anche il rilevamento «INCONSISTENTE». Con 100 lavori omessi esce «PARZIALE».
3. Non verificato: la logica del `.done` su dati reali completi; nessun referee.

## Risultato parziale (dati copiati alle 09:1x del 14 dic)
Su 592 lavori sono completi solo **8** (4 catene di (8,8,2) a β=0,125 e 4 su β=0,25 parziali; 5 in corso): nessun nodo completo → **nessun valore di L, e né verdetto: «parziale»** (`out_partial.txt`). Nulla da dedurre su e < 0,05.

---

# seed-v2-analysis — analysis of "plan v2" (14 Dec 2026) (English)

Label: **numerical**, *not reviewed*. No commits; nothing launched on the workstation (read/rsync only).

## Usage
```
rsync -a --exclude ckpt workstation:mass_gap_YM/osare-astra-6/out/ seed-v2-analysis/data_partial/
.venv/bin/python seed-v2-analysis/analyze.py DATADIR [--jobs osare-astra-6/jobs_v2_combined.txt] [--list-missing]
bash seed-v2-analysis/run_when_done.sh [--wait]     # copies when out/DONE exists → data_final/, analyze.py → out_final.txt
```
- **Complete** = `logs/<name>.done` exists **and** the file has exactly the job's blocks/B (otherwise "ANOMALIA": file truncated by an rsync mid-write).
- Formulas of `osare-astra-6/measure.py`: cubic spline with F(0)=0, quadrature error |trapezoid − spline| (the plan's "Simpson" is the cubic spline; column "dimez.nodi" = difference with half the nodes, an extra check not used in the verdict), block statistical errors with 4 chains (max over merging ×1,×2,×4). L route: chains 71–74, tori (2n)²×n/2 and (2n)³, factor 6n³, ceiling U(L)=2log(1+cap(L)²). Direct (n = 4): chains 61–64, (2n)×n×(2n) and (2n)³, factor 24n³. ℓ_m = 8…11 ↔ the β of measure.py.
- **Verdict** (3σ, U rounded up to 1e-6): L route, U(L+3σ+|quad|) < 0.05 → "e < 0,05 deciso a 3σ"; < 0.0758 → "e < 0,0758 deciso". Direct: e+3σ+|quad| against the same thresholds; e−3σ−|quad| > 0.0758 (or 0.05) → "e > soglia". Otherwise "indeciso". The verdict per (n, ℓ_m) uses the smallest upper bound and largest lower bound; if they cross → "INCONSISTENTE". If anything is missing: missing jobs are listed and the verdict is prefixed "PARZIALE".
- A node (geometry, β) counts only with all 4 chains complete; the integral uses the contiguous prefix of complete nodes (an incomplete grid is marked [PARZ]).

## Validity check
1. **Old data** `coverage-map/data/out_flux` (chains 1–4, `--legacy`): reproduces `osare-astra-6/out.txt` to all printed digits, e.g. n=4 β=2.4216: L=0.090402, σ=0.026209, trap−L=0.002661, e=−0.010211 (σ 0.110576, trap−e −0.036009); β=2.6585: L=0.179651, e=0.033430; n=6 β=3.7032: L=0.132826, e=−0.003137; β=2.4: L=0.005927. See `out_legacy_check.txt`.
2. **Synthetic data** (`make_synthetic.py`, 592 jobs with `.done`, known difference d(β)): L and e recovered within σ (n=4 β=2.4216: L 5.183±0.083 vs exact 5.242; e 41.99±0.18 vs 41.94; n=6: 25.81±0.16 vs 25.93). Unphysical amplitude: the test also exercises the "INCONSISTENTE" detection. With 100 jobs omitted the output is "PARZIALE".
3. Not verified: the `.done` logic on real complete data; no referee.

## Partial result (data copied ~09:1x on 14 Dec)
Of 592 jobs only **8** are complete (4 chains of (8,8,2) at β=0.125 and some at β=0.25; 5 running): no complete node → **no value of L or e and no verdict: "parziale"** (`out_partial.txt`). Nothing can be inferred about e < 0.05.

---

# Estensione n = 8 (15 dic 2026) / n = 8 extension

**IT.** `analyze.py` accetta `--jobs seed-n8/jobs_n8.txt --prediction sign-of-L/prediction_n8.json`: aggiunge n = 8 (via L, tori 16×16×4 e 16³, catene 71–74, fattore 6n³, stessa spline, stesse soglie, `.done` obbligatorio; β = 8/t per gli 8 raggi) e stampa il **confronto a t fisso**: L(4), L(6) (dati v2 in `--v2data`, default `data_final`), L(8) misurato con U(L(8)) e U(L+3σ+|quad|), L(8) previsto con banda, e il criterio di sign-of-L: falsificato se L(8) ≤ L(6) − 0,015 per tutti i t ≤ 1,8 (valori centrali; aggiunta una colonna di robustezza a 3σ). Verificato lo sha256 della previsione (ac6ae5fb…). Il raggio t = 1,5046 non ha L(6) (β6 = 3,988 > 3,75), quindi il criterio letterale «tutti» non è valutabile lì: il rapporto lo dice. Liste senza n = 8 danno output identico a prima (`out_final.txt` riprodotto byte per byte). Uso finale: `bash seed-n8/run_when_done.sh [--wait]` → `seed-n8/out_final.txt`. Prova su dati parziali (243/344 lavori; i cubi 16³ sono gli ultimi): prefisso contiguo solo fino a β=1,875 → nessun L(8), «PARZIALE» (`seed-n8/out_partial.txt`). Prova su dati sintetici (`make_synthetic.py … seed-n8/jobs_n8.txt`): tutte le colonne e i rami del criterio funzionano (numerico, non rivisto).

**EN.** `analyze.py` accepts `--jobs seed-n8/jobs_n8.txt --prediction sign-of-L/prediction_n8.json`: it adds n = 8 (L route, tori 16×16×4 and 16³, chains 71–74, factor 6n³, same spline and thresholds, `.done` mandatory; β = 8/t on the 8 rays) and prints the **fixed-t comparison**: L(4), L(6) (v2 data in `--v2data`, default `data_final`), measured L(8) with U(L(8)) and U(L+3σ+|quad|), predicted L(8) with its band, and the sign-of-L criterion: falsified if L(8) ≤ L(6) − 0.015 for all t ≤ 1.8 (central values; an extra 3σ-robustness line). The sha256 of the prediction is checked (ac6ae5fb…). The ray t = 1.5046 has no L(6) (β6 = 3.988 > 3.75), so the literal "all" is not evaluable there; the report says so. Job lists without n = 8 give identical output (`out_final.txt` reproduced exactly). Final use: `bash seed-n8/run_when_done.sh [--wait]` → `seed-n8/out_final.txt`. Test on partial data (243/344 jobs; the 16³ cubes run last): contiguous prefix only up to β=1.875 → no L(8), "PARZIALE" (`seed-n8/out_partial.txt`). Synthetic test: all columns and criterion branches run (numerical, not reviewed).
