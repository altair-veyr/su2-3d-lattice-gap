# delta-map — mappa numerica del difetto di raddoppio Δ(n;β)   [numerico]

## Italiano

**Estensione (7 dic sera, `out_delta2/` sulla workstation):** n = 8, 10, 12 da B0 (`gen_jobs.py --bmin 8:3,10:3,12:4 --bmax 8:6.5,10:7.5,12:8.5
--hours 8:150,10:300,12:450`), analisi con `--beta0` (Δ(B0) = 0 assunto [stima]). Vedi README principale, coda di due giorni.

**Esito dell'estensione (`out_delta2/`, finita l'8 dic; `out/delta2/`) [numerico, Δ(B0) = 0 assunto]:** Δ supera 1/20 a β ≈ 5,02 (n = 8),
5,44 (n = 10, mal determinato), 6,91 (n = 12): ℓ_c = 6,37 / 7,35 / 6,94. Test del segno (`out_sign/`, `out/sign/`): p₄ − p₈ ≥ 0 entro gli errori
(β = 1,7: −0,0001 ± 0,0031 in g; 1,9 e 2,0: +2σ; controllo 0,5: +1,3σ): il grappolo di segni negativi era rumore.

**Esito finale (7 dic 2026, 16:27; coordinatore; `out/analysis_final.txt`, `out/delta_table.csv`) [numerico].** Δ+3σ < 1/20 per
β ≤ 2,5 (n = 4), ≤ 2,0 (n = 6), ≤ 0,5 (n = 8); Δ−3σ > 1/20 da β = 3,0 (n = 4) e 4,25 (n = 6). Valori centrali ≈ 0 fino a 2,25 (n = 4),
3,5 (n = 6); per n = 8 ≤ 0,05 fino a 4,5 ma σ ≈ 0,03–0,06. Controllo n = 4, β ∈ [1,5; 1,8]: OK. La prova di fumo (≈ 3,3 per n = 4) era ottimista.

**Obiettivo.** Calcolare Δ(n;β) = 8 log Z_n − log Z_{2n} (tori periodici n³ e (2n)³, SU(2) Wilson 3D, peso exp(β Σ_p ½tr U_p)) per β ∈ [0,6] e n = 4, 6, 8 (10, 12 solo come opzione), e trovare per ogni n gli intervalli di β dove Δ < 1/20.

**Metodo.** Integrazione termodinamica: dΔ/dβ = 24 n³ (p_n − p_{2n}), p_N = ⟨½tr U_p⟩, Δ(0)=0 (p=0 esatto a β=0).
- `hb3d.c`: heat bath SU(2) (Kennedy–Pendleton per βk≥2, rigetto sulla semicirconferenza sotto) + 1 sovrarilassamento per sweep; convenzione placchetta U·staple come in `backgrounds/rho_fibre.py`; verificato: p(β=0,2)=0,0501 ≈ β/4 (accoppiamento forte), τ_int ≈ 0,5–1 sweep a tutti i β, quindi quasi nessuna autocorrelazione (più sovrarilassamenti non servono: τ non cambia).
- `run_job.py`: un lavoro = (β, N, catena); scrive una riga JSON per blocco di B sweep (media di p e di p²), con checkpoint (link + RNG) a ogni blocco; si può rilanciare con `nblocks` più grande per estendere le statistiche. Ogni (β,N,catena) ha un seme proprio (nessun numero casuale comune tra β: gli errori dei nodi restano indipendenti).
- `gen_jobs.py`: griglia β = 0, 0,5, 1 | 1…2 passo 0,1 | 2…3 passo 0,25 | 3…6 passo 0,25 (intervalli pari: Simpson; 1,5 e 1,8 sono nodi). Statistiche ottimali: sul toro n si fanno T₁(β) ∝ w(β)·√v(β) sweep (w = peso di Simpson, v = varianza di p), sul toro 2n T₁/8 (costo uguale). 4 catene indipendenti per nodo. Scrive il file per `backgrounds/bkg_queue.sh` (formato NAME|script args; `run_job.py` è uno script Python, quindi il dispatcher lo lancia così com'è; OUTDIR deve essere assoluto) e stampa preventivo e precisione attesa.
- `analyze.py`: legge tutto (anche dati parziali). Errore di p_N = massimo tra l'errore sulle medie di blocco con fusione ×1, ×2, ×4 (robusto all'autocorrelazione); τ_int e χ² tra catene in tabella; integrale con pesi di Simpson (Lagrange quadratico, griglia non uniforme) e propagazione dell'errore (nodi indipendenti); confronto con i trapezi come stima dell'errore di discretizzazione; intervalli di β con Δ+3σ<1/20 (certo sotto) e Δ−3σ>1/20 (certo sopra); controllo n=4, β∈[1,5;1,8]. Opzione `--beta0 B0` (assume Δ(B0)=0 per termini di volume finito O(β^{n²}); NON è il default) con test nullo dell'integrale su [0,B0].

**Misure di tempo** (portatile, 1 thread, HB+1 OR+placchetta; ms/sweep): N=4: 0,10; 6: 0,34; 8: 0,81; 10: 1,59; 12: 2,73; 16: 6,5; 20: 12,9; 24: 22,6 (≈1,6 µs per sito e sweep). Nel preventivo uso 1,7 µs (24 lavori in parallelo).

**Prova di fumo** (portatile, 12 processi, 30 s): `gen_jobs.py OUT job.txt --hours 4:0.05 --chains 2`, poi i comandi dei lavori con xargs, poi l'analisi: pipeline completa funzionante (con quelle statistiche minime σ(Δ)≈0,2; il test n=4 dice «non confermato a questa precisione», come atteso). Già nella prova di fumo Δ(4) cresce rapidamente da β≈3,3 (g≈3–4) e supera 1 intorno a β≈3,75: la soglia 1/20 per n=4 è attraversata intorno a β≈3,3–3,5, quindi il seme può in linea di principio salire ben oltre 1,8 con n=4 (da confermare con la statistica piena).

**Comandi (workstation).**
```
# una tantum
ssh -o BatchMode=yes workstation 'mkdir -p ~/mass_gap_YM/delta-map ~/mass_gap_YM/out_delta'
rsync -a delta-map/{hb3d.c,run_job.py,gen_jobs.py,analyze.py,README.md} workstation:~/mass_gap_YM/delta-map/
ssh workstation 'cd ~/mass_gap_YM/delta-map && gcc -O3 -march=native -o hb3d hb3d.c -lm'
# job file (budget ~270 ore-core; consigliato) e lancio (24 lavori)
ssh workstation 'cd ~/mass_gap_YM/delta-map && ~/mass_gap_YM/.venv/bin/python gen_jobs.py $HOME/mass_gap_YM/out_delta jobs.txt --hours 4:20,6:120,8:130 --bmax 4:5,6:5,8:5'
ssh workstation 'cd ~/mass_gap_YM/backgrounds && mkdir -p ~/mass_gap_YM/out_delta && MAXJOBS=24 nohup ./bkg_queue.sh ../delta-map/jobs.txt $HOME/mass_gap_YM/out_delta > ~/mass_gap_YM/out_delta/dispatcher.log 2>&1 &'
# stato / analisi (anche a metà corsa)
ssh workstation 'cat ~/mass_gap_YM/out_delta/STATUS.txt'
ssh workstation 'cd ~/mass_gap_YM/delta-map && ~/mass_gap_YM/.venv/bin/python analyze.py $HOME/mass_gap_YM/out_delta --n 4,6,8 --csv delta_table.csv'
```
(`OUT` nel file dei lavori è già sostituito da `gen_jobs.py` con il percorso assoluto passato; il lancio con il dispatcher esegue `python -u run_job.py …`.) Per estendere le statistiche: rigenerare con `--scale 2` (stesso B, più blocchi) e rilanciare: i lavori con `.done` vengono saltati, quindi prima cancellare i `.done` di `out_delta/logs/` (i checkpoint garantiscono la ripartenza dal punto raggiunto). Per n = 10, 12: `--hours 10:100,12:100 --bmax 10:5,12:5`.

**Preventivo.** Con `--hours 4:20,6:120,8:130 --bmax 4:5,6:5,8:5`: 576 lavori, ≈271 ore-core, ≈11,3 h con 24 lavori (se il carico della workstation lo consente). Precisione attesa (1σ su Δ, integrando da 0): n=4: 0,013 (β=2), 0,016 (3), 0,018 (4); n=6: 0,018, 0,022, 0,025; n=8: 0,042, 0,050, 0,056. Quindi n=4 e n=6 permettono di certificare Δ<1/20 a 3σ solo dove Δ ≲ 0,0 (valori centrali molto sotto soglia, es. Δ≈0 a β ≲ 3); nel tratto in cui Δ cresce ripidamente (g ≈ 24n³(p_n−p_2n) ≈ 3–4 per n=4, e molto di più per n maggiori) il punto di attraversamento β*(n) è però determinato a ±σ/g, cioè ~0,01–0,05 anche per n=8. Per n=8 non si certifica Δ<1/20 a 3σ (serve ~σ=0,017: circa 1000 ore-core); n=10: σ≈0,1–0,13, n=12: σ≈0,16–0,22 con 100 ore-core ciascuno (solo localizzazione di β*, non certificazione). Il costo cresce come n⁶/σ². Etichetta: tutto [numerico], con errori statistici (non rigorosi) e ipotesi di indipendenza dei nodi; nessun errore di discretizzazione rigoroso (si riporta |Simpson−trapezi|).

## English

**Extension (7 Dec evening, `out_delta2/` on the workstation):** n = 8, 10, 12 from B0 (`gen_jobs.py --bmin 8:3,10:3,12:4 --bmax 8:6.5,10:7.5,12:8.5
--hours 8:150,10:300,12:450`), analysed with `--beta0` (Δ(B0) = 0 assumed [estimate]). See the main README, two-day queue.

**Final outcome (7 Dec 2026, 4:27 pm; coordinator; `out/analysis_final.txt`, `out/delta_table.csv`) [numerical].** Δ+3σ < 1/20 for
β ≤ 2.5 (n = 4), ≤ 2.0 (n = 6), ≤ 0.5 (n = 8); Δ−3σ > 1/20 from β = 3.0 (n = 4) and 4.25 (n = 6). Central values ≈ 0 up to 2.25 (n = 4),
3.5 (n = 6); for n = 8 ≤ 0.05 up to 4.5 but σ ≈ 0.03–0.06. Check n = 4, β ∈ [1.5, 1.8]: OK. The smoke test (≈ 3.3 for n = 4) was optimistic.

**Goal.** Compute Δ(n;β) = 8 log Z_n − log Z_{2n} (periodic tori n³ and (2n)³, 3D SU(2) Wilson, weight exp(β Σ_p ½tr U_p)) for β ∈ [0,6], n = 4, 6, 8 (10, 12 optional), and find, for each n, the β ranges where Δ < 1/20.

**Method.** Thermodynamic integration: dΔ/dβ = 24 n³ (p_n − p_{2n}), p_N = ⟨½tr U_p⟩, Δ(0)=0 (p=0 exactly at β=0).
- `hb3d.c`: SU(2) heat bath (Kennedy–Pendleton for βk≥2, semicircle rejection below) plus one overrelaxation per sweep; plaquette convention U·staple as in `backgrounds/rho_fibre.py`; checks: p(β=0.2)=0.0501 ≈ β/4 (strong coupling); τ_int ≈ 0.5–1 sweep at all β (more overrelaxation does not change τ).
- `run_job.py`: a job = (β, N, chain); one JSON line per block of B sweeps (means of p and p²), checkpoint (links + RNG) after every block; re-launch with a larger `nblocks` to extend statistics. Every (β,N,chain) has its own seed (no common random numbers across β, so node errors stay independent).
- `gen_jobs.py`: grid β = 0, 0.5, 1 | 1…2 step 0.1 | 2…3 step 0.25 | 3…6 step 0.25 (even interval counts: Simpson; 1.5 and 1.8 are nodes). Optimal statistics: T₁(β) ∝ w(β)√v(β) sweeps on the n torus (w = Simpson weight, v = plaquette variance) and T₁/8 on the 2n torus (equal cost); 4 independent chains per node. Writes the job file for `backgrounds/bkg_queue.sh` (NAME|script args; `run_job.py` is a Python script so the dispatcher runs it as is; OUTDIR must be absolute) and prints the budget and expected precision.
- `analyze.py`: reads everything (partial data too). Error of p_N = max over block-merging factors ×1, ×2, ×4; τ_int and chain χ² are tabulated; quadratic-Lagrange (Simpson) integration on a non-uniform grid with error propagation (independent nodes); trapezoid comparison as discretisation indicator; β ranges with Δ+3σ<1/20 (surely below) and Δ−3σ>1/20 (surely above); n=4 check at β∈[1.5,1.8]. Option `--beta0 B0` assumes Δ(B0)=0 (finite-volume terms O(β^{n²}); NOT the default) and prints a null test of the integral over [0,B0].

**Timings** (laptop, 1 thread, HB+1 OR+plaquette; ms/sweep): N=4: 0.10; 6: 0.34; 8: 0.81; 10: 1.59; 12: 2.73; 16: 6.5; 20: 12.9; 24: 22.6 (≈1.6 µs per site-sweep). The budget uses 1.7 µs (24 parallel jobs).

**Smoke test** (laptop, 12 processes, 30 s): full pipeline works with minimal statistics (σ(Δ)≈0.2; the n=4 check reads "not confirmed at this precision", as expected). Already there Δ(4) rises quickly from β≈3.3 (g≈3–4) and exceeds 1 around β≈3.75: the 1/20 threshold for n=4 is crossed around β≈3.3–3.5, so the seed could in principle move well beyond 1.8 with n=4 (to be confirmed with full statistics).

**Commands (workstation).** See the Italian block above (identical commands): rsync the four files, compile with `gcc -O3 -march=native -o hb3d hb3d.c -lm`, generate jobs with `gen_jobs.py $HOME/mass_gap_YM/out_delta jobs.txt --hours 4:20,6:120,8:130 --bmax 4:5,6:5,8:5`, launch `MAXJOBS=24 nohup ./bkg_queue.sh ../delta-map/jobs.txt $HOME/mass_gap_YM/out_delta` from `backgrounds/`, analyse with `analyze.py $HOME/mass_gap_YM/out_delta --n 4,6,8 --csv delta_table.csv`. To extend: regenerate with `--scale 2` (same B, more blocks), delete the `.done` markers in `out_delta/logs/` and relaunch (checkpoints resume from the last block). For n = 10, 12: `--hours 10:100,12:100 --bmax 10:5,12:5`.

**Budget.** With `--hours 4:20,6:120,8:130 --bmax 4:5,6:5,8:5`: 576 jobs, ≈271 core-hours, ≈11.3 h with 24 jobs. Expected 1σ on Δ (integrating from 0): n=4: 0.013 (β=2), 0.016 (3), 0.018 (4); n=6: 0.018, 0.022, 0.025; n=8: 0.042, 0.050, 0.056. n=4 and n=6 allow a 3σ certificate of Δ<1/20 where the central value is near 0; on the steep rise (g ≈ 3–4 for n=4, larger for bigger n) the crossing point β*(n) is located to ±σ/g, ~0.01–0.05 even for n=8. For n=8 a 3σ certificate of Δ<1/20 needs σ≈0.017 (≈1000 core-hours); n=10: σ≈0.1–0.13, n=12: σ≈0.16–0.22 at 100 core-hours each (locating β* only). Cost scales as n⁶/σ². Label: everything is [numerico], with statistical (non-rigorous) errors and independent-node assumption; the discretisation error is not rigorous (|Simpson−trapezoid| is reported).
