# flux-box — misura delle ipotesi del Lemma C (toreleoni, glueball, n_S(τ)) su tori anisotropi   [numerico]

## Italiano

**Scopo.** Il Lemma C (`architecture/README.md` §1.4) richiede, su ogni fetta S ∈ {t×t, 2t×t, 2t×2t} (pesi 4, 2, 1) del telescopio di Δ(t),
t·E_{S,1} ≥ 12,2 e n_S(t/2) ≤ 1 (n_S(τ) = Σ_{j≥1} e^{−τ(E_{S,j}−E_{S,0})}, matrice di trasferimento completa con tutti i settori di flusso).
Questa cartella contiene il codice per misurare queste grandezze (SU(2) Wilson 3D, stesso heat bath di `delta-map/`), **non** ancora i dati lunghi.
Etichetta: tutto [numerico], errori statistici (jackknife), nessun certificato.

**File.**
- `hb3d_aniso.c` — heat bath + 1 sovrarilassamento su un toro Lx×Ly×Lt (dir. 0 = x, 1 = y, 2 = t = direzione di trasferimento); stessa convenzione di placchetta
  U·staple e stesso RNG di `hb3d.c`: a Lx=Ly=Lt=N, stesso seme e termalizzazione dà **esattamente** le stesse medie di blocco di `hb3d` (verificato, N=6, β=2).
  Per blocco (una riga JSON): placchetta media totale `p`, `p2` e per orientazione `po=[xy,xt,yt]` (su tutti gli sweep); se k>0 (misura ogni k sweep, B multiplo di k),
  per le classi G (0⁺⁺: somma delle placchette xy per fetta di tempo), Fx e Fy (anello di Polyakov spaziale lungo x sommato su y, e viceversa; ½tr) il vettore delle medie `m`
  e la matrice dei correlatori `C[a≤b][τ]`, τ = 0…Lt/2, media ciclica su t (a, b = livelli di smearing). Lo smearing APE (α = 0,5, passi cumulativi `levels`, default 0,2,4)
  agisce solo sui link spaziali di una **copia** (la catena non è toccata). Il valor medio dei Polyakov è 0 per simmetria del centro (si sottrae comunque m_a m_b).
- `run_flux.py` — un lavoro (β, Lx, Ly, Lt, catena): JSONL incrementale + checkpoint (link + RNG) a ogni blocco; rilanciare con `nblocks` maggiore estende la statistica
  (verificato: 2 blocchi + ripresa a 4 blocchi = 4 blocchi di fila, file identici). Compila `hb3d_aniso` se manca: **compilare una volta prima del lancio** (corsa fra 24 lavori).
- `analyze_flux.py` — correlatori connessi, jackknife su ~32 bin di blocchi (catene riunite), masse efficaci (`--verbose`), fit A·e^{−Eτ} su [τ_min, τ_last] con plateau
  automatico: τ_last = ultimo τ prima del primo con c ≤ 0 o errore/c > 0,5; τ_min = il più piccolo con χ²/dof ≤ 2 (χ² non correlato, dichiarato; errore di E da refit
  jackknife completo); con soli 2 punti utili riporta la massa efficace marcata «unverified». Stimatori: diag_s (un livello) e GEVP (t0 = 1, tutti i livelli). Si
  preferiscono fit con χ² a masse efficaci a 2 punti, poi GEVP, poi τ_min minore. Esce E_G (0⁺⁺), E_Fx, E_Fy, E₁ = min, t·E₁ con t = lato corto n e il criterio
  t·(E₁ − 2σ) ≥ 12,2. Opzione `--strong` confronta con −L ln u. **Limiti dichiarati:** non misura il settore di flusso (1,1) né operatori non accoppiati
  agli stati più bassi: E₁ può essere sovrastimata se manca uno stato; l'avvolgimento e^{−E(Lt−τ)} è trascurato.
- `nS_jobs.py` / `nS_analyze.py` — n_S(τ) per integrazione termodinamica: ln(1+n_S(τ)) = ln Z(S×τ) − (τ/T) ln Z(S×T) + O(e^{−T E₁}), e
  d/dβ ln(1+n_S) = 3|S|τ (p_{S×τ} − p_{S×T}): verificato contando le placchette: il toro Lx×Ly×Lz ha 3·Lx·Ly·Lz placchette, d ln Z/dβ = 3 V p, e
  (τ/T)·3|S|T p_T = 3|S|τ p_T. Nodi β = 0 (nessun lavoro), 0,5, 1,0, poi passo 0,25; τ = n/2, T = 2n (T·E₁ ≥ 24 se n·E₁ ≥ 12,2: correzione ≲ e^{−24}); sweep per nodo
  scelti per avere σ(ln(1+n_S)) ≈ 0,03 (formula nel docstring). L'analisi integra con Simpson ai nodi e con spline cubica di g(β) ai β richiesti (`--beta`, errori Monte Carlo
  sui nodi indipendenti); stampa |Simpson − spline| e il test nullo L(1,0) ≈ 0; criterio n_S ≤ 1 ⇔ L + 2σ ≤ ln 2.
- `gen_flux_jobs.py` — coda per n = 4, 6 (8 opzionale) e ℓ_m ∈ {6,…,11}: β da ℓ_m = L m/1,586, a·m = 6,3/β·(1+0,9/β) (β = [6,3n + √((6,3n)² + 4·1,586 ℓ_m·5,67 n)]/(2·1,586 ℓ_m)),
  Lt = 6n, tori n×n, 2n×n, 2n×2n (il toro 2n×n dà il flusso lungo il lato corto e lungo), 4 catene, misura a ogni sweep; il budget (ore-core) è ripartito con peso
  exp(0,3 ℓ_m)(n/4)² (euristico: serve più statistica dove il segnale cade, da rivedere dopo i primi dati); stampa tabella e totale.

**Prove locali eseguite (portatile, ≤ 4 thread, ≤ 5 min).**
1. Equivalenza con `hb3d` (cubico 6³, β = 2): medie di blocco identiche alla 12ª cifra. Ripresa da checkpoint: identica.
2. Accoppiamento forte (SU(2), u = I₂(β)/I₁(β) per placchetta; E_flux ≈ −L ln u, Lx = 2, Ly = 3, Lt = 20, 4 catene × 80 000 sweep per β; stima del comportamento di ordine
   successivo: −2u^{Lx} da salto del tubo di un passo in y, mia stima a mente, [stima]):
   β = 0,8: E_Fx = 3,31 ± 0,29 (previsto −2 ln u = 3,27; con salto 3,20); β = 1,0: 2,60 ± 0,09 (2,85; 2,74); β = 1,2: 2,305 ± 0,037 (2,52; 2,36); β = 1,6: 1,68 ± 0,11 (2,03; 1,76).
   Quindi la legge E ≈ −L ln u è riprodotta a β piccolo e la deviazione cresce con β nel senso previsto (correzioni di ordine successivo); il controllo è qualitativo (1–1,5σ dopo la correzione),
   non una verifica a 3 cifre. Anche la pendenza in L non è stata verificata (le corse Lx = 3 sono troppo rumorose a β ≤ 1,2).
3. Punto fisico n = 4, ℓ_m = 8 (β = 2,66, 4×4×24, 4 catene × 8·10⁵ sweep = 3,2·10⁶ misure, 4 min 52 s con 4 thread): plateau chiaro nei flussi:
   masse efficaci 1,66 / 1,68 / 1,67 (τ = 1, 2, 3); **E_Fx = 1,661 ± 0,003** (fit τ = 1–4, χ²/dof = 0,30), **E_Fy = 1,640 ± 0,016** (GEVP τ = 2–4, χ²/dof = 0,5);
   **E_0++ = 2,90 ± 0,06** (massa efficace τ = 1–2, solo 2 punti, non verificata; la formula a·m = 6,3/β(1+0,9/β)·… dà 3,17 con L m/1,586 = ℓ_m: il valore misurato è inferiore, volume finito/reticolo
   grossolano). Quindi **t·E₁ = 4 × 1,64 = 6,56 ± 0,06 ≪ 12,2** (non soddisfatto a n = 4, ℓ_m = 8, dove dominano i toreleoni: E_flux < E_0++).
4. n_S: pipeline completa su n = 4, S = 4×4, τ = 2, T = 8 (80 lavori, 37 s): ln(1+n_S) = 0,257 ± 0,018 a β = 2,66, cioè **n_S(2) = 0,29 ± 0,02**; test nullo L(β=1) = 0,003 ± 0,014; |Simpson−spline| = 0,009.
   Controllo fisico: gli stati di toreleone con impulso trasverso (il tubo può stare in uno qualsiasi degli Ly o Lx siti) danno ≈ (Lx+Ly)·e^{−2E_flux} = 8·e^{−3,32} = 0,29 ✓.
   (A β = 3,0: 0,65; il criterio n_S ≤ 1 è dunque già stretto a n = 4 vicino a ℓ_m = 8.)
Costi misurati: 0,72 µs per sito e sweep (con misura a ogni sweep e 3 livelli), per 4×4×24 e 12×12×36; preventivo con 1,0 µs/sito (24 lavori in parallelo).

**Preventivo.** `gen_flux_jobs.py … --hours 420` (n = 4, 6; ℓ_m = 6…11): 144 lavori, ≈419 ore-core (≈17 h con 24 lavori); `nS_jobs.py` (n = 4, 6, 8; ℓ_m = 8…11): 1008 lavori, ≈64 ore-core
(σ ≈ 0,03). Totale ≈ 483 ore-core ≤ 600. Per n = 8: `--n 4,6,8 --hours 520` aggiunge ≈ 120–200 ore-core a seconda del peso. La precisione dei glueball a n = 4, ℓ_m ≥ 9 (a·m ≳ 3,6) sarà scarsa:
il segnale cade come e^{−3,6 τ}; i flussi (E ≈ 1,7) sono invece ben misurabili. Se serve, ridurre `--growth`.

**Comandi (workstation; non lanciati).**
```
ssh workstation 'mkdir -p ~/mass_gap_YM/flux-box ~/mass_gap_YM/out_flux'
rsync -a flux-box/{hb3d_aniso.c,run_flux.py,gen_flux_jobs.py,nS_jobs.py,analyze_flux.py,nS_analyze.py,README.md} workstation:~/mass_gap_YM/flux-box/
ssh workstation 'cd ~/mass_gap_YM/flux-box && gcc -O3 -march=native -o hb3d_aniso hb3d_aniso.c -lm'          # una volta sola
ssh workstation 'cd ~/mass_gap_YM/flux-box && P=~/mass_gap_YM/.venv/bin/python; O=./out_flux
  $P gen_flux_jobs.py $O jobs_flux.txt --hours 420 && $P nS_jobs.py $O jobs_nS.txt && cat jobs_nS.txt jobs_flux.txt | grep -v "^#" > jobs_all.txt'
ssh workstation 'cd ~/mass_gap_YM/backgrounds && MAXJOBS=24 nohup ./bkg_queue.sh ../flux-box/jobs_all.txt ./out_flux > ./out_flux/dispatcher.log 2>&1 &'
# analisi, anche a metà corsa
ssh workstation 'cd ~/mass_gap_YM/flux-box && P=~/mass_gap_YM/.venv/bin/python; O=./out_flux
  $P analyze_flux.py $O --verbose --csv flux_table.csv; $P nS_analyze.py $O --beta 3.703,3.358,3.080,2.851,2.659,2.422,2.230,2.072 --csv nS_table.csv'
```
`nS_analyze.py --beta` richiede i β di ℓ_m (stampati da `nS_jobs.py`/`gen_flux_jobs.py`). Per estendere: rigenerare con più ore (stesso B → più blocchi) e rilanciare, dopo aver cancellato i
`.done` in `out_flux/logs/` (i checkpoint riprendono). **Attenzione:** il nome del lavoro non contiene B/nblocks; non cambiare B su un OUTDIR esistente (il checkpoint lo rifiuta).

## English version

**Purpose.** Lemma C needs, for each slice S ∈ {t×t, 2t×t, 2t×2t} (weights 4, 2, 1) of the telescope of Δ(t), t·E_{S,1} ≥ 12.2 and n_S(t/2) ≤ 1
(n_S(τ) = Σ_{j≥1} e^{−τ(E_{S,j}−E_{S,0})}, full transfer matrix, all electric-flux sectors). This folder holds the code to measure them (3D SU(2) Wilson, same heat bath as `delta-map/`);
the long runs are NOT done. Label: everything [numerical], statistical (jackknife) errors, no certificate.

**Files.** `hb3d_aniso.c`: heat bath + 1 overrelaxation on an Lx×Ly×Lt torus (0 = x, 1 = y, 2 = t transfer direction); same plaquette convention and RNG as `hb3d.c`: for Lx=Ly=Lt=N, same seed and
thermalisation it reproduces the block means of `hb3d` exactly (checked, N=6, β=2). Per block (one JSON line): mean plaquette `p`, `p2`, per-orientation `po=[xy,xt,yt]` (all sweeps); if k>0 (measure every k sweeps,
B a multiple of k), for classes G (0⁺⁺: sum of xy plaquettes per time slice), Fx, Fy (spatial Polyakov loop along x summed over y, and vice versa; ½tr) the means `m` and the correlator matrix `C[a≤b][τ]`,
τ = 0…Lt/2, cyclic average over t (a, b = smearing levels). APE smearing (α = 0.5, cumulative steps `levels`, default 0,2,4) acts on the spatial links of a **copy** only. `run_flux.py`: one job
(β, Lx, Ly, Lt, chain), incremental JSONL + checkpoint per block; relaunch with larger `nblocks` to extend (checked: 2 blocks + resume to 4 = 4 blocks straight, identical files); **compile once before the launch**.
`analyze_flux.py`: connected correlators, jackknife over ~32 bins (chains pooled), effective masses (`--verbose`), single-exponential fits with automatic declared plateau (τ_last = last τ before the first with c ≤ 0 or
err/c > 0.5; τ_min = smallest with χ²/dof ≤ 2; uncorrelated χ², E error from a full jackknife refit; with only 2 usable points the effective mass is reported and flagged "unverified"); estimators: diagonal levels and GEVP (t0 = 1);
selection: χ²-checked fits before 2-point masses, then GEVP, then smaller τ_min; outputs E_G, E_Fx, E_Fy, E₁ = min, t·E₁ with t = n (short side) and the criterion t(E₁ − 2σ) ≥ 12.2; `--strong` compares with −L ln u.
Declared limits: the (1,1) flux sector and operators not coupled to the lowest states are not measured (E₁ may be overestimated if a state is missed); wrap-around neglected.
`nS_jobs.py`/`nS_analyze.py`: n_S(τ) by thermodynamic integration, ln(1+n_S(τ)) = ln Z(S×τ) − (τ/T) ln Z(S×T) + O(e^{−T E₁}), d/dβ ln(1+n_S) = 3|S|τ(p_{S×τ} − p_{S×T}) (factor checked by counting plaquettes:
3·Lx·Ly·Lz per torus; (τ/T)·3|S|T p_T = 3|S|τ p_T). Nodes β = 0 (no run), 0.5, 1.0, then step 0.25; τ = n/2, T = 2n; sweeps per node set for σ(ln(1+n_S)) ≈ 0.03; Simpson at the nodes, cubic-spline integral of g(β) at requested β
(`--beta`, Monte Carlo errors), prints |Simpson − spline| and the null test L(1.0) ≈ 0; criterion n_S ≤ 1 ⇔ L + 2σ ≤ ln 2. `gen_flux_jobs.py`: queue for n = 4, 6 (8 optional) and ℓ_m ∈ {6,…,11}: β from
ℓ_m = L m/1.586, a·m = 6.3/β(1+0.9/β); Lt = 6n; tori n×n, 2n×n, 2n×2n (the 2n×n torus gives flux along the short and the long side); 4 chains; measurement every sweep; budget split with weight exp(0.3 ℓ_m)(n/4)² (heuristic).

**Local tests (laptop, ≤ 4 threads, ≤ 5 min).** (1) Equivalence with `hb3d` (cubic 6³, β = 2): block means identical to the 12th digit; checkpoint restart identical. (2) Strong coupling (u = I₂(β)/I₁(β) per plaquette, E_flux ≈ −L ln u,
Lx = 2, Ly = 3, Lt = 20, 4 chains × 80 000 sweeps): β = 0.8: E_Fx = 3.31 ± 0.29 (−2 ln u = 3.27); β = 1.0: 2.60 ± 0.09 (2.85); β = 1.2: 2.305 ± 0.037 (2.52); β = 1.6: 1.68 ± 0.11 (2.03); including a rough hopping correction −2u^{Lx}
(my back-of-envelope estimate): 3.20, 2.74, 2.36, 1.76: agreement within ~1.5σ; qualitative check, the slope in L was not verified (Lx = 3 runs too noisy). (3) Physical point n = 4, ℓ_m = 8 (β = 2.66, 4×4×24, 4 chains × 8·10⁵ sweeps,
4 min 52 s on 4 threads): clear flux plateau, effective masses 1.66/1.68/1.67; **E_Fx = 1.661 ± 0.003** (χ²/dof 0.30), **E_Fy = 1.640 ± 0.016** (GEVP), **E_0++ = 2.90 ± 0.06** (2-point effective mass, unverified; the scaling formula gives 3.17);
hence **t·E₁ = 6.56 ± 0.06 ≪ 12.2** (not satisfied at n = 4, ℓ_m = 8; torelons dominate). (4) n_S pipeline for n = 4, S = 4×4, τ = 2, T = 8 (80 jobs, 37 s): ln(1+n_S) = 0.257 ± 0.018 at β = 2.66, i.e. **n_S(2) = 0.29 ± 0.02**;
null test L(β=1) = 0.003 ± 0.014; |Simpson−spline| = 0.009. Physical cross-check: torelon states with transverse momentum give ≈ (Lx+Ly) e^{−2E_flux} = 8 e^{−3.32} = 0.29. At β = 3.0, n_S = 0.65: the n_S ≤ 1 condition is already tight at n = 4 near ℓ_m = 8.
Measured cost: 0.72 µs per site-sweep (measurement every sweep, 3 levels); budget uses 1.0 µs.

**Budget.** `gen_flux_jobs.py … --hours 420` (n = 4, 6; ℓ_m = 6…11): 144 jobs, ≈419 core-hours (≈17 h wall with 24 jobs); `nS_jobs.py` (n = 4, 6, 8; ℓ_m = 8…11): 1008 jobs, ≈64 core-hours. Total ≈ 483 ≤ 600 core-hours.
Glueball precision at n = 4, ℓ_m ≥ 9 (a·m ≳ 3.6) will be poor (signal ∝ e^{−3.6 τ}); fluxes (E ≈ 1.7) are well measured. **Commands (workstation, not launched):** see the Italian block above (identical): rsync the seven files, compile once,
generate `jobs_flux.txt` and `jobs_nS.txt`, concatenate, launch `bkg_queue.sh` with `MAXJOBS=24`, analyse with `analyze_flux.py` and `nS_analyze.py --beta <the ℓ_m betas>`.
