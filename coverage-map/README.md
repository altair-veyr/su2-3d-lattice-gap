# coverage-map — Mappa numerica della copertura del nucleo (U ∧ N a taglia limitata)

> **Nota del referee (RCM, GPT, 10 dic): corretto con correzioni, come mappa di scenari** (`review-coverage-map/`, `check.py` rieseguito dal coordinatore: identico). Otto uscite rigenerate byte per byte. Bordo di U a n = 6: ℓ_m = 7,865 (+0,028/−0,027), ℓ = 6,388; Simpson 7,862, lineare 7,938. Appiattimento solo locale: fit e criterio di deriva lasciano aperta la copertura con Λ = 8–9. N indeciso (errore di Δ − T 4–18 volte la soglia); bordi 7,3/6,8 solo di modello. G3, G4 da misurare; costi n = 8, 12 stime pilota, un solo punto a n = 12 non localizza il bordo.

> **Referee note (RCM, GPT, 10 Dec): correct with corrections, as a map of scenarios** (`check.py` rerun: identical). U edge at n = 6: ℓ_m = 7.865 (+0.028/−0.027). Flattening only local; coverage with Λ = 8–9 left open. N undecided. G3, G4 still to be measured.

*English version below: [English version](#english-version)*

Claude Sonnet 5.5, 10 dic 2026. **Non rivisto.** Lavoro numerico: **nessun certificato**. Etichette: **[N]** numerico (Monte Carlo, double, errori statistici/di interpolazione dichiarati);
**[S]** modello o stima; **[D]** dimostrato nei filoni citati (usato, non ridimostrato); **[C]** aperto.
Scritto solo in `coverage-map/`; sulla workstation solo lettura (rsync/scp di dati, nessun lancio, nessun processo toccato).
Istantanea dei dati: `data/SNAPSHOT_TIME.txt` (10 dic 2026, 15:23 UTC; **la coda della workstation è ancora in corso**, restano ≈ 155 ore-core ≈ 7 h: rilanciare `bash coverage-map/run_all.sh` dopo `rsync` per aggiornare tutto).

## 0. Esito in breve
1. **Domanda.** Per ogni n: finestra di ℓ = 4n/β in cui valgono U (W = Σ w_i[−log(1−d_i)] ≤ 0,0459, w = (8,4,2)) e N (Δ⁰ ≤ 0,004). **Risultato [N, parziale]:** sia U sia N sono limiti **inferiori** in ℓ a n fisso (δ e Δ⁰ calano con ℓ; nessun bordo superiore trovato, né nei dati n = 2, 3 fino a ℓ_m = 32, 16, né nel modello). Il bordo inferiore ℓ_U(n) **non scappa e non si chiude**: in ℓ_m vale 25,8 (n = 2), 9,5 (n = 3), ≈ 8,0 (n = 4), 7,87 (n = 6), cioè scende e si appiattisce vicino al valore del modello di stringa (7,91 [S]). In ℓ = 4n/β nominale vale 11,4; 6,4; 6,0; 6,4. N non è misurato: nel modello [S] con le masse dei glueball misurate (E₀⁺⁺ a n = 4, 6) il bordo ℓ_N è 7,3 (n = 4) e 6,8 (n = 6), **sotto** il bordo di U; a n = 6, ℓ_m = 8 il modello dà Δ⁰ ≈ 2·10⁻⁴.
2. **Λ [S].** Il bordo di U in ℓ_m resta ≈ 7,9–8,0 per n = 4, 6. Se resta lì, il bordo nominale ℓ = 4n/β sale lentamente verso ≈ 8,0 (n = 8: 6,8; 12: 7,1; 16: 7,3; ∞: 7,95), quindi **Λ ≈ 8–9** (bordo asintotico + granularità 4/β ≤ 0,5–1 a β ≥ 4–8). Con Λ = 8,5 il lemma ordinario darebbe m/g² > 0,306/Λ ≈ 0,036. **Solo n ≤ 6 è misurato**: n = 8, 12 decidono (§6).
3. **W non è completo [N]:** manca G1 per n = 2, 3, 4 (stimato con ρ = δ_G2/δ_G1 misurato solo a n = 6), mancano **G3 e G4 per tutti gli n** (coda non ancora arrivata). W qui è quindi un intervallo di scenari (§3), con il solo vincolo necessario "G2 da solo" come limite rigoroso (dalla subadditività, [D] `vortex-bounds/`). N non è deciso dai dati (Δ⁰ da Δ − T: σ ≈ 0,017 a n = 6, `lemma-N/` §3).

## 1. Dati usati (letti/copiati; nulla è stato rilanciato)
| Dato | Origine | Contenuto |
|---|---|---|
| Twist n = 2, 3 | `kappa-coarse/out_prod/` (griglie complete a 17 nodi) | solo G2 (n×2n×n modo 1), ℓ_m = 4…32 (n = 2), 4…16 (n = 3) |
| Twist n = 4, 6 | `data/out_prod/` (rsync da `workstation:center-twist/out_prod/`, 11 MB, esclusi ckpt/log) | n = 6: G2 a ℓ_m = 6(8 nodi), 7, 8, 9; G1 a ℓ_m = 7, 8, 9 (15–16 nodi su 17); n = 4: G2 a ℓ_m = 7, 8 (8 nodi su 17: solo i 4 nodi |λ| = 0,125…0,875; ℓ_m = 9 inutilizzabile); **G3, G4: nessuno** |
| Piano della coda | `data/jobs_prod.txt` (816 lavori) → `out_queue_progress.txt` | cosa è fatto/mancante per (n, ℓ_m, geometria) |
| Energie | `data/out_flux/` (13 MB) → `analyze_flux.py` su `data/out_flux_long/` (collegamenti simbolici ai soli toroidi lunghi) | E₀⁺⁺ su 8×8×24 (n = 4, ℓ_m = 10, 11) e 12×6×36, 12×12×36 (n = 6, ℓ_m = 8…11). **Mancano** 4×4×24, 8×4×24, 6×6×36 (lavori mai lanciati, coda flussi in pausa dalle 11:37) e le coppie di toroidi a β grande; `nS_table_workstation.csv` (n_S a σ ≈ 0,03) non decide nulla di utile |
| Modello | `fixed-box/string_model.py`, `lemma-N/neutral_model.py` (importati) | E₀(L), 0⁺⁺ = 4,72√σ, 2^± = 7,8√σ, stati a più toreleoni; ℓ_modello = L√σ/0,3351 |

Convenzioni: ℓ = 4n/β (scala del lemma); ℓ_m = 3,972 n/β (1 + 0,9/β) (scala calibrata di `gen_twist_jobs.py`/`kappa-coarse/`; ℓ_m/ℓ = 0,993(1 + 0,9/β) → 0,993 per β → ∞). **Attenzione:** la colonna «ℓ» di `kappa-coarse/` e `delta_table.txt` è ℓ_m. Soglia U usata: W ≤ **0,0459** (il budget esatto è 0,045904: arrotondato per difetto).

## 2. Quadratura dei twist per insiemi di nodi incompleti [N]
F_v = −log(Z_k/Z₀) = β∫_{−1}^{1}⟨S⟩_λ dλ; S(λ) ≈ ±8,9 è quasi dispari, la parte pari (che sola contribuisce) è ≈ 10⁻². I lavori lunghi della coda sono quelli con peso di Simpson 4 (|λ| dispari·0,125): senza gli altri nodi `twist_analyze.py` salta il gruppo. `twistlib.py` interpola la parte pari sulle coppie ±λ disponibili (spline cubica pari, estrapolata a ±1 se mancano) e integra esattamente; errore statistico per propagazione lineare, errore di interpolazione = |spline − pchip|.
**Validazione** (`out_validate_quadrature.txt`): su 44 gruppi completi a 17 nodi, usando solo la mezza griglia di 8 nodi (le stesse della coda a n = 4) si riproduce Simpson con z medio −0,09 e rms 0,51 (z in unità dell'errore della mezza griglia); sui gruppi completi il metodo coincide con Simpson entro 0,1–1 σ e riproduce `kappa-coarse/delta_table.txt` (es. n = 2, ℓ_m = 26: 0,00695 contro 0,00696). Gruppi con < 10 blocchi in un nodo (n = 4, ℓ_m = 8: min 9 blocchi, mediana 26; n = 6 G1, ℓ_m = 7: min 5) hanno barre d'errore meno affidabili (marcati).

## 3. Budget U: scenari per i pezzi mancanti
Su ogni toro d_i = D_i/4, D = Σ_{k≠0} δ_k, e 1 − p₀ = d. Per la subadditività δ₁₁ ≤ δ₁₀ + δ₀₁ e δ₁₁ ≥ max(δ₁₀, δ₀₁) [D, `vortex-bounds/`]: D₁ ≤ 4δ_G1 (toro simmetrico), 2δ_G2 ≤ D₂ ≤ 2(δ_G2 + δ_G3), D₃ ≤ 4δ_G4. Con ρ = δ_G2/δ_G1, r₃ = δ_G3/δ_G2, r₄ = δ_G4/δ_G2:
W ≤ 8[−log(1−δ_G2/ρ)] + 4[−log(1−(1+r₃)δ_G2/2)] + 2[−log(1−r₄δ_G2)].
Scenari: **nec** = solo G2: W ≥ 4[−log(1−δ_G2/2)] (**limite necessario rigoroso su W**; U non può valere sotto questo bordo); **opt** ρ = 2,2, r₃ = r₄ = 0; **cent** ρ = 1,8, r₃ = r₄ = 0; **pess** ρ = 1,5, r₃ = r₄ = 1 (G3, G4 grandi come G2: molto pessimistico; nel modello r₃, r₄ ≲ 10⁻³, `center-twist/out_string_twist.txt`). ρ misurato a n = 6: 1,55 ± 0,04 (ℓ_m = 7), 2,20 ± 0,34 (ℓ_m = 8, vicino al bordo); ordine dominante di accoppiamento forte: 2; modello di stringa: 1,76.
Soglie su δ_G2 per W = 0,0459: nec 0,0228; opt 0,0081; cent 0,0071; pess 0,0040.

## 4. Mappa misurata: δ_G2 e W [N]
(`out_window_map.txt` §8; δ = 1 − Z_k/Z₀ sul toro n×2n×n modo 1; U = W_cent + 1σ ≤ 0,0459.)

| n | ℓ_m | ℓ = 4n/β | β | δ_G2 ± err | W_nec | W_cent | W_pess | U (cent) |
|---|---|---|---|---|---|---|---|---|
| 2 | 24 / 26 / 28 | 10,9 / 11,4 / 12,0 | 0,736 / 0,699 / 0,667 | 0,00842 / 0,00695 / 0,00578 (± 0,00012) | | | | bordo a ℓ_m ≈ 25,8 |
| 3 | 9 | 6,19 | 1,9387 | 0,01034 ± 0,00040 | 0,021 | 0,067 | 0,118 | no |
| 3 | 10 | 6,70 | 1,7906 | 0,00478 ± 0,00038 | 0,0096 | 0,031 | 0,054 | sì |
| 4 | 7 | 5,41 | 2,9600 | 0,02650 ± 0,00031 | 0,053 | 0,172 | 0,304 | no |
| 4 | 8 | 6,02 | 2,6585 | 0,00738 ± 0,00047 (min 9 blocchi) | 0,0148 | 0,0477 | 0,084 | al limite (+1σ no) |
| 6 | 7 | 5,79 | 4,1442 | 0,02742 ± 0,00030 | 0,055 | 0,178 | 0,314 | no |
| 6 | 8 | 6,48 | 3,7032 | 0,00577 ± 0,00029 | 0,0116 | 0,0372 | 0,0655 | sì |
| 6 | 9 | 7,15 | 3,3579 | 0,00052 ± 0,00028 | 0,0010 | 0,0033 | 0,0059 | sì |

Con G1 misurato (n = 6, G3 = G4 = 0): W = 0,0326 ± 0,0031 a ℓ_m = 8 (ℓ = 6,48): **U vale**, margine 0,013; con G3 = G4 = G2 sarebbe 0,0558 ± 0,0035: **non** vale. A ℓ_m = 7: W = 0,198. A ℓ_m = 9: 0,0032 ± 0,0021 (G1 compatibile con 0).
Nota: a ℓ_m = 7 si ha δ_G2(n = 6) = 0,0274 ≳ δ_G2(n = 4) = 0,0265 (a n = 3: 0,0479): a taglia fisica fissa il difetto **non** continua a calare con n sotto ℓ_m ≈ 7,5; a ℓ_m = 8 invece cala (0,0209; 0,0074; 0,0058 per n = 3, 4, 6) e a ℓ_m = 9 (0,0103; non misurato; 0,0005).

## 5. Finestre: bordo inferiore per n
(`out_window_map.txt` §2, §6, §7. Errore tra parentesi = intervallo 16–84 % del Monte Carlo sui due punti di bracketing (solo statistico); la dispersione fra scenari è più grande ed è riportata a parte; * = estrapolazione di un ultimo passo.)

| n | **U**: ℓ_m (cent) | scenari nec … opt … pess (ℓ_m) | **U**: ℓ nominale (cent) | **N** (modello [S], gf) | N: ℓ_m | **finestra [bordo, Λ)** ℓ_m / ℓ | limita |
|---|---|---|---|---|---|---|---|
| 2 | 25,8 [25,6; 25,9] | 16,2 … 24,4 … > 32 | 11,4 | n.d. (gf 0,8–1,0 assunto) | 6,8–7,4 | [25,8 / 11,4, ∞) | U |
| 3 | 9,49 [9,43; 9,54] | 7,9 … 9,3 … 10,3 | 6,44 | n.d. (gf 0,8–1,0 assunto) | 6,8–7,4 | [9,5 / 6,4, ∞) | U |
| 4 | 8,03* [7,98; 8,08] | 7,1 … 7,9 … 8,5* | 6,04* | gf = 0,81–0,83 (8×8, ℓ_m = 10–11) | 7,2–7,3 | [8,0 / 6,0, ∞) | U |
| 6 | 7,87 [7,84; 7,89]; **diretto con G1 misurato: 7,81 [7,77; 7,85]** | 7,1 … 7,8 … 8,15 | 6,39 (diretto 6,35) | gf = 0,97–1,08 (12×6, 12×12) | 6,75–6,8 | [7,87 / 6,39, ∞) | U |

Per n = 4 il punto ℓ_m = 8 (δ = 0,00738) è appena sopra la soglia cent (0,00711) e il punto successivo (ℓ_m = 9) non è ancora utilizzabile: il bordo 8,03 è un'estrapolazione di ≈ 0,03 in ℓ_m (il limite 7,92 dello scenario opt è invece interpolato). **Nessun bordo superiore:** a n = 2, 3 δ_G2 decresce monotono in ℓ fino a ℓ_m = 32, 16 (a n = 2 si resta sotto 0,0042); nel modello Δ⁰ decresce con ℓ. Il limite superiore Λ viene dal lemma (m/g² > 0,306/Λ), non da U o N.
N: Δ⁰ = 0,004 a ℓ_N = 6,75 (gf = 1), 6,92 (0,9), 7,39 (0,8), 7,81 (0,75), 8,35 (0,7) [S, `neutral_model.py` con masse dei glueball × gf, parte di flusso invariata]. Margine ×11 a ℓ = 7,76 con gf = 1.

**Glueball misurati** (E₀⁺⁺, `analyze_flux.py`, fit con plateau automatico; confrontati con 4,72√σ·a, a√σ = 0,3351 ℓ_m/n) [N]: n = 6: gf = 0,965 ± 0,002 (ℓ_m = 11, 12×12), 0,995 ± 0,004 (10), 1,084 ± 0,004 (9), **1,015 ± 0,035 (8)**; 12×6: 0,966; 1,012. n = 4 (solo 8×8): **0,81 (ℓ_m = 11, 2 punti, non verificato), 0,83 (ℓ_m = 10)**; README `flux-box/` punto 3: 4×4×24, ℓ_m = 8, 2,90 ± 0,06 → gf ≈ 0,92 (non verificato). Lettura [S]: gli artefatti di reticolo sul glueball sono −17 … −19 % a n = 4 e ≈ 0 a n = 6: N si **allarga** con n; non misurati: slice n×n (peso 4) a n = 4, 6 e qualunque dato a n = 2, 3, 8.

**Che cosa NON decide N:** (i) è un modello [S] con masse misurate solo su un sottoinsieme di slice e ℓ_m; (ii) la misura diretta Δ⁰ = Δ − T (`lemma-N/` §3) dà −0,002 ± 0,017, −0,004 ± 0,022, +0,008 ± 0,070 a ℓ_m = 9, 8, 7 (n = 6), 4–6 volte sopra la soglia; (iii) il referee di `lemma-N/` nota che serve un confronto fine/grosso delle tracce neutre (P⁰), aperto. Il controesempio gaussiano (N non segue da U) resta valido.

## 6. Tendenza con n, Λ, e che cosa misurare
- **Tendenza [N + S].** ℓ_m,U(n): 25,8 → 9,5 → 8,0 → 7,9 (n = 2, 3, 4, 6). Differenza 4 → 6: −0,16 ± 0,1 (scenario cent; con lo scenario nec 7,12 → 7,12; opt 7,92 → 7,78): **piatta entro l'errore**; un adattamento ℓ_∞ + c/n^p non è vincolato (3 punti, e la forma non è una potenza semplice: da 3 a 4 cala di 1,5, da 4 a 6 di ≈ 0,15). Il modello di stringa dà 7,91 per la condizione sufficiente e i dati n = 4, 6 stanno a 7,9–8,0: **nessun segno di fuga**; ma ℓ_∞ ∈ [7,5; 8,3] non è escludibile con n ≤ 6 (a ℓ_m = 7 la curva di n = 6 sta sopra quella di n = 4).
- **Λ [S]:** Λ ≈ sup_n ℓ_edge(n) + granularità. In ℓ_m ≈ 8,0–8,15 (cent … pess, n = 4, 6); in ℓ nominale il bordo vale 6,0–6,4 oggi e sale verso ≈ 8,0 per n grande (tabella in `out_window_map.txt` §7), quindi **Λ ≈ 8–9**; m/g² > 0,306/Λ ≈ 0,034–0,038.
- **Geometrie/twist mancanti per completare W** (`out_queue_progress.txt`; ≈ 155 ore-core ≈ 6–7 h con 24 lavori sulla workstation): **G3 e G4 per tutti gli n e ℓ_m (0 % fatti)**; G1 a n = 4 (ℓ_m = 6…11: 0 %); G1 a n = 6 al 94–96 % (ℓ_m = 7, 8, 9), 0 % a ℓ_m = 6, 10, 11; G2 a n = 4: ℓ_m = 7 al 66 %, 8 al 42 %, 9 all'8 %, 6, 10, 11 allo 0 %; G2 a n = 6: ℓ_m = 7, 8, 9 completi, ℓ_m = 6 al 67 %, 10, 11 allo 0 %. Nessun dato G1, G3, G4 a n = 2, 3 (richiederebbe nuovi lavori; costano poco: n = 2, 3 sono economici).
- **Misure per decidere** (costi [S] in `out_cost_estimates.txt`, 24 lavori, ricetta di `gen_twist_jobs.py`): (a) terminare la coda (G1, G3, G4 a n = 4, 6): chiude W a n = 4, 6; (b) **n = 8 a ℓ_m = 7,5; 8; 8,5** (β ≈ 5,0; 4,73; 4,5), G1 + G2 a σ(δ) = 10⁻³: ≈ 95–120 ore-core per ℓ_m, più G3, G4 a σ = 2·10⁻³ ≈ 50 ore-core ⇒ ≈ 500 ore-core ≈ 20 h; (c) **n = 12 a ℓ_m = 8** (β = 6,75): G1 + G2 a σ = 10⁻³ ≈ 985 ore-core, a σ = 2·10⁻³ ≈ 250 ore-core (≈ 8–35 h): dà il bordo di U a ± 0,1–0,2; costa ∝ n⁶/ℓ²; n = 16 (≈ 5000 ore-core a σ = 10⁻³) solo se (b)–(c) non bastano; (d) spettroscopia 0⁺⁺ sui toroidi n×n×6n e 2n×n×6n a n = 4, 6, 8 (4×4×24, 8×4×24, 6×6×36: i lavori di `jobs_flux.txt` mai lanciati) per gf sulla slice di peso 4, e Δ(n; β) a σ ≲ 2·10⁻³ per Δ⁰ diretto. **Criterio di decisione:** se i bordi ℓ_m,U a n = 8, 12 restano ≤ 8,1 (variazione < 0,2 per raddoppio), il nucleo è plausibile con Λ ≈ 8–9; se crescono di ≥ 0,3 a ogni raddoppio, la finestra scappa (Λ non finito) e la strada va rivista.

## 7. Limiti
(1) Solo n ≤ 6 con dati; G3, G4 e G1 (n ≤ 4) non misurati: gli scenari non sono dimostrazioni; il solo limite rigoroso è "nec". (2) Istantanea parziale: le barre sui punti n = 4 sono provvisorie (min 9 blocchi). (3) La barra statistica sui bordi non include la dispersione fra scenari (± 0,1–0,3 in ℓ_m) né la calibrazione ℓ_m ↔ ℓ. (4) N è un modello con masse misurate in pochi punti; ℓ_m e ℓ del modello coincidono per ipotesi (√σ/g² = 0,3351 [K via `fixed-box/`]). (5) Nessun referee; nessun certificato; U ∧ N restano congetture [C].

## 8. File e riproduzione
`bash coverage-map/run_all.sh` (portatile, 1 thread, ≈ 1 min). `twistlib.py` (caricamento + quadratura); `validate_quadrature.py` → `out_validate_quadrature.txt`; `twist_table.py` → `out_twist_table.txt`, `twist_table.json`; `queue_progress.py` → `out_queue_progress.txt`; `window_map.py` → `out_window_map.txt` (finestre, scenari, N); `cost_estimates.py` → `out_cost_estimates.txt`; `out_flux_energies.txt/.csv` (da `flux-box/analyze_flux.py`); `data/` (dati copiati dalla workstation in sola lettura, `SNAPSHOT_TIME.txt`, `jobs_prod.txt`, `jobs_flux.txt`, `nS_table_workstation.csv`, `kappa46/analysis_partial.txt` della workstation — la sua analisi salta i gruppi incompleti e non è usata).

---

## English version

# coverage-map — Numerical coverage map of the nucleus (U ∧ N at bounded size)

Claude Sonnet 5.5, 10 Dec 2026. **Not reviewed.** Numerical work: **no certificate**. Labels: **[N]** numerical (Monte Carlo, double, statistical/interpolation errors declared);
**[S]** model or estimate; **[D]** proved in the cited threads (used, not re-proved); **[C]** open.
Written only in `coverage-map/`; read-only on the workstation (rsync/scp of data, nothing launched, no process touched).
Data snapshot: `data/SNAPSHOT_TIME.txt` (10 Dec 2026, 15:23 UTC; **the workstation queue is still running**, ≈ 155 core-hours ≈ 7 h left: rerun `bash coverage-map/run_all.sh` after an `rsync` to refresh everything).

## 0. In brief
1. **Question.** For each n: the window in ℓ = 4n/β where U (W = Σ w_i[−log(1−d_i)] ≤ 0.0459, w = (8,4,2)) and N (Δ⁰ ≤ 0.004) hold. **Result [N, partial]:** both U and N are **lower** limits in ℓ at fixed n (δ and Δ⁰ fall with ℓ; no upper edge found, neither in the n = 2, 3 data up to ℓ_m = 32, 16, nor in the model). The lower edge ℓ_U(n) **neither escapes nor closes**: in ℓ_m it is 25.8 (n = 2), 9.5 (n = 3), ≈ 8.0 (n = 4), 7.87 (n = 6), i.e. it decreases and flattens near the string-model value (7.91 [S]). In nominal ℓ = 4n/β: 11.4; 6.4; 6.0; 6.4. N is not measured: in the model [S] with the measured glueball masses (E₀⁺⁺ at n = 4, 6) the edge ℓ_N is 7.3 (n = 4) and 6.8 (n = 6), **below** the U edge; at n = 6, ℓ_m = 8 the model gives Δ⁰ ≈ 2·10⁻⁴.
2. **Λ [S].** The U edge in ℓ_m stays ≈ 7.9–8.0 for n = 4, 6. If it stays there, the nominal edge ℓ = 4n/β rises slowly toward ≈ 8.0 (n = 8: 6.8; 12: 7.1; 16: 7.3; ∞: 7.95), hence **Λ ≈ 8–9** (asymptotic edge + granularity 4/β ≤ 0.5–1 at β ≥ 4–8). With Λ = 8.5 the ordinary lemma gives m/g² > 0.306/Λ ≈ 0.036. **Only n ≤ 6 is measured**: n = 8, 12 decide (§6).
3. **W is not complete [N]:** G1 is missing for n = 2, 3, 4 (estimated through ρ = δ_G2/δ_G1, measured only at n = 6), **G3 and G4 are missing for all n** (queue not there yet). W is therefore an interval of scenarios (§3), the only rigorous constraint being the necessary "G2 alone" bound (subadditivity, [D] `vortex-bounds/`). N is not decided by data (Δ⁰ from Δ − T: σ ≈ 0.017 at n = 6, `lemma-N/` §3).

## 1. Data used (read/copied; nothing relaunched)
| Data | Source | Content |
|---|---|---|
| Twists n = 2, 3 | `kappa-coarse/out_prod/` (complete 17-node grids) | G2 only (n×2n×n mode 1), ℓ_m = 4…32 (n = 2), 4…16 (n = 3) |
| Twists n = 4, 6 | `data/out_prod/` (rsync from `workstation:center-twist/out_prod/`, 11 MB, ckpt/logs excluded) | n = 6: G2 at ℓ_m = 6 (8 nodes), 7, 8, 9; G1 at ℓ_m = 7, 8, 9 (15–16 of 17 nodes); n = 4: G2 at ℓ_m = 7, 8 (8 of 17 nodes: only |λ| = 0.125…0.875; ℓ_m = 9 unusable); **G3, G4: none** |
| Queue plan | `data/jobs_prod.txt` (816 jobs) → `out_queue_progress.txt` | what is done/missing per (n, ℓ_m, geometry) |
| Energies | `data/out_flux/` (13 MB) → `analyze_flux.py` on `data/out_flux_long/` (symlinks to the long tori only) | E₀⁺⁺ on 8×8×24 (n = 4, ℓ_m = 10, 11) and 12×6×36, 12×12×36 (n = 6, ℓ_m = 8…11). **Missing:** 4×4×24, 8×4×24, 6×6×36 (jobs never launched, flux queue paused since 11:37) and the large-β tori; `nS_table_workstation.csv` (n_S at σ ≈ 0.03) decides nothing useful |
| Model | `fixed-box/string_model.py`, `lemma-N/neutral_model.py` (imported) | E₀(L), 0⁺⁺ = 4.72√σ, 2^± = 7.8√σ, multi-torelon states; ℓ_model = L√σ/0.3351 |

Conventions: ℓ = 4n/β (lemma scale); ℓ_m = 3.972 n/β (1 + 0.9/β) (calibrated scale of `gen_twist_jobs.py`/`kappa-coarse/`; ℓ_m/ℓ = 0.993(1 + 0.9/β) → 0.993 as β → ∞). **Caution:** the column "ℓ" of `kappa-coarse/` and `delta_table.txt` is ℓ_m. U threshold used: W ≤ **0.0459** (exact budget 0.045904: rounded down).

## 2. Twist quadrature on incomplete node sets [N]
F_v = −log(Z_k/Z₀) = β∫_{−1}^{1}⟨S⟩_λ dλ; S(λ) ≈ ±8.9 is almost odd, the even part (the only one that contributes) is ≈ 10⁻². The long jobs of the queue are those with Simpson weight 4 (odd multiples of 0.125 in |λ|): without the other nodes `twist_analyze.py` skips the group. `twistlib.py` interpolates the even part on the available ±λ pairs (even cubic spline, extrapolated to ±1 if the ends are missing) and integrates exactly; statistical error by linear propagation, interpolation error = |spline − pchip|.
**Validation** (`out_validate_quadrature.txt`): on 44 complete 17-node groups, using only the 8-node half grid (the same as the n = 4 queue data) reproduces Simpson with mean z = −0.09 and rms 0.51 (z in units of the half-grid error); on complete groups the method agrees with Simpson within 0.1–1 σ and reproduces `kappa-coarse/delta_table.txt` (e.g. n = 2, ℓ_m = 26: 0.00695 vs 0.00696). Groups with < 10 blocks at a node (n = 4, ℓ_m = 8: min 9 blocks, median 26; n = 6 G1, ℓ_m = 7: min 5) have less reliable error bars (flagged).

## 3. U budget: scenarios for the missing pieces
On each torus d_i = D_i/4, D = Σ_{k≠0} δ_k, and 1 − p₀ = d. By subadditivity δ₁₁ ≤ δ₁₀ + δ₀₁ and δ₁₁ ≥ max(δ₁₀, δ₀₁) [D, `vortex-bounds/`]: D₁ ≤ 4δ_G1 (symmetric torus), 2δ_G2 ≤ D₂ ≤ 2(δ_G2 + δ_G3), D₃ ≤ 4δ_G4. With ρ = δ_G2/δ_G1, r₃ = δ_G3/δ_G2, r₄ = δ_G4/δ_G2:
W ≤ 8[−log(1−δ_G2/ρ)] + 4[−log(1−(1+r₃)δ_G2/2)] + 2[−log(1−r₄δ_G2)].
Scenarios: **nec** = G2 alone: W ≥ 4[−log(1−δ_G2/2)] (**rigorous necessary bound on W**; U cannot hold below this edge); **opt** ρ = 2.2, r₃ = r₄ = 0; **cent** ρ = 1.8, r₃ = r₄ = 0; **pess** ρ = 1.5, r₃ = r₄ = 1 (G3, G4 as large as G2: very pessimistic; in the model r₃, r₄ ≲ 10⁻³, `center-twist/out_string_twist.txt`). ρ measured at n = 6: 1.55 ± 0.04 (ℓ_m = 7), 2.20 ± 0.34 (ℓ_m = 8, near the edge); leading strong-coupling order: 2; string model: 1.76.
Thresholds on δ_G2 for W = 0.0459: nec 0.0228; opt 0.0081; cent 0.0071; pess 0.0040.

## 4. Measured map: δ_G2 and W [N]
(`out_window_map.txt` §8; δ = 1 − Z_k/Z₀ on the n×2n×n torus, mode 1; U = W_cent + 1σ ≤ 0.0459.)

| n | ℓ_m | ℓ = 4n/β | β | δ_G2 ± err | W_nec | W_cent | W_pess | U (cent) |
|---|---|---|---|---|---|---|---|---|
| 2 | 24 / 26 / 28 | 10.9 / 11.4 / 12.0 | 0.736 / 0.699 / 0.667 | 0.00842 / 0.00695 / 0.00578 (± 0.00012) | | | | edge at ℓ_m ≈ 25.8 |
| 3 | 9 | 6.19 | 1.9387 | 0.01034 ± 0.00040 | 0.021 | 0.067 | 0.118 | no |
| 3 | 10 | 6.70 | 1.7906 | 0.00478 ± 0.00038 | 0.0096 | 0.031 | 0.054 | yes |
| 4 | 7 | 5.41 | 2.9600 | 0.02650 ± 0.00031 | 0.053 | 0.172 | 0.304 | no |
| 4 | 8 | 6.02 | 2.6585 | 0.00738 ± 0.00047 (min 9 blocks) | 0.0148 | 0.0477 | 0.084 | borderline (+1σ: no) |
| 6 | 7 | 5.79 | 4.1442 | 0.02742 ± 0.00030 | 0.055 | 0.178 | 0.314 | no |
| 6 | 8 | 6.48 | 3.7032 | 0.00577 ± 0.00029 | 0.0116 | 0.0372 | 0.0655 | yes |
| 6 | 9 | 7.15 | 3.3579 | 0.00052 ± 0.00028 | 0.0010 | 0.0033 | 0.0059 | yes |

With G1 measured (n = 6, G3 = G4 = 0): W = 0.0326 ± 0.0031 at ℓ_m = 8 (ℓ = 6.48): **U holds**, margin 0.013; with G3 = G4 = G2 it would be 0.0558 ± 0.0035: **fails**. At ℓ_m = 7: W = 0.198. At ℓ_m = 9: 0.0032 ± 0.0021 (G1 compatible with 0).
Note: at ℓ_m = 7, δ_G2(n = 6) = 0.0274 ≳ δ_G2(n = 4) = 0.0265 (n = 3: 0.0479): at fixed physical size the defect does **not** keep falling with n below ℓ_m ≈ 7.5; at ℓ_m = 8 it does (0.0209; 0.0074; 0.0058 for n = 3, 4, 6), and at ℓ_m = 9 (0.0103; not measured; 0.0005).

## 5. Windows: lower edge per n
(`out_window_map.txt` §2, §6, §7. Error in brackets = 16–84 % interval of the Monte Carlo over the two bracketing points (statistical only); the spread between scenarios is larger and given separately; * = extrapolation of one last step.)

| n | **U**: ℓ_m (cent) | scenarios nec … opt … pess (ℓ_m) | **U**: nominal ℓ (cent) | **N** (model [S], gf) | N: ℓ_m | **window [edge, Λ)** ℓ_m / ℓ | limited by |
|---|---|---|---|---|---|---|---|
| 2 | 25.8 [25.6; 25.9] | 16.2 … 24.4 … > 32 | 11.4 | n.a. (gf 0.8–1.0 assumed) | 6.8–7.4 | [25.8 / 11.4, ∞) | U |
| 3 | 9.49 [9.43; 9.54] | 7.9 … 9.3 … 10.3 | 6.44 | n.a. (gf 0.8–1.0 assumed) | 6.8–7.4 | [9.5 / 6.4, ∞) | U |
| 4 | 8.03* [7.98; 8.08] | 7.1 … 7.9 … 8.5* | 6.04* | gf = 0.81–0.83 (8×8, ℓ_m = 10–11) | 7.2–7.3 | [8.0 / 6.0, ∞) | U |
| 6 | 7.87 [7.84; 7.89]; **direct with measured G1: 7.81 [7.77; 7.85]** | 7.1 … 7.8 … 8.15 | 6.39 (direct 6.35) | gf = 0.97–1.08 (12×6, 12×12) | 6.75–6.8 | [7.87 / 6.39, ∞) | U |

For n = 4 the ℓ_m = 8 point (δ = 0.00738) is just above the cent threshold (0.00711) and the next point (ℓ_m = 9) is not usable yet: the edge 8.03 is an extrapolation of ≈ 0.03 in ℓ_m (the opt-scenario value 7.92 is interpolated instead). **No upper edge:** at n = 2, 3 δ_G2 decreases monotonically in ℓ up to ℓ_m = 32, 16 (n = 2 stays below 0.0042); in the model Δ⁰ decreases with ℓ. The upper limit Λ comes from the lemma (m/g² > 0.306/Λ), not from U or N.
N: Δ⁰ = 0.004 at ℓ_N = 6.75 (gf = 1), 6.92 (0.9), 7.39 (0.8), 7.81 (0.75), 8.35 (0.7) [S, `neutral_model.py` with glueball masses × gf, flux part unchanged]. Margin ×11 at ℓ = 7.76 with gf = 1.

**Measured glueballs** (E₀⁺⁺, `analyze_flux.py`, automatic plateau fits; compared with 4.72√σ·a, a√σ = 0.3351 ℓ_m/n) [N]: n = 6: gf = 0.965 ± 0.002 (ℓ_m = 11, 12×12), 0.995 ± 0.004 (10), 1.084 ± 0.004 (9), **1.015 ± 0.035 (8)**; 12×6: 0.966; 1.012. n = 4 (8×8 only): **0.81 (ℓ_m = 11, 2 points, unverified), 0.83 (ℓ_m = 10)**; `flux-box/` README point 3: 4×4×24, ℓ_m = 8, 2.90 ± 0.06 → gf ≈ 0.92 (unverified). Reading [S]: lattice artefacts on the glueball are −17 … −19 % at n = 4 and ≈ 0 at n = 6: N **widens** with n; not measured: the n×n slice (weight 4) at n = 4, 6 and any datum at n = 2, 3, 8.

**What does NOT decide N:** (i) it is a model [S] with masses measured only on a subset of slices and ℓ_m; (ii) the direct estimate Δ⁰ = Δ − T (`lemma-N/` §3) gives −0.002 ± 0.017, −0.004 ± 0.022, +0.008 ± 0.070 at ℓ_m = 9, 8, 7 (n = 6), 4–6 times above the threshold; (iii) the `lemma-N/` referee notes that a fine/coarse comparison of neutral traces (P⁰) is needed, open. The Gaussian counterexample (N does not follow from U) stands.

## 6. Trend with n, Λ, and what to measure
- **Trend [N + S].** ℓ_m,U(n): 25.8 → 9.5 → 8.0 → 7.9 (n = 2, 3, 4, 6). Difference 4 → 6: −0.16 ± 0.1 (cent scenario; nec 7.12 → 7.12; opt 7.92 → 7.78): **flat within errors**; a fit ℓ_∞ + c/n^p is unconstrained (3 points, and the shape is not a simple power: 3 → 4 drops by 1.5, 4 → 6 by ≈ 0.15). The string model gives 7.91 for the sufficient condition and the n = 4, 6 data sit at 7.9–8.0: **no sign of escape**; but ℓ_∞ ∈ [7.5, 8.3] cannot be excluded with n ≤ 6 (at ℓ_m = 7 the n = 6 curve lies above the n = 4 one).
- **Λ [S]:** Λ ≈ sup_n ℓ_edge(n) + granularity. In ℓ_m ≈ 8.0–8.15 (cent … pess, n = 4, 6); in nominal ℓ the edge is 6.0–6.4 today and rises toward ≈ 8.0 for large n (table in `out_window_map.txt` §7), so **Λ ≈ 8–9**; m/g² > 0.306/Λ ≈ 0.034–0.038.
- **Geometries/twists missing to complete W** (`out_queue_progress.txt`; ≈ 155 core-hours ≈ 6–7 h with 24 jobs on the workstation): **G3 and G4 for all n and ℓ_m (0 % done)**; G1 at n = 4 (ℓ_m = 6…11: 0 %); G1 at n = 6 at 94–96 % (ℓ_m = 7, 8, 9), 0 % at ℓ_m = 6, 10, 11; G2 at n = 4: ℓ_m = 7 at 66 %, 8 at 42 %, 9 at 8 %, 6, 10, 11 at 0 %; G2 at n = 6: ℓ_m = 7, 8, 9 complete, ℓ_m = 6 at 67 %, 10, 11 at 0 %. No G1, G3, G4 data at n = 2, 3 (would need new jobs; cheap: n = 2, 3 are inexpensive).
- **Measurements to decide** (costs [S] in `out_cost_estimates.txt`, 24 jobs, `gen_twist_jobs.py` recipe): (a) finish the queue (G1, G3, G4 at n = 4, 6): closes W at n = 4, 6; (b) **n = 8 at ℓ_m = 7.5; 8; 8.5** (β ≈ 5.0; 4.73; 4.5), G1 + G2 at σ(δ) = 10⁻³: ≈ 95–120 core-h per ℓ_m, plus G3, G4 at σ = 2·10⁻³ ≈ 50 core-h ⇒ ≈ 500 core-h ≈ 20 h; (c) **n = 12 at ℓ_m = 8** (β = 6.75): G1 + G2 at σ = 10⁻³ ≈ 985 core-h, at σ = 2·10⁻³ ≈ 250 core-h (≈ 8–35 h): gives the U edge to ± 0.1–0.2; cost ∝ n⁶/ℓ²; n = 16 (≈ 5000 core-h at σ = 10⁻³) only if (b)–(c) do not suffice; (d) 0⁺⁺ spectroscopy on the n×n×6n and 2n×n×6n tori at n = 4, 6, 8 (4×4×24, 8×4×24, 6×6×36: the `jobs_flux.txt` jobs never launched) for gf on the weight-4 slice, and Δ(n; β) at σ ≲ 2·10⁻³ for a direct Δ⁰. **Decision criterion:** if the ℓ_m,U edges at n = 8, 12 stay ≤ 8.1 (change < 0.2 per doubling), the nucleus is plausible with Λ ≈ 8–9; if they grow by ≥ 0.3 per doubling, the window escapes (Λ not finite) and the route must be reconsidered.

## 7. Limits
(1) Only n ≤ 6 has data; G3, G4 and G1 (n ≤ 4) are not measured: the scenarios are not proofs; the only rigorous bound is "nec". (2) Partial snapshot: the n = 4 error bars are provisional (min 9 blocks). (3) The statistical error on the edges does not include the spread between scenarios (± 0.1–0.3 in ℓ_m) nor the ℓ_m ↔ ℓ calibration. (4) N is a model with masses measured at a few points; ℓ_m and the model's ℓ coincide by assumption (√σ/g² = 0.3351 [K via `fixed-box/`]). (5) No referee; no certificate; U ∧ N remain conjectures [C].

## 8. Files and reproduction
`bash coverage-map/run_all.sh` (laptop, 1 thread, ≈ 1 min). `twistlib.py` (loading + quadrature); `validate_quadrature.py` → `out_validate_quadrature.txt`; `twist_table.py` → `out_twist_table.txt`, `twist_table.json`; `queue_progress.py` → `out_queue_progress.txt`; `window_map.py` → `out_window_map.txt` (windows, scenarios, N); `cost_estimates.py` → `out_cost_estimates.txt`; `out_flux_energies.txt/.csv` (from `flux-box/analyze_flux.py`); `data/` (data copied read-only from the workstation, `SNAPSHOT_TIME.txt`, `jobs_prod.txt`, `jobs_flux.txt`, `nS_table_workstation.csv`, the workstation `kappa46/analysis_partial.txt` — its analysis skips incomplete groups and is not used).

---

# SEZIONE 2 (11 dic 2026) — mappa con G1–G4 misurati a n = 4, 6
*English version of this section below: [Section 2 (English)](#section-2-11-dec-2026--map-with-g1g4-measured-at-n--4-6)*

Claude Sonnet 5.5, 11 dic 2026. **Non rivisto** (la Sezione 1 è «corretta con correzioni come mappa di scenari», nota del referee RCM in testa; qui ne tengo conto: «U vale» = esito sotto la configurazione dichiarata, non un'asserzione sui pezzi non misurati). **[N]** numerico, **[S]** stima/modello, **[D]** dimostrato altrove, nessun certificato. Istantanea `data/SNAPSHOT_TIME.txt` = 11 dic 07:17 UTC. Riproduzione: `bash coverage-map/run_all.sh` (rigenera questa sezione; le uscite della Sezione 1 restano quelle del 10 dic, `RUN_SECTION1=1` le rigenera sui dati nuovi). Script: `map2.py` → `out2_map.txt` (tutto), `queue_progress.py` → `out2_queue_progress_{prod,n8}.txt`.

## 2.0 Esito in breve
1. **Coda n = 4, 6 finita:** G1–G4 misurati (griglie complete a 17 nodi, quadratura **ufficiale** di `twist_analyze.py`, errore = √(stat² + |Simpson − trapezi|²)). n = 8: G2 completo a ℓ_m = 7, 8, 9; G1 (8/17 nodi) e G4 (15/17) **provvisori** (spline di `twistlib.py`, validata nella Sezione 1 §2); G3 assente. Restano ≈ 70 ore-core (≈ 3 h) per n = 8.
2. **W a n = 6, ℓ_m = 8** (β = 3,7032, ℓ = 6,481), tutte le geometrie misurate: **sotto 0,0459, ma con margine modesto e dominato dal rumore di G3, G4.** Centrale (D superiore: 4a, 2(b+c), 4d; valori centrali senza troncare): **W = 0,0314 ± 0,0059**; minorante (3a, …, 3d): 0,032 [0,030; 0,035]; posteriore con δ ≥ 0 (gaussiana troncata, conservativo) per il maggiorante: 0,041 [0,037; 0,045], **P(W ≤ 0,0459) = 0,88**. Scomposizione: 8·(−log(1−δ_G1)) = 0,0229 (G1 = 0,00285 ± 0,00028), 4·(−log(1−(δ_G2+δ_G3)/2)) = 0,0153 (G2 = 0,00573, G3 = 0,0019 ± 0,0019), G4 = −0,0034 ± 0,0019 (compatibile con 0: contributo 0 … ≈ 0,005 a 1σ). Con G3 = G4 = 0 (valore del modello di stringa) W = 0,0344. A n = 4, ℓ_m = 8: **sopra** (centrale 0,0473 ± 0,0051; maggiorante 0,055; minorante 0,045 con P(W_lo ≤ 0,0459) = 0,71).
3. **Bordo di U** (W ≤ 0,0459, maggiorante W_hi, mediana [16–84 %] del Monte Carlo; sistematico: PCHIP in ln W; minorante W_lo = bordo necessario):

| n | ℓ_m (W_hi) | ℓ = 4n/β (W_hi) | ℓ_m (W_lo, necessario) | ℓ (W_lo) | stato |
|---|---|---|---|---|---|
| 2 | **25,0** [24,9; 25,1] | 11,16 | — | — | G2 + ρ = 2,0 (calibrato sul certificato), G3 = G4 = 0 certificati ≲ 2·10⁻⁴; **certificato:** U cade a ℓ_m = 24, vale a 32 |
| 3 | 9,39–9,56 | 6,39–6,48 | — | — | solo G2; ρ ∈ [2,0; 1,65]; G3, G4 non misurati |
| 4 | **8,16** [8,11; 8,21] (pchip 8,14) | **6,11** [6,08; 6,14] | 7,97 [7,94; 7,99] | 6,00 | G1–G4 misurati |
| 6 | **7,92** [7,87; 7,96] (pchip 7,89) | **6,42** [6,39; 6,46] | 7,78 [7,75; 7,82] | 6,33 | G1–G4 misurati |
| 8 | 8,29 [8,11; 8,59] (pchip 8,21) | 6,97 [6,85; 7,19] | — | — | **PROVVISORIO**: G3 assente (= 0), G1, G4 parziali; solo G2: 7,92 [7,84; 7,97], ℓ = 6,71 |

(Errori solo statistici + interpolazione; la banda dei pezzi rumorosi G3, G4 è nella differenza W_hi − W_lo ≈ 0,13–0,2 in ℓ_m; in Sezione 1 i bordi di n = 4, 6 erano 8,03 (estrapolato) e 7,87: cambiano di +0,13/+0,05, cioè entro l'errore, perché ora G1, G3, G4 sono misurati e il troncamento a δ ≥ 0 sposta in alto W.)
4. **ρ = δ_G2/δ_G1 misurato a n = 4, 6** [N]: n = 4: 1,40 ± 0,02 (ℓ_m = 6), 1,55 ± 0,03 (7), **1,65 ± 0,10 (8)**, 2,3 ± 0,8 (9); n = 6: 1,34, 1,57 ± 0,03, **2,01 ± 0,22 (8)**; n = 8 (parziale) 1,57 ± 0,13 (7). Vicino al bordo ρ ≈ 1,65–2,0: lo scenario centrale 1,8 della Sezione 1 resta nell'intervallo; per n = 2 il certificato dà ρ = 0,0041625/0,002093 ≈ **2,0**. Rifatti n = 2, 3 con ρ ∈ {1,65; 1,8; 2,0}: bordo n = 2: 26,4 / 25,8 / **25,0**; n = 3: 9,56 / 9,48 / 9,39 (ℓ_m). **Cambia poco:** n = 2 scende di 0,8 con ρ = 2, n = 3 di 0,1.
5. **Confronto col certificato n = 2** (`coarse-cert/` §3) [cert vs N]: scenario G3 = G4 = 0, ρ = 2,0: W = 0,0253 ± 0,0006 a β = 0,6129 (certificato [0,0245; 0,0256] ✓) e 0,0506 ± 0,0007 a β = 0,7359 (certificato [0,0498; 0,0559] ✓); ρ = 1,8 darebbe 0,0272 > 0,0256 (fuori dall'intervallo certificato): **la sovrastima della Sezione 1 a n = 2 era dovuta a ρ = 1,8; ρ = 2 riproduce i certificati.** A β = 0,6667 la mia stima è 0,0348 ± 0,0007 (certificato non fatto; stima [N] del certificato 0,035 ✓). Il certificato conferma G3 ≈ 0 (δ_G3 ∈ [−9·10⁻⁶, 10⁻⁵]) e G4 trascurabile (≤ 2·10⁻⁴ in W) a n = 2, β = 0,6129. Il bordo di n = 2 sta fra ℓ_m = 24 (certificato: U non vale) e 32 (certificato: vale); la stima [N] 25,0 sta in questo intervallo.
6. **N** [S]: nessun dato nuovo di glueball (dati flusso invariati). I twist misurati danno ora la parte a più toreleoni: Δ⁰_multi ≈ 3 Σ_S w_S R_S² (R = D/(4 − D), D maggiorante) = **3,6·10⁻⁴ (n = 4) e 2,0·10⁻⁴ (n = 6) a ℓ_m = 8**, 5·10⁻³ a ℓ_m = 7 (3,7× il modello di stringa, 1,4·10⁻³): la sola parte multi raggiunge 0,004 a ℓ_m ≈ 7,1; con la parte glueball del modello (gf misurati) il bordo di N diventa **7,2–7,5 (n = 4, gf 0,92–0,81) e 7,13–7,15 (n = 6)**, contro 7,3 / 6,8 della Sezione 1: **sempre sotto il bordo di U** (7,9–8,2) di ≥ 0,4–0,8. Al bordo di U la parte multi usa ≲ 10 % del budget 0,004. N resta **non deciso** (glueball solo da modello; Δ − T a σ ≳ 0,017).
7. **Tendenza e n = 8.** Bordo di U (W_hi) in ℓ_m: 8,16 (n = 4), 7,92 (n = 6), 8,29 ± 0,25 provvisorio (n = 8); solo-G2: 8,04; 7,86; 7,92 [7,84; 7,97]. **Piatto entro ±0,15–0,3, senza deriva ≥ 0,3 per raddoppio.** κ_eff(4→6) finale = 0,996 (ℓ_m = 7), 1,023 (ℓ_m = 8) [`center-twist/kappa46/`]: le curve δ_G2(ℓ_m) di n = 4 e 6 coincidono entro 2,5 %; a n = 8, δ_G2 = 0,02817 ± 0,0011 (ℓ_m = 7; n = 6: 0,0275), 0,00678 ± 0,0010 (ℓ_m = 8; n = 6: 0,00573; n = 4: 0,00749): κ(6→8) ≈ 0,98 e ≈ 0,85 ± 0,2, compatibili con 1. In ℓ nominale il bordo vale 6,11 (n = 4), 6,42 (n = 6), ≈ 6,7–7,0 (n = 8, provvisorio): sale come previsto da ℓ_m/ℓ = 0,993(1 + 0,9/β), verso ≈ 8,0 (Sezione 1, §6). **Da n = 8 completo ci si aspetta** (se la deriva è nulla): W_hi(ℓ_m = 8) ≈ 0,04–0,05 [dalla coppia n = 4: 0,055, n = 6: 0,041], bordo ℓ_m ≈ 7,9–8,2, ℓ ≈ 6,7–6,9. Errore dominante a n = 8: σ(δ_G1) = 0,0014 e σ(δ_G4) = 0,0027 (partiali) e G3 assente (≈ 70 ore-core, ≈ 3 h): conviene attendere G1, G3, G4 a n = 8 prima di commentare un bordo a n = 8, e per localizzare il bordo servono ℓ_m = 8,0 e 8,5 (non solo 7, 8, 9: il bracket [8, 9] ha W(9) rumoroso, 0,034 [0,019; 0,056]).
8. **Limiti.** (i) Nessun modo 3 (doppio twist) misurato: D è inquadrato fra 3a/4a, 2max+min/2(b+c), 3d/4d [D]; il bordo W_hi è quello sufficiente. (ii) G3, G4 hanno σ ≈ 0,002 e sono compatibili con 0: il rumore, troncato a δ ≥ 0 (a priori piatto), gonfia W_hi di ≈ 0,005–0,01 (floor W_hi ≈ 0,01–0,02 a ℓ_m ≥ 9); una misura più precisa di G3, G4 (σ = 3·10⁻⁴, ≈ 10× più costosa, n = 6, ℓ_m = 8: ≈ 85 ore-core per G3 e ≈ 330 per G4, `out_cost_estimates.txt` ×(2/0,3)²) abbasserebbe W_hi di ≈ 0,005–0,01 e sposterebbe il bordo di U di ≈ −0,1 in ℓ_m [S]. (iii) Nodi di n = 8 incompleti. (iv) La statistica dei blocchi per punto è ≥ 21 a n = 4, 6; barre e bordi sono solo statistici. (v) N: glueball a n = 4 misurati solo sulla slice 8×8 (ℓ_m = 10, 11), a n = 6 su 12×6, 12×12. (vi) Nessun referee su questa sezione.

---

# Section 2 (11 Dec 2026) — map with G1–G4 measured at n = 4, 6

Claude Sonnet 5.5, 11 Dec 2026. **Not reviewed** (Section 1 is "correct with corrections as a map of scenarios", RCM referee note at the top; here "U holds" means the outcome under the declared configuration, not a claim about unmeasured pieces). **[N]** numerical, **[S]** estimate/model, **[D]** proved elsewhere, no certificate. Snapshot `data/SNAPSHOT_TIME.txt` = 11 Dec 07:17 UTC. Reproduce: `bash coverage-map/run_all.sh` (regenerates this section; Section 1 outputs stay those of 10 Dec, `RUN_SECTION1=1` regenerates them on the new data). Scripts: `map2.py` → `out2_map.txt` (everything), `queue_progress.py` → `out2_queue_progress_{prod,n8}.txt`.

## 2.0 In brief
1. **n = 4, 6 queue finished:** G1–G4 measured (complete 17-node grids, **official** quadrature of `twist_analyze.py`, error = √(stat² + |Simpson − trapezoid|²)). n = 8: G2 complete at ℓ_m = 7, 8, 9; G1 (8/17 nodes) and G4 (15/17) **provisional** (spline of `twistlib.py`, validated in Section 1 §2); G3 absent. ≈ 70 core-hours (≈ 3 h) left for n = 8.
2. **W at n = 6, ℓ_m = 8** (β = 3.7032, ℓ = 6.481), all geometries measured: **below 0.0459, with a modest margin dominated by the noise of G3, G4.** Central (upper D: 4a, 2(b+c), 4d; central values untruncated): **W = 0.0314 ± 0.0059**; lower bracket (3a, …, 3d): 0.032 [0.030; 0.035]; posterior with δ ≥ 0 (truncated Gaussian, conservative) for the upper bound: 0.041 [0.037; 0.045], **P(W ≤ 0.0459) = 0.88**. Breakdown: 8·(−log(1−δ_G1)) = 0.0229 (G1 = 0.00285 ± 0.00028), 4·(−log(1−(δ_G2+δ_G3)/2)) = 0.0153 (G2 = 0.00573, G3 = 0.0019 ± 0.0019), G4 = −0.0034 ± 0.0019 (compatible with 0: contribution 0 … ≈ 0.005 at 1σ). With G3 = G4 = 0 (string-model value) W = 0.0344. At n = 4, ℓ_m = 8: **above** (central 0.0473 ± 0.0051; upper 0.055; lower 0.045 with P(W_lo ≤ 0.0459) = 0.71).
3. **U edge** (W ≤ 0.0459, upper bound W_hi, median [16–84 %] of the Monte Carlo; systematic: PCHIP in ln W; lower bracket W_lo = necessary edge):

| n | ℓ_m (W_hi) | ℓ = 4n/β (W_hi) | ℓ_m (W_lo, necessary) | ℓ (W_lo) | status |
|---|---|---|---|---|---|
| 2 | **25.0** [24.9; 25.1] | 11.16 | — | — | G2 + ρ = 2.0 (calibrated on the certificate), G3 = G4 = 0 certified ≲ 2·10⁻⁴; **certified:** U fails at ℓ_m = 24, holds at 32 |
| 3 | 9.39–9.56 | 6.39–6.48 | — | — | G2 only; ρ ∈ [2.0; 1.65]; G3, G4 not measured |
| 4 | **8.16** [8.11; 8.21] (pchip 8.14) | **6.11** [6.08; 6.14] | 7.97 [7.94; 7.99] | 6.00 | G1–G4 measured |
| 6 | **7.92** [7.87; 7.96] (pchip 7.89) | **6.42** [6.39; 6.46] | 7.78 [7.75; 7.82] | 6.33 | G1–G4 measured |
| 8 | 8.29 [8.11; 8.59] (pchip 8.21) | 6.97 [6.85; 7.19] | — | — | **PROVISIONAL**: G3 absent (= 0), G1, G4 partial; G2 only: 7.92 [7.84; 7.97], ℓ = 6.71 |

(Statistical + interpolation errors only; the band from the noisy G3, G4 is the W_hi − W_lo difference ≈ 0.13–0.2 in ℓ_m; in Section 1 the n = 4, 6 edges were 8.03 (extrapolated) and 7.87: they move by +0.13/+0.05, within errors, because G1, G3, G4 are now measured and the truncation to δ ≥ 0 shifts W upward.)
4. **ρ = δ_G2/δ_G1 measured at n = 4, 6** [N]: n = 4: 1.40 ± 0.02 (ℓ_m = 6), 1.55 ± 0.03 (7), **1.65 ± 0.10 (8)**, 2.3 ± 0.8 (9); n = 6: 1.34, 1.57 ± 0.03, **2.01 ± 0.22 (8)**; n = 8 (partial) 1.57 ± 0.13 (7). Near the edge ρ ≈ 1.65–2.0: the central scenario 1.8 of Section 1 stays within range; for n = 2 the certificate gives ρ = 0.0041625/0.002093 ≈ **2.0**. Redone n = 2, 3 with ρ ∈ {1.65, 1.8, 2.0}: n = 2 edge 26.4 / 25.8 / **25.0**; n = 3: 9.56 / 9.48 / 9.39 (ℓ_m). **Small change:** n = 2 drops by 0.8 with ρ = 2, n = 3 by 0.1.
5. **Comparison with the n = 2 certificate** (`coarse-cert/` §3) [cert vs N]: scenario G3 = G4 = 0, ρ = 2.0: W = 0.0253 ± 0.0006 at β = 0.6129 (certified [0.0245; 0.0256] ✓) and 0.0506 ± 0.0007 at β = 0.7359 (certified [0.0498; 0.0559] ✓); ρ = 1.8 would give 0.0272 > 0.0256 (outside the certified interval): **the Section 1 overestimate at n = 2 came from ρ = 1.8; ρ = 2 reproduces the certificates.** At β = 0.6667 my estimate is 0.0348 ± 0.0007 (no certificate; the certificate's [N] estimate 0.035 ✓). The certificate confirms G3 ≈ 0 (δ_G3 ∈ [−9·10⁻⁶, 10⁻⁵]) and negligible G4 (≤ 2·10⁻⁴ in W) at n = 2, β = 0.6129. The n = 2 edge lies between ℓ_m = 24 (certified: U fails) and 32 (certified: holds); the [N] estimate 25.0 lies in that interval.
6. **N** [S]: no new glueball data (flux data unchanged). The measured twists now give the multi-torelon part: Δ⁰_multi ≈ 3 Σ_S w_S R_S² (R = D/(4 − D), D upper bound) = **3.6·10⁻⁴ (n = 4) and 2.0·10⁻⁴ (n = 6) at ℓ_m = 8**, 5·10⁻³ at ℓ_m = 7 (3.7× the string model, 1.4·10⁻³): the multi part alone reaches 0.004 at ℓ_m ≈ 7.1; with the model glueball part (measured gf) the N edge becomes **7.2–7.5 (n = 4, gf 0.92–0.81) and 7.13–7.15 (n = 6)**, against 7.3 / 6.8 in Section 1: **always below the U edge** (7.9–8.2) by ≥ 0.4–0.8. At the U edge the multi part uses ≲ 10 % of the 0.004 budget. N remains **undecided** (glueballs from a model only; Δ − T at σ ≳ 0.017).
7. **Trend and n = 8.** U edge (W_hi) in ℓ_m: 8.16 (n = 4), 7.92 (n = 6), 8.29 ± 0.25 provisional (n = 8); G2-only: 8.04; 7.86; 7.92 [7.84; 7.97]. **Flat within ±0.15–0.3, no drift ≥ 0.3 per doubling.** Final κ_eff(4→6) = 0.996 (ℓ_m = 7), 1.023 (ℓ_m = 8) [`center-twist/kappa46/`]: the δ_G2(ℓ_m) curves of n = 4 and 6 coincide within 2.5 %; at n = 8, δ_G2 = 0.02817 ± 0.0011 (ℓ_m = 7; n = 6: 0.0275), 0.00678 ± 0.0010 (ℓ_m = 8; n = 6: 0.00573; n = 4: 0.00749): κ(6→8) ≈ 0.98 and ≈ 0.85 ± 0.2, compatible with 1. In nominal ℓ the edge is 6.11 (n = 4), 6.42 (n = 6), ≈ 6.7–7.0 (n = 8, provisional): it rises as expected from ℓ_m/ℓ = 0.993(1 + 0.9/β), toward ≈ 8.0 (Section 1, §6). **Expected from complete n = 8** (if the drift is zero): W_hi(ℓ_m = 8) ≈ 0.04–0.05 [n = 4 pair: 0.055, n = 6: 0.041], edge ℓ_m ≈ 7.9–8.2, ℓ ≈ 6.7–6.9. Dominant error at n = 8: σ(δ_G1) = 0.0014 and σ(δ_G4) = 0.0027 (partial) and G3 absent (≈ 70 core-hours, ≈ 3 h): wait for G1, G3, G4 at n = 8 before commenting on an n = 8 edge, and to localize the edge ℓ_m = 8.0 and 8.5 are needed (not only 7, 8, 9: the [8, 9] bracket has a noisy W(9), 0.034 [0.019; 0.056]).
8. **Limits.** (i) No mode-3 (double twist) measured: D is bracketed between 3a/4a, 2max+min/2(b+c), 3d/4d [D]; the W_hi edge is the sufficient one. (ii) G3, G4 have σ ≈ 0.002 and are compatible with 0: the noise, truncated at δ ≥ 0 (flat prior), inflates W_hi by ≈ 0.005–0.01 (floor W_hi ≈ 0.01–0.02 at ℓ_m ≥ 9); a more precise G3, G4 (σ = 3·10⁻⁴, ≈ 10× costlier; n = 6, ℓ_m = 8: ≈ 85 core-hours for G3 and ≈ 330 for G4, `out_cost_estimates.txt` ×(2/0.3)²) would lower W_hi by ≈ 0.005–0.01 and move the U edge by ≈ −0.1 in ℓ_m [S]. (iii) Incomplete n = 8 nodes. (iv) Block statistics per point ≥ 21 at n = 4, 6; bars and edges are statistical only. (v) N: glueballs at n = 4 measured only on the 8×8 slice (ℓ_m = 10, 11), at n = 6 on 12×6, 12×12. (vi) No referee on this section.

---

# SEZIONE 3 (11 dic 2026, n = 8 completo)
*English version of this section below: [Section 3 (English)](#section-3-11-dec-2026-n--8-complete)*

Claude Sonnet 5.5, 11 dic 2026. **Non rivisto.** **[N]** numerico, **[S]** stima, **[cert]** valori certificati di `coarse-cert/` (citati, non rifatti). Istantanea `data/SNAPSHOT_TIME.txt` = 11 dic 10:17 UTC: la coda n = 8 è completa (G1–G4 a ℓ_m = 7, 8, 9, tutti i gruppi a 17 nodi, quadratura ufficiale di `twist_analyze.py`; nessun gruppo parziale: `out2_queue_progress_n8.txt` ora dice 0 ore-core residue, la Sezione 2 citava ≈ 70). Uscite: `out3_map.txt` (stesso `map2.py`; `out2_map.txt` resta congelato all'istantanea 07:17), `out3_twist_analyze.txt` (analisi ufficiale), `out3_kappa_{4_6,6_8,4_8}.txt`. `bash coverage-map/run_all.sh` rigenera tutto.

**1. Bordo di U a n = 8** (G1–G4 misurati, W_hi = maggiorante con 4a, 2(b+c), 4d; δ ≥ 0, mediana [16–84 %]): **ℓ_m = 8,24 [8,09; 8,41]** (pchip 8,16), **ℓ = 4n/β = 6,94 [6,84; 7,06]**; bordo necessario (W_lo): ℓ_m = 7,89 [7,80; 7,96], ℓ = 6,69. Solo-G2 (ρ = 1,8 / 2,0, G3 = G4 = 0): ℓ_m = 7,92 / 7,89, ℓ = 6,71 / 6,69. Il bracket è [8, 9] (nessun punto fra 8 e 9: pchip e interpolazione log-lineare differiscono di 0,08).

**2. Tabella n = 2, 3, 4, 6, 8 e deriva** (U, W_hi, ℓ_m / ℓ nominale; errori statistici + interpolazione):

| n | ℓ_m | ℓ = 4n/β | ℓ_m (W_lo) | solo G2 (ρ = 1,8) ℓ_m |
|---|---|---|---|---|
| 2 | 25,0 [24,9; 25,1] | 11,16 | — | 25,8 |
| 3 | 9,39–9,56 | 6,39–6,48 | — | 9,48 |
| 4 | 8,16 [8,11; 8,21] | 6,11 | 7,97 | 8,04 |
| 6 | 7,92 [7,87; 7,96] | 6,42 | 7,78 | 7,86 |
| 8 | **8,24 [8,09; 8,41]** | **6,94** | 7,89 | 7,92 |

**Deriva per raddoppio 4 → 8:** W_hi **+0,08 ± 0,17** (ℓ_m); W_lo −0,08 (± ≈ 0,12); solo-G2 −0,12 (± ≈ 0,07). Il passo 6 → 8 (non un raddoppio) dà +0,32 ± 0,17 solo perché n = 6 è il punto più basso (7,92); la sequenza 8,16; 7,92; 8,24 oscilla di ±0,15, compatibile con il rumore di G3, G4 (σ ≈ 0,002 ciascuno, che a n = 8 pesa ≈ 0,010 in W). **Verdetto sul criterio «deriva < 0,3 per raddoppio» [N, statistico]: soddisfatto a 1σ (limite superiore a 1σ: 0,25) per il maggiorante e chiaramente per il minorante e il solo-G2; NON dimostrato a 2σ per W_hi (0,08 + 2·0,17 = 0,42).** Nessuna deriva sistematica rilevabile da n = 4 a 8; il bordo nominale ℓ sale (6,11 → 6,42 → 6,94) come atteso da ℓ_m/ℓ = 0,993(1 + 0,9/β) (Sezione 1 §6: previsto 6,8 a n = 8 con ℓ_m = 8,0; osservato 6,94 con ℓ_m = 8,24).

**3. W a n = 8, ℓ_m = 8** (β = 4,7283, ℓ = 6,768): **sopra 0,0459 (il maggiorante), il minorante sotto.** Centrale (D superiore, valori non troncati): **W = 0,0528**; maggiorante con δ ≥ 0: 0,0539 [0,0438; 0,0645], **P(W_hi ≤ 0,0459) = 0,22**; minorante (3a, …, 3d): 0,0422 [0,0347; 0,0500], P(W_lo ≤ 0,0459) = 0,68. Scomposizione: 8·(−log(1−δ_G1)) = 0,0255 (G1 = 0,00318 ± 0,00108), 4·(−log(1−(δ_G2+δ_G3)/2)) = 0,0194 (G2 = 0,00678 ± 0,00100, G3 = 0,0029 ± 0,0020), 2δ_G4 = 0,0079 (G4 = 0,0039 ± 0,0024). Con G3 = G4 = 0 (modello): 0,0391 (sotto). Quindi a ℓ_m = 8 **n = 8 non soddisfa U in modo sufficiente** (sopra di 0,007 al centro); il bordo sta a ℓ_m ≈ 8,2 con un'incertezza ≈ ± 0,15 dominata dal rumore di G3, G4 (non di G2, G1). ρ = δ_G2/δ_G1 a n = 8: 1,48 ± 0,10 (ℓ_m = 7); a ℓ_m = 8 G1 non è > 3σ.

**4. κ_eff (C = 1, scala ℓ_m, `kappa_from_mc.py`, solo G2)** [N]: **κ(6→8) = 0,998 ± 0,004 (ℓ_m = 7), 0,986 ± 0,012 (ℓ_m = 8)**; **κ(4→8) = 0,994 ± 0,004 (7), 1,009 ± 0,014 (8)**; κ(4→6) = 0,996 ± 0,001, 1,023 ± 0,005 (finale, invariato). ℓ_m = 9: non risolto (δ_8 < 2σ). Tutti ≈ 1: le curve δ_G2(ℓ_m) di n = 4, 6, 8 si sovrappongono entro l'1–2 % in ℓ_m (a ℓ_m = 8 il valore a n = 8, 0,00678 ± 0,0010, è +18 ± 20 % rispetto a n = 6 ma la pendenza ripida lo traduce in κ = 0,986). Lemma P vale con κ = C = 1 su questi dati [N].

**5. Valori certificati a n = 2 (RCC2, in scala ℓ_m = 32, 28; ℓ = 13,05; 12,0)** [cert, ipotesi DGEMM]: W ∈ [0,025054502; 0,025091897] a β = 0,6129 (ℓ_m = 32) e **W ≤ 0,034867836** a β = 0,6667 (ℓ_m = 28), Δ⁰ ≤ 1,313·10⁻³ a β = 0,6667: **U e N valgono insieme a ℓ_m = 32 e 28 [cert]**; U non vale a ℓ_m = 24 (W ≥ 0,0498 [cert]). Il bordo certificato di n = 2 sta quindi in (24, 28] in ℓ_m, e la mia stima [N] 25,0 (ρ = 2,0, G3 = G4 = 0) vi sta; le mie stime a ℓ_m = 32 (0,0253 ± 0,0006) e 28 (0,0348 ± 0,0007) sono compatibili con i valori certificati (0,02505–0,02509; ≤ 0,034868). **Nelle tabelle di coverage-map «ℓ» dei certificati è ℓ_m; il corrispondente ℓ = 4n/β è 13,05 e 12,0.**

**6. Lettura complessiva [N + S].** Il bordo di U in ℓ_m: 25,0 (n = 2, cert. in (24, 28]); 9,5; 8,16; 7,92; 8,24 (n = 3, 4, 6, 8): dopo n = 3 resta in 7,9–8,2 senza deriva rilevabile; in ℓ nominale 11,2; 6,4; 6,1; 6,4; 6,9. Il valore asintotico plausibile è ℓ_m ≈ 8,0–8,3, quindi **Λ ≈ 8–9 (ℓ nominale ≈ 8,1 al limite)**, invariato rispetto alla Sezione 1. N (modello + twist misurati) resta sotto U di ≥ 0,4–0,8 (bordo combinato ≈ 7,1–7,5); **N non è deciso dai dati** (glueball solo a n = 4, 6 su slice parziali). Limiti: nessun modo 3 misurato (D inquadrato fra minorante e maggiorante); barre solo statistiche; bordi su un bracket a passo 1 in ℓ_m; nessun referee.

---

# Section 3 (11 Dec 2026, n = 8 complete)

Claude Sonnet 5.5, 11 Dec 2026. **Not reviewed.** **[N]** numerical, **[S]** estimate, **[cert]** certified values of `coarse-cert/` (quoted, not redone). Snapshot `data/SNAPSHOT_TIME.txt` = 11 Dec 10:17 UTC: the n = 8 queue is complete (G1–G4 at ℓ_m = 7, 8, 9, all groups with 17 nodes, official quadrature of `twist_analyze.py`; no partial group: `out2_queue_progress_n8.txt` now says 0 core-hours left, Section 2 quoted ≈ 70). Outputs: `out3_map.txt` (same `map2.py`; `out2_map.txt` stays frozen at the 07:17 snapshot), `out3_twist_analyze.txt` (official analysis), `out3_kappa_{4_6,6_8,4_8}.txt`. `bash coverage-map/run_all.sh` regenerates everything.

**1. U edge at n = 8** (G1–G4 measured, W_hi = upper bound with 4a, 2(b+c), 4d; δ ≥ 0, median [16–84 %]): **ℓ_m = 8.24 [8.09; 8.41]** (pchip 8.16), **ℓ = 4n/β = 6.94 [6.84; 7.06]**; necessary edge (W_lo): ℓ_m = 7.89 [7.80; 7.96], ℓ = 6.69. G2 only (ρ = 1.8 / 2.0, G3 = G4 = 0): ℓ_m = 7.92 / 7.89, ℓ = 6.71 / 6.69. The bracket is [8, 9] (no point between 8 and 9: pchip and log-linear interpolation differ by 0.08).

**2. Table n = 2, 3, 4, 6, 8 and drift** (U, W_hi, ℓ_m / nominal ℓ; statistical + interpolation errors):

| n | ℓ_m | ℓ = 4n/β | ℓ_m (W_lo) | G2 only (ρ = 1.8) ℓ_m |
|---|---|---|---|---|
| 2 | 25.0 [24.9; 25.1] | 11.16 | — | 25.8 |
| 3 | 9.39–9.56 | 6.39–6.48 | — | 9.48 |
| 4 | 8.16 [8.11; 8.21] | 6.11 | 7.97 | 8.04 |
| 6 | 7.92 [7.87; 7.96] | 6.42 | 7.78 | 7.86 |
| 8 | **8.24 [8.09; 8.41]** | **6.94** | 7.89 | 7.92 |

**Drift per doubling 4 → 8:** W_hi **+0.08 ± 0.17** (ℓ_m); W_lo −0.08 (± ≈ 0.12); G2-only −0.12 (± ≈ 0.07). The step 6 → 8 (not a doubling) gives +0.32 ± 0.17 only because n = 6 is the lowest point (7.92); the sequence 8.16; 7.92; 8.24 oscillates by ±0.15, compatible with the noise of G3, G4 (σ ≈ 0.002 each, weighing ≈ 0.010 in W at n = 8). **Verdict on the criterion "drift < 0.3 per doubling" [N, statistical]: satisfied at 1σ (1σ upper limit 0.25) for the upper bound and clearly for the lower bound and G2-only; NOT shown at 2σ for W_hi (0.08 + 2·0.17 = 0.42).** No systematic drift detectable from n = 4 to 8; the nominal-ℓ edge rises (6.11 → 6.42 → 6.94) as expected from ℓ_m/ℓ = 0.993(1 + 0.9/β) (Section 1 §6: 6.8 predicted at n = 8 for ℓ_m = 8.0; observed 6.94 with ℓ_m = 8.24).

**3. W at n = 8, ℓ_m = 8** (β = 4.7283, ℓ = 6.768): **above 0.0459 (upper bound), lower bound below.** Central (upper D, untruncated values): **W = 0.0528**; upper bound with δ ≥ 0: 0.0539 [0.0438; 0.0645], **P(W_hi ≤ 0.0459) = 0.22**; lower bound (3a, …, 3d): 0.0422 [0.0347; 0.0500], P(W_lo ≤ 0.0459) = 0.68. Breakdown: 8·(−log(1−δ_G1)) = 0.0255 (G1 = 0.00318 ± 0.00108), 4·(−log(1−(δ_G2+δ_G3)/2)) = 0.0194 (G2 = 0.00678 ± 0.00100, G3 = 0.0029 ± 0.0020), 2δ_G4 = 0.0079 (G4 = 0.0039 ± 0.0024). With G3 = G4 = 0 (model): 0.0391 (below). So at ℓ_m = 8 **n = 8 does not satisfy U in the sufficient sense** (above by 0.007 at the centre); the edge is at ℓ_m ≈ 8.2 with an uncertainty ≈ ± 0.15 dominated by the noise of G3, G4 (not of G2, G1). ρ = δ_G2/δ_G1 at n = 8: 1.48 ± 0.10 (ℓ_m = 7); at ℓ_m = 8 G1 is not > 3σ.

**4. κ_eff (C = 1, ℓ_m scale, `kappa_from_mc.py`, G2 only)** [N]: **κ(6→8) = 0.998 ± 0.004 (ℓ_m = 7), 0.986 ± 0.012 (ℓ_m = 8)**; **κ(4→8) = 0.994 ± 0.004 (7), 1.009 ± 0.014 (8)**; κ(4→6) = 0.996 ± 0.001, 1.023 ± 0.005 (final, unchanged). ℓ_m = 9: unresolved (δ_8 < 2σ). All ≈ 1: the δ_G2(ℓ_m) curves of n = 4, 6, 8 overlap within 1–2 % in ℓ_m (at ℓ_m = 8 the n = 8 value 0.00678 ± 0.0010 is +18 ± 20 % relative to n = 6, but the steep slope turns this into κ = 0.986). Lemma P holds with κ = C = 1 on these data [N].

**5. Certified values at n = 2 (RCC2, in the ℓ_m scale 32, 28; ℓ = 13.05; 12.0)** [cert, DGEMM hypothesis]: W ∈ [0.025054502; 0.025091897] at β = 0.6129 (ℓ_m = 32) and **W ≤ 0.034867836** at β = 0.6667 (ℓ_m = 28), Δ⁰ ≤ 1.313·10⁻³ at β = 0.6667: **U and N hold together at ℓ_m = 32 and 28 [cert]**; U fails at ℓ_m = 24 (W ≥ 0.0498 [cert]). The certified n = 2 edge therefore lies in (24, 28] in ℓ_m, and my [N] estimate 25.0 (ρ = 2.0, G3 = G4 = 0) lies there; my estimates at ℓ_m = 32 (0.0253 ± 0.0006) and 28 (0.0348 ± 0.0007) are compatible with the certified values (0.02505–0.02509; ≤ 0.034868). **In coverage-map tables the "ℓ" of the certificates is ℓ_m; the corresponding ℓ = 4n/β is 13.05 and 12.0.**

**6. Overall reading [N + S].** U edge in ℓ_m: 25.0 (n = 2, cert. in (24, 28]); 9.5; 8.16; 7.92; 8.24 (n = 3, 4, 6, 8): after n = 3 it stays in 7.9–8.2 with no detectable drift; in nominal ℓ 11.2; 6.4; 6.1; 6.4; 6.9. The plausible asymptotic value is ℓ_m ≈ 8.0–8.3, so **Λ ≈ 8–9 (nominal ℓ ≈ 8.1 in the limit)**, unchanged from Section 1. N (model + measured twists) stays below U by ≥ 0.4–0.8 (combined edge ≈ 7.1–7.5); **N is not decided by the data** (glueballs only at n = 4, 6 on partial slices). Limits: no mode 3 measured (D bracketed between lower and upper bounds); statistical bars only; edges on a bracket of step 1 in ℓ_m; no referee.

---

# SEZIONE 4 (11 dic 2026) — coda dei flussi completa: energie, Lemma N con masse misurate, n_S
*English version of this section below: [Section 4 (English)](#section-4-11-dec-2026--complete-flux-queue-energies-lemma-n-with-measured-masses-n_s)*

Claude Sonnet 5.5, 11 dic 2026. **Non rivisto.** **[N]** numerico, **[S]** modello/stima. Istantanea `data/SNAPSHOT_FLUX.txt` (11 dic 16:20 UTC, 1152/1152 lavori, `DONE`). Script: `flux_analysis.py` → `out4_flux_analysis.txt` (tutto); `flux-box/analyze_flux.py` (con `--t n`) → `out4_flux_energies_n{4,6}.txt/.csv`; `nS_analyze2.py` (copia di `flux-box/nS_analyze.py`, **unica modifica:** le slice quadrate L×L sono analizzate sia come n×n sia come 2n×2n con n = L/2; l'originale perdeva la slice 2n×2n) → `out4_nS.txt/.csv`. `bash coverage-map/run_all.sh` rigenera tutto.

**0. Esito in breve.** (i) I toreleoni sono riprodotti dal modello di stringa con σ(ℓ_m): E_F/E_modello = 0,994 (media su 53 fit con χ², min 0,83, max 1,05; σ_eff/σ = 1,00–1,03 per ℓ_m ≤ 8). (ii) Il glueball 0⁺⁺ è E_G = (0,92–1,02)·4,72√σ·a vicino a ℓ_m = 7–8 (n = 4: 0,92 a ℓ_m = 8; n = 6: 1,02), più leggero del 15–20 % solo a ℓ_m ≥ 10 a n = 4. (iii) **Lemma N con le masse misurate [S, conteggio del modello]: Δ⁰ = 4,8·10⁻⁴ (n = 4) e 1,8·10⁻⁴ (n = 6) a ℓ_m = 8 con la parte multi-toreleone del modello; 7,8·10⁻⁴ e 3,4·10⁻⁴ con la parte multi misurata dai twist (più conservativa): margine ×5–8 (n = 4) e ×12–23 (n = 6) sulla soglia 0,004. Bordo di N: ℓ_m = 6,7 / 7,2 (n = 4) e 6,8 / 7,15 (n = 6) (modello / twist), sempre ≥ 0,7 sotto il bordo di U (7,9–8,2).** (iv) **N non è «deciso» come disuguaglianza:** Δ⁰ non è misurato direttamente (Δ − T: σ ≳ 0,017), e il test di completezza del conteggio degli stati (§3) **non** è superato: n_S(n/2) misurato supera il modello di 2–4× (§3). Lettura: numericamente plausibile con margine ≥ ×5, non dimostrato.

**1. Energie** (`out4_flux_analysis.txt` §1; unità del reticolo, a√σ = 0,3351 ℓ_m/n; fit con plateau automatico di `analyze_flux.py`; * = massa efficace a 2 punti, solo limite superiore di E₀). Valori vicini al bordo di U (ℓ_m = 8) e a ℓ_m = 7, 9:

| n | slice | ℓ_m | E_G (gf = E_G/(4,72 a√σ)) | E_Fx (r_x = E/E_modello) | E_Fy (r_y) | t·E₁ |
|---|---|---|---|---|---|---|
| 4 | 4×4 | 7 | 2,616 (0,945) | 1,261 (1,019) | 1,263 (1,020) | 5,04 |
| 4 | 4×4 | 8 | 2,918 (0,923) | 1,653 (0,996) | 1,647 (0,992) | 6,59 |
| 4 | 4×4 | 9 | 3,173* (0,892) | 1,997 (0,934) | 2,040 (0,954) | 7,99 |
| 4 | 8×4 | 8 | 2,914* (0,922) | 3,505* (0,994) | 1,652 (0,996) | 6,61 |
| 4 | 8×8 | 8 | 2,898 (0,916) | 3,536* (1,003) | 3,442* (0,976) | 11,59 |
| 6 | 6×6 | 8 | 2,148 (1,019) | 1,129 (1,020) | 1,125 (1,016) | 6,75 |
| 6 | 12×6 | 8 | 2,160 (1,024) | 2,404 (1,022) | 1,124 (1,015) | 6,74 |
| 6 | 12×12 | 8 | 2,140 (1,015) | 2,407 (1,023) | 2,409 (1,025) | 12,84 |
| 6 | 6×6 | 7 | 1,751 (0,949) | 0,828 (1,003) | 0,829 (1,005) | 4,97 |
| 6 | 6×6 | 9 | 2,382 (1,004) | (fit fallito) | 1,469 (1,030) | — |

Tutti gli (n, slice, ℓ_m) (n = 4: ℓ_m = 6…11; n = 6: 6…11; 3 slice) sono in `out4_flux_analysis.txt`. **Non estratti:** 0⁺⁺*, 2^± (`analyze_flux.py` dà solo lo stato fondamentale per classe; il modello usa i valori di letteratura 6,83 e 7,8 riscalati con gf); settore di flusso (1,1) (il livello diagonale è quello del modello); n = 8 (nessun lavoro di spettro), n = 2, 3.

**2. Lemma N con masse misurate** (`out4_flux_analysis.txt` §2): Δ⁰ = Σ_S w_S d⁰_S, w = (4, 2, 1), t = n; gf_S(ℓ_m) e sf_S(ℓ_m) misurati slice per slice (fit con χ², interpolazione lineare in ℓ_m), conteggio di stati del modello di `lemma-N/neutral_model.py` [S] (0⁺⁺ e 2^± con impulsi, 0⁺⁺*, coppie di toreleoni, terna x + y + diag). A = glueball misurato + parte multi del modello (con sf misurati); B = glueball misurato + parte multi calcolata dai twist misurati (3 Σ w R², Sezione 2 punto 6, troncata a δ ≥ 0, quindi gonfiata dal rumore di G3, G4).

| n | ℓ_m | Δ⁰ glueball misurato | Δ⁰ A | Δ⁰ B | modello Sezione 1 (gf = 1) |
|---|---|---|---|---|---|
| 4 | 7 | 9,8·10⁻⁴ | 2,1·10⁻³ | 6,1·10⁻³ | 2,1·10⁻³ |
| 4 | 8 | 4,2·10⁻⁴ | **4,8·10⁻⁴** | **7,8·10⁻⁴** | 2,2·10⁻⁴ |
| 4 | 9 | 1,8·10⁻⁴ | 1,8·10⁻⁴ | 2,2·10⁻⁴ | 4,0·10⁻⁵ |
| 6 | 7 | 1,05·10⁻³ | 2,4·10⁻³ | 6,3·10⁻³ | 2,1·10⁻³ |
| 6 | 8 | 1,3·10⁻⁴ | **1,8·10⁻⁴** | **3,4·10⁻⁴** | 2,2·10⁻⁴ |
| 6 | 9 | 2,7·10⁻⁵ | 2,8·10⁻⁵ | 1,4·10⁻⁴ | 4,0·10⁻⁵ |

**Bordo di N** (Δ⁰ = 0,004): n = 4: **6,69** (A; ±2 errori relativi sui glueball: 6,67–6,72), **7,19** (B); n = 6: **6,80** (A; 6,76–6,84), **7,15** (B). Con anche i fit a 2 punti i bordi A non cambiano. **Margine 0,004/Δ⁰ a ℓ_m = 8:** n = 4: ×8 (A), ×5 (B); n = 6: ×23 (A), ×12 (B). Rispetto alla Sezione 2 (bordo 7,2–7,5 a n = 4, 7,13–7,15 a n = 6, con gf dai pochi punti allora disponibili) i bordi di tipo B sono ≈ uguali e quelli di tipo A più bassi; il glueball a n = 4 vicino al bordo (gf = 0,92) è più pesante di quello assunto allora (0,81–0,83, misurato a ℓ_m = 10–11). Il bordo di U (Sezioni 2–3: 7,9–8,2) resta sopra di ≥ 0,7.

**3. n_S(τ) e Lemma C** (`out4_flux_analysis.txt` §3–4) [N]. n_S(n/2) con T = 2n, errore su ln(1+n_S) ≈ 0,025–0,03: **n_S ≤ 1 (2σ) vale ovunque**; es. n = 4, ℓ_m = 8: 0,248 ± 0,028 (n×n), 0,308 ± 0,028 (2n×n), 0,197 ± 0,027 (2n×2n); n = 6, ℓ_m = 8: 0,221; 0,239; 0,142 (± 0,03); n = 8, ℓ_m = 8: 0,211; 0,178; 0,120 (slice n×n, 2n×n, 2n×2n; con n = 8 coperto solo ℓ_m ≥ 7,7: nodi fino a β = 5). **t·E₁ ≥ 12,2 NON vale** sulle slice n×n e 2n×n per ℓ_m ≤ 10 (t·E₁ = 6,6–6,8 a ℓ_m = 8: mancano un fattore 1,8) ed è soddisfatto solo a ℓ_m ≥ 11 (n = 6: 13,3) e sulle slice 2n×2n per ℓ_m ≳ 9–10; irrilevante per la via del nucleo (i toreleoni entrano in U, non in E₁).
**Test di completezza degli stati [S vs N]:** il modello con *tutti* i livelli (neutri come in Δ⁰ + toreleoni singoli (1,0), (0,1), (1,1) con impulsi trasversi, + eccitazioni di Nambu–Goto della stringa chiusa) e le masse misurate dà n_S(n/2) **più basso del misurato di un fattore 1,6–4**: n = 6, ℓ_m = 8: 0,147 contro 0,221 (n×n), 0,046 contro 0,142 (2n×2n); n = 4, ℓ_m = 7: 0,142 contro 0,522 (2n×2n); 14 punti, z medio +3,4, rms 4,3 (in unità dell'errore di ln(1+n_S)); l'eccesso scende con ℓ_m e con n (n = 6, ℓ_m = 10: z ≈ 1). Le eccitazioni NG aggiungono solo ≈ 10 %. **Interpretazione prudente [S]:** a τ = n/2 ≈ 2–3 passi di reticolo n_S sente stati ultravioletti (eccitazioni locali di energia di reticolo, con grande molteplicità) che non sono nel modello IR; a t = n sono soppressi da e^{−nE}, ma **non lo ho dimostrato**: il limite generico a⁰(n) ≤ n_S(n/2)² vale 0,05–0,08 (n = 4, 6; ℓ_m = 8), 20–40× sopra 0,002 ed è inutile. Quindi il conteggio del modello non è verificato come completo, ed è il motivo principale per cui N resta «plausibile, margine ×5–23, non deciso».

**4. Cosa resta non misurato.** (a) 0⁺⁺*, 2^±, altri neutri (0⁻⁻, …) e il settore di flusso (1,1) (fit non estratti/ non fatti); (b) Δ⁰ direttamente (Rényi-2 «a incollamento», o Δ(n; β) con σ ≲ 10⁻³, o n_S a τ = n per le slice n×n a n = 4, 6: le tori n×n×n corrispondenti non sono nei dati; per la slice 2n×2n a n = 4 il valore a τ = n è 0,020 ± 0,025 a ℓ_m = 8: σ 10× troppo grande); (c) spettri a n = 8 e a n = 2, 3 (nessun lavoro); (d) fit a 2 punti ('unverified') per E_G a ℓ_m ≥ 9 (n = 4) e a ℓ_m = 11; (e) ℓ_m < 6 e correzioni di tempo finito T = 2n in n_S (e^{−T E₁}, trascurate). **Già colmati rispetto alla Sezione 1:** gli spettri lunghi 4×4×24, 8×4×24 (n = 4) e 6×6×36 (n = 6) ora esistono.

---

# Section 4 (11 Dec 2026) — complete flux queue: energies, Lemma N with measured masses, n_S

Claude Sonnet 5.5, 11 Dec 2026. **Not reviewed.** **[N]** numerical, **[S]** model/estimate. Snapshot `data/SNAPSHOT_FLUX.txt` (11 Dec 16:20 UTC, 1152/1152 jobs, `DONE`). Scripts: `flux_analysis.py` → `out4_flux_analysis.txt` (everything); `flux-box/analyze_flux.py` (with `--t n`) → `out4_flux_energies_n{4,6}.txt/.csv`; `nS_analyze2.py` (copy of `flux-box/nS_analyze.py`, **only change:** square L×L slices are analysed both as n×n and as 2n×2n with n = L/2; the original dropped the 2n×2n slice) → `out4_nS.txt/.csv`. `bash coverage-map/run_all.sh` regenerates everything.

**0. In brief.** (i) The torelons are reproduced by the string model with σ(ℓ_m): E_F/E_model = 0.994 (mean over 53 fits with χ², min 0.83, max 1.05; σ_eff/σ = 1.00–1.03 for ℓ_m ≤ 8). (ii) The 0⁺⁺ glueball is E_G = (0.92–1.02)·4.72√σ·a near ℓ_m = 7–8 (n = 4: 0.92 at ℓ_m = 8; n = 6: 1.02), lighter by 15–20 % only at ℓ_m ≥ 10 for n = 4. (iii) **Lemma N with measured masses [S, model state counting]: Δ⁰ = 4.8·10⁻⁴ (n = 4) and 1.8·10⁻⁴ (n = 6) at ℓ_m = 8 with the model multi-torelon part; 7.8·10⁻⁴ and 3.4·10⁻⁴ with the multi part measured from the twists (more conservative): margin ×5–8 (n = 4) and ×12–23 (n = 6) on the 0.004 threshold. N edge: ℓ_m = 6.7 / 7.2 (n = 4) and 6.8 / 7.15 (n = 6) (model / twists), always ≥ 0.7 below the U edge (7.9–8.2).** (iv) **N is not "decided" as an inequality:** Δ⁰ is not measured directly (Δ − T: σ ≳ 0.017), and the state-counting completeness test (§3) is **not** passed: the measured n_S(n/2) exceeds the model by 2–4× (§3). Reading: numerically plausible with margin ≥ ×5, not proved.

**1. Energies** (`out4_flux_analysis.txt` §1; lattice units, a√σ = 0.3351 ℓ_m/n; automatic-plateau fits of `analyze_flux.py`; * = 2-point effective mass, only an upper limit of E₀). Values near the U edge (ℓ_m = 8) and at ℓ_m = 7, 9:

| n | slice | ℓ_m | E_G (gf = E_G/(4.72 a√σ)) | E_Fx (r_x = E/E_model) | E_Fy (r_y) | t·E₁ |
|---|---|---|---|---|---|---|
| 4 | 4×4 | 7 | 2.616 (0.945) | 1.261 (1.019) | 1.263 (1.020) | 5.04 |
| 4 | 4×4 | 8 | 2.918 (0.923) | 1.653 (0.996) | 1.647 (0.992) | 6.59 |
| 4 | 4×4 | 9 | 3.173* (0.892) | 1.997 (0.934) | 2.040 (0.954) | 7.99 |
| 4 | 8×4 | 8 | 2.914* (0.922) | 3.505* (0.994) | 1.652 (0.996) | 6.61 |
| 4 | 8×8 | 8 | 2.898 (0.916) | 3.536* (1.003) | 3.442* (0.976) | 11.59 |
| 6 | 6×6 | 8 | 2.148 (1.019) | 1.129 (1.020) | 1.125 (1.016) | 6.75 |
| 6 | 12×6 | 8 | 2.160 (1.024) | 2.404 (1.022) | 1.124 (1.015) | 6.74 |
| 6 | 12×12 | 8 | 2.140 (1.015) | 2.407 (1.023) | 2.409 (1.025) | 12.84 |
| 6 | 6×6 | 7 | 1.751 (0.949) | 0.828 (1.003) | 0.829 (1.005) | 4.97 |
| 6 | 6×6 | 9 | 2.382 (1.004) | (failed fit) | 1.469 (1.030) | — |

All (n, slice, ℓ_m) (n = 4: ℓ_m = 6…11; n = 6: 6…11; 3 slices) are in `out4_flux_analysis.txt`. **Not extracted:** 0⁺⁺*, 2^± (`analyze_flux.py` returns only the ground state per class; the model uses the literature values 6.83 and 7.8 rescaled with gf); the (1,1) flux sector (the diagonal level is the model's); n = 8 (no spectrum jobs), n = 2, 3.

**2. Lemma N with measured masses** (`out4_flux_analysis.txt` §2): Δ⁰ = Σ_S w_S d⁰_S, w = (4, 2, 1), t = n; gf_S(ℓ_m) and sf_S(ℓ_m) measured slice by slice (fits with χ², linear interpolation in ℓ_m), state counting of the `lemma-N/neutral_model.py` model [S] (0⁺⁺ and 2^± with momenta, 0⁺⁺*, torelon pairs, the x + y + diag triple). A = measured glueball + model multi part (with measured sf); B = measured glueball + multi part computed from the measured twists (3 Σ w R², Section 2 item 6, truncated at δ ≥ 0, hence inflated by the G3, G4 noise).

| n | ℓ_m | Δ⁰ measured glueball | Δ⁰ A | Δ⁰ B | Section 1 model (gf = 1) |
|---|---|---|---|---|---|
| 4 | 7 | 9.8·10⁻⁴ | 2.1·10⁻³ | 6.1·10⁻³ | 2.1·10⁻³ |
| 4 | 8 | 4.2·10⁻⁴ | **4.8·10⁻⁴** | **7.8·10⁻⁴** | 2.2·10⁻⁴ |
| 4 | 9 | 1.8·10⁻⁴ | 1.8·10⁻⁴ | 2.2·10⁻⁴ | 4.0·10⁻⁵ |
| 6 | 7 | 1.05·10⁻³ | 2.4·10⁻³ | 6.3·10⁻³ | 2.1·10⁻³ |
| 6 | 8 | 1.3·10⁻⁴ | **1.8·10⁻⁴** | **3.4·10⁻⁴** | 2.2·10⁻⁴ |
| 6 | 9 | 2.7·10⁻⁵ | 2.8·10⁻⁵ | 1.4·10⁻⁴ | 4.0·10⁻⁵ |

**N edge** (Δ⁰ = 0.004): n = 4: **6.69** (A; ±2 relative errors on the glueballs: 6.67–6.72), **7.19** (B); n = 6: **6.80** (A; 6.76–6.84), **7.15** (B). Including the 2-point fits too leaves the A edges unchanged. **Margin 0.004/Δ⁰ at ℓ_m = 8:** n = 4: ×8 (A), ×5 (B); n = 6: ×23 (A), ×12 (B). Compared with Section 2 (edge 7.2–7.5 at n = 4, 7.13–7.15 at n = 6, with gf from the few points then available) the B-type edges are ≈ equal and the A-type ones lower; the n = 4 glueball near the edge (gf = 0.92) is heavier than assumed then (0.81–0.83, measured at ℓ_m = 10–11). The U edge (Sections 2–3: 7.9–8.2) stays above by ≥ 0.7.

**3. n_S(τ) and Lemma C** (`out4_flux_analysis.txt` §3–4) [N]. n_S(n/2) with T = 2n, error on ln(1+n_S) ≈ 0.025–0.03: **n_S ≤ 1 (2σ) holds everywhere**; e.g. n = 4, ℓ_m = 8: 0.248 ± 0.028 (n×n), 0.308 ± 0.028 (2n×n), 0.197 ± 0.027 (2n×2n); n = 6, ℓ_m = 8: 0.221; 0.239; 0.142 (± 0.03); n = 8, ℓ_m = 8: 0.211; 0.178; 0.120 (n×n, 2n×n, 2n×2n slices; n = 8 covered only for ℓ_m ≥ 7.7: nodes up to β = 5). **t·E₁ ≥ 12.2 does NOT hold** on the n×n and 2n×n slices for ℓ_m ≤ 10 (t·E₁ = 6.6–6.8 at ℓ_m = 8: a factor 1.8 short) and is satisfied only at ℓ_m ≥ 11 (n = 6: 13.3) and on the 2n×2n slices for ℓ_m ≳ 9–10; irrelevant for the nucleus route (torelons enter U, not E₁).
**State-completeness test [S vs N]:** the model with *all* levels (neutral as in Δ⁰ + single torelons (1,0), (0,1), (1,1) with transverse momenta + Nambu–Goto excitations of the closed string) and the measured masses gives n_S(n/2) **lower than measured by a factor 1.6–4**: n = 6, ℓ_m = 8: 0.147 vs 0.221 (n×n), 0.046 vs 0.142 (2n×2n); n = 4, ℓ_m = 7: 0.142 vs 0.522 (2n×2n); 14 points, mean z +3.4, rms 4.3 (in units of the error of ln(1+n_S)); the excess falls with ℓ_m and n (n = 6, ℓ_m = 10: z ≈ 1). NG excitations add only ≈ 10 %. **Cautious interpretation [S]:** at τ = n/2 ≈ 2–3 lattice steps n_S feels ultraviolet states (local excitations of lattice-scale energy, with large multiplicity) that are not in the IR model; at t = n they are suppressed by e^{−nE}, but **I have not proved this**: the generic bound a⁰(n) ≤ n_S(n/2)² is 0.05–0.08 (n = 4, 6; ℓ_m = 8), 20–40× above 0.002 and useless. So the model counting is not verified to be complete, and this is the main reason why N stays "plausible, margin ×5–23, not decided".

**4. What remains unmeasured.** (a) 0⁺⁺*, 2^±, other neutrals (0⁻⁻, …) and the (1,1) flux sector (fits not extracted / not done); (b) Δ⁰ directly (Rényi-2 "gluing", or Δ(n; β) with σ ≲ 10⁻³, or n_S at τ = n for the n×n slices at n = 4, 6: the corresponding n×n×n tori are not in the data; for the 2n×2n slice at n = 4 the value at τ = n is 0.020 ± 0.025 at ℓ_m = 8: σ 10× too large); (c) spectra at n = 8 and at n = 2, 3 (no jobs); (d) 2-point ('unverified') fits for E_G at ℓ_m ≥ 9 (n = 4) and at ℓ_m = 11; (e) ℓ_m < 6 and finite-time corrections T = 2n in n_S (e^{−T E₁}, neglected). **Already filled since Section 1:** the long spectra 4×4×24, 8×4×24 (n = 4) and 6×6×36 (n = 6) now exist.

---

# SEZIONE 5 (12 dic 2026) — n = 12 a ℓ_m = 8 e doppio twist a n = 4, 6, 8
*English version of this section below: [Section 5 (English)](#section-5-12-dec-2026--n--12-at-ℓ_m--8-and-the-double-twist-at-n--4-6-8)*

Claude Sonnet 5.5, 12 dic 2026. **Non rivisto.** **[N]** numerico, **[S]** scenario/stima. Istantanea `data/SNAPSHOT_TIME.txt` = 12 dic 08:41 UTC; coda `data/jobs_1112.txt` (136 lavori) completa: n = 12, ℓ_m = 8 (β = 6,7525), G1 = 12³ e G2 = 12×24×12 modo 1, σ(δ) ≈ 3·10⁻³ (non 2,5·10⁻³: barre misurate); modo 3 (G1d, G2d) a ℓ_m = 8 per n = 4, 6 (σ ≈ 10⁻³), 8 (≈ 2·10⁻³). Tutti i gruppi a 17 nodi, quadratura ufficiale di `twist_analyze.py` (errore = √(stat² + |Simpson − trapezi|²)). Script: `map5.py` → `out5_map.txt` (tutto), `map5_deltas.json`; `bash coverage-map/run_all.sh` rigenera (l'`out3_map.txt` per n ≤ 8 non cambia).

**0. Esito in breve.** (i) δ_G2(ℓ_m = 8) = 0,00749 ± 0,00025 (n = 4), 0,00573 ± 0,00028 (6), 0,00678 ± 0,00100 (8), **0,0035 ± 0,0029 (12)**; stabilità a ±20 % per n = 4–8 (equivale a ±0,15 in ℓ_m); n = 12 ha errore dell'83 %, compatibile con il valore costante e con una discesa. (ii) κ(8→12) ≈ 1,06 ± 0,07 (ℓ_m), κ(4→12) = 1,044 [1,006; 1,090]: ≈ 1, ma **non decisivo** (§2). (iii) **Il doppio twist misurato è molto sotto-additivo:** δ₁₁/δ₁₀ = 1,40 ± 0,20 (n = 4), 1,24 ± 0,34 (6), 2,3 ± 1,1 (8) (il maggiorante usato finora era 2): W a ℓ_m = 8 cala di 0,005–0,008. **Con modo 3 misurato (G4d no, D₃ ≤ 4δ_G4):** W = 0,0489 [0,046; 0,052] (n = 4, sopra, P(W ≤ 0,0459) = 0,12; centrale non troncato 0,043), **0,0327 [0,030; 0,036] (n = 6, sotto, P = 1,00)**, 0,0493 [0,041; 0,057] (n = 8, al limite, P = 0,34; centrale 0,048). (iv) Bordo di U con modo 3: ℓ_m = 8,06 (n = 4), 7,79 (6), 8,16 (8); n = 12 solo stimato: 7,7–8,0 ± 0,4. **Deriva 4 → 8 = +0,11 ± 0,17: criterio «< 0,3 per raddoppio» soddisfatto a 1σ; n = 12 non lo verifica (σ(W) ≈ 0,02).**

**1. δ a ℓ_m = 8** (`out5_map.txt` §1):

| n | β | ℓ = 4n/β | G1 | G2 | G3 | G4 | G1d (δ₁₁) | G2d |
|---|---|---|---|---|---|---|---|---|
| 2 | 1,5644 | 5,11 | — | 0,14192 ± 0,00243 | — | — | — | — |
| 3 | 2,1215 | 5,66 | — | 0,02078 ± 0,00052 | — | — | — | — |
| 4 | 2,6585 | 6,02 | 0,00453 ± 0,00024 | 0,00749 ± 0,00025 | −0,0011 ± 0,0017 | −0,0009 ± 0,0016 | 0,00633 ± 0,00082 | 0,00756 ± 0,00078 |
| 6 | 3,7032 | 6,48 | 0,00285 ± 0,00028 | 0,00573 ± 0,00028 | 0,0019 ± 0,0019 | −0,0034 ± 0,0019 | 0,00354 ± 0,00091 | 0,00448 ± 0,00092 |
| 8 | 4,7283 | 6,77 | 0,00318 ± 0,00108 | 0,00678 ± 0,00100 | 0,0029 ± 0,0020 | 0,0039 ± 0,0024 | 0,00744 ± 0,00232 | 0,00281 ± 0,00195 |
| 12 | 6,7525 | 7,11 | 0,0023 ± 0,0032 | 0,0035 ± 0,0029 | — | — | — | — |

Rapporti δ(n)/δ(n_coarse) a ℓ_m = 8 (G2): 6/4 = 0,76; 8/6 = 1,19; 8/4 = 0,91; 12/8 = 0,51 ± 0,43; 12/6 = 0,61 ± 0,51; 12/4 = 0,46 ± 0,40. La non monotonia 4 → 6 → 8 (−24 %, +18 ± 17 %) è ±1σ per l'ultimo passo e 4σ per il primo: nessun aumento sistematico con n.

**2. κ_eff (C = 1, G2, a ℓ_m = 8)** [N]: interpolazione log-lineare della curva coarse (punti > 2σ). Scala ℓ_m: κ(4→6) = 1,023 [1,018; 1,029], κ(6→8) = 0,985 [0,975; 0,993], κ(4→8) = 1,008 [0,996; 1,022], **κ(4→12) = 1,044 [1,006; 1,090]**. Per 8→12 e 6→12 δ₁₂ sta sotto le curve misurate di n = 8, 6 (fuori dall'intervallo, inversione diretta impossibile): con la pendenza d ln δ/dℓ_m (1,42 a n = 8; 1,57 a n = 6) lo spostamento è +0,47 ± 0,59 e +0,32 ± 0,53 in ℓ_m, cioè **κ(8→12) ≈ 1,06 ± 0,07, κ(6→12) ≈ 1,04 ± 0,07** (errore dominato da δ₁₂). Scala ℓ nominale: 0,945 (4→6), 0,945 (6→8), 0,895 (4→8), 0,875 (4→12): κ_ℓ < 1 perché a pari ℓ_m il ℓ nominale cresce con n (6,02; 6,48; 6,77; 7,11), cioè riflette solo la correzione 1 + 0,9/β; la scala naturale è ℓ_m.

**3. Doppio twist (modo 3)** [N]: su G1 (toro simmetrico) δ₁₁/δ₁₀ = G1d/G1 = **1,40 ± 0,20 (n = 4), 1,24 ± 0,34 (6), 2,3 ± 1,1 (8)** (media pesata 1,39 ± 0,17); su G2: G2d/G2 = 1,01 ± 0,11, 0,78 ± 0,17, 0,41 ± 0,29 (G2d ≈ b + c con c ≈ 0, come nel certificato a n = 2: δ(modo 3) = δ(modo 1) a 3 cifre). Quindi il limite di subadditività δ₁₁ ≤ δ₁₀ + δ₀₁ non è saturato; D₁ = 2a + a_d = 3,4a invece di 4a, D₂ = b + c + b_d. **W a ℓ_m = 8** (D₁, D₂ esatti con modo 3 misurato; D₃ ≤ 4δ_G4 perché G4d non è misurato; mediana [16–84 %] con δ ≥ 0, P(W ≤ 0,0459)):

| n | W subadditivo (Sez. 2–3) | **W con modo 3 misurato** | P(≤ 0,0459) | W con D₃ = 3δ_G4 | centrale non troncato |
|---|---|---|---|---|---|
| 4 | 0,0552 [0,0524; 0,0586] | **0,0489 [0,0463; 0,0518]** | 0,12 | 0,0484 | 0,0431 |
| 6 | 0,0405 [0,0367; 0,0450] | **0,0327 [0,0297; 0,0358]** | 1,00 | 0,0323 | 0,0239 |
| 8 | 0,0540 [0,0435; 0,0645] | **0,0493 [0,0413; 0,0573]** | 0,34 | 0,0472 | 0,0481 |

Il modo 3 abbassa W di 0,005–0,008 (D₁_old/D₁_meas = 1,18; 1,24; 0,93 — a n = 8 G1d è rumoroso). Il centrale non troncato è sotto la soglia per n = 4 (0,043) e n = 6, il maggiorante con δ ≥ 0 resta sopra a n = 4, 8 per il rumore di G3 e G4 (σ ≈ 0,002 ciascuno, contributo ≈ 0,005–0,01). **Verdetto a ℓ_m = 8:** n = 6 sotto (margine 0,013); n = 4, n = 8 al limite (0,043–0,049 e 0,048–0,049). Se G4d seguisse G1d (δ₁₁ ≈ 1,4 δ₁₀), D₃ ≈ 3,4d invece di 4d: effetto ≲ 0,001.

**4. n = 12, ℓ_m = 8: W stimato** [S, G1d, G2d, G3, G4 non misurati]. Misurati δ_G1 = 0,0023 ± 0,0032, δ_G2 = 0,0035 ± 0,0029 (ρ = 1,5): W = 8·nl(D₁/4) + 4·nl(D₂/4) + 2·nl(D₃/4) con D₁ = (2 + q_a)δ_G1, D₂ = (1 + q_b + r₃)δ_G2, D₃ = 4 r₄ δ_G2 (r₄ = δ_G4/δ_G2):

| scenario | W (mediana [16–84 %]) | P(W ≤ 0,0459) |
|---|---|---|
| S0: q_a = 2,34, q_b = 0,41 (rapporti n = 8), G3 = G4 = 0 (modello di stringa) | 0,0337 [0,016; 0,057] | 0,70 |
| S1: q medi di n = 4, 6, 8 (1,39; 0,73), G3 = G4 = 0 | 0,0308 [0,015; 0,051] | 0,78 |
| S2: come S0 con G3/G2 = 0,43, G4/G2 = 0,58 (valori n = 8, rumorosi) | 0,0403 [0,021; 0,065] | 0,59 |
| S3: pessimistico: q = 2 (subadditivo pieno), G3/G2 = G4/G2 = 0,5 | 0,0449 [0,025; 0,069] | 0,52 |

L'errore (±0,02 in W) è dominato da σ(δ₁₂) ≈ 3·10⁻³ (80 %): **a n = 12 W non è decidibile**; estrapolando con la pendenza di n = 8 (d ln W/dℓ_m = 1,47) il bordo è ℓ_m ≈ 7,7–8,0 (S1, S0, S2, S3: 7,73; 7,79; 7,91; 7,98; ± 0,4), ℓ nominale ≈ 6,9–7,1. Per fissare W a n = 12 a ±0,007 servirebbero σ(δ) ≈ 10⁻³ su G1, G2 (≈ 985 ore-core, `out_cost_estimates.txt`) più G1d, G2d, G3, G4 (G3 ≈ 100, G4 ≈ 400 ore-core a σ = 2·10⁻³) [S].

**5. Tabella finale del bordo di U (W ≤ 0,0459, maggiorante, errori statistici)**

| n | ℓ_m (subadditivo) | **ℓ_m (modo 3 misurato)** | **ℓ = 4n/β (modo 3)** | note |
|---|---|---|---|---|
| 2 | 25,0 | — | 11,16 | G2 + ρ = 2,0; certificato (24; 28] |
| 3 | 9,39–9,56 | — | 6,39–6,48 | solo G2 |
| 4 | 8,15 [8,11; 8,21] | **8,06 [8,02; 8,10]** | **6,05 [6,03; 6,08]** | G1–G4 + modo 3 a ℓ_m = 8 (rapporto applicato a tutti gli ℓ_m) |
| 6 | 7,92 [7,87; 7,96] | **7,79 [7,75; 7,84]** | **6,34 [6,31; 6,37]** | idem |
| 8 | 8,23 [8,10; 8,40] | **8,16 [8,06; 8,31]** | **6,88 [6,81; 6,99]** | idem |
| 12 | — | ≈ 7,7–8,0 ± 0,4 [S] | ≈ 6,9–7,1 [S] | un solo punto (ℓ_m = 8), G3, G4, modo 3 assunti |

**Deriva per raddoppio** (ℓ_m): **4 → 8: +0,11 ± 0,17** (modo 3; subadditivo +0,08 ± 0,17). 6 → 12: ≈ 0,0 ± 0,4 [S] (S0; n = 6 è il punto più basso, sotto n = 4 e n = 8): non vincolante. **Verdetto sul criterio «deriva < 0,3 per raddoppio»:** soddisfatto a 1σ per 4 → 8 (limite superiore a 1σ 0,28; a 2σ 0,45), mai violato, **non verificabile a n = 12** con questi errori. Stabilità del peso dei twist a taglia fisica fissa: sì entro ±20 % per n = 4–8 [N]; per n = 12 compatibile (δ₁₂/δ₈ = 0,51 ± 0,43) ma non discriminante.

**6. Limiti.** G4d non misurato (D₃ ∈ [3δ_G4, 4δ_G4]); i rapporti del modo 3 sono misurati solo a ℓ_m = 8 e applicati agli altri ℓ_m; a n = 8 G1d e G2d hanno errori del 30–70 %; il troncamento a δ ≥ 0 gonfia W dove G3, G4 sono compatibili con 0; barre solo statistiche; nessun referee.

---

# Section 5 (12 Dec 2026) — n = 12 at ℓ_m = 8 and the double twist at n = 4, 6, 8

Claude Sonnet 5.5, 12 Dec 2026. **Not reviewed.** **[N]** numerical, **[S]** scenario/estimate. Snapshot `data/SNAPSHOT_TIME.txt` = 12 Dec 08:41 UTC; queue `data/jobs_1112.txt` (136 jobs) complete: n = 12, ℓ_m = 8 (β = 6.7525), G1 = 12³ and G2 = 12×24×12 mode 1, σ(δ) ≈ 3·10⁻³ (not 2.5·10⁻³: measured bars); mode 3 (G1d, G2d) at ℓ_m = 8 for n = 4, 6 (σ ≈ 10⁻³), 8 (≈ 2·10⁻³). All groups have 17 nodes, official quadrature of `twist_analyze.py` (error = √(stat² + |Simpson − trapezoid|²)). Scripts: `map5.py` → `out5_map.txt` (everything), `map5_deltas.json`; `bash coverage-map/run_all.sh` regenerates (`out3_map.txt` for n ≤ 8 is unchanged).

**0. In brief.** (i) δ_G2(ℓ_m = 8) = 0.00749 ± 0.00025 (n = 4), 0.00573 ± 0.00028 (6), 0.00678 ± 0.00100 (8), **0.0035 ± 0.0029 (12)**; stability within ±20 % for n = 4–8 (equivalent to ±0.15 in ℓ_m); n = 12 has an 83 % error, compatible with a constant value and with a decrease. (ii) κ(8→12) ≈ 1.06 ± 0.07 (ℓ_m), κ(4→12) = 1.044 [1.006; 1.090]: ≈ 1, but **not decisive** (§2). (iii) **The measured double twist is strongly sub-additive:** δ₁₁/δ₁₀ = 1.40 ± 0.20 (n = 4), 1.24 ± 0.34 (6), 2.3 ± 1.1 (8) (the upper bound used so far was 2): W at ℓ_m = 8 drops by 0.005–0.008. **With measured mode 3 (no G4d, D₃ ≤ 4δ_G4):** W = 0.0489 [0.046; 0.052] (n = 4, above, P(W ≤ 0.0459) = 0.12; untruncated central 0.043), **0.0327 [0.030; 0.036] (n = 6, below, P = 1.00)**, 0.0493 [0.041; 0.057] (n = 8, borderline, P = 0.34; central 0.048). (iv) U edge with mode 3: ℓ_m = 8.06 (n = 4), 7.79 (6), 8.16 (8); n = 12 only estimated: 7.7–8.0 ± 0.4. **Drift 4 → 8 = +0.11 ± 0.17: criterion "< 0.3 per doubling" satisfied at 1σ; n = 12 does not test it (σ(W) ≈ 0.02).**

**1. δ at ℓ_m = 8** (`out5_map.txt` §1): table in the Italian text above (same numbers). Ratios δ(n)/δ(n_coarse) at ℓ_m = 8 (G2): 6/4 = 0.76; 8/6 = 1.19; 8/4 = 0.91; 12/8 = 0.51 ± 0.43; 12/6 = 0.61 ± 0.51; 12/4 = 0.46 ± 0.40. The non-monotonicity 4 → 6 → 8 (−24 %, +18 ± 17 %) is ±1σ for the last step and 4σ for the first: no systematic increase with n.

**2. κ_eff (C = 1, G2, at ℓ_m = 8)** [N]: log-linear interpolation of the coarse curve (points > 2σ). ℓ_m scale: κ(4→6) = 1.023 [1.018; 1.029], κ(6→8) = 0.985 [0.975; 0.993], κ(4→8) = 1.008 [0.996; 1.022], **κ(4→12) = 1.044 [1.006; 1.090]**. For 8→12 and 6→12, δ₁₂ lies below the measured n = 8, 6 curves (out of range, direct inversion impossible): with the slope d ln δ/dℓ_m (1.42 at n = 8; 1.57 at n = 6) the shift is +0.47 ± 0.59 and +0.32 ± 0.53 in ℓ_m, i.e. **κ(8→12) ≈ 1.06 ± 0.07, κ(6→12) ≈ 1.04 ± 0.07** (error dominated by δ₁₂). Nominal-ℓ scale: 0.945 (4→6), 0.945 (6→8), 0.895 (4→8), 0.875 (4→12): κ_ℓ < 1 because at equal ℓ_m the nominal ℓ grows with n (6.02; 6.48; 6.77; 7.11), i.e. it only reflects the 1 + 0.9/β correction; the natural scale is ℓ_m.

**3. Double twist (mode 3)** [N]: on G1 (symmetric torus) δ₁₁/δ₁₀ = G1d/G1 = **1.40 ± 0.20 (n = 4), 1.24 ± 0.34 (6), 2.3 ± 1.1 (8)** (weighted mean 1.39 ± 0.17); on G2: G2d/G2 = 1.01 ± 0.11, 0.78 ± 0.17, 0.41 ± 0.29 (G2d ≈ b + c with c ≈ 0, as in the n = 2 certificate: δ(mode 3) = δ(mode 1) to 3 digits). So the subadditivity limit δ₁₁ ≤ δ₁₀ + δ₀₁ is not saturated; D₁ = 2a + a_d = 3.4a instead of 4a, D₂ = b + c + b_d. **W at ℓ_m = 8** (D₁, D₂ exact with measured mode 3; D₃ ≤ 4δ_G4 since G4d is not measured; median [16–84 %] with δ ≥ 0, P(W ≤ 0.0459)): table in the Italian text above. Mode 3 lowers W by 0.005–0.008 (D₁_old/D₁_meas = 1.18; 1.24; 0.93 — at n = 8 G1d is noisy). The untruncated central value is below the threshold for n = 4 (0.043) and n = 6; the upper bound with δ ≥ 0 stays above at n = 4, 8 because of the noise of G3 and G4 (σ ≈ 0.002 each, contribution ≈ 0.005–0.01). **Verdict at ℓ_m = 8:** n = 6 below (margin 0.013); n = 4, n = 8 borderline (0.043–0.049 and 0.048–0.049). If G4d followed G1d (δ₁₁ ≈ 1.4 δ₁₀), D₃ ≈ 3.4d instead of 4d: effect ≲ 0.001.

**4. n = 12, ℓ_m = 8: estimated W** [S; G1d, G2d, G3, G4 not measured]. Measured δ_G1 = 0.0023 ± 0.0032, δ_G2 = 0.0035 ± 0.0029 (ρ = 1.5): W = 8·nl(D₁/4) + 4·nl(D₂/4) + 2·nl(D₃/4) with D₁ = (2 + q_a)δ_G1, D₂ = (1 + q_b + r₃)δ_G2, D₃ = 4 r₄ δ_G2 (r₄ = δ_G4/δ_G2). Scenarios S0 (n = 8 ratios q_a = 2.34, q_b = 0.41; G3 = G4 = 0): W = 0.0337 [0.016; 0.057], P(W ≤ 0.0459) = 0.70; S1 (mean q of n = 4, 6, 8: 1.39, 0.73; G3 = G4 = 0): 0.0308 [0.015; 0.051], 0.78; S2 (S0 with G3/G2 = 0.43, G4/G2 = 0.58, the noisy n = 8 values): 0.0403 [0.021; 0.065], 0.59; S3 (pessimistic: q = 2, G3/G2 = G4/G2 = 0.5): 0.0449 [0.025; 0.069], 0.52. The error (±0.02 in W) is dominated by σ(δ₁₂) ≈ 3·10⁻³ (80 %): **at n = 12 W is not decidable**; extrapolating with the n = 8 slope (d ln W/dℓ_m = 1.47) the edge is ℓ_m ≈ 7.7–8.0 (S1, S0, S2, S3: 7.73; 7.79; 7.91; 7.98; ± 0.4), nominal ℓ ≈ 6.9–7.1. To fix W at n = 12 to ±0.007 one would need σ(δ) ≈ 10⁻³ on G1, G2 (≈ 985 core-hours, `out_cost_estimates.txt`) plus G1d, G2d, G3, G4 (G3 ≈ 100, G4 ≈ 400 core-hours at σ = 2·10⁻³) [S].

**5. Final U-edge table (W ≤ 0.0459, upper bound, statistical errors)**

| n | ℓ_m (subadditive) | **ℓ_m (measured mode 3)** | **ℓ = 4n/β (mode 3)** | notes |
|---|---|---|---|---|
| 2 | 25.0 | — | 11.16 | G2 + ρ = 2.0; certified (24; 28] |
| 3 | 9.39–9.56 | — | 6.39–6.48 | G2 only |
| 4 | 8.15 [8.11; 8.21] | **8.06 [8.02; 8.10]** | **6.05 [6.03; 6.08]** | G1–G4 + mode 3 at ℓ_m = 8 (ratio applied at all ℓ_m) |
| 6 | 7.92 [7.87; 7.96] | **7.79 [7.75; 7.84]** | **6.34 [6.31; 6.37]** | same |
| 8 | 8.23 [8.10; 8.40] | **8.16 [8.06; 8.31]** | **6.88 [6.81; 6.99]** | same |
| 12 | — | ≈ 7.7–8.0 ± 0.4 [S] | ≈ 6.9–7.1 [S] | single point (ℓ_m = 8), G3, G4, mode 3 assumed |

**Drift per doubling** (ℓ_m): **4 → 8: +0.11 ± 0.17** (mode 3; subadditive +0.08 ± 0.17). 6 → 12: ≈ 0.0 ± 0.4 [S] (S0; n = 6 is the lowest point, below n = 4 and n = 8): not constraining. **Verdict on the criterion "drift < 0.3 per doubling":** satisfied at 1σ for 4 → 8 (1σ upper limit 0.28; 2σ 0.45), never violated, **not verifiable at n = 12** with these errors. Stability of the twist weight at fixed physical size: yes within ±20 % for n = 4–8 [N]; for n = 12 compatible (δ₁₂/δ₈ = 0.51 ± 0.43) but not discriminating.

**6. Limits.** G4d not measured (D₃ ∈ [3δ_G4, 4δ_G4]); the mode-3 ratios are measured only at ℓ_m = 8 and applied at the other ℓ_m; at n = 8 G1d and G2d have 30–70 % errors; the truncation at δ ≥ 0 inflates W where G3, G4 are compatible with 0; statistical bars only; no referee.

---

# SEZIONE 6 (12 dic 2026) — controllo del criterio di Astra (`osare-astra-2/README.md` §3, P3)
*English version below: [Section 6 (English)](#section-6-12-dec-2026--check-of-the-astra-criterion-osare-astra-2-3-p3)*

Claude Sonnet 5.5, 12 dic 2026. **Non rivisto.** **[N]** numerico, **[S]** modello. Script `astra_check.py` → `out6_astra.txt` (`run_all.sh` lo rigenera). Criterio letto in `osare-astra-2` §3: A_i dalla traccia a metà tempo L_i = log Z(n/2) − ¼ log Z(2n) (= la L integrata di `nS_analyze2.py`, T = 2n incluso), U(g) = −2 log(1 − Y/2) + Σ w_i log(1 + A_i e^{−g/2}) con w = (8, 4, 2), Y = Σ w_i y_i dai twist (4a + 2e + b + c + f + 2d con modo 3 misurato, a ℓ_m = 8; 8a + 2b + 2c + 2d senza, a ℓ_m ≥ 9), e P3 ⇐ U(g) ≤ 0,05 con g minorante comune di n·E_j sui neutri eccitati delle tre fette. **Riproduzione dei suoi g_\***: 12,64 / 9,51 / 15,03 (ℓ_m = 8, n = 4, 6, 8) e 7,72 / 7,53 / 6,96 (ℓ_m = 9), a +2: 9,18 / 9,54 / 10,12: coincidono con la sua tabella (differenze ≤ 0,01).

**1. n·E₁⁰** (primo neutro eccitato = min(0⁺⁺ misurato, 2 E_F misurati: due toreleoni di stessa direzione, flusso totale nullo; 0⁺⁺*, 2^± del modello sono più alti), errori dei fit; * = fit a 2 punti, solo limite superiore di E₀):

| n | ℓ_m | n×n | 2n×n | 2n×2n | g = min |
|---|---|---|---|---|---|
| 4 | 8 | 11,67 ± 0,12 | 11,66 ± 0,07* | 11,59 ± 0,07 | 11,59 |
| 4 | **9** | 12,69 ± 0,27* | 12,35 ± 0,07 | 12,38 ± 0,07* | **12,35 ± 0,07** |
| 4 | 10 | 13,20* | 13,19* | 13,17 | 13,17 |
| 6 | 8 | 12,89 ± 0,04 | 12,96 ± 0,33 | 12,84 ± 0,45 | 12,84 |
| 6 | **9** | 14,29 ± 0,06 | 14,40 ± 0,05 | 15,43 ± 0,06 | **14,29 ± 0,06** |
| 6 | 10 | 16,05 | 16,01 | 15,73 | 15,73 |
| 8 | 9 | — (nessun lavoro di spettro) | | | modello [S]: 14,2 (gf = 1) |

Il livello più basso è sempre il glueball 0⁺⁺ (2·n·E_F ≥ 16 a ℓ_m = 9). Per n = 4 a ℓ_m = 11 e 10 i fit a 2 punti sono solo limiti superiori.

**2. Soglie e margini a ℓ_m = 9** (soglie di Astra con ingressi +2σ: 9,19 / 9,55 / 10,13 per n = 4 / 6 / 8; «prossimo lemma» 11): n = 4: margine **+3,2** (fetta più bassa, 2n×n) rispetto a 9,19 e **+1,35** rispetto a 11; n = 6: **+4,7** rispetto a 9,55 e **+3,3** rispetto a 11. Per n = 8 non c'è spettro: il solo modello (gf = 1) dà 14,2, cioè +4,1 su 10,13; sarebbe compromesso solo da un glueball più leggero del 29 % (a n = 4, ℓ_m = 9 gf = 0,89–0,93).

**3. Criterio completo con i nostri twist e le nostre tracce a metà tempo** (U(g) con g misurato; «+2» = Y e L_i alzati di 2σ e g abbassato di 2σ): ℓ_m = 9: **n = 4: U = 0,018 (+2: 0,030) ≤ 0,05 → P3 soddisfatto; n = 6: U = 0,021 (+2: 0,033) → soddisfatto**; n = 8: Y = 0,0155 ± 0,0107, L_i misurati, g non misurato (con g = 14,2 [S] U ≈ 0,02). ℓ_m = 10, 11 (n = 4, 6): soddisfatto (U ≤ 0,021 al centro, ≤ 0,037 a +2). **ℓ_m = 8:** n = 6 soddisfatto (U = 0,029; +2: 0,044), **n = 4 NO** (Y = 0,043 esaurisce il budget: U = 0,0545 > 0,05, g_\* = 12,64 > 11,59 misurato), n = 8 non verificabile (g_\* = 15,0). Quindi a ℓ_m = 9 P3 vale con margine sia nel gap neutro (+1,4…+4,7 sul prossimo lemma) sia nel budget (U ≤ 0,033 a +2 contro 0,05); a ℓ_m = 8 il collo di bottiglia è Y (twist), non il gap.

**4. Cosa manca.** Il criterio richiede g **minorante di tutti** i neutri: non misurati 0⁺⁺*, 2^±, 0⁻⁻ e altri (nel modello ≥ 1,45·E_G, ma non verificati), gli stati a due toreleoni nel settore (1,1) (usati i livelli x, y misurati), e il primo neutro sulle fette di n = 8 (nessuno spettro); alcuni E_G sono fit a 2 punti (limiti superiori di E₀, non minoranti). Non verificato che L_i e Y valgano come maggioranti uniformi (G3, G4, modo 3 a ℓ_m = 9 non misurati o rumorosi; sistematici di spline e correlazioni non controllati; test di completezza degli stati della Sezione 4 non superato: n_S(n/2) misurato è 1,6–4× il modello). Esito: **P3 è numericamente soddisfatto a ℓ_m = 9 per n = 4, 6 con margine ≥ ×1,5 in g sul «prossimo lemma» e budget U ≤ 0,033 a +2; non è una verifica del gap neutro vero.**

---

# Section 6 (12 Dec 2026) — check of the Astra criterion (`osare-astra-2/README.md` §3, P3)

Claude Sonnet 5.5, 12 Dec 2026. **Not reviewed.** **[N]** numerical, **[S]** model. Script `astra_check.py` → `out6_astra.txt` (`run_all.sh` regenerates it). Criterion as read in `osare-astra-2` §3: A_i from the half-time trace L_i = log Z(n/2) − ¼ log Z(2n) (= the integrated L of `nS_analyze2.py`, T = 2n included), U(g) = −2 log(1 − Y/2) + Σ w_i log(1 + A_i e^{−g/2}) with w = (8, 4, 2), Y = Σ w_i y_i from the twists (4a + 2e + b + c + f + 2d with measured mode 3, at ℓ_m = 8; 8a + 2b + 2c + 2d without, at ℓ_m ≥ 9), and P3 ⇐ U(g) ≤ 0.05 with g a common lower bound of n·E_j over the excited neutral levels of the three slices. **Reproduction of his g_\***: 12.64 / 9.51 / 15.03 (ℓ_m = 8, n = 4, 6, 8) and 7.72 / 7.53 / 6.96 (ℓ_m = 9), at +2: 9.18 / 9.54 / 10.12: they match his table (differences ≤ 0.01).

**1. n·E₁⁰** (first excited neutral = min(measured 0⁺⁺, 2 measured E_F: two torelons of the same direction, zero total flux; the model's 0⁺⁺*, 2^± are higher), fit errors; * = 2-point fit, only an upper limit of E₀): table above. The lowest level is always the 0⁺⁺ glueball (2·n·E_F ≥ 16 at ℓ_m = 9). For n = 4 at ℓ_m = 11 and 10 the 2-point fits are only upper limits.

**2. Thresholds and margins at ℓ_m = 9** (Astra thresholds with +2σ inputs: 9.19 / 9.55 / 10.13 for n = 4 / 6 / 8; "next lemma" 11): n = 4: margin **+3.2** (lowest slice, 2n×n) over 9.19 and **+1.35** over 11; n = 6: **+4.7** over 9.55 and **+3.3** over 11. For n = 8 there is no spectrum: the model alone (gf = 1) gives 14.2, i.e. +4.1 over 10.13; it would be compromised only by a glueball 29 % lighter (at n = 4, ℓ_m = 9 gf = 0.89–0.93).

**3. Full criterion with our twists and half-time traces** (U(g) with measured g; "+2" = Y and L_i raised by 2σ and g lowered by 2σ): ℓ_m = 9: **n = 4: U = 0.018 (+2: 0.030) ≤ 0.05 → P3 satisfied; n = 6: U = 0.021 (+2: 0.033) → satisfied**; n = 8: Y = 0.0155 ± 0.0107, L_i measured, g not measured (with g = 14.2 [S] U ≈ 0.02). ℓ_m = 10, 11 (n = 4, 6): satisfied (U ≤ 0.021 at the centre, ≤ 0.037 at +2). **ℓ_m = 8:** n = 6 satisfied (U = 0.029; +2: 0.044), **n = 4 NO** (Y = 0.043 exhausts the budget: U = 0.0545 > 0.05, g_\* = 12.64 > 11.59 measured), n = 8 not verifiable (g_\* = 15.0). So at ℓ_m = 9 P3 holds with margin both in the neutral gap (+1.4…+4.7 over the next lemma) and in the budget (U ≤ 0.033 at +2 against 0.05); at ℓ_m = 8 the bottleneck is Y (twists), not the gap.

**4. What is missing.** The criterion needs g to be a lower bound of **all** neutrals: not measured are 0⁺⁺*, 2^±, 0⁻⁻ and others (in the model ≥ 1.45·E_G, unverified), torelon-pair states in the (1,1) sector (the measured x, y levels were used), and the first neutral on the n = 8 slices (no spectrum); some E_G are 2-point fits (upper limits of E₀, not lower bounds). Not verified that L_i and Y hold as uniform upper bounds (G3, G4, mode 3 at ℓ_m = 9 unmeasured or noisy; spline systematics and correlations unchecked; the state-completeness test of Section 4 not passed: the measured n_S(n/2) is 1.6–4× the model). Outcome: **P3 is numerically satisfied at ℓ_m = 9 for n = 4, 6 with a margin ≥ ×1.5 in g over the "next lemma" and a budget U ≤ 0.033 at +2; it is not a verification of the true neutral gap.**

# SEZIONE 7 (14 dic 2026) — n = 12 completo a ℓ_m = 8, controllo dell'anomalia G3/G4, criterio di Astra
*English version below: [Section 7 (English)](#section-7-14-dec-2026--complete-n--12-at-ℓ_m--8-g3g4-anomaly-check-astra-criterion)*

Claude Sonnet 5.5, 14 dic 2026. **Non rivisto.** **[N]** numerico, **[S]** scenario/stima, **[D]** dimostrato altrove. Dati letti in sola lettura da `center-twist/` (copiati il 14 dic 08:10): `out_prod/` (coda `jobs_1212.txt`: tutti i 115 lavori hanno `.done`, più le code precedenti) e `out_anom/` (`jobs_anom.txt`, 99/99 `.done`). **Esclusi perché parziali**: tutti i file con β = 6,0803 (= n = 12, ℓ_m = 9, `jobs_n12l9.txt`, 31/147 lavori finiti, nessun gruppo a 17 nodi completo): `map7.py` costruisce `data7_out_prod/` (collegamenti simbolici) senza di essi. Script nuovi: `map7.py` → `out7_map.txt`, `map7_deltas.json` (copia di `map5.py`, con caricamento che **somma tutte le catene** di un nodo); `astra7.py` → `out7_astra.txt` (copia di `astra_check.py` + sezione n = 12); `anom7.py` → `out7_anom.txt`; `out7_twist_analyze.txt` = `twist_analyze.py` ufficiale su `data7_out_prod/`. Riproduzione: `.venv/bin/python coverage-map/{map7,astra7,anom7}.py`. Le sezioni 1–6 non sono toccate.

**0. Esito in breve.**
1. **Correzione ai numeri n = 12 della Sezione 5 [N].** `twistlib.load` tiene un solo file (catena) per nodo: va bene per n ≤ 8 (una catena), ma i lavori n = 12 sono divisi in catene c1, c2, …; la Sezione 5 usava quindi una sola catena (σ ≈ 3·10⁻³). Con tutte le catene (stessi valori della `twist_analyze.py` ufficiale): **δ_G1 = 0,00205 ± 0,00105, δ_G2 = 0,00724 ± 0,00107, δ_G3 = 0,0010 ± 0,0023** (n = 12, ℓ_m = 8, β = 6,7525); la Sezione 5 dava G2 = 0,0035 ± 0,0029 (compatibile, 1,3σ, ma ora l'errore è 2,7× minore). n ≤ 8 invariati (diff con `out5_map.txt`: solo arrotondamenti).
2. **δ_G2(ℓ_m = 8) è piatto da n = 4 a 12 [N]:** 0,00749 ± 0,00025 (4), 0,00573 ± 0,00028 (6), 0,00678 ± 0,00100 (8), **0,00724 ± 0,00107 (12)**; δ₁₂/δ₈ = 1,07 ± 0,20. κ_eff(8→12) = 0,986 [0,972; 0,996], κ(6→12) = 0,980, κ(4→12) = 1,003 [0,990; 1,017] (scala ℓ_m, errori statistici + interpolazione, ora dentro l'intervallo delle curve misurate). **Nessun segno di fuga.**
3. **Bordo di U a n = 12 [S, non misurato].** A n = 12 è misurato solo ℓ_m = 8 e mancano G4, G1d, G2d; il bordo è quindi una stima per estrapolazione con la pendenza di n = 8 (d ln W/dℓ_m = 1,46, la sua incertezza vale solo ±0,04 in ℓ_m): **ℓ_m = 7,66–7,72 con G4 = 0 (S0, S1, S4, S5), 7,90 (S2, G3/G2 e G4/G2 di n = 8), 8,03–8,05 (S6, S3: G4 = 0,5·G2, pessimistico)**, barre statistiche ± 0,15–0,25; in ℓ nominale 6,9–7,1. W(ℓ_m = 8) = 0,030 [0,022; 0,040] (S4, P(W ≤ 0,0459) = 0,95); 0,048 [0,039; 0,057] (S6, P = 0,42). **Il bordo di U resta a ℓ_m ≈ 8 (7,7–8,05)**: per n = 4, 6, 8 con G1–G4 e doppio twist misurati 8,06, 7,79, 8,17. La dispersione fra scenari (0,35) supera l'errore statistico: dipende da G4 non misurato.
4. **Criterio di Astra a ℓ_m = 9, n = 12: non valutabile [N/S].** Mancano (i) i gruppi a 17 nodi di ℓ_m = 9 (coda in corso), (ii) qualunque spettro e traccia a metà tempo a n = 12 (`jobs_flux.txt` ha solo n = 4, 6; n_S solo n = 4, 6, 8). Quello che si può dire: a ℓ_m = 8 il termine dei twist da solo, con Y = 8a + 2b + 2c (+2d) = 0,033 ± 0,010 (G4 = 0), vale 0,033 (+2σ: 0,053 > 0,05): **come n = 4 a ℓ_m = 8, il budget dei twist non basta a +2σ**, quindi P3 non è soddisfatto a ℓ_m = 8 a n = 12 (collo di bottiglia Y, non il gap). A ℓ_m = 9 per estrapolazione (δ cala ×0,25 per ℓ_m, [S]) Y ≈ 0,008–0,016; con i valori di n = 8 come proxy U(g) ≤ 0,05 richiede g_* = 6,96 (+2: 10,13) contro n·E₁⁰ del modello 14,2 (non misurato): sarebbe soddisfatto con margine ≈ +4 **se** n = 12 si comporta come n = 8; è una previsione, non una verifica. I risultati a n = 4, 6 (U ≤ 0,018–0,021, +2: 0,030–0,033 ≤ 0,05) restano quelli della Sezione 6 (riprodotti identici in `out7_astra.txt`).
5. **Anomalia G3/G4: NON confermata [N].** n = 4, ℓ_m = 10 (β = 2,2301), 33 nodi, σ ≈ 2,2·10⁻⁴: **δ_G3 = −0,00035 ± 0,00022 (−1,6σ), δ_G4 = −0,00002 ± 0,00023 (−0,1σ)** (errore = stat ⊕ |Simpson − trapezi|), controllo **δ_G2 = +0,00070 ± 0,00027 (+2,6σ)**: la misura vede il segnale G2 e non vede G3, G4. Limiti superiori al 95 % (δ ≥ 0 [D], a priori piatto troncato): **G3 ≤ 2,6·10⁻⁴, G4 ≤ 4,4·10⁻⁴**, cioè G3/G2 ≤ 0,37 e G4/G2 ≤ 0,63 (con G2 centrale; con G2 − 2σ: 1,6 e 2,7). Consistente con il modello di stringa (G3, G4 ≲ 10⁻⁵) e con δ = 0 per entrambi.

**1. Dati e controlli di completezza.** Nomi dei lavori: `jobs_1212.txt` = `tp_n12l8G*`, `jobs_1112.txt` = `tw_n12l8G*`, `jobs_n12l9.txt` = `tw_n12l9G*`; un lavoro è completo solo con `out_prod/logs/<nome>.done` (verificato: nessun lavoro di `jobs_1112/1212` senza marcatore). La coda n = 12 a ℓ_m = 9 era in corso (STATUS 14 dic 08:03: 60/147 avviati) e scrive solo file β = 6,0803, tutti ignorati. n = 12, ℓ_m = 8: G1 = 12³ (42 file-nodo), G2 = 12×24×12 modo 1, G3 = stesso toro modo 2, tutti 17 nodi, blocchi minimi 86–199. Misurati a n = 12: **G1, G2, G3; non misurati: G4 (24×24×12), G1d, G2d** (`jobs_1112.txt` aveva i modi 3 per n = 4, 6, 8 e n = 12 solo modo 1).

**2. Anomalia G3/G4: che cosa si sospettava (letto/dedotto).** Letto: `jobs_anom.txt` (riga 1) dice solo «anomaly check G3/G4 (and G2 control) at n = 4, l_m = 10, 33 lambda nodes, sigma 3e-4»; `README.md` principale (11–12 dic) lo giustifica solo con «controllo dell'anomalia G3/G4» e il costo (~42 ore-core); non ho trovato altrove una definizione scritta di «anomalia». **Dedotto** dai numeri delle Sezioni 2–5: G3, G4 sono ≈ 0 nel modello (δ_(0,1) = 6·10⁻⁶, `out_string_twist.txt`) e ≥ 0 [D], ma le misure a σ ≈ 2·10⁻³ ballano di segno e di ordine di grandezza (G4 = −0,0034 ± 0,0019 a n = 6; G3, G4 = +0,0029, +0,0039 a n = 8), gonfiando W_hi di 0,005–0,01. L'ipotesi di anomalia: G3/G4 hanno un valore **vero** positivo dell'ordine di 0,002–0,004 (cioè 30–60 % di G2), che renderebbe U più difficile; l'ipotesi nulla: sono ≈ 0 e il ballo è solo rumore. Ho testato questo.
**Risultato** (`out7_anom.txt`): con σ ≈ 2,2·10⁻⁴ (10× più piccolo) G3 e G4 sono compatibili con zero (z = −1,6; −0,1), con limite al 95 % 2,6·10⁻⁴ e 4,4·10⁻⁴, ≈ 10× sotto i valori «anomali» di n = 8 (0,003–0,004). Le misure precedenti raggruppate (n = 4, 6, 8, 12; 7 valori) danno χ² = 9,6 su 7 gdl (p = 0,21) rispetto a δ = 0 (media pesata +0,00025 ± 0,00073): **nessuna deviazione significativa neppure lì**; unite alle nuove, χ² = 12,1 su 9 gdl (p = 0,21). **Conclusione [N]: l'anomalia non c'è: era rumore.** Limiti: (i) il controllo è a n = 4, ℓ_m = 10, non a ℓ_m = 8 né a n = 6, 8, dove i valori sospetti erano; G3, G4 potrebbero crescere più in fretta di G2 al calare di ℓ_m (il limite relativo G4/G2 ≤ 0,63 è debole: G2 è solo 3σ sopra 0 a ℓ_m = 10); (ii) G3 ha z = −1,6 (negativo, fisicamente impossibile [D]): fluttuazione statistica a 1,6σ, non un segnale; (iii) il sottoinsieme a 17 nodi di G2 dà 0,00013 ± 0,00042 contro 0,00070 (diff −1,4σ₁₇): l'errore di quadratura di G2 (1,35·10⁻⁴) è incluso, ma la quadratura è il limite a questa precisione; (iv) errore σ misurato 2,2·10⁻⁴, non 3·10⁻⁴ pianificato (migliore).
**Effetto sul budget:** se G3 ≈ G4 ≈ 0 (come il modello e questo controllo), gli scenari pessimistici S3, S6 (G4 = 0,5·G2) di §3 sono disfavoriti a ℓ_m = 10, ma **non** esclusi a ℓ_m = 8 (da estrapolare con cautela: un solo (n, ℓ_m)).

**3. Tabella aggiornata (c): ℓ_m = 8 se non detto altrimenti.** W = maggiorante con doppio twist misurato (n = 4, 6, 8) o scenario S4 (n = 12: G3 misurato, G1d/G2d con i rapporti di n = 8, G4 = 0) [S]; mediana [16–84 %] con δ ≥ 0, P = P(W ≤ 0,0459).

| n | δ_G2(ℓ_m = 8) | W(ℓ_m = 8) | P | U: bordo ℓ_m (ℓ = 4n/β) | n·E₁⁰, ℓ_m = 8 | n·E₁⁰, ℓ_m = 9 |
|---|---|---|---|---|---|---|
| 4 | 0,00749 ± 0,00025 | 0,0489 [0,046; 0,052] | 0,12 | 8,06 [8,02; 8,10] (6,05) | 11,59 ± 0,07 | 12,35 ± 0,07 |
| 6 | 0,00573 ± 0,00028 | 0,0327 [0,030; 0,036] | 1,00 | 7,79 [7,75; 7,84] (6,34) | 12,84 ± 0,45 | 14,29 ± 0,06 |
| 8 | 0,00678 ± 0,00100 | 0,0492 [0,041; 0,057] | 0,34 | 8,17 [8,06; 8,31] (6,89) | non misurato (modello [S]: 12,65) | non misurato (modello [S]: 14,24) |
| **12** | **0,00724 ± 0,00107** | **0,030 [0,022; 0,040] [S]** (S6 pessimistico: 0,048) | 0,95 (0,42) | **≈ 7,7 (7,66–8,05) [S]** (6,9–7,1) | non misurato (modello [S]: 12,65) | non misurato (modello [S]: 14,24) |

Errori: statistici (blocchi) ⊕ |Simpson − trapezi| per i δ; i bordi aggiungono l'interpolazione (differenza con PCHIP, in `out7_map.txt` §6 solo per n ≤ 8: ≈ 0,02–0,07 in ℓ_m); **non** inclusi: calibrazione ℓ_m ↔ ℓ, G4d a n ≤ 8 (D₃ ∈ [3δ_G4; 4δ_G4]), rapporti del modo 3 misurati solo a ℓ_m = 8 e applicati altrove. A n = 12 l'errore dominante è sistematico di scenario (G4, G1d, G2d non misurati): ± 0,35 in ℓ_m, più delle barre statistiche. n·E₁⁰ per n = 4, 6 sono i valori della Sezione 6 (minimo sulle tre fette; alcuni fit a 2 punti, vedi Sezione 6 §1).
**Deriva del bordo per raddoppio:** 4 → 8: +0,11 ± 0,17 (invariata, Sezione 5); **6 → 12: −0,07 ± 0,20 (S4), +0,24 ± 0,14 (S6)** [S]: sotto 0,3 a 1σ negli scenari con G4 = 0; nello scenario pessimistico S6 il limite a 1σ è 0,38. **Il criterio «deriva < 0,3 per raddoppio» è soddisfatto a 1σ con G4 = 0, non verificabile in modo indipendente dallo scenario finché G4 (n = 12) non è misurato.**

**4. Limiti.** (a) Un solo ℓ_m a n = 12; il bordo è estrapolato. (b) G4, G1d, G2d (n = 12) e G4d (tutti gli n) non misurati. (c) Criterio di Astra: nessuno spettro a n = 12 né a n = 8; il g del modello (14,2 a ℓ_m = 9) non è un minorante verificato. (d) Anomalia: testata solo a n = 4, ℓ_m = 10. (e) Barre statistiche; nessun referee; **nessun certificato**. (f) La coda ℓ_m = 9 in corso (n = 12) deciderà (a) e il punto 4; Y(12, ℓ_m = 9) ≈ 0,008–0,016 è un'estrapolazione.

---

# Section 7 (14 Dec 2026) — complete n = 12 at ℓ_m = 8, G3/G4 anomaly check, Astra criterion

Claude Sonnet 5.5, 14 Dec 2026. **Not reviewed.** **[N]** numerical, **[S]** scenario/estimate, **[D]** proved elsewhere. Data read-only from `center-twist/` (copied 14 Dec 08:10): `out_prod/` (queue `jobs_1212.txt`: all 115 jobs have `.done`, plus the earlier queues) and `out_anom/` (`jobs_anom.txt`, 99/99 `.done`). **Excluded as partial:** every file with β = 6.0803 (= n = 12, ℓ_m = 9, `jobs_n12l9.txt`, 31/147 jobs finished, no complete 17-node group): `map7.py` builds `data7_out_prod/` (symlinks) without them. New scripts: `map7.py` → `out7_map.txt`, `map7_deltas.json` (copy of `map5.py`, loader that **pools all chains** of a node); `astra7.py` → `out7_astra.txt` (copy of `astra_check.py` + n = 12 section); `anom7.py` → `out7_anom.txt`; `out7_twist_analyze.txt` = the official `twist_analyze.py` on `data7_out_prod/`. Reproduce: `.venv/bin/python coverage-map/{map7,astra7,anom7}.py`. Sections 1–6 are untouched.

**0. In brief.**
1. **Correction to the Section 5 n = 12 numbers [N].** `twistlib.load` keeps one file (chain) per node: fine for n ≤ 8 (single chain), but the n = 12 jobs are split into chains c1, c2, …, so Section 5 used a single chain (σ ≈ 3·10⁻³). With all chains (same values as the official `twist_analyze.py`): **δ_G1 = 0.00205 ± 0.00105, δ_G2 = 0.00724 ± 0.00107, δ_G3 = 0.0010 ± 0.0023** (n = 12, ℓ_m = 8, β = 6.7525); Section 5 had G2 = 0.0035 ± 0.0029 (compatible, 1.3σ, but the error is now 2.7× smaller). n ≤ 8 unchanged (diff with `out5_map.txt`: rounding only).
2. **δ_G2(ℓ_m = 8) is flat from n = 4 to 12 [N]:** 0.00749 ± 0.00025 (4), 0.00573 ± 0.00028 (6), 0.00678 ± 0.00100 (8), **0.00724 ± 0.00107 (12)**; δ₁₂/δ₈ = 1.07 ± 0.20. κ_eff(8→12) = 0.986 [0.972; 0.996], κ(6→12) = 0.980, κ(4→12) = 1.003 [0.990; 1.017] (ℓ_m scale, statistical + interpolation errors, now inside the range of the measured curves). **No sign of runaway.**
3. **U edge at n = 12 [S, not measured].** At n = 12 only ℓ_m = 8 is measured and G4, G1d, G2d are missing; the edge is therefore an extrapolation with the n = 8 slope (d ln W/dℓ_m = 1.46, whose uncertainty is only ±0.04 in ℓ_m): **ℓ_m = 7.66–7.72 with G4 = 0 (S0, S1, S4, S5), 7.90 (S2, n = 8 G3/G2 and G4/G2), 8.03–8.05 (S6, S3: G4 = 0.5·G2, pessimistic)**, statistical bars ± 0.15–0.25; nominal ℓ 6.9–7.1. W(ℓ_m = 8) = 0.030 [0.022; 0.040] (S4, P(W ≤ 0.0459) = 0.95); 0.048 [0.039; 0.057] (S6, P = 0.42). **The U edge stays at ℓ_m ≈ 8 (7.7–8.05)**: for n = 4, 6, 8 with G1–G4 and the double twist measured, 8.06, 7.79, 8.17. The spread between scenarios (0.35) exceeds the statistical error: it depends on the unmeasured G4.
4. **Astra criterion at ℓ_m = 9, n = 12: not evaluable [N/S].** Missing: (i) the complete 17-node ℓ_m = 9 groups (queue running), (ii) any spectrum or half-time trace at n = 12 (`jobs_flux.txt` has only n = 4, 6; n_S only n = 4, 6, 8). What can be said: at ℓ_m = 8 the twist term alone, with Y = 8a + 2b + 2c (+2d) = 0.033 ± 0.010 (G4 = 0), is 0.033 (+2σ: 0.053 > 0.05): **as for n = 4 at ℓ_m = 8, the twist budget is insufficient at +2σ**, so P3 is not satisfied at ℓ_m = 8 for n = 12 (bottleneck Y, not the gap). At ℓ_m = 9 by extrapolation (δ drops ×0.25 per ℓ_m, [S]) Y ≈ 0.008–0.016; with the n = 8 values as proxy, U(g) ≤ 0.05 needs g_* = 6.96 (+2: 10.13) against the model n·E₁⁰ of 14.2 (not measured): it would be satisfied with margin ≈ +4 **if** n = 12 behaves like n = 8; this is a prediction, not a verification. The n = 4, 6 results (U ≤ 0.018–0.021, +2: 0.030–0.033 ≤ 0.05) remain those of Section 6 (reproduced identically in `out7_astra.txt`).
5. **G3/G4 anomaly: NOT confirmed [N].** n = 4, ℓ_m = 10 (β = 2.2301), 33 nodes, σ ≈ 2.2·10⁻⁴: **δ_G3 = −0.00035 ± 0.00022 (−1.6σ), δ_G4 = −0.00002 ± 0.00023 (−0.1σ)** (error = stat ⊕ |Simpson − trapezoid|), control **δ_G2 = +0.00070 ± 0.00027 (+2.6σ)**: the measurement sees the G2 signal and does not see G3, G4. 95 % upper limits (δ ≥ 0 [D], flat prior truncated at 0): **G3 ≤ 2.6·10⁻⁴, G4 ≤ 4.4·10⁻⁴**, i.e. G3/G2 ≤ 0.37 and G4/G2 ≤ 0.63 (central G2; with G2 − 2σ: 1.6 and 2.7). Consistent with the string model (G3, G4 ≲ 10⁻⁵) and with δ = 0 for both.

**1. Data and completeness checks.** Job names: `jobs_1212.txt` = `tp_n12l8G*`, `jobs_1112.txt` = `tw_n12l8G*`, `jobs_n12l9.txt` = `tw_n12l9G*`; a job is complete only with `out_prod/logs/<name>.done` (checked: no job of `jobs_1112/1212` without a marker). The n = 12, ℓ_m = 9 queue was running (STATUS 14 Dec 08:03: 60/147 launched) and writes only β = 6.0803 files, all ignored. n = 12, ℓ_m = 8: G1 = 12³ (42 node files), G2 = 12×24×12 mode 1, G3 = same torus mode 2, all 17 nodes, minimum blocks 86–199. Measured at n = 12: **G1, G2, G3; not measured: G4 (24×24×12), G1d, G2d** (`jobs_1112.txt` had mode 3 for n = 4, 6, 8 and only mode 1 for n = 12).

**2. G3/G4 anomaly: what was suspected (read/inferred).** Read: `jobs_anom.txt` (line 1) only says "anomaly check G3/G4 (and G2 control) at n = 4, l_m = 10, 33 lambda nodes, sigma 3e-4"; the main `README.md` (11–12 Dec) justifies it only as "anomaly check G3/G4" plus the cost (~42 core-hours); I found no written definition of "anomaly" elsewhere. **Inferred** from the numbers of Sections 2–5: G3, G4 are ≈ 0 in the model (δ_(0,1) = 6·10⁻⁶, `out_string_twist.txt`) and ≥ 0 [D], but the σ ≈ 2·10⁻³ measurements fluctuate in sign and size (G4 = −0.0034 ± 0.0019 at n = 6; G3, G4 = +0.0029, +0.0039 at n = 8), inflating W_hi by 0.005–0.01. The anomaly hypothesis: G3/G4 have a **true** positive value of order 0.002–0.004 (30–60 % of G2), which would make U harder; the null: they are ≈ 0 and the scatter is noise. I tested this.
**Result** (`out7_anom.txt`): with σ ≈ 2.2·10⁻⁴ (10× smaller) G3 and G4 are compatible with zero (z = −1.6; −0.1), with 95 % limits 2.6·10⁻⁴ and 4.4·10⁻⁴, ≈ 10× below the "anomalous" n = 8 values (0.003–0.004). The earlier values pooled (n = 4, 6, 8, 12; 7 values) give χ² = 9.6 on 7 dof (p = 0.21) against δ = 0 (weighted mean +0.00025 ± 0.00073): **no significant deviation there either**; together with the new ones, χ² = 12.1 on 9 dof (p = 0.21). **Conclusion [N]: there is no anomaly: it was noise.** Limits: (i) the check is at n = 4, ℓ_m = 10, not at ℓ_m = 8 nor at n = 6, 8, where the suspicious values were; G3, G4 could grow faster than G2 as ℓ_m falls (the relative limit G4/G2 ≤ 0.63 is weak: G2 is only 3σ above 0 at ℓ_m = 10); (ii) G3 has z = −1.6 (negative, physically impossible [D]): a 1.6σ statistical fluctuation, not a signal; (iii) the 17-node subset of G2 gives 0.00013 ± 0.00042 against 0.00070 (diff −1.4σ₁₇): the G2 quadrature error (1.35·10⁻⁴) is included, but quadrature is the limit at this precision; (iv) measured σ is 2.2·10⁻⁴, not the planned 3·10⁻⁴ (better).
**Effect on the budget:** if G3 ≈ G4 ≈ 0 (as in the model and in this check), the pessimistic scenarios S3, S6 (G4 = 0.5·G2) of §3 are disfavoured at ℓ_m = 10 but **not** excluded at ℓ_m = 8 (extrapolate with care: a single (n, ℓ_m)).

**3. Updated table (c): ℓ_m = 8 unless stated.** W = upper bound with measured double twist (n = 4, 6, 8) or scenario S4 (n = 12: measured G3, G1d/G2d with the n = 8 ratios, G4 = 0) [S]; median [16–84 %] with δ ≥ 0, P = P(W ≤ 0.0459).

| n | δ_G2(ℓ_m = 8) | W(ℓ_m = 8) | P | U: edge ℓ_m (ℓ = 4n/β) | n·E₁⁰, ℓ_m = 8 | n·E₁⁰, ℓ_m = 9 |
|---|---|---|---|---|---|---|
| 4 | 0.00749 ± 0.00025 | 0.0489 [0.046; 0.052] | 0.12 | 8.06 [8.02; 8.10] (6.05) | 11.59 ± 0.07 | 12.35 ± 0.07 |
| 6 | 0.00573 ± 0.00028 | 0.0327 [0.030; 0.036] | 1.00 | 7.79 [7.75; 7.84] (6.34) | 12.84 ± 0.45 | 14.29 ± 0.06 |
| 8 | 0.00678 ± 0.00100 | 0.0492 [0.041; 0.057] | 0.34 | 8.17 [8.06; 8.31] (6.89) | not measured (model [S]: 12.65) | not measured (model [S]: 14.24) |
| **12** | **0.00724 ± 0.00107** | **0.030 [0.022; 0.040] [S]** (S6 pessimistic: 0.048) | 0.95 (0.42) | **≈ 7.7 (7.66–8.05) [S]** (6.9–7.1) | not measured (model [S]: 12.65) | not measured (model [S]: 14.24) |

Errors: statistical (blocks) ⊕ |Simpson − trapezoid| for the δ; the edges add interpolation (difference with PCHIP, in `out7_map.txt` §6 only for n ≤ 8: ≈ 0.02–0.07 in ℓ_m); **not** included: the ℓ_m ↔ ℓ calibration, G4d at n ≤ 8 (D₃ ∈ [3δ_G4; 4δ_G4]), mode-3 ratios measured only at ℓ_m = 8 and applied elsewhere. At n = 12 the dominant error is the scenario systematic (G4, G1d, G2d unmeasured): ± 0.35 in ℓ_m, more than the statistical bars. n·E₁⁰ for n = 4, 6 are the Section 6 values (minimum over the three slices; some 2-point fits, see Section 6 §1).
**Edge drift per doubling:** 4 → 8: +0.11 ± 0.17 (unchanged, Section 5); **6 → 12: −0.07 ± 0.20 (S4), +0.24 ± 0.14 (S6)** [S]: below 0.3 at 1σ in the G4 = 0 scenarios; in the pessimistic S6 the 1σ limit is 0.38. **The criterion "drift < 0.3 per doubling" is satisfied at 1σ with G4 = 0 and cannot be verified independently of the scenario until G4 (n = 12) is measured.**

**4. Limits.** (a) One ℓ_m at n = 12; the edge is extrapolated. (b) G4, G1d, G2d (n = 12) and G4d (all n) not measured. (c) Astra criterion: no spectrum at n = 12 nor at n = 8; the model g (14.2 at ℓ_m = 9) is not a verified lower bound. (d) Anomaly: tested only at n = 4, ℓ_m = 10. (e) Statistical bars; no referee; **no certificate**. (f) The running ℓ_m = 9 queue (n = 12) will settle (a) and point 4; Y(12, ℓ_m = 9) ≈ 0.008–0.016 is an extrapolation.
