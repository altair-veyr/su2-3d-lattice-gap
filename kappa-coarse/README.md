# KC — κ_eff di SU(2) 3D sui reticoli grossi n = 2, 3

> **Nota del referee (RKC, GPT, 10 dic): corretto con correzioni** (`review-kappa-coarse/`, script rieseguito dal coordinatore: output identico). κ₃→₆ = 1,094 ± 0,004 e 1,221 ± 0,014 confermati (interpolazione lineare; la cubica perde monotonia nella coda, a ℓ = 7 lo scarto fra metodi supera la barra statistica). δ/δ_LO = 1,0335 ± 0,0084 a β = 0,8885 rifatto a mano. **Attenzione:** κ_eff dipende dalla definizione della scala: ±5 % sul termine 0,9/β sposta κ₃→₆ in 1,088–1,100 / 1,212–1,229, ma **togliendo del tutto la correzione 0,9/β si ottiene 0,944 e 1,016**, cioè κ_eff ≈ 1, non > 1. L'ordine δ₂ > δ₃ > δ₆ a ℓ fisso è un fatto [N] sulla scala adottata; «κ_eff > 1» dipende dalla scala. L'inversione 2→6 cade a β ≲ 1, dove la scala è estrapolata. Bias di quadratura (Simpson 17 nodi) da quantificare con una griglia più fitta. Il Lemma P e l'esclusione di una degenerazione ∝ 1/n₀ restano aperti.

> **Referee note (RKC, GPT, 10 Dec): correct with corrections** (`review-kappa-coarse/`, script rerun by the coordinator: identical output). κ₃→₆ = 1.094 ± 0.004 and 1.221 ± 0.014 confirmed (linear interpolation; the cubic loses monotonicity in the tail). **Caveat:** κ_eff depends on the scale definition; dropping the 0.9/β correction gives 0.944 and 1.016, i.e. κ_eff ≈ 1. The ordering δ₂ > δ₃ > δ₆ at fixed ℓ is [N] on the adopted scale; the 2→6 inversion lies at β ≲ 1 where the scale is extrapolated. Quadrature bias still to be quantified. Lemma P remains open.

*English version below.* Claude Sonnet 5.5, 10 dic 2026. Non rivisto. Etichette: **[N]** numerico (Monte Carlo, double), **[S]** stima/interpretazione. Nessun risultato dimostrato.

**Misura [N].** Codice di `center-twist/` non modificato (`hb3d_twist.c`, `run_twist.py`, `twist_analyze.py`), uscita in `out_prod/`. Toro n×2n×n modo 1 (pila di 2n placchette), β(n, ℓ) di `gen_twist_jobs.py` (ℓ = 3,972·n/β·(1+0,9/β)), 17 nodi λ uniformi, Simpson; 500 sweep di termalizzazione, blocchi da 2000 sweep, τ_int ≈ 0,5. 1 ora e mezza circa di portatile, 4 processi, `nice -n 10`. Tabella completa: `delta_table.txt`, analisi grezza `out_prod_analysis.txt`. Errore = statistico (blocchi); la quadratura |Simpson − trapezi| è ≤ 1 % di δ per δ ≥ 5·10⁻³ (ℓ ≤ 10 per n = 3) ed è riportata nella tabella.

| ℓ | δ(n=2) | δ(n=3) | δ(n=6) (`out_partial_10dic`) |
|---|---|---|---|
| 4 | 0,6452 ± 0,0022 | 0,5832 ± 0,0048 | |
| 5 | 0,4308 ± 0,0030 | 0,2969 ± 0,0066 | |
| 6 | 0,2920 ± 0,0031 | 0,1239 ± 0,0041 | |
| 7 | 0,1971 ± 0,0025 | 0,0473 ± 0,0017 | 0,0275 ± 0,0003 |
| 8 | 0,1419 ± 0,0020 | 0,02079 ± 0,00052 | 0,00573 ± 0,00027 |
| 9 | 0,1034 ± 0,0013 | 0,01024 ± 0,00042 | 0,00047 ± 0,00027 |
| 10 | 0,0798 ± 0,0009 | 0,00479 ± 0,00040 | |
| 11 | 0,0607 ± 0,0006 | 0,00251 ± 0,00039 | |
| 12 | 0,0495 ± 0,0005 | 0,00149 ± 0,00037 | |
| 14 / 16 | 0,0328 / 0,0236 (± 0,0002) | 0,0010 ± 0,0006 / −0,0005 ± 0,0005 (compatibili con 0) | |
| 20 / 28 / 32 | 0,0134 / 0,0058 / 0,0042 (± 0,0001) | | |

n = 2 è stato esteso fino a ℓ = 32 (β = 0,61; fuori dal calibrato di β(ℓ), solo parametrizzazione) perché δ₂ non scende sotto 5·10⁻³ prima.
**Controllo [N]:** a forte accoppiamento (n = 2, β ≤ 1,05) δ/δ_LO = 1,00–1,03 (δ_LO = 2·L_y·u^{L_xL_t}, `out_sc_check.txt`). **Controllo esatto con la matrice di trasferimento: NON eseguito.** `lemma-M/lib` e `seed-reimpl` danno solo il settore neutro con intervalli (β = 3/2, i settori carichi sono maggiorati, non calcolati) e non il rapporto Z_k/Z₀ completo su 2×4×2: servirebbe codice nuovo.

**κ_eff [N, C = 1]** (`kappa_from_mc.py`; δ_grosso interpolato in log δ, a tratti lineare e con fit cubico pesato, concordano entro l'errore; errore Monte Carlo sull'interpolazione, senza la quadratura):
| coppia | ℓ = 7 | ℓ = 8 | ℓ = 9 |
|---|---|---|---|
| 2 → 6 | 2,15 ± 0,01 | 3,51 ± 0,06 | non risolto (δ₆ < 2σ) |
| 3 → 6 | 1,094 ± 0,004 | 1,22 ± 0,01 | non risolto |
| 2 → 3 (ℓ = 4…10) | 1,06; 1,19; 1,40; 1,75; 2,11; 2,46; 2,99 ± 0,1 | κ > 2,9 a ℓ = 11 (limite inferiore) | |

**Verdetto [S].** Né ≈ 0,5 / 0,33 (degenerazione ∝ 1/n₀) né un κ ≈ 0,75–0,9: a taglia fisica fissa δ_grosso(ℓ) è **sempre maggiore** di δ_fine(ℓ) (ℓ = 7: 0,197 > 0,047 > 0,0275 per n = 2, 3, 6; ℓ = 8: 0,142 > 0,021 > 0,0057), quindi κ_eff > 1: il Lemma P vale con κ = 1, C = 1 su questi dati, nessuna degenerazione tipo U(1). Va nel verso dello scenario «stabile» (κ_eff ≳ 0,9), ma κ_eff dipende molto da n₀ e da ℓ (cresce con ℓ, decresce con n₀ e con il fine) e non è «stabile» in senso stretto: la monotonia in n (δ cala con n a ℓ fisso) è ciò che conta. Fiducia: moderata-bassa. Mancano n = 4 (script pronto: `kappa_from_mc.py --fine X --nfine 6 --coarse X --ncoarse 4`) e n ≥ 8; il fine n = 6 è noto solo a ℓ = 7–9 (a ℓ = 9 δ non risolto); se δ_n(ℓ) risalisse per n grande lo scenario cambierebbe. Se la definizione intesa fosse invertita (δ_fine(ℓ′) = δ_grosso(ℓ)), i valori sarebbero 1/κ.

**File.** `kc_run.py` (driver, Pool 4, nice), `kc_plan.py` (+`plan_nblocks.json`), `run_{A,B,C}.sh`, `kappa_from_mc.py`, `out_kappa_*.txt/json`, `delta_table.txt`, `out_prod/`, `out_pilot/` (piloti, 0,1 h). Riproduzione: `run_A.sh`, `run_B.sh`, `run_C.sh`, poi `twist_analyze.py out_prod` e `kappa_from_mc.py`.

---
## English version
Claude Sonnet 5.5, 10 Dec 2026. Not reviewed. Labels: **[N]** numerical (Monte Carlo, double), **[S]** estimate/interpretation. Nothing proved.

**Measurement [N].** Unmodified `center-twist/` code, output in `out_prod/`; torus n×2n×n mode 1, β(n, ℓ) from `gen_twist_jobs.py`, 17 uniform λ nodes, Simpson, blocks of 2000 sweeps, τ_int ≈ 0.5; about 1.5 h on the laptop, 4 processes, `nice -n 10`. Full table in `delta_table.txt`; error = statistical (blocks); quadrature |Simpson − trapezoid| ≤ 1 % of δ for δ ≥ 5·10⁻³. The table above gives δ(n, ℓ) (same numbers; n = 6 from `out_partial_10dic.txt`). n = 2 was extended to ℓ = 32 (β = 0.61, parametrisation only) because δ₂ stays above 5·10⁻³ until then.
**Check [N]:** at strong coupling (n = 2, β ≤ 1.05) δ/δ_LO = 1.00–1.03. **Exact transfer-matrix check NOT done:** `lemma-M/lib` and `seed-reimpl` give only the neutral sector with intervals (β = 3/2; charged sectors are bounded, not computed), not the full Z_k/Z₀ on 2×4×2; new code would be needed.

**κ_eff [N, C = 1]** (`kappa_from_mc.py`; log δ interpolation, piecewise linear and weighted cubic agree; MC error without quadrature): 2→6: 2.15 ± 0.01 (ℓ = 7), 3.51 ± 0.06 (ℓ = 8); 3→6: 1.094 ± 0.004, 1.22 ± 0.01; ℓ = 9 unresolved (δ₆ < 2σ); 2→3: 1.06, 1.19, 1.40, 1.75, 2.11, 2.46, 2.99 ± 0.1 for ℓ = 4…10, lower bound κ > 2.9 at ℓ = 11.

**Verdict [S].** Neither ≈ 0.5/0.33 (∝ 1/n₀ degeneration) nor κ ≈ 0.75–0.9: at fixed physical size δ_coarse(ℓ) is always larger than δ_fine(ℓ) (ℓ = 7: 0.197 > 0.047 > 0.0275 for n = 2, 3, 6; ℓ = 8: 0.142 > 0.021 > 0.0057), so κ_eff > 1: Lemma P holds with κ = 1, C = 1 on these data and there is no U(1)-type degeneration. This points to the "stable" scenario (κ_eff ≳ 0.9), but κ_eff depends strongly on n₀ and ℓ, so it is not "stable" in the strict sense; what matters is that δ decreases with n at fixed ℓ. Confidence: moderate-low: n = 4 (script ready) and n ≥ 8 missing; fine n = 6 known only at ℓ = 7–9 (δ unresolved at ℓ = 9); if δ_n(ℓ) turned up for large n the picture would change. If the intended definition is reversed, values are 1/κ.
