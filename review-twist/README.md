# Referee twist (vortex-bounds §2, certify-large §6) (Twist referee (vortex-bounds §2, certify-large §6))
*English version below: [English version](#english-version)*

Rapporto completo nel messaggio finale del referee. Codice: `z2_twist_check.py`
(riusa `review-fluxfree/z2_check.py`; Z2 3D, 6 valori di beta, tori con fetta <= 20 link),
`rational_checks.py` (frazioni esatte, soglie no-go). Un thread di calcolo locale ciascuno.

## Sintesi (scritta dal coordinatore, 30 nov 2026; conti ricontrollati)
- **Verdetto:** nessun errore in `vortex-bounds/` §2 e `certify-large/` §6. Costanti riprodotte con
  frazioni esatte. Dimostrato **sotto ipotesi**: (T) T ≥ 0 di classe traccia, S di centro che commuta
  con T, vuoto unico con S = +1, e l'identità twist↔traccia per SU(2) (verificata esattamente solo su Z₂).
- **Condizione da esplicitare:** la direzione del tempo dev'essere trasversa al twist (j ≠ i). Con
  j = i la disuguaglianza è falsa (su Z₂: 15 violazioni su 162).
- **Basta il Δ completo:** non serve un difetto direzionale (tutti i d ≥ 0).
- **Z₂ esatto:** 0 violazioni su tutte le disuguaglianze dichiarate (fino a 546 controlli per tipo);
  B(d) satura, la quarta potenza lascia margine sui tori piccoli.
- **Coerenza con il no-go:** Δ ≤ 1/8 è ammesso dal no-go da n·a√σ ≥ 2,22 (contro 2,51 per 0,031)
  [numerico, Nambu–Goto e Teper].
- **Rafforzamento (referee; ricalcolato dal coordinatore, non rivisto):** con Δ(4) ≤ 0,0390358186
  (β = 1,5): max(1 − Z[z]/Z) su 8³ ≈ 5,7·10⁻⁸ (referee: ≤ 6,13·10⁻⁸ per eccesso), ρ(4³) ≈ 0,0050.
  Circa 2·10⁴ volte meglio dello 0,00129 di certify-large: tre quadrature invece di una.

---

## English version

# Twist referee (vortex-bounds §2, certify-large §6)

Full report in the referee's final message. Code: `z2_twist_check.py`
(reuses `review-fluxfree/z2_check.py`; Z2 3D, 6 values of beta, tori with slice <= 20 links),
`rational_checks.py` (exact fractions, no-go thresholds). One local computation thread each.

## Summary (written by the coordinator, 30 Nov 2026; computations rechecked)
- **Verdict:** no error in `vortex-bounds/` §2 and `certify-large/` §6. Constants reproduced with
  exact fractions. Proved **under hypotheses**: (T) T ≥ 0 of trace class, S of the centre commuting
  with T, unique vacuum with S = +1, and the twist↔trace identity for SU(2) (checked exactly only on Z₂).
- **Condition to be made explicit:** the time direction must be transverse to the twist (j ≠ i). With
  j = i the inequality is false (on Z₂: 15 violations out of 162).
- **The full Δ suffices:** no directional defect is needed (all d ≥ 0).
- **Exact Z₂:** 0 violations of all the stated inequalities (up to 546 checks per type);
  B(d) saturates, the fourth power leaves margin on the small tori.
- **Consistency with the no-go:** Δ ≤ 1/8 is allowed by the no-go from n·a√σ ≥ 2.22 (against 2.51 for 0.031)
  [numerical, Nambu–Goto and Teper].
- **Strengthening (referee; recomputed by the coordinator, not reviewed):** with Δ(4) ≤ 0.0390358186
  (β = 1.5): max(1 − Z[z]/Z) on 8³ ≈ 5.7·10⁻⁸ (referee: ≤ 6.13·10⁻⁸ as an upper bound), ρ(4³) ≈ 0.0050.
  About 2·10⁴ times better than the 0.00129 of certify-large: three quadratures instead of one.
