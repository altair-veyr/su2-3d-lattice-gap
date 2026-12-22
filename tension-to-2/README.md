# tension-to-2 — Tensione di stringa σ > 0 su (1,80; 2]: studio di fattibilità

Agente Claude (Sonnet 5.5), 17 dic 2026. Scritto solo qui; nessun commit, nessun ssh, nessuna installazione. **Non rivisto.**
Etichette: **[D]** dimostrato (dati gli enunciati citati); **[cert]** aritmetica razionale con arrotondamento verso l'esterno; **[N]** numerico; **[S]** stima/scenario.

## Esito
**Una strada chiude già con i dati certificati esistenti**, senza nuovi calcoli: l'**induzione sul tubo** dell'articolo nuovo (`paper-new-2026/paper.tex`, Prop. `prop:ind`) con seme direzionale s = 3 e **L = 8**. Con e(3) ≤ 0,061199 (10 celle, `cells-to-2/out/SUMMARY_final2.txt`) le condizioni μL ≥ 2,562, ρ_{L/2} ≤ 0,0284, ρ_L ≤ 0,01, ρ_{2L} ≤ 0,005 valgono **in tutte le 10 celle** (peggiore: [1,986; 2], μ·8 ≥ 3,0878, ρ₄ ≤ 0,02342, ρ₈ ≤ 0,005679, ρ₁₆ ≤ 0,000270). Dunque **σ ≥ log(1/0,026)/64 > 0,057025 su (1,80; 2]** [D dato (M3), (S2)–(S4), (V1), Lemma periodi ≥ 2 e il seme; costanti **[cert]**]. Lo stesso valore dell'articolo su (0; 1,80] con s=4, L=8. Il «Remark: tension open on (1.80,2]» dell'articolo (che considera solo il flusso) è quindi superabile: la Prop. si applica con L = 8, ≥ 2s = 6.

## 1–2. Strade, ipotesi, dati, costo
| Strada | Ipotesi su (1,80; 2] | Stato | Risultato |
|---|---|---|---|
| **Tubo L=8, s=3** (paper-new Prop. ind) | e(3) ≤ x con x ≤ 0,0697 (bisezione, L=8) | **chiusa** [cert] per tutte le celle | σ > 0,057025 |
| Tubo L=6, s=3 | x ≤ 0,05519 | chiusa solo in 8 celle su 10 (fallisce [1,81; 1,827], 0,060279, e [1,986; 2], 0,061199); a β=2 puntuale passa con margine 8·10⁻⁵ | σ > 0,101379 dove passa |
| Tubo L=10, 12 | x ≤ 0,0800 (L=10) | chiusa | 0,036496; 0,025344 (peggiori di L=8) |
| **Teorema AL** (v4, σ = Λ/32, criterio a l=4, θ=12,9·x₀, x₀ ≤ 0,069) | e(4) ≤ x₀; ricavo e(4) = D(4;8,8) ≤ d(ρ₄) dal criterio con s=3 (Teor. crit (i)) | **chiusa** se la prova dell'App. D dipende solo da e(4) ≤ x₀ ≤ 0,069 (le costanti D3, D4, V3–V6 sono calcolate a x₀ = 0,069, quindi uniformi); il limite ν dal Teor. tori dell'articolo nuovo | σ ≥ Λ/32: da 0,016481 (peggiore, [1,986; 2], x₀ ≤ 0,045747) fino a 0,0417; **più debole del tubo**. Non l'ho riletta riga per riga: **da far verificare** |
| **Flusso con Δ(4) ≤ 0,0449** (nota flusso) | Δ(4) ≤ 0,0449 | **non disponibile**: serve un seme a lato 4 (sezioni 4×4 < 2s = 6); la pipeline a lato 4 fallisce oltre 1,80 | — |
| Flusso con seme di taglia n (OSA4 §3: σ ≥ s'/n², s' = log(1/0,00028)/4 > 2,04) | Δ(n) ≤ 7d(ρ_n) ≤ 0,0449 | n ≥ 10 (celle peggiori), n ≥ 7–8 nelle celle buone: σ ≥ 0,0204 (n=10), 0,0319 (n=8) | **peggiore** del tubo L=8 (0,0570) |
| σ⁺ di SA Prop. 18.16(c) | ricorsione numerica non dimostrata | condizionale | non usata |
| Altre (Ricerca nel repository: `area-law-band*`, `vortex-bounds`, `tube-lemma`, `center-twist`, `uv-twist-bound`) | — | filoni su (0; 1,80] o programmi di ricerca, nessuno copre β > 1,80 | — |

Calcolo: **nessuno nuovo**. `ladder.py` (≈ 5 s, 1 thread) usa le funzioni razionali di `osare-astra-14/check.py` (sha256 nel file di uscita) e le 10 soglie di cella (arrotondate per eccesso da `collect.py`). Uscita: `ladder.out`. Monotonia: tutte le mappe sono monotone nel seme, perciò vale su tutta la cella.

## Come ottenere di più (costi) [S]
1. **σ > 0,1013 su quasi tutto (1,80; 2)**: suddividere le due celle deboli. [1,81; 1,827]: serve ceiling ≤ 0,0551; eccesso sul valore puntuale 0,0507 ≤ 0,0044 con costo ≈ 42w² ⇒ w ≲ 0,0116, cioè 1 nodo nuovo (~45–135 ore-core, ≈ 3–4 h su 30 thread) più centri k=6 (~0,3 ore-core). **Vicino a β = 2 non è raggiungibile** con questo seme: il valore puntuale a 2 è 0,055111 e la soglia L=6 è 0,05519 (margine 8·10⁻⁵, cella di larghezza ≈ 0). Servirebbe un seme migliore (R > 16 o più stati): [S] costo non stimabile con affidabilità, oltre 100 ore-core/nodo.
2. **Esponente del tubo con L=8**: nella Prop. ind p = 0,026 è fissato; il limite del metodo è σ ≲ 1,5μ/L ≈ 0,07 (μ = 0,386). Una rifinitura delle costanti (p dipendente da μL) è un compito teorico, nessun calcolo; guadagno atteso 0,057 → ~0,065 [S].
3. Teorema AL e flusso non servono se si adotta il tubo.

## Cosa NON è verificato
- Prop. ind e le sue ipotesi (M3), (S2)–(S4), (V1) a β ∈ (1,80; 2] sono quelle usate dall'articolo a β = 2 (nodo); il referee ha controllato le 16 disuguaglianze per s=3, L=6 e s=4, L=8, **non per s=3, L=8** (qui ricalcolate con le funzioni del suo `check.py`, ma le condizioni numeriche della Prop. non sono state ricontrollate con codice indipendente).
- Il seme e(3) ≤ 0,061199 è [cert] con le ipotesi del certificato; rivisto da Opus per le celle, non da un secondo modello di altra famiglia per le righe di classe.
- Nessun referee su questo studio.

## 4. Controllo di priorità (regola 9)
Cercato: (i) letteratura interna già raccolta (`lit-novelty-fb-al/`, `lit-gap-3d/`, `lit-scoperte-dic16/`, `lit-stato-dic14/`, `lit-ricognizione/`); (ii) due ricerche web (17 dic) su «rigorous/certified string tension area law 3D SU(2) intermediate coupling» e su hexagonmath.org; (iii) i lavori del repository: Sussman–Alpöge (`sa-3d/src/YMM2.txt`, §18), Grover, rStation, OpenAI.
Trovato: nessuna legge dell'area certificata per SU(2) 3D isotropo a β ∈ (1,80; 2]. Noto: Osterwalder–Seiler/Seiler (β piccolo, soglia non numerica), Cao–Nissim–Sheffield (βW < 1/4), Eriksson (testimone a β minuscolo), risultati Z(2)/monopoli e semiclassici non rigorosi (Borisenko–Voloshyn, Conrady, Kovács–Tomboulis condizionale). **SA §18 (BH) dà la legge dell'area dal seme direzionale e(l) ≤ x₀ ≤ 0,069 a β fisso: il metodo del tubo e la catena AL sono loro** (σ = Λ/(2l²)); la nostra Prop. ind è la variante con stima quadratica; **nessuna rivendicazione di priorità** sul meccanismo. Il valore nuovo è solo l'applicazione con i semi certificati su (1,80; 2]. La ricerca web è limitata (due interrogazioni, nessun accesso al testo di hexagonmath.org): **priorità da verificare** oltre i risultati interni. Link: [arXiv hep-th/0610238](https://arxiv.org/pdf/hep-th/0610238), [arXiv 1106.0293](https://arxiv.org/pdf/1106.0293), [arXiv hep-lat/9908031](https://arxiv.org/pdf/hep-lat/9908031) (visti solo come risultati di ricerca).

Fonti aperte: AGENTS.md, skill del progetto, `note-flux-2026/README.md`, `cells-to-2/README.md` e `out/SUMMARY_final2.txt`, `paper-new-2026/{README.md,paper.tex}` (§§crit, AL, tube, cells), `paper-2026-v4/paper.tex` (Teor. AL, App. D, lemma e4), `osare-astra-4/README.md` §3, `osare-astra-14/{README.md,check.py}`, README dei filoni `lit-*`.

---

# tension-to-2 — String tension σ > 0 on (1.80, 2]: feasibility study (English version)

Agent Claude (Sonnet 5.5), 17 Dec 2026. Written only here; no commit, no ssh, no installation. **Unreviewed.**
Labels: **[D]** proved (given the cited statements); **[cert]** exact rational arithmetic, outward rounding; **[N]** numerical; **[S]** estimate/scenario.

## Outcome
**One route already closes with the existing certified data**, with no new computation: the **tube induction** of the new paper (`paper-new-2026/paper.tex`, Prop. `prop:ind`) with directional seed s = 3 and **L = 8**. With e(3) ≤ 0.061199 (10 cells, `cells-to-2/out/SUMMARY_final2.txt`) the conditions μL ≥ 2.562, ρ_{L/2} ≤ 0.0284, ρ_L ≤ 0.01, ρ_{2L} ≤ 0.005 hold **in all 10 cells** (worst: [1.986, 2], μ·8 ≥ 3.0878, ρ₄ ≤ 0.02342, ρ₈ ≤ 0.005679, ρ₁₆ ≤ 0.000270). Hence **σ ≥ log(1/0.026)/64 > 0.057025 on (1.80, 2]** [D given (M3), (S2)–(S4), (V1), the short-period lemma and the seed; constants **[cert]**]. This equals the paper's value on (0, 1.80] with s=4, L=8. The paper's "tension open on (1.80,2]" remark (which only considers flux) can therefore be improved: the Proposition applies with L = 8 ≥ 2s = 6.

## 1–2. Routes, hypotheses, data, cost
| Route | Hypothesis on (1.80, 2] | Status | Result |
|---|---|---|---|
| **Tube L=8, s=3** (paper-new Prop. ind) | e(3) ≤ x with x ≤ 0.0697 (bisection, L=8) | **closed** [cert] in all cells | σ > 0.057025 |
| Tube L=6, s=3 | x ≤ 0.05519 | closed in 8 of 10 cells only (fails [1.81, 1.827], 0.060279, and [1.986, 2], 0.061199); at β=2 pointwise passes with margin 8·10⁻⁵ | σ > 0.101379 where it passes |
| Tube L=10, 12 | x ≤ 0.0800 (L=10) | closed | 0.036496; 0.025344 (worse than L=8) |
| **Theorem AL** (v4, σ = Λ/32, criterion at l=4, θ=12.9·x₀, x₀ ≤ 0.069) | e(4) ≤ x₀; I derive e(4) = D(4;8,8) ≤ d(ρ₄) from the criterion with s=3 (Thm crit (i)) | **closed** if the proof in App. D depends only on e(4) ≤ x₀ ≤ 0.069 (constants D3, D4, V3–V6 are computed at x₀ = 0.069, hence uniform); limit ν from the new paper's Theorem on tori | σ ≥ Λ/32: from 0.016481 (worst, [1.986, 2], x₀ ≤ 0.045747) up to 0.0417; **weaker than the tube**. Not re-read line by line: **needs checking** |
| **Flux with Δ(4) ≤ 0.0449** (flux note) | Δ(4) ≤ 0.0449 | **not available**: needs a side-4 seed (4×4 slices < 2s = 6); the side-4 pipeline fails beyond 1.80 | — |
| Flux with seed of size n (OSA4 §3: σ ≥ s'/n², s' = log(1/0.00028)/4 > 2.04) | Δ(n) ≤ 7d(ρ_n) ≤ 0.0449 | n ≥ 10 (worst cells), n ≥ 7–8 in good cells: σ ≥ 0.0204 (n=10), 0.0319 (n=8) | **worse** than tube L=8 (0.0570) |
| SA σ⁺, Prop. 18.16(c) | unproved numerical recursion | conditional | not used |
| Others (repository search: `area-law-band*`, `vortex-bounds`, `tube-lemma`, `center-twist`, `uv-twist-bound`) | — | strands on (0, 1.80] or research programmes; none covers β > 1.80 | — |

Computation: **none new**. `ladder.py` (≈ 5 s, 1 thread) reuses the rational functions of `osare-astra-14/check.py` (sha256 in the output) and the ten cell ceilings (rounded up by `collect.py`). Output: `ladder.out`. All maps are monotone in the seed, so each bound holds on the whole cell.

## Getting more (costs) [S]
1. **σ > 0.1013 on almost all of (1.80, 2)**: split the two weak cells. [1.81, 1.827]: needs ceiling ≤ 0.0551; excess over the pointwise value 0.0507 must be ≤ 0.0044 at cost ≈ 42w² ⇒ w ≲ 0.0116, i.e. 1 new node (~45–135 core-hours, ≈ 3–4 h on 30 threads) plus k=6 centres (~0.3 core-hours). **Near β = 2 this is unreachable** with this seed: the pointwise value at 2 is 0.055111 and the L=6 threshold is 0.05519 (margin 8·10⁻⁵, cell width ≈ 0). A better seed (R > 16 or more states) would be needed: [S] cost not reliably estimable, above 100 core-hours/node.
2. **Tube exponent at L=8**: in Prop. ind p = 0.026 is fixed; the method's limit is σ ≲ 1.5μ/L ≈ 0.07 (μ = 0.386). Re-tuning the constants (p depending on μL) is a theoretical task, no computation; expected gain 0.057 → ~0.065 [S].
3. Theorem AL and flux are not needed if the tube is adopted.

## What is NOT verified
- Prop. ind and its hypotheses (M3), (S2)–(S4), (V1) at β ∈ (1.80, 2] are those used by the paper at β = 2 (node); the referee checked the 16 inequalities for s=3, L=6 and s=4, L=8, **not for s=3, L=8** (recomputed here with the functions of its `check.py`, but the Proposition's numerical conditions were not rechecked with independent code).
- The seed e(3) ≤ 0.061199 is [cert] under the certificate hypotheses; reviewed by Opus for the cells, not by a second model family for the class rows.
- No referee on this study.

## 4. Priority check (rule 9)
Searched: (i) internal literature already collected (`lit-novelty-fb-al/`, `lit-gap-3d/`, `lit-scoperte-dic16/`, `lit-stato-dic14/`, `lit-ricognizione/`); (ii) two web searches (17 Dec) on "rigorous/certified string tension area law 3D SU(2) intermediate coupling" and on hexagonmath.org; (iii) repository works: Sussman–Alpöge (`sa-3d/src/YMM2.txt`, §18), Grover, rStation, OpenAI.
Found: no certified area law for isotropic 3D SU(2) at β ∈ (1.80, 2]. Known: Osterwalder–Seiler/Seiler (small β, no numerical threshold), Cao–Nissim–Sheffield (βW < 1/4), Eriksson (witness at tiny β), non-rigorous Z(2)/monopole and semiclassical results (Borisenko–Voloshyn, Conrady, conditional Kovács–Tomboulis). **SA §18 (BH) gives the area law from the directional seed e(l) ≤ x₀ ≤ 0.069 at fixed β: the tube method and the AL chain are theirs** (σ = Λ/(2l²)); our Prop. ind is the variant with the quadratic estimate; **no priority claimed** for the mechanism. The only new content is the application with the certified seeds on (1.80, 2]. The web search was limited (two queries, no access to hexagonmath.org text): **priority to be verified** beyond the internal findings. Links: [arXiv hep-th/0610238](https://arxiv.org/pdf/hep-th/0610238), [arXiv 1106.0293](https://arxiv.org/pdf/1106.0293), [arXiv hep-lat/9908031](https://arxiv.org/pdf/hep-lat/9908031) (seen only as search results).
