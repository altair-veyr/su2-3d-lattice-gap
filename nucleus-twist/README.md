# NUC — Il nucleo (A): quale disuguaglianza sui twist basta, e che cosa esiste già
*English version below: [English version](#english-version)*

Claude Fable 5.2, 10 dic 2026. **Non rivisto.** Etichette: **[D]** dimostrato (qui o nel filone indicato); **[C]** congettura / enunciato aperto;
**[N]** numerico (double, su formule esatte dove indicato); **[S]** stima / modello; **[K]** noto in letteratura (con «abstract» = letto solo
il riassunto; «a memoria» = non riaperto; «via X» = letto nel filone X). Nessun Monte Carlo, nessun certificato nuovo.
File: `benchmarks.py` → `out_benchmarks.txt` (< 1 min, 1 thread): `.venv/bin/python nucleus-twist/benchmarks.py > nucleus-twist/out_benchmarks.txt`.

> **Errata (10 dic, dopo `lemma-P-2d/` e il referee `review-nucleus/`).** La frase di §0.3 e §3 secondo cui «da A₀ = 4 il Lemma P non vale con κ ≤ 1» è sbagliata: lì il reticolo grosso è *meno* cieco del continuo, quindi P vale a maggior ragione. In 2D il Lemma P è ora dimostrato senza soglia su A₀ (κ = 3/4, C ≤ 1,252 per x ≥ 2; vedi `lemma-P-2d/`). Il referee nota anche che κ ≈ 0,88 qui era una stima puntuale e che il budget con le soglie del §1 vale 0,045904 (basta ancora).

## 0. In breve
1. **Enunciato minimo [D].** (A)+(B) si possono sostituire con due enunciati uniformi nel passo: **Lemma U** (i pesi dei settori senza flusso
   elettrico p₀ = ¼Σ_k Z_k/Z₀ su tre tori sono ≥ 1 − 0,0037 circa) e **Lemma N** (Δ⁰ ≤ 0,004). Serve solo la **media su k**, solo i twist
   **elettrici** rispetto all'asse del telescopio, **nessun tasso** (basta una taglia ℓ₀), e non serve l'esistenza del limite continuo.
2. **Inventario.** Nessun risultato rigoroso dà U per SU(2). Esistono limiti uniformi a taglia fisica fissa solo quando il centro è
   **continuo** (U(1) centrale: meccanismo coulombiano); per centro ℤ₂ il modello di confronto (ℤ₂ di gauge) deconfina.
3. **Propagazione dal seme: nessuna monotonia esatta.** La monotonia di scala δ(2n;2β) ≤ δ(n;β) è **falsa** nei banchi di prova (2D SU(2)
   esatto: né crescente né decrescente; ℤ₂ 3D; dati 3D). Il lemma mancante esatto è il **Lemma P** (scala quasi-monotona, moltiplicativa,
   con perdita di taglia κ): vero in 2D [N esatto, κ ≈ 0,88 da A₀ = 16], aperto in 3D.
4. **Banco U(1) (nuovo, istruttivo).** Nel fotone libero 3D la parte di twist di Δ va a zero esponenzialmente in ℓ **senza gap e senza
   legge dell'area**; (A) fallisce solo per la parte neutra, Δ⁰ = 0,93 a ogni taglia. Quindi U **non** è «il confinamento»: è più debole;
   il confinamento vero di SU(2) entra nel fatto che U valga già a ℓ ≈ 8 e, soprattutto, in N.
5. **Verdetto.** U ∧ N equivale a un problema aperto noto (condensazione dei vortici in volume fisico finito, uniforme nel taglio: il punto
   dove si fermano Tomboulis e il programma di Bałaban). Passo successivo: misurare κ e C del Lemma P (coda già pronta, ≈ 820 ore-core).

## 1. L'enunciato minimo
Notazione di `center-twist/` §1: fetta S, tempo t, Z_k = Tr(Ω^kT^t), k ∈ ℤ₂²; p₀(S,t) = Ẑ[0]/Z = ¼Σ_k Z_k/Z₀ = 1 − D_S/4; 1 + R_S = 1/p₀.
Dal Teorema 1 di `center-twist/` [D, rivisto da due referee], togliendo il termine −log(1+R_S(2t)) ≤ 0:
**Δ(n;β) ≤ Δ⁰ + 8 log(1/p₀(n,n,n)) + 4 log(1/p₀(n,2n,n)) + 2 log(1/p₀(2n,2n,n))** (terzo lato = tempo). [D]
- **Lemma U(ℓ₀) [C].** Esistono ℓ₀, δ > 0, n₁ tali che per ogni n ≥ n₁ e β con 4n/β ∈ [ℓ₀, ℓ₀+δ]:
  8 log(1/p₀(n³)) + 4 log(1/p₀(n,2n,n)) + 2 log(1/p₀(2n,2n,n)) ≤ 0,0459. Basta 1 − p₀ ≤ 0,00374 sui primi due tori e ≤ 0,00047 sul terzo.
- **Lemma N(ℓ₀) [C].** Nelle stesse condizioni Δ⁰(n;β) ≤ 0,004 (gap neutro grossolano; Lemma C₀ di `center-twist/`).
- **Proposizione [D | U, N, C, seme].** U ∧ N ⇒ Δ(n;β) < 1/20 per n = ⌈ℓ₀β/4⌉ e β ≥ max(4n₁/ℓ₀, 4/δ); con (C) e il seme segue la
  conclusione della Proposizione R di `fixed-box/` §3. *Dim.* La disuguaglianza sopra dà Δ ≤ 0,0499; poi la dimostrazione di R, terzo caso. ∎
  **(B) e l'esistenza di Δ∞ non servono**: U e N sono già uniformi nel passo. In alternativa: versioni «limsup nel continuo» di U, N più (B).
- **Che cosa conta [D].** (i) Solo p₀, cioè la **media** su k di r_k = Z_k/Z₀ (k = 0 incluso): non serve l'uniformità in k; con
  δ₁₁ ≤ δ₁₀ + δ₀₁ bastano i due twist singoli (δ ≤ 0,0037 ciascuno). (ii) Solo twist **elettrici** (piani che contengono il tempo del
  telescopio); il twist magnetico (piano della fetta) non compare. Ma ogni twist elettrico, letto con il tempo lungo l'asse trasverso j, è
  magnetico: **r_k = Tr T₁^{L_j}/Tr T₀^{L_j}**, quindi δ_k piccolo ⇔ il vortice di 't Hooft nella fetta L_i×t ha energia E_m ≲ 0,0037/L_j
  (vortice quasi senza massa). (iii) Domina il piano n×n: sui tre tori compaiono i piani n×n (lunghezze trasverse n e 2n) e 2n×n.
- **Margine [D per il verso inverso; S per il modello].** Necessario: Δ ≤ 1/20 ⇒ δ_k ≤ 0,01251 su n³ (`center-twist/` Cor. 3), cioè
  1 − p₀ ≤ 0,0094: fra necessario e sufficiente c'è un fattore 2,5. Nel modello di stringa [S] (`out_benchmarks.txt` (3)): D_S supera il
  tetto 0,01497 a L√σ = 2,60 (fattore 0,80), lo rispetta da 2,65, e il margine cresce in fretta: ×7 a L√σ = 3,0 (ℓ ≈ 9), ×83 a 3,4, ×319 a
  3,6 (ℓ ≈ 10,7); a L√σ = 3,0 regge anche con σ_eff = 0,77σ. Scegliere ℓ₀ più grande costa solo linearmente nella costante del gap
  (0,306/ℓ_max). **Quindi il bersaglio è qualitativo: lim sup_{ℓ→∞} lim sup_{a→0} (1 − p₀) = 0 e lo stesso per Δ⁰, più una taglia esplicita.**

## 2. Inventario dei risultati rigorosi
| Risultato | Enunciato (ipotesi) | Uniforme nel passo a ℓ fissa? | SU(2) 3D? | Pezzo che dà / che manca |
|---|---|---|---|---|
| Tomboulis–Yaffe, CMP 100 (1985) 313 [K via `flux-vortex/`] | RP: ⟨W(C)⟩ ≤ 2(δ_k/2)^{A_C/(L_iL_t)} | sì (è un'identità di struttura) | sì | twist ⇒ area; **non** produce δ piccolo |
| Kovács–Tomboulis, PRL 85 (2000) 704; hep-lat/0108017 [K abstract] | misura MC di F_v a debole accoppiamento; maggiorante di W con «contenitori di vortici» | — (numerico) | 4D | evidenza che i vortici spessi costano 0; nessun limite su δ |
| Münster, NPB 180 (1981) 23 [K via `review-center-twist-sol/`] | sviluppo convergente: F_v ~ L_j e^{−σ̂A} | no: solo β piccolo (g²a ≳ O(1)) | sì | U sul seme (reticolo grosso), non verso il continuo |
| Borgs–Seiler, CMP 91 (1983) 329 [K abstract] | temperatura finita: confinamento sopra un accoppiamento critico; **regime senza confinamento** a debole accoppiamento per d ≥ 3 | — | sì (d ≥ 3) | controllo negativo: con N_t fisso e β → ∞ U è falso; ℓ₀ deve essere grande in tutte le direzioni |
| Göpfert–Mack, CMP 82 (1982) 545 [K abstract]; Tomar, arXiv:2611.38488 (preprint del 28 nov 2026, non verificato) [K abstract] | U(1) 3D, Villain (risp. Wilson): σ(β) > 0 a ogni β | **no**: σ/g⁴ → 0 esponenzialmente a ℓ fissa [a memoria] | no (abeliano) | confinamento a passo fisso; nulla a taglia fisica fissa |
| Chatterjee, arXiv:2602.00436 [K abstract] (Fröhlich + Glimm–Jaffe) | G ⊇ U(1) centrale, 3D, Wilson: \|⟨W⟩\| ≤ n·exp(−cT log(R+1)/(1+nβ)) | **sì** di fatto: con R, T ∝ β l'esponente è ≳ cℓ·log β [S, dall'enunciato dell'abstract] | **no**: SU(2) ha centro ℤ₂ | l'unico limite noto uniforme a ℓ fissa; è coulombiano e chiede centro continuo |
| Mack–Petkova 1979 [K a memoria] | W_{SU(2)} maggiorato dal modello ℤ₂ | no (ℤ₂ 3D deconfina a β grande) | sì | confronto col centro: utile solo a β piccolo |
| Chatterjee, CMP 2021, arXiv:2006.16229 [K abstract] | centro non banale + decadimento esponenziale con ogni condizione al bordo ⇒ area | — | sì | verso opposto (gap ⇒ area) |
| Tomboulis 0707.2179, Ito–Seiler, Kanazawa [K via `tomboulis/`] | decimazioni: rivendica U a ogni β | sarebbe uniforme | sì | lacuna (5.14)/(5.23) aperta dal 2007 |
| Bałaban, CMP 1985 (3D) [K a memoria] | stabilità UV di log Z in volume fisico fisso | sì, ma con errore O(volume) | sì | non controlla rapporti con precisione 10⁻³; twist non trattati |
| Sussman–Alpöge [K via `sa-3d/`] | schema della box inequality | — | sì | la riduzione, non il numero |

Ricerca 2015–2026 (tre interrogazioni, non esaustiva): **nessun maggiorante di 1 − Z_k/Z₀ a taglia fisica fissa per centro discreto** [K, nei limiti della ricerca].

## 3. Propagazione dal seme
Sia δ_n(ℓ) il twist singolo su n³ a β = 4n/ℓ. Seme: n = 4, ℓ ∈ [8,9; 10,7], δ ≈ 3·10⁻⁷…3·10⁻⁶ all'ordine dominante [S] (≈ 10⁻³ del tetto).
- **A β fisso** tutto si propaga (raddoppio trasverso, catena del paper) [D, `vortex-bounds/`]; il problema è solo il trasporto in β.
- **Lemma M** (δ non decrescente in β a toro fisso) [C, `lemma-M/`] va nel verso sbagliato: dà δ_n(ℓ) non crescente in ℓ a n fisso (utile per
  la finestra [ℓ₀, ℓ₀+δ]), non un maggiorante a β più grande. Convessità di log Z: perde un fattore estensivo [D].
- **Monotonia di scala (S): δ_{2n}(ℓ) ≤ δ_n(ℓ). Confutata.** (a) SU(2) 2D, formula esatta [N]: ad area fisica x = A/β fissa, δ non è monotono
  in A in nessun verso (su 273 casi cresce in 152, cala in 121); per A ≥ 16 cresce sempre verso il continuo, con scarto relativo ∝ x²/A.
  (b) ℤ₂ 3D: δ → 1 lungo K ∝ n (linea di vortice di costo 2K per placchetta, Peierls) [K a memoria]; esatto su 3³: δ = 0,0016 (K = 0,4) →
  0,857 (K = 0,8) [N, `center-twist/out_z2_twist_check.txt`]. (c) SU(2) 3D: la soglia ℓ_c(n) sale con n (5,93 a n = 4; 6,32 a 6; 6,94 a 12; ≈ 7,5–8 in scala fisica) [N, `fixed-box/` §4]:
  **il reticolo grosso è più confinante del continuo; il seme è ottimista.** (d) U(1) gaussiano: uguaglianza esatta (invarianza di scala) [D sul modello].
- **Nessun trasporto «strutturale» [D | K].** Positività di riflessione, simmetria del centro, positività del trasferimento e identità dei
  twist valgono tali e quali per ℤ₂ di gauge in 3D, dove U è falso. Ogni dimostrazione di U deve usare (i) il gruppo continuo non abeliano,
  (ii) ℓ₀ grande in tutte le direzioni (Borgs–Seiler), (iii) d = 3 o 4.
- **Il lemma mancante esatto — Lemma P (scala quasi-monotona) [C].** Esistono κ ∈ (0,1], C < ∞, n₀: per ogni j ≥ 0 e ℓ in una finestra,
  **1 − p₀ su (2^jn₀ a taglia ℓ) ≤ C·[1 − p₀ su (n₀ a taglia κℓ)]**, per i tre tori. Con un twist certificato sul reticolo n₀ (per n₀ = 4 la
  catena del seme maggiora già δ(4³)) P ⇒ U con ℓ₀ = ℓ_seme/κ. *Banco 2D [N esatto]:* P vale con C = 1 e κ = 0,88–0,94 da A₀ = 16,
  0,94–0,98 da A₀ = 64; da A₀ = 4 **non** vale con κ ≤ 1 per x ≥ 4 (a β < 1 il reticolo ha legge di potenza x^{−A}, non esponenziale):
  il punto di partenza deve già essere «in scala». *3D [S]:* κ ≈ ℓ_c(4)/ℓ_c(∞) ≈ 0,75–0,8; C·δ_seme lascia un fattore ≈ 10³ di margine.
  P si spezza in **P_UV** (da g²a ≲ 0,3 al continuo: tipo Bałaban, ma per rapporti con twist e in forma moltiplicativa, cfr. T_tw di
  `center-twist/` §4) e **P_medio** (tre–quattro raddoppi da n = 4 a n ≈ 32, senza parametro piccolo: è la finestra (C)).
- **Banco U(1) 3D gaussiano [D sul modello, N i numeri].** Flussi e ∈ ℤ² con energia (g²/2)(e_x²L_x/L_y + e_y²L_y/L_x); twist π sul cubo:
  δ = 7,1·10⁻² (ℓ = 8), 1,3·10⁻³ (16), 1,2·10⁻⁶ (30); parte di flusso di Δ: 1,6; 0,156; 4,4·10⁻³ (sotto 0,046 da ℓ ≈ 21). Parte neutra
  (fotone senza massa): d⁰ = 0,0161; 0,197; 0,472 sulle tre fette, **Δ⁰ = 0,93 a ogni ℓ**. Quindi: U vale (per potenziale logaritmico, senza
  legge dell'area), N no. Con i monopoli (Villain vero) il gap è ~ e^{−cβ} e N vale solo per n ≫ e^{cβ}, non a ℓ fissa [S].

## 4. Verdetto
- **In mano oggi:** la riduzione a U ∧ N senza (B) e il verso inverso [D]; U a β fisso sul seme [cert, paper] e nella regione di sviluppo
  convergente [K]; U e P in 2D [N su formula esatta; dimostrazione non scritta]; l'esclusione delle vie strutturali [D | K] e della
  monotonia di scala esatta [N].
- **Equivalente a problemi aperti noti [C]:** U (energia libera del vortice → 0 in volume fisico finito, uniformemente nel taglio) è il
  criterio di 't Hooft nella forma più debole; nessuno strumento rigoroso lo dà per centro discreto. P_UV è un pezzo non scritto del
  programma di Bałaban; P_medio e N stanno nel crossover (stessa natura della lacuna di Tomboulis). **Onestamente: il nucleo non è più
  facile del problema del gap in volume finito; è solo scritto nella forma più debole e misurabile che conosciamo.**
- **Passo successivo [S].** (1) Lanciare la produzione `center-twist/` §5 (≈ 820 ore-core, 34 h sul workstation): misura δ_n(ℓ) per n = 4, 6 e
  dà κ e C del Lemma P [N]; decide se le correzioni di reticolo sono solo uno spostamento di taglia. (2) Dimostrare P in 2D con
  disuguaglianze di Bessel (una sessione; valore: modello della forma moltiplicativa, sottoponibile a referee). (3) Lettura mirata di
  Bałaban 3D per capire se le stime locali reggono con condizioni al bordo twistate (un referee GPT, un giorno): è il primo mattone di P_UV.

**Non verificato:** le fonti marcate «abstract»/«a memoria» (in particolare enunciato e normalizzazione di Chatterjee 2602.00436 e il preprint
Tomar); la stima perturbativa/di Peierls per ℤ₂ lungo K ∝ n; i numeri [S] del seme (ordine dominante) e di κ in 3D; nessun referee.
Fonti aperte: [2006.16229](https://arxiv.org/abs/2006.16229), [2602.00436](https://arxiv.org/abs/2602.00436),
[2611.38488](https://arxiv.org/abs/2611.38488), [hep-lat/0002004](https://arxiv.org/abs/hep-lat/0002004) (pagine dei riassunti);
Borgs–Seiler e Göpfert–Mack solo dai risultati di ricerca (Project Euclid non leggibile).

---

## English version

# NUC — The core (A): which twist inequality suffices, and what already exists

Claude Fable 5.2, 10 Dec 2026. **Not reviewed.** Labels: **[D]** proved (here or in the thread named); **[C]** conjecture / open statement;
**[N]** numerical (double, on exact formulas where stated); **[S]** estimate / model; **[K]** known in the literature («abstract» = only the
abstract read; «from memory» = not reopened; «via X» = read in thread X). No Monte Carlo, no new certificate.
Files: `benchmarks.py` → `out_benchmarks.txt` (< 1 min, 1 thread): `.venv/bin/python nucleus-twist/benchmarks.py > nucleus-twist/out_benchmarks.txt`.

> **Errata (10 Dec, after `lemma-P-2d/` and the referee `review-nucleus/`).** The sentence in §0.3 and §3 that "from A₀ = 4 Lemma P fails with κ ≤ 1" is wrong: there the coarse lattice is *less* blind than the continuum, so P holds a fortiori. In 2D Lemma P is now proved with no threshold on A₀ (κ = 3/4, C ≤ 1.252 for x ≥ 2; see `lemma-P-2d/`). The referee also notes that κ ≈ 0.88 here was a point estimate and that the budget with the thresholds of §1 is 0.045904 (still enough).

## 0. In brief
1. **Minimal statement [D].** (A)+(B) can be replaced by two statements uniform in the spacing: **Lemma U** (the weights of the sectors with
   no electric flux, p₀ = ¼Σ_k Z_k/Z₀, on three tori are ≥ about 1 − 0.0037) and **Lemma N** (Δ⁰ ≤ 0.004). Only the **average over k** is
   needed, only the twists that are **electric** with respect to the telescope axis, **no rate** (one size ℓ₀ suffices), and the existence
   of the continuum limit is not needed.
2. **Inventory.** No rigorous result gives U for SU(2). Bounds uniform at fixed physical size exist only when the centre is **continuous**
   (central U(1): Coulomb mechanism); for centre ℤ₂ the comparison model (ℤ₂ gauge theory) deconfines.
3. **Propagation from the seed: no exact monotonicity.** Scaling monotonicity δ(2n;2β) ≤ δ(n;β) is **false** on the test benches (exact 2D
   SU(2): neither increasing nor decreasing; 3D ℤ₂; 3D data). The exact missing lemma is **Lemma P** (quasi-monotone, multiplicative scaling
   with a size loss κ): true in 2D [N exact, κ ≈ 0.88 from A₀ = 16], open in 3D.
4. **U(1) bench (new, instructive).** For the free 3D photon the twist part of Δ goes to zero exponentially in ℓ **with no gap and no area
   law**; (A) fails only through the neutral part, Δ⁰ = 0.93 at every size. So U is **not** "confinement": it is weaker; the true
   confinement of SU(2) enters in U holding already at ℓ ≈ 8 and, above all, in N.
5. **Verdict.** U ∧ N is equivalent to a known open problem (vortex condensation in a finite physical volume, uniformly in the cutoff: the
   point where Tomboulis and Bałaban's programme stop). Next step: measure κ and C of Lemma P (queue already prepared, ≈ 820 core-hours).

## 1. The minimal statement
Notation of `center-twist/` §1: slice S, time t, Z_k = Tr(Ω^kT^t), k ∈ ℤ₂²; p₀(S,t) = Ẑ[0]/Z = ¼Σ_k Z_k/Z₀ = 1 − D_S/4; 1 + R_S = 1/p₀.
From Theorem 1 of `center-twist/` [D, reviewed by two referees], dropping the term −log(1+R_S(2t)) ≤ 0:
**Δ(n;β) ≤ Δ⁰ + 8 log(1/p₀(n,n,n)) + 4 log(1/p₀(n,2n,n)) + 2 log(1/p₀(2n,2n,n))** (third side = time). [D]
- **Lemma U(ℓ₀) [C].** There are ℓ₀, δ > 0, n₁ such that for every n ≥ n₁ and β with 4n/β ∈ [ℓ₀, ℓ₀+δ]:
  8 log(1/p₀(n³)) + 4 log(1/p₀(n,2n,n)) + 2 log(1/p₀(2n,2n,n)) ≤ 0.0459. It suffices that 1 − p₀ ≤ 0.00374 on the first two tori and ≤ 0.00047 on the third.
- **Lemma N(ℓ₀) [C].** Under the same conditions Δ⁰(n;β) ≤ 0.004 (a coarse neutral gap; Lemma C₀ of `center-twist/`).
- **Proposition [D | U, N, C, seed].** U ∧ N ⇒ Δ(n;β) < 1/20 for n = ⌈ℓ₀β/4⌉ and β ≥ max(4n₁/ℓ₀, 4/δ); with (C) and the seed the
  conclusion of Proposition R of `fixed-box/` §3 follows. *Proof.* The inequality above gives Δ ≤ 0.0499; then the proof of R, third case. ∎
  **(B) and the existence of Δ∞ are not needed**: U and N are already uniform in the spacing. Alternatively: "limsup in the continuum" versions of U, N plus (B).
- **What matters [D].** (i) Only p₀, i.e. the **average** over k of r_k = Z_k/Z₀ (k = 0 included): uniformity in k is not needed; with
  δ₁₁ ≤ δ₁₀ + δ₀₁ the two single twists suffice (δ ≤ 0.0037 each). (ii) Only **electric** twists (planes containing the telescope time);
  the magnetic twist (plane of the slice) does not appear. But each electric twist, read with time along the transverse axis j, is
  magnetic: **r_k = Tr T₁^{L_j}/Tr T₀^{L_j}**, so δ_k small ⇔ the 't Hooft vortex in the slice L_i×t has energy E_m ≲ 0.0037/L_j
  (a nearly massless vortex). (iii) The n×n plane dominates: on the three tori the planes n×n (transverse lengths n and 2n) and 2n×n occur.
- **Margin [D for the converse; S for the model].** Necessary: Δ ≤ 1/20 ⇒ δ_k ≤ 0.01251 on n³ (`center-twist/` Cor. 3), i.e.
  1 − p₀ ≤ 0.0094: a factor 2.5 between necessary and sufficient. In the string model [S] (`out_benchmarks.txt` (3)): D_S exceeds the
  ceiling 0.01497 at L√σ = 2.60 (factor 0.80), meets it from 2.65, and the margin grows fast: ×7 at L√σ = 3.0 (ℓ ≈ 9), ×83 at 3.4, ×319 at
  3.6 (ℓ ≈ 10.7); at L√σ = 3.0 it holds even with σ_eff = 0.77σ. A larger ℓ₀ costs only linearly in the gap constant
  (0.306/ℓ_max). **So the target is qualitative: lim sup_{ℓ→∞} lim sup_{a→0} (1 − p₀) = 0 and the same for Δ⁰, plus one explicit size.**

## 2. Inventory of rigorous results
| Result | Statement (hypotheses) | Uniform in the spacing at fixed ℓ? | 3D SU(2)? | Piece it gives / what is missing |
|---|---|---|---|---|
| Tomboulis–Yaffe, CMP 100 (1985) 313 [K via `flux-vortex/`] | RP: ⟨W(C)⟩ ≤ 2(δ_k/2)^{A_C/(L_iL_t)} | yes (a structural inequality) | yes | twist ⇒ area; does **not** produce small δ |
| Kovács–Tomboulis, PRL 85 (2000) 704; hep-lat/0108017 [K abstract] | MC measurement of F_v at weak coupling; bound on W with "vortex containers" | — (numerical) | 4D | evidence that thick vortices cost 0; no bound on δ |
| Münster, NPB 180 (1981) 23 [K via `review-center-twist-sol/`] | convergent expansion: F_v ~ L_j e^{−σ̂A} | no: small β only (g²a ≳ O(1)) | yes | U on the seed (coarse lattice), not towards the continuum |
| Borgs–Seiler, CMP 91 (1983) 329 [K abstract] | finite temperature: confinement above a critical coupling; a **regime without confinement** at weak coupling for d ≥ 3 | — | yes (d ≥ 3) | negative control: at fixed N_t and β → ∞ U is false; ℓ₀ must be large in all directions |
| Göpfert–Mack, CMP 82 (1982) 545 [K abstract]; Tomar, arXiv:2611.38488 (preprint of 28 Nov 2026, unverified) [K abstract] | 3D U(1), Villain (resp. Wilson): σ(β) > 0 at every β | **no**: σ/g⁴ → 0 exponentially at fixed ℓ [from memory] | no (abelian) | confinement at fixed spacing; nothing at fixed physical size |
| Chatterjee, arXiv:2602.00436 [K abstract] (Fröhlich + Glimm–Jaffe) | G ⊇ central U(1), 3D, Wilson: \|⟨W⟩\| ≤ n·exp(−cT log(R+1)/(1+nβ)) | **yes** in effect: with R, T ∝ β the exponent is ≳ cℓ·log β [S, from the abstract's statement] | **no**: SU(2) has centre ℤ₂ | the only known bound uniform at fixed ℓ; it is Coulombic and needs a continuous centre |
| Mack–Petkova 1979 [K from memory] | W_{SU(2)} bounded by the ℤ₂ model | no (3D ℤ₂ deconfines at large β) | yes | comparison with the centre: useful only at small β |
| Chatterjee, CMP 2021, arXiv:2006.16229 [K abstract] | non-trivial centre + exponential decay under every boundary condition ⇒ area | — | yes | opposite direction (gap ⇒ area) |
| Tomboulis 0707.2179, Ito–Seiler, Kanazawa [K via `tomboulis/`] | decimations: claims U at every β | would be uniform | yes | gap (5.14)/(5.23) open since 2007 |
| Bałaban, CMP 1985 (3D) [K from memory] | UV stability of log Z in a fixed physical volume | yes, but with error O(volume) | yes | does not control ratios to precision 10⁻³; twists not treated |
| Sussman–Alpöge [K via `sa-3d/`] | box-inequality scheme | — | yes | the reduction, not the number |

Search 2015–2026 (three queries, not exhaustive): **no upper bound on 1 − Z_k/Z₀ at fixed physical size for a discrete centre** [K, within the limits of the search].

## 3. Propagation from the seed
Let δ_n(ℓ) be the single twist on n³ at β = 4n/ℓ. Seed: n = 4, ℓ ∈ [8.9, 10.7], δ ≈ 3·10⁻⁷…3·10⁻⁶ at leading order [S] (≈ 10⁻³ of the ceiling).
- **At fixed β** everything propagates (transverse doubling, the chain of the paper) [D, `vortex-bounds/`]; the only problem is transport in β.
- **Lemma M** (δ non-decreasing in β on a fixed torus) [C, `lemma-M/`] points the wrong way: it gives δ_n(ℓ) non-increasing in ℓ at fixed n
  (useful for the window [ℓ₀, ℓ₀+δ]), not an upper bound at larger β. Convexity of log Z: loses an extensive factor [D].
- **Scaling monotonicity (S): δ_{2n}(ℓ) ≤ δ_n(ℓ). Refuted.** (a) 2D SU(2), exact formula [N]: at fixed physical area x = A/β, δ is not
  monotone in A in either direction (of 273 cases it increases in 152, decreases in 121); for A ≥ 16 it always increases towards the
  continuum, with relative deviation ∝ x²/A. (b) 3D ℤ₂: δ → 1 along K ∝ n (vortex line costing 2K per plaquette, Peierls) [K from memory];
  exact on 3³: δ = 0.0016 (K = 0.4) → 0.857 (K = 0.8) [N, `center-twist/out_z2_twist_check.txt`]. (c) 3D SU(2): the threshold ℓ_c(n) rises
  with n (5.93 at n = 4; 6.32 at 6; 6.94 at 12; ≈ 7.5–8 in physical scale) [N, `fixed-box/` §4]: **the coarse lattice confines more than the continuum; the seed is optimistic.**
  (d) Gaussian U(1): exact equality (scale invariance) [D on the model].
- **No "structural" transport [D | K].** Reflection positivity, centre symmetry, positivity of the transfer matrix and the twist identity
  hold verbatim for 3D ℤ₂ gauge theory, where U is false. Any proof of U must use (i) the continuous non-abelian group, (ii) ℓ₀ large in
  all directions (Borgs–Seiler), (iii) d = 3 or 4.
- **The exact missing lemma — Lemma P (quasi-monotone scaling) [C].** There are κ ∈ (0,1], C < ∞, n₀: for every j ≥ 0 and ℓ in a window,
  **1 − p₀ on (2^jn₀ at size ℓ) ≤ C·[1 − p₀ on (n₀ at size κℓ)]**, for the three tori. With a certified twist on the lattice n₀ (for n₀ = 4
  the seed chain already bounds δ(4³)) P ⇒ U with ℓ₀ = ℓ_seed/κ. *2D bench [N exact]:* P holds with C = 1 and κ = 0.88–0.94 from A₀ = 16,
  0.94–0.98 from A₀ = 64; from A₀ = 4 it does **not** hold with κ ≤ 1 for x ≥ 4 (at β < 1 the lattice has a power law x^{−A}, not an
  exponential): the starting point must already be "in the scaling regime". *3D [S]:* κ ≈ ℓ_c(4)/ℓ_c(∞) ≈ 0.75–0.8; C·δ_seed leaves a
  margin of a factor ≈ 10³. P splits into **P_UV** (from g²a ≲ 0.3 to the continuum: Bałaban type, but for twist ratios and in
  multiplicative form, cf. T_tw of `center-twist/` §4) and **P_mid** (three–four doublings from n = 4 to n ≈ 32, no small parameter: this is window (C)).
- **Gaussian 3D U(1) bench [D on the model, N for the numbers].** Fluxes e ∈ ℤ² with energy (g²/2)(e_x²L_x/L_y + e_y²L_y/L_x); π twist on
  the cube: δ = 7.1·10⁻² (ℓ = 8), 1.3·10⁻³ (16), 1.2·10⁻⁶ (30); flux part of Δ: 1.6; 0.156; 4.4·10⁻³ (below 0.046 from ℓ ≈ 21). Neutral part
  (massless photon): d⁰ = 0.0161; 0.197; 0.472 on the three slices, **Δ⁰ = 0.93 at every ℓ**. Hence: U holds (from a logarithmic potential,
  with no area law), N does not. With monopoles (true Villain) the gap is ~ e^{−cβ} and N holds only for n ≫ e^{cβ}, not at fixed ℓ [S].

## 4. Verdict
- **In hand today:** the reduction to U ∧ N without (B) and the converse [D]; U at fixed β on the seed [cert, paper] and in the region of
  convergent expansion [K]; U and P in 2D [N on an exact formula; proof not written]; the exclusion of structural routes [D | K] and of
  exact scaling monotonicity [N].
- **Equivalent to known open problems [C]:** U (vortex free energy → 0 in a finite physical volume, uniformly in the cutoff) is
  't Hooft's criterion in its weakest form; no rigorous tool gives it for a discrete centre. P_UV is an unwritten piece of Bałaban's
  programme; P_mid and N live in the crossover (same nature as Tomboulis's gap). **Honestly: the core is not easier than the gap problem
  in finite volume; it is only written in the weakest and most measurable form we know.**
- **Next step [S].** (1) Launch the `center-twist/` §5 production (≈ 820 core-hours, 34 h on the workstation): it measures δ_n(ℓ) for n = 4, 6
  and gives κ and C of Lemma P [N]; it decides whether lattice corrections are only a shift of size. (2) Prove P in 2D with Bessel
  inequalities (one session; value: a model of the multiplicative form, refereeable). (3) Targeted reading of Bałaban 3D to see whether
  the local estimates survive twisted boundary conditions (one GPT referee, one day): the first brick of P_UV.

**Not verified:** the sources marked «abstract»/«from memory» (in particular the statement and normalisation of Chatterjee 2602.00436 and the
Tomar preprint); the perturbative/Peierls estimate for ℤ₂ along K ∝ n; the [S] numbers for the seed (leading order) and for κ in 3D; no referee.
Sources opened: [2006.16229](https://arxiv.org/abs/2006.16229), [2602.00436](https://arxiv.org/abs/2602.00436),
[2611.38488](https://arxiv.org/abs/2611.38488), [hep-lat/0002004](https://arxiv.org/abs/hep-lat/0002004) (abstract pages);
Borgs–Seiler and Göpfert–Mack only from search results (Project Euclid not readable).
