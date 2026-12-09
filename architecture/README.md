# ARC — Architettura a tre piani: le interfacce (ARC — Three-floor architecture: the interfaces)
*English version below: [English version](#english-version)*

Agente: Claude Opus 5.5, 4 dic 2026, sera, su `prompts/ARC-architettura-opus.md`. **Stato: non rivisto** (un solo agente,
nessun referee). Scritto solo in `architecture/`; nessun commit, nessuna installazione; calcoli sul portatile
(`OMP_NUM_THREADS=2`, `nice -n 10`, < 0,1 GB, pochi secondi); workstation non usata.

**Etichette.** **[D]** dimostrato qui (prova scritta in questo file); **[D-eredit.]** dimostrato altrove (fonte e stato
di review indicati); **[D | ip]** dimostrato date le ipotesi elencate; **[cert]** certificato con ipotesi (ereditato);
**[N]** numerico in virgola mobile o Monte Carlo; **[stima]** argomento di scala; **[C]** congettura o ipotesi aperta;
**[a memoria]** letteratura non riaperta; **[via X]** letto nel filone X. Nessuna fonte esterna aperta in questa sessione.

**Letti (sola lettura):** `AGENTS.md`, `CLAUDE.md`, `nucleo/README.md`, `many-scale/README.md` (italiano),
`review-many-scale/README.md` (italiano), `two-scale/README.md` (italiano), `z2-backgrounds/README.md` (italiano),
`gap-bootstrap/README.md` (esito, §0), `review-gap-bootstrap/README.md` (§§1–4), `endpoint-lemma/README.md` (italiano),
`uv-bridge/README.md` (italiano), `continuum/README.md` (esito, §1), `crossover-rg/README.md` e `rg-trajectories/README.md`
(italiano), `tomboulis/README.md` (§§0–3), `mk-test/README.md` (§§0–1), `paper-ff/paper.tex` (§§1–3, 6: Lemma «Ordinary
seed», Teorema FF, Prop. di induzione), `band-grid-2/README.md` (§0), `sa-3d/summary.md`, `sa-3d/interface.md`,
`lit-continuum/README.md` (sintesi, §1.1), `hamiltonian/README.md` (inizio), i prompt `MID`, `LF`, `IRW`, `HAM`.
`lit-2026/` è vuota e `middle-floor/` non esiste ancora al momento della consegna.

## Esito in breve

1. **Il teorema di assemblaggio si scrive con una sola quantità d'interfaccia: il difetto Δ** (§1). Δ è un rapporto di
   funzioni di partizione su tori, quindi è **esattamente invariante** sotto ogni rinormalizzazione che conserva Z
   (Lemma Z [D]); il volume infinito è già risolto dal Lemma «Ordinary seed» di `paper-ff/` [D-eredit., rivisto]: a β
   fissato **basta un solo** Δ_W(n;β) ≤ ε₀ per avere un gap uniforme nel volume. L'enunciato che i tre piani devono
   produrre è dunque una **disuguaglianza di scatola a taglia fisica fissa** (BI_Λ): per ogni β > 1,80 esiste n(β) con
   4n(β)/β ≤ Λ_M e Δ_W(n(β);β) ≤ ε₀. **Teorema 1 [D | SEME, BI_Λ]:** per ogni β ≥ 1,5 e ogni fetta quadrata M ≥ n(β),
   **m_M(β) > c(ε₀)/n(β), cioè m/g² > min{0,0336; c(ε₀)/Λ_M}** con c(0,031) = 0,6120, c(0,0081534) = 1,4283 (per
   Λ_M = 10 ed ε₀ = 0,031: c/Λ_M = 0,0612, quindi m/g² > 0,0336, limitato dalla banda; valore vero ≈ 1,586 [N]). È la forma di progetto della *box inequality* di
   Sussman–Alpöge (`sa-3d/`): il merito dell'architettura non è l'assemblaggio, che è elementare, ma la scomposizione di
   (BI_Λ) in due contratti.
2. **Contratti (§1.3).** **(UV_{β\*})** consegna, per ogni β > β\* = 4/u_UV, l'appartenenza delle marginali esatte dopo
   K(β) passi «fattore 2» a una classe 𝒞(u), u = g²·(passo grossolano) ∈ [u_UV, 2u_UV), **solo su tori cubici di lato
   fisico ≤ 2Λ_M**: niente gap, niente volume infinito. **(MEDIO_{β\*})** consegna Δ ≤ ε₀ per *ogni* teoria di 𝒞(u) su un
   toro di lato fisico ≤ Λ_M, **e** per Wilson stesso a ogni β ∈ (1,80; β\*] (dove non c'è nessun passo UV: β\* = 13,3 se
   u_UV = 0,3). **(SEME)** è la banda certificata [1,50; 1,80] [cert]. Teorema 2 [D | UV, MEDIO]: (UV) ∧ (MEDIO) ⇒ (BI_Λ).
   **La scala supercritica e il Teorema A non entrano**: i loro ponti sono infrarossi (lato ~β^{13,5}, `uv-bridge/`) e non
   si incollano a piani di taglia fisica fissa; sono sostituiti dal lemma ordinario a β fisso.
3. **L'intorno di Wilson (§2).** [N, modello 2D esatto, `rt2d.py`] Lungo la catena la teoria bloccata converge alla
   **traiettoria rinormalizzata (RT)**, non a Wilson: la distanza dalla RT cala di **×16 per passo**, quella dalla famiglia
   di Wilson tende a un limite **positivo** d(RT,W): ≈ 1,45·t in norma di piccolo campo (0,073 a t = 0,05; 0,31 a t = 0,25),
   ≈ 0,30/t in norma sup (relativa 0,20–0,27). È la spiegazione strutturale dello «scarto O(1)» di `crossover-rg/` e
   `rg-trajectories/` (relativo 0,27–0,41, ∝ β in assoluto) [stima]. Quindi: la classe va **centrata su un'azione vicina
   alla RT** (nucleo del calore per la parte di placchetta), misurata in **norma di piccolo campo**, con i campi grandi
   **in media**. **Compatibilità con certificati locali: no, con gli strumenti attuali.** Per resti non compatibili con la
   matrice di trasferimento vale solo la tolleranza grezza (Lemma T [D]): 7,3·10⁻⁶ per sito a n = 4, contro ≥ 0,6 misurati
   al seme [N]: **mancano ≥ 4,9 ordini di grandezza**. Il seme esistente (solo Wilson, metodo a matrice di trasferimento a
   primi vicini) **non è riusabile come piano finale** della catena per β > 1,80.
4. **A contro B (§3).** **B\*** (catena discendente con interfaccia Δ; è la forma corretta della variante B) ha le
   interfacce più semplici (uno scalare esatto), il minor numero di ipotesi (due contratti [C] più parti già dimostrate),
   lavora ovunque in volume finito e tratta i campi grandi solo in media (per le energie libere la rarità **basta**: Lemma T
   [D], a differenza della Poincaré, dove il controesempio di `review-many-scale/` §3 lo esclude). Il suo punto debole è la
   **fragilità** di Δ (tolleranza 10⁻⁵–10⁻⁶ per sito). **A** (Poincaré multiscala, MS-min) ha costanti **robuste**
   (fattori moltiplicativi alla Holley–Stroock) ma ≥ 7 ipotesi, una senza forma rigorosa (MS2′), una uniforme nel volume
   all'ultima scala (MS1), e un raccordo euclideo/hamiltoniano che non usa il seme. **B letterale** (gradini della scala
   esistente con variabili bloccate) eredita i ponti infrarossi: da scartare. **Raccomandazione:** interfaccia B\*, con il
   piano medio libero di usare internamente strumenti di tipo A *in volume finito* tramite il Lemma C [D] (gap della fetta +
   traccia a metà tempo ⇒ Δ).
5. **Dove può rompersi (§4)**, in ordine di rischio: (R1) Δ ≤ ε₀ per la classe nella fascia senza parametro piccolo (è il
   crossover, = BI di Sussman–Alpöge); (R2) un metodo di certificato per azioni efficaci non a primi vicini; (R3) un piano UV
   con costanti esplicite, passi fattore 2 e nucleo che conserva Z fino a u_UV ≈ 0,3–0,7 (oggi solo qualitativo: Bałaban
   [a memoria], Sussman–Alpöge con L > 2,13·10¹⁹ [via `sa-3d/`]); (R4) la scelta del centro della classe; (R5) Wilson a
   β ∈ (1,80; β\*]; poi campi grandi, tori, celle; rischio basso per seme, raddoppio, lemma ordinario.
6. **Il continuo (§5).** Se (UV) e (MEDIO) valessero, si avrebbe **direttamente la conclusione dei Teoremi C1–C3**
   (β·a·m ≥ costante, gap fisico uniforme sul reticolo) **senza** ipotesi su γ né S1-phys; S1-phys come enunciato sui ponti
   non segue né serve più. Per il gap nel continuo servono in più la **compattezza UV** (la stessa fonte di Bałaban/SA del
   piano UV, ma in forma più forte) e un lemma standard di passaggio al limite [a memoria]; esistenza unica e non banalità
   restano fuori.
7. **Da riconciliare con `middle-floor/` (§6)**: il piano medio non può atterrare «su Wilson dentro la banda del seme»
   (distanza O(1), mancano ~5 ordini); va certificato un **seme per la famiglia di riferimento** (per esempio azione del nucleo
   del calore, coefficienti di carattere positivi ⇒ stessi strumenti a matrice di trasferimento) più il bilancio di
   tolleranza; il piano medio deve coprire anche Wilson su (1,80; β\*]; le richieste sul nucleo di blocco (K1–K4) e la
   definizione di 𝒞(u) sono fissate qui.

## 0. Convenzioni

β = 4/(g²a) (Wilson SU(2) 3D, Haar normalizzata, peso e^{(β/2)tr U_p}). Passo «fattore 2» j: passo reticolare 2ʲa,
**u_j := g²·2ʲa = 4·2ʲ/β = 4/β_eff** (è il g²ℓ di `many-scale/`; il λ di `crossover-rg/` è n₀·u con n₀ = 4, lato fisico del toro grossolano 4³). Tori cubici periodici
(n,n,n); **Δ_θ(n) := 8 log Z_θ(n,n,n) − log Z_θ(2n,2n,2n)** per una teoria θ (`paper-ff/` (1)); per Wilson Δ_W(n;β).
m_M(β) = log(λ₀/λ₁) della matrice di trasferimento fisica completa (quattro settori elettrici) su fette quadrate M×M.
Soglie: δ_s = −log(97/98) ≤ 0,0102566, 0,031, 0,050. **Costante ordinaria** c(ε₀) [D-eredit., `paper-ff/` Lemma «Ordinary
seed», rivisto]: se Δ_W(n;β) ≤ ε₀ allora m_M(β) > c(ε₀)/n per ogni M ≥ n, con c(ε₀) = ln(1/(Cε₀)) (C = 147/5) se ε₀ ≤ δ_s,
½ln(500/147) se ε₀ ≤ 0,031, ¼ln(500/147) se ε₀ ≤ 0,050. Lato fisico di un toro di n siti a passo a′: Λ := g²·n·a′.
Nome dei piani: **β\* := 4/u_UV** è il β efficace all'interfaccia UV/medio.

## 1. Il teorema di assemblaggio (punto 1)

### 1.1 Invarianza di Δ [D]
**Nucleo di blocco (requisiti K1–K4).** Una famiglia 𝒦 = {P_Λ} di nuclei di probabilità P_Λ(U, dV) dalle configurazioni del
toro fine Λ (lati pari) a quelle del toro grossolano Λ/2, con (K1) normalizzazione ∫P_Λ(U,dV) = 1 (anche deterministici);
(K2) covarianza di gauge, per traslazioni di passo 2 e per il gruppo cubico; (K3) località (ogni link grossolano dipende da
link fini a distanza ≤ R da esso) e stessa definizione su tutti i tori; (K4, solo se si usano i difetti FF proiettati)
covarianza per i twist del centro. La marginale K-volte su Λ/2^K è μ^{(K)}_Λ := (P^{(K)})_#μ_Λ, con massa totale
Z^{(K)}_Λ := Z_Λ (non normalizzando).
**Lemma Z [D].** Per ogni K e ogni n: **Δ_W(2^K n; β) = 8 log Z^{(K)}(n,n,n) − log Z^{(K)}(2n,2n,2n)**, cioè Δ calcolato
nella teoria grossolana (famiglia delle marginali esatte sui due tori) coincide con Δ fine. *Dim.* Fubini: ∫∫e^{−S(U)}P(U,dV)dU
= ∫e^{−S(U)}dU per (K1), iterato K volte, sui due tori. ∎ Nessun termine di avvolgimento compare se si usano le marginali
esatte di **quei** tori; compare (ω di `crossover-rg/` §1) solo se si sostituiscono con un'unica azione locale ristretta ai
tori.

### 1.2 Assemblaggio esterno
**(SEME) [cert, `band-grid/`, `band-grid-2/`, referee `review-band-grid-2-full/`]:** per ogni β ∈ [1,50; 1,80], Δ_W(4;β) è
sotto 0,050 (sotto 0,031 su [1,50; 1,76], sotto δ_s su [1,50; 1,63]), sulle celle chiuse.
**(BI_Λ) [C]:** esistono ε₀ ≤ 0,031 e Λ_M < ∞ tali che per ogni β > 1,80 esiste n(β) ∈ ℕ con **4n(β)/β ≤ Λ_M** e
**Δ_W(n(β);β) ≤ ε₀**.
**Teorema 1 [D | SEME, BI_Λ].** Per ogni β ≥ 1,5 e ogni M ≥ n(β) (n(β) = 4 sulla banda del seme):
  **m_M(β) > c(ε₀)/n(β) ≥ (4/β)·min{0,0336; c(ε₀)/Λ_M},** cioè **m/g² = βm/4 > min{0,0336; c(ε₀)/Λ_M}.**
*Dim.* Sulla banda: lemma ordinario con n = 4 e la soglia che la cella supera; il caso peggiore è β → 1,76⁺ (celle solo
sotto 0,050): m > 0,3060/4, m/g² > 0,3060·1,76/16 ≥ 0,0336 (`out/assembly.txt` C). Per β > 1,80: lemma ordinario con n = n(β), poi
β/(4n(β)) ≥ 1/Λ_M. ∎
Costanti [D, aritmetica, arrotondate per difetto, `assembly.py` → `out/assembly.txt` B]: c(0,0081534) ≥ 1,4283,
c(0,031) ≥ 0,6120, c(0,050) ≥ 0,3060; m/g² > c/Λ_M: con ε₀ = 0,031 → 0,1224 / 0,0612 / 0,0306 per Λ_M = 5 / 10 / 20.
Controllo: β = 1,5 con Δ(4) ≤ 0,0015314718 ridà m > 0,7751, m/g² > 0,2906, cioè il seme di `continuum/` C1.
**Osservazioni.** (i) L'enunciato è al singolo β, uniforme nel volume per fette quadrate M ≥ n(β), con costante esplicita
data (ε₀, Λ_M). (ii) Non usa i ponti, Q ≤ 3,66, (EE), S1-min. (iii) (BI_Λ) è la versione di progetto della box inequality
BI di Sussman–Alpöge (YMM2 §19, Teor. BK [via `sa-3d/summary.md`]), che chiede e(l) ≤ x₀ lungo una traiettoria di cutoff
con l ∝ β; la priorità dello schema «seme a taglia fisica fissa + raddoppio» è loro (`paper-ff/` §1).

### 1.3 I contratti dei piani
**Classe 𝒞(u) = 𝒞(u; φ_u, h, r, p, R_∞, ω) [definizione].** Una teoria grossolana a scala u è una famiglia di misure di
probabilità invarianti di gauge μ_Λ ∝ e^{−S_Λ}·Haar sui tori cubici Λ = (n,n,n), (2n,2n,2n), n ≥ n_min, con
- (C1) simmetrie: traslazioni, gruppo cubico (e K4 se serve);
- (C2) forma: S_Λ = Σ_p φ_u(V_p) + Σ_{X⊂Λ} R(X) + W_Λ, con φ_u funzione di classe di **riferimento** (coefficienti di
  carattere ≥ 0, quindi positività di riflessione e matrice di trasferimento a primi vicini), R(X) polimeri connessi non
  avvolgenti, **gli stessi su tutti i tori** (traslati), W_Λ la parte avvolgente;
- (C3) piccolo campo: |X| = numero di siti di X, SF_h(X) = {tutte le placchette di X con angolo ≤ h}, le costanti già spostate
  in φ_u: **r := Σ_{X∋0}|X|⁻¹ sup_{SF_h(X)}|R(X)|** (norma per sito); ρ := Σ_{X∋0}R(X)/|X| è la densità per sito;
- (C4) campi grandi in media: **R_∞ := Σ_{X∋0}sup|R(X)|** e, per ogni λ ∈ [0,1], ogni Λ e
  ogni placchetta, μ_{Λ,λ}(angolo > h) ≤ **p**, dove μ_{Λ,λ} ha azione Σφ_u + λ(ΣR + W_Λ);
- (C5) avvolgimento: sup_λ |⟨W_Λ⟩_{Λ,λ}| ≤ ω.

**(UV_{β\*}) [C].** Esistono u_UV > 0 (β\* = 4/u_UV), n_min e un nucleo 𝒦 con K1–K3 tali che per ogni β > β\*, posto
K(β) = ⌈log₂(βu_UV/4)⌉ ≥ 1 e u = 2^{K}·4/β ∈ [u_UV, 2u_UV), la famiglia delle marginali esatte di Wilson(β) sui tori fini
di lato 2^K n e 2^{K+1} n appartiene a 𝒞(u), per ogni n ≥ n_min con n·u ≤ 2Λ_M, **con costanti (h, r, p, R_∞, ω)
indipendenti da β**. Non chiede: gap, volume infinito, controllo di correlazioni.
**(MEDIO_{β\*}) [C].** (a) Per ogni u ∈ [u_UV, 2u_UV) esiste n_M(u) con **n_M(u)·u ≤ Λ_M** tale che **Δ_θ(n_M(u)) ≤ ε₀ per
ogni θ ∈ 𝒞(u)**; (b) per ogni β ∈ (1,80; β\*] esiste n con 4n/β ≤ Λ_M e Δ_W(n;β) ≤ ε₀. Il modo (passi certificati, seme
per famiglia + tolleranza, strumenti di tipo A tramite il Lemma C) è interno al piano.
**Teorema 2 [D | UV_{β\*}, MEDIO_{β\*}].** (UV_{β\*}) ∧ (MEDIO_{β\*}) ⇒ (BI_Λ); con (SEME) e il Teorema 1, gap reticolare
uniforme nel volume a ogni β ≥ 1,5 con m/g² > min{0,0336; c(ε₀)/Λ_M}.
*Dim.* β ∈ (1,80; β\*]: (MEDIO b). β > β\*: con n = n_M(u) ≤ Λ_M/u ≤ 2Λ_M/u (UV si applica), Lemma Z dà
Δ_W(2^K n;β) = Δ_θ(n) ≤ ε₀ con θ ∈ 𝒞(u); n(β) := 2^K n ha lato fisico 4n(β)/β = n·u ≤ Λ_M. ∎

| piano | riceve | consegna | volumi | quantità |
|---|---|---|---|---|
| SEME | — | Δ_W(4;β) ≤ 0,050/0,031/δ_s, β ∈ [1,50; 1,80] | tori 4³, 8³ fini | Δ [cert] |
| UV | Wilson(β), β > β\* | marginali ∈ 𝒞(u), u ∈ [u_UV, 2u_UV) | tori di lato fisico ≤ 2Λ_M | norme (r, p, R_∞, ω) |
| MEDIO | 𝒞(u) e Wilson su (1,80; β\*] | Δ ≤ ε₀ su un toro di lato fisico ≤ Λ_M | tori (n_M, 2n_M) | Δ (traccia, gap, molteplicità solo all'interno) |
| assemblaggio | Δ ≤ ε₀ a ogni β | m_M > c(ε₀)/n(β), M ≥ n(β) | ogni fetta quadrata M ≥ n(β) | gap [D] |

### 1.4 Due lemmi d'interfaccia [D]
**Lemma T (tolleranza, nessuna ipotesi di positività).** Se θ ∈ 𝒞(u) e θ₀ è la teoria di riferimento (R = W = 0) sugli stessi
tori, allora **|Δ_θ(n) − Δ_{θ₀}(n)| ≤ 16n³(r + 3p·R_∞) + 9ω.**
*Dim.* f(λ) := Δ_{θ_λ}(n), azione Σφ + λ(ΣR + W). d/dλ log Z_Λ = −⟨ΣR + W⟩_{Λ,λ}; per invarianza per traslazioni
⟨ΣR⟩_Λ = |Λ|⟨ρ⟩_Λ (ΣR = Σ_xτ_xρ), quindi f′ = −8n³(⟨ρ⟩_n − ⟨ρ⟩_{2n}) − 8⟨W_n⟩ + ⟨W_{2n}⟩; una costante in ρ si cancella.
Spezzando ogni ⟨R(X)⟩ su SF_h(X) e sul complementare (X ha ≤ 3|X| placchette, ciascuna fuori da SF con probabilità ≤ p),
|⟨ρ⟩| ≤ r + 3pR_∞. Integrare su [0,1]. ∎ (Generalizza la «tolleranza grezza» di
`crossover-rg/` §2 ai campi grandi in media e all'avvolgimento.) **Lettura:** per Δ la rarità dei campi grandi basta,
perché entrano solo in attese; per la Poincaré no (controesempio di `review-many-scale/` §3).
Numeri [D, aritmetica, `out/assembly.txt` D]: con margine 0,0075 la tolleranza è 5,9·10⁻⁵ (n = 2), 7,3·10⁻⁶ (n = 4),
9,2·10⁻⁷ (n = 8) per sito. Il Lemma S di `crossover-rg/` (≈ 10⁻⁴ a n = 4 [stima]) richiede matrici di trasferimento positive
lungo tutta l'interpolazione: **non si applica a resti non compatibili con la matrice di trasferimento**.
**Lemma C (conversione gap + traccia ⇒ Δ).** Per una teoria con matrice di trasferimento positiva (Wilson fine), sulle fette
S ∈ {t×t, 2t×t, 2t×2t} (pesi 4, 2, 1) del telescopio di Δ(t), per ogni 0 < τ < t:
  **Δ(t) ≤ 2 Σ_S w_S e^{−(t−τ)E_{S,1}}·n_S(τ),  n_S(τ) = Σ_{j≥1}e^{−τE_{S,j}}.**
*Dim.* d_S ≤ 2ln(1 + n_S(t)) ≤ 2n_S(t) (`endpoint-lemma/` §2 (e)) e e^{−tE_j} ≤ e^{−(t−τ)E_1}e^{−τE_j}. ∎ Con τ = t/2 e
n_S(t/2) ≤ 1 basta **t·E_{S,1} ≥ 2ln(14/ε₀) = 12,2** (ε₀ = 0,031) su ogni fetta: in unità fisiche L·m ≥ 12,2, cioè
g²L ≳ 7,7 col gap vero [stima], la taglia del seme (Λ ≈ 9–11). È il ponte fra strumenti di tipo A (gap di fetta, robusti) e
l'interfaccia B\* (Δ): trasforma il bersaglio del piano medio in **due enunciati in volume finito a taglia fisica fissa**
(gap della fetta e traccia a metà tempo), senza uniformità nel volume [C sul loro valore].

## 2. L'intorno di Wilson (punto 2)

### 2.1 Che cosa misurano i dati
- **3D, `crossover-rg/` [N]:** dopo un passo da Wilson, minorante della parte non compatibile con la matrice di
  trasferimento LB ≈ 0,44–0,81 per sito per λ = 0,62–10 (u = λ/4 ≈ 0,16–2,5; a λ = 0,31 il dato è 0,2 ± 0,3), non decrescente verso
  l'accoppiamento debole; al
  seme ‖r_non-TM‖_∞ ≥ 0,6 per sito.
- **3D, `rg-trajectories/` [N]:** Wilson(β_f) bloccato due volte contro Wilson(β_f/2) bloccato una volta, stessa taglia fisica:
  differenza relativa 0,29 → 0,41 (0,27–0,31 modulo lo spostamento di β) per g²a_c = 1,25 → 0,31; in assoluto ∝ β.
- **Bałaban [a memoria]:** l'azione efficace è di tipo «azione del campo di sfondo» (minimizzatore vincolato dalle variabili
  di blocco) più polimeri piccoli **solo nel piccolo campo**, con regioni di grande campo soppresse da e^{−p(g_k)}; non è
  Wilson in norma sup. Costanti non esplicite (`lit-continuum/` §1), fattore di blocco grande (L > 2,13·10¹⁹ in
  Sussman–Alpöge [via `sa-3d/`]).

### 2.2 Il modello 2D esatto (`rt2d.py` → `out/rt2d.txt`) [N, aritmetica decimale a 80 cifre, minimi su griglia]
In 2D con gauge assiale le olonomie di blocchi di n placchette sono indipendenti con densità w_s^{*n}; la RT a taglia fisica
fissa (t fissato da ⟨χ₁⟩ = 2e^{−3t}) è il nucleo del calore p_t. Un passo 2×2 è n → 4n. D_RT = semioscillazione di
ln w^{*n} − ln p_t; D_W = min_{s′} semioscillazione di ln w^{*n} − s′cos θ; «pf» = sul piccolo campo θ ≤ 2√(6t).

| t | D_RT (k = 1 → 4) | D_RT pf (k = 1) | D_W (k → ∞) = d(RT,W) | d(RT,W) pf | d(RT,W)/s′ |
|---|---|---|---|---|---|
| 0,05 | 1,11 → 2,7·10⁻⁴ | 6,9·10⁻³ | 6,01 | 0,0732 | 0,27 |
| 0,1 | 0,50 → 1,2·10⁻⁴ | 1,5·10⁻² | 2,51 | 0,145 | 0,25 |
| 0,25 | 0,14 → 3,0·10⁻⁵ | 5,0·10⁻² | 0,610 | 0,307 | 0,20 |
| 0,5 | 0,035 → 6,9·10⁻⁶ | (tutto il gruppo) | 0,129 | 0,129 | 0,12 |
| 1,0 | 2,4·10⁻³ → 4,9·10⁻⁷ | (tutto il gruppo) | 0,0081 | 0,0081 | 0,04 |

**Letture.** (i) La distanza dalla RT cala di un fattore ≈ 16 per passo (rapporti 15,9–18,5 per k ≥ 1), a t fissato. (ii) La
distanza dalla famiglia di Wilson **non** cala: tende a d(RT,W) > 0. (iii) d(RT,W) è ≈ 1,45·t in norma di piccolo campo
(piccola nell'UV) e ≈ 0,30/t in norma sup (luogo di taglio θ ≈ π, cioè campi grandi), relativa 0,20–0,27 nell'UV.

### 2.3 Risposta
**Struttura [stima, sostenuta da 2.2 e coerente con 2.1].** Dopo k passi a u fissato, la teoria bloccata sta a distanza
≈ d(RT(u), riferimento) + O(q^k) dal riferimento, con q ≈ 1/16 nel 2D esatto (in 3D, per operatori di dimensione 6, ci si
aspetta ≈ 1/4 [stima, conteggio dimensionale]). **Lo «scarto O(1)» Wilson→Wilson non è un fallimento della RG: è d(RT,W)**,
grande in norma sup per via dei campi grandi e O(u) sul piccolo campo. Quindi:
- **Quanto largo deve essere l'intorno.** Centrato su Wilson: raggio ≥ d(RT(u),W), cioè O(1) relativo in norma sup e
  ≈ C·u in norma di piccolo campo; in 3D la parte multiplaquette non compatibile con la matrice di trasferimento è ≥ 0,6 per
  sito al seme e non è un effetto di forma della placchetta. Centrato su un riferimento vicino alla RT (nucleo del calore per
  la placchetta: in 2D esatto) il raggio è il resto O(q^k) più la parte multiplaquette della RT (in 3D: ignota, non
  misurata).
- **È compatibile con certificati locali? No, oggi.** Il certificato di Δ tollera (Lemma T) r ≤ 7,3·10⁻⁶ per sito a n = 4;
  il resto misurato è ≥ 0,6: rapporto ≥ 8,2·10⁴, cioè **4,9 ordini** (`out/assembly.txt` D). Il Lemma S non si applica ai
  resti non a primi vicini. Una copertura a celle di una famiglia a d parametri con larghezza 0,3 costa (30)^d celle da
  ≈ 40 min ciascuna (`crossover-rg/` §3 [stima]): d = 4 dà ~10⁶ celle. Per β ∈ (1,80; β\*] il piano medio vede Wilson
  stesso a u ∈ [u_UV, 2,2]: la classe deve contenere sia Wilson sia l'uscita UV, quindi il suo raggio è almeno d(RT,W).
- **Che cosa sarebbe compatibile.** Un certificato *robusto* (costanti moltiplicative) in volume finito tramite il Lemma C,
  oppure un riferimento certificabile (coefficienti di carattere positivi) a distanza ≤ 10⁻⁵ per sito dall'uscita UV: la
  seconda via richiede di conoscere la RT 3D al seme con quella precisione, cosa che oggi nessuno strumento dà.

## 3. Le due varianti (punto 3)

| | **A**: Poincaré multiscala (MS-min) | **B letterale**: gradini della scala (raddoppio + Teorema A) con variabili bloccate | **B\***: catena discendente, interfaccia Δ (§1) |
|---|---|---|---|
| quantità d'interfaccia | ρ_k, θ_k, D_k, D′_k per passo; Poincaré ρ̄ finale; pesi dei campi grandi | Δ e Q = R_{q\*}N̄^{39/400} per ponte | **solo Δ**, esattamente invariante (Lemma Z) |
| volumi | uniformità nel volume a ogni scala (fibre) e all'ultima (MS1) | ponti con lato ~β^{13,5}, g²L ≥ 19·1,9ᵏ (infrarossi) | **tori di lato fisico ≤ 2Λ_M**; il volume lo fa il lemma ordinario [D] |
| riuso del già fatto | nessuno (né seme né raddoppio; il seme è isotropo, A vive su fibrazioni o nel limite ξ → ∞) | seme, raddoppio, Teorema A | seme, lemma ordinario [D, rivisto], Lemma Z |
| ipotesi aperte | MS0, MS1 (uniforme nel volume), MS2, **MS2′ senza forma rigorosa**, MS3, MS4, coordinate di Bałaban a ogni scala, conversione Poincaré → m_M (euclidea [a memoria] o hamiltoniana con ξ → ∞) | (H_Q) su infiniti ponti + certificati RG dei gradini | (UV_{β\*}) e (MEDIO_{β\*}) |
| campi grandi | in forma di Dirichlet (la rarità non basta) | — | solo in media (Lemma T) |
| robustezza dei certificati | **alta** (Holley–Stroock: fattore e^{osc} per fibra [a memoria]) | bassa | **bassa** (10⁻⁵–10⁻⁶ per sito) |
| incollaggio con UV | serve la stessa fibrazione a tutte le scale | **impossibile**: i ponti corrono all'infrarosso (`uv-bridge/` §3.4) | naturale: UV deve solo dare la classe su tori finiti |

**Verdetto [D per la logica, stima per i costi].** **B\*** ha le interfacce più semplici e meno ipotesi: due contratti, una
quantità scalare, tutto in volume finito, campi grandi solo in media, e riusa ciò che è dimostrato e rivisto. **A** ha meno
fragilità ma più ipotesi e un'ipotesi (MS2′) senza forma; inoltre consegna una Poincaré, non m_M. **B letterale** va
scartata come architettura: la scala supercritica serve a coprire tutti i β con un seme finito, ma in un'architettura con
RG ogni β si tratta da solo con il lemma ordinario; i suoi gradini con variabili bloccate coprirebbero solo β ≲ 2 (cinque gradini: 1,5·r⁵ ≈ 1,94).
**Raccomandazione:** adottare B\* come definizione delle interfacce e lasciare al piano medio la scelta interna: certificati
di Δ per perturbazione (fragili, Lemma T) **oppure** strumenti di tipo A in volume finito convertiti in Δ col Lemma C
(robusti, ma servono un gap di fetta e una traccia, su fette di lato fisico ≈ 8–11).

## 4. Dove può rompersi (punto 4), in ordine di rischio

| # | ipotesi | rischio | strumento o prova più vicina | stato |
|---|---|---|---|---|
| R1 | (MEDIO a): Δ ≤ ε₀ per **tutta** 𝒞(u), u ∈ [u_UV, 2u_UV), su toro di lato fisico ≤ Λ_M | massimo | è il crossover = BI di Sussman–Alpöge; prototipo RG di `crossover-rg/` (< 1 % in 1–3 anni [stima]); Lemma C + strumenti di tipo A (`many-scale/`, `hamiltonian/`, `large-fields/`, `ir-window/`) | [C], nessun parametro piccolo |
| R2 | un metodo di certificato di Δ per azioni non a primi vicini (resto non-TM ≥ 0,6 per sito) | molto alto | metodi del seme (solo matrice di trasferimento, Wilson); Lemma T (7,3·10⁻⁶); Lemma S (solo resti TM) | mancano ≥ 4,9 ordini |
| R3 | (UV_{β\*}) con costanti esplicite, passi fattore 2, nucleo K1–K3, fino a u_UV ≈ 0,3–0,7, uniforme in β | alto | Bałaban [a memoria]; Sussman–Alpöge YM3_I/YM3_alt (L > 2,13·10¹⁹, costanti qualitative, non vagliato) [via `sa-3d/`]; `hess-lemma/` (λ ≤ 8/129², sezione lineare) [via `paper-ff/` §6] | qualitativo |
| R4 | centro φ_u della classe vicino alla RT (parte multiplaquette compresa) | alto | `rt2d.py` (2D: nucleo del calore esatto); `two-scale/` §4.2 (marginale di placchetta bloccata ≈ nucleo del calore entro pochi % [N]); basi di `crossover-rg/` | 3D ignoto |
| R5 | (MEDIO b): Wilson a β ∈ (1,80; β\*] (fino a 13,3 se u_UV = 0,3; 40 se 0,1) | alto | stessi di R1; la scala supercritica non aiuta (ponti infrarossi) | [C] |
| R6 | campi grandi (C4): 3p·R_∞ ≪ tolleranza, uniforme in β | medio (in B\*), alto (in A) | Lemma T [D]; scacchiera per placchette fini negative a β ≥ 74 (`z2-backgrounds/` §2.1 [D-eredit., non rivisto]); `chessboard-largefield/`; peso e^{−c/t} delle olonomie | rarità basta in B\* |
| R7 | tori: K1–K4 su tori di lato divisibile per 2^K, simmetria cubica, twist (se FF) | medio-basso | Lemma Z [D]; marginali esatte evitano ω | definitorio |
| R8 | celle in u (e nei parametri della classe): certificati solo a singoli punti | medio-basso | interpolazione per convessità di `band-grid*/` (rivista) | tecnica esistente |
| R9 | seme, raddoppio, lemma ordinario | basso | [cert] rivisto, [D-eredit.] rivisto | fatto |

Commenti. R1 e R5 sono la stessa difficoltà (gap non perturbativo a taglia fisica O(1)), in due famiglie. R2 è separabile:
anche un R1 vero sarebbe incertificabile senza un metodo per azioni non a primi vicini, salvo passare dal Lemma C. R3 non è
solo «rendere esplicite le costanti»: il fattore di blocco 2 e la conservazione esatta di Z vanno riverificati nelle prove.

## 5. Il continuo (punto 5)
`continuum/` dimostra C1–C3 **dato** un controllo di γ (C1: ∫(γ−1)₊ds/s < ∞; C2: S1-phys(c) sui ponti; C3: Γ ≤ 1 + c/s più
molteplicità). L'architettura aggiunge [D | UV, MEDIO]:
1. **La conclusione di C1–C3 senza ipotesi su γ:** m/g² > min{0,0336; c(ε₀)/Λ_M} per ogni β ≥ 1,5 e ogni fetta quadrata
   M ≥ n(β) (Teorema 2). Il gap fisico uniforme sul reticolo segue direttamente dalla taglia fisica fissa del certificato.
2. **S1-phys non segue e non serve:** è un enunciato di monotonia di Δ lungo i ponti della scala supercritica, che
   l'architettura non usa. Risposta alla domanda «basta per S1-phys?»: basta per la **conseguenza** di S1-phys (Teorema C2),
   non per S1-phys.
3. **Per il gap nel continuo serve di più [C + a memoria]:** (a) compattezza UV delle funzioni di Schwinger di osservabili
   invarianti di gauge mediate (Bałaban, Sussman–Alpöge: è la stessa fonte del piano UV, ma in forma più forte della sola
   appartenenza a 𝒞(u) su tori piccoli); (b) un lemma di passaggio al limite: il limite (per sottosuccessioni) di
   |⟨AΩ, (T^τ − P_Ω)BΩ⟩| ≤ ‖AΩ‖‖BΩ‖e^{−mτ} con m/g² uniforme dà, dopo la ricostruzione di Osterwalder–Schrader, un gap
   ≥ m/g² sul sottospazio ciclico generato [a memoria, standard, da scrivere]; (c) volume: il Teorema 1 vale per ogni
   M ≥ n(β), quindi anche lungo successioni di volumi fisici che crescono. **Non dà** unicità del limite, non banalità,
   assiomi di Wightman.

## 6. Da riconciliare con `middle-floor/` (e con `large-fields/`, `ir-window/`, `hamiltonian/`)
`middle-floor/` non esisteva al momento della consegna; riconciliare con il suo prompt (`prompts/MID-piano-medio-opus.md`):
1. **Atterraggio:** il prompt MID chiede se il piano medio «termina in β_eff ∈ [1,5; 1,8] dentro la banda». Secondo §2 la
   teoria bloccata a u ≈ 2,2–2,7 non è Wilson (distanza O(1) relativa; ≥ 4,9 ordini oltre la tolleranza di Δ): **la banda del
   seme non si riusa come piano finale**; serve un seme per la famiglia di riferimento φ_u (azione del nucleo del calore o
   altra funzione di classe con coefficienti di carattere positivi: gli strumenti a matrice di trasferimento di `seed-reimpl/`
   si applicano [stima]) **più** il bilancio del Lemma T, **oppure** la via del Lemma C.
2. **«Wilson + poche correzioni»:** la classe va centrata sulla RT, non su Wilson; la norma è di piccolo campo con i campi
   grandi in media (C3–C4).
3. **Quantità e volumi:** il piano medio consegna Δ su tori (n_M, 2n_M) di lato fisico ≤ Λ_M; traccia, gap, molteplicità e
   Poincaré restano interni.
4. **Copertura di Wilson su (1,80; β\*]** (MEDIO b), spesso dimenticata.
5. **Nucleo di blocco** con K1–K3 (K4 se si usano i difetti FF), identico in UV e nel piano medio.
6. Per `large-fields/` e `ir-window/`: in B\* i campi grandi entrano solo tramite 3p·R_∞ (Lemma T); MS2′ serve solo se il piano
   medio usa strumenti di tipo A. Per `hamiltonian/`: un gap hamiltoniano di fetta a taglia fisica fissa è proprio il tipo di
   ingresso del Lemma C, ma per la matrice di trasferimento **isotropa** (ξ = 1); il passaggio ξ → ∞ ↔ ξ = 1 è da fare.

## 7. Che cosa NON è verificato; file; riproduzione
- Nessun referee. Lemma Z, Teoremi 1–2, Lemma T e Lemma C sono prove brevi scritte qui (il Teorema 1 è l'applicazione del
  lemma ordinario di `paper-ff/`, rivisto). (UV_{β\*}), (MEDIO_{β\*}), (BI_Λ) sono ipotesi aperte [C]. La definizione di 𝒞(u)
  è una proposta: è stata controllata solo nella misura in cui serve al Lemma T. Il passaggio al limite del §5.3(b) e
  l'affermazione su Holley–Stroock sono [a memoria]. Bałaban e Sussman–Alpöge [a memoria / via `sa-3d/`].
- `rt2d.py`: modello 2D in virgola decimale a 80 cifre, minimi e oscillazioni su griglia di 400 angoli (nessun intervallo);
  la stima q ≈ 1/4 in 3D è dimensionale; il confronto 2D ↔ 3D (relativo 0,20–0,27 contro 0,27–0,41) è qualitativo, con norme
  diverse.
- File: `assembly.py` → `out/assembly.txt` (costanti del Teorema 1, tolleranze del Lemma T, conteggio dei passi, confronto
  scala/catena); `rt2d.py` → `out/rt2d.txt` (modello 2D esatto).
- Riproduzione (dalla radice, < 10 s, < 0,1 GB):
```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
nice -n 10 .venv/bin/python -B architecture/assembly.py > architecture/out/assembly.txt
nice -n 10 .venv/bin/python -B architecture/rt2d.py     > architecture/out/rt2d.txt
```

---

## English version

Agent: Claude Opus 5.5, 4 Dec 2026, evening, on `prompts/ARC-architettura-opus.md`. **Status: not reviewed** (single agent,
no referee). Written only in `architecture/`; no commit, no installation; laptop computations (`OMP_NUM_THREADS=2`,
`nice -n 10`, < 0.1 GB, a few seconds); workstation not used.

**Labels.** **[D]** proved here (written proof in this file); **[D-inher.]** proved elsewhere (source and review status
given); **[D | hyp]** proved given the listed hypotheses; **[cert]** certified with hypotheses (inherited); **[N]**
floating-point or Monte Carlo; **[estimate]** scaling argument; **[C]** conjecture or open hypothesis; **[from memory]**
literature not reopened; **[via X]** read in strand X. No external source opened in this session.

**Read (read-only):** `AGENTS.md`, `CLAUDE.md`, `nucleo/README.md`, `many-scale/README.md` (Italian),
`review-many-scale/README.md` (Italian), `two-scale/README.md` (Italian), `z2-backgrounds/README.md` (Italian),
`gap-bootstrap/README.md` (outcome, §0), `review-gap-bootstrap/README.md` (§§1–4), `endpoint-lemma/README.md` (Italian),
`uv-bridge/README.md` (Italian), `continuum/README.md` (outcome, §1), `crossover-rg/README.md` and `rg-trajectories/README.md`
(Italian), `tomboulis/README.md` (§§0–3), `mk-test/README.md` (§§0–1), `paper-ff/paper.tex` (§§1–3, 6: "Ordinary seed"
lemma, Theorem FF, induction proposition), `band-grid-2/README.md` (§0), `sa-3d/summary.md`, `sa-3d/interface.md`,
`lit-continuum/README.md` (summary, §1.1), `hamiltonian/README.md` (beginning), the prompts `MID`, `LF`, `IRW`, `HAM`.
`lit-2026/` is empty and `middle-floor/` does not exist yet at delivery time.

## Outcome in brief

1. **The assembly theorem is written with a single interface quantity: the defect Δ** (§1). Δ is a ratio of torus
   partition functions, hence **exactly invariant** under every renormalisation that preserves Z (Lemma Z [D]); infinite
   volume is already handled by the "Ordinary seed" lemma of `paper-ff/` [D-inher., reviewed]: at fixed β **a single**
   Δ_W(n;β) ≤ ε₀ gives a volume-uniform gap. The statement the three floors must produce is therefore a **box inequality at
   fixed physical size** (BI_Λ): for every β > 1.80 there is n(β) with 4n(β)/β ≤ Λ_M and Δ_W(n(β);β) ≤ ε₀. **Theorem 1
   [D | SEED, BI_Λ]:** for every β ≥ 1.5 and every square slice M ≥ n(β), **m_M(β) > c(ε₀)/n(β), i.e. m/g² >
   min{0.0336; c(ε₀)/Λ_M}** with c(0.031) = 0.6120, c(0.0081534) = 1.4283 (for Λ_M = 10 and ε₀ = 0.031: c/Λ_M = 0.0612, hence m/g² > 0.0336, limited by the band; true
   value ≈ 1.586 [N]). This is the project form of the Sussman–Alpöge *box inequality* (`sa-3d/`): the merit of the
   architecture is not the assembly, which is elementary, but the splitting of (BI_Λ) into two contracts.
2. **Contracts (§1.3).** **(UV_{β\*})** delivers, for every β > β\* = 4/u_UV, membership of the exact marginals after K(β)
   factor-2 steps in a class 𝒞(u), u = g²·(coarse spacing) ∈ [u_UV, 2u_UV), **only on cubic tori of physical side ≤ 2Λ_M**:
   no gap, no infinite volume. **(MIDDLE_{β\*})** delivers Δ ≤ ε₀ for *every* theory in 𝒞(u) on a torus of physical side
   ≤ Λ_M, **and** for Wilson itself at every β ∈ (1.80; β\*] (where there is no UV step: β\* = 13.3 if u_UV = 0.3).
   **(SEED)** is the certified band [1.50; 1.80] [cert]. Theorem 2 [D | UV, MIDDLE]: (UV) ∧ (MIDDLE) ⇒ (BI_Λ). **The
   supercritical ladder and Theorem A do not enter**: their bridges are infrared (side ~β^{13.5}, `uv-bridge/`) and cannot be
   glued to fixed-physical-size floors; they are replaced by the ordinary lemma at fixed β.
3. **The Wilson neighbourhood (§2).** [N, exact 2D model, `rt2d.py`] Along the chain the blocked theory converges to the
   **renormalised trajectory (RT)**, not to Wilson: the distance from the RT drops by **×16 per step**, the distance from the
   Wilson family tends to a **positive** limit d(RT,W): ≈ 1.45·t in small-field norm (0.073 at t = 0.05; 0.31 at t = 0.25),
   ≈ 0.30/t in sup norm (relative 0.20–0.27). This is the structural explanation of the "O(1) discrepancy" of `crossover-rg/`
   and `rg-trajectories/` (relative 0.27–0.41, ∝ β in absolute terms) [estimate]. Hence the class must be **centred on an
   action close to the RT** (heat kernel for the plaquette part), measured in a **small-field norm**, with large fields **on
   average**. **Compatibility with local certificates: no, with present tools.** For remainders not compatible with the
   transfer matrix only the crude tolerance holds (Lemma T [D]): 7.3·10⁻⁶ per site at n = 4, against ≥ 0.6 measured at the
   seed [N]: **≥ 4.9 orders of magnitude are missing**. The existing seed (Wilson only, nearest-neighbour transfer-matrix
   method) **cannot be reused as the final floor** of the chain for β > 1.80.
4. **A versus B (§3).** **B\*** (descending chain with Δ interface; the correct form of variant B) has the simplest interfaces
   (one exact scalar), the fewest hypotheses (two contracts [C] plus parts already proved), works in finite volume
   throughout and treats large fields only on average (for free energies rarity **suffices**: Lemma T [D], unlike Poincaré,
   where the counterexample of `review-many-scale/` §3 rules it out). Its weak point is the **fragility** of Δ (tolerance
   10⁻⁵–10⁻⁶ per site). **A** (multiscale Poincaré, MS-min) has **robust** constants (Holley–Stroock multiplicative factors)
   but ≥ 7 hypotheses, one without a rigorous form (MS2′), one volume-uniform at the last scale (MS1), and a
   Euclidean/Hamiltonian connection that does not use the seed. **Literal B** (rungs of the existing ladder with blocked
   variables) inherits the infrared bridges: discard. **Recommendation:** B\* interface, with the middle floor free to use
   type-A tools internally *in finite volume* through Lemma C [D] (slice gap + half-time trace ⇒ Δ).
5. **Where it can break (§4)**, in order of risk: (R1) Δ ≤ ε₀ for the class in the band without small parameter (this is the
   crossover, = Sussman–Alpöge BI); (R2) a certification method for non-nearest-neighbour effective actions; (R3) a UV floor
   with explicit constants, factor-2 steps and a Z-preserving kernel down to u_UV ≈ 0.3–0.7 (today only qualitative: Bałaban
   [from memory], Sussman–Alpöge with L > 2.13·10¹⁹ [via `sa-3d/`]); (R4) the choice of the centre of the class; (R5) Wilson at
   β ∈ (1.80; β\*]; then large fields, tori, cells; low risk for seed, doubling, ordinary lemma.
6. **The continuum (§5).** If (UV) and (MIDDLE) held, one would get **directly the conclusion of Theorems C1–C3**
   (β·a·m ≥ constant, uniform physical gap on the lattice) **without** hypotheses on γ or S1-phys; S1-phys as a statement on
   the bridges neither follows nor is needed any more. The continuum gap additionally needs **UV compactness** (the same
   Bałaban/SA source as the UV floor, but in stronger form) and a standard limit lemma [from memory]; uniqueness and
   non-triviality stay outside.
7. **To be reconciled with `middle-floor/` (§6)**: the middle floor cannot land "on Wilson inside the seed band" (O(1)
   distance, ~5 orders missing); a **seed for the reference family** must be certified (e.g. heat-kernel action, positive
   character coefficients ⇒ same transfer-matrix tools) plus the tolerance budget; the middle floor must also cover Wilson on
   (1.80; β\*]; the requirements on the block kernel (K1–K4) and the definition of 𝒞(u) are fixed here.

## 0. Conventions

β = 4/(g²a) (3D SU(2) Wilson, normalised Haar, weight e^{(β/2)tr U_p}). Factor-2 step j: lattice spacing 2ʲa,
**u_j := g²·2ʲa = 4·2ʲ/β = 4/β_eff** (the g²ℓ of `many-scale/`; the λ of `crossover-rg/` is n₀·u with n₀ = 4, physical side of the coarse 4³ torus). Periodic cubic tori
(n,n,n); **Δ_θ(n) := 8 log Z_θ(n,n,n) − log Z_θ(2n,2n,2n)** for a theory θ (`paper-ff/` (1)); for Wilson Δ_W(n;β).
m_M(β) = log(λ₀/λ₁) of the full physical transfer matrix (four electric sectors) on square slices M×M. Thresholds:
δ_s = −log(97/98) ≤ 0.0102566, 0.031, 0.050. **Ordinary constant** c(ε₀) [D-inher., `paper-ff/` "Ordinary seed" lemma,
reviewed]: if Δ_W(n;β) ≤ ε₀ then m_M(β) > c(ε₀)/n for every M ≥ n, with c(ε₀) = ln(1/(Cε₀)) (C = 147/5) if ε₀ ≤ δ_s,
½ln(500/147) if ε₀ ≤ 0.031, ¼ln(500/147) if ε₀ ≤ 0.050. Physical side of a torus of n sites at spacing a′: Λ := g²·n·a′.
Naming of floors: **β\* := 4/u_UV** is the effective β at the UV/middle interface.

## 1. The assembly theorem (item 1)

### 1.1 Invariance of Δ [D]
**Block kernel (requirements K1–K4).** A family 𝒦 = {P_Λ} of probability kernels P_Λ(U, dV) from configurations of the fine
torus Λ (even sides) to those of the coarse torus Λ/2, with (K1) normalisation ∫P_Λ(U,dV) = 1 (deterministic ones allowed);
(K2) covariance under gauge, translations by 2 and the cubic group; (K3) locality (each coarse link depends on fine links at
distance ≤ R from it) and the same definition on all tori; (K4, only if the projected FF defects are used) covariance under
centre twists. The K-fold marginal on Λ/2^K is μ^{(K)}_Λ := (P^{(K)})_#μ_Λ, with total mass Z^{(K)}_Λ := Z_Λ (unnormalised).
**Lemma Z [D].** For every K and every n: **Δ_W(2^K n; β) = 8 log Z^{(K)}(n,n,n) − log Z^{(K)}(2n,2n,2n)**, i.e. Δ computed in
the coarse theory (family of exact marginals on the two tori) equals the fine Δ. *Proof.* Fubini: ∫∫e^{−S(U)}P(U,dV)dU =
∫e^{−S(U)}dU by (K1), iterated K times, on both tori. ∎ No wrapping term appears if the exact marginals of **those** tori are
used; it appears (ω of `crossover-rg/` §1) only if they are replaced by a single local action restricted to the tori.

### 1.2 Outer assembly
**(SEED) [cert, `band-grid/`, `band-grid-2/`, referee `review-band-grid-2-full/`]:** for every β ∈ [1.50; 1.80], Δ_W(4;β) is
below 0.050 (below 0.031 on [1.50; 1.76], below δ_s on [1.50; 1.63]), on the closed cells.
**(BI_Λ) [C]:** there are ε₀ ≤ 0.031 and Λ_M < ∞ such that for every β > 1.80 there is n(β) ∈ ℕ with **4n(β)/β ≤ Λ_M** and
**Δ_W(n(β);β) ≤ ε₀**.
**Theorem 1 [D | SEED, BI_Λ].** For every β ≥ 1.5 and every M ≥ n(β) (n(β) = 4 on the seed band):
  **m_M(β) > c(ε₀)/n(β) ≥ (4/β)·min{0.0336; c(ε₀)/Λ_M},** i.e. **m/g² = βm/4 > min{0.0336; c(ε₀)/Λ_M}.**
*Proof.* On the band: ordinary lemma with n = 4 and the threshold passed by the cell; the worst case is β → 1.76⁺ (cells only
below 0.050): m > 0.3060/4, m/g² > 0.3060·1.76/16 ≥ 0.0336 (`out/assembly.txt` C). For β > 1.80: ordinary lemma with n = n(β), then
β/(4n(β)) ≥ 1/Λ_M. ∎
Constants [D, arithmetic, rounded down, `assembly.py` → `out/assembly.txt` B]: c(0.0081534) ≥ 1.4283, c(0.031) ≥ 0.6120,
c(0.050) ≥ 0.3060; m/g² > c/Λ_M: with ε₀ = 0.031 → 0.1224 / 0.0612 / 0.0306 for Λ_M = 5 / 10 / 20. Check: β = 1.5 with
Δ(4) ≤ 0.0015314718 gives back m > 0.7751, m/g² > 0.2906, i.e. the seed of `continuum/` C1.
**Remarks.** (i) The statement is at a single β, volume-uniform for square slices M ≥ n(β), with an explicit constant given
(ε₀, Λ_M). (ii) It does not use bridges, Q ≤ 3.66, (EE), S1-min. (iii) (BI_Λ) is the project version of the Sussman–Alpöge
box inequality BI (YMM2 §19, Thm. BK [via `sa-3d/summary.md`]), which asks e(l) ≤ x₀ along a cutoff trajectory with l ∝ β;
priority for the scheme "seed at fixed physical size + doubling" is theirs (`paper-ff/` §1).

### 1.3 The contracts of the floors
**Class 𝒞(u) = 𝒞(u; φ_u, h, r, p, R_∞, ω) [definition].** A coarse theory at scale u is a family of gauge-invariant probability
measures μ_Λ ∝ e^{−S_Λ}·Haar on cubic tori Λ = (n,n,n), (2n,2n,2n), n ≥ n_min, with
- (C1) symmetries: translations, cubic group (and K4 if needed);
- (C2) form: S_Λ = Σ_p φ_u(V_p) + Σ_{X⊂Λ} R(X) + W_Λ, with φ_u a **reference** class function (non-negative character
  coefficients, hence reflection positivity and a nearest-neighbour transfer matrix), R(X) connected non-wrapping polymers,
  **the same on all tori** (translated), W_Λ the wrapping part;
- (C3) small field: |X| = number of sites of X, SF_h(X) = {all plaquettes of X with angle ≤ h}, constants already moved into
  φ_u: **r := Σ_{X∋0}|X|⁻¹ sup_{SF_h(X)}|R(X)|** (per-site norm); ρ := Σ_{X∋0}R(X)/|X| is the density per site;
- (C4) large fields on average: **R_∞ := Σ_{X∋0}sup|R(X)|** and, for every λ ∈ [0,1], every Λ and every plaquette,
  μ_{Λ,λ}(angle > h) ≤ **p**, where μ_{Λ,λ} has action Σφ_u + λ(ΣR + W_Λ);
- (C5) wrapping: sup_λ |⟨W_Λ⟩_{Λ,λ}| ≤ ω.

**(UV_{β\*}) [C].** There are u_UV > 0 (β\* = 4/u_UV), n_min and a kernel 𝒦 with K1–K3 such that for every β > β\*, with
K(β) = ⌈log₂(βu_UV/4)⌉ ≥ 1 and u = 2^{K}·4/β ∈ [u_UV, 2u_UV), the family of exact marginals of Wilson(β) on the fine tori of
side 2^K n and 2^{K+1} n belongs to 𝒞(u), for every n ≥ n_min with n·u ≤ 2Λ_M, **with constants (h, r, p, R_∞, ω)
independent of β**. It does not ask for: a gap, infinite volume, control of correlations.
**(MIDDLE_{β\*}) [C].** (a) For every u ∈ [u_UV, 2u_UV) there is n_M(u) with **n_M(u)·u ≤ Λ_M** such that **Δ_θ(n_M(u)) ≤ ε₀
for every θ ∈ 𝒞(u)**; (b) for every β ∈ (1.80; β\*] there is n with 4n/β ≤ Λ_M and Δ_W(n;β) ≤ ε₀. The method (certified
steps, family seed + tolerance, type-A tools via Lemma C) is internal to the floor.
**Theorem 2 [D | UV_{β\*}, MIDDLE_{β\*}].** (UV_{β\*}) ∧ (MIDDLE_{β\*}) ⇒ (BI_Λ); with (SEED) and Theorem 1, a volume-uniform
lattice gap at every β ≥ 1.5 with m/g² > min{0.0336; c(ε₀)/Λ_M}.
*Proof.* β ∈ (1.80; β\*]: (MIDDLE b). β > β\*: with n = n_M(u) ≤ Λ_M/u ≤ 2Λ_M/u (UV applies), Lemma Z gives
Δ_W(2^K n;β) = Δ_θ(n) ≤ ε₀ with θ ∈ 𝒞(u); n(β) := 2^K n has physical side 4n(β)/β = n·u ≤ Λ_M. ∎

| floor | receives | delivers | volumes | quantity |
|---|---|---|---|---|
| SEED | — | Δ_W(4;β) ≤ 0.050/0.031/δ_s, β ∈ [1.50; 1.80] | fine tori 4³, 8³ | Δ [cert] |
| UV | Wilson(β), β > β\* | marginals ∈ 𝒞(u), u ∈ [u_UV, 2u_UV) | tori of physical side ≤ 2Λ_M | norms (r, p, R_∞, ω) |
| MIDDLE | 𝒞(u) and Wilson on (1.80; β\*] | Δ ≤ ε₀ on a torus of physical side ≤ Λ_M | tori (n_M, 2n_M) | Δ (trace, gap, multiplicity only internally) |
| assembly | Δ ≤ ε₀ at every β | m_M > c(ε₀)/n(β), M ≥ n(β) | every square slice M ≥ n(β) | gap [D] |

### 1.4 Two interface lemmas [D]
**Lemma T (tolerance, no positivity assumption).** If θ ∈ 𝒞(u) and θ₀ is the reference theory (R = W = 0) on the same tori,
then **|Δ_θ(n) − Δ_{θ₀}(n)| ≤ 16n³(r + 3p·R_∞) + 9ω.**
*Proof.* f(λ) := Δ_{θ_λ}(n), action Σφ + λ(ΣR + W). d/dλ log Z_Λ = −⟨ΣR + W⟩_{Λ,λ}; by translation invariance
⟨ΣR⟩_Λ = |Λ|⟨ρ⟩_Λ (ΣR = Σ_xτ_xρ), hence f′ = −8n³(⟨ρ⟩_n − ⟨ρ⟩_{2n}) − 8⟨W_n⟩ + ⟨W_{2n}⟩; a constant in ρ cancels. Splitting
each ⟨R(X)⟩ over SF_h(X) and its complement (X has ≤ 3|X| plaquettes, each outside SF with probability ≤ p),
|⟨ρ⟩| ≤ r + 3pR_∞. Integrate over [0,1]. ∎ (It generalises the "crude tolerance" of `crossover-rg/` §2 to
large fields on average and to wrapping.) **Reading:** for Δ the rarity of large fields suffices, because they enter only
through expectations; for Poincaré it does not (counterexample of `review-many-scale/` §3).
Numbers [D, arithmetic, `out/assembly.txt` D]: with margin 0.0075 the tolerance is 5.9·10⁻⁵ (n = 2), 7.3·10⁻⁶ (n = 4),
9.2·10⁻⁷ (n = 8) per site. Lemma S of `crossover-rg/` (≈ 10⁻⁴ at n = 4 [estimate]) requires positive transfer matrices along
the whole interpolation: **it does not apply to remainders incompatible with the transfer matrix**.
**Lemma C (conversion gap + trace ⇒ Δ).** For a theory with positive transfer matrix (fine Wilson), on the slices
S ∈ {t×t, 2t×t, 2t×2t} (weights 4, 2, 1) of the telescope of Δ(t), for every 0 < τ < t:
  **Δ(t) ≤ 2 Σ_S w_S e^{−(t−τ)E_{S,1}}·n_S(τ),  n_S(τ) = Σ_{j≥1}e^{−τE_{S,j}}.**
*Proof.* d_S ≤ 2ln(1 + n_S(t)) ≤ 2n_S(t) (`endpoint-lemma/` §2 (e)) and e^{−tE_j} ≤ e^{−(t−τ)E_1}e^{−τE_j}. ∎ With τ = t/2 and
n_S(t/2) ≤ 1 it suffices that **t·E_{S,1} ≥ 2ln(14/ε₀) = 12.2** (ε₀ = 0.031) on every slice: in physical units L·m ≥ 12.2,
i.e. g²L ≳ 7.7 with the true gap [estimate], the size of the seed (Λ ≈ 9–11). It is the bridge between type-A tools (slice
gap, robust) and the B\* interface (Δ): it turns the target of the middle floor into **two finite-volume statements at fixed
physical size** (slice gap and half-time trace), with no volume uniformity [C on their value].

## 2. The Wilson neighbourhood (item 2)

### 2.1 What the data measure
- **3D, `crossover-rg/` [N]:** after one step from Wilson, lower bound of the part not compatible with the transfer matrix
  LB ≈ 0.44–0.81 per site for λ = 0.62–10 (u = λ/4 ≈ 0.16–2.5; at λ = 0.31 the datum is 0.2 ± 0.3), not decreasing
  towards weak coupling; at the seed
  ‖r_non-TM‖_∞ ≥ 0.6 per site.
- **3D, `rg-trajectories/` [N]:** Wilson(β_f) blocked twice versus Wilson(β_f/2) blocked once, same physical size: relative
  difference 0.29 → 0.41 (0.27–0.31 modulo the β shift) for g²a_c = 1.25 → 0.31; ∝ β in absolute terms.
- **Bałaban [from memory]:** the effective action is of "background-field action" type (minimiser constrained by the block
  variables) plus small polymers **only in the small field**, with large-field regions suppressed by e^{−p(g_k)}; it is not
  Wilson in sup norm. Constants not explicit (`lit-continuum/` §1), large blocking factor (L > 2.13·10¹⁹ in Sussman–Alpöge
  [via `sa-3d/`]).

### 2.2 The exact 2D model (`rt2d.py` → `out/rt2d.txt`) [N, 80-digit decimal arithmetic, minima on a grid]
In 2D with axial gauge the holonomies of blocks of n plaquettes are independent with density w_s^{*n}; the RT at fixed
physical size (t fixed by ⟨χ₁⟩ = 2e^{−3t}) is the heat kernel p_t. A 2×2 step is n → 4n. D_RT = half-oscillation of
ln w^{*n} − ln p_t; D_W = min_{s′} half-oscillation of ln w^{*n} − s′cos θ; "sf" = on the small field θ ≤ 2√(6t).

| t | D_RT (k = 1 → 4) | D_RT sf (k = 1) | D_W (k → ∞) = d(RT,W) | d(RT,W) sf | d(RT,W)/s′ |
|---|---|---|---|---|---|
| 0.05 | 1.11 → 2.7·10⁻⁴ | 6.9·10⁻³ | 6.01 | 0.0732 | 0.27 |
| 0.1 | 0.50 → 1.2·10⁻⁴ | 1.5·10⁻² | 2.51 | 0.145 | 0.25 |
| 0.25 | 0.14 → 3.0·10⁻⁵ | 5.0·10⁻² | 0.610 | 0.307 | 0.20 |
| 0.5 | 0.035 → 6.9·10⁻⁶ | (whole group) | 0.129 | 0.129 | 0.12 |
| 1.0 | 2.4·10⁻³ → 4.9·10⁻⁷ | (whole group) | 0.0081 | 0.0081 | 0.04 |

**Readings.** (i) The distance from the RT drops by a factor ≈ 16 per step (ratios 15.9–18.5 for k ≥ 1), at fixed t. (ii) The
distance from the Wilson family does **not** drop: it tends to d(RT,W) > 0. (iii) d(RT,W) is ≈ 1.45·t in small-field norm
(small in the UV) and ≈ 0.30/t in sup norm (cut locus θ ≈ π, i.e. large fields), relative 0.20–0.27 in the UV.

### 2.3 Answer
**Structure [estimate, supported by 2.2 and consistent with 2.1].** After k steps at fixed u, the blocked theory lies at
distance ≈ d(RT(u), reference) + O(q^k) from the reference, with q ≈ 1/16 in exact 2D (in 3D, for dimension-6 operators, one
expects ≈ 1/4 [estimate, dimensional counting]). **The Wilson→Wilson "O(1) discrepancy" is not a failure of the RG: it is
d(RT,W)**, large in sup norm because of large fields and O(u) on the small field. Hence:
- **How wide the neighbourhood must be.** Centred on Wilson: radius ≥ d(RT(u),W), i.e. O(1) relative in sup norm and ≈ C·u in
  small-field norm; in 3D the multi-plaquette part not compatible with the transfer matrix is ≥ 0.6 per site at the seed and
  is not a plaquette-shape effect. Centred on a reference close to the RT (heat kernel for the plaquette: exact in 2D) the
  radius is the O(q^k) remainder plus the multi-plaquette part of the RT (in 3D: unknown, not measured).
- **Is it compatible with local certificates? No, today.** The Δ certificate tolerates (Lemma T) r ≤ 7.3·10⁻⁶ per site at
  n = 4; the measured remainder is ≥ 0.6: ratio ≥ 8.2·10⁴, i.e. **4.9 orders** (`out/assembly.txt` D). Lemma S does not
  apply to non-nearest-neighbour remainders. A cell covering of a d-parameter family of width 0.3 costs (30)^d cells of
  ≈ 40 min each (`crossover-rg/` §3 [estimate]): d = 4 gives ~10⁶ cells. For β ∈ (1.80; β\*] the middle floor sees Wilson
  itself at u ∈ [u_UV, 2.2]: the class must contain both Wilson and the UV output, so its radius is at least d(RT,W).
- **What would be compatible.** A *robust* certificate (multiplicative constants) in finite volume through Lemma C, or a
  certifiable reference (positive character coefficients) within ≤ 10⁻⁵ per site of the UV output: the second route requires
  knowing the 3D RT at the seed with that precision, which no tool provides today.

## 3. The two variants (item 3)

| | **A**: multiscale Poincaré (MS-min) | **Literal B**: ladder rungs (doubling + Theorem A) with blocked variables | **B\***: descending chain, Δ interface (§1) |
|---|---|---|---|
| interface quantities | ρ_k, θ_k, D_k, D′_k per step; final Poincaré ρ̄; large-field weights | Δ and Q = R_{q\*}N̄^{39/400} per bridge | **only Δ**, exactly invariant (Lemma Z) |
| volumes | volume uniformity at every scale (fibres) and at the last one (MS1) | bridges with side ~β^{13.5}, g²L ≥ 19·1.9ᵏ (infrared) | **tori of physical side ≤ 2Λ_M**; volume handled by the ordinary lemma [D] |
| reuse of existing work | none (neither seed nor doubling; the seed is isotropic, A lives on fibrations or in the ξ → ∞ limit) | seed, doubling, Theorem A | seed, ordinary lemma [D, reviewed], Lemma Z |
| open hypotheses | MS0, MS1 (volume-uniform), MS2, **MS2′ without rigorous form**, MS3, MS4, Bałaban coordinates at every scale, conversion Poincaré → m_M (Euclidean [from memory] or Hamiltonian with ξ → ∞) | (H_Q) on infinitely many bridges + RG certificates of the rungs | (UV_{β\*}) and (MIDDLE_{β\*}) |
| large fields | in Dirichlet form (rarity insufficient) | — | only on average (Lemma T) |
| robustness of certificates | **high** (Holley–Stroock: factor e^{osc} per fibre [from memory]) | low | **low** (10⁻⁵–10⁻⁶ per site) |
| gluing to UV | needs the same fibration at all scales | **impossible**: bridges run to the infrared (`uv-bridge/` §3.4) | natural: UV only has to give the class on finite tori |

**Verdict [D for the logic, estimate for costs].** **B\*** has the simplest interfaces and fewest hypotheses: two contracts,
one scalar quantity, everything in finite volume, large fields only on average, and it reuses what is proved and reviewed.
**A** is less fragile but has more hypotheses and one hypothesis (MS2′) without a form; moreover it delivers a Poincaré
constant, not m_M. **Literal B** must be discarded as an architecture: the supercritical ladder serves to cover all β with a
finite seed, but in an architecture with RG each β is treated on its own with the ordinary lemma; its rungs with blocked
variables would cover only β ≲ 2 (five rungs: 1.5·r⁵ ≈ 1.94). **Recommendation:** adopt B\* as the definition of the interfaces and leave the
internal choice to the middle floor: Δ certificates by perturbation (fragile, Lemma T) **or** type-A tools in finite volume
converted into Δ by Lemma C (robust, but a slice gap and a trace are needed, on slices of physical side ≈ 8–11).

## 4. Where it can break (item 4), in order of risk

| # | hypothesis | risk | closest tool or proof | status |
|---|---|---|---|---|
| R1 | (MIDDLE a): Δ ≤ ε₀ for **all** of 𝒞(u), u ∈ [u_UV, 2u_UV), on a torus of physical side ≤ Λ_M | highest | it is the crossover = Sussman–Alpöge BI; RG prototype of `crossover-rg/` (< 1 % in 1–3 years [estimate]); Lemma C + type-A tools (`many-scale/`, `hamiltonian/`, `large-fields/`, `ir-window/`) | [C], no small parameter |
| R2 | a certification method for Δ of non-nearest-neighbour actions (non-TM remainder ≥ 0.6 per site) | very high | seed methods (transfer matrix only, Wilson); Lemma T (7.3·10⁻⁶); Lemma S (TM remainders only) | ≥ 4.9 orders missing |
| R3 | (UV_{β\*}) with explicit constants, factor-2 steps, kernel K1–K3, down to u_UV ≈ 0.3–0.7, uniform in β | high | Bałaban [from memory]; Sussman–Alpöge YM3_I/YM3_alt (L > 2.13·10¹⁹, qualitative constants, not vetted) [via `sa-3d/`]; `hess-lemma/` (λ ≤ 8/129², linear section) [via `paper-ff/` §6] | qualitative |
| R4 | centre φ_u of the class close to the RT (multi-plaquette part included) | high | `rt2d.py` (2D: heat kernel exact); `two-scale/` §4.2 (blocked plaquette marginal ≈ heat kernel within a few % [N]); bases of `crossover-rg/` | unknown in 3D |
| R5 | (MIDDLE b): Wilson at β ∈ (1.80; β\*] (up to 13.3 if u_UV = 0.3; 40 if 0.1) | high | same as R1; the supercritical ladder does not help (infrared bridges) | [C] |
| R6 | large fields (C4): 3p·R_∞ ≪ tolerance, uniform in β | medium (in B\*), high (in A) | Lemma T [D]; chessboard for negative fine plaquettes at β ≥ 74 (`z2-backgrounds/` §2.1 [D-inher., not reviewed]); `chessboard-largefield/`; weight e^{−c/t} of holonomies | rarity suffices in B\* |
| R7 | tori: K1–K4 on tori with sides divisible by 2^K, cubic symmetry, twists (if FF) | medium-low | Lemma Z [D]; exact marginals avoid ω | definitional |
| R8 | cells in u (and in the class parameters): certificates only at single points | medium-low | convexity interpolation of `band-grid*/` (reviewed) | existing technique |
| R9 | seed, doubling, ordinary lemma | low | [cert] reviewed, [D-inher.] reviewed | done |

Comments. R1 and R5 are the same difficulty (non-perturbative gap at physical size O(1)), in two families. R2 is separable:
even a true R1 would be uncertifiable without a method for non-nearest-neighbour actions, unless one goes through Lemma C. R3
is not only "making constants explicit": the blocking factor 2 and exact Z preservation must be rechecked in the proofs.

## 5. The continuum (item 5)
`continuum/` proves C1–C3 **given** control of γ (C1: ∫(γ−1)₊ds/s < ∞; C2: S1-phys(c) on the bridges; C3: Γ ≤ 1 + c/s plus
multiplicity). The architecture adds [D | UV, MIDDLE]:
1. **The conclusion of C1–C3 without hypotheses on γ:** m/g² > min{0.0336; c(ε₀)/Λ_M} for every β ≥ 1.5 and every square
   slice M ≥ n(β) (Theorem 2). The uniform physical gap on the lattice follows directly from the fixed physical size of the
   certificate.
2. **S1-phys neither follows nor is needed:** it is a monotonicity statement for Δ along the bridges of the supercritical
   ladder, which the architecture does not use. Answer to "is it enough for S1-phys?": it is enough for the **consequence**
   of S1-phys (Theorem C2), not for S1-phys.
3. **The continuum gap needs more [C + from memory]:** (a) UV compactness of the Schwinger functions of smeared gauge-invariant
   observables (Bałaban, Sussman–Alpöge: the same source as the UV floor, but in a stronger form than mere membership in 𝒞(u)
   on small tori); (b) a limit lemma: the (subsequential) limit of |⟨AΩ, (T^τ − P_Ω)BΩ⟩| ≤ ‖AΩ‖‖BΩ‖e^{−mτ} with uniform m/g²
   gives, after Osterwalder–Schrader reconstruction, a gap ≥ m/g² on the generated cyclic subspace [from memory, standard, to
   be written]; (c) volume: Theorem 1 holds for every M ≥ n(β), hence also along sequences of growing physical volumes. **It
   does not give** uniqueness of the limit, non-triviality, Wightman axioms.

## 6. To be reconciled with `middle-floor/` (and with `large-fields/`, `ir-window/`, `hamiltonian/`)
`middle-floor/` did not exist at delivery time; reconcile with its prompt (`prompts/MID-piano-medio-opus.md`):
1. **Landing:** the MID prompt asks whether the middle floor "ends at β_eff ∈ [1.5; 1.8] inside the band". By §2 the blocked
   theory at u ≈ 2.2–2.7 is not Wilson (O(1) relative distance; ≥ 4.9 orders beyond the Δ tolerance): **the seed band is not
   reusable as the final floor**; one needs a seed for the reference family φ_u (heat-kernel action or another class function
   with positive character coefficients: the transfer-matrix tools of `seed-reimpl/` apply [estimate]) **plus** the Lemma T
   budget, **or** the Lemma C route.
2. **"Wilson + a few corrections":** the class must be centred on the RT, not on Wilson; the norm is small-field with large
   fields on average (C3–C4).
3. **Quantities and volumes:** the middle floor delivers Δ on tori (n_M, 2n_M) of physical side ≤ Λ_M; trace, gap,
   multiplicity and Poincaré stay internal.
4. **Coverage of Wilson on (1.80; β\*]** (MIDDLE b), easily forgotten.
5. **Block kernel** with K1–K3 (K4 if FF defects are used), identical in UV and in the middle floor.
6. For `large-fields/` and `ir-window/`: in B\* large fields enter only through 3p·R_∞ (Lemma T); MS2′ is needed only if the
   middle floor uses type-A tools. For `hamiltonian/`: a Hamiltonian slice gap at fixed physical size is exactly the kind of
   input of Lemma C, but for the **isotropic** transfer matrix (ξ = 1); the passage ξ → ∞ ↔ ξ = 1 remains to be done.

## 7. What is NOT verified; files; reproduction
- No referee. Lemma Z, Theorems 1–2, Lemma T and Lemma C are short proofs written here (Theorem 1 is the application of the
  ordinary lemma of `paper-ff/`, reviewed). (UV_{β\*}), (MIDDLE_{β\*}), (BI_Λ) are open hypotheses [C]. The definition of 𝒞(u)
  is a proposal: it has been checked only insofar as Lemma T needs it. The limit passage of §5.3(b) and the Holley–Stroock
  statement are [from memory]. Bałaban and Sussman–Alpöge [from memory / via `sa-3d/`].
- `rt2d.py`: 2D model in 80-digit decimal arithmetic, minima and oscillations on a 400-angle grid (no intervals); the estimate
  q ≈ 1/4 in 3D is dimensional; the 2D ↔ 3D comparison (relative 0.20–0.27 versus 0.27–0.41) is qualitative, with different
  norms.
- Files: `assembly.py` → `out/assembly.txt` (constants of Theorem 1, tolerances of Lemma T, step counting, ladder/chain
  comparison); `rt2d.py` → `out/rt2d.txt` (exact 2D model).
- Reproduction (from the root, < 10 s, < 0.1 GB):
```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
nice -n 10 .venv/bin/python -B architecture/assembly.py > architecture/out/assembly.txt
nice -n 10 .venv/bin/python -B architecture/rt2d.py     > architecture/out/rt2d.txt
```
