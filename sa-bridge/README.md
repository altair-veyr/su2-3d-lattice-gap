# sa-bridge — Il nucleo (C) e i risultati YM3 di Sussman–Alpöge: ponte condizionale

> **Nota del referee (RSB, GPT, 12 dic): corretto con correzioni, come implicazione condizionale** (`review-sa-bridge/`, verificato sui manoscritti). Confermati il dizionario dei settori, il telescopio e i fattori 9 e 2 dedotti da AS(4). Correzioni: il difetto X_K di BM usa il fattore L; la maggiorazione periodica di (M4)(ii) contiene anche K^{p₀}. Il limite sotto soglia dà m/g² > 0,306/ℓ* lungo il raffinamento; per tutti i β grandi BL(1) e il raddoppio danno condizionalmente una stima uniforme con un diverso tetto di taglia. Aperti: (Hess), il confronto sui box twistati, l'input non perturbativo BI/P3.

> **Referee note (RSB, GPT, 12 Dec): correct with corrections, as a conditional implication.** Sector dictionary, telescope and the factors 9 and 2 from AS(4) verified; BM's X_K uses the factor L; (M4)(ii) also contains K^{p₀}. Open: (Hess), the twisted-box comparison, BI/P3.


*12 dicembre 2026. Solo analisi (nessun calcolo). **Stato di review: non rivisto.***

**Etichette.** [L] letto nella fonte locale, con riga; [A] affermato da Sussman–Alpöge (SA), non verificato; [D] dedotto qui,
elementare; [D|SA] dedotto qui **assumendo** gli enunciati [A]; [N] numerico; [S] modello; [aperto].
**Fonti.** `sa-3d/src/YM3_II.tex` (HEAD del 27 nov, righe citate come r.), `YM3_supplement.tex`, `YM3_main.tex`, `README.md`;
nomi «AS, BH, BI, BK, BL, BM, BN» dalla numerazione di `YMM2.txt` (commit 52cee13), con l'etichetta LaTeX corrispondente in HEAD.
Le fonti sono di terzi: qui solo parafrasi e rimandi.

**Avvertenza sulle fonti [L].** Il README del repository SA (r.1) dichiara il materiale «written largely by LLM» e non
verificato. In `YM3_supplement.tex` lo stesso Teor. C-366-4 (AS) è declassato a «Detailed sketch» (r.27396), con il pavimento
sui box misti e il confronto fra due cutoff indicati come obiettivi finché (Hess) non è dimostrata; BM(5) è uno sketch
(r.37215), BM(6) resta teorema (r.37216). `YM3_main.tex` r.324–325 lascia il gap aperto.

## 0. Esito in breve
1. **Sì, sono gli stessi oggetti [L+D].** I rapporti r_K[z] = Z[z]/Z[0] di SA, per le classi «elettriche» z = (k,0)_μ, sono i
   nostri Z_k/Z₀; il nostro p₀ è il loro peso di settore w^{[μ]}_{00,0}; il nostro Δ(n;β) è il loro X(n) = D₂(n); la nostra
   ℓ = 4n/β è 4t, t = N/β = s/b. Stessa azione di Wilson (A_η, r.17725; `sa-3d/interface.md` punto 1).
2. **Il confronto delle normalizzazioni è esattamente ciò che AS(4) afferma [A].** Sotto (Hess), su un box misto, la differenza
   fra due cutoff consecutivi di log Z^z è un termine di volume **comune a tutte le classi** più un errore C·L^{−K/10}; nei
   rapporti fra classi e nelle combinazioni bilanciate in volume il termine comune si cancella esattamente.
3. **Teorema ponte [D|SA] (§2).** Con (Hess) e AS(3)–(4): lungo n_K = L^{m+K}, β_K = L^K b, Δ, F_k = −log(Z_k/Z₀) sui tre
   tori, W e Δ⁰ convergono (Δ e F_k con coda geometrica, uniformemente per b in un compatto). Questo è **P2 con tasso**. Allora
   P3 in un solo punto (Δ_∞(t*) < 1/20) dà il gap uniforme lungo la successione di SA, m/g² > 0,306/ℓ*.
4. **Ma non guadagniamo nulla su P3, e il nostro criterio è più esigente del loro [D|SA].** P3 è la loro BI («an additional
   input», YM3_II r.26094–26096); il loro criterio in e ≤ 0,069 è implicato dal nostro X < 1/20 (e ≤ X). Il seme/raddoppio non
   aggiunge forza; i nostri numeri sono **evidenza [N/S]** per P3, non una prova, e i certificati grossi non vi entrano.
5. **Verdetto.** Un enunciato «gap 3D uniforme ⇐ [(Hess) + costruzione UV di SA] + P3» è formulabile e corretto come
   implicazione; le ipotesi SA sono bozze LLM non verificate, (Hess) è dichiaratamente aperta, e P3 è il contenuto non
   perturbativo intero.

## 1. Enunciati di SA (parafrasi, con riferimenti)
**Notazione [L]** (YM3_II §C-366, r.17719–17754). Classi n = (n₁₂,n₁₃,n₂₃) ∈ ℤ₂³; Z[n] con segni −1 su una colonna di plaquette per
piano twistato; r[n] = Z[n]/Z[0]; con tempo μ, n = (k,m)_μ, k parte elettrica. F₀ = log Z[0], P(β) = inf F₀/|N|, eccesso
δ = F₀ − |N|P ≥ 0; D₂(l) = 8F₀(l³) − F₀((2l)³), e(l) = 2F₀(l,2l,2l) − F₀((2l)³). Cutoff a_K = L^{−K}, L dispari ≥ 13, β = L^K b
(b = etichetta). **Box misto per z** (r.17747): lati in L^ℤ ∪ 2L^ℤ e ogni piano twistato di z ha un lato in L^ℤ. Un box di
classe z è un settore di centro di un toro periodico di copertura (r.18553, ultima frase).

**(Hess)** [ipotesi, r.17913–17947]. Per ogni box misto, immersione in un toro di copertura, livello della catena di piccolo campo
e fondo ammesso: l'integrando di fluttuazione completo (interazione, Jacobiano, tutto) è liscio e strettamente convesso sul
dominio di piccolo campo raddoppiato (Hessiano ≥ c₋), con Hessiano a decadimento esponenziale (≤ c₊) e gradiente in 0 ≤ g₀,
costanti uniformi in cutoff, fondi, immersioni ed etichette in compatti; stessi limiti per i confronti fra cutoff consecutivi.
SA dicono esplicitamente che la stima gaussiana non basta (r.17967–17975).

**(Flux-window)** [ipotesi, r.17950–17965]. Per una finestra F invariante per flip (Passo 11 della prova di AS), su cubi ℓ = 2L^m
con t = ℓ/b ≤ t₀, a ogni cutoff: Z_K[0;F] ≤ C₂ t Z_K[0] e Z_K[n;1−F] ≤ ε_F t Z_K[0] per la classe a un piano.

**AS = Teor. C-366-4 «Uniformly in the cutoff, and the limit»** (r.17977–18040; in testa, r.17979–17981, l'elenco delle clausole
che usano (Hess) o (Flux-window)).
- **AS(1) Finestra** (r.17984) [A, senza (Hess)]: e^{−2bL^{2K}(…)} ≤ r_K[n] < 1; δ⁰_K ≥ 0; δ⁰_K ≤ 2C|s| per etichette in un
  compatto e lati ≥ s_min; **traccia periodica** Tr T_m^{t/a_K}/‖T₀‖^{t/a_K} ≤ e^{2C t l₁ l₂}, uniforme in K. Da qui le stime
  uniformi che il nostro «primo lemma» di `compactness-argument/` richiede (costante B).
- **AS(2) Pavimento** (r.17987) [A; (a) sotto (Hess)]: su box misti log Z^z_K − |s|p_∞ ≥ −C(s,b), quindi inf_K r_K[z] > 0;
  (b),(c) estensioni a un piano twistato e ai lati in 2L^ℤ; i pesi della miscela convergono.
- **AS(3) Limite** (r.17990–17999) [A; parti continue sotto (Hess)]: per ogni classe esiste v_z continua su (0,∞)³ con
  ρ^z(N_j,β_j) → v_z(τ) **lungo ogni successione** β_j → ∞, N_j/β_j → τ; livelli E_i^{K,m,e} convergenti; operatore limite H_{l,m}
  con tracce finite; formula w_{e,m}(s/b) = Tr(P_e e^{−s_μH_{l,m}})/Tr e^{−s_μH_{l,0}}; δ⁰_K converge su ogni box a lati L-adici;
  D(t), δ(t) continue.
- **AS(4) Due cutoff consecutivi** (r.18001) [A, sotto (Hess)]: su box s misto per z, per b in un compatto J e K ≥ K₀,
  |log Z^z_{K+1} − log Z^z_K − (|s|/ℓ³)Δ_K[ℓ,b]| ≤ C L^{−K/10}, dove Δ_K[ℓ,b] = log Z_{K+1,ℓ} − log Z_{K,ℓ} sul cubo di
  riferimento ℓ ∈ 2L^ℤ; quindi |log(Z^z/Z^{z'}) − log(V_z/V_{z'})| ≤ C′L^{−K/10}. Sui lati in 2L^ℤ: convergenza senza tasso.
  Segue una forma uniforme nell'etichetta per b ≥ b_♯.
- **AS(5) Cubi piccoli** (r.18004) [A; (a),(d) sotto (Flux-window)]: r_K[n] ≤ C_□ t per t ≤ t₀; v_z(t,t,t)/t → 0,10868,
  0,08251, 0,07574 (uno, due, tre piani); per t ≤ t₁: r₁ ≤ 1/5, δ⁰ ≥ log(5/2) e e ≤ 0,069 fallisce. **I twist sono soppressi
  nei box fisicamente piccoli**: coerente col nostro bordo inferiore ℓ_U.

**Il meccanismo: (M4)(ii)** (r.26292) [A, senza (Hess)]: sul toro ℓ = 2L^m, |log Z_{K+1,ℓ} − log Z_{K,ℓ} − 𝔎_K(ℓ,b)| ≤ 𝔬_K ≤
C_bf ℓ³ K^{p₀} L^{−K/10}, con 𝔎_K **somma di costanti di vuoto locali**. Lemma di stabilità a etichetta fissa (r.17762):
errori ℓ³(C + 9/2·log b) su log Z, e densità di vuoto di due tori uguali a meno di un errore esponenziale nella taglia.

**BH = thm:one** (r.25130; criterio r.25122) [A]: a β fisso, e(l) ≤ x₀ ≤ 0,069 ⇒ stato di Gibbs periodico unico, legge d'area,
convergenza esponenziale lungo i raddoppi. **thm:crit** (r.25185): X(l) = e + 2d₂ + 4d₁ (il nostro telescopio); X(l₀) ≤ 1/20
(il nostro criterio) implica il loro; e(l) < 0,0740538 basta per e, X → 0 lungo i raddoppi.
**BI = Def. C-361-2** (r.26143): per ogni K ≥ K₀, e(l_K) ≤ x₀ a β = L^K b, l_K = ℓ₀/(2a_K) (taglia fisica fissa).
**BK = C-361-3** (r.26157) [A]: sotto BI, a quell'etichetta: limite unico, vuoto unico, Wightman, **gap** spec H ⊂ {0} ∪ [m_*,∞)
(punto (3), r.26198), legge d'area. **BL = C-361-4** (r.26211) [A]: BI a una etichetta ⇒ per ogni β ≥ β₀ esiste l ≤ C₊β con
δ(l³) ≤ 0,008625 (cioè la nostra (C) in forma δ), e BI a tutte le etichette.
**BM = C-361-5** (r.26233) [A]: (1) X_K converge con margine esplicito η_K ≤ C K^{p₀}L^{−K/10}; (4) BI ⇔ X_∞(b,ℓ) < y₀ per qualche ℓ ⇔
X_∞ → 0; (5) sotto (Hess) e_K converge con coda geometrica; (6) senza (Hess): δ_K(ℓ) → δ_∞(t) uniformemente sui compatti di
etichette, con dicotomia: δ_∞ ≥ 0,008625 ovunque, oppure δ_∞(t₀) < 0,008625 in un punto e allora decadimento esponenziale per
t ≥ 2t₀, e questo secondo caso equivale a BI; (7) le soglie esplicite richiedono L > 2,13·10¹⁹ e cubi con più di 10^{1,42·10¹¹}
siti per lato. **BN = C-361-6(1)** (r.26256): 0 ≤ e ≤ D₂ ≤ 8δ, δ ≤ D₂.

## 2. Il ponte
**Dizionario [L+D].** Nel nostro telescopio n³ → n×2n×n → 2n×2n×n → (2n)³ (pesi 8, 4, 2) il tempo di ogni toro è la
direzione che si raddoppia, di lato n. Allora Z_k/Z₀ = r[(k,0)_μ], p₀ = w^{[μ]}_{00,0}, e per la parte neutra
d⁰ = 2 log Tr(P₀T^M) − log Tr(P₀T^{2M}) (normalizzata al vuoto) = 𝖽(M) + 2 log p₀(M) − log p₀(2M), con 𝖽(M) = 2F₀(M) − F₀(2M)
sulla stessa fetta [D]. Quindi W e Δ⁰ sono funzioni di rapporti di settore e di combinazioni di F₀ bilanciate in volume.

**Teorema ponte [D|SA].** Si assumano (M4) (costruzione UV di SA) e, sotto (Hess), AS(3)–(4). Fissati b > 0, m ∈ ℤ, sia
n_K = L^{m+K}, β_K = L^K b, quindi t = L^m/b e ℓ = 4t fissi.
- **(a) P2 con tasso.** Δ(n_K;β_K) → Δ_∞(t) con |Δ_{K+1} − Δ_K| ≤ 9C L^{−K/10} per K ≥ K₀, uniformemente per b in un compatto;
  F_k sui tre tori: |F_{k,K+1} − F_{k,K}| ≤ 2C L^{−K/10}; quindi W_K → W_∞(t). Δ⁰_K → Δ⁰_∞(t) (AS(3); una classe del secondo toro
  raddoppiato non è mista, quindi lì senza tasso). Il limite dipende solo da t.
- **(b) Gap lungo la successione.** Se Δ_∞(t*) < 1/20 (per esempio W_∞(t*) < 0,0459 e Δ⁰_∞(t*) < 0,004), con b = L^m/t* vale
  Δ(n_K;β_K) < 1/20 per K ≥ K₁, e il nostro lemma di raddoppio dà m/g² > 0,306/ℓ*, ℓ* = 4t*, uniforme in K. Inoltre e ≤ Δ
  (BN(1)) dà BI[b, 2L^m, K₁; 0,05], quindi anche BK e BL.
- **(c) (C) letterale** (ogni β grande): basta Δ_∞ < 1/20 su tutto [t₁, Lt₁], con Λ = 4Lt₁, enorme dato BM(7); oppure BL(1).

*Prova.* (a) Cubi s = (L^m)³ e 2s hanno lati in L^ℤ ∪ 2L^ℤ, quindi sono misti per la classe 0; in D₂ = 8 log Z(s) − log Z(2s) i
termini di volume (|s|/ℓ³)Δ_K si cancellano perché |2s| = 8|s|, e restano 8C + C. Il lato temporale n ∈ L^ℤ rende misti per
ogni classe temporale i tre tori, e si usa la seconda frase di AS(4). La dipendenza solo da t segue dalla dilatazione
Z_K(s;b) = Z_{K−j}(L^js;L^jb) (r.17745); la continuità in t dalla convergenza uniforme su compatti. (b) Lemma di raddoppio
[D, rivisto] (`scale-question/`). (c) Si scrive β = L^K b con b ∈ [b₀, Lb₀) e si sceglie m con t ∈ [t₁, Lt₁]. ∎

**Perché lì funziona il confronto delle normalizzazioni [A + lettura D].**
(1) Il gruppo di rinormalizzazione di Bałaban identifica **esattamente** la parte estensiva dell'incremento fra cutoff come
somma di costanti di vuoto locali (𝔎_K, (M4)(ii)). Ha la stessa densità in ogni box e, tramite la copertura, in ogni classe di
un box misto: il box twistato è il settore dei campi di un toro periodico fissati da traslazioni seguite da un cambio di segno,
dove valgono gli stessi controtermini locali. Nelle combinazioni bilanciate (D₂, e, log r_z) si cancella **esattamente**.
(2) Il resto è limitato dal volume **fisico** ℓ³ per un fattore sommabile K^{p₀}L^{−K/10}. In 3D la teoria è
superrinormalizzabile: l'accoppiamento adimensionale al cutoff, circa a_K/b, decresce geometricamente. L'errore è di volume,
ma di volume fisico fisso, non di volume reticolare.
(3) La dipendenza dal settore è nei termini non locali, controllati dal decadimento di piccolo campo di (Hess)
(C|s|L^{3(K−i)}e^{−c s_min L^{K−i}}, r.17943). Le nostre dieci strade confrontavano azioni a due cutoff con disuguaglianze
(decimazione, interpolazione, flusso) senza l'identificazione locale esatta del termine estensivo, quindi l'errore restava
proporzionale a (ℓ/a)³. Il pezzo mancante è **l'intero RG di Bałaban** sui fibrati twistati, non un lemma breve.

**Senza (Hess) [D|SA].** Resta BM(6): δ_K(ℓ) → δ_∞(t) su ℓ ∈ 2L^ℤ. Poiché Δ ≤ 8δ, P3 nella forma δ_∞(t*) < 1/160 = 0,00625 basta
per il nostro lemma. Il criterio di SA, δ_∞(t₀) < 0,008625, è però meno esigente.

| criterio (limite del continuo) | soglia | ipotesi SA | relazione |
|---|---|---|---|
| nostro, X_∞ = Δ_∞ | < 1/20 | (Hess) | implica la riga 4 (e ≤ X) |
| nostro via δ | δ_∞ < 0,00625 | nessuna oltre (M4) | implica la riga 3 |
| SA BM(6)/BL | δ_∞ < 0,008625 | nessuna oltre (M4) | ⇔ BI |
| SA BM(5)/BI | e_∞ < 0,069 (margine Q_K) | (Hess) | ⇒ BK |

## 3. Che cosa manca ancora per il gap SU(2) 3D uniforme
**(i) Ipotesi SA non dimostrate.** (Hess), indispensabile per AS(2)(a), (3) nel continuo, (4), BM(5) e quindi per il nostro
P2 su Δ, F_k, W, Δ⁰: è il caso interagente sul toro di copertura con fondi twistati. Nota: su un fondo piatto twistato due
olonomie anticommutanti non lasciano modi costanti, al contrario del fondo periodico (`lit-balaban-twist/`). Il nostro
`constrained-hessian/` [D, rivisto] è solo l'analogo gaussiano a b = 2. Poi l'intera costruzione UV ((M4), Teor. YMM1:D),
affermata ma non verificata (bozze LLM). Costanti C, K₀ non esplicite; la forma esplicita (BM(1),(7)) richiede L > 2,13·10¹⁹.
(Flux-window) **non serve** al ponte: entra solo per v_z < 1 stretto e per i cubi piccoli. BI stessa non è dimostrata da SA.
**(ii) P3 [aperto].** P3 (Δ_∞(t*) < 1/20, o W_∞ < 0,0459 e Δ⁰_∞ < 0,004) è la BI di SA in altra veste: per la dicotomia
BM(6) equivale al confinamento non perturbativo nel continuo. I nostri numeri: a n = 6, ℓ_m = 8, W ≈ 0,031 (stima superiore
0,041) [N]; Δ⁰ ≈ 2·10⁻⁴ [S]; quindi Δ ≲ 0,041 < 1/20 ed e ≤ Δ < 0,069 [N/S]. I pesi dei twist a taglia fissa si stabilizzano fra
n = 4, 6, 8 (κ ≈ 1) [N] (`coverage-map/` §§3–5, `nucleus-state/` §4). È **evidenza a favore di P3**, non una prova: n finito,
nessun tasso con costanti esplicite, W incompleto (mancano G3, G4), N non misurato. I certificati di `coarse-cert/` (n = 2,
β = 0,6129 e 0,6667) sono **lontani dal limite** e non entrano in P3. Con le soglie esplicite di SA, nessun certificato su
reticoli praticabili può entrare: per BM(7) servirebbero più di 10^{152} siti per lato solo per il margine.
**(iii) Finestra intermedia di β.** Per il gap del **continuo** è irrilevante: conta solo K → ∞ lungo un'etichetta, e BL
trasporta alle altre. Per un gap a **ogni β reticolare** resta scoperto (1,80, β₀): β₀ di BL(1) non è esplicito, e il seme
certificato copre solo [1,50, 1,80].

## 4. Verdetto onesto e domande a Sussman–Alpöge
**Formulabile [D|SA]:** *se (M4) e (Hess) valgono, e quindi AS(3)–(4), e se Δ_∞(t*) < 1/20 a una taglia (P3), allora Wilson SU(2)
3D ha un gap uniforme nel cutoff lungo le successioni di SA, m/g² > 0,306/ℓ*, e (via BI, BK, BL) un continuo con vuoto unico e gap.*
**Forza delle ipotesi:** bassa per ora. Sono bozze scritte da LLM, dichiarate non verificate; (Hess) è un'ipotesi esplicita, e
nel supplemento AS è uno sketch; nessuna verifica umana o Lean della parte 3D twistata. **Il contributo del nostro
seme/raddoppio è nullo in questo quadro:** il criterio di SA (e ≤ 0,069) è meno esigente del nostro (X < 1/20). Il valore del ponte
è diagnostico: se SA hanno ragione, l'ostacolo comune alle nostre dieci strade è superato dal RG di Bałaban con copertura, e
resta P3 = BI, per cui abbiamo dati numerici.

**Domande da porre:**
1. Stato e strategia di (Hess) sui box misti twistati, in particolare per i fondi con olonomie anticommutanti.
2. La convergenza di δ⁰_K su box L-adici non misti (per esempio cubi 4L^m) è uniforme nell'etichetta, con limite funzione di
   s/b soltanto? Darebbe P2 su D₂ senza (Hess).
3. La clausola «lungo ogni successione» di AS(3) vale anche fuori dalle successioni L-adiche? Con quale argomento?
4. Esiste una versione delle soglie con L moderato (per esempio 3) e costanti esplicite, o L > 10¹⁹ è intrinseco?
5. Hanno evidenza per BI (e_∞(t) < 0,069 a t = O(1))? Possiamo offrire i nostri dati MC su W e Δ⁰ a ℓ_m ≈ 8 (`coverage-map/`).

---

## English version

# sa-bridge — The core (C) and the Sussman–Alpöge YM3 results: a conditional bridge

*12 December 2026. Analysis only (no computation). **Review status: not reviewed.***

**Labels.** [L] read in the local source, with line; [A] asserted by Sussman–Alpöge (SA), not verified; [D] deduced here,
elementary; [D|SA] deduced here **assuming** the [A] statements; [N] numerical; [S] model; [open].
**Sources.** `sa-3d/src/YM3_II.tex` (HEAD of 27 Nov, lines cited as l.), `YM3_supplement.tex`, `YM3_main.tex`, `README.md`;
the names "AS, BH, BI, BK, BL, BM, BN" follow the numbering of `YMM2.txt` (commit 52cee13), with the matching LaTeX label in HEAD.
The sources belong to third parties: only paraphrases and pointers here.

**Caveat on the sources [L].** The SA repository README (l.1) says the material is "written largely by LLM" and not vetted.
In `YM3_supplement.tex` the same Thm. C-366-4 (AS) is downgraded to a "Detailed sketch" (l.27396): the mixed-box floor and
the two-cutoff comparison are listed as targets until (Hess) is proved. BM(5) is a sketch (l.37215); BM(6) remains a theorem
(l.37216). `YM3_main.tex` l.324–325 leaves the gap open.

## 0. In brief
1. **Yes, they are the same objects [L+D].** SA's ratios r_K[z] = Z[z]/Z[0] for the "electric" classes z = (k,0)_μ are our
   Z_k/Z₀; our p₀ is their sector weight w^{[μ]}_{00,0}; our Δ(n;β) is their X(n) = D₂(n); our ℓ = 4n/β is 4t, t = N/β = s/b.
   Same Wilson action (A_η, l.17725; `sa-3d/interface.md` item 1).
2. **The comparison of normalizations is exactly what AS(4) asserts [A].** Under (Hess), on a mixed box, the difference of
   log Z^z between two consecutive cutoffs is a volume term **common to all classes** plus an error C·L^{−K/10}. The common term
   cancels exactly in class ratios and in volume-balanced combinations.
3. **Bridge theorem [D|SA] (§2).** With (Hess) and AS(3)–(4), along n_K = L^{m+K}, β_K = L^K b, the quantities Δ,
   F_k = −log(Z_k/Z₀) on the three tori, W and Δ⁰ converge. Δ and F_k converge with a geometric tail, uniformly for b in a
   compact set. This is **P2 with a rate**. Then P3 at a single point (Δ_∞(t*) < 1/20) gives the uniform gap along the SA
   sequence, m/g² > 0.306/ℓ*.
4. **But we gain nothing on P3, and our criterion is stricter than theirs [D|SA].** P3 is their BI ("an additional input",
   YM3_II l.26094–26096). Their criterion e ≤ 0.069 is implied by our X < 1/20 (e ≤ X). The seed/doubling adds no strength.
   Our numbers are **evidence [N/S]** for P3, not a proof, and the coarse certificates do not enter it.
5. **Verdict.** A statement "uniform 3D gap ⇐ [(Hess) + SA's UV construction] + P3" can be formulated and is correct as an
   implication. The SA hypotheses are unverified LLM drafts, (Hess) is explicitly open, and P3 is the entire non-perturbative
   content.

## 1. SA statements (paraphrased, with references)
**Notation [L]** (YM3_II §C-366, l.17719–17754). Classes n = (n₁₂,n₁₃,n₂₃) ∈ ℤ₂³; Z[n] has signs −1 on one column of plaquettes per
twisted plane; r[n] = Z[n]/Z[0]; with time μ, n = (k,m)_μ, where k is the electric part. F₀ = log Z[0], P(β) = inf F₀/|N|, excess
δ = F₀ − |N|P ≥ 0; D₂(l) = 8F₀(l³) − F₀((2l)³), e(l) = 2F₀(l,2l,2l) − F₀((2l)³). Cutoffs a_K = L^{−K}, L odd ≥ 13, β = L^K b
(b = label). **Mixed box for z** (l.17747): sides in L^ℤ ∪ 2L^ℤ, and each twisted plane of z has a side in L^ℤ. A box of class
z is a centre sector of a periodic covering torus (l.18553, last sentence).

**(Hess)** [hypothesis, l.17913–17947]. Take any mixed box, embedding in a covering torus, level of the small-field chain and
admitted background. The full fluctuation integrand (interaction, Jacobian, everything) is smooth and strictly convex on the
doubled small-field domain (Hessian ≥ c₋), with an exponentially decaying Hessian (≤ c₊) and gradient at 0 at most g₀. The
constants are uniform in cutoffs, backgrounds, embeddings and labels in compact sets, and the same bounds hold for the
comparisons between consecutive cutoffs. SA state explicitly that the Gaussian estimate does not suffice (l.17967–17975).

**(Flux-window)** [hypothesis, l.17950–17965]. For a flip-invariant window F (Step 11 of the proof of AS), on cubes
ℓ = 2L^m with t = ℓ/b ≤ t₀, at every cutoff: Z_K[0;F] ≤ C₂ t Z_K[0] and Z_K[n;1−F] ≤ ε_F t Z_K[0] for the one-plane class.

**AS = Thm. C-366-4, "Uniformly in the cutoff, and the limit"** (l.17977–18040). Its head, l.17979–17981, lists the clauses
that use (Hess) or (Flux-window).
- **AS(1) Window** (l.17984) [A, without (Hess)]: e^{−2bL^{2K}(…)} ≤ r_K[n] < 1; δ⁰_K ≥ 0; δ⁰_K ≤ 2C|s| for labels in a compact
  set and sides ≥ s_min; **periodic trace** Tr T_m^{t/a_K}/‖T₀‖^{t/a_K} ≤ e^{2C t l₁ l₂}, uniform in K. These are the uniform
  bounds that our "first lemma" in `compactness-argument/` needs (constant B).
- **AS(2) Floor** (l.17987) [A; (a) under (Hess)]: on mixed boxes log Z^z_K − |s|p_∞ ≥ −C(s,b), hence inf_K r_K[z] > 0.
  Parts (b), (c) extend this to one twisted plane and to sides in 2L^ℤ; the weights of the mixture converge.
- **AS(3) Limit** (l.17990–17999) [A; continuum parts under (Hess)]: for every class there is a continuous v_z on (0,∞)³ with
  ρ^z(N_j,β_j) → v_z(τ) **along every sequence** β_j → ∞, N_j/β_j → τ. The levels E_i^{K,m,e} converge, and the limit operator
  H_{l,m} has finite traces. The formula w_{e,m}(s/b) = Tr(P_e e^{−s_μH_{l,m}})/Tr e^{−s_μH_{l,0}} holds. δ⁰_K converges on
  every box with L-adic sides, and D(t), δ(t) are continuous.
- **AS(4) Two consecutive cutoffs** (l.18001) [A, under (Hess)]: on a box s mixed for z, for b in a compact J and K ≥ K₀,
  |log Z^z_{K+1} − log Z^z_K − (|s|/ℓ³)Δ_K[ℓ,b]| ≤ C L^{−K/10}. Here Δ_K[ℓ,b] = log Z_{K+1,ℓ} − log Z_{K,ℓ} on the reference cube
  ℓ ∈ 2L^ℤ. Hence |log(Z^z/Z^{z'}) − log(V_z/V_{z'})| ≤ C′L^{−K/10}. On sides in 2L^ℤ there is convergence without a rate. A
  label-uniform form for b ≥ b_♯ follows.
- **AS(5) Small cubes** (l.18004) [A; (a),(d) under (Flux-window)]: r_K[n] ≤ C_□ t for t ≤ t₀; v_z(t,t,t)/t → 0.10868,
  0.08251, 0.07574 (one, two, three planes). For t ≤ t₁: r₁ ≤ 1/5, δ⁰ ≥ log(5/2), and e ≤ 0.069 fails. **Twists are suppressed
  in physically small boxes**, consistent with our lower edge ℓ_U.

**The mechanism: (M4)(ii)** (l.26292) [A, without (Hess)]: on the torus ℓ = 2L^m, |log Z_{K+1,ℓ} − log Z_{K,ℓ} − 𝔎_K(ℓ,b)| ≤ 𝔬_K ≤
C_bf ℓ³ K^{p₀} L^{−K/10}, where 𝔎_K is a **sum of local vacuum constants**. The stability lemma at fixed label (l.17762) gives
errors ℓ³(C + 9/2·log b) on log Z, and vacuum densities of two tori that agree up to an error exponentially small in the size.

**BH = thm:one** (l.25130; criterion l.25122) [A]: at fixed β, e(l) ≤ x₀ ≤ 0.069 ⇒ a unique periodic Gibbs state, an area law and
exponential convergence along doublings. **thm:crit** (l.25185): X(l) = e + 2d₂ + 4d₁ (our telescope). X(l₀) ≤ 1/20 (our
criterion) implies theirs, and e(l) < 0.0740538 suffices for e, X → 0 along doublings.
**BI = Def. C-361-2** (l.26143): for every K ≥ K₀, e(l_K) ≤ x₀ at β = L^K b, l_K = ℓ₀/(2a_K) (fixed physical size).
**BK = C-361-3** (l.26157) [A]: under BI, at that label: unique limit, unique vacuum, Wightman theory, **gap**
spec H ⊂ {0} ∪ [m_*,∞) (item (3), l.26198), area law. **BL = C-361-4** (l.26211) [A]: BI at one label ⇒ for every β ≥ β₀ there is
l ≤ C₊β with δ(l³) ≤ 0.008625 (our (C) in δ form), and BI holds at all labels.
**BM = C-361-5** (l.26233) [A]: (1) X_K converges with an explicit margin η_K ≤ C K^{p₀}L^{−K/10}. (4) BI ⇔ X_∞(b,ℓ) < y₀ for some ℓ
⇔ X_∞ → 0. (5) Under (Hess), e_K converges with a geometric tail. (6) Without (Hess): δ_K(ℓ) → δ_∞(t) uniformly on compact sets
of labels, with a dichotomy. Either δ_∞ ≥ 0.008625 everywhere, or δ_∞(t₀) < 0.008625 at one point, and then δ_∞ decays
exponentially for t ≥ 2t₀; this second case is equivalent to BI. (7) The explicit thresholds require L > 2.13·10¹⁹ and cubes
with more than 10^{1.42·10¹¹} sites per side. **BN = C-361-6(1)** (l.26256): 0 ≤ e ≤ D₂ ≤ 8δ, δ ≤ D₂.

## 2. The bridge
**Dictionary [L+D].** In our telescope n³ → n×2n×n → 2n×2n×n → (2n)³ (weights 8, 4, 2), the time of each torus is the direction
being doubled, of side n. Then Z_k/Z₀ = r[(k,0)_μ] and p₀ = w^{[μ]}_{00,0}. For the neutral part,
d⁰ = 2 log Tr(P₀T^M) − log Tr(P₀T^{2M}) (vacuum-normalised) = 𝖽(M) + 2 log p₀(M) − log p₀(2M), with 𝖽(M) = 2F₀(M) − F₀(2M) on
the same slice [D]. So W and Δ⁰ are functions of sector ratios and of volume-balanced combinations of F₀.

**Bridge theorem [D|SA].** Assume (M4) (SA's UV construction) and, under (Hess), AS(3)–(4). Fix b > 0 and m ∈ ℤ, and let
n_K = L^{m+K}, β_K = L^K b, so that t = L^m/b and ℓ = 4t are fixed.
- **(a) P2 with a rate.** Δ(n_K;β_K) → Δ_∞(t) with |Δ_{K+1} − Δ_K| ≤ 9C L^{−K/10} for K ≥ K₀, uniformly for b in a compact set.
  On the three tori, |F_{k,K+1} − F_{k,K}| ≤ 2C L^{−K/10}, hence W_K → W_∞(t). Δ⁰_K → Δ⁰_∞(t) by AS(3); one class on the
  doubled second torus is not mixed, so there the convergence has no rate. The limit depends on t only.
- **(b) Gap along the sequence.** If Δ_∞(t*) < 1/20 (e.g. W_∞(t*) < 0.0459 and Δ⁰_∞(t*) < 0.004), then with b = L^m/t* we get
  Δ(n_K;β_K) < 1/20 for K ≥ K₁. Our doubling lemma then gives m/g² > 0.306/ℓ*, ℓ* = 4t*, uniformly in K. Moreover e ≤ Δ
  (BN(1)) gives BI[b, 2L^m, K₁; 0.05], hence also BK and BL.
- **(c) Literal (C)** (every large β): Δ_∞ < 1/20 on all of [t₁, Lt₁] suffices, with Λ = 4Lt₁, which is huge given BM(7).
  Alternatively, use BL(1).

*Proof.* (a) The cubes s = (L^m)³ and 2s have sides in L^ℤ ∪ 2L^ℤ, so they are mixed for class 0. In D₂ = 8 log Z(s) − log Z(2s)
the volume terms (|s|/ℓ³)Δ_K cancel because |2s| = 8|s|, which leaves 8C + C. The time side n ∈ L^ℤ makes all three tori mixed
for every temporal class, and the second sentence of AS(4) applies. Dependence on t alone follows from the dilation
Z_K(s;b) = Z_{K−j}(L^js;L^jb) (l.17745); continuity in t follows from uniform convergence on compact sets. (b) Doubling lemma
[D, reviewed] (`scale-question/`). (c) Write β = L^K b with b ∈ [b₀, Lb₀) and choose m with t ∈ [t₁, Lt₁]. ∎

**Why the comparison of normalizations works there [A + reading D].**
(1) Bałaban's renormalization group identifies the extensive part of the increment between cutoffs **exactly** as a sum of
local vacuum constants (𝔎_K, (M4)(ii)). It has the same density in every box and, through the covering, in every class of a
mixed box: the twisted box is the sector of fields on a periodic torus fixed by translations followed by a sign change, where
the same local counterterms hold. It therefore cancels **exactly** in balanced combinations (D₂, e, log r_z).
(2) The remainder is bounded by the **physical** volume ℓ³ times a summable factor K^{p₀}L^{−K/10}. In 3D the theory is
superrenormalizable: the dimensionless coupling at the cutoff, about a_K/b, decreases geometrically. The error is a volume
error, but of fixed physical volume, not of lattice volume.
(3) The sector dependence sits in the non-local terms, controlled by the small-field decay in (Hess)
(C|s|L^{3(K−i)}e^{−c s_min L^{K−i}}, l.17943). Our ten routes compared actions at two cutoffs through inequalities
(decimation, interpolation, flow) without the exact local identification of the extensive term, so the error stayed
proportional to (ℓ/a)³. The missing piece is **Bałaban's full RG** on twisted bundles, not a short lemma.

**Without (Hess) [D|SA].** BM(6) remains: δ_K(ℓ) → δ_∞(t) on ℓ ∈ 2L^ℤ. Since Δ ≤ 8δ, P3 in the form δ_∞(t*) < 1/160 = 0.00625
suffices for our lemma. SA's criterion, δ_∞(t₀) < 0.008625, is however less demanding.

| criterion (continuum limit) | threshold | SA hypothesis | relation |
|---|---|---|---|
| ours, X_∞ = Δ_∞ | < 1/20 | (Hess) | implies row 4 (e ≤ X) |
| ours via δ | δ_∞ < 0.00625 | none beyond (M4) | implies row 3 |
| SA BM(6)/BL | δ_∞ < 0.008625 | none beyond (M4) | ⇔ BI |
| SA BM(5)/BI | e_∞ < 0.069 (margin Q_K) | (Hess) | ⇒ BK |

## 3. What is still missing for the uniform SU(2) 3D gap
**(i) Unproved SA hypotheses.** (Hess) is indispensable for AS(2)(a), the continuum parts of (3), for (4) and BM(5), and hence
for our P2 on Δ, F_k, W, Δ⁰. It is the interacting case on the covering torus with twisted backgrounds. Note that on a flat
twisted background two anticommuting holonomies leave no constant modes, unlike the periodic background
(`lit-balaban-twist/`). Our `constrained-hessian/` [D, reviewed] is only the Gaussian analogue at b = 2. Next comes the whole UV
construction ((M4), Thm. YMM1:D), asserted but not verified (LLM drafts). The constants C, K₀ are not explicit; the explicit
form (BM(1),(7)) requires L > 2.13·10¹⁹. (Flux-window) is **not needed** for the bridge: it enters only for strict v_z < 1 and
for the small cubes. SA do not prove BI itself.
**(ii) P3 [open].** P3 (Δ_∞(t*) < 1/20, or W_∞ < 0.0459 and Δ⁰_∞ < 0.004) is SA's BI in another guise: by the BM(6)
dichotomy it is equivalent to non-perturbative confinement in the continuum. Our numbers: at n = 6, ℓ_m = 8, W ≈ 0.031 (upper
estimate 0.041) [N]; Δ⁰ ≈ 2·10⁻⁴ [S]; so Δ ≲ 0.041 < 1/20 and e ≤ Δ < 0.069 [N/S]. Twist weights at fixed size stabilise
across n = 4, 6, 8 (κ ≈ 1) [N] (`coverage-map/` §§3–5, `nucleus-state/` §4). This is **evidence for P3**, not a proof: n is
finite, there is no rate with explicit constants, W is incomplete (G3, G4 missing), and N is not measured. The certificates in
`coarse-cert/` (n = 2, β = 0.6129 and 0.6667) are **far from the limit** and do not enter P3. With SA's explicit thresholds no
certificate on a practicable lattice can enter: by BM(7) the margin alone needs more than 10^{152} sites per side.
**(iii) Intermediate β window.** It is irrelevant for the **continuum** gap: only K → ∞ along one label matters, and BL
transports to the other labels. For a gap at **every lattice β**, (1.80, β₀) remains uncovered: β₀ of BL(1) is not explicit,
and the certified seed covers only [1.50, 1.80].

## 4. Honest verdict and questions for Sussman–Alpöge
**Formulable [D|SA]:** *if (M4) and (Hess) hold, and hence AS(3)–(4), and if Δ_∞(t*) < 1/20 at one size (P3), then 3D SU(2)
Wilson theory has a cutoff-uniform gap along SA's sequences, m/g² > 0.306/ℓ*, and (via BI, BK, BL) a continuum with a unique
vacuum and a gap.*
**Strength of the hypotheses:** low for now. They are LLM-written drafts, declared unvetted; (Hess) is an explicit hypothesis,
and in the supplement AS is a sketch; there is no human or Lean check of the twisted 3D part. **The contribution of our
seed/doubling is nil in this setting:** SA's criterion (e ≤ 0.069) is less demanding than ours (X < 1/20). The bridge is
diagnostic. If SA are right, the obstacle common to our ten routes is overcome by Bałaban's RG with a covering, and what
remains is P3 = BI, for which we have numerical data.

**Questions to ask:**
1. Status of and strategy for (Hess) on twisted mixed boxes, especially for backgrounds with anticommuting holonomies.
2. Is the convergence of δ⁰_K on non-mixed L-adic boxes (e.g. cubes 4L^m) uniform in the label, with a limit that depends on
   s/b only? That would give P2 on D₂ without (Hess).
3. Does the "along every sequence" clause of AS(3) hold beyond L-adic sequences, and by what argument?
4. Is there a version of the thresholds with moderate L (e.g. 3) and explicit constants, or is L > 10¹⁹ intrinsic?
5. Do they have evidence for BI (e_∞(t) < 0.069 at t = O(1))? We can offer our MC data on W and Δ⁰ at ℓ_m ≈ 8 (`coverage-map/`).
