# lemma-P-3d — Il Lemma P in SU(2) 3D: forte accoppiamento dimostrato, caso generale aperto

> **Nota del referee (RLP3, GPT, 10 dic): corretto con correzioni** (`review-lemma-P-3d/`, script rieseguito dal coordinatore: output identico). Teoremi L e U confermati sotto le loro ipotesi, e la decimazione settore per settore. Certificati con arrotondamento verso l'esterno (più stretti dei valori in double): **δ ≤ 0,0031982334 su 2×4×2 per β ≤ 0,32; δ ≤ 0,0002561811 su 4×4×2 per β ≤ 0,46**. P-SC 2→3 confermato (κ = C = 1, ℓ ≥ 90); la soglia cresce come n′³/log²n′ (non n′²). **Correzione al §6:** 1,018 / 1,005 mescolano due scale; con la stessa tensione di stringa all'ordine dominante su entrambi i lati si ha κ_eff(2→6) ≈ 0,63 / 0,67 (ma σ_LO non ha senso a β ≈ 4). Con la scala del lemma ℓ = 4n/β (calcolo del coordinatore): κ(3→6) = 0,944 / 1,016, κ(2→6) = 1,38 / 1,86. Il valore di κ dipende dalla scala; il Lemma P uniforme resta aperto.

> **Referee note (RLP3, GPT, 10 Dec): correct with corrections** (`review-lemma-P-3d/`, script rerun: identical output). Theorems L and U confirmed; outward-rounded certificates δ ≤ 0.0031982334 on 2×4×2 for β ≤ 0.32 and δ ≤ 0.0002561811 on 4×4×2 for β ≤ 0.46. P-SC threshold grows as n′³/log²n′. §6 mixes two scales: with leading-order string tension on both sides κ_eff(2→6) ≈ 0.63/0.67; with the lemma's scale ℓ = 4n/β, κ(3→6) = 0.944/1.016 and κ(2→6) = 1.38/1.86 (coordinator). κ depends on the scale; uniform Lemma P remains open.

*English version below: [English version](#english-version)*

Claude Fable 5.2, 10 dic 2026. **Non rivisto.** Etichette: **[D]** dimostrato qui (dimostrazione scritta sotto; le costanti sono formule
esplicite valutate in double e arrotondate verso l'esterno, senza aritmetica a intervalli); **[C]** congettura / aperto; **[N]** numerico
(double o Monte Carlo); **[S]** stima / interpretazione; **[K]** noto, citato **a memoria** salvo «via X» (letto nel filone X). Nessuna fonte
nuova aperta, nessun Monte Carlo nuovo. Script (dalla radice del progetto):
`.venv/bin/python lemma-P-3d/check_p3d.py > lemma-P-3d/out_check_p3d.txt` (≈ 1 min, 1 thread; termina con `ALL CHECKS PASSED`) e
`.venv/bin/python lemma-P-3d/check_z2_exact.py > lemma-P-3d/out_check_z2_exact.txt` (≈ 3 min, ≤ 4 thread, ≈ 2 GB; `ALL Z2 CHECKS PASSED`).

## 0. Esito, in parole semplici
Il Lemma P chiede: «il difetto di twist δ del reticolo fine è al più C volte quello di un reticolo grosso di taglia κ volte più piccola».
1. **[D] Due disuguaglianze valide a ogni β e su ogni toro** (Teoremi L e U, §2): δ è racchiuso fra il suo primo ordine di forte
   accoppiamento δ_LO = 2L_y·u^{L_xL_t} diviso, e moltiplicato, per fattori espliciti. Per il toro 2×4×2: 0,92 ≤ δ/δ_LO ≤ 1,95 a β = 0,1;
   0,49 ≤ δ/δ_LO ≤ 8,5 a β = 0,3; 0,062 ≤ δ/δ_LO ≤ 125 a β = 0,6. Niente sviluppo in cluster: solo positività del trasferimento,
   Jensen, la disuguaglianza di Lieb–Thirring e uno sviluppo in caratteri **a termini positivi** di un modello ridotto.
2. **[D] Lemma P a forte accoppiamento** (Teorema P-SC, §3): per ogni coppia n < n′ esiste ℓ₁ esplicito tale che
   δ_{n′}(ℓ) ≤ δ_n(κℓ) per ogni ℓ ≥ ℓ₁, con **C = 1 e κ ≥ 1** (2→3: κ = 1 da ℓ ≥ 90, κ = 4 da ℓ ≥ 180; 2→4: κ = 1 da ℓ ≥ 95; 3→6: da ℓ ≥ 205).
   Non è banale nel senso che dà la monotonia in n (κ ≥ 1, anzi κ arbitrariamente grande per ℓ → ∞) e spiega perché κ_eff(2→3) cresce
   con ℓ. **Ma non è il Lemma P che serve**: ℓ₁ cresce con n′ (circa come n′²), quindi a ℓ fissa copre solo un numero finito di reticoli;
   è un confronto fra due quantità piccole come potenze di β, lontano dalla zona dei dati (ℓ ≤ 32).
3. **[N]** I due teoremi sono verificati (a) sulla teoria di gauge ℤ₂ 3D, dove δ si calcola **esattamente** e la stessa dimostrazione vale
   parola per parola: 40 casi su 40; (b) sui 32 punti Monte Carlo di `kappa-coarse/` (per n = 3 il maggiorante è banale a quei β).
4. **[S] Lettura nuova dei dati.** I κ_eff grandi (2→6: 2,15–3,51) dipendono dalla scala ℓ_m, che a β piccolo gonfia la taglia del reticolo
   grosso. In unità della tensione di stringa (ordine dominante) κ_eff(2→6) = 1,02 (ℓ = 7) e 1,005 (ℓ = 8): **κ ≈ 1, C ≈ 1, senza margine**.
5. **Caso generale: aperto.** L'ostacolo esatto è uno solo, visto da quattro lati (§5): ogni strumento noto controlla numeratore e
   denominatore di Z_k/Z₀ separatamente, con un errore **estensivo** (∝ volume) nel logaritmo, mentre serve un errore ∝ area. Qui è
   quantificato: il fattore perso è e^{V·tp′β²/8}. È la stessa lacuna delle decimazioni di Tomboulis.

## 1. Notazione
Wilson SU(2), peso per placchetta f(U) = e^{(β/2)tr U}/c₀(β), c₀(β) = 2I₁(β)/β, f = Σ_j d_j c_j χ_j con d_j = 2j+1,
**c_j(β) = I_{2j+1}(β)/I₁(β)** ∈ (0,1), u := c_{1/2}. Toro L_x×L_y×L_t (tutti ≥ 2), t := L_t tempo, fetta L_x×L_y con S := L_xL_y placchette e 2S
link, V := S·t, A := L_xL_t. Twist: β → −β su una pila di L_y placchette nel piano (x,t) («modo 1» di `center-twist/`; su n×2n×n:
A = n², L_y = 2n). Trasferimento [`center-twist/` §1]: T = W^{1/2}CW^{1/2} su L²(G^{2S}), W = Π_{p⊂fetta} f(U_p) (moltiplicazione), C = Π_G·Conv,
dove Conv = convoluzione con f su ogni link (moltiplica gli elementi di matrice di D^j per c_j) e Π_G è il proiettore gauge. Z₀ = Tr T^t,
Z_k = Tr(Ω_xT^t), P_± = (1 ± Ω_x)/2 commutano con W e C, e **δ := 1 − Z_k/Z₀ = 2 Tr(P_−T^t)/Z₀ ≥ 0**.
Funzioni ausiliarie: Ξ_S(x) := Σ_{j≥0} c_j(x)^S (funzione di partizione 2D sul toro di S placchette, normalizzata [K, come in `lemma-P-2d/`]);
s₂ := Σ_{j>0} d_j² c_j(β)^t; per p′ ∈ [1,∞]: s_o := Σ_{j semidispari} d_j^{2/p′} c_j(β)^t, s_a := Σ_{j>0} d_j^{1+1/p′} c_j(β)^t, θ := s_o/(1+s_a).
Taglia: ℓ_m(n,β) = 3,972·(n/β)(1 + 0,9/β) =: n·𝒮(β) (quella di `kappa-coarse/`); δ_n(ℓ) := δ sul toro n×2n×n al β con ℓ_m = ℓ.

## 2. Due disuguaglianze non perturbative
**Teorema L (minorante) [D].** Per ogni β > 0: **δ ≥ 2L_y·u^A / [c₀(tβ)^S · Ξ_S(tβ) · (1+s₂)^{2S}]**.
**Teorema U (maggiorante) [D | Lieb–Thirring K].** Sia L_y pari, L_y ≥ 4. Per ogni β > 0 e p′ ∈ [1,∞] con θ < 1/3, posto q = tp′:
**δ ≤ 2L_y · c₀(qβ)^{V/q} · Ξ_S(qβ)^{1/p′} · s_o^{L_x} (1+s_a)^{2S−L_x} · [1 + 3^{L_x}θ²/(1 − 9θ²)]** (per p′ = ∞: c₀(qβ)^{V/q} → e^{βV}, Ξ^{1/p′} → 1).
A β piccolo: minorante/δ_LO ≈ exp(−St²β²/8 − 8Su^t) (= e^{−8β²} su 2×4×2); maggiorante/δ_LO ≈ 4^{L_x/p′}·exp(V tp′β²/8), con p′ da ottimizzare.

**Lemma A (funzione di partizione) [D].** c₀(β)^{−V} ≤ Z₀ ≤ c₀(β)^{−V}·c₀(tβ)^S·Ξ_S(tβ)·(1+s₂)^{2S}.
*Dim.* (≥) T^t ≥ 0, quindi Z₀ ≥ ⟨1,T^t1⟩ ≥ ⟨1,T1⟩^t (Jensen sulla misura spettrale). C1 = 1 e C ≥ 0 danno C ≥ |1⟩⟨1|, quindi
⟨1,T1⟩ ≥ (∫W^{1/2})² ≥ exp(∫log W) = c₀^{−S} (Jensen; ∫tr U_p = 0). (≤) **Lieb–Thirring** [K: Lieb–Thirring 1976, Araki 1990]: per B ≥ 0
di classe traccia, W ≥ 0 limitato, t ≥ 1: Tr(W^{1/2}BW^{1/2})^t ≤ Tr(W^tB^t). Con B = C: Z₀ ≤ ∫W(U)^t·C^t(U,U)dU. Il nucleo di C^t sulla
diagonale è ∫dg Π_l K_t(·) ≤ (sup K_t)^{2S}, K_t = Σ_j d_jc_j^tχ_j, sup K_t = K_t(1) = 1+s₂. Infine ∫W^t = ∫Π_p f(U_p)^t è un modello 2D sul toro:
f^t = [c₀(tβ)/c₀(β)^t]·f_{tβ}, quindi ∫W^t = [c₀(tβ)/c₀(β)^t]^S·Ξ_S(tβ). ∎

*Dim. del Teorema L.* δ = 2Σ_{e_x=1}p_e ≥ 2 Tr(P_{(1,0)}T^t)/Z₀ (tutti i p_e ≥ 0). Sia ψ_y(U) := χ_{1/2}(linea di Polyakov lungo x ad altezza y):
le ψ_y sono ortonormali, gauge-invarianti, dispari per Ω_x e pari per Ω_y, e **Cψ_y = u^{L_x}ψ_y**. Quindi Tr(P_{(1,0)}T^t) ≥ Σ_y⟨ψ_y,T^tψ_y⟩ ≥
Σ_y⟨ψ_y,Tψ_y⟩^t, e ⟨ψ,Tψ⟩ = ⟨W^{1/2}ψ,CW^{1/2}ψ⟩ ≥ u^{L_x}(∫ψ²W^{1/2})² ≥ u^{L_x}c₀^{−S} (C ≥ u^{L_x}|ψ⟩⟨ψ|; Jensen rispetto a ψ²dU, con ∫ψ²tr U_p = 0 perché
ogni placchetta ha un link in y fuori dalla linea). Dunque Tr(P_{(1,0)}T^t) ≥ L_y u^A c₀(β)^{−V}; si divide per il maggiorante di Z₀. ∎

*Dim. del Teorema U.* (i) *Riduzione.* Lieb–Thirring con B = P_−C: Tr(P_−T^t) ≤ ∫W(U)^t D(U)dU, D(U) := (P_−C^t)(U,U) ≥ 0. Hölder:
≤ ‖D‖_p‖W^t‖_{p′}, e come sopra ‖W^t‖_{p′} = ([c₀(qβ)/c₀(β)^q]^S Ξ_S(qβ))^{1/p′}. Con Z₀ ≥ c₀(β)^{−V} le potenze di c₀(β) si cancellano e resta
δ ≤ 2c₀(qβ)^{V/q}Ξ_S(qβ)^{1/p′}‖D‖_p. (ii) *Sviluppo positivo.* Per una colorazione j = (j_l) dei link sia E_j il proiettore di Peter–Weyl
(nucleo Π_l d_{j_l}χ_{j_l}(U_lU_l′^{−1})). Allora P_−C^t = Σ_{j dispari} (Π_l c_{j_l}^t)·Π_GE_j, dove «dispari» = numero dispari di link
semidispari che attraversano il taglio di Ω_x. D_j := (Π_GE_j)(U,U) soddisfa 0 ≤ D_j ≤ Π_l d_{j_l}² e ∫D_j = N(j) = Π_x I_x, I_x = dim Inv dei quattro
spin nel sito x. Quindi ‖D_j‖_p ≤ (Πd_l²)^{1/p′}N(j)^{1/p}. (iii) *Cicli.* N(j) ≠ 0 impone un numero pari di spin semidispari in ogni sito:
i link semidispari formano un sottografo pari, che contiene un ciclo semplice ω con attraversamento dispari. Nei siti di ω, con a, b i link
di ω e c, d gli altri due: I_x = Σ_k N_{ab}^kN_{cd}^k ≤ #{irriducibili in V_c⊗V_d} = min(d_c,d_d) ≤ √(d_cd_d); negli altri siti I_x ≤ √(Π d). Quindi
N(j) ≤ Π_{l∉ω} d_{j_l} e ‖D‖_p ≤ Σ_ω s_o^{|ω|}(1+s_a)^{2S−|ω|}. (iv) *Conteggio.* |ω| ≥ L_x con uguaglianza solo per le L_y rette; |ω| ≡ L_x (mod 2)
perché L_y è pari; i cicli di lunghezza m > L_x per un dato link d'attraversamento sono ≤ 3^{m−2} (≤ 3 scelte per passo, ultimo passo
obbligato perché L_y ≥ 3). Sommando la serie geometrica in θ² si ottiene la parentesi. ∎

**Osservazione (Migdal–Kadanoff rigoroso, settore per settore) [D].** Il passo (i) dice: per ogni settore di flusso e,
Tr(P_eT^t) ≤ Tr(P_eW^tC^t). Il membro destro è il modello in cui le placchette spaziali dei t strati sono spostate su uno solo (β → tβ) e
quelle temporali decimate (c_j → c_j^t): un passo MK lungo il tempo con b = t. La disuguaglianza MK nota per Z vale dunque anche per
Z₀ − Z_k = 2Tr(P_−T^t). Manca il verso opposto per Z₀ con lo stesso fattore di volume: di qui il fattore c₀(qβ)^{V/q}.

## 3. Lemma P a forte accoppiamento
Lo(n,β), Up(n,β;p′) := membri destri dei Teoremi L, U sul toro n×2n×n; G_n(β) := Lo/(4n·u^{n²}) (decrescente in β).
**Teorema P-SC [D].** (a) Se Up(n′,β′;p′) ≤ C·Lo(n,β_c) per qualche p′, allora δ_{n′}(β′) ≤ C·δ_n(β_c). (b) Siano n < n′, κ > 0, ρ := κn′/n,
ρ₊ := max(1,ρ), ρ₋ := max(1,1/ρ) e, con Up^env = Up in cui θ è sostituito da s_o,
Ψ_{p′}(β′) := Up^env(n′,β′;p′)·[ρ₊(1+β′²/20)]^{n²} / [4n·u(β′)^{n²}·G_n(ρ₋β′)].
Ψ_{p′} è crescente in β′; se Ψ_{p′}(β₁) ≤ C allora **δ_{n′}(ℓ) ≤ C·δ_n(κℓ) per ogni ℓ ≥ ℓ₁ := n′𝒮(β₁)**.
*Dim.* (a) è immediata. (b) Con β′, β_c i due accoppiamenti, 𝒮(β_c) = ρ𝒮(β′) e 𝒮(β) = 3,972(β+0,9)/β² danno β′/ρ₊ ≤ β_c ≤ ρ₋β′. Da
β/(4+β²/5) ≤ u ≤ β/4 (serie; `lemma-P-2d/` Lemma 1) e u crescente: u(β_c) ≥ u(β′)/[ρ₊(1+β′²/20)]; G_n decresce. Quindi Up/Lo ≤ Ψ_{p′}(β′).
Monotonia: c₀, Ξ, c_j, s_o, s_a, c_j/u crescono in β [D; controllo su griglia nello script], e s_o^{n′}/u^{n²} = (s_o/u^{n′})^{n′}u^{n′²−n²}. ∎

**Costanti [D, valutazione in double; ℓ₁ arrotondato per eccesso], C = 1** (`out_check_p3d.txt` §3; fra parentesi la soglia trovata
valutando direttamente i due teoremi su griglia, [N]):

| n → n′ | κ = 3/4 | κ = 1 | κ = 2 | κ = 4 | β′ a ℓ₁ (κ = 1) | δ_LO(n′) a ℓ₁ |
|---|---|---|---|---|---|---|
| 2 → 3 | ℓ ≥ 79 (75) | **ℓ ≥ 90** (77) | 125 (86) | 180 (102) | 0,42 | 1,9·10⁻⁸ |
| 2 → 4 | 90 (84) | 95 (85) | 105 (88) | 120 (93) | 0,49 | 3,6·10⁻¹⁴ |
| 2 → 6 | 165 (159) | 170 (160) | 175 (162) | 180 (165) | 0,44 | 5,5·10⁻³⁴ |
| 3 → 6 | 200 (188) | 205 (190) | 225 (198) | 250 (207) | 0,39 | 7,5·10⁻³⁶ |
| 4 → 8 | 375 (357) | 385 (360) | 420 (373) | 465 (388) | 0,32 | 1,1·10⁻⁶⁹ |
| 2 → 12 | 710 | 710 | 715 | 720 | 0,28 | 5,5·10⁻¹⁶⁵ |

**Banale o no?** Non banale: vale con C = 1 e κ ≥ 1, e κ può crescere senza limite (a ℓ = 200, per 2→3: ogni κ ∈ [0,042; 36]; a ℓ = 1000:
fino a 1452; all'ordine dominante l'uguaglianza δ₃(ℓ) = δ₂(κℓ) dà κ_LO = 133 a ℓ = 100). Il meccanismo è elementare: a ℓ fissa la
superficie minima ha n′² > n² placchette e u < 1. Dà il verso e l'andamento dei κ_eff(2→3) misurati (LO: 1,66…3,66 per ℓ = 4…10; MC:
1,06…2,99 [S: LO fuori dal suo dominio]). **Banale** invece per il programma: (i) ℓ₁(n′) → ∞, quindi non è uniforme nel passo; (ii) nella zona
dimostrata δ è già ≤ 10⁻⁷, mentre al Lemma U basta 3,7·10⁻³; (iii) per κ piccolo il metodo non dimostra nulla (il minorante del reticolo
grosso degrada a β grande): «non dimostrato», non «falso».
**Limite del metodo [D].** Il maggiorante contiene e^{O(Vβ²tp′)}: utile solo per β ≲ cost./√n. Uno sviluppo in polimeri (Kotecký–Preiss)
toglierebbe il fattore di volume e darebbe δ_n ≤ c·(Ku)^{n²} per β ≤ β₀ uniforme in n; con stime grezze (norma L⁴ delle attività, conteggio
ad albero) trovo β₀ ≈ 0,04 e K ≈ 75 **[S: solo abbozzato, non scritto]**. Non cambierebbe il punto (i).

## 4. Verifiche numeriche
- **ℤ₂ 3D esatto [N].** La dimostrazione dei Teoremi L, U e del Lemma A vale identica per ℤ₂ (d_j = 1, un solo carattere tanh K, c₀ = cosh K).
  Lì δ e Z₀ si calcolano esattamente (trasferimento nello spazio dei cicli, fino a 8192 stati): tori 2×4×2, 2×4×3, 3×4×2, 3×4×3, 2×6×2,
  K = 0,05…1,0. **40/40**: Lo ≤ δ ≤ Up e i due limiti su Z₀. A K = 0,05: Lo/δ = 0,87–0,92, Up/δ = 1,08–1,15 (i limiti sono stretti a
  forte accoppiamento). Controlla la catena di disuguaglianze e il conteggio dei cicli, **non** la parte specifica di SU(2) (passi ii–iii).
- **Monte Carlo di `kappa-coarse/` [N].** 32 punti: tutti dentro [Lo, Up] (3σ). n = 2: a β = 0,613 Lo = 2,3·10⁻⁴ ≤ δ_MC = 4,2·10⁻³ ≤ Up = 0,59;
  Up < 2 solo per β ≤ 0,67. n = 3 (β ≥ 1,27): Up è banale e Lo ≤ 10⁻¹⁷: nessun controllo reale. La finestra dimostrata è larga:
  il dato vero è δ/δ_LO = 1,00–1,03 fino a β ≈ 1 (n = 2), i teoremi danno [0,062; 125] a β = 0,6.
- **Maggiorante diretto sui tori grossi [D, double].** δ ≤ 0,0037 su 2×4×2 per β ≤ 0,32, su 3×6×3 per β ≤ 0,53, su 4×8×4 per β ≤ 0,54;
  δ ≤ 0,00047 su 4×4×2 per β ≤ 0,46 (`out_check_p3d.txt` §5; le righe 2×2×2 e 3×3×3 dell'output sono fuori dall'ipotesi «L_y pari ≥ 4» e non contano). È un «certificato grosso» analitico, a β più piccoli di quelli di `coarse-cert/`.

## 5. Il caso generale: quattro strade, un ostacolo
1. **Decimazione / bond moving (Migdal–Kadanoff, Tomboulis, Ito).** *Che cosa dà:* maggioranti di Z per spostamento dei potenziali
   [K via `tomboulis/`]; qui, in più, lo stesso maggiorante **per ogni settore di flusso** (Osservazione §2) [D]. *Ostacolo esatto:* P è
   un enunciato sul **rapporto**; servono un maggiorante del numeratore e un minorante del denominatore con lo **stesso** fattore di
   volume. Nei nostri teoremi lo scarto è exp(V·tp′β²/8) contro un bersaglio di ordine u^{A}: vince solo se Vβ²t ≲ A·log(1/u). È la lacuna
   (5.14)/(5.23) di Tomboulis (stesso parametro per Z e Z⁺), aperta dal 2007. La forma (5.23), R_fine ≥ R_grosso(c^U), è un Lemma P con
   azione grossa MK invece di Wilson; `mk-test/` non trova controesempi (certificato a β = 1,5 e 1,75), ma non c'è dimostrazione.
2. **Positività di riflessione / scacchiera.** *Dà:* p_e ≥ 0, Jensen ⟨ψ,T^tψ⟩ ≥ ⟨ψ,Tψ⟩^t (usato nel Teorema L), raddoppio trasverso a β
   fisso (`vortex-bounds/`), Tomboulis–Yaffe (twist ⇒ legge dell'area). *Ostacolo:* confronta volumi diversi **alla stessa azione**, mai
   passi diversi; e vale tale e quale per ℤ₂ 3D, dove P è falso (`lemma-P-u1/`). Da sola non può bastare.
3. **Monotonia dei rapporti twistati.** In β a toro fisso (Lemma M, [C]) va nel verso sbagliato; in scala (n,β) → (2n,2β) è confutata nei
   banchi di prova (`nucleus-twist/` §3). All'ordine dominante δ = 2L_yu^{L_xL_t}: decresce nei lati del piano del twist, **cresce** nel lato
   trasverso. La derivata in β di log(1−δ) è una differenza di somme estensive di placchette: controllarla chiede il decadimento delle
   correlazioni uniforme nel passo, cioè quello che si vuole dimostrare.
4. **Confronto con il 2D.** *Si estende [D]:* caratteri a coefficienti positivi, twist = (−1)^{2j}, δ = 2p_dispari ≥ 0, ordine dominante
   esatto; la formula 2D compare due volte dentro le dimostrazioni (∫W^q). *Non si estende:* (a) in 2D le placchette sono indipendenti e
   tutto sta in una funzione di una variabile, m(b); in 3D l'identità di Bianchi sui cubi le lega, la superficie fluttua e compare il
   fattore entropico L_y. (b) In 2D la tensione fisica m(b) sta fra 1,5 e 1,6992 a ogni passo: da lì κ* = 0,8828. In 3D la tensione di
   una placchetta è −log u ≈ 3/(2β), ma a taglia fisica fissa serve σ_ret ∝ 1/β²: la tensione del continuo (σ ∝ g⁴) è collettiva.
   (c) Equivalenza [D, elementare]: se a·e^{−K₁ℓ²} ≤ δ_n(ℓ) ≤ b·e^{−K₂ℓ²} uniformemente in n, allora P vale con κ = √(K₂/K₁), C = b/a. Il
   minorante sul reticolo grosso è il Teorema L; **il Lemma P equivale quindi, nella sostanza, a un maggiorante uniforme del difetto, cioè al
   Lemma U**. È una riformulazione utile solo se esiste un meccanismo per il singolo passo.

## 6. Varianti: monotonia, forma debole, che cosa basterebbe
- **Monotonia δ_{n′}(ℓ) ≤ δ_n(ℓ) (κ = 1, C = 1).** [D] solo per ℓ ≥ ℓ₁(n,n′) (tabella §3) e **solo con la scala ℓ_m**. Dipende dalla scala:
  in unità di stringa, all'ordine dominante, δ = 4n·e^{−(L√σ)²}, che a taglia fissa **cresce** come n (fattore entropico) [S: LO].
  Sui dati [N+S] (`out_check_p3d.txt` §6): il reticolo n = 2 con lo stesso δ di n = 6 a ℓ = 7; 8 ha taglia di stringa 7,12; 8,04
  (κ_σ = 1,018; 1,005; a ℓ = 9: 1,04, non risolto). Quindi la monotonia vera è al limite, senza margine: non è il bersaglio giusto.
- **Forma debole (C grande, κ piccolo ma uniforme).** Non è più facile: la difficoltà non sono le costanti ma l'uniformità in n′ (§5.4c).
- **Che cosa basterebbe per U uniforme [D | C].** (i) *Ingresso grosso*: δ ≤ ε₀ sui tre tori a n = 2. C'è già [D] per 2×4×2 e 4×4×2 (β ≤ 0,32, §4), non per il cubo 2×2×2 né per il twist
  nell'altro piano (L_y = 2: il conteggio dei cicli va rifatto); il
  certificato di `coarse-cert/` a β ≈ 0,6–1,0 lo sposterebbe a taglie più piccole ma non è il collo di bottiglia (ℓ₀ grande costa solo
  linearmente nella costante del gap). (ii) *Passo* **[C]**: per n_k = 2^kn₀, δ_{n_{k+1}}(ℓ) ≤ (1+ε_k)·δ_{n_k}(κ_kℓ) con Σε_k < ∞ e Πκ_k > 0
  (in qualunque scala fissata), per i twist singoli sui tre tori. Si spezza in **P_medio** (≈ 5 raddoppi da n = 2 a n ≈ 32, nessun
  parametro piccolo) e **P_UV** (correzioni di reticolo sommabili; segno ignoto, `puv-sign/`; servirebbe Bałaban per rapporti twistati
  con errore relativo, `lit-balaban-twist/`). (iii) In alternativa la versione MK del passo (§5.1), l'unica con uno schema iterativo
  che arriva al forte accoppiamento in un numero finito di passi; lì un limite del tipo del Teorema U chiude [S: la dimostrazione usa solo
  c_j ≥ 0 e f > 0, quindi dovrebbe estendersi ai pesi MK; non verificato].

## 7. Verdetto
- **Dimostrato [D]** (non rivisto; Lieb–Thirring e formula 2D sul toro citati a memoria; costanti in double): Teoremi L e U a ogni β; Lemma A;
  disuguaglianza MK settore per settore; Lemma P con C = 1, κ ≥ 1 per coppie (n,n′) e ℓ ≥ ℓ₁(n,n′); maggiorante analitico di δ sui tori grossi.
- **Numerico [N]:** 40/40 su ℤ₂ esatto, 32/32 sui dati MC (non informativo per n = 3); κ_σ(2→6) ≈ 1,0 in unità di stringa [N+S].
- **Congettura / aperto [C]:** il Lemma P uniforme in n′ a ℓ fissa (in qualunque forma), la monotonia in n, P_medio, P_UV, la (5.23).
  Nessuna delle strade strutturali supera lo scarto estensivo fra numeratore e denominatore.
- **Prossimo passo.** (1) Referee di un altro modello sui Teoremi L, U (passi ii–iii e uso di Lieb–Thirring). (2) Misurare n = 4 e ripetere
  l'analisi **in unità di stringa**, per sapere se κ_σ sta sopra o sotto 1 fra 2, 3, 4, 6. (3) Provare il confronto (5.23) nel caso
  2 → 4 con il peso MK, dove il lato grosso è nel dominio del Teorema U. (4) Solo se serve una zona più ampia: scrivere lo sviluppo in
  polimeri del §3.

## File
`p3d_bounds.py` (formule dei Teoremi L, U per SU(2) e ℤ₂), `check_p3d.py` → `out_check_p3d.txt` (fatti elementari; MC; finestre; P-SC;
κ_LO; maggioranti diretti; unità di stringa), `check_z2_exact.py` → `out_check_z2_exact.txt` (ℤ₂ esatto). Legge `kappa-coarse/delta_table.txt`.

---
## English version
Claude Fable 5.2, 10 Dec 2026. **Not reviewed.** Labels: **[D]** proved here (written proof below; constants are explicit formulas evaluated
in double precision and rounded outwards, no interval arithmetic); **[C]** conjecture / open; **[N]** numerical (double or Monte Carlo);
**[S]** estimate / interpretation; **[K]** known, quoted **from memory** unless "via X" (read in thread X). No new source opened, no new
Monte Carlo. Scripts (from the project root):
`.venv/bin/python lemma-P-3d/check_p3d.py > lemma-P-3d/out_check_p3d.txt` (≈ 1 min, 1 thread; ends with `ALL CHECKS PASSED`) and
`.venv/bin/python lemma-P-3d/check_z2_exact.py > lemma-P-3d/out_check_z2_exact.txt` (≈ 3 min, ≤ 4 threads, ≈ 2 GB; `ALL Z2 CHECKS PASSED`).

## 0. Outcome, in plain words
Lemma P asks: "the twist defect δ of the fine lattice is at most C times that of a coarse lattice whose size is κ times smaller".
1. **[D] Two inequalities valid at every β and on every torus** (Theorems L and U, §2): δ is enclosed between its leading strong-coupling
   order δ_LO = 2L_y·u^{L_xL_t} divided, and multiplied, by explicit factors. On the 2×4×2 torus: 0.92 ≤ δ/δ_LO ≤ 1.95 at β = 0.1;
   0.49 ≤ δ/δ_LO ≤ 8.5 at β = 0.3; 0.062 ≤ δ/δ_LO ≤ 125 at β = 0.6. No cluster expansion: only positivity of the transfer matrix, Jensen,
   the Lieb–Thirring inequality and a character expansion **with positive terms** of a reduced model.
2. **[D] Lemma P at strong coupling** (Theorem P-SC, §3): for every pair n < n′ there is an explicit ℓ₁ such that
   δ_{n′}(ℓ) ≤ δ_n(κℓ) for all ℓ ≥ ℓ₁, with **C = 1 and κ ≥ 1** (2→3: κ = 1 from ℓ ≥ 90, κ = 4 from ℓ ≥ 180; 2→4: κ = 1 from ℓ ≥ 95; 3→6: from
   ℓ ≥ 205). It is not trivial in the sense that it gives monotonicity in n (κ ≥ 1, indeed κ arbitrarily large as ℓ → ∞) and explains why
   κ_eff(2→3) grows with ℓ. **But it is not the Lemma P that is needed**: ℓ₁ grows with n′ (roughly like n′²), so at fixed ℓ it covers only
   finitely many lattices; it compares two quantities that are small as powers of β, far from the data region (ℓ ≤ 32).
3. **[N]** Both theorems are checked (a) on 3D ℤ₂ gauge theory, where δ is computed **exactly** and the same proof applies word for word:
   40 cases out of 40; (b) on the 32 Monte Carlo points of `kappa-coarse/` (for n = 3 the upper bound is trivial at those β).
4. **[S] A new reading of the data.** The large κ_eff (2→6: 2.15–3.51) depend on the scale ℓ_m, which at small β inflates the size of the
   coarse lattice. In units of the (leading-order) string tension κ_eff(2→6) = 1.02 (ℓ = 7) and 1.005 (ℓ = 8): **κ ≈ 1, C ≈ 1, no margin**.
5. **General case: open.** There is a single exact obstacle, seen from four sides (§5): every known tool controls numerator and
   denominator of Z_k/Z₀ separately, with an **extensive** (∝ volume) error in the logarithm, whereas an error ∝ area is needed. Here it is
   quantified: the lost factor is e^{V·tp′β²/8}. It is the same gap as in Tomboulis' decimations.

## 1. Notation
Wilson SU(2), plaquette weight f(U) = e^{(β/2)tr U}/c₀(β), c₀(β) = 2I₁(β)/β, f = Σ_j d_j c_j χ_j with d_j = 2j+1,
**c_j(β) = I_{2j+1}(β)/I₁(β)** ∈ (0,1), u := c_{1/2}. Torus L_x×L_y×L_t (all ≥ 2), t := L_t time, slice L_x×L_y with S := L_xL_y plaquettes and 2S
links, V := S·t, A := L_xL_t. Twist: β → −β on a stack of L_y plaquettes in the (x,t) plane ("mode 1" of `center-twist/`; on n×2n×n:
A = n², L_y = 2n). Transfer matrix [`center-twist/` §1]: T = W^{1/2}CW^{1/2} on L²(G^{2S}), W = Π_{p⊂slice} f(U_p) (multiplication), C = Π_G·Conv,
where Conv = convolution with f on each link (multiplies the matrix elements of D^j by c_j) and Π_G is the gauge projector. Z₀ = Tr T^t,
Z_k = Tr(Ω_xT^t), P_± = (1 ± Ω_x)/2 commute with W and C, and **δ := 1 − Z_k/Z₀ = 2 Tr(P_−T^t)/Z₀ ≥ 0**.
Auxiliary functions: Ξ_S(x) := Σ_{j≥0} c_j(x)^S (normalised 2D partition function on the torus with S plaquettes [K, as in `lemma-P-2d/`]);
s₂ := Σ_{j>0} d_j² c_j(β)^t; for p′ ∈ [1,∞]: s_o := Σ_{j half-odd} d_j^{2/p′} c_j(β)^t, s_a := Σ_{j>0} d_j^{1+1/p′} c_j(β)^t, θ := s_o/(1+s_a).
Size: ℓ_m(n,β) = 3.972·(n/β)(1 + 0.9/β) =: n·𝒮(β) (that of `kappa-coarse/`); δ_n(ℓ) := δ on the n×2n×n torus at the β with ℓ_m = ℓ.

## 2. Two non-perturbative inequalities
**Theorem L (lower bound) [D].** For every β > 0: **δ ≥ 2L_y·u^A / [c₀(tβ)^S · Ξ_S(tβ) · (1+s₂)^{2S}]**.
**Theorem U (upper bound) [D | Lieb–Thirring K].** Let L_y be even, L_y ≥ 4. For every β > 0 and p′ ∈ [1,∞] with θ < 1/3, setting q = tp′:
**δ ≤ 2L_y · c₀(qβ)^{V/q} · Ξ_S(qβ)^{1/p′} · s_o^{L_x} (1+s_a)^{2S−L_x} · [1 + 3^{L_x}θ²/(1 − 9θ²)]** (for p′ = ∞: c₀(qβ)^{V/q} → e^{βV}, Ξ^{1/p′} → 1).
At small β: lower bound/δ_LO ≈ exp(−St²β²/8 − 8Su^t) (= e^{−8β²} on 2×4×2); upper bound/δ_LO ≈ 4^{L_x/p′}·exp(V tp′β²/8), with p′ to be optimised.

**Lemma A (partition function) [D].** c₀(β)^{−V} ≤ Z₀ ≤ c₀(β)^{−V}·c₀(tβ)^S·Ξ_S(tβ)·(1+s₂)^{2S}.
*Proof.* (≥) T^t ≥ 0, hence Z₀ ≥ ⟨1,T^t1⟩ ≥ ⟨1,T1⟩^t (Jensen on the spectral measure). C1 = 1 and C ≥ 0 give C ≥ |1⟩⟨1|, hence
⟨1,T1⟩ ≥ (∫W^{1/2})² ≥ exp(∫log W) = c₀^{−S} (Jensen; ∫tr U_p = 0). (≤) **Lieb–Thirring** [K: Lieb–Thirring 1976, Araki 1990]: for trace-class
B ≥ 0, bounded W ≥ 0, t ≥ 1: Tr(W^{1/2}BW^{1/2})^t ≤ Tr(W^tB^t). With B = C: Z₀ ≤ ∫W(U)^t·C^t(U,U)dU. The kernel of C^t on the diagonal is
∫dg Π_l K_t(·) ≤ (sup K_t)^{2S}, K_t = Σ_j d_jc_j^tχ_j, sup K_t = K_t(1) = 1+s₂. Finally ∫W^t = ∫Π_p f(U_p)^t is a 2D model on the torus:
f^t = [c₀(tβ)/c₀(β)^t]·f_{tβ}, hence ∫W^t = [c₀(tβ)/c₀(β)^t]^S·Ξ_S(tβ). ∎

*Proof of Theorem L.* δ = 2Σ_{e_x=1}p_e ≥ 2 Tr(P_{(1,0)}T^t)/Z₀ (all p_e ≥ 0). Let ψ_y(U) := χ_{1/2}(Polyakov line along x at height y): the
ψ_y are orthonormal, gauge invariant, odd under Ω_x and even under Ω_y, and **Cψ_y = u^{L_x}ψ_y**. Hence Tr(P_{(1,0)}T^t) ≥ Σ_y⟨ψ_y,T^tψ_y⟩ ≥
Σ_y⟨ψ_y,Tψ_y⟩^t, and ⟨ψ,Tψ⟩ = ⟨W^{1/2}ψ,CW^{1/2}ψ⟩ ≥ u^{L_x}(∫ψ²W^{1/2})² ≥ u^{L_x}c₀^{−S} (C ≥ u^{L_x}|ψ⟩⟨ψ|; Jensen with respect to ψ²dU, with
∫ψ²tr U_p = 0 because every plaquette has a y-link off the line). So Tr(P_{(1,0)}T^t) ≥ L_y u^A c₀(β)^{−V}; divide by the upper bound on Z₀. ∎

*Proof of Theorem U.* (i) *Reduction.* Lieb–Thirring with B = P_−C: Tr(P_−T^t) ≤ ∫W(U)^t D(U)dU, D(U) := (P_−C^t)(U,U) ≥ 0. Hölder:
≤ ‖D‖_p‖W^t‖_{p′}, and as above ‖W^t‖_{p′} = ([c₀(qβ)/c₀(β)^q]^S Ξ_S(qβ))^{1/p′}. With Z₀ ≥ c₀(β)^{−V} the powers of c₀(β) cancel and we are left with
δ ≤ 2c₀(qβ)^{V/q}Ξ_S(qβ)^{1/p′}‖D‖_p. (ii) *Positive expansion.* For a colouring j = (j_l) of the links let E_j be the Peter–Weyl projector
(kernel Π_l d_{j_l}χ_{j_l}(U_lU_l′^{−1})). Then P_−C^t = Σ_{j odd} (Π_l c_{j_l}^t)·Π_GE_j, where "odd" = an odd number of half-odd links crossing
the cut of Ω_x. D_j := (Π_GE_j)(U,U) satisfies 0 ≤ D_j ≤ Π_l d_{j_l}² and ∫D_j = N(j) = Π_x I_x, I_x = dim Inv of the four spins at site x. Hence
‖D_j‖_p ≤ (Πd_l²)^{1/p′}N(j)^{1/p}. (iii) *Cycles.* N(j) ≠ 0 forces an even number of half-odd spins at every site: the half-odd links form
an even subgraph, which contains a simple cycle ω with odd crossing number. At the sites of ω, with a, b the links of ω and c, d the other
two: I_x = Σ_k N_{ab}^kN_{cd}^k ≤ #{irreducibles in V_c⊗V_d} = min(d_c,d_d) ≤ √(d_cd_d); at the other sites I_x ≤ √(Π d). Hence
N(j) ≤ Π_{l∉ω} d_{j_l} and ‖D‖_p ≤ Σ_ω s_o^{|ω|}(1+s_a)^{2S−|ω|}. (iv) *Counting.* |ω| ≥ L_x with equality only for the L_y straight lines;
|ω| ≡ L_x (mod 2) because L_y is even; the cycles of length m > L_x through a given crossing link are ≤ 3^{m−2} (≤ 3 choices per step, last
step forced because L_y ≥ 3). Summing the geometric series in θ² gives the bracket. ∎

**Remark (rigorous Migdal–Kadanoff, sector by sector) [D].** Step (i) says: for every flux sector e, Tr(P_eT^t) ≤ Tr(P_eW^tC^t). The right-hand
side is the model in which the spatial plaquettes of the t layers are moved onto a single one (β → tβ) and the temporal ones are decimated
(c_j → c_j^t): an MK step along time with b = t. The known MK inequality for Z therefore also holds for Z₀ − Z_k = 2Tr(P_−T^t). The opposite
direction for Z₀ with the same volume factor is missing: hence the factor c₀(qβ)^{V/q}.

## 3. Lemma P at strong coupling
Lo(n,β), Up(n,β;p′) := right-hand sides of Theorems L, U on the n×2n×n torus; G_n(β) := Lo/(4n·u^{n²}) (decreasing in β).
**Theorem P-SC [D].** (a) If Up(n′,β′;p′) ≤ C·Lo(n,β_c) for some p′, then δ_{n′}(β′) ≤ C·δ_n(β_c). (b) Let n < n′, κ > 0, ρ := κn′/n,
ρ₊ := max(1,ρ), ρ₋ := max(1,1/ρ) and, with Up^env = Up in which θ is replaced by s_o,
Ψ_{p′}(β′) := Up^env(n′,β′;p′)·[ρ₊(1+β′²/20)]^{n²} / [4n·u(β′)^{n²}·G_n(ρ₋β′)].
Ψ_{p′} is increasing in β′; if Ψ_{p′}(β₁) ≤ C then **δ_{n′}(ℓ) ≤ C·δ_n(κℓ) for all ℓ ≥ ℓ₁ := n′𝒮(β₁)**.
*Proof.* (a) is immediate. (b) With β′, β_c the two couplings, 𝒮(β_c) = ρ𝒮(β′) and 𝒮(β) = 3.972(β+0.9)/β² give β′/ρ₊ ≤ β_c ≤ ρ₋β′. From
β/(4+β²/5) ≤ u ≤ β/4 (series; `lemma-P-2d/` Lemma 1) and u increasing: u(β_c) ≥ u(β′)/[ρ₊(1+β′²/20)]; G_n decreases. Hence Up/Lo ≤ Ψ_{p′}(β′).
Monotonicity: c₀, Ξ, c_j, s_o, s_a, c_j/u increase in β [D; grid check in the script], and s_o^{n′}/u^{n²} = (s_o/u^{n′})^{n′}u^{n′²−n²}. ∎

**Constants [D, double evaluation; ℓ₁ rounded up], C = 1** (`out_check_p3d.txt` §3; in brackets the threshold found by evaluating the two
theorems directly on a grid, [N]):

| n → n′ | κ = 3/4 | κ = 1 | κ = 2 | κ = 4 | β′ at ℓ₁ (κ = 1) | δ_LO(n′) at ℓ₁ |
|---|---|---|---|---|---|---|
| 2 → 3 | ℓ ≥ 79 (75) | **ℓ ≥ 90** (77) | 125 (86) | 180 (102) | 0.42 | 1.9·10⁻⁸ |
| 2 → 4 | 90 (84) | 95 (85) | 105 (88) | 120 (93) | 0.49 | 3.6·10⁻¹⁴ |
| 2 → 6 | 165 (159) | 170 (160) | 175 (162) | 180 (165) | 0.44 | 5.5·10⁻³⁴ |
| 3 → 6 | 200 (188) | 205 (190) | 225 (198) | 250 (207) | 0.39 | 7.5·10⁻³⁶ |
| 4 → 8 | 375 (357) | 385 (360) | 420 (373) | 465 (388) | 0.32 | 1.1·10⁻⁶⁹ |
| 2 → 12 | 710 | 710 | 715 | 720 | 0.28 | 5.5·10⁻¹⁶⁵ |

**Trivial or not?** Not trivial: it holds with C = 1 and κ ≥ 1, and κ can grow without bound (at ℓ = 200, for 2→3: every κ ∈ [0.042; 36]; at
ℓ = 1000: up to 1452; at leading order the equality δ₃(ℓ) = δ₂(κℓ) gives κ_LO = 133 at ℓ = 100). The mechanism is elementary: at fixed ℓ the
minimal surface has n′² > n² plaquettes and u < 1. It gives the direction and the trend of the measured κ_eff(2→3) (LO: 1.66…3.66 for
ℓ = 4…10; MC: 1.06…2.99 [S: LO outside its domain]). **Trivial**, however, for the programme: (i) ℓ₁(n′) → ∞, so it is not uniform in the
lattice spacing; (ii) in the proved region δ is already ≤ 10⁻⁷, whereas Lemma U only needs 3.7·10⁻³; (iii) for small κ the method proves
nothing (the lower bound on the coarse lattice degrades at large β): "not proved", not "false".
**Limit of the method [D].** The upper bound contains e^{O(Vβ²tp′)}: useful only for β ≲ const/√n. A polymer expansion (Kotecký–Preiss) would
remove the volume factor and give δ_n ≤ c·(Ku)^{n²} for β ≤ β₀ uniformly in n; with crude estimates (L⁴ norm of the activities, tree
counting) I find β₀ ≈ 0.04 and K ≈ 75 **[S: only sketched, not written]**. It would not change point (i).

## 4. Numerical checks
- **Exact 3D ℤ₂ [N].** The proof of Theorems L, U and Lemma A is identical for ℤ₂ (d_j = 1, a single character tanh K, c₀ = cosh K). There δ and
  Z₀ are computed exactly (transfer matrix on the cycle space, up to 8192 states): tori 2×4×2, 2×4×3, 3×4×2, 3×4×3, 2×6×2, K = 0.05…1.0.
  **40/40**: Lo ≤ δ ≤ Up and both bounds on Z₀. At K = 0.05: Lo/δ = 0.87–0.92, Up/δ = 1.08–1.15 (the bounds are tight at strong coupling).
  This checks the chain of inequalities and the cycle counting, **not** the SU(2)-specific part (steps ii–iii).
- **Monte Carlo of `kappa-coarse/` [N].** 32 points: all inside [Lo, Up] (3σ). n = 2: at β = 0.613 Lo = 2.3·10⁻⁴ ≤ δ_MC = 4.2·10⁻³ ≤ Up = 0.59;
  Up < 2 only for β ≤ 0.67. n = 3 (β ≥ 1.27): Up is trivial and Lo ≤ 10⁻¹⁷: no real test. The proved window is wide: the true datum is
  δ/δ_LO = 1.00–1.03 up to β ≈ 1 (n = 2), the theorems give [0.062; 125] at β = 0.6.
- **Direct upper bound on coarse tori [D, double].** δ ≤ 0.0037 on 2×4×2 for β ≤ 0.32, on 3×6×3 for β ≤ 0.53, on 4×8×4 for β ≤ 0.54;
  δ ≤ 0.00047 on 4×4×2 for β ≤ 0.46 (`out_check_p3d.txt` §5; the 2×2×2 and 3×3×3 lines of the output are outside the hypothesis "L_y even ≥ 4" and do not count). This is an analytic "coarse certificate", at smaller β than those of `coarse-cert/`.

## 5. The general case: four routes, one obstacle
1. **Decimation / bond moving (Migdal–Kadanoff, Tomboulis, Ito).** *What it gives:* upper bounds on Z by potential moving
   [K via `tomboulis/`]; here, in addition, the same upper bound **for every flux sector** (Remark §2) [D]. *Exact obstacle:* P is a
   statement about the **ratio**; one needs an upper bound on the numerator and a lower bound on the denominator with the **same** volume
   factor. In our theorems the mismatch is exp(V·tp′β²/8) against a target of order u^{A}: it wins only if Vβ²t ≲ A·log(1/u). This is
   Tomboulis' gap (5.14)/(5.23) (same parameter for Z and Z⁺), open since 2007. The form (5.23), R_fine ≥ R_coarse(c^U), is a Lemma P with
   an MK coarse action instead of Wilson; `mk-test/` finds no counterexample (certified at β = 1.5 and 1.75), but there is no proof.
2. **Reflection positivity / chessboard.** *Gives:* p_e ≥ 0, Jensen ⟨ψ,T^tψ⟩ ≥ ⟨ψ,Tψ⟩^t (used in Theorem L), transverse doubling at fixed β
   (`vortex-bounds/`), Tomboulis–Yaffe (twist ⇒ area law). *Obstacle:* it compares different volumes **at the same action**, never
   different spacings; and it holds verbatim for 3D ℤ₂, where P is false (`lemma-P-u1/`). Alone it cannot suffice.
3. **Monotonicity of twisted ratios.** In β at fixed torus (Lemma M, [C]) it goes the wrong way; in scale (n,β) → (2n,2β) it is refuted
   on the benchmarks (`nucleus-twist/` §3). At leading order δ = 2L_yu^{L_xL_t}: decreasing in the sides of the twist plane, **increasing**
   in the transverse side. The β-derivative of log(1−δ) is a difference of extensive plaquette sums: controlling it requires decay of
   correlations uniformly in the spacing, i.e. what one wants to prove.
4. **Comparison with 2D.** *Extends [D]:* characters with positive coefficients, twist = (−1)^{2j}, δ = 2p_odd ≥ 0, exact leading order;
   the 2D formula appears twice inside the proofs (∫W^q). *Does not extend:* (a) in 2D plaquettes are independent and everything sits
   in a function of one variable, m(b); in 3D the Bianchi identity on cubes ties them, the surface fluctuates and the entropy factor L_y
   appears. (b) In 2D the physical tension m(b) lies between 1.5 and 1.6992 at every spacing: hence κ* = 0.8828. In 3D the one-plaquette
   tension is −log u ≈ 3/(2β), but at fixed physical size one needs σ_lat ∝ 1/β²: the continuum tension (σ ∝ g⁴) is collective.
   (c) Equivalence [D, elementary]: if a·e^{−K₁ℓ²} ≤ δ_n(ℓ) ≤ b·e^{−K₂ℓ²} uniformly in n, then P holds with κ = √(K₂/K₁), C = b/a. The lower
   bound on the coarse lattice is Theorem L; **Lemma P is therefore, in substance, equivalent to a uniform upper bound on the defect, i.e.
   to Lemma U**. It is a reformulation that helps only if there is a mechanism for the single step.

## 6. Variants: monotonicity, weak form, what would suffice
- **Monotonicity δ_{n′}(ℓ) ≤ δ_n(ℓ) (κ = 1, C = 1).** [D] only for ℓ ≥ ℓ₁(n,n′) (table §3) and **only with the scale ℓ_m**. It is scale
  dependent: in string units, at leading order, δ = 4n·e^{−(L√σ)²}, which at fixed size **grows** like n (entropy factor) [S: LO]. On the
  data [N+S] (`out_check_p3d.txt` §6): the n = 2 lattice with the same δ as n = 6 at ℓ = 7; 8 has string size 7.12; 8.04 (κ_σ = 1.018;
  1.005; at ℓ = 9: 1.04, unresolved). So true monotonicity is borderline, with no margin: it is not the right target.
- **Weak form (large C, small but uniform κ).** Not easier: the difficulty is not the constants but uniformity in n′ (§5.4c).
- **What would suffice for uniform U [D | C].** (i) *Coarse input*: δ ≤ ε₀ on the three tori at n = 2. Already available [D] for 2×4×2 and 4×4×2 (β ≤ 0.32, §4), not for the
  2×2×2 cube nor for the twist in the other plane (L_y = 2: the cycle counting must be redone); the certificate of `coarse-cert/` at β ≈ 0.6–1.0 would move it to smaller sizes but is not the bottleneck (a large ℓ₀ costs only
  linearly in the gap constant). (ii) *Step* **[C]**: for n_k = 2^kn₀, δ_{n_{k+1}}(ℓ) ≤ (1+ε_k)·δ_{n_k}(κ_kℓ) with Σε_k < ∞ and Πκ_k > 0 (in
  any fixed scale), for the single twists on the three tori. It splits into **P_mid** (≈ 5 doublings from n = 2 to n ≈ 32, no small
  parameter) and **P_UV** (summable lattice corrections; sign unknown, `puv-sign/`; one would need Bałaban for twisted ratios with
  relative error, `lit-balaban-twist/`). (iii) Alternatively the MK version of the step (§5.1), the only one with an iterative scheme
  that reaches strong coupling in finitely many steps; there a bound of the type of Theorem U closes [S: the proof uses only c_j ≥ 0
  and f > 0, so it should extend to MK weights; not verified].

## 7. Verdict
- **Proved [D]** (not reviewed; Lieb–Thirring and the 2D torus formula quoted from memory; constants in double): Theorems L and U at every β;
  Lemma A; the sector-by-sector MK inequality; Lemma P with C = 1, κ ≥ 1 for pairs (n,n′) and ℓ ≥ ℓ₁(n,n′); an analytic upper bound on δ on
  coarse tori.
- **Numerical [N]:** 40/40 on exact ℤ₂, 32/32 on the MC data (uninformative for n = 3); κ_σ(2→6) ≈ 1.0 in string units [N+S].
- **Conjecture / open [C]:** Lemma P uniform in n′ at fixed ℓ (in any form), monotonicity in n, P_mid, P_UV, (5.23). None of the structural
  routes overcomes the extensive mismatch between numerator and denominator.
- **Next step.** (1) A referee from another model on Theorems L, U (steps ii–iii and the use of Lieb–Thirring). (2) Measure n = 4 and
  repeat the analysis **in string units**, to learn whether κ_σ is above or below 1 among 2, 3, 4, 6. (3) Test the comparison (5.23) in
  the case 2 → 4 with the MK weight, where the coarse side lies in the domain of Theorem U. (4) Only if a wider region is needed: write
  the polymer expansion of §3.

## Files
`p3d_bounds.py` (formulas of Theorems L, U for SU(2) and ℤ₂), `check_p3d.py` → `out_check_p3d.txt` (elementary facts; MC; windows; P-SC;
κ_LO; direct upper bounds; string units), `check_z2_exact.py` → `out_check_z2_exact.txt` (exact ℤ₂). Reads `kappa-coarse/delta_table.txt`.
