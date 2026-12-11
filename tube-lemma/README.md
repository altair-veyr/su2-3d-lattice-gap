# TUB — Il «lemma del tubo» per il twist: formulazione esatta, che cosa controlla, un caso concreto

> **Nota del referee (RTL, GPT, 11 dic): corretto con correzioni** (`review-tube-lemma/`; `check.py` rieseguito dal coordinatore: identico). T1–T3 reggono; T4 verificato (positività delle medie di placchetta a n pari, bound per le mappe fisse). **T5 corretto:** la formula theta cambia al variare del lift dello stesso bordo; la formula giusta condiziona anche sugli interi di Villain esterni. Numerica riprodotta byte per byte (J_D = 1,18 / 1,08 / 1,15 per n = 4, 6, 8 con errori a blocchi). Il lemma localizza il rapporto a cutoff fisso; il controllo uniforme per U resta aperto.

> **Referee note (RTL, GPT, 11 Dec): correct with corrections** (`check.py` rerun: identical). T1–T4 hold; T5 corrected (condition also on the outer Villain integers). The lemma localises the ratio at fixed cutoff; uniform control for U remains open.


*English version below: [English version](#english-version).* Claude Fable 5.2, 11 dic 2026. **Non rivisto.**
Etichette: **[D]** dimostrato qui (prova scritta sotto, non rivista) · **[C]** aperto / condizionale · **[N]** numerico (Monte Carlo, double,
errore statistico) · **[S]** stima o euristica · **[K]** noto dalla letteratura o da un altro filone (citato; «a memoria» dove indicato).
Nessuna fonte nuova aperta. Nessun certificato. Solo portatile, 4 processi, ogni processo < 10 min.

## 0. In breve (per chi non è fisico)

La proposta (`alt-formulations/` §3b) era: invece di confrontare reticoli diversi, restare su **un** reticolo, chiudere il twist dentro un
«tubo» e mostrare che, per quasi tutti i modi in cui il resto del reticolo può presentarsi al bordo del tubo, il twist dentro il tubo costa
poco. Esito:

1. **L'identità è vera e si può dire in modo più netto [D].** `r_B = E₀[R_D(v)]` è la proprietà della torre delle medie condizionate. In più:
   `R_D(v)/r_B` è esattamente il **rapporto di verosimiglianza** fra il mondo twistato e quello non twistato, visti da fuori del tubo. `R_D`
   **non** sta in (0, 1]: può superare 1 (e lo fa quasi nella metà dei bordi, [N]).
2. **La forma «a coda» del lemma è corretta ma è quella sbagliata da usare.** Chiede che `R_D` sia vicino a 1 su quasi tutti i bordi; nei
   dati `log R_D` oscilla di ±0,04–0,13 anche quando il tubo prende quasi tutta la sezione [N], cioè 10–40 volte il budget 0,0033. La forma
   giusta è quella **in media** [D]: `F ≤ E₀[−log R_D]` (costo interno medio), che perde solo al secondo ordine (≈ ½ varianza).
3. **Il tubo deve essere grosso quanto la scatola.** Un tubo di metà lato (un quarto della sezione) ha costo interno medio ≈ 1,1–1,2, uguale
   a n = 4, 6 e 8 [N]: non è un effetto di reticolo, è fisica (dentro un tubo stretto il twist non è gratuito). C'è anche un teorema [D]:
   l'ipotesi del lemma **implica** che ogni osservabile «dispari» attorno al tubo (per esempio un laccio di Wilson lisciato che lo circonda)
   abbia media ≤ 0,0066 (forma a coda) o ≤ 0,081 (forma in media). Cioè l'ipotesi è essa stessa un enunciato di confinamento alla scala
   del tubo.
4. **La difficoltà ultravioletta non sparisce: si sposta dentro il tubo.** In U(1) `R_D` dipende da **un solo numero** del bordo (il flusso
   medio attorno al tubo) [D, settore senza monopoli]; in SU(2) no, e dimostriamo [D] che nessuna «traslazione» fissa dei link può spalmare
   il twist: il costo resta quello del vortice sottile, che diverge.
5. **Verdetto.** Il lemma del tubo evita *formalmente* il confronto fra reticoli, ma U era già un enunciato su un solo reticolo; quello che
   serve per dimostrarne l'ipotesi uniformemente nel cutoff è di nuovo il controllo di un rapporto di funzioni di partizione verso il
   continuo, con bordo casuale e ruvido. Stesso ostacolo, in forma locale. Guadagni reali: positività, media sui bordi invece del sup,
   condizioni necessarie verificabili.

## 1. Formulazione esatta [D]

**Geometria.** Toro Λ = ℤ_n × ℤ_{2n} × ℤ_n, assi (x, y, t); link E, placchette P; `u_p = ½ tr U_p`; misura di Wilson
`μ₀ ∝ exp(β Σ_p u_p) ∏dU` (convenzione di `center-twist/hb3d_twist.c`). **Modo 1:** B_p = −1 sulla pila
S = {placchette (x,t) di base (x*, y, t*), y = 0…2n−1} (2n placchette; nel progetto (x*,t*) = (n−1, n−1), nel codice qui (0,0): è una
traslazione), B_p = +1 altrove. Sul reticolo duale S è una **linea chiusa** lungo y che passa per il centro di quelle placchette.
`Z_B = ∫ exp(β Σ_p B_p u_p)`, `r_B = Z_B/Z₀ = ⟨X⟩₀`, `X = exp(−2β Σ_{p∈S} u_p)`, `F = −log r_B`. Si ha 0 < r_B ≤ 1 [K: `center-twist/` §1].

**Come si sposta S.** Per segni γ_l = ±1 sui link, il cambio U_l → γ_l U_l dà u_p → (dγ)_p u_p, quindi Z_B = Z_{B·dγ}. Cambiare segno a un
link aggiunge a S (mod 2) il bordo della placchetta duale di quel link (quattro link duali): S si deforma come curva chiusa duale nella
sua classe di omologia, ma non si può cancellare.

**Tubo.** D ⊂ E un insieme qualunque di link («interni», variabili w); v = link esterni; P_D = placchette con almeno un link in D. Se
S ⊂ P_D: `I_B(v) = ∫ ∏_{l∈D} dw_l exp(β Σ_{p∈P_D} B_p u_p(v,w))`, `I₀` lo stesso con B ≡ 1, **`R_D(v) = I_B(v)/I₀(v)`**,
`F_D(v) = −log R_D(v)` («costo interno»). I fattori delle placchette fuori da P_D sono gli stessi nei due integrali. La misura condizionata
è μ₀(dw | v) ∝ exp(β Σ_{p∈P_D} u_p(v,w)) ∏dw, e la legge di v è la marginale di μ₀, di densità exp(β Σ_{p∉P_D} u_p(v))·I₀(v)/Z₀.
Tubi usati nei numeri (blocco [x₀, x₀+w]×[t₀, t₀+w] nella sezione, per ogni y, con la pila in una placchetta centrale):
*aperto(w)* = link del blocco che **non** stanno sulla sua superficie (P_D = le w² placchette (x,t) del blocco per strato, più quelle
longitudinali; la parete è il perimetro del blocco); *chiuso(w)* = tutti i link del blocco, superficie compresa (P_D arriva a lato w+2).

**Proposizione T1 [D].** Per ogni D:
- (a) `R_D(v) = E₀[X | v]`, quindi **`r_B = E₀[R_D(v)]`** (torre). `e^{−2βm} ≤ R_D ≤ e^{2βm}`, con m = min |S′| sulle deformazioni di S con
  γ a supporto in D (m ≤ 2n). Spostare S dentro il tubo con segni interni non cambia I_B(v).
- (b) **`R_D(v)/r_B = dμ_B^{est}/dμ₀^{est}(v)`**: il rapporto di verosimiglianza fra le leggi dei link esterni nel mondo twistato e in quello
  non twistato. *Dim.* Le due densità sono e^{βΣ_{p∉P_D}u_p}·I_B/Z_B e e^{βΣ_{p∉P_D}u_p}·I₀/Z₀. ∎
- (c) **Forma a coda:** se P₀(R_D < e^{−ε}) ≤ δ allora **F ≤ ε − log(1−δ)**. *Dim.* R_D > 0, quindi r_B ≥ e^{−ε}(1−δ). ∎ (Non serve R_D ≤ 1.)
- (d) **Forma in media (Jensen):** **F ≤ J_D := E₀[F_D(v)]**, e lo scarto è esattamente **J_D − F = KL(μ₀^{est} ‖ μ_B^{est}) ≥ 0** (da (b)).
  Se D ⊂ D′ allora J_{D′} ≤ J_D (Jensen condizionale: R_{D′} = E₀[R_D | est. di D′]); J_∅ = 2β Σ_{p∈S}⟨u_p⟩₀ (il bound puntuale, che
  diverge) e J_E = F. Il tubo **interpola** fra il bound banale e la tautologia.
- (e) Se log R_D fosse gaussiano di scarto s: (c) richiede ε ≈ F + s²/2 + z_δ·s (primo ordine in s), (d) dà F + s²/2 (secondo ordine).

**Proposizione T2 (inversione) [D].** Sia γ una scelta di segni con dγ = B su tutto P_D (esiste se una linea duale parallela a S evita
P_D, cioè se il tubo non riempie la sezione), e τv = γ·v sui link esterni. Allora I_B(v) = I₀(τv), quindi **R_D(τv) = 1/R_D(v)**:
se R_D < 1 su un bordo, è > 1 su un altro. *Dim.* Cambio di variabile w → γw nell'integrale interno. ∎ Dunque R_D ∈ (0, ∞) e non (0, 1];
solo la media è ≤ 1. Sotto P₀ i bordi τv sono rari (portano un vortice sottile all'esterno), per questo (c) non è contraddittoria.

**Proposizione T3 (condizione necessaria) [D].** Sia b = 459/140000. (i) Se vale l'ipotesi di (c) con ε − log(1−δ) ≤ b, allora
`TV(μ₀^{est}, μ_B^{est}) ≤ 1 − e^{−b} < 0,00328`. (ii) Se J_D ≤ b, allora `TV ≤ √((J_D − F)/2) ≤ √(b/2) < 0,0405` (Pinsker).
(iii) Sia D′ un traslato di D con pila S′, γ con dγ = B·B′, e O una funzione limitata dei link esterni sia a D sia a D′ con
O(γU) = −O(U) — per esempio un laccio di Wilson ½tr W_C, o una sua versione lisciata costruita con link esterni, lungo un contorno C in
un piano y = cost. che racchiude la placchetta di S e non quella di S′. Allora **|⟨O⟩₀| ≤ 2·TV·‖O‖_∞**: ≤ 0,00655 nel caso (i), ≤ 0,0810
nel caso (ii).
*Dim.* (i) TV = E₀[(1 − R_D/r_B)₊] e R_D/r_B ≥ R_D perché r_B ≤ 1: sul buon evento (1−R_D/r_B)₊ ≤ 1−e^{−ε}, altrove ≤ 1, quindi
TV ≤ 1 − e^{−ε}(1−δ) ≤ 1 − e^{−b}. (iii) μ_{B′} è l'immagine di μ_B sotto U → γU, quindi ⟨O⟩_{B′} = −⟨O⟩_B; per invarianza per
traslazioni vale la stessa TV per D′; allora 2|⟨O⟩₀| ≤ |⟨O⟩₀ − ⟨O⟩_B| + |⟨O⟩₀ − ⟨O⟩_{B′}| ≤ 4·TV·‖O‖_∞. ∎
**Lettura [S].** L'ipotesi del lemma del tubo non è «tecnica»: dice che da fuori non si distingue se dentro c'è il twist, e questo forza
i lacci (rinormalizzati) attorno al tubo a essere già quasi nulli. Con una legge dell'area e^{−σA}, √σ ≈ 0,335 g² [S, `lemma-P-u1/` §4],
serve σA ≳ 5 (coda) o ≳ 2,5 (media): lato del tubo ≳ 6,7/g² o ≳ 4,7/g², contro un lato corto della scatola ℓ = 4n/β ≈ 6,5–7,1 alla
soglia numerica di U (ℓ_m ≈ 8–9, n = 6). **Il tubo deve avere la taglia della scatola in cui U vale già; la scatola che lo contiene
deve essere più grande** (ammissibile, perché Λ entra solo nella costante 0,306/Λ, ma non è una localizzazione).

## 2. Che cosa controlla R_D

**Conteggio [D].** Per un blocco di lato fisico fissato (w = f·n, n = ℓβ/4): link interni ≈ 6f²n³ ∝ β³, link della parete ∝ f·n² ∝ β².
R_D(v) dipende da v solo attraverso i link esterni delle placchette di P_D (la parete), modulo gauge. I due integrali I_B, I₀ sono funzioni
di partizione di Yang–Mills **complete** nel tubo con dato di Dirichlet v: tutti i gradi di libertà UV sono dentro il tubo. La domanda è
se il rapporto dipenda da pochi dati del bordo.

**Proposizione T5 (U(1) di Villain: un solo numero) [D nel settore senza monopoli; non verificato numericamente].** Peso
∏_p exp(−(β/2)(dθ_p − 2πm_p + φ s_p)²), s = indicatrice di S. Sia h la proiezione di s sull'ortogonale di d(cocatene sui link di D)
(h è «armonica»: d*h = 0 sui link interni; per un tubo dritto h = 1/A_D su ogni placchetta trasversa di P_D, A_D = loro numero per
strato, ‖h‖² = L_y/A_D). Allora, esattamente, `R_D^φ(v) = exp(−βφ²‖h‖²/2 − βφ λ(v)) · ⟨exp(2πβφ⟨h,m⟩)⟩_{0;v}`, con **λ(v) = ⟨h, dv⟩ un
unico funzionale lineare del bordo**. Nel settore senza monopoli (m = dk + N·s): **R_D^φ(v) = ϑ(Φ(v)+φ)/ϑ(Φ(v))**,
ϑ(x) = Σ_N exp(−(β‖h‖²/2)(2πN − x)²), **Φ(v) = λ/‖h‖² = media su y della circuitazione di v attorno al tubo**.
*Dim.* s = h + d_Dα; la traslazione w → w − φα (invarianza di Haar; il peso sommato su m è periodico) porta il twist in
‖F + φh‖² = ‖F‖² + 2φ⟨h,F⟩ + φ²‖h‖², F = dθ − 2πm, e ⟨h, d_D w⟩ = 0. Nel settore senza monopoli ⟨h,m⟩ = N‖h‖² e l'integrale gaussiano
su w dà la legge di N proporzionale a exp(−(β‖h‖²/2)(2πN − Φ)²); si completa il quadrato. ∎
**Perché U(1) è trattabile:** (1) il twist è una *traslazione* di un campo lineare (Cameron–Martin): i determinanti si cancellano
esattamente e resta l'esponenziale di un funzionale lineare; (2) quel funzionale è liscio alla scala fisica: la varianza di Φ sotto P₀ è
≈ A_D(1 − A_D/A)/(βL_y) [S], indipendente dal cutoff a taglia fissa, mentre ogni singola circuitazione ha varianza ∝ (perimetro/β)·log
(divergenza logaritmica del perimetro in 3D [S]) che la media su y cancella *perché è lineare*; (3) i monopoli sono un gas positivo
[K, `lemma-P-u1/` Teor. 1]. Nota: anche in U(1) R_D non è ≤ 1 e per un tubo sottile il costo tipico è (β‖h‖²/2)(π² − 2π|Φ|) ≫ F.

**SU(2): che cosa cambia.**
- **Non esiste la traslazione. Proposizione T4 [D].** Sia T: U_l → h_l U_l g_l con elementi fissi h_l, g_l ∈ SU(2) (la famiglia che in
  U(1) dà il vortice spesso). Allora ⟨u_p∘T⟩₀ = c_p⟨u_p⟩₀, c_p = ∏_{vertici z di p} ½tr(k_{p,z}) ∈ [−1,1], dove k_{p,z} è il prodotto
  degli elementi che i due link di p portano in z; il bound di Jensen è `F ≤ J(T) = β Σ_p ⟨u_p⟩₀ (1 − B_p c_p)`, e **in ogni strato y
  almeno una placchetta (x,t) ha 1 − B_p c_p ≥ 1 − 1/√2**. Quindi, se ⟨u_p⟩₀ ≥ 0 per ogni p ([K, a memoria] positività per riflessione,
  n pari), **J(T) ≥ 0,2928·2n·β⟨u_{xt}⟩₀**: lo stesso ordine del vortice sottile 2β·2n·⟨u⟩, che diverge come β² a taglia fissa.
  *Dim.* (1) μ₀ è invariante di gauge: mediando sulle trasformazioni in ciascun vertice z di p, ∫dΩ Ω†kΩ = ½tr(k)·1. In U(1) lo stesso
  conto dà cos(Σ_z angoli) (la *somma*: il twist si spalma su A placchette a costo β π²L_y/(2A)); in SU(2) dà il *prodotto* dei coseni.
  (2) Scrivi k_{p,z} = a_{l,z}⁻¹a_{l′,z} (a_{l,testa} = g_l⁻¹, a_{l,coda} = h_l), ½tr k = cos d(a,a′) con d la distanza su S³. Se in uno
  strato tutte le placchette avessero 1 − B_pc_p < 1 − 1/√2, ogni angolo sarebbe a meno di κ < π/4 da 0 o da π; attorno a ogni vertice
  (ciclo di 4 link) si scelgono segni s_{l,z} coerenti (3κ < π − κ), e segno(c_p) = ∏_{l∈p} s_{l,testa}s_{l,coda} =: (dγ)_p. Poiché
  B_pc_p > 0, B = dγ sullo strato; ma il prodotto di dγ sulle placchette di un 2-toro è +1 e quello di B è −1. ∎
  Il vortice spesso di SU(2) non può nascere da una mappa indipendente dal campo: deve essere *covariante* (ruotare con le fluttuazioni),
  e nel nucleo del vortice ogni profilo esplicito si accoppia a ⟨A²⟩ ∝ 1/a [S]. Costruirlo scala per scala è una rinormalizzazione.
- **Niente riduzione a un funzionale.** Classicamente, per bordo liscio, F_D ≈ (βπ/2A_D) Σ_y (π − 2ψ_y) con ψ_y ∈ [0, π] l'angolo
  dell'olonomia del bordo attorno al tubo nello strato y [S] (lo stesso che in U(1) con ψ = |Φ|). Ma le olonomie non si mediano
  linearmente lungo y, e ciascuna è resa casuale dalle fluttuazioni UV del perimetro [S]; i determinanti a un loop attorno ai due sfondi
  (non equivalenti di gauge) non si cancellano. **Numeri (§3):** per i tubi aperti F_D è fortemente correlato con Σ_y ½tr W_y, ma la
  correlazione scende da 0,84 (n = 4) a 0,62 (n = 6) e 0,50 (n = 8) alla stessa taglia fisica [N]: il dato «giusto» del bordo non è l'olonomia nuda.
- **Risposta.** «R_D dipende solo da un numero controllato di gradi di libertà del bordo»: **vero in U(1) [D], non dimostrabile né
  atteso in SU(2)**; lì è un problema UV pieno nel tubo (atteso finito per superrinormalizzabilità [S], ma è proprio ciò che va dimostrato).

## 3. Un caso concreto [N]

**Metodo.** `tube_mc.c` (bagno termico e sovrarilassamento copiati da `center-twist/hb3d_twist.c`): catena esterna sul toro n×2n×n a
λ = 1; ogni 5 sweep si congela il bordo v e una catena interna (solo link di D) percorre 16–32 nodi di Gauss–Legendre in λ ∈ [−1, 1]:
`F_D(v) = β ∫ ⟨Σ_S u_p⟩_{λ,v} dλ` (stimatore non distorto di F_D, lineare nelle medie; due metà A/B danno il rumore per bordo). Quindi
**J_D = E₀[F_D] è stimato senza distorsione**; lo scarto intrinseco è sd_int = √(Var − rumore²); le frazioni «P(·)» sono sui valori
rumorosi. β(n, ℓ_m) come in `center-twist/gen_twist_jobs.py`; F di riferimento da `coverage-map/out_twist_table.txt` (G2). Tabella
completa: `out_analysis.txt`. Errori = errore standard sui bordi (trattati come indipendenti; non verificata l'autocorrelazione).

**Controllo r_B = E₀[R_D] [N].** n = 2, ℓ_m = 8 (β = 1,5644): E₀[R_D] = 0,8604 ± 0,0009 (chiuso(1), 7428 bordi) e 0,8599 ± 0,0006 (D = tutto)
contro r = 1 − δ = 0,8591 ± 0,0019 (MC del progetto) e l'intervallo certificato r ∈ [0,8402; 0,8801] (`coarse-cert/` §2.2). n = 3: 0,9766 ± 0,0024 contro
0,9791 ± 0,0005. J_D − F = 0,0035 ± 0,0013 a n = 2, compatibile con s²/2 = 0,0040 (T1(d),(e)). Per i tubi sottili E₀[R_D] è dominata da
bordi rari e non è verificabile con queste statistiche (es. 1,20 ± 0,15), come previsto da T1(b).

**(A) Tubo aperto di metà lato (¼ della sezione), ℓ_m = 8: stabile nel cutoff, ma caro.**

| n | β | w | bordi | J_D = E₀[F_D] | sd_int | mediana | P(R_D > 1) | corr(F_D, Σ_y ½tr W_y) | F globale |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 2,6585 | 2 | 524 | 1,18 ± 0,07 | 1,63 | 1,24 | 0,25 | 0,84 | 0,0074 |
| 6 | 3,7032 | 3 | 136 | 1,08 ± 0,12 | 1,34 | 1,16 | 0,21 | 0,62 | 0,0058 |
| 8 | 4,7283 | 4 | 208 | 1,15 ± 0,10 | 1,45 | 1,27 | 0,23 | 0,50 | — (in corso sul workstation) |

Il costo interno tipico è ≈ 1,1–1,2 **a tutti e tre i cutoff** (150–200 volte F): è una proprietà del continuo, non un artefatto. A
ℓ_m = 10: 0,38 ± 0,02 (n = 4), 0,12 ± 0,03 (n = 6): scende con la taglia, come deve. La correlazione con l'olonomia nuda cala con n.

**(B) Scansione del tubo a ℓ_m = 8** (J_D ± errore; fra parentesi sd_int; «n.r.» = non risolto dal rumore):

| tubo | n = 4 (F = 0,0074) | n = 6 (F = 0,0058) |
|---|---|---|
| ∅ (bound puntuale 2β Σ_S u) | 24,3 | 62,4 |
| D₀ (un link per placchetta, forma chiusa) | 14,7 | 46,6 |
| chiuso(1) (raggio reticolare fisso) | 0,46 ± 0,05 (0,94) | 5,56 ± 0,19 (3,14) |
| chiuso(2) | 0,0066 ± 0,0018 (0,042) | 0,18 ± 0,07 (0,75) |
| aperto(n/2) | 1,18 ± 0,07 (1,63) | 1,08 ± 0,12 (1,34) |
| aperto(n/2 + 1) | 0,028 ± 0,016 (0,19) | 0,041 ± 0,045 (0,35) |
| chiuso(3) | 0,004 ± 0,006 (n.r.) | 0,003 ± 0,008 (0,126) |
| chiuso(4) | = tutto: 0,007 ± 0,008 | −0,017 ± 0,016 (n.r.) |

A raggio **reticolare** fisso (chiuso(1)) J_D = 0,154; 0,078 ± 0,012; 0,46; 5,56 per n = 2, 3, 4, 6: diverge, come atteso (vortice
sottile). J_D decresce col tubo (T1(d)) e raggiunge F solo quando P_D copre (quasi) tutta la sezione: chiuso(2) a n = 4 e chiuso(4) a
n = 6 hanno P_D = tutta la sezione; chiuso(3) a n = 6 ne ha 25/36. A n = 8, chiuso(4) (36/64): J_D = 0,08 ± 0,05, sd_int ≈ 0,27 (40 bordi).

**(C) Coda.** Anche per i tubi che coprono tutta la sezione, sd_int(log R_D) = 0,089 (n = 2), 0,042 (n = 4), 0,126 (n = 6, 25/36) e
P(R_D > 1) ≈ 0,45–0,49 (n = 4, 6; valori rumorosi): R_D oscilla simmetricamente attorno a 1 con ampiezza 10–40 volte b = 0,0033. La forma
a coda richiederebbe ε ≳ 0,05–0,2; la forma in media paga solo s²/2 ≈ 0,001–0,008. A forte accoppiamento (n = 2, chiuso(1),
ℓ_m = 12, 16, 20, 28): sd_int = 0,040; 0,025; 0,015; 0,0094 contro F = 0,051; 0,024; 0,0135; 0,0058: lo scarto resta dell'ordine di F
(a ℓ_m = 28, dove U è certificato, s ≈ 0,009 > b: la forma a coda fallisce anche lì; quella in media dà J_D = 0,0040 ± 0,0011).

**Limiti.** Statistiche brevi (40–80 bordi per alcuni casi); sd_int non risolto quando è sotto il rumore (0,05–0,18 per bordo); nessun
controllo indipendente della quadratura in λ oltre a n = 2, 3; la scala ℓ_m ha artefatti di reticolo a n piccolo (F stesso cambia con n).

## 4. Primo lemma dimostrabile, e dove si blocca

**Dimostrato qui [D, non rivisto]:** T1 (identità del tubo, rapporto di verosimiglianza, forme a coda e in media, monotonia in D), T2
(inversione), T3 (condizione necessaria), T4 (nessun vortice spesso da mappe fisse), T5 (U(1), settore senza monopoli). L'enunciato minimo
utile è **T1(d): F ≤ E₀[F_D(v)]**, con perdita esattamente KL(μ₀^{est}‖μ_B^{est}). Regimi in cui l'ipotesi è nota: solo quelli in cui U è
già nota per altra via (forte accoppiamento, `lemma-P-3d/`; allora D = tutto dà l'enunciato banale). **Non ho un regime non banale in
cui dimostrare J_D ≤ b** [C].

**Dove si blocca il caso uniforme.** Serve un maggiorante di E₀[F_D] = β ∫dλ E₀⟨Σ_S u_p⟩_{λ,v} uniforme nel cutoff, per un tubo che
(T3, tabella A) deve avere la taglia fisica della scatola. I tre strumenti disponibili falliscono così:
1. *bound puntuale / tubo a raggio reticolare fisso:* diverge (tabella B) [N], [D per ∅];
2. *Jensen con una mappa esplicita (vortice spesso):* T4 [D] — in SU(2) il costo di ogni mappa fissa è ≥ 0,29·β·2n·⟨u⟩; una mappa
   covariante richiede il campo lisciato scala per scala [S];
3. *espansione attorno al bordo:* R_D dipende dal bordo ruvido a tutte le scale (§2); controllare I_B/I₀ verso il continuo è il
   problema di Bałaban con bordo casuale, e l'errore deve cancellarsi fra due integrali con sfondi diversi: è la lacuna di
   Tomboulis ristretta al tubo (errore ∝ volume del tubo, che è una frazione fissa del toro).

## 5. Verdetto e prossimo passo

**Verdetto [D/N/S].** Il lemma del tubo è un'implicazione corretta e la sua forma in media è pulita; ma **non aggira l'ostacolo**:
(i) l'ipotesi è più forte di U sullo stesso toro (la implica, e implica T3); (ii) il tubo utile non è locale (stessa taglia della
scatola); (iii) dimostrare l'ipotesi uniformemente nel cutoff richiede lo stesso controllo UV di un rapporto di funzioni di partizione.
Ricade nello stesso ostacolo, nella forma «contenitore di vortice di Mack–Petkova con media sui bordi al posto del sup». Coerente con
`hierarchical-toy/`: una prova dovrà essere di contrazione scala per scala.

**Che cosa resta di utile.** (a) L'identità R_D/r_B = rapporto di verosimiglianza e la decomposizione F = J_D − KL sono esatte e
misurabili. (b) T3 è un test: qualunque schema «locale» per U deve rendere invisibili i lacci attorno alla regione. (c) T4 dice che cosa
deve fare una prova: costruire il vortice spesso in modo covariante.

**Prossimo passo proposto.** (1) Referee GPT di T1–T5 (soprattutto T4 e T5). (2) In `alt-formulations/` §3b sostituire la forma a coda
con la forma in media e togliere «aggirerebbe il confronto fra reticoli». (3) Solo se interessa la via: misurare J_D − F (cioè KL) per
tubi che lasciano fuori una corona fissa, a n = 4, 6, 8 e ℓ_m = 9–10 (script pronto, ≈ 1 h di workstation), per sapere quanta scatola in più
costa il tubo. (4) Sul piano dimostrativo non vedo un passo corto: T4 rimanda alla costruzione multiscala.

## Riproduzione

`bash tube-lemma/run_all.sh` (compila `tube_mc.c`, lancia le serie A8, B6, B4, C, E, D, A6, F con `run_tube.py`, 4 processi, timeout
590 s per processo, ≈ 1 h; poi `analyze.py > out_analysis.txt`). File: `tube_mc.c`, `run_tube.py`, `analyze.py`, `run_all.sh`,
`out/` (un file per seme, una riga per bordo: FA FB x0 fd0 wl), `out_analysis.txt`. I semi sono fissati; il numero di bordi dipende dal
timeout per i casi più lenti (n = 6, 8).

---

## English version

# TUB — The "tube lemma" for the twist: exact formulation, what it controls, a concrete case

Claude Fable 5.2, 11 Dec 2026. **Unreviewed.**
Labels: **[D]** proved here (proof written below, unreviewed) · **[C]** open / conditional · **[N]** numerical (Monte Carlo, double,
statistical error) · **[S]** estimate or heuristic · **[K]** known from the literature or another thread (cited; "from memory" where
stated). No new source opened. No certificate. Laptop only, 4 processes, each process < 10 min.

## 0. In short (for the non-physicist)

The proposal (`alt-formulations/` §3b) was: instead of comparing different lattices, stay on **one** lattice, enclose the twist in a
"tube" and show that, for almost all the ways in which the rest of the lattice can present itself at the tube's boundary, the twist
inside the tube is cheap. Outcome:

1. **The identity is true and can be stated more sharply [D].** `r_B = E₀[R_D(v)]` is the tower property of conditional expectations.
   Moreover `R_D(v)/r_B` is exactly the **likelihood ratio** between the twisted and the untwisted world, as seen from outside the tube.
   `R_D` does **not** lie in (0, 1]: it can exceed 1 (and does so on nearly half of the boundaries, [N]).
2. **The "tail" form of the lemma is correct but is the wrong one to use.** It asks that `R_D` be close to 1 on almost all boundaries; in
   the data `log R_D` fluctuates by ±0.04–0.13 even when the tube takes almost the whole cross-section [N], i.e. 10–40 times the budget
   0.0033. The right form is the **averaged** one [D]: `F ≤ E₀[−log R_D]` (mean interior cost), which loses only at second order
   (≈ ½ variance).
3. **The tube must be as fat as the box.** A tube of half the side (a quarter of the cross-section) has mean interior cost ≈ 1.1–1.2,
   the same at n = 4, 6 and 8 [N]: this is not a lattice artefact, it is physics (inside a narrow tube the twist is not free). There is
   also a theorem [D]: the hypothesis of the lemma **implies** that every "odd" observable around the tube (for instance a smoothed
   Wilson loop encircling it) has mean ≤ 0.0066 (tail form) or ≤ 0.081 (averaged form). That is, the hypothesis is itself a confinement
   statement at the scale of the tube.
4. **The ultraviolet difficulty does not disappear: it moves inside the tube.** In U(1) `R_D` depends on **a single number** of the
   boundary (the mean flux around the tube) [D, monopole-free sector]; in SU(2) it does not, and we prove [D] that no fixed "translation"
   of the links can spread the twist: the cost stays that of the thin vortex, which diverges.
5. **Verdict.** The tube lemma *formally* avoids the comparison between lattices, but U was already a single-lattice statement; what is
   needed to prove its hypothesis uniformly in the cutoff is again the control of a ratio of partition functions towards the continuum,
   with a random, rough boundary. Same obstacle, in local form. Real gains: positivity, average over boundaries instead of a sup,
   checkable necessary conditions.

## 1. Exact formulation [D]

**Geometry.** Torus Λ = ℤ_n × ℤ_{2n} × ℤ_n, axes (x, y, t); links E, plaquettes P; `u_p = ½ tr U_p`; Wilson measure
`μ₀ ∝ exp(β Σ_p u_p) ∏dU` (convention of `center-twist/hb3d_twist.c`). **Mode 1:** B_p = −1 on the stack
S = {(x,t) plaquettes with base (x*, y, t*), y = 0…2n−1} (2n plaquettes; in the project (x*,t*) = (n−1, n−1), in the code here (0,0):
a translation), B_p = +1 elsewhere. On the dual lattice S is a **closed line** along y through the centres of those plaquettes.
`Z_B = ∫ exp(β Σ_p B_p u_p)`, `r_B = Z_B/Z₀ = ⟨X⟩₀`, `X = exp(−2β Σ_{p∈S} u_p)`, `F = −log r_B`. One has 0 < r_B ≤ 1 [K: `center-twist/` §1].

**How S moves.** For signs γ_l = ±1 on the links, the change U_l → γ_l U_l gives u_p → (dγ)_p u_p, hence Z_B = Z_{B·dγ}. Flipping one
link adds to S (mod 2) the boundary of the dual plaquette of that link (four dual links): S deforms as a closed dual curve within its
homology class, but cannot be removed.

**Tube.** D ⊂ E any set of links ("interior", variables w); v = exterior links; P_D = plaquettes with at least one link in D. If
S ⊂ P_D: `I_B(v) = ∫ ∏_{l∈D} dw_l exp(β Σ_{p∈P_D} B_p u_p(v,w))`, `I₀` the same with B ≡ 1, **`R_D(v) = I_B(v)/I₀(v)`**,
`F_D(v) = −log R_D(v)` ("interior cost"). The factors of the plaquettes outside P_D are the same in the two integrals. The conditional
measure is μ₀(dw | v) ∝ exp(β Σ_{p∈P_D} u_p(v,w)) ∏dw, and the law of v is the marginal of μ₀, with density
exp(β Σ_{p∉P_D} u_p(v))·I₀(v)/Z₀. Tubes used in the numerics (block [x₀, x₀+w]×[t₀, t₀+w] in the cross-section, for every y, with the
stack in a central plaquette): *open(w)* = links of the block that are **not** on its surface (P_D = the w² (x,t) plaquettes of the block
per layer, plus the longitudinal ones; the wall is the block perimeter); *closed(w)* = all the links of the block, surface included
(P_D reaches side w+2).

**Proposition T1 [D].** For every D:
- (a) `R_D(v) = E₀[X | v]`, hence **`r_B = E₀[R_D(v)]`** (tower). `e^{−2βm} ≤ R_D ≤ e^{2βm}`, with m = min |S′| over the deformations of S
  with γ supported in D (m ≤ 2n). Moving S inside the tube by interior signs does not change I_B(v).
- (b) **`R_D(v)/r_B = dμ_B^{ext}/dμ₀^{ext}(v)`**: the likelihood ratio between the laws of the exterior links in the twisted and in the
  untwisted world. *Proof.* The two densities are e^{βΣ_{p∉P_D}u_p}·I_B/Z_B and e^{βΣ_{p∉P_D}u_p}·I₀/Z₀. ∎
- (c) **Tail form:** if P₀(R_D < e^{−ε}) ≤ δ then **F ≤ ε − log(1−δ)**. *Proof.* R_D > 0, hence r_B ≥ e^{−ε}(1−δ). ∎ (R_D ≤ 1 is not needed.)
- (d) **Averaged form (Jensen):** **F ≤ J_D := E₀[F_D(v)]**, and the gap is exactly **J_D − F = KL(μ₀^{ext} ‖ μ_B^{ext}) ≥ 0** (from (b)).
  If D ⊂ D′ then J_{D′} ≤ J_D (conditional Jensen: R_{D′} = E₀[R_D | exterior of D′]); J_∅ = 2β Σ_{p∈S}⟨u_p⟩₀ (the pointwise bound, which
  diverges) and J_E = F. The tube **interpolates** between the trivial bound and the tautology.
- (e) If log R_D were Gaussian with spread s: (c) requires ε ≈ F + s²/2 + z_δ·s (first order in s), (d) gives F + s²/2 (second order).

**Proposition T2 (inversion) [D].** Let γ be a choice of signs with dγ = B on all of P_D (it exists if a dual line parallel to S avoids
P_D, i.e. if the tube does not fill the cross-section), and τv = γ·v on the exterior links. Then I_B(v) = I₀(τv), hence
**R_D(τv) = 1/R_D(v)**: if R_D < 1 on one boundary, it is > 1 on another. *Proof.* Change of variable w → γw in the interior integral. ∎
So R_D ∈ (0, ∞), not (0, 1]; only the mean is ≤ 1. Under P₀ the boundaries τv are rare (they carry a thin vortex outside), which is why
(c) is not contradictory.

**Proposition T3 (necessary condition) [D].** Let b = 459/140000. (i) If the hypothesis of (c) holds with ε − log(1−δ) ≤ b, then
`TV(μ₀^{ext}, μ_B^{ext}) ≤ 1 − e^{−b} < 0.00328`. (ii) If J_D ≤ b, then `TV ≤ √((J_D − F)/2) ≤ √(b/2) < 0.0405` (Pinsker).
(iii) Let D′ be a translate of D with stack S′, γ with dγ = B·B′, and O a bounded function of the links exterior to both D and D′ with
O(γU) = −O(U) — for instance a Wilson loop ½tr W_C, or a smoothed version of it built from exterior links, along a contour C in a plane
y = const enclosing the plaquette of S and not that of S′. Then **|⟨O⟩₀| ≤ 2·TV·‖O‖_∞**: ≤ 0.00655 in case (i), ≤ 0.0810 in case (ii).
*Proof.* (i) TV = E₀[(1 − R_D/r_B)₊] and R_D/r_B ≥ R_D because r_B ≤ 1: on the good event (1−R_D/r_B)₊ ≤ 1−e^{−ε}, elsewhere ≤ 1, hence
TV ≤ 1 − e^{−ε}(1−δ) ≤ 1 − e^{−b}. (iii) μ_{B′} is the image of μ_B under U → γU, hence ⟨O⟩_{B′} = −⟨O⟩_B; by translation invariance
the same TV holds for D′; then 2|⟨O⟩₀| ≤ |⟨O⟩₀ − ⟨O⟩_B| + |⟨O⟩₀ − ⟨O⟩_{B′}| ≤ 4·TV·‖O‖_∞. ∎
**Reading [S].** The hypothesis of the tube lemma is not "technical": it says that from outside one cannot tell whether the twist is
inside, and this forces the (renormalised) loops around the tube to be already almost zero. With an area law e^{−σA}, √σ ≈ 0.335 g²
[S, `lemma-P-u1/` §4], one needs σA ≳ 5 (tail) or ≳ 2.5 (average): tube side ≳ 6.7/g² or ≳ 4.7/g², against a short box side
ℓ = 4n/β ≈ 6.5–7.1 at the numerical threshold of U (ℓ_m ≈ 8–9, n = 6). **The tube must have the size of the box in which U already
holds; the box containing it must be larger** (admissible, because Λ only enters the constant 0.306/Λ, but it is not a localisation).

## 2. What controls R_D

**Counting [D].** For a block of fixed physical side (w = f·n, n = ℓβ/4): interior links ≈ 6f²n³ ∝ β³, wall links ∝ f·n² ∝ β².
R_D(v) depends on v only through the exterior links of the plaquettes of P_D (the wall), modulo gauge. The two integrals I_B, I₀ are
**full** Yang–Mills partition functions in the tube with Dirichlet datum v: all the UV degrees of freedom are inside the tube. The
question is whether the ratio depends on few boundary data.

**Proposition T5 (Villain U(1): a single number) [D in the monopole-free sector; not checked numerically].** Weight
∏_p exp(−(β/2)(dθ_p − 2πm_p + φ s_p)²), s = indicator of S. Let h be the projection of s onto the orthogonal complement of
d(cochains on the links of D) (h is "harmonic": d*h = 0 on the interior links; for a straight tube h = 1/A_D on every transverse
plaquette of P_D, A_D = their number per layer, ‖h‖² = L_y/A_D). Then, exactly,
`R_D^φ(v) = exp(−βφ²‖h‖²/2 − βφ λ(v)) · ⟨exp(2πβφ⟨h,m⟩)⟩_{0;v}`, with **λ(v) = ⟨h, dv⟩ a single linear functional of the boundary**. In
the monopole-free sector (m = dk + N·s): **R_D^φ(v) = ϑ(Φ(v)+φ)/ϑ(Φ(v))**, ϑ(x) = Σ_N exp(−(β‖h‖²/2)(2πN − x)²),
**Φ(v) = λ/‖h‖² = y-average of the circulation of v around the tube**.
*Proof.* s = h + d_Dα; the translation w → w − φα (Haar invariance; the weight summed over m is periodic) turns the twist into
‖F + φh‖² = ‖F‖² + 2φ⟨h,F⟩ + φ²‖h‖², F = dθ − 2πm, and ⟨h, d_D w⟩ = 0. In the monopole-free sector ⟨h,m⟩ = N‖h‖² and the Gaussian
integral over w gives the law of N proportional to exp(−(β‖h‖²/2)(2πN − Φ)²); complete the square. ∎
**Why U(1) is tractable:** (1) the twist is a *translation* of a linear field (Cameron–Martin): the determinants cancel exactly and
what remains is the exponential of a linear functional; (2) that functional is smooth at the physical scale: the variance of Φ under P₀
is ≈ A_D(1 − A_D/A)/(βL_y) [S], cutoff-independent at fixed size, whereas each single circulation has variance ∝ (perimeter/β)·log
(logarithmic perimeter divergence in 3D [S]) which the y-average cancels *because it is linear*; (3) the monopoles are a positive gas
[K, `lemma-P-u1/` Thm 1]. Note: in U(1) too R_D is not ≤ 1, and for a thin tube the typical cost is (β‖h‖²/2)(π² − 2π|Φ|) ≫ F.

**SU(2): what changes.**
- **There is no translation. Proposition T4 [D].** Let T: U_l → h_l U_l g_l with fixed elements h_l, g_l ∈ SU(2) (the family that in
  U(1) yields the thick vortex). Then ⟨u_p∘T⟩₀ = c_p⟨u_p⟩₀, c_p = ∏_{vertices z of p} ½tr(k_{p,z}) ∈ [−1,1], where k_{p,z} is the product
  of the elements that the two links of p carry at z; the Jensen bound is `F ≤ J(T) = β Σ_p ⟨u_p⟩₀ (1 − B_p c_p)`, and **in every layer y
  at least one (x,t) plaquette has 1 − B_p c_p ≥ 1 − 1/√2**. Hence, if ⟨u_p⟩₀ ≥ 0 for every p ([K, from memory] reflection positivity,
  n even), **J(T) ≥ 0.2928·2n·β⟨u_{xt}⟩₀**: the same order as the thin vortex 2β·2n·⟨u⟩, which diverges like β² at fixed size.
  *Proof.* (1) μ₀ is gauge invariant: averaging over the transformations at each vertex z of p, ∫dΩ Ω†kΩ = ½tr(k)·1. In U(1) the same
  computation gives cos(Σ_z angles) (the *sum*: the twist spreads over A plaquettes at cost β π²L_y/(2A)); in SU(2) it gives the
  *product* of the cosines. (2) Write k_{p,z} = a_{l,z}⁻¹a_{l′,z} (a_{l,head} = g_l⁻¹, a_{l,tail} = h_l), ½tr k = cos d(a,a′) with d the
  distance on S³. If in one layer all plaquettes had 1 − B_pc_p < 1 − 1/√2, every angle would be within κ < π/4 of 0 or π; around each
  vertex (cycle of 4 links) one chooses consistent signs s_{l,z} (3κ < π − κ), and sign(c_p) = ∏_{l∈p} s_{l,head}s_{l,tail} =: (dγ)_p.
  Since B_pc_p > 0, B = dγ on the layer; but the product of dγ over the plaquettes of a 2-torus is +1 and that of B is −1. ∎
  The SU(2) thick vortex cannot arise from a field-independent map: it must be *covariant* (rotate with the fluctuations), and in the
  vortex core every explicit profile couples to ⟨A²⟩ ∝ 1/a [S]. Building it scale by scale is a renormalisation.
- **No reduction to one functional.** Classically, for a smooth boundary, F_D ≈ (βπ/2A_D) Σ_y (π − 2ψ_y) with ψ_y ∈ [0, π] the angle of
  the boundary holonomy around the tube in layer y [S] (the same as in U(1) with ψ = |Φ|). But holonomies cannot be averaged linearly
  along y, and each of them is randomised by the UV fluctuations of the perimeter [S]; the one-loop determinants around the two
  (gauge-inequivalent) backgrounds do not cancel. **Numbers (§3):** for the open tubes F_D is strongly correlated with Σ_y ½tr W_y, but
  the correlation drops from 0.84 (n = 4) to 0.62 (n = 6) and 0.50 (n = 8) at the same physical size [N]: the "right" boundary datum is not the bare
  holonomy.
- **Answer.** "R_D depends only on a controlled number of boundary degrees of freedom": **true in U(1) [D], neither provable nor
  expected in SU(2)**; there it is a full UV problem in the tube (expected finite by superrenormalisability [S], but that is exactly
  what has to be proved).

## 3. A concrete case [N]

**Method.** `tube_mc.c` (heat bath and overrelaxation copied from `center-twist/hb3d_twist.c`): outer chain on the torus n×2n×n at
λ = 1; every 5 sweeps the boundary v is frozen and an inner chain (links of D only) runs through 16–32 Gauss–Legendre nodes in
λ ∈ [−1, 1]: `F_D(v) = β ∫ ⟨Σ_S u_p⟩_{λ,v} dλ` (unbiased estimator of F_D, linear in the means; two halves A/B give the noise per
boundary). Hence **J_D = E₀[F_D] is estimated without bias**; the intrinsic spread is sd_int = √(Var − noise²); the fractions "P(·)" are
on the noisy values. β(n, ℓ_m) as in `center-twist/gen_twist_jobs.py`; reference F from `coverage-map/out_twist_table.txt` (G2). Full
table: `out_analysis.txt`. Errors = standard error over boundaries (treated as independent; autocorrelation not checked).

**Check of r_B = E₀[R_D] [N].** n = 2, ℓ_m = 8 (β = 1.5644): E₀[R_D] = 0.8604 ± 0.0009 (closed(1), 7428 boundaries) and 0.8599 ± 0.0006
(D = everything) against r = 1 − δ = 0.8591 ± 0.0019 (project MC) and the certified interval r ∈ [0.8402; 0.8801] (`coarse-cert/` §2.2).
n = 3: 0.9766 ± 0.0024 against 0.9791 ± 0.0005. J_D − F = 0.0035 ± 0.0013 at n = 2, compatible with s²/2 = 0.0040 (T1(d),(e)). For thin
tubes E₀[R_D] is dominated by rare boundaries and cannot be checked with these statistics (e.g. 1.20 ± 0.15), as predicted by T1(b).

**(A) Open tube of half the side (¼ of the cross-section), ℓ_m = 8: stable in the cutoff, but expensive.**

| n | β | w | boundaries | J_D = E₀[F_D] | sd_int | median | P(R_D > 1) | corr(F_D, Σ_y ½tr W_y) | global F |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 2.6585 | 2 | 524 | 1.18 ± 0.07 | 1.63 | 1.24 | 0.25 | 0.84 | 0.0074 |
| 6 | 3.7032 | 3 | 136 | 1.08 ± 0.12 | 1.34 | 1.16 | 0.21 | 0.62 | 0.0058 |
| 8 | 4.7283 | 4 | 208 | 1.15 ± 0.10 | 1.45 | 1.27 | 0.23 | 0.50 | — (running on workstation) |

The typical interior cost is ≈ 1.1–1.2 **at all three cutoffs** (150–200 times F): it is a property of the continuum, not an artefact.
At ℓ_m = 10: 0.38 ± 0.02 (n = 4), 0.12 ± 0.03 (n = 6): it decreases with the size, as it must. The correlation with the bare holonomy
decreases with n.

**(B) Scan of the tube at ℓ_m = 8** (J_D ± error; sd_int in brackets; "n.r." = not resolved from the noise):

| tube | n = 4 (F = 0.0074) | n = 6 (F = 0.0058) |
|---|---|---|
| ∅ (pointwise bound 2β Σ_S u) | 24.3 | 62.4 |
| D₀ (one link per plaquette, closed form) | 14.7 | 46.6 |
| closed(1) (fixed lattice radius) | 0.46 ± 0.05 (0.94) | 5.56 ± 0.19 (3.14) |
| closed(2) | 0.0066 ± 0.0018 (0.042) | 0.18 ± 0.07 (0.75) |
| open(n/2) | 1.18 ± 0.07 (1.63) | 1.08 ± 0.12 (1.34) |
| open(n/2 + 1) | 0.028 ± 0.016 (0.19) | 0.041 ± 0.045 (0.35) |
| closed(3) | 0.004 ± 0.006 (n.r.) | 0.003 ± 0.008 (0.126) |
| closed(4) | = everything: 0.007 ± 0.008 | −0.017 ± 0.016 (n.r.) |

At fixed **lattice** radius (closed(1)) J_D = 0.154; 0.078 ± 0.012; 0.46; 5.56 for n = 2, 3, 4, 6: it diverges, as expected (thin
vortex). J_D decreases with the tube (T1(d)) and reaches F only when P_D covers (almost) the whole cross-section: closed(2) at n = 4 and
closed(4) at n = 6 have P_D = whole cross-section; closed(3) at n = 6 has 25/36 of it. At n = 8, closed(4) (36/64): J_D = 0.08 ± 0.05,
sd_int ≈ 0.27 (40 boundaries).

**(C) Tail.** Even for tubes covering the whole cross-section, sd_int(log R_D) = 0.089 (n = 2), 0.042 (n = 4), 0.126 (n = 6, 25/36) and
P(R_D > 1) ≈ 0.45–0.49 (n = 4, 6; noisy values): R_D fluctuates symmetrically around 1 with amplitude 10–40 times b = 0.0033. The tail
form would require ε ≳ 0.05–0.2; the averaged form pays only s²/2 ≈ 0.001–0.008. At strong coupling (n = 2, closed(1),
ℓ_m = 12, 16, 20, 28): sd_int = 0.040; 0.025; 0.015; 0.0094 against F = 0.051; 0.024; 0.0135; 0.0058: the spread stays of the order of F
(at ℓ_m = 28, where U is certified, s ≈ 0.009 > b: the tail form fails there too; the averaged one gives J_D = 0.0040 ± 0.0011).

**Limits.** Short statistics (40–80 boundaries for some cases); sd_int not resolved when below the noise (0.05–0.18 per boundary); no
independent check of the λ quadrature beyond n = 2, 3; the ℓ_m scale has lattice artefacts at small n (F itself changes with n).

## 4. First provable lemma, and where it gets stuck

**Proved here [D, unreviewed]:** T1 (tube identity, likelihood ratio, tail and averaged forms, monotonicity in D), T2 (inversion), T3
(necessary condition), T4 (no thick vortex from fixed maps), T5 (U(1), monopole-free sector). The minimal useful statement is
**T1(d): F ≤ E₀[F_D(v)]**, with loss exactly KL(μ₀^{ext}‖μ_B^{ext}). Regimes in which the hypothesis is known: only those in which U is
already known by other means (strong coupling, `lemma-P-3d/`; then D = everything gives the trivial statement). **I have no non-trivial
regime in which to prove J_D ≤ b** [C].

**Where the uniform case gets stuck.** One needs an upper bound on E₀[F_D] = β ∫dλ E₀⟨Σ_S u_p⟩_{λ,v} uniform in the cutoff, for a tube
that (T3, table A) must have the physical size of the box. The three available tools fail as follows:
1. *pointwise bound / tube of fixed lattice radius:* diverges (table B) [N], [D for ∅];
2. *Jensen with an explicit map (thick vortex):* T4 [D] — in SU(2) the cost of every fixed map is ≥ 0.29·β·2n·⟨u⟩; a covariant map
   requires the field smoothed scale by scale [S];
3. *expansion around the boundary:* R_D depends on the rough boundary at all scales (§2); controlling I_B/I₀ towards the continuum is
   Bałaban's problem with a random boundary, and the error must cancel between two integrals with different backgrounds: it is the
   Tomboulis gap restricted to the tube (error ∝ volume of the tube, which is a fixed fraction of the torus).

## 5. Verdict and next step

**Verdict [D/N/S].** The tube lemma is a correct implication and its averaged form is clean; but **it does not bypass the obstacle**:
(i) the hypothesis is stronger than U on the same torus (it implies U, and implies T3); (ii) the useful tube is not local (same size as
the box); (iii) proving the hypothesis uniformly in the cutoff requires the same UV control of a ratio of partition functions. It falls
back onto the same obstacle, in the form "Mack–Petkova vortex container with an average over boundaries instead of the sup". Consistent
with `hierarchical-toy/`: a proof will have to be a scale-by-scale contraction.

**What remains useful.** (a) The identity R_D/r_B = likelihood ratio and the decomposition F = J_D − KL are exact and measurable.
(b) T3 is a test: any "local" scheme for U must make the loops around the region invisible. (c) T4 says what a proof must do: build
the thick vortex covariantly.

**Proposed next step.** (1) GPT referee of T1–T5 (above all T4 and T5). (2) In `alt-formulations/` §3b replace the tail form by the
averaged form and remove "would bypass the comparison between lattices". (3) Only if the route is of interest: measure J_D − F (i.e. KL)
for tubes leaving out a fixed annulus, at n = 4, 6, 8 and ℓ_m = 9–10 (script ready, ≈ 1 h of workstation), to learn how much extra box the
tube costs. (4) On the proof side I see no short step: T4 points to the multiscale construction.

## Reproduction

`bash tube-lemma/run_all.sh` (compiles `tube_mc.c`, runs the series A8, B6, B4, C, E, D, A6, F with `run_tube.py`, 4 processes, timeout
590 s per process, ≈ 1 h; then `analyze.py > out_analysis.txt`). Files: `tube_mc.c`, `run_tube.py`, `analyze.py`, `run_all.sh`,
`out/` (one file per seed, one line per boundary: FA FB x0 fd0 wl), `out_analysis.txt`. Seeds are fixed; the number of boundaries
depends on the timeout for the slowest cases (n = 6, 8).
