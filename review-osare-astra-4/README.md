# review-osare-astra-4 · Referee di OSA4 (quattro punti sulla semiretta; SU(2) 2D; flusso a taglia arbitraria)

*English version below: [English version](#english-version)*

Referee: Claude (Opus 5.5), 13 dic 2026. Oggetto: `osare-astra-4/README.md`, `check.py`, `check.out` (GPT Astra 6.3, non
rivisto; hash in `out/inputs.sha256`). Scritto solo in questa cartella; nessun commit, nessuna installazione, nessuna
workstation remota; calcoli locali a 1 thread, ≈ 11 s in tutto. **Stato: questo referee non è stato a sua volta rivisto.**
Avvertenza di famiglia: i lemmi D1, D4, R1.a, il criterio del gap e la catena OSA3/ROA3 sono usati come dati (già rivisti
altrove), non ridimostrati qui.

Etichette: **[D]** dimostrato (prova scritta o ricontrollata riga per riga); **[cert]** certificato con ipotesi; **[N]**
numerico; **[C]** congettura; **[S]** interpretazione. Maggioranti per eccesso, minoranti e margini per difetto.

## 0. Verdetti

| Punto | Verdetto | Etichetta |
|---|---|---|
| 1. Teorema dei quattro punti (§1): seme e ≤ 0,05 sulla griglia β_j = jh + ipotesi (K4) sul quarto cumulante ⇒ Δ_n < 0,0430 per ogni β grande, n/β → 4t | **corretto con correzioni (redazionali)** | [D dato il seme, (K4) e D1, D4, R1.a, criterio del gap] |
| 1a. Soglie in aritmetica razionale | **corrette**: 5B/4 + 3·0,6/128 ≤ 0,04299316 < 0,0430 (margine ≥ 6,84·10⁻⁶); con il peso esatto 9/8 si ha ≤ 0,04010009 | [D], `indep_rational.py` |
| 1b. (K4) è enunciata in modo preciso? | **sì** (grandezza, scala e segno chiari); due imprecisioni di forma | — |
| 1c. (K4) contiene (M_δ) di nascosto? | **no**: nessuna delle due implica l'altra; (K4) vale nel fotone U(1), dove (M_δ) è falsa | [D] (esempi) + [N] |
| 1d. Modelli giocattolo | (K4) **vale** nel gaussiano [D], nel fotone di Villain U(1) 3D per β ≳ 3,89 [N] e in SU(2) 2D [N]. **U(1) è escluso solo dal seme**, non da (K4) | [N], `toy_hyp2.py` |
| 1e. Condizione alternativa (Z senza zeri in un disco di raggio β^p, p > 3/4) | **corretta** | [D] |
| 2. SU(2) Wilson 2D: D(r²A, b′) ≤ D(A, b) per b′ ≤ r²(b−1), tutte le rappresentazioni | **corretto** | [D]; [N] 0 violazioni su 3 960 disuguaglianze fra rapporti di Bessel e 30 tori, `su2_2d_refine.py` |
| 3a. Teorema del flusso da base 4 a base n qualsiasi (n ≥ 3, Δ_n ≤ 0,0449), s = log(1/0,00028)/4 | **corretto** (con le correzioni redazionali di ROA3, ereditate) | [D dato il seme]; costanti [cert] ereditate e rieseguite |
| 3b. Ritorno parziale (dati spettrali su una fetta ⇒ e(l) < 0,060) | **corretto**; in realtà e(l) < 0,0493, quindi basta la versione con 4 | [D] |
| 3c. «Il solo settore dispari non basta per P3» | **corretto** come ostruzione spettrale astratta (non è un teorema su Wilson, e OSA4 lo dice) | [D] |
| 4. Riesecuzione di `check.py` | **identica byte per byte** a `check.out` | [N] |

**In una frase.** Il teorema dei quattro punti è giusto e sostituisce davvero (M_δ) con un'ipotesi di regolarità che non
porta fisica: (K4) vale anche nel fotone U(1). Quindi tutto il contenuto fisico resta nel seme sulla semiretta (P3*), che
OSA4 non riduce.

## 1. Il teorema principale, riga per riga

### 1.1 Enunciato ricostruito
Siano h > 0, β_j = jh, t > 0, l_j interi con l_j/β_j → t. Esiste j₀ tale che per ogni j ≥ j₀:
- **(S)** e(l_j; β_j) ≤ 0,05, con e(l) = 2 log Z(l,2l,2l) − log Z(2l,2l,2l) (criterio di SA, YMM2 §18, (57), r. 50511–50513);
- **(K4)** con n_j = 4·max{l_{j−1}, …, l_{j+2}}, per ogni β ∈ [β_{j−1}, β_{j+2}]:
  h⁴·(8κ₄(S_{n_j}) − κ₄(S_{2n_j})) ≤ 0,6, dove S_n = Σ_p ½ tr U_p sulle 3n³ placchette del toro n³ e κ₄ è il quarto cumulante
  nella misura di Wilson a β. Equivalentemente: d⁴Δ_{n_j}/dβ⁴ ≤ 0,6/h⁴ sulla finestra.

Tesi: per β ∈ [β_j, β_{j+1}], j ≥ j₀ + 1, Δ_{n_j}(β) < 0,0430; inoltre n_j/β → 4t.

### 1.2 I passi
1. **Nodi** [D]. D4 (bh-foundation §3.2) con l = l_i, 4l_i = 2²l_i (k = 2), θ = 12,9·0,05 = 0,645: δ((4l_i)³; β_i) ≤ 0,01655·0,645⁴.
   D1 (F/|volume| non cresce in nessun lato, per lati interi) dà δ(n³) ≤ (n/4l_i)³ δ((4l_i)³) per n ≥ 4l_i; il fattore
   (max l/min l)³ ≤ 1,01 vale definitivamente perché β_{j+2}/β_{j−1} → 1 (basta max/min ≤ 1,0033). R1.a dà Δ_n ≤ 8δ(n³);
   D1 dà anche Δ_n ≥ 0. Quindi 0 ≤ Δ_n(β_i) ≤ B = 8·1,01·0,01655·0,645⁴ ≤ 0,02314453 ai quattro nodi. ✔
2. **Pesi di Lagrange** [D, verificato con polinomi razionali esatti]. Sui nodi −1, 0, 1, 2 e x ∈ [0, 1]:
   L₋₁ = −x(1−x)(2−x)/6 ≤ 0, L₂ = −x(1−x)(1+x)/6 ≤ 0, L₋₁ + L₂ = −x(1−x)/2, L₀ + L₁ = 1 + x(1−x)/2 ≤ 9/8.
   Con valori nodali in [0, B] il polinomio cubico è ≤ (1 + x(1−x)/2)·B ≤ **9B/8**. OSA4 scrive 5B/4: vero ma largo.
   (Per nodi non uniformi i pesi esterni restano ≤ 0: il segno non dipende dalla spaziatura.)
3. **Resto** [D]. Δ_n(β) − p(β) = Δ_n⁗(ξ)·h⁴·ω(x)/4!, ξ nell'inviluppo dei nodi, ω = (x+1)x(x−1)(x−2) = u(2+u) con
   u = x(1−x) ∈ [0, 1/4]: ω ≥ 0 e max ω = 9/16. Il resto è quindi ≤ (9/16)/24·0,6 = 3·0,6/128. Serve solo il **maggiorante**
   di Δ_n⁗ (ω ≥ 0): una quarta derivata molto negativa è innocua. ✔
4. **Derivata = cumulante** [D]. Z_n(β) = ∫e^{βS_n}dU è intera in β; d⁴ log Z/dβ⁴ = κ₄(S_n). ✔
5. **Conclusione** [D]. Δ_n ≤ 5B/4 + 3·0,6/128 ≤ 0,04299316 < 0,0430 (con 9/8: ≤ 0,04010009). Poi ℓ = 4n/β ≤ 20t
   definitivamente e il criterio del gap dà m/g² > 0,306/(20t). ✔
6. **Variante e ≤ 0,069** [D]: θ = 12,9·0,069 = 0,8901 esattamente, 0,8901¹⁶ < 0,645⁴, tutto il resto invariato con 16 al
   posto di 4 (anche (K4) va chiesta sui cubi 16·max l). ✔

**Correzioni redazionali.** (i) L'enunciato dice Δ_n < 0,0449, la prova dà < 0,0430 (con 9/8: < 0,0402): uniformare.
(ii) Usare 9/8 al posto di 5/4. (iii) `check.py` verifica solo U < 0,0449, non la cifra 0,0430 del README (vera, margine
6,8·10⁻⁶). (iv) La riga «[D] spike» di `check.py` stampa la formula 2k⁴ senza calcolarla (la verifico qui: il coefficiente
di y⁴ in log cosh y è −1/12).

### 1.3 L'ipotesi (K4): grandezza, scala, segno
- **Grandezza:** la combinazione 8κ₄(S_n) − κ₄(S_{2n}) = d⁴Δ_n/dβ⁴, cioè la quarta derivata del difetto di raddoppio
  (il termine di volume n³P si cancella esattamente in Δ_n). È il cumulante dell'azione **non** riscalata per β; la scala h⁴
  equivale a κ₄(hS). Il riscalamento per β compare solo nella [C] di OSA4 (|κ₄(βS_m)| = O(m³)).
- **Scala:** cubi n e 2n con n ≈ 4tβ (lato fisico 4n/β ≈ 16t in unità 1/g²), sulla finestra di tre passi [β_{j−1}, β_{j+2}].
- **Segno:** unilaterale, solo maggiorante.
- Imprecisioni di forma: il quantificatore «per ogni j grande» va letto come sopra (j ≥ j₀, conclusione da j₀ + 1); la
  richiesta dell'esercizio parla di «azione riscalata», mentre (K4) usa S non riscalata con il fattore h⁴.

**Bilancio.** Con il seme a 0,05, il cumulante ammesso è fino a 0,681 (pesi 5/4, obiettivo 0,0449), 0,804 (9/8, 0,0449),
0,898 (5/4, 1/20), 1,022 (9/8, 1/20) [D, per difetto].

### 1.4 (K4) e (M_δ)
- (M_δ) è un **segno** della derivata prima di δ(N³; ·) (equivale a e_N ≤ e_∞); (K4) è una **stima quantitativa** della
  quarta derivata di Δ_n. Nessuna implica l'altra [D]: δ = δ̄ + ε sin(2πβ/h) (con ε piccolo) soddisfa (K4) e non (M_δ);
  un gradino monotono δ = c(1 + tanh(k(β−b)))/2 con k grande soddisfa (M_δ) e non (K4).
- Nei modelli: nel fotone di Villain U(1) 3D (M_δ) è **falsa** (`continuum-toy/` §2, confronto β = N/20 e N/10 [D lì]),
  mentre (K4) **vale** per β ≳ 3,89 (sotto). Quindi (K4) non contiene (M_δ).
- (K4) non contiene nemmeno il seme fra i nodi: dice solo «niente picchi fra i nodi». Il contenuto è di regolarità UV.

### 1.5 Modelli giocattolo (`toy_hyp2.py`)
**Gaussiano** [D]. F = −(d/2) log β dà F⁗ = 3d/β⁴ (OSA4). Per il difetto: con d_n = c n³ − k (k modi zero),
β⁴Δ_n⁗ = 3(8d_n − d_{2n}) = −21k ≤ 0: il volume si cancella e il segno è favorevole.

**Villain U(1) 3D, parte fotonica** [D la riduzione, N i valori]. Da `continuum-toy/` §2, δ_G(N; β) = B(N/β) + Q_N + H_N con Q_N,
H_N indipendenti da β. Quindi esattamente β⁴Δ_N⁗ = Φ(t), t = N/β, Φ = D(D+1)(D+2)(D+3)G, D = t d/dt, G(t) = 8B(t) − B(2t).
Limiti esatti: Φ → −42 (t → 0) e Φ → +21 (t → ∞). Scansione t ∈ [0,02; 200] [N]: max Φ ≈ 136,96 (t ≈ 4,23), min Φ ≈ −54,77
(t ≈ 1,56); differenze finite a 50 cifre concordano a 10 cifre. Dunque h⁴Δ⁗ = (h/β)⁴Φ(t) ≤ 0,6 per β ≥ 3,89·h su tutta
la semiretta. I termini di monopolo (relativamente ≤ V·h_β, esponenzialmente piccoli) non sono controllati qui nelle derivate [S].
Il seme invece **fallisce**: liminf δ(N³; N/t) ≥ 1/20 + 4/550 per ogni t (`continuum-toy/` §2, [D] lì).

**SU(2) 2D** [N]. Variabile x = √β (l'analogo di 1/a), Δ₂(n) = 4δ_{n²} − δ_{4n²}, A/β = 4; derivate esatte in modalità di Taylor
dalla Riccati R_k′ = 1 − (2k+1)R_k/β − R_k², rapporti iniziali da frazione continua, 50 cifre; controllo con differenze finite di
serie di Bessel a 60 cifre (accordo a 8 cifre fino a x = 16).

| x₀ | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|
| x₀⁴·d⁴Δ₂/dx⁴ | −1,0836 | −3,4149 | −3,9552 | −4,0877 | −4,1206 |

Con la scelta di OSA4 (n = 2(x₀+2), finestra [x₀−1, x₀+2], h = 1) il sup della quarta derivata è 2,6·10⁻³ (x₀ = 8),
2,5·10⁻⁴, 1,3·10⁻⁵, 3,7·10⁻⁷ (x₀ = 64), contro 0,6 richiesto.

**Lettura.** In tutti e tre i modelli (K4) vale con larghissimo margine e nella forma più forte β⁴Δ⁗ = O(1) (con
cancellazione dei volumi), non solo nella forma |κ₄(βS)| = O(m³) di OSA4. Lo schema **distingue U(1) da SU(2) solo
attraverso il seme (S)**: è ciò che deve accadere per un'ipotesi di regolarità, ma significa che (K4) non aggiunge né
toglie fisica.

### 1.6 Il seme richiesto da «per ogni β grande»
Serve (S) a **ogni** nodo β_j = jh, j ≥ j₀ − 1: il criterio di SA (57) sulle scatole l×2l×2l di lato fisico 4l/β → 4t.
È (P3*) di CP a meno di un fattore 4 nella taglia (P3* ⇒ e ≤ Δ ≤ 8η < 0,05; viceversa e ≤ 0,05 ⇒ δ((4l)³) ≤ 0,0029 < 1/160) e
ha la stessa densità di nodi (passo fisso in β, come N_k = interi consecutivi in CP). Margini [D, per difetto]:

| cumulante | pesi | obiettivo | seme ammesso e ≤ |
|---|---|---|---|
| 0,6 | 5/4 | 0,0449 | 0,0508 |
| 0,6 | 9/8 | 1/20 | 0,0541 |
| 0 | 9/8 | 1/20 | 0,0588 |

Margine in uscita: 0,0430 contro 0,0449 (0,0019) e contro 1/20 (0,0070). Margine sul seme: sottile (≈ 0,001–0,004).

### 1.7 Condizione alternativa, [C] e griglie
- **Zeri** [D, ricontrollata]. |Z(z)| ≤ Z(Re z) ≤ e^{3m³ Re z} per Re z ≥ 0 (S ≤ 3m³, Haar normalizzata), quindi
  Re(log Z − 3m³z) ≤ 0 nel disco; la perdita al centro 3m³β − F_m(β) è O(m³ log β) (palle di raggio β^{−1/2}, massa Haar
  ≥ cβ^{−3/2} per link); per una funzione con parte reale ≤ 0, |a₄| ≤ 2|Re g(β)|/R⁴ (media e coefficiente di Fourier); con
  R = β^p e m = O(β), |F_m⁗| = O(β^{3−4p} log β) → 0 per p > 3/4. Corretta. [S] Un disco senza zeri di raggio cβ è plausibile
  (raggio di convergenza dei cumulanti per placchetta ∝ β), ma non è dimostrato per Wilson.
- **Griglie** [D]. Griglie non uniformi con rapporto dei passi → 1 e passo o(β^{1/4}) sotto la [C]: corretto. La griglia
  geometrica non è coperta per **due** motivi: la [C] senza cancellazione dà h⁴·O(1/β) e il fattore (max l/min l)³ ≤ 1,01 dei
  nodi fallisce. Nei giocattoli (K4) varrebbe anche con h = cβ, c ≤ (0,6/137)^{1/4} ≈ 0,257, ma il secondo ostacolo resta.

## 2. SU(2) Wilson 2D: il confronto di raffinamento

Ricontrollo riga per riga [D]:
1. R_k(x) ≤ e^{−arsinh(a/x)}, a = k + ½: è la radice di Riccati di `continuum-toy/` §1 ([D] lì).
2. y = e^{−arsinh(a/(b−1))}: y′/y = a/((b−1)√((b−1)² + a²)) (derivata esatta) e (1 − 2ay/b − y²)/y = 2a/(b(b−1)) perché
   1/y − y = 2a/(b−1). La disuguaglianza fra le due equivale a 3b² − 8b + 4 + 4a² ≥ 0, vera per ogni b se a² > 1/3
   (discriminante 16 − 48a² < 0), quindi per a ≥ 1,5. y(1) = 0 < R_k(1) e il confronto con la Riccati (w = R − y soddisfa
   w′ ≥ −(2a/b + R + y)w) danno R_k(b) ≥ y per b > 1.
3. arsinh concava con arsinh(0) = 0 ⇒ arsinh(s/c) ≥ arsinh(s)/c per c = r² ≥ 1; con b′ ≤ r²(b−1):
   R_k(b′)^{r²} ≤ e^{−r² arsinh(a/b′)} ≤ e^{−arsinh(a/(b−1))} ≤ R_k(b).
4. Prodotto su k ≤ j e somma su j: D(r²A, b′) ≤ D(A, b) termine a termine, per ogni rappresentazione. La scelta
   N′ = ⌈N√(b′/(b−1))⌉ dà r² ≥ b′/(b−1) e r ≥ 1 per b′ ≥ b. ✔

[N] (`su2_2d_refine.py`, frazione continua di Bessel a 40 cifre, indipendente da `check.py`): b ∈ {1,05; …; 1000}, k = 1…40,
r ∈ {1; 1,1; 1,5; 2; 3; 4; 8}: **0 violazioni** di (1), (2), (3), margini relativi minimi ≈ 7,5·10⁻⁷ (a b = 1000, dove i
limiti diventano stretti come O(1/b²)). Tori b ∈ {2, 4, 16, 64, 256}, A ∈ {b, 4b, 16b}, r ∈ {2, 3}: **0 violazioni**; nel
controllo b′ = r²b la disuguaglianza fallisce in tutti i 30 casi, quindi lo spostamento b − 1 (o uno simile) è necessario.
La tabella di OSA4 (b = 4, 64) è riprodotta alle 8 cifre. Il «verdetto [S]» sul 3D resta uno scenario.

## 3. Flusso esteso e P3

**3a. Riscalamento** [D dato il seme; costanti ereditate]. Ho rifatto la contabilità di OSA3 con base n (`flux_scaling.py`,
n = 3…64, h = 2⁰…2¹¹, 0 violazioni): L = 2nh con L/n = 2h potenza di 2 (D4 con k ≥ 1, esponenti θ^{2h} e, ripartendo da 2n,
v^{2h}); m = 34hL, n_col = 26hL interi, 2L/(m − n_col) = 1/(4h); base sulla sezione (2n)² con tempi 4n, 5n e r_{4n} ≤ r_{2n}²;
intervalli [n, 4n), [4n, 32n), [32n·4^j, 128n·4^j) contigui; esponente finale h²(M/L)² = M²/(4n²). La mappa stretta
(paper v3, Lemma «Tight three-step map», r. 238) è enunciata per n generico e dà 12,9·e(2n) < 0,274 da Δ(n) ≤ 0,0449 come
a n = 4; e(n) ≤ Δ(n) vale per ogni n (paper v3, r. 493). Ogni stima numerica usa solo rapporti: le costanti sono quelle di
OSA3, ricertificate da `review-osare-astra-3/indep_flux.py` (rieseguito: 18/18 OK, uscita identica a ROA3). Le conversioni
fisiche (E_odd/g² = βE_odd/4, σ/g⁴ = σβ²/16, minorante sM/(100t²β)) sono corrette. Valgono le correzioni redazionali di
ROA3 (A-forma di V1, A ≤ e^δ − 1, mappa stretta indispensabile).

**3b. Ritorno parziale** [D]. Con x_j = e^{−lE_j/2} sulla fetta (2l)² (tutti i settori), e(l) = 2log(1 + Σx_j²) − log(1 + Σx_j⁴)
≤ 2Σx_j² ≤ 2·max x_j·Σx_j ≤ 0,6e^{−5/2} < **0,0493**. OSA4 scrive < 0,060 e usa la variante con 16; basta invece la versione
principale con 4 (12,9·0,0493 < 0,645). La distinzione «neutri / dispari» nelle ipotesi è ridondante: lE_j ≥ 5 è chiesto per
ogni eccitato. Banco 7396/7141 verificato esattamente.

**3c. Affermazione negativa** [D, come enunciato astratto]. Aggiungere un doppietto neutro indipendente (energie 0, ε) lascia
invariato il settore dispari e aggiunge 2log(1 + e^{−lε}) − log(1 + e^{−2lε}) → log 2 a e(l): nessuna implicazione «dati del
settore dispari ⇒ e(l) piccolo» può valere senza dati neutri. È coerente con `continuum-push/` §3.2 (punti 1 e 5: la parte N
non segue dalla parte U). Non è un teorema su Wilson SU(2) e OSA4 lo dichiara. Nota: per U(1) Villain il fallimento del
seme è già dimostrato direttamente (`continuum-toy/` §2), senza bisogno delle «analoghe implicazioni d'area».

## 4. Riesecuzione
`check.py` rieseguito (1 thread, 0,3 s): `out/check_rerun.out` **identico byte per byte** a `check.out`. I valori numerici
del README OSA4 (tabella 2D, errori d'interpolazione 1,371·10⁻⁵, 8,648·10⁻⁷, 2,957·10⁻⁸) coincidono.

## 5. (K4) è un obiettivo ragionevole?
Strumenti pubblicati o disponibili: Balaban dà la stabilità UV della teoria di gauge reticolare 3D a β **reale** in volume
fisico finito (T. Balaban, Comm. Math. Phys. 102 (1985), citato a memoria, non riaperto); i manoscritti di Sussman–Alpöge
stimano cumulanti di densità d'azione solo a **supporti separati** e sotto la loro ipotesi (H) (YM3_supplement, Thm. sf-coin,
r. 1466–1469: supporti a distanza ≥ 1,26d), e per le inserzioni sovrapposte scrivono che «one still needs to show» la stima
necessaria (r. 1446). (K4) chiede invece il cumulante **totale** (punti coincidenti alla scala reticolare, grandi campi, modi
costanti nel cubo di taglia fisica) o una regione senza zeri in β complesso.

**Frase finale.** (K4) è un obiettivo ragionevole come enunciato (è attesa dal conteggio di potenze e vale con ampio margine
nel gaussiano, nel fotone U(1) e in SU(2) 2D), ma oggi non è verificabile con strumenti di piccolo campo pubblicati, perché
richiede il quarto cumulante dell'azione totale con i contatti, i grandi campi e i modi costanti, oppure l'analiticità in β
complesso. Anche se fosse dimostrata, non toccherebbe il vero problema: il seme sulla semiretta.

## 6. File e riproduzione
- `indep_rational.py` → `out/indep_rational.out`: pesi di Lagrange e resto con polinomi razionali, soglie, margini del seme,
  variante 16, ritorno parziale, log cosh, gaussiano (tutto esatto, ALL OK).
- `toy_hyp2.py` → `out/toy_hyp2.out`: (K4) nel fotone U(1) 3D e in SU(2) 2D [N].
- `su2_2d_refine.py` → `out/su2_2d_refine.out`: §2 con rapporti di Bessel [N].
- `flux_scaling.py` → `out/flux_scaling.out`; `out/indep_flux_rerun.out` (rieseguito da ROA3).
- `out/check_rerun.out`, `out/inputs.sha256`.
- Tutto: `sh review-osare-astra-4/run_all.sh` dalla radice (≈ 11 s, 1 thread).

---

## English version

# review-osare-astra-4 · Referee report on OSA4 (four points on the ray; 2D SU(2); flux at arbitrary size)

Referee: Claude (Opus 5.5), 13 Dec 2026. Object: `osare-astra-4/README.md`, `check.py`, `check.out` (GPT Astra 6.3,
unreviewed; hashes in `out/inputs.sha256`). Written only in this folder; no commits, no installs, no remote workstation; local
runs on 1 thread, ≈ 11 s overall. **Status: this report has not itself been reviewed.** Family caveat: lemmas D1, D4, R1.a,
the gap criterion and the OSA3/ROA3 chain are used as inputs (reviewed elsewhere), not reproved here.

Labels: **[D]** proved (written or line-by-line rechecked proof); **[cert]** certified with hypotheses; **[N]** numerical;
**[C]** conjecture; **[S]** interpretation. Upper bounds rounded up, lower bounds and margins rounded down.

## 0. Verdicts

| Item | Verdict | Label |
|---|---|---|
| 1. Four-point theorem (§1): seed e ≤ 0.05 on the grid β_j = jh + fourth-cumulant hypothesis (K4) ⇒ Δ_n < 0.0430 for every large β, n/β → 4t | **correct with (editorial) corrections** | [D given the seed, (K4) and D1, D4, R1.a, gap criterion] |
| 1a. Thresholds in rational arithmetic | **correct**: 5B/4 + 3·0.6/128 ≤ 0.04299316 < 0.0430 (margin ≥ 6.84·10⁻⁶); with the exact weight 9/8, ≤ 0.04010009 | [D], `indep_rational.py` |
| 1b. Is (K4) stated precisely? | **yes** (quantity, scale and sign are clear); two minor wording issues | — |
| 1c. Does (K4) hide (M_δ)? | **no**: neither implies the other; (K4) holds for the U(1) photon, where (M_δ) is false | [D] (examples) + [N] |
| 1d. Toy models | (K4) **holds** for the Gaussian [D], the 3D Villain U(1) photon for β ≳ 3.89 [N], and 2D SU(2) [N]. **U(1) is excluded only by the seed**, not by (K4) | [N], `toy_hyp2.py` |
| 1e. Alternative condition (Z zero-free in a disc of radius β^p, p > 3/4) | **correct** | [D] |
| 2. 2D Wilson SU(2): D(r²A, b′) ≤ D(A, b) for b′ ≤ r²(b−1), all representations | **correct** | [D]; [N] 0 violations in 3,960 Bessel-ratio inequalities and 30 tori, `su2_2d_refine.py` |
| 3a. Flux theorem from base 4 to any base n (n ≥ 3, Δ_n ≤ 0.0449), s = log(1/0.00028)/4 | **correct** (with ROA3's editorial corrections, inherited) | [D given the seed]; [cert] constants inherited and rerun |
| 3b. Partial converse (spectral data on one slice ⇒ e(l) < 0.060) | **correct**; in fact e(l) < 0.0493, so the version with 4 suffices | [D] |
| 3c. "The odd sector alone does not suffice for P3" | **correct** as an abstract spectral obstruction (not a theorem about Wilson, as OSA4 says) | [D] |
| 4. Rerun of `check.py` | **byte-for-byte identical** to `check.out` | [N] |

**In one sentence.** The four-point theorem is right, and it does replace (M_δ) with a regularity hypothesis. That hypothesis
carries no physics: (K4) also holds for the U(1) photon. All the physical content stays in the seed on the ray (P3*), which
OSA4 does not reduce.

## 1. The main theorem, line by line

### 1.1 Reconstructed statement
Let h > 0, β_j = jh, t > 0, and l_j integers with l_j/β_j → t. There is j₀ such that for every j ≥ j₀:
- **(S)** e(l_j; β_j) ≤ 0.05, where e(l) = 2 log Z(l,2l,2l) − log Z(2l,2l,2l) (SA criterion, YMM2 §18, (57), l. 50511–50513);
- **(K4)** with n_j = 4·max{l_{j−1}, …, l_{j+2}}, for every β ∈ [β_{j−1}, β_{j+2}]:
  h⁴·(8κ₄(S_{n_j}) − κ₄(S_{2n_j})) ≤ 0.6. Here S_n = Σ_p ½ tr U_p over the 3n³ plaquettes of the n³ torus and κ₄ is the
  fourth cumulant in the Wilson measure at β. Equivalently, d⁴Δ_{n_j}/dβ⁴ ≤ 0.6/h⁴ on the window.

Claim: for β ∈ [β_j, β_{j+1}], j ≥ j₀ + 1, Δ_{n_j}(β) < 0.0430; moreover n_j/β → 4t.

### 1.2 The steps
1. **Nodes** [D]. D4 (bh-foundation §3.2) with l = l_i, 4l_i = 2²l_i (k = 2), θ = 12.9·0.05 = 0.645 gives δ((4l_i)³; β_i) ≤ 0.01655·0.645⁴.
   D1 (F/|volume| non-increasing in each side, for integer sides) gives δ(n³) ≤ (n/4l_i)³ δ((4l_i)³) for n ≥ 4l_i. The factor
   (max l/min l)³ ≤ 1.01 holds eventually because β_{j+2}/β_{j−1} → 1 (max/min ≤ 1.0033 suffices). R1.a gives Δ_n ≤ 8δ(n³),
   and D1 also gives Δ_n ≥ 0. Hence 0 ≤ Δ_n(β_i) ≤ B = 8·1.01·0.01655·0.645⁴ ≤ 0.02314453 at the four nodes. ✔
2. **Lagrange weights** [D, checked with exact rational polynomials]. On nodes −1, 0, 1, 2 and x ∈ [0, 1]:
   L₋₁ = −x(1−x)(2−x)/6 ≤ 0, L₂ = −x(1−x)(1+x)/6 ≤ 0, L₋₁ + L₂ = −x(1−x)/2, L₀ + L₁ = 1 + x(1−x)/2 ≤ 9/8.
   With nodal values in [0, B], the cubic is ≤ (1 + x(1−x)/2)·B ≤ **9B/8**. OSA4 writes 5B/4, which is true but loose.
   (For non-uniform nodes the outer weights remain ≤ 0: the sign does not depend on the spacing.)
3. **Remainder** [D]. Δ_n(β) − p(β) = Δ_n⁗(ξ)·h⁴·ω(x)/4!, with ξ in the hull of the nodes and ω = (x+1)x(x−1)(x−2) = u(2+u),
   u = x(1−x) ∈ [0, 1/4]. So ω ≥ 0 and max ω = 9/16, and the remainder is ≤ (9/16)/24·0.6 = 3·0.6/128. Only an **upper** bound on
   Δ_n⁗ is needed (ω ≥ 0): a very negative fourth derivative is harmless. ✔
4. **Derivative = cumulant** [D]. Z_n(β) = ∫e^{βS_n}dU is entire in β, and d⁴ log Z/dβ⁴ = κ₄(S_n). ✔
5. **Conclusion** [D]. Δ_n ≤ 5B/4 + 3·0.6/128 ≤ 0.04299316 < 0.0430 (with 9/8: ≤ 0.04010009). Then ℓ = 4n/β ≤ 20t eventually,
   and the gap criterion gives m/g² > 0.306/(20t). ✔
6. **Variant e ≤ 0.069** [D]: θ = 12.9·0.069 = 0.8901 exactly and 0.8901¹⁶ < 0.645⁴. Everything else is unchanged with 16 in
   place of 4 ((K4) must then be required on the cubes 16·max l). ✔

**Editorial corrections.** (i) The statement says Δ_n < 0.0449 while the proof gives < 0.0430 (with 9/8: < 0.0402); make them
consistent. (ii) Use 9/8 instead of 5/4. (iii) `check.py` only asserts U < 0.0449, not the README figure 0.0430 (which is
true, margin 6.8·10⁻⁶). (iv) The "[D] spike" line of `check.py` prints the formula 2k⁴ without computing it (checked here:
the y⁴ coefficient of log cosh y is −1/12).

### 1.3 Hypothesis (K4): quantity, scale, sign
- **Quantity:** the combination 8κ₄(S_n) − κ₄(S_{2n}) = d⁴Δ_n/dβ⁴, i.e. the fourth derivative of the doubling defect (the volume
  term n³P cancels exactly in Δ_n). It is the cumulant of the action **not** rescaled by β; the factor h⁴ amounts to κ₄(hS).
  Rescaling by β appears only in OSA4's [C] (|κ₄(βS_m)| = O(m³)).
- **Scale:** cubes n and 2n with n ≈ 4tβ (physical side 4n/β ≈ 16t in units of 1/g²), on the three-step window [β_{j−1}, β_{j+2}].
- **Sign:** one-sided, an upper bound only.
- Minor wording issues: "for every large j" should be read as above (j ≥ j₀, conclusion from j₀ + 1). The assignment speaks of
  a "rescaled action", whereas (K4) uses the unrescaled S together with the factor h⁴.

**Budget.** With the seed at 0.05, the admissible cumulant bound is up to 0.681 (weights 5/4, target 0.0449), 0.804 (9/8,
0.0449), 0.898 (5/4, 1/20), 1.022 (9/8, 1/20) [D, rounded down].

### 1.4 (K4) versus (M_δ)
- (M_δ) is a **sign** condition on the first derivative of δ(N³; ·) (equivalent to e_N ≤ e_∞). (K4) is a **quantitative bound**
  on the fourth derivative of Δ_n. Neither implies the other [D]: δ = δ̄ + ε sin(2πβ/h) (small ε) satisfies (K4) and not
  (M_δ), while a monotone step δ = c(1 + tanh(k(β−b)))/2 with large k satisfies (M_δ) and not (K4).
- In the models: for the 3D Villain U(1) photon, (M_δ) is **false** (`continuum-toy/` §2, comparing β = N/20 and N/10 [D there]),
  while (K4) **holds** for β ≳ 3.89 (below). So (K4) does not contain (M_δ).
- Nor does (K4) contain the seed between nodes: it only says "no spikes between nodes". Its content is UV regularity.

### 1.5 Toy models (`toy_hyp2.py`)
**Gaussian** [D]. F = −(d/2) log β gives F⁗ = 3d/β⁴ (as in OSA4). For the defect, with d_n = c n³ − k (k zero modes),
β⁴Δ_n⁗ = 3(8d_n − d_{2n}) = −21k ≤ 0: the volume cancels and the sign is favourable.

**3D Villain U(1), photon part** [D for the reduction, N for the values]. By `continuum-toy/` §2, δ_G(N; β) = B(N/β) + Q_N + H_N,
with Q_N, H_N independent of β. Hence, exactly, β⁴Δ_N⁗ = Φ(t), where t = N/β, Φ = D(D+1)(D+2)(D+3)G, D = t d/dt and
G(t) = 8B(t) − B(2t). Exact limits: Φ → −42 (t → 0) and Φ → +21 (t → ∞). A scan of t ∈ [0.02, 200] [N] gives max Φ ≈ 136.96
(t ≈ 4.23) and min Φ ≈ −54.77 (t ≈ 1.56); 50-digit finite differences agree to 10 digits. Therefore h⁴Δ⁗ = (h/β)⁴Φ(t) ≤ 0.6
for β ≥ 3.89·h on the whole ray. Monopole terms (relative size ≤ V·h_β, exponentially small) are not controlled here in
derivative form [S]. The seed, on the other hand, **fails**: liminf δ(N³; N/t) ≥ 1/20 + 4/550 for every t (`continuum-toy/` §2,
[D] there).

**2D SU(2)** [N]. We use the variable x = √β (the analogue of 1/a), Δ₂(n) = 4δ_{n²} − δ_{4n²} and A/β = 4. Exact derivatives come
from Taylor mode on the Riccati equation R_k′ = 1 − (2k+1)R_k/β − R_k², with initial ratios from the continued fraction at 50
digits. As a check, finite differences of 60-digit Bessel series agree to 8 digits up to x = 16.

| x₀ | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|
| x₀⁴·d⁴Δ₂/dx⁴ | −1.0836 | −3.4149 | −3.9552 | −4.0877 | −4.1206 |

With OSA4's choice (n = 2(x₀+2), window [x₀−1, x₀+2], h = 1), the sup of the fourth derivative is 2.6·10⁻³ (x₀ = 8),
then 2.5·10⁻⁴, 1.3·10⁻⁵ and 3.7·10⁻⁷ (x₀ = 64), against the required 0.6.

**Reading.** In all three models (K4) holds with a very wide margin. It even holds in the stronger form β⁴Δ⁗ = O(1) (with
volume cancellation), not only in OSA4's form |κ₄(βS)| = O(m³). The scheme **distinguishes U(1) from SU(2) only through the
seed (S)**. That is what should happen for a regularity hypothesis, but it means (K4) adds no physics and removes none.

### 1.6 The seed required by "for every large β"
(S) is needed at **every** node β_j = jh, j ≥ j₀ − 1: the SA criterion (57) on l×2l×2l boxes of physical side 4l/β → 4t.
Up to a factor 4 in size this is CP's (P3*): P3* ⇒ e ≤ Δ ≤ 8η < 0.05, and conversely e ≤ 0.05 ⇒ δ((4l)³) ≤ 0.0029 < 1/160.
It also has the same node density as CP (fixed step in β, like consecutive integers N_k in CP). Margins [D, rounded down]:

| cumulant | weights | target | admissible seed e ≤ |
|---|---|---|---|
| 0.6 | 5/4 | 0.0449 | 0.0508 |
| 0.6 | 9/8 | 1/20 | 0.0541 |
| 0 | 9/8 | 1/20 | 0.0588 |

Output margin: 0.0430 against 0.0449 (0.0019) and against 1/20 (0.0070). The margin on the seed is thin (≈ 0.001–0.004).

### 1.7 Alternative condition, [C] and grids
- **Zeros** [D, rechecked]. For Re z ≥ 0, |Z(z)| ≤ Z(Re z) ≤ e^{3m³ Re z} (S ≤ 3m³, normalized Haar), so Re(log Z − 3m³z) ≤ 0
  on the disc. The loss at the centre, 3m³β − F_m(β), is O(m³ log β) (balls of radius β^{−1/2}, Haar mass ≥ cβ^{−3/2} per link).
  For a function with real part ≤ 0, |a₄| ≤ 2|Re g(β)|/R⁴ (mean value and Fourier coefficient). With R = β^p and m = O(β),
  |F_m⁗| = O(β^{3−4p} log β) → 0 for p > 3/4. Correct. [S] A zero-free disc of radius cβ is plausible (the radius of
  convergence of the per-plaquette cumulants is ∝ β), but it is not proved for Wilson.
- **Grids** [D]. Non-uniform grids with step ratios → 1 and step o(β^{1/4}) work under the [C]: correct. A geometric grid is not
  covered, for **two** reasons: the [C] without cancellation gives h⁴·O(1/β), and the node factor (max l/min l)³ ≤ 1.01 fails.
  In the toys, (K4) would hold even with h = cβ, c ≤ (0.6/137)^{1/4} ≈ 0.257, but the second obstacle remains.

## 2. 2D Wilson SU(2): the refinement comparison

Line-by-line recheck [D]:
1. R_k(x) ≤ e^{−arsinh(a/x)}, a = k + ½: this is the Riccati root of `continuum-toy/` §1 ([D] there).
2. Let y = e^{−arsinh(a/(b−1))}. Then y′/y = a/((b−1)√((b−1)² + a²)) (exact derivative), and (1 − 2ay/b − y²)/y = 2a/(b(b−1))
   since 1/y − y = 2a/(b−1). The inequality between the two is equivalent to 3b² − 8b + 4 + 4a² ≥ 0, which holds for every b
   when a² > 1/3 (discriminant 16 − 48a² < 0), hence for a ≥ 1.5. We have y(1) = 0 < R_k(1), and w = R − y satisfies
   w′ ≥ −(2a/b + R + y)w; Riccati comparison then gives R_k(b) ≥ y for b > 1.
3. arsinh is concave with arsinh(0) = 0, so arsinh(s/c) ≥ arsinh(s)/c for c = r² ≥ 1. With b′ ≤ r²(b−1):
   R_k(b′)^{r²} ≤ e^{−r² arsinh(a/b′)} ≤ e^{−arsinh(a/(b−1))} ≤ R_k(b).
4. Take the product over k ≤ j and sum over j: D(r²A, b′) ≤ D(A, b) term by term, for every representation. The choice
   N′ = ⌈N√(b′/(b−1))⌉ gives r² ≥ b′/(b−1), and r ≥ 1 for b′ ≥ b. ✔

[N] (`su2_2d_refine.py`: 40-digit Bessel continued fraction, independent of `check.py`). Grid b ∈ {1.05, …, 1000}, k = 1…40,
r ∈ {1, 1.1, 1.5, 2, 3, 4, 8}: **0 violations** of (1), (2) and (3). Minimal relative margins are ≈ 7.5·10⁻⁷ at b = 1000, where
the bounds become tight like O(1/b²). Tori b ∈ {2, 4, 16, 64, 256}, A ∈ {b, 4b, 16b}, r ∈ {2, 3}: **0 violations**. In the
control b′ = r²b the inequality fails in all 30 cases, so the shift b − 1 (or a similar one) is necessary. OSA4's table
(b = 4, 64) is reproduced to 8 digits. The 3D "[S] verdict" remains a scenario.

## 3. Extended flux theorem and P3

**3a. Rescaling** [D given the seed; constants inherited]. I redid OSA3's bookkeeping with base n (`flux_scaling.py`,
n = 3…64, h = 2⁰…2¹¹, 0 violations):
- L = 2nh, with L/n = 2h a power of 2 (D4 with k ≥ 1, exponents θ^{2h} and, restarting from 2n, v^{2h});
- m = 34hL and n_col = 26hL are integers, and 2L/(m − n_col) = 1/(4h);
- base on the (2n)² section with times 4n, 5n, and r_{4n} ≤ r_{2n}²;
- the ranges [n, 4n), [4n, 32n), [32n·4^j, 128n·4^j) are contiguous;
- final exponent h²(M/L)² = M²/(4n²).

The tight map (paper v3, Lemma "Tight three-step map", l. 238) is stated for generic n. From Δ(n) ≤ 0.0449 it gives
12.9·e(2n) < 0.274, as at n = 4, and e(n) ≤ Δ(n) holds for every n (paper v3, l. 493). Every numerical bound uses only
ratios, so the constants are OSA3's, recertified by `review-osare-astra-3/indep_flux.py` (rerun: 18/18 OK, output identical to
ROA3). The physical conversions (E_odd/g² = βE_odd/4, σ/g⁴ = σβ²/16, lower bound sM/(100t²β)) are correct. ROA3's editorial
corrections apply (A-form of V1, A ≤ e^δ − 1, the tight map is indispensable).

**3b. Partial converse** [D]. With x_j = e^{−lE_j/2} on the (2l)² slice (all sectors), e(l) = 2log(1 + Σx_j²) − log(1 + Σx_j⁴)
≤ 2Σx_j² ≤ 2·max x_j·Σx_j ≤ 0.6e^{−5/2} < **0.0493**. OSA4 writes < 0.060 and uses the 16 variant; the main version with 4
suffices instead (12.9·0.0493 < 0.645). The "neutral / odd" split in the hypotheses is redundant, since lE_j ≥ 5 is required for
every excitation. The 7396/7141 test is verified exactly.

**3c. Negative claim** [D, as an abstract statement]. Adding an independent neutral doublet (energies 0, ε) leaves the odd sector
unchanged and adds 2log(1 + e^{−lε}) − log(1 + e^{−2lε}) → log 2 to e(l). So no implication "odd-sector data ⇒ small e(l)" can
hold without neutral data. This is consistent with `continuum-push/` §3.2 (items 1 and 5: the N part does not follow from the U
part). It is not a theorem about Wilson SU(2), and OSA4 says so. Note: for Villain U(1) the failure of the seed is already proved
directly (`continuum-toy/` §2), with no need for the "analogous area implications".

## 4. Rerun
`check.py` rerun (1 thread, 0.3 s): `out/check_rerun.out` is **byte-for-byte identical** to `check.out`. The numerical values in
the OSA4 README agree: the 2D table and the interpolation errors 1.371·10⁻⁵, 8.648·10⁻⁷, 2.957·10⁻⁸.

## 5. Is (K4) a reasonable target?
What published or available tools provide:
- Balaban gives UV stability of 3D lattice gauge theory at **real** β in finite physical volume (T. Balaban,
  Comm. Math. Phys. 102 (1985), cited from memory, not reopened).
- The Sussman–Alpöge manuscripts bound cumulants of action densities only for **separated supports** and under their
  hypothesis (H) (YM3_supplement, Thm. sf-coin, l. 1466–1469: supports at distance ≥ 1.26d). For overlapping insertions
  they write that "one still needs to show" the required estimate (l. 1446).

(K4) instead needs the **total** cumulant (coincident points at lattice scale, large fields, constant modes in the
physical-size cube), or a zero-free region in complex β.

**Final sentence.** (K4) is a reasonable target as a statement: power counting predicts it, and it holds with a wide margin
for the Gaussian, the U(1) photon and 2D SU(2). It cannot be verified today with published small-field tools, because it
needs either the fourth cumulant of the total action (with contact terms, large fields and constant modes) or analyticity
in complex β. Even if proved, it would not touch the real problem: the seed on the ray.

## 6. Files and reproduction
- `indep_rational.py` → `out/indep_rational.out`: exact rational checks of the Lagrange weights and remainder, thresholds,
  seed margins, the 16 variant, the partial converse, log cosh and the Gaussian (ALL OK).
- `toy_hyp2.py` → `out/toy_hyp2.out`: (K4) for the 3D U(1) photon and for 2D SU(2) [N].
- `su2_2d_refine.py` → `out/su2_2d_refine.out`: §2 with Bessel ratios [N].
- `flux_scaling.py` → `out/flux_scaling.out`; `out/indep_flux_rerun.out` (rerun of ROA3's script).
- `out/check_rerun.out`, `out/inputs.sha256`.
- Everything: `sh review-osare-astra-4/run_all.sh` from the root (≈ 11 s, 1 thread).
