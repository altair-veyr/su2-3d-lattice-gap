# review-continuum-dic14 — Referee di quattro consegne verso il continuo

14 dicembre 2026 · Referee: Claude Opus 5.5 (indipendente dagli autori GPT). Etichette: **[D]** dimostrato, **[cert]** certificato con ipotesi (aritmetica esatta), **[N]** numerico, **[C]** aperto/congettura, **[S]** stima o proposta non provata. Questa revisione stessa **non è rivista**. Nessuna cartella riveduta è stata modificata; tutti i file nuovi sono in questa cartella.

## 0. Esito in breve

| Consegna | Verdetto | Punti decisivi |
|---|---|---|
| `osare-astra-5/` (OSA5, Astra) | **corretto con correzioni** (di portata, non di logica) | (i) e (ii) verificati riga per riga e con calcoli miei; (ii) è vero ma **perde un fattore 2**: nei modelli gaussiani I = e esattamente, quindi «I ≤ 0,0375» vale in pratica quanto «e ≲ 0,0375», più severo del criterio già noto e ≤ 0,05; (iii) corretto, ma le costanti crescono come (qt)³; (iv) il conto gaussiano è [D], il coefficiente g² è solo uno schizzo |
| `monotonicity-cert/` (MCE) | **corretto** | [cert] riprodotto e ricontrollato con codice mio; asintotica [D] coerente con il MC (estrapolazione in 1/β) |
| `continuum-toy/` (TOY) | **corretto con correzioni minori** | la taglia fisica del seme 2D è ≤ 9/(2g), non 3√2/g; ne seguono costanti leggermente più deboli; il resto è verificato |
| `continuum-hplus/` (HPL) | **corretto** | gaussiano (H⁺) [D] (numericamente il tasso è n⁻², meglio del C/N dimostrato); controesempio verificato; i dati SU(2) restano inconcludenti |

Tutti gli script delle quattro cartelle, rieseguiti, danno uscite **identiche** byte per byte (`rerun/`); `sha256sum -c monotonicity-cert/inputs.sha256` è OK.

**Risposta alla domanda chiave (§5).** La formulazione «I ≤ 0,0375 nat ⇒ e ≤ 0,075 ⇒ seme a fattore 64» è **corretta** [D]. **Non è un buon bersaglio di misura**: l'informazione mutua di due fette di 192 (l = 4) o 432 (l = 6) gradi di libertà gauge-ridotti non si stima dall'alto in modo affidabile, ed è *più costosa* di e stesso, che è un semplice rapporto di partizioni. **Non è realistica a t = 1**: dai dati esistenti e ≈ 0,09 ± 0,06 a l = β = 4 e ≈ 0,17–0,21 a ℓ_m = 9 (n = 4, 6), e I ≥ e/2 sempre, I ≈ e nel regime gaussiano. Raccomandazione: **misurare e direttamente** (o il suo maggiorante 2 log(1+r_l)), non I.

## 1. OSA5 — `osare-astra-5/`

Riesecuzione: `check.py` → identico a `check.txt`; `test.py` → identico a `output.txt` (seme fisso). Controlli miei: [`osa5_indep.py`](osa5_indep.py) → [`osa5_indep.txt`](osa5_indep.txt).

**(i) Raddoppio ottimale a rango due — corretto [D]; tabella [cert].**
- Disuguaglianza di passo: con p_i = λ_i^s/Σλ^s, u = Σp_i² = e^{−D(s)}, si ha 1 − e^{−D(2s)} = 2Σ_{i<j}(p_ip_j)²/u² ≤ (e^D − 1)²/2. Ricontrollata; richiede solo autovalori ≥ 0 del trasferimento (S1). È ottimale a rango due.
- Le tre maggiorazioni B, C, W(C) e il telescopio Δ_{2l} = 4D(2l;2l,2l) + 2D(2l;4l,2l) + D(2l;4l,4l) li ho rifatti a mano: l'identità esatta è D(l;4l,2l) = 2e(l) + D(2l;2l,2l) − 2D(2l;l,2l), e il termine sottratto è ≥ 0. Verifica numerica sul gaussiano massivo reticolare 3D (positivo per riflessione in ogni direzione): identità esatta a 10⁻¹³ e tutte le disuguaglianze soddisfatte nei casi nel dominio di W [N].
- Tabella q(x): con la mia implementazione (arrotondamento per eccesso a multipli di 2⁻⁶⁴, coda di Taylor diversa) ottengo **gli stessi fattori 4, 16, 64, 512, 4096** [cert]. Il passo da (1,01; 1,022) è molto stabile: dà exp e ≤ 1,00084. Nuovo: la soglia del bacino dell'iterazione è **x\* = 0,0758333** [N]; 0,07583 ne dista 3·10⁻⁶ e x = 0,07584 non converge. Quindi 0,07583 è sostanzialmente l'estremo del metodo, con q → ∞ avvicinandosi.
- Teorema condizionale: pesi di Lagrange positivi con somma 1 + u/2 ≤ 9/8, prodotto nodale u(2+u) ≤ 9/16, resto 0,6·(9/16)/24 = 3·0,6/128, tutto verificato in razionali; il fattore (n/(ql_i))³ ≤ 1,01 viene correttamente da D1 (F/|n| non crescente). Valore finale 119367/2800000 = 0,0426311 < 0,04264 [D].
- **Correzioni di portata.** (a) La taglia fisica cresce di 4096: n/β → 4096t, quindi il criterio di CP dà m/g² > 0,306/(4·4096t), cioè 1024 volte più debole che a q = 4. (b) (K4) va chiesta a quella taglia. Il costo è dichiarato nel README («Il guadagno costa taglia fisica»), ma va scritto nell'enunciato.

**(ii) Riduzione a due sezioni — corretta [D], ma con un fattore 2 sprecato.**
- *Definizione esatta* (da rendere esplicita prima di misurare): l pari; toro periodico l (tempo) × 2l × 2l; X, Y = configurazioni di **tutti i link spaziali** delle fette di tempo 0 e l/2; J = loro legge congiunta nella misura di Wilson; μ = marginale; I_J = KL(J ‖ μ⊗μ) in nat. J è invariante sotto trasformazioni di gauge indipendenti sulle due fette, quindi I_J è anche l'informazione mutua delle orbite di gauge. Dimensione gauge-ridotta di una fetta: 12l² (192 a l = 4, 432 a l = 6).
- e^{−e(l)} = H(P₂,Q₂) = Tr A⁴/(Tr A²)², A = T^{l/2}: verificata, anche per forza bruta su un nucleo 5×5 (accordo a 10⁻¹⁵).
- e ≤ 2I_J: verificata. Catena più fine [D, questa revisione]: **e ≤ 2 log(1+r_l) ≤ 2 D_{1/2}(J‖μ⊗μ) ≤ 2 I_J**, con r_l = Σ_{i≥1}(λ_i/λ₀)^l e D_{1/2} = −2 log H(J,μ⊗μ). Il primo passo segue da e = 2log(1+r_l) − log(1+r_{2l}). Il secondo da H(J,μ⊗μ) = ⟨√μ,A√μ⟩/‖A‖_HS ≤ (1+r_l)^{−1/2}. Il terzo è la monotonia di Rényi. Nessuna violazione su 400 nuclei casuali non negativi e positivi [N].
- **Il fattore 2 è perso proprio nel regime che interessa [D].** Per un oscillatore (trasferimento gaussiano, q = e^{−ωl}) si ha e = log((1+q)/(1−q)). La correlazione delle fette opposte è ρ = 1/cosh(ωl/2), quindi I = −½log(1−ρ²) = log((1+q)/(1−q)) = e **esattamente**. Per additività vale per ogni campo libero con trasferimento positivo. Conferma su griglia (nucleo di Mehler, 721 punti): I/e = 1,000000 [N]. Su nuclei casuali I/e va da 0,94 a 6,6 (mediana 1,1) e il massimo e/I trovato è 1,25 [N]. Quindi «I ≤ 0,0375» equivale in pratica a «e ≲ 0,0375». È **più severo** di e ≤ 0,05, il criterio con fattore 4 già disponibile. La variante a fattore 64 non guadagna nulla rispetto a misurare e.
- «Errore necessario» (disintegrazione H = H̄·(1−d)): verificata [D]; 0,05 + d/(1−d) con d = 0,024 dà 0,0746 ≤ 0,075.
- «Taglie iniziali»: l'aritmetica è corretta [D]. Gradi 31 e 43 minimi (30 e 42 danno 0,0025 e 0,0030 > 0,001); il costo esatto −N_p log(1−ε) coincide con N_p ε alla sesta cifra. Ma il calcolo razionale di un polinomio di grado 31 su 1536 placchette è irrealizzabile senza una contrazione controllata (lo ammette il README). Inoltre i dati (§5) indicano e(4; β = 4) ≈ 0,09 ± 0,06, cioè forse sopra 0,075 anche con un calcolo esatto.
- «Propagazione»: corretta [D]. La catena m → 2⌊m/4⌋ almeno dimezza, quindi la somma è ≤ c(1/8)(1 + 1/2 + …) = c/4. La disuguaglianza E_m − E_{2⌊m/4⌋} ≤ c/m resta [C].

**(iii) Disco senza zeri ⇒ (K4) — corretto [D], con avvertenza sulle costanti.**
Ho ricontrollato tutti i passi. Minorante con albero massimale (2V+1 link, massa ≥ c s^{−3/2}). Maggiorante in gauge temporale (2(m−1)m² integrali ≤ C s^{−3/2}). Secante da β/4 per |(log G)'| ≤ CV/β. |G(z)| ≤ G(Re z). Borel–Carathéodory |a_k| ≤ 2M/R^k. Tutto corretto. **Avvertenza:** la stima maggiora κ₄(S_n) e κ₄(S_{2n}) separatamente, senza la cancellazione del bulk (che nel gaussiano riduce 8·3d_n − 3d_{2n} a −42N). Con V = (qtβ)³ serve R ≫ qt·β^{2/3}, e R ≤ β/2 impone β ≫ (2qt)³. A q = 4096 questo significa β ≳ 5·10¹¹t³: il risultato è puramente asintotico. «Aggirare (K4)» con k nodi e R = β^p, (k−1)p > 2 è corretto [D], con la stessa avvertenza.

**(iv) Cumulante gaussiano e g² — gaussiano [D], g² solo schizzo.**
Verificati: κ₄ = 3 Tr B⁴; (K4) gaussiano = −42N'_c/β⁴ (calcolo esatto con d = 2N'_c(V−1), per n = 4, 6 e N'_c = 1, 3). Valori U(1) liberi 378, 1290 = 6(V−1). Controesempio con curvatura di Bakry–Émery: pendenza dκ₄/dε = −24, da me −23,98 per differenze finite [N]. L'affermazione «anche il coefficiente g² è O(V)» è un argomento di conteggio di potenze super-rinormalizzabile, plausibile ma senza trattamento dei modi costanti e dei resti: va etichettata **[C]/schizzo**, non [D].

**§5 numerico**: riproduzione identica. Il MC di κ₄/V (15 ± 38, −78 ± 110) è inconcludente, come dichiarato.

## 2. MCE — `monotonicity-cert/`

Riesecuzione identica; hash degli input OK. Controlli miei: [`mce_indep.py`](mce_indep.py) → [`mce_indep.txt`](mce_indep.txt).
- **Piccolo β [cert], verificato.** (a) Enumerazione a forza bruta mia dei sottoinsiemi di placchette a parità pari sul toro 2³ (dimensione ≤ 6): **6 di taglia 4, 8 di taglia 6, nessun altro**, come nel README. (b) Costanti dei polimeri ricalcolate in razionali: t(1+b)¹² = 0,048824 ≤ 0,049; (1−s)(b − t − 12t² − 210t³) = 0,0079934 ≤ s = 0,008. Il margine è stretto ma esatto. |c(z) − 1| ≤ q verificato numericamente sul cerchio. Numeri di Fuss–Catalan 1, 12, 210 corretti. (c) Code di Cauchy: raggio 0,0396 ≤ 3/64 per N = 2 a β ≤ 1/5000 (già 1/4000 fallisce: il limite è quasi ottimale per questo metodo); 5,97·10⁻⁸ ≤ 15/2²⁷ per N = 4 a β ≤ 10⁻¹⁹. (d) Pesi delle superfici: 4^{−k} per genere 1, controllato a mano col conteggio dei caratteri sul toro 2×2.
- **Grande β [D], plausibile e coerente.** Struttura corretta: dimensione 6V+3, luogo piatto di dimensione 5 (per SU(2) ogni tripla commutante non centrale sta in un toro massimale), β^{−(3V−1)}, quindi βδ'_N → 1. La parte sulle otto triple centrali e la pressione via Chatterjee (teorema 15.2, [K], non riletto da me) sono al livello di schizzo dettagliato. Controllo [N]: interpolando βN³(e₁₂ − e_N) a β = 5…14 con a + b/β ottengo a = 0,321 ± 0,003 (N = 2) e 0,324 ± 0,012 (N = 4). Con un termine 1/β² ottengo 0,359 ± 0,010 e 0,265 ± 0,038. Il limite [D] è 0,332 e 0,321: accordo. A β = 0,5 il MC dà δ'₂ ≈ 0,0096 ± 0,0026 contro 0,0110 della serie (fuori dal disco certificato: solo indicativo).
- **Limite (dichiarato):** la fascia 1/5000 < β < «soglia asintotica» resta scoperta; i due intervalli certificati sono minuscoli. Nessuna esagerazione nel README.

## 3. TOY — `continuum-toy/`

Riesecuzione identica. Controlli miei: [`toy_hpl_indep.py`](toy_hpl_indep.py) → [`toy_hpl_indep.txt`](toy_hpl_indep.txt).
- **SU(2) 2D [D], verificato.** Riccati r'_n = 1 − (2n+1)r_n/β − r_n², radice b_n = e^{−arsinh((n+½)/β)}, r_n < b_n (max(r_n − b_n) = −1,9·10⁻⁵ su griglia [N]) ⇒ (M_δ). Seme δ ≤ 0,0021 < η = 0,01 sulle prime finestre [N]; S_{4A} − 1 ≤ (S_A − 1)⁴; 3/8 come limite (numerica fino a N = 512).
- **Correzione 1 (minore).** Con N_k = 8, 9, … e β_k = N_k²/4, nella finestra (β_{k−1}, β_k] si ha gNa = 2N_k/√β ∈ [4, 2N_k/N_{k−1}·2). Nella prima finestra (16; 20,25] arriva a **9/2 = 4,5**, non a 3√2 = 4,243 [N, verificato]. Il README sembra aver usato ρ = 9/8 per il rapporto di t invece che di N. Di conseguenza: σ/g² ≥ log 99/(4t_max) = **4 log 99/81 ≈ 0,227** (non log 99/18 ≈ 0,255); m_flux(L)/g ≥ **2 log 99/9** (non log 99/(3√2)). Qualitativamente nulla cambia.
- **Villain U(1) 3D [D], verificato.** min_t B(t) = 0,226 a t ≈ 7,5 (≫ 1/20); e^{24/5} = 121,5 > 101; e^{44/7} = 536,8 < 550; e⁴ < 55; −4 log(1−e^{−2π}) = 0,007477 > 4/550; B(20) − B(10) = 0,3067 > 0 (quindi (M_δ) globale falso). La conclusione «δ ≥ 1/20 + 4/550 a taglia fisica limitata, (P3*) fallisce» è corretta. Il limite su Δ₃ via R1 è corretto se R1 vale (rivisto altrove).
- §3 (cosa serve in 3D): descrittivo, coerente con CP; nessun errore trovato.

## 4. HPL — `continuum-hplus/`

Riesecuzione identica. Controlli miei nello stesso script.
- **Identità di raffinamento [D]** ricontrollata algebricamente. Telescopio y_j = Σ L^{−3(s+1)} x_{j+s}(L^s t): corretto.
- **Gaussiano massivo [D], verificato.** Il limite continuo ha la forma chiusa B(M) = Σ_{w≠0} e^{−M|w|}(1+M|w|)/(4π|w|³), che ho derivato via K_{3/2}. Dà X(1) = 6,2131575901, identico al valore della cartella. Il reticolo l'ho calcolato con un metodo diverso: nucleo del calore p_u = Πe^{−2u}I_{x_i}(2u), con periodizzazione fattorizzata. Coincide alle 8 cifre per n = 4, 8, 16, 32. n²(x_n − X) = 8,14; 6,12; 5,70; 5,62: **il tasso osservato è n⁻²**, migliore del C/N_j dimostrato [N].
- **Controesempio [D], verificato.** X'(1) ≈ −6,17 < 0. Gli incrementi positivi valgono ≈ 12/(j+2) per j pari: la loro somma diverge, mentre x_j → X(1). È un controesempio alle sole proprietà strutturali (RP, località, stabilità, convessità), come dichiarato; non dice nulla su Wilson.
- §2 (fonti Bałaban, Chatterjee): lettura prudente, nessuna sovrastima. Le citazioni SA [(M4)(ii), C-361-13] corrispondono alle righe indicate.
- [N] SU(2): incrementi ±0,07, inconcludenti; G2 è un'altra osservabile. Corretto dirlo.

## 5. Domanda chiave: «informazione mutua ≤ 0,0375 nat»

**Corretta?** Sì [D]: e ≤ 2I_J, quindi I_J ≤ 0,0375 ⇒ e ≤ 0,075 ⇒ fattore 64 (§1 (ii)). Va però scritta con la definizione esatta di §1 (l pari, fette opposte a distanza l/2, *tutti* i link spaziali, KL in nat). Meglio usare la forma più fine D_{1/2}(J‖μ⊗μ) ≤ 0,0375, o direttamente 2log(1+r_l) ≤ 0,075. Il punto principale: **I_J = e nei modelli gaussiani**, quindi la soglia su I è in pratica un fattore 2 più severa del necessario.

**Misurabile in pratica?** Direttamente, **no** [S].
1. Non esiste uno stimatore campionario affidabile *dall'alto* dell'informazione mutua in 192–432 dimensioni: KSG e simili sono distorti; i limiti variazionali (MINE, Donsker–Varadhan) danno *minoranti*, la direzione sbagliata per un criterio sufficiente.
2. La formula esatta I = E_J[log J/(μ⊗μ)] richiede per ogni campione log A(x,y), log A²(x,x), log A²(y,y), cioè partizioni di mezzi tori a bordo fissato: molto più costoso di e.
3. e invece è un rapporto di partizioni non vincolate: **e = 2F(l,2l,2l) − F(2l,2l,2l) = 2·L_{T=2τ}** nel linguaggio di `nS_analyze2.py` (τ = l, T = 2l, fetta 2l×2l). Inoltre **e ≤ 2L** con la «traccia a metà tempo» L già misurata in `coverage-map/` (T = 4τ), ed e ≈ 2r_l ≈ 2n_S(l)·e^{−lE₁} in termini dello spettro neutro.
4. Con l'integrazione in β gli errori sono ±0,05 (tabella sotto): troppo grandi. Proposta [S, non provata]: una quadratura in λ dell'«incollatura» di due tori l in un toro 2l, interpolando solo le placchette temporali attraverso i due tagli (≈ 16l² placchette), come già fatto con successo per i twist (σ ≈ 2·10⁻⁴ per δ_G). I twist misurano un'altra grandezza, ma lo strumento è lo stesso.

**Realistica a n = 4, 6?** Dati esistenti, nessun nuovo MC ([`seed_e_from_data.py`](seed_e_from_data.py) → [`seed_e_from_data.txt`](seed_e_from_data.txt) e `coverage-map/out4_nS.csv`) [N]:

| geometria (lato del cubo doppio n = 2l) | ℓ_m | e (o maggiorante 2L) | I_J atteso (≥ e/2; ≈ e se gaussiano) |
|---|---|---|---|
| n = 4 (l = 2) | 9 / 10 / 11 | 0,21 ± 0,05 / 0,08 ± 0,05 / 0,01 ± 0,05 | 0,1–0,2 / 0,04–0,08 / ≲ 0,05 |
| n = 6 (l = 3) | 9 / 10 / 11 | 0,17 ± 0,06 / 0,09 ± 0,06 / 0,06 ± 0,06 | 0,09–0,17 / 0,04–0,09 / ≲ 0,06 |
| t = 1, l = β = 4 (n = 8) | 9,7 | 2L = 0,088 ± 0,057 | 0,04–0,09 |
| t = 1, l = β = 6 (n = 12) | 9,1 | nessun dato; da n = 8 a ℓ_m ≈ 9: ≈ 0,15–0,17 [S] | ≈ 0,08–0,17 [S] |
| t ≤ 0,89, qualunque l ∈ {2, 3, 4} | ≤ 8,6 | ≥ 0,25 ± 0,06 | ≥ 0,13 |

Conclusione [N/S]: **a t = 1 la soglia 0,0375 non è realistica**; il valore centrale atteso è 1–4 volte sopra. Anche e ≤ 0,075 è al limite: 0,09 ± 0,06 a l = 4. I dati scendono di un fattore ≈ 2,2–2,7 per unità di ℓ_m: e ≈ 0,075 verso ℓ_m ≈ 10, I ≈ e ≈ 0,0375 verso ℓ_m ≈ 10,7–10,8. Questo corrisponde a t ≈ 1,1–1,2 per l = 4, 6, con errori attuali che non permettono di deciderlo. **Raccomandazione all'agente che vuole misurare:** misurare e(l;β) (o 2L) con errore ≤ 0,005 a t ∈ [1; 1,3], l = 4, 6, invece di I.

## 6. Riproduzione

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 .venv/bin/python review-continuum-dic14/osa5_indep.py      > review-continuum-dic14/osa5_indep.txt    
nice -n 10 .venv/bin/python review-continuum-dic14/mce_indep.py       > review-continuum-dic14/mce_indep.txt
nice -n 10 .venv/bin/python review-continuum-dic14/toy_hpl_indep.py   > review-continuum-dic14/toy_hpl_indep.txt
nice -n 10 .venv/bin/python review-continuum-dic14/seed_e_from_data.py > review-continuum-dic14/seed_e_from_data.txt # legge coverage-map/data/out_flux
```
Riesecuzioni degli script originali in `rerun/` (tutte identiche agli output delle cartelle). Un thread, portatile; ciascuno sotto i 2 minuti.

**Cosa NON ho verificato:** la fonte Chatterjee (teorema 15.2) e Bałaban; la lettura completa dei manoscritti SA oltre le righe citate (controllate solo le righe indicate per C-361-5, C-361-13, (M4)(ii), sf-coin); la soglia «10^{10^{11}} siti» di OSA5; il lemma R1 (rivisto altrove); l'enumerazione delle 60 superfici di N = 4 (solo il conteggio di N = 2 è rifatto da me).

## 7. Riconciliazione con OSA6 (`osare-astra-6/`, aggiunta del 14 dic)

**1. Convenzioni: sono due grandezze diverse; nessuna contraddizione.** Le due stime usano lo stesso β e lo stesso ℓ_m nominale, ma un l diverso.

| | mia tabella §5 | OSA6 |
|---|---|---|
| significato di n | lato del **cubo raddoppiato**, n = 2l | lato del **cubo base**, l = n; cubo raddoppiato 2n |
| scatola di e(l) | (n/2) × n × n | n × 2n × 2n |
| ℓ_m | formula di coverage-map per il lato n | stessa formula per il lato n (= l) |
| a ℓ_m = 9, n = 4 (β = 2,4216) | e(2), t = l/β = 0,83 | e(4), t = 1,65 |
| a ℓ_m = 9, n = 6 (β = 3,3579) | e(3), t = 0,89 | e(6), t = 1,79 |
| traccia usata | L su fetta n×n, τ = n/2 = l, T = 4l | L su fetta 2n×2n, τ = n/2 = l/2, T = 2l |

La scatola di OSA6 è doppia della mia in ogni direzione. A β fisso e(l) cala molto con l, quindi 0,17–0,21 (mia, l = n/2) e 0,018 (OSA6, l = n) sono compatibili. Concordano anche le sovrapposizioni: la mia riga «2L, 8×8×4 vs 8×8×16» a l = 4, β = 2,5 dà 0,038 ± 0,05; il tetto di OSA6 a l = 4, β = 2,42 dà 0,018. Il mio giudizio «non realistico a t = 1, forse a t ≳ 1,1–1,2» resta valido. I punti di OSA6 sono a t ≈ 1,65–1,8, dentro la zona favorevole. Correzione di formulazione: nel mio rapporto breve «a ℓ_m = 9 (n = 4, 6)» va letto «cubo raddoppiato di lato 4, 6».

**2. Il tetto 2s è valido [D] (con L esatto); con L misurato è [N].** Ricontrollato (`plan_v2.py` riproduce U(L+2σ) = 0,0467 e 0,0375). Siano r_i = (λ_i/λ₀)^{l/2} ed R = Σ_{i>0} r_i.
- K = e^{4L} = Z(l/2)⁴/Z(2l) = (1+R)⁴/(1+Σr_i⁴).
- Da Σr_i⁴ ≤ min(R, R⁴) segue R ≤ e^{4L/3} − 1; l'iterazione a ← e^L(1+a⁴)^{1/4} − 1 è monotona e resta un maggiorante.
- Poi s = log(1+Σr_i²) ≤ log(1+R²) ed e = 2s − log(1+Σr_i⁴) ≤ 2s ≤ U(L) = 2log(1+a²).

**Perché è più stretto di 2L:** usa la traccia a metà del tempo (τ = l/2) e il guadagno quadratico Σr_i² ≤ (Σr_i)². Il mio 2L usa τ = l ed è solo lineare. Avvertenze:
- U è convessa e cresce in fretta: il margine dipende dalla coda di L, non dalla media.
- Il criterio funziona solo se L ≤ 0,147 (U(0,147) = 0,05). A ℓ_m = 8, n = 4 il valore centrale L = 0,18 dà U = 0,076: là **nessuna** statistica su L basta e serve e diretto (o il gap).
- Le colonne «s ceiling» con il gap e «e_model» di OSA6 sono scenari [S], non tetti.

**3. Decisione pratica.**
- *Il piano attuale può decidere e < 0,05?* Solo a stento. Con σ_e = 0,015 e e vero ≈ 10⁻⁴ (modello) si otterrebbe e + 3σ ≈ 0,045. Ma l'errore di quadratura del metodo diretto è grande: |trapezi − spline| fino a 0,043 a passo 0,25, presumibilmente ≈ 0,01 a passo 0,125. È dello stesso ordine di σ e va controllato. Costo 166 ore-core, di cui 158 per n = 6.
- *La via L è molto più economica.* Il prefattore dell'integrando è 6n³ invece di 24n³: varianza 16 volte minore a parità di sweep. Inoltre il criterio è quadratico in R. Con lo stesso modello di costo di `plan.py`:

| σ_L obiettivo | ore-core n = 4 | ore-core n = 6 | U(L+3σ+abs(quad)) n = 4 / n = 6 |
|---|---|---|---|
| attuale (0,026 / 0,028) | — | — | 0,069 / 0,062 |
| 0,015 | 0,6 | 10,0 | 0,043 / 0,036 |
| 0,010 | 1,2 | 22,3 | 0,034 / 0,027 |
| 0,0075 | 2,1 | 39,5 | 0,030 / 0,023 |

- **Raccomandazione [S]:** fermare il piano attuale e sostituirlo con [`jobs_v2.txt`](jobs_v2.txt) (592 lavori, **≈ 50 ore-core** invece di 166, non lanciati). Il file contiene:
  - via L con σ_L = 0,0075 sui tori (2n)²×(n/2) e (2n)³, griglia di OSA6 (passo 0,125 fino a 2,75 / 3,75), catene 71–74 per non collidere con i dati esistenti: 41,6 ore-core;
  - i 176 lavori diretti di OSA6 per **n = 4 soltanto** (8,4 ore-core), come controllo incrociato di e e per ℓ_m = 8, dove la via L non può decidere.
- Il diretto n = 6 (158 ore-core) non serve per decidere e < 0,05 a ℓ_m = 9.
- La mia soglia σ ≤ 0,005 del §5 riguardava il regime vicino alla soglia (t ∈ [1; 1,3], e ≈ 0,04–0,09). Non si applica ai punti di OSA6, dove e atteso ≪ 0,05.
- Controlli da fare a calcolo finito: dimezzare i nodi (quadratura); rifondere i blocchi (autocorrelazione); fondere i nuovi dati con `coverage-map/data/out_flux` solo dopo aver verificato l'accordo entro gli errori.
- L'eseguibile e il formato delle righe sono quelli di `osare-astra-6/jobs.txt`. Per lanciarlo basta sostituire il JOBFILE in `chain_osa6.sh` (decisione del coordinatore). Riproduzione: `.venv/bin/python review-continuum-dic14/plan_v2.py` → [`plan_v2.txt`](plan_v2.txt), poi si aggiungono le righe `osa6_4_*` di `osare-astra-6/jobs.txt`.

---

## English version

# review-continuum-dic14 — Referee report on four continuum-directed deliveries

14 December 2026 · Referee: Claude Opus 5.5 (independent of the GPT authors). Labels: **[D]** proved, **[cert]** certified with hypotheses (exact arithmetic), **[N]** numerical, **[C]** open/conjecture, **[S]** estimate or untested proposal. This review is itself **not reviewed**. No reviewed folder was modified; all new files are in this folder.

## 0. In brief

| Delivery | Verdict | Decisive points |
|---|---|---|
| `osare-astra-5/` (OSA5, Astra) | **correct with corrections** (of scope, not of logic) | (i) and (ii) checked line by line and with my own computations; (ii) is true but **wastes a factor 2**: in Gaussian models I = e exactly, so "I ≤ 0.0375" is in practice as strong as "e ≲ 0.0375", stricter than the already available e ≤ 0.05; (iii) correct, but constants grow like (qt)³; (iv) the Gaussian computation is [D], the g² coefficient is only a sketch |
| `monotonicity-cert/` (MCE) | **correct** | [cert] reproduced and re-checked with my own code; asymptotics [D] consistent with MC (1/β extrapolation) |
| `continuum-toy/` (TOY) | **correct with minor corrections** | the physical size of the 2D seed is ≤ 9/(2g), not 3√2/g; slightly weaker constants follow; everything else verified |
| `continuum-hplus/` (HPL) | **correct** | Gaussian (H⁺) [D] (numerically the rate is n⁻², better than the proved C/N); counterexample verified; SU(2) data remain inconclusive |

All scripts of the four folders, rerun, give **byte-identical** outputs (`rerun/`); `sha256sum -c monotonicity-cert/inputs.sha256` is OK.

**Answer to the key question (§5).** The statement "I ≤ 0.0375 nat ⇒ e ≤ 0.075 ⇒ seed at factor 64" is **correct** [D]. It is **not a good measurement target**: the mutual information of two slices with 192 (l = 4) or 432 (l = 6) gauge-reduced degrees of freedom cannot be reliably bounded from above, and it is *more expensive* than e itself, which is a plain ratio of partition functions. It is **not realistic at t = 1**: from existing data e ≈ 0.09 ± 0.06 at l = β = 4 and ≈ 0.17–0.21 at ℓ_m = 9 (n = 4, 6), while I ≥ e/2 always and I ≈ e in the Gaussian regime. Recommendation: **measure e directly** (or its upper bound 2 log(1+r_l)), not I.

## 1. OSA5 — `osare-astra-5/`

Rerun: `check.py` → identical to `check.txt`; `test.py` → identical to `output.txt` (fixed seed). My checks: [`osa5_indep.py`](osa5_indep.py) → [`osa5_indep.txt`](osa5_indep.txt).

**(i) Optimal rank-two doubling — correct [D]; table [cert].**
- Step inequality: with p_i = λ_i^s/Σλ^s and u = Σp_i² = e^{−D(s)}, one has 1 − e^{−D(2s)} = 2Σ_{i<j}(p_ip_j)²/u² ≤ (e^D − 1)²/2. Re-checked; it needs only nonnegative transfer eigenvalues (S1). It is optimal at rank two.
- I redid by hand the three bounds B, C, W(C) and the telescope Δ_{2l} = 4D(2l;2l,2l) + 2D(2l;4l,2l) + D(2l;4l,4l). The exact identity is D(l;4l,2l) = 2e(l) + D(2l;2l,2l) − 2D(2l;l,2l), and the subtracted term is ≥ 0. Numerical check on the massive 3D lattice Gaussian (reflection positive in every direction): identity exact to 10⁻¹³, and all inequalities hold in the cases inside the domain of W [N].
- Table q(x): with my own implementation (outward rounding to multiples of 2⁻⁶⁴, different Taylor tail) I get **the same factors 4, 16, 64, 512, 4096** [cert]. The step from (1.01; 1.022) is very stable: it gives exp e ≤ 1.00084. New: the basin threshold of the iteration is **x\* = 0.0758333** [N]; 0.07583 is 3·10⁻⁶ below it and x = 0.07584 does not converge. So 0.07583 is essentially the end point of the method, with q → ∞ as one approaches it.
- Conditional theorem: positive Lagrange weights with sum 1 + u/2 ≤ 9/8, node product u(2+u) ≤ 9/16, remainder 0.6·(9/16)/24 = 3·0.6/128, all verified in rationals. The factor (n/(ql_i))³ ≤ 1.01 correctly comes from D1 (F/|n| non-increasing). Final value 119367/2800000 = 0.0426311 < 0.04264 [D].
- **Corrections of scope.** (a) The physical size grows by 4096: n/β → 4096t, so the CP criterion gives m/g² > 0.306/(4·4096t), i.e. 1024 times weaker than at q = 4. (b) (K4) must be required at that size. The cost is stated in the README ("the gain costs physical size") but belongs in the statement.

**(ii) Reduction to two sections — correct [D], but with a wasted factor 2.**
- *Exact definition* (to be made explicit before measuring): l even; periodic torus l (time) × 2l × 2l; X, Y = configurations of **all spatial links** of the time slices 0 and l/2; J = their joint law in the Wilson measure; μ = marginal; I_J = KL(J ‖ μ⊗μ) in nats. J is invariant under independent gauge transformations on the two slices, so I_J is also the mutual information of the gauge orbits. Gauge-reduced dimension of one slice: 12l² (192 at l = 4, 432 at l = 6).
- e^{−e(l)} = H(P₂,Q₂) = Tr A⁴/(Tr A²)², A = T^{l/2}: verified, also by brute force on a 5×5 kernel (agreement to 10⁻¹⁵).
- e ≤ 2I_J: verified. Finer chain [D, this review]: **e ≤ 2 log(1+r_l) ≤ 2 D_{1/2}(J‖μ⊗μ) ≤ 2 I_J**, with r_l = Σ_{i≥1}(λ_i/λ₀)^l and D_{1/2} = −2 log H(J,μ⊗μ). The first step follows from e = 2log(1+r_l) − log(1+r_{2l}). The second from H(J,μ⊗μ) = ⟨√μ,A√μ⟩/‖A‖_HS ≤ (1+r_l)^{−1/2}. The third is Rényi monotonicity. No violation on 400 random nonnegative positive kernels [N].
- **The factor 2 is lost exactly in the relevant regime [D].** For one oscillator (Gaussian transfer matrix, q = e^{−ωl}) one has e = log((1+q)/(1−q)). The correlation of opposite slices is ρ = 1/cosh(ωl/2), hence I = −½log(1−ρ²) = log((1+q)/(1−q)) = e **exactly**. By additivity this holds for every free field with positive transfer matrix. Grid confirmation (Mehler kernel, 721 points): I/e = 1.000000 [N]. On random kernels I/e ranges from 0.94 to 6.6 (median 1.1), and the largest e/I found is 1.25 [N]. Hence "I ≤ 0.0375" is in practice equivalent to "e ≲ 0.0375". This is **stricter** than e ≤ 0.05, the factor-4 criterion already available. The factor-64 variant gains nothing over measuring e.
- "Necessary error" (disintegration H = H̄·(1−d)): verified [D]; 0.05 + d/(1−d) with d = 0.024 gives 0.0746 ≤ 0.075.
- "Initial sizes": the arithmetic is correct [D]. Degrees 31 and 43 are minimal (30 and 42 give 0.0025 and 0.0030 > 0.001); the exact cost −N_p log(1−ε) agrees with N_p ε to six digits. But the rational computation of a degree-31 polynomial on 1536 plaquettes is unfeasible without a controlled contraction (the README admits it). Moreover the data (§5) indicate e(4; β = 4) ≈ 0.09 ± 0.06, i.e. possibly above 0.075 even with an exact computation.
- "Propagation": correct [D]. The chain m → 2⌊m/4⌋ at least halves, so the sum is ≤ c(1/8)(1 + 1/2 + …) = c/4. The inequality E_m − E_{2⌊m/4⌋} ≤ c/m remains [C].

**(iii) Zero-free disc ⇒ (K4) — correct [D], with a caveat on constants.**
I re-checked every step. Lower bound with a maximal tree (2V+1 links, mass ≥ c s^{−3/2}). Upper bound in temporal gauge (2(m−1)m² integrals ≤ C s^{−3/2}). Secant from β/4 for |(log G)'| ≤ CV/β. |G(z)| ≤ G(Re z). Borel–Carathéodory |a_k| ≤ 2M/R^k. All correct. **Caveat:** the estimate bounds κ₄(S_n) and κ₄(S_{2n}) separately, without the bulk cancellation (which in the Gaussian reduces 8·3d_n − 3d_{2n} to −42N). With V = (qtβ)³ one needs R ≫ qt·β^{2/3}, and R ≤ β/2 forces β ≫ (2qt)³. At q = 4096 this means β ≳ 5·10¹¹t³: the result is purely asymptotic. "Bypassing (K4)" with k nodes and R = β^p, (k−1)p > 2, is correct [D], with the same caveat.

**(iv) Gaussian cumulant and g² — Gaussian [D], g² only a sketch.**
Verified: κ₄ = 3 Tr B⁴; Gaussian (K4) = −42N'_c/β⁴ (exact computation with d = 2N'_c(V−1), for n = 4, 6 and N'_c = 1, 3). Free U(1) values 378, 1290 = 6(V−1). Bakry–Émery counterexample: slope dκ₄/dε = −24, mine −23.98 by finite differences [N]. The claim "the g² coefficient is also O(V)" is a super-renormalizable power-counting argument, plausible but without treatment of constant modes and remainders: it should be labelled **[C]/sketch**, not [D].

**§5 numerics**: identical reproduction. The MC of κ₄/V (15 ± 38, −78 ± 110) is inconclusive, as stated.

## 2. MCE — `monotonicity-cert/`

Identical rerun; input hashes OK. My checks: [`mce_indep.py`](mce_indep.py) → [`mce_indep.txt`](mce_indep.txt).
- **Small β [cert], verified.** (a) My own brute-force enumeration of link-even plaquette subsets on the 2³ torus (size ≤ 6): **6 of size 4, 8 of size 6, no others**, as in the README. (b) Polymer constants recomputed in rationals: t(1+b)¹² = 0.048824 ≤ 0.049; (1−s)(b − t − 12t² − 210t³) = 0.0079934 ≤ s = 0.008. The margin is tight but exact. |c(z) − 1| ≤ q checked numerically on the circle. Fuss–Catalan numbers 1, 12, 210 correct. (c) Cauchy tails: radius 0.0396 ≤ 3/64 for N = 2 at β ≤ 1/5000 (1/4000 already fails: the bound is nearly optimal for this method); 5.97·10⁻⁸ ≤ 15/2²⁷ for N = 4 at β ≤ 10⁻¹⁹. (d) Surface weights: 4^{−k} for genus 1, checked by hand via the character count on the 2×2 torus.
- **Large β [D], plausible and consistent.** The structure is correct: dimension 6V+3, flat locus of dimension 5 (for SU(2) every non-central commuting triple lies in a maximal torus), β^{−(3V−1)}, hence βδ'_N → 1. The part on the eight central triples and the pressure via Chatterjee (Theorem 15.2, [K], not re-read by me) are at the level of a detailed sketch. Check [N]: fitting βN³(e₁₂ − e_N) at β = 5…14 with a + b/β I get a = 0.321 ± 0.003 (N = 2) and 0.324 ± 0.012 (N = 4). With a 1/β² term I get 0.359 ± 0.010 and 0.265 ± 0.038. The [D] limit is 0.332 and 0.321: agreement. At β = 0.5 MC gives δ'₂ ≈ 0.0096 ± 0.0026 against 0.0110 from the series (outside the certified disc: indicative only).
- **Limit (stated):** the band 1/5000 < β < "asymptotic threshold" remains uncovered; the two certified intervals are tiny. No overstatement in the README.

## 3. TOY — `continuum-toy/`

Identical rerun. My checks: [`toy_hpl_indep.py`](toy_hpl_indep.py) → [`toy_hpl_indep.txt`](toy_hpl_indep.txt).
- **2D SU(2) [D], verified.** Riccati r'_n = 1 − (2n+1)r_n/β − r_n², root b_n = e^{−arsinh((n+½)/β)}, r_n < b_n (max(r_n − b_n) = −1.9·10⁻⁵ on a grid [N]) ⇒ (M_δ). Seed δ ≤ 0.0021 < η = 0.01 on the first windows [N]; S_{4A} − 1 ≤ (S_A − 1)⁴; 3/8 as limit (numerics up to N = 512).
- **Correction 1 (minor).** With N_k = 8, 9, … and β_k = N_k²/4, in the window (β_{k−1}, β_k] one has gNa = 2N_k/√β ∈ [4, 2N_k/N_{k−1}·2). In the first window (16; 20.25] it reaches **9/2 = 4.5**, not 3√2 = 4.243 [N, verified]. The README seems to have used ρ = 9/8 for the ratio of t instead of N. Consequently: σ/g² ≥ log 99/(4t_max) = **4 log 99/81 ≈ 0.227** (not log 99/18 ≈ 0.255); m_flux(L)/g ≥ **2 log 99/9** (not log 99/(3√2)). Nothing changes qualitatively.
- **3D Villain U(1) [D], verified.** min_t B(t) = 0.226 at t ≈ 7.5 (≫ 1/20); e^{24/5} = 121.5 > 101; e^{44/7} = 536.8 < 550; e⁴ < 55; −4 log(1−e^{−2π}) = 0.007477 > 4/550; B(20) − B(10) = 0.3067 > 0 (so global (M_δ) is false). The conclusion "δ ≥ 1/20 + 4/550 at bounded physical size, (P3*) fails" is correct. The bound on Δ₃ via R1 is correct if R1 holds (reviewed elsewhere).
- §3 (what 3D needs): descriptive, consistent with CP; no error found.

## 4. HPL — `continuum-hplus/`

Identical rerun. My checks are in the same script.
- **Refinement identity [D]** re-checked algebraically. Telescope y_j = Σ L^{−3(s+1)} x_{j+s}(L^s t): correct.
- **Massive Gaussian [D], verified.** The continuum limit has the closed form B(M) = Σ_{w≠0} e^{−M|w|}(1+M|w|)/(4π|w|³), which I derived via K_{3/2}. It gives X(1) = 6.2131575901, identical to the folder's value. I computed the lattice with a different method: heat kernel p_u = Πe^{−2u}I_{x_i}(2u), with factorised periodisation. It agrees to 8 digits for n = 4, 8, 16, 32. n²(x_n − X) = 8.14; 6.12; 5.70; 5.62: **the observed rate is n⁻²**, better than the proved C/N_j [N].
- **Counterexample [D], verified.** X'(1) ≈ −6.17 < 0. The positive increments are ≈ 12/(j+2) for even j: their sum diverges while x_j → X(1). It is a counterexample to the structural properties only (RP, locality, stability, convexity), as stated; it says nothing about Wilson.
- §2 (Bałaban, Chatterjee): careful reading, no overstatement. The SA citations [(M4)(ii), C-361-13] match the cited lines.
- [N] SU(2): increments ±0.07, inconclusive; G2 is a different observable. Correctly said.

## 5. Key question: "mutual information ≤ 0.0375 nat"

**Correct?** Yes [D]: e ≤ 2I_J, hence I_J ≤ 0.0375 ⇒ e ≤ 0.075 ⇒ factor 64 (§1 (ii)). It must, however, be written with the exact definition of §1 (l even, opposite slices at distance l/2, *all* spatial links, KL in nats). The finer forms D_{1/2}(J‖μ⊗μ) ≤ 0.0375, or directly 2log(1+r_l) ≤ 0.075, are better. The main point: **I_J = e in Gaussian models**, so the threshold on I is in practice a factor 2 stricter than necessary.

**Measurable in practice?** Directly, **no** [S].
1. There is no reliable sample-based *upper* estimator of mutual information in 192–432 dimensions: KSG and similar estimators are biased; variational bounds (MINE, Donsker–Varadhan) give *lower* bounds, the wrong direction for a sufficient criterion.
2. The exact formula I = E_J[log J/(μ⊗μ)] needs, for each sample, log A(x,y), log A²(x,x), log A²(y,y), i.e. partition functions of half-tori with fixed boundaries: far more expensive than e.
3. e instead is a ratio of unconstrained partition functions: **e = 2F(l,2l,2l) − F(2l,2l,2l) = 2·L_{T=2τ}** in the language of `nS_analyze2.py` (τ = l, T = 2l, slice 2l×2l). Moreover **e ≤ 2L** with the "half-time trace" L already measured in `coverage-map/` (T = 4τ), and e ≈ 2r_l ≈ 2n_S(l)·e^{−lE₁} in terms of the neutral spectrum.
4. With β-integration the errors are ±0.05 (table below): too large. Proposal [S, untested]: a λ-quadrature of the "gluing" of two l-tori into one 2l-torus, interpolating only the temporal plaquettes across the two cuts (≈ 16l² plaquettes), as already done successfully for twists (σ ≈ 2·10⁻⁴ for δ_G). Twists measure a different quantity, but the tool is the same.

**Realistic at n = 4, 6?** Existing data, no new MC ([`seed_e_from_data.py`](seed_e_from_data.py) → [`seed_e_from_data.txt`](seed_e_from_data.txt) and `coverage-map/out4_nS.csv`) [N]:

| geometry (side of the doubled cube n = 2l) | ℓ_m | e (or upper bound 2L) | expected I_J (≥ e/2; ≈ e if Gaussian) |
|---|---|---|---|
| n = 4 (l = 2) | 9 / 10 / 11 | 0.21 ± 0.05 / 0.08 ± 0.05 / 0.01 ± 0.05 | 0.1–0.2 / 0.04–0.08 / ≲ 0.05 |
| n = 6 (l = 3) | 9 / 10 / 11 | 0.17 ± 0.06 / 0.09 ± 0.06 / 0.06 ± 0.06 | 0.09–0.17 / 0.04–0.09 / ≲ 0.06 |
| t = 1, l = β = 4 (n = 8) | 9.7 | 2L = 0.088 ± 0.057 | 0.04–0.09 |
| t = 1, l = β = 6 (n = 12) | 9.1 | no data; from n = 8 at ℓ_m ≈ 9: ≈ 0.15–0.17 [S] | ≈ 0.08–0.17 [S] |
| t ≤ 0.89, any l ∈ {2, 3, 4} | ≤ 8.6 | ≥ 0.25 ± 0.06 | ≥ 0.13 |

Conclusion [N/S]: **at t = 1 the threshold 0.0375 is not realistic**; the expected central value is 1–4 times above it. Even e ≤ 0.075 is borderline: 0.09 ± 0.06 at l = 4. The data fall by a factor ≈ 2.2–2.7 per unit of ℓ_m: e ≈ 0.075 near ℓ_m ≈ 10, I ≈ e ≈ 0.0375 near ℓ_m ≈ 10.7–10.8. This corresponds to t ≈ 1.1–1.2 for l = 4, 6, and the current errors do not allow a decision. **Recommendation to the agent who wants to measure:** measure e(l;β) (or 2L) with error ≤ 0.005 at t ∈ [1; 1.3], l = 4, 6, instead of I.

## 6. Reproduction

Commands as in the Italian §6 (one thread, laptop, each under 2 minutes). Reruns of the original scripts in `rerun/` (all identical to the folders' outputs).

**What I did NOT verify:** the Chatterjee (Theorem 15.2) and Bałaban sources; a full reading of the SA manuscripts beyond the cited lines (only the indicated lines were checked for C-361-5, C-361-13, (M4)(ii), sf-coin); the "10^{10^{11}} sites" threshold of OSA5; lemma R1 (reviewed elsewhere); the enumeration of the 60 surfaces for N = 4 (only the N = 2 count was redone by me).

## 7. Reconciliation with OSA6 (`osare-astra-6/`, added 14 Dec) (English)

**1. Conventions: two different quantities, no contradiction.** The two estimates use the same β and the same nominal ℓ_m, but a different l.

| | my table §5 | OSA6 |
|---|---|---|
| meaning of n | side of the **doubled cube**, n = 2l | side of the **base cube**, l = n; doubled cube 2n |
| box of e(l) | (n/2) × n × n | n × 2n × 2n |
| ℓ_m | coverage-map formula for side n | same formula for side n (= l) |
| at ℓ_m = 9, n = 4 (β = 2.4216) | e(2), t = l/β = 0.83 | e(4), t = 1.65 |
| at ℓ_m = 9, n = 6 (β = 3.3579) | e(3), t = 0.89 | e(6), t = 1.79 |
| trace used | L on slice n×n, τ = n/2 = l, T = 4l | L on slice 2n×2n, τ = n/2 = l/2, T = 2l |

OSA6's box is twice mine in every direction. At fixed β, e(l) drops fast with l, so 0.17–0.21 (mine, l = n/2) and 0.018 (OSA6, l = n) are compatible. The overlaps also agree: my row "2L, 8×8×4 vs 8×8×16" at l = 4, β = 2.5 gives 0.038 ± 0.05; OSA6's ceiling at l = 4, β = 2.42 gives 0.018. My verdict "not realistic at t = 1, perhaps at t ≳ 1.1–1.2" stands. OSA6's points are at t ≈ 1.65–1.8, inside the favourable zone. Wording fix: in my short report "at ℓ_m = 9 (n = 4, 6)" should read "doubled cube of side 4, 6".

**2. The 2s ceiling is valid [D] (with exact L); with measured L it is [N].** Re-checked (`plan_v2.py` reproduces U(L+2σ) = 0.0467 and 0.0375). Let r_i = (λ_i/λ₀)^{l/2} and R = Σ_{i>0} r_i.
- K = e^{4L} = Z(l/2)⁴/Z(2l) = (1+R)⁴/(1+Σr_i⁴).
- From Σr_i⁴ ≤ min(R, R⁴) it follows that R ≤ e^{4L/3} − 1; the iteration a ← e^L(1+a⁴)^{1/4} − 1 is monotone and remains an upper bound.
- Then s = log(1+Σr_i²) ≤ log(1+R²) and e = 2s − log(1+Σr_i⁴) ≤ 2s ≤ U(L) = 2log(1+a²).

**Why it is tighter than 2L:** it uses the trace at half the time (τ = l/2) and the quadratic gain Σr_i² ≤ (Σr_i)². My 2L uses τ = l and is only linear. Caveats:
- U is convex and grows fast: the margin depends on the tail of L, not on its mean.
- The criterion works only if L ≤ 0.147 (U(0.147) = 0.05). At ℓ_m = 8, n = 4 the central L = 0.18 gives U = 0.076: there **no** statistics on L suffices, and one needs e directly (or the gap).
- OSA6's "s ceiling" columns with the gap and its "e_model" are scenarios [S], not ceilings.

**3. Practical decision.**
- *Can the current plan decide e < 0.05?* Only barely. With σ_e = 0.015 and true e ≈ 10⁻⁴ (model) one would get e + 3σ ≈ 0.045. But the quadrature error of the direct method is large: |trapezoid − spline| up to 0.043 at step 0.25, presumably ≈ 0.01 at step 0.125. It is of the same order as σ and must be controlled. Cost 166 core-hours, of which 158 for n = 6.
- *The L route is much cheaper.* The integrand prefactor is 6n³ instead of 24n³: 16 times less variance for the same sweeps. Moreover the criterion is quadratic in R. With the same cost model as `plan.py`:

| target σ_L | core-h n = 4 | core-h n = 6 | U(L+3σ+abs(quad)) n = 4 / n = 6 |
|---|---|---|---|
| current (0.026 / 0.028) | — | — | 0.069 / 0.062 |
| 0.015 | 0.6 | 10.0 | 0.043 / 0.036 |
| 0.010 | 1.2 | 22.3 | 0.034 / 0.027 |
| 0.0075 | 2.1 | 39.5 | 0.030 / 0.023 |

- **Recommendation [S]:** stop the current plan and replace it with [`jobs_v2.txt`](jobs_v2.txt) (592 jobs, **≈ 50 core-hours** instead of 166, not launched). The file contains:
  - the L route with σ_L = 0.0075 on the tori (2n)²×(n/2) and (2n)³, OSA6 grid (step 0.125 up to 2.75 / 3.75), chains 71–74 so as not to collide with existing data: 41.6 core-hours;
  - OSA6's 176 direct jobs for **n = 4 only** (8.4 core-hours), as a cross-check of e and for ℓ_m = 8, where the L route cannot decide.
- The n = 6 direct run (158 core-hours) is not needed to decide e < 0.05 at ℓ_m = 9.
- My σ ≤ 0.005 threshold of §5 concerned the near-threshold regime (t ∈ [1; 1.3], e ≈ 0.04–0.09). It does not apply to OSA6's points, where the expected e ≪ 0.05.
- Checks to do once the runs finish: halve the nodes (quadrature); re-merge blocks (autocorrelation); merge the new data with `coverage-map/data/out_flux` only after checking agreement within errors.
- The executable and the line format are those of `osare-astra-6/jobs.txt`. To launch it, only the JOBFILE in `chain_osa6.sh` needs replacing (coordinator's decision). Reproduction: `.venv/bin/python review-continuum-dic14/plan_v2.py` → [`plan_v2.txt`](plan_v2.txt), then append the `osa6_4_*` lines of `osare-astra-6/jobs.txt`.
