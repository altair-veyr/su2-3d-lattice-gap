# sign-of-L — Perché L cala da n = 4 a n = 6, che cosa si può dimostrare, e la previsione per n = 8

14 dicembre 2026 · Agente Claude (Fable 5.2) · **Non rivisto.** Etichette: **[D]** dimostrato (qui o nella fonte citata), **[cert]** certificato con ipotesi (nessuno in questo filone), **[N]** numerico (Monte Carlo o virgola mobile), **[C]** congettura / aperto, **[S]** stima o scenario non dimostrato. Nessun commit, nessun file fuori da questa cartella, nessun uso della workstation. Calcoli locali: 3 catene MC da 1 thread (circa 14 min), il resto pochi secondi.

**La previsione per n = 8 (§4) è stata scritta alle 15:45 del 14 dicembre, prima dell'arrivo dei dati n = 8** (`prediction_n8.json`).

## 0. Esito in breve

1. **Meccanismo [N+S].** L non è un «difetto» di twist: è una **somma termica**. Con N_t = n/2 passi di trasferimento sulla fetta (2n)², L = log(1 + a_{N_t}) − ¼ log(1 + a_{4N_t}), a_s = Σ_{i≠0}(λ_i/λ₀)^s [D]. A t = 1,5–2,1 la temperatura è T/T_c ≈ 0,6–0,9 e L è la somma di due pezzi di segno opposto sotto raffinamento:
   - un **gas di glueball**, estensivo nell'area della fetta, che **cala** raffinando: a N_t = 2 la banda è quasi piatta e contano circa tutti i 64 stati di placchetta della fetta, mentre nel continuo ne contano circa 16–20. È l'artefatto cinematico O(1/N_t²) noto dalla termodinamica reticolare (la pressione reticolare a pochi passi temporali eccede quella del continuo);
   - gli **stati di flusso elettrico** (torelon e sue eccitazioni), non estensivi, che **crescono** raffinando: è lo spostamento di scala O(a) di `uv-perturbative/` (β → β − κ₁).

   Da n = 4 a n = 6 vince il primo. Un modello senza parametri liberi, con le masse già misurate in `coverage-map/`, riproduce L(4; β) e L(6; β) entro il 10–25 % su un fattore 10 (§2.2). Una prova MC nuova conferma la presenza di entrambi i pezzi (§2.3).
2. **Non è specifico del non abeliano [D+N].** Il calo c'è, monotono, nel **gaussiano massivo** (fattore 4,8 da n = 4 al continuo) e nella parte di fotone del **Villain U(1) 3D** (da n = 4 in poi), dove non c'è rinormalizzazione dell'accoppiamento. Non c'è in **SU(2) 2D** esatto, che non ha modi propaganti: lì L cresce. In SU(2) 3D i due effetti convivono; quello non abeliano è la **crescita**, non il calo.
3. **Il calo non è strutturale [S].** Nel modello L(n; t) ha un minimo attorno a n ≈ 6–12 e poi **cresce** verso il limite continuo, che sta sopra L(6): L_∞ ≈ 0,19–0,33 a t = 1,62 e 0,031–0,036 a t = 2,10. Il difetto e segue la strada B già da n ≥ 6 (cresce di un fattore circa 10 fino al continuo) ma resta ≤ 5,1·10⁻³ ≪ 0,05 su tutti i raggi.
4. **Verso una prova [D, parziale; esito negativo per l'enunciato richiesto].** Un enunciato «L(2n; 2β) ≤ L(n; β) + o(1)» **non va cercato**: è atteso falso per n grande [S] ed è falso in 2D [D+N]. Sono dimostrati qui: la forma spettrale e il fattore perso da U(L) (§3.1); la monotonia modo per modo nel gaussiano (§3.2); l'indipendenza logica fra calo raffinando e (B_K) (§3.3); la limitazione unilaterale che dà la sola convessità, **K_conv = 2√(c₂N³D/3)**, che cresce come N^{3/2} ed è ottimale in quella classe (§3.4). Il punto dove ci si ferma è lo stesso di `monotonicity-M/` §3.1.
5. **Previsione per n = 8 [S].** L **non continua a calare** ai t bassi: L(8) − L(6) ≈ +0,02…+0,04 per t ≤ 1,8, circa 0 per t ≈ 1,93–1,95, −0,003 a t = 2,10. L'estrapolazione cieca in 1/n darebbe invece −0,010…−0,016 ovunque. Tabella al §4.

## 1. Il fatto e le definizioni

- Tori (2n)² × n/2 e (2n)³, stessa β. L = log Z(n/2) − ¼ log Z(2n). e = 2 log Z(n) − log Z(2n) sulla stessa fetta. Raggio t = n/β; in unità fisiche il lato è 8t/g² e il tempo corto è 2t/g² (g² = 4/β).
- Dati del piano v2 ricalcolati con `l_curves.py`, che importa `seed-v2-analysis/analyze.py` → `out_l_curves.txt` [N]:

| t | L(4) | L(6) | L(6) − L(4) | z |
|---|---|---|---|---|
| 1,6202 | 0,1410 ± 0,0070 | 0,1084 ± 0,0078 | −0,0327 | −3,1 |
| 1,7868 | 0,0851 ± 0,0066 | 0,0572 ± 0,0075 | −0,0279 | −2,8 |
| 1,9482 | 0,0584 ± 0,0062 | 0,0364 ± 0,0071 | −0,0220 | −2,3 |
| 2,1047 | 0,0417 ± 0,0060 | 0,0217 ± 0,0068 | −0,0201 | −2,2 |

- Avvertenza [N]: L(4) porta uno scarto accumulato a β ≤ 1 di +0,0087 ± 0,0041, dove il forte accoppiamento dà 7·10⁻⁴. Circa un terzo della differenza L(6) − L(4) ai t alti è quindi rumore della coda. Il segno resta negativo.
- Integranda g = ∂_β L = 6n³(P_corto − P_cubo) [D]. Nodi con g < 0: 2/22 (n = 4) e 8/30 (n = 6), tutti a β ≤ 2 dove g è compatibile con zero; il più negativo è −1,27σ. **A n fisso L cresce con β in tutti i nodi significativi** [N].

## 2. Meccanismo

### 2.1 L è una somma di Boltzmann [D]
Con T simmetrica semidefinita positiva sulla fetta e r_i = λ_i/λ₀: L = log(1 + a_{n/2}) − ¼ log(1 + a_{2n}), e = 2 log(1 + a_n) − log(1 + a_{2n}). L'energia del vuoto si cancella esattamente perché la fetta è la stessa. Dunque L ≈ a_{n/2} = Σ_i e^{−N_t aE_i}: la funzione di partizione termica degli stati eccitati a temperatura T = g²/(2t), in una scatola di lato 8t/g². Con T_c ≈ 0,375 g² [S, valore di letteratura citato a memoria] i raggi del piano stanno a T/T_c ≈ 0,63–0,89. Il difetto e è la stessa somma a temperatura **dimezzata**: per questo e ≪ L.

### 2.2 Modello a gas diluito, senza parametri liberi [S, validato su N]
`gas_model.py` → `out_gas_model.txt`.
- **Gas:** Σ_specie Σ_k −log(1 − e^{−N_t ω(k)}) sui (2n)² momenti della fetta, con cosh ω = cosh M + (2 − cos k_x − cos k_y). M(β) = massa 0⁺⁺ **misurata** (`coverage-map/out4_flux_energies_n4.txt`, `_n6.txt`) per β ≤ 3,7; (6,333/β)(1 + 0,9/β) sopra. Specie 0⁺⁺, 0⁺⁺* (1,45 M), 2⁺⁺ doppio (1,65 M): rapporti di Teper citati a memoria.
- **Flusso:** torre di Nambu–Goto del torelon di lunghezza 2n, con β a√σ = 1,341(1 + 0,88/β) ricavato dai torelon misurati a ℓ = 12.

| | β | L misurato | modello | di cui flusso |
|---|---|---|---|---|
| n = 4 | 2,000 | 0,052 ± 0,006 | 0,042 | 0,00001 |
| n = 4 | 2,375 | 0,115 ± 0,007 | 0,102 | 0,002 |
| n = 4 | 2,750 | 0,271 ± 0,008 | 0,217 | 0,048 |
| n = 6 | 3,000 | 0,031 ± 0,007 | 0,024 | 0,0003 |
| n = 6 | 3,500 | 0,073 ± 0,008 | 0,066 | 0,011 |
| n = 6 | 3,750 | 0,119 ± 0,008 | 0,143 | 0,038 |

- A n = 4 il conto più semplice già basta: 64·e^{−2M} con M misurata dà 0,060 / 0,087 / 0,122 / 0,188 a β = 2,07 / 2,23 / 2,42 / 2,66, contro L = 0,061 / 0,084 / 0,127 / 0,217 [N].
- Una dispersione relativistica ω² = M² + k̂² con le stesse masse dà **la metà** del valore misurato sia a n = 4 sia a n = 6: è esclusa a questi β. La banda piatta è esclusa a n = 6 (×2,4).
- **Perché il gas cala.** Numero efficace di stati N_eff = Σ_k e^{−N_t(ω_k − ω₀)} nel gaussiano a massa fisica fissa (t = 1,62): 32 (n = 4), 32 (6), 26 (8), 20 (12), 18 (16), 15,6 (continuo). Nel SU(2) vero a n = 4 la banda è più piatta (fino a 64).
- **Perché il flusso cresce.** aE_torelon cala più in fretta di 1/β (fattore 1 + 0,88/β), quindi N_t·aE cala raffinando. È il meccanismo di `uv-perturbative/`, che infatti descrive bene δ_G2, grandezza di puro twist.

### 2.3 Prova MC di estensività [N, nuova]
Se L fosse solo gas, P_corto − P_cubo non dipenderebbe dall'area della fetta. `mc/run_mc.sh` (copia compilata di `flux-box/hb3d_aniso.c`, 1 catena per punto) e `mc_extensivity.py` → `out_mc_extensivity.txt`:

| β, N_t | ΔP fetta v2 | ΔP fetta 4× | rapporto | modello (flusso NG / solo fondamentale) |
|---|---|---|---|---|
| 2,50, 2 | 8,80(43)·10⁻⁴ | 6,88(34)·10⁻⁴ | 0,78 ± 0,05 | 0,73 / 0,85 |
| 2,75, 2 | 1,74(7)·10⁻³ | 9,69(54)·10⁻⁴ | 0,56 ± 0,04 | 0,40 / 0,60 |
| 3,75, 3 | 2,02(14)·10⁻⁴ | 1,04(14)·10⁻⁴ | 0,51 ± 0,08 | 0,53 / 0,74 |

Lettura: una parte estensiva (gas) c'è e domina a t ≳ 1,6; la parte non estensiva (flusso, volume finito) vale il 20–50 % **della derivata** ai t più bassi, e cresce in fretta con β. Il modello la colloca fra le sue due varianti. Limiti: una catena per punto; il «cubo» di riferimento è 8³ o 12³, non il volume infinito.

### 2.4 Confronto con i modelli risolubili [D+N]
`toys.py` → `out_toys.txt`.
- **Gaussiano massivo 3D**, am = 6,333 t/n: L = 0,447 / 0,307 / 0,211 / 0,135 / 0,114 per n = 4 / 6 / 8 / 12 / 16, continuo 0,0925 (t = 1,62). **Cala sempre.** Anche e cala. L'identità spettrale è controllata contro il log-det diretto a 12 cifre.
- **Villain U(1) 3D.** Parte di fotone (senza massa): L_SB = 3,275 / 2,750 / 2,415 / 2,169 / 2,098 per n = 4 / 6 / 8 / 12 / 16, continuo 2,020: **cala da n = 4 in poi** (n = 2, cioè N_t = 1, fa eccezione). I settori di flusso dipendono solo da t [D]: Θ(t) = log ϑ(π²/4t) + 2 log ϑ(4π²/t) − ¾ log ϑ(π²/t). Non verificati qui: la normalizzazione dei modi zero e i monopoli [S].
- **SU(2) 2D esatto (Bessel)**, β = n²/τ: L₂ = 0,183 / 0,199 / 0,206 / 0,212 / 0,2155 per n = 2 / 3 / 4 / 6 / 16, continuo 0,2161 (τ = 1). **Cresce sempre.** Non ci sono modi propaganti: resta solo lo spostamento dell'accoppiamento.

**Risposta alla domanda chiave.** Il calo è atteso anche nel gaussiano e in U(1): è cinematico, O(1/N_t²), e non dipende dall'interazione. Lo spostamento di scala O(a), che fa crescere, è la parte dovuta all'interazione. In SU(2) 3D il primo vince a N_t = 2 → 3, il secondo vince asintoticamente perché 1/n batte 1/n² [S].

### 2.5 L contro e
- e ≤ 2a_n ≤ 2a_{n/2}² [D, OSA6]. Per un gas con K stati uguali, a_{n/2} = Kρ e a_n = Kρ²: e ≈ 2a_{n/2}²/K. **U(L) perde un fattore K ≈ N_eff ≈ 16–60** [D per l'esempio, S per SU(2)].
- Nel modello e(n; t) ≈ 10⁻⁵–10⁻³, con minimo a n ≈ 6–8 e poi crescita: a t = 1,62, e = 1,4·10⁻⁴ (n = 6) → 1,7·10⁻³ (continuo). Il segno della strada B per e è confermato [S], ma con margine ×10–×1000 rispetto a 0,05.
- Per L invece il limite continuo del modello è 0,19–0,33 (t = 1,62), 0,10–0,15 (1,79), 0,055–0,069 (1,95), 0,031–0,036 (2,10); i due estremi sono flusso «solo fondamentale» e torre NG completa. **La via L (soglia h\* = 0,1475) regge nel continuo solo per t ≳ 1,8** [S]. La torre NG sovrastima vicino a T_c.

## 3. Verso una prova

### 3.1 Forma spettrale [D]
log(1 + a) − ¼ log(1 + a⁴) ≤ L ≤ log(1 + a), con a = a_{n/2}; segue da a_{2n} ≤ a⁴ (monotonia delle norme, `trace_pow_mono` in `SeedSpectral.lean`). Scomposizione per settori di centro [D, identità standard dei twist, `bh-foundation/` §3.1]: 1 + a = (1 + a⁰)(1 + w), con (1 + w)⁻¹ = (1 + r₁₀ + r₀₁ + r₁₁)/4 e r_k = Z^{(k)}/Z i rapporti con twist nei piani (tempo, spazio). **Il pezzo di flusso log(1 + w) è misurabile da solo** con tre rapporti di twist sul toro (2n)² × n/2. Le disuguaglianze fra settori controllano solo w, non il gas a⁰, che a t ≳ 1,6 è la parte maggiore di L.

### 3.2 Gaussiano: monotonia modo per modo [D], totale [N]
Per il modo j ∈ ℤ², |j_i| ≤ n: N_t ω_j(n) = n·arcsinh(y_n/2n), con y_n² = μ² + Σ_i (2n sin(πj_i/2n))². sin(x)/x decresce su (0, π), quindi y_n cresce con n; arcsinh(u)/u decresce, quindi n·arcsinh(y/2n) cresce con n e con y. **Ogni peso di Boltzmann cala raffinando.** Il raffinamento però aggiunge modi: la monotonia del totale è solo numerica (§2.4).

### 3.3 Calo raffinando e (B_K) sono enunciati diversi [D]
Si scriva X(n; β) = Ξ(n, t). Il calo raffinando è ∂_nΞ|_t ≤ 0. (B_K) è −β∂_βδ(N³; β) ≤ 3K a **N fisso**, cioè t·∂_tΞ|_N ≤ 3K. Nessuno dei due implica l'altro.
- Un calo strutturale darebbe l'ipotesi 1 di CP′ (seme a tutti i nodi, da un numero finito di nodi). **Non darebbe (B_K).**
- (B_K) con K = 0 dice che, a reticolo fisso, δ non cala aumentando β. Nel quadro spettrale equivale a: i livelli aE_i(β) calano con β. Sostegno [N]: g ≥ 0 nei nodi significativi (§1); tutte le energie misurate in `coverage-map/out4_flux_energies_*.txt` calano con β a reticolo fisso. Dimostrazione: aperta [C]; è (M_δ) di `monotonicity-M/`.

### 3.4 Che cosa dà la sola convessità [D]
Ipotesi: F_N e P convesse in β; 0 ≤ δ = F_N − N³P ≤ D su [β − h, β + h]. Allora, da F_N′(β) ≥ [F_N(β) − F_N(β − h)]/h e P(β) − P(β − h) ≥ h·P′₊(β − h):

> e_N(β) − e_∞(β) ≤ [e_∞(β − h) − e_∞(β)] + D/(3N³h).

Se |e_∞′| ≤ c₂/β² sulla finestra (c₂ ≈ 1 a debole accoppiamento [S]), il valore ottimo di h dà β·N³·(e_N − e_∞) ≤ **K_conv = 2√(c₂N³D/3)**. Con D = 1/560: K_conv = 3,1 (N = 16), 8,8 (N = 32); 3K_conv/N = 0,59 e 0,83, contro un margine disponibile 1/160 − 1/560 = 0,0045. **Mancano un fattore > 100 e la potenza N^{3/2}.** La stima è ottimale nella classe: F_N = N³P + (D/2)(1 − cos(2πβ/h)) è convessa appena N³P″ ≥ 2π²D/h².

### 3.5 Dove ci si ferma, e che cosa servirebbe
- Positività per riflessione, scacchiera e monotonia delle norme confrontano tori **alla stessa β**. Nessuno collega (n, β) a (2n, 2β).
- La convessità collega β diversi ma solo con errori di ordine N^{3/2} (§3.4): L, e, δ sono O(1) dopo la cancellazione esatta di un volume ~βn³.
- Il segno dipende dalla dinamica: gaussiano (cala) e SU(2) 2D (cresce) soddisfano entrambi tutti gli strumenti della lista. È lo stesso tipo di no-go di `monotonicity-M/` §3.1, senza bisogno di Ising.
- Che cosa supera l'ostacolo: (i) una stima UV **bilaterale** con velocità lungo il raggio, del tipo della Prop. C-361-13(b) di Sussman–Alpöge (`sa-3d/src/YM3_II.tex`, r. 26743), che dà «Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K» per il numero del cubo, condizionale e con soglie astronomiche (r. 27110: «36864 e^{16}»); (ii) una prova di (M_δ), che richiede un fatto falso in Ising a bassa temperatura.
- Conseguenza pratica [S]: poiché e cresce verso e_∞ ≈ 10⁻³, per il seme a tutti i nodi basta una stima **rozza** della deriva (un fattore 10 su e). Per L serve invece una stima fine, e solo per t ≳ 1,8.

## 4. Previsione [S] per n = 8 (scritta prima dei dati)

Stessi 8 raggi di `seed-n8/plan_n8.txt`. «Centrale» = media fra il modello e il valore L(6) misurato moltiplicato per il rapporto del modello. «Intervallo» = inviluppo delle varianti (massa, tensione, dispersione, flusso). σ attesa della misura: 0,0075.

| t | β₈ | L(4) | L(6) | **L(8) previsto** | intervallo | estrapolazione cieca 1/n | di cui flusso |
|---|---|---|---|---|---|---|---|
| 1,5046 | 5,317 | 0,217 | fuori griglia | **0,30** | 0,15–0,36 | — | 0,16 |
| 1,6202 | 4,938 | 0,141 | 0,109 | **0,146** | 0,100–0,184 | 0,093 | 0,058 |
| 1,6518 | 4,843 | 0,127 | 0,095 | **0,129** | 0,089–0,154 | 0,078 | 0,043 |
| 1,7868 | 4,477 | 0,085 | 0,057 | **0,077** | 0,039–0,103 | 0,043 | 0,012 |
| 1,7936 | 4,460 | 0,084 | 0,056 | **0,074** | 0,037–0,101 | 0,042 | 0,011 |
| 1,9306 | 4,144 | 0,061 | 0,038 | **0,041** | 0,018–0,055 | 0,027 | 0,003 |
| 1,9482 | 4,106 | 0,058 | 0,036 | **0,038** | 0,016–0,050 | 0,025 | 0,002 |
| 2,1047 | 3,801 | 0,042 | 0,022 | **0,019** | 0,008–0,022 | 0,012 | 0,0003 |

- **Risposta: no, non ci si aspetta che L continui a calare.** Per t ≤ 1,8: L(8) − L(6) = +0,02…+0,04, cioè 2–3σ sopra L(6) e 3–5σ sopra l'estrapolazione cieca. Per t ≥ 1,93: L(8) ≈ L(6) entro ±0,01.
- Conseguenza per i verdetti n = 8: via L sotto 0,05 attesa per t ≥ 1,79; solo «< 0,0758» o indecisa a t = 1,62 e 1,65; indecisa a t = 1,50.
- **Che cosa falsifica il modello:** L(8) ≤ L(6) − 0,015 su tutti i raggi con t ≤ 1,8 (cioè l'estrapolazione cieca). In quel caso la dispersione a N_t = 4 è già relativistica e il flusso è sovrastimato.
- Il lato basso dell'intervallo viene dalla dispersione relativistica, esclusa a n = 4 e 6 ma possibile a aM ≈ 1,5. Il lato alto dalla tensione di Teper (0,686). A t = 1,50 la torre NG è vicina alla sua temperatura di Hagedorn: valore poco affidabile.

## 5. Riproduzione e limiti

```bash
cd mass_gap_YM   # 1 thread ciascuno
.venv/bin/python sign-of-L/l_curves.py   > sign-of-L/out_l_curves.txt     # legge seed-v2-analysis/data_final
.venv/bin/python sign-of-L/gas_model.py  > sign-of-L/out_gas_model.txt    # scrive anche prediction_n8.json
.venv/bin/python sign-of-L/toys.py       > sign-of-L/out_toys.txt
gcc -O3 -march=native -o sign-of-L/mc/hb3d_aniso flux-box/hb3d_aniso.c -lm
(cd sign-of-L/mc && bash run_mc.sh)      # 3 processi, circa 14 min
.venv/bin/python sign-of-L/mc_extensivity.py > sign-of-L/out_mc_extensivity.txt
```

**Non verificato.**
- Il modello a gas è [S]: gas ideale, dispersione del bosone libero, torre NG a lunghezze corte, stati a due particelle e interazioni ignorati.
- Le masse sono lette da `coverage-map/` (plateau corti, alcuni marcati «unverified»), non rimisurate. I rapporti di Teper e T_c sono citati a memoria.
- La calibrazione β a√σ = 1,341(1 + 0,88/β) è mia, da tre punti.
- Nel modello il raccordo fra tabella delle masse e legge di scala a β = 3,7 produce un gradino fra n = 6 e n = 8: il minimo in n non è localizzato meglio di «n ≈ 6–12».
- La prova di estensività ha una catena per punto.
- Nessun referee.

---

## English version

# sign-of-L — Why L drops from n = 4 to n = 6, what can be proved, and the prediction for n = 8

14 Dec 2026 · Agent Claude (Fable 5.2) · **Not reviewed.** Labels: **[D]** proved (here or in the cited source), **[cert]** certified with hypotheses (none in this thread), **[N]** numerical (Monte Carlo or floating point), **[C]** conjecture / open, **[S]** estimate or unproved scenario. No commits, no files outside this folder, no use of the workstation. Local computations: 3 single-thread MC chains (about 14 min), the rest a few seconds.

**The n = 8 prediction (§4) was written at 15:45 on 14 December, before the n = 8 data arrived** (`prediction_n8.json`).

## 0. In brief

1. **Mechanism [N+S].** L is not a twist "defect": it is a **thermal sum**. With N_t = n/2 transfer steps on the slice (2n)², L = log(1 + a_{N_t}) − ¼ log(1 + a_{4N_t}), a_s = Σ_{i≠0}(λ_i/λ₀)^s [D]. At t = 1.5–2.1 the temperature is T/T_c ≈ 0.6–0.9 and L is the sum of two pieces with opposite signs under refinement:
   - a **glueball gas**, extensive in the slice area, which **drops** under refinement: at N_t = 2 the band is almost flat and roughly all 64 plaquette states of the slice count, while in the continuum about 16–20 count. This is the kinematic O(1/N_t²) artefact known from lattice thermodynamics (the lattice pressure at few time steps exceeds the continuum one);
   - the **electric-flux states** (torelon and its excitations), non-extensive, which **grow** under refinement: this is the O(a) scale shift of `uv-perturbative/` (β → β − κ₁).

   From n = 4 to n = 6 the first wins. A model with no free parameters, using the masses already measured in `coverage-map/`, reproduces L(4; β) and L(6; β) to 10–25 % over a factor of 10 (§2.2). A new MC test confirms that both pieces are present (§2.3).
2. **It is not specific to the non-abelian case [D+N].** The drop is there, monotone, in the **massive Gaussian** (factor 4.8 from n = 4 to the continuum) and in the photon part of **3D Villain U(1)** (from n = 4 on), where there is no coupling renormalization. It is absent in exact **2D SU(2)**, which has no propagating modes: there L grows. In 3D SU(2) the two effects coexist; the non-abelian one is the **growth**, not the drop.
3. **The drop is not structural [S].** In the model L(n; t) has a minimum around n ≈ 6–12 and then **grows** towards the continuum limit, which lies above L(6): L_∞ ≈ 0.19–0.33 at t = 1.62 and 0.031–0.036 at t = 2.10. The defect e follows road B already from n ≥ 6 (it grows by a factor of about 10 up to the continuum) but stays ≤ 5.1·10⁻³ ≪ 0.05 on all rays.
4. **Towards a proof [D, partial; negative outcome for the requested statement].** A statement "L(2n; 2β) ≤ L(n; β) + o(1)" **should not be sought**: it is expected to be false at large n [S] and it is false in 2D [D+N]. Proved here: the spectral form and the factor lost by U(L) (§3.1); mode-by-mode monotonicity in the Gaussian (§3.2); the logical independence of the refinement drop and (B_K) (§3.3); the one-sided bound given by convexity alone, **K_conv = 2√(c₂N³D/3)**, which grows like N^{3/2} and is optimal in that class (§3.4). The stopping point is the same as in `monotonicity-M/` §3.1.
5. **Prediction for n = 8 [S].** L **does not keep dropping** at low t: L(8) − L(6) ≈ +0.02…+0.04 for t ≤ 1.8, about 0 for t ≈ 1.93–1.95, −0.003 at t = 2.10. Blind extrapolation in 1/n would instead give −0.010…−0.016 everywhere. Table in §4.

## 1. The fact and the definitions

- Tori (2n)² × n/2 and (2n)³, same β. L = log Z(n/2) − ¼ log Z(2n). e = 2 log Z(n) − log Z(2n) on the same slice. Ray t = n/β; in physical units the side is 8t/g² and the short time is 2t/g² (g² = 4/β).
- Plan v2 data recomputed with `l_curves.py`, which imports `seed-v2-analysis/analyze.py` → `out_l_curves.txt` [N]:

| t | L(4) | L(6) | L(6) − L(4) | z |
|---|---|---|---|---|
| 1.6202 | 0.1410 ± 0.0070 | 0.1084 ± 0.0078 | −0.0327 | −3.1 |
| 1.7868 | 0.0851 ± 0.0066 | 0.0572 ± 0.0075 | −0.0279 | −2.8 |
| 1.9482 | 0.0584 ± 0.0062 | 0.0364 ± 0.0071 | −0.0220 | −2.3 |
| 2.1047 | 0.0417 ± 0.0060 | 0.0217 ± 0.0068 | −0.0201 | −2.2 |

- Caveat [N]: L(4) carries an offset accumulated at β ≤ 1 of +0.0087 ± 0.0041, where strong coupling gives 7·10⁻⁴. About one third of the difference L(6) − L(4) at high t is therefore tail noise. The sign stays negative.
- Integrand g = ∂_β L = 6n³(P_short − P_cube) [D]. Nodes with g < 0: 2/22 (n = 4) and 8/30 (n = 6), all at β ≤ 2 where g is compatible with zero; the most negative is −1.27σ. **At fixed n, L grows with β at all significant nodes** [N].

## 2. Mechanism

### 2.1 L is a Boltzmann sum [D]
With T symmetric positive semidefinite on the slice and r_i = λ_i/λ₀: L = log(1 + a_{n/2}) − ¼ log(1 + a_{2n}), e = 2 log(1 + a_n) − log(1 + a_{2n}). The vacuum energy cancels exactly because the slice is the same. Hence L ≈ a_{n/2} = Σ_i e^{−N_t aE_i}: the thermal partition function of the excited states at temperature T = g²/(2t), in a box of side 8t/g². With T_c ≈ 0.375 g² [S, literature value quoted from memory] the plan's rays sit at T/T_c ≈ 0.63–0.89. The defect e is the same sum at **half** the temperature: this is why e ≪ L.

### 2.2 Dilute-gas model, no free parameters [S, validated on N]
`gas_model.py` → `out_gas_model.txt`.
- **Gas:** Σ_species Σ_k −log(1 − e^{−N_t ω(k)}) over the (2n)² momenta of the slice, with cosh ω = cosh M + (2 − cos k_x − cos k_y). M(β) = **measured** 0⁺⁺ mass (`coverage-map/out4_flux_energies_n4.txt`, `_n6.txt`) for β ≤ 3.7; (6.333/β)(1 + 0.9/β) above. Species 0⁺⁺, 0⁺⁺* (1.45 M), double 2⁺⁺ (1.65 M): Teper's ratios quoted from memory.
- **Flux:** Nambu–Goto tower of the torelon of length 2n, with β a√σ = 1.341(1 + 0.88/β) obtained from the torelons measured at ℓ = 12.

| | β | measured L | model | of which flux |
|---|---|---|---|---|
| n = 4 | 2.000 | 0.052 ± 0.006 | 0.042 | 0.00001 |
| n = 4 | 2.375 | 0.115 ± 0.007 | 0.102 | 0.002 |
| n = 4 | 2.750 | 0.271 ± 0.008 | 0.217 | 0.048 |
| n = 6 | 3.000 | 0.031 ± 0.007 | 0.024 | 0.0003 |
| n = 6 | 3.500 | 0.073 ± 0.008 | 0.066 | 0.011 |
| n = 6 | 3.750 | 0.119 ± 0.008 | 0.143 | 0.038 |

- At n = 4 the simplest count already suffices: 64·e^{−2M} with the measured M gives 0.060 / 0.087 / 0.122 / 0.188 at β = 2.07 / 2.23 / 2.42 / 2.66, against L = 0.061 / 0.084 / 0.127 / 0.217 [N].
- A relativistic dispersion ω² = M² + k̂² with the same masses gives **half** the measured value at both n = 4 and n = 6: it is excluded at these β. The flat band is excluded at n = 6 (×2.4).
- **Why the gas drops.** Effective number of states N_eff = Σ_k e^{−N_t(ω_k − ω₀)} in the Gaussian at fixed physical mass (t = 1.62): 32 (n = 4), 32 (6), 26 (8), 20 (12), 18 (16), 15.6 (continuum). In true SU(2) at n = 4 the band is flatter (up to 64).
- **Why the flux grows.** aE_torelon falls faster than 1/β (factor 1 + 0.88/β), so N_t·aE falls under refinement. This is the mechanism of `uv-perturbative/`, which indeed describes δ_G2, a pure twist quantity, well.

### 2.3 MC extensivity test [N, new]
If L were gas only, P_short − P_cube would not depend on the slice area. `mc/run_mc.sh` (compiled copy of `flux-box/hb3d_aniso.c`, 1 chain per point) and `mc_extensivity.py` → `out_mc_extensivity.txt`:

| β, N_t | ΔP v2 slice | ΔP 4× slice | ratio | model (NG flux / ground state only) |
|---|---|---|---|---|
| 2.50, 2 | 8.80(43)·10⁻⁴ | 6.88(34)·10⁻⁴ | 0.78 ± 0.05 | 0.73 / 0.85 |
| 2.75, 2 | 1.74(7)·10⁻³ | 9.69(54)·10⁻⁴ | 0.56 ± 0.04 | 0.40 / 0.60 |
| 3.75, 3 | 2.02(14)·10⁻⁴ | 1.04(14)·10⁻⁴ | 0.51 ± 0.08 | 0.53 / 0.74 |

Reading: an extensive part (gas) is there and dominates at t ≳ 1.6; the non-extensive part (flux, finite volume) is 20–50 % **of the derivative** at the lowest t, and grows fast with β. The model places it between its two variants. Limits: one chain per point; the reference "cube" is 8³ or 12³, not infinite volume.

### 2.4 Comparison with solvable models [D+N]
`toys.py` → `out_toys.txt`.
- **Massive 3D Gaussian**, am = 6.333 t/n: L = 0.447 / 0.307 / 0.211 / 0.135 / 0.114 for n = 4 / 6 / 8 / 12 / 16, continuum 0.0925 (t = 1.62). **It always drops.** So does e. The spectral identity is checked against the direct log-det to 12 digits.
- **3D Villain U(1).** Photon part (massless): L_SB = 3.275 / 2.750 / 2.415 / 2.169 / 2.098 for n = 4 / 6 / 8 / 12 / 16, continuum 2.020: **it drops from n = 4 on** (n = 2, i.e. N_t = 1, is an exception). The flux sectors depend only on t [D]: Θ(t) = log ϑ(π²/4t) + 2 log ϑ(4π²/t) − ¾ log ϑ(π²/t). Not checked here: the zero-mode normalization and the monopoles [S].
- **Exact 2D SU(2) (Bessel)**, β = n²/τ: L₂ = 0.183 / 0.199 / 0.206 / 0.212 / 0.2155 for n = 2 / 3 / 4 / 6 / 16, continuum 0.2161 (τ = 1). **It always grows.** There are no propagating modes: only the coupling shift remains.

**Answer to the key question.** The drop is expected in the Gaussian and in U(1) too: it is kinematic, O(1/N_t²), and does not depend on the interaction. The O(a) scale shift, which causes growth, is the part due to the interaction. In 3D SU(2) the first wins at N_t = 2 → 3, the second wins asymptotically because 1/n beats 1/n² [S].

### 2.5 L versus e
- e ≤ 2a_n ≤ 2a_{n/2}² [D, OSA6]. For a gas of K equal states, a_{n/2} = Kρ and a_n = Kρ²: e ≈ 2a_{n/2}²/K. **U(L) loses a factor K ≈ N_eff ≈ 16–60** [D for the example, S for SU(2)].
- In the model e(n; t) ≈ 10⁻⁵–10⁻³, with a minimum at n ≈ 6–8 and then growth: at t = 1.62, e = 1.4·10⁻⁴ (n = 6) → 1.7·10⁻³ (continuum). The sign of road B for e is confirmed [S], but with a margin ×10–×1000 below 0.05.
- For L, instead, the model's continuum limit is 0.19–0.33 (t = 1.62), 0.10–0.15 (1.79), 0.055–0.069 (1.95), 0.031–0.036 (2.10); the two ends are "ground state only" flux and the full NG tower. **The L route (threshold h\* = 0.1475) holds in the continuum only for t ≳ 1.8** [S]. The NG tower overestimates near T_c.

## 3. Towards a proof

### 3.1 Spectral form [D]
log(1 + a) − ¼ log(1 + a⁴) ≤ L ≤ log(1 + a), with a = a_{n/2}; this follows from a_{2n} ≤ a⁴ (norm monotonicity, `trace_pow_mono` in `SeedSpectral.lean`). Decomposition by centre sectors [D, standard twist identity, `bh-foundation/` §3.1]: 1 + a = (1 + a⁰)(1 + w), with (1 + w)⁻¹ = (1 + r₁₀ + r₀₁ + r₁₁)/4 and r_k = Z^{(k)}/Z the ratios with twist in the (time, space) planes. **The flux piece log(1 + w) can be measured on its own** with three twist ratios on the torus (2n)² × n/2. Inequalities between sectors control only w, not the gas a⁰, which at t ≳ 1.6 is the larger part of L.

### 3.2 Gaussian: mode-by-mode monotonicity [D], total [N]
For the mode j ∈ ℤ², |j_i| ≤ n: N_t ω_j(n) = n·arcsinh(y_n/2n), with y_n² = μ² + Σ_i (2n sin(πj_i/2n))². sin(x)/x decreases on (0, π), so y_n increases with n; arcsinh(u)/u decreases, so n·arcsinh(y/2n) increases with n and with y. **Every Boltzmann weight drops under refinement.** Refinement adds modes, however: monotonicity of the total is numerical only (§2.4).

### 3.3 The refinement drop and (B_K) are different statements [D]
Write X(n; β) = Ξ(n, t). The refinement drop is ∂_nΞ|_t ≤ 0. (B_K) is −β∂_βδ(N³; β) ≤ 3K at **fixed N**, i.e. t·∂_tΞ|_N ≤ 3K. Neither implies the other.
- A structural drop would give hypothesis 1 of CP′ (seed at all nodes, from finitely many nodes). **It would not give (B_K).**
- (B_K) with K = 0 says that, on a fixed lattice, δ does not decrease as β increases. In the spectral picture this is equivalent to: the levels aE_i(β) decrease with β. Support [N]: g ≥ 0 at the significant nodes (§1); all energies measured in `coverage-map/out4_flux_energies_*.txt` decrease with β on a fixed lattice. Proof: open [C]; it is (M_δ) of `monotonicity-M/`.

### 3.4 What convexity alone gives [D]
Hypotheses: F_N and P convex in β; 0 ≤ δ = F_N − N³P ≤ D on [β − h, β + h]. Then, from F_N′(β) ≥ [F_N(β) − F_N(β − h)]/h and P(β) − P(β − h) ≥ h·P′₊(β − h):

> e_N(β) − e_∞(β) ≤ [e_∞(β − h) − e_∞(β)] + D/(3N³h).

If |e_∞′| ≤ c₂/β² on the window (c₂ ≈ 1 at weak coupling [S]), the optimal h gives β·N³·(e_N − e_∞) ≤ **K_conv = 2√(c₂N³D/3)**. With D = 1/560: K_conv = 3.1 (N = 16), 8.8 (N = 32); 3K_conv/N = 0.59 and 0.83, against an available margin 1/160 − 1/560 = 0.0045. **A factor > 100 and the power N^{3/2} are missing.** The estimate is optimal in the class: F_N = N³P + (D/2)(1 − cos(2πβ/h)) is convex as soon as N³P″ ≥ 2π²D/h².

### 3.5 Where it stops, and what would be needed
- Reflection positivity, chessboard and norm monotonicity compare tori **at the same β**. None links (n, β) to (2n, 2β).
- Convexity links different β but only with errors of order N^{3/2} (§3.4): L, e, δ are O(1) after the exact cancellation of a volume ~βn³.
- The sign depends on the dynamics: the Gaussian (drops) and 2D SU(2) (grows) both satisfy every tool on the list. This is the same kind of no-go as `monotonicity-M/` §3.1, with no need for Ising.
- What overcomes the obstacle: (i) a **two-sided** UV estimate with a rate along the ray, of the kind of Prop. C-361-13(b) of Sussman–Alpöge (`sa-3d/src/YM3_II.tex`, l. 26743), which gives "Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K" for the cube number, conditional and with astronomical thresholds (l. 27110: "36864 e^{16}"); (ii) a proof of (M_δ), which needs a fact that is false in low-temperature Ising.
- Practical consequence [S]: since e grows towards e_∞ ≈ 10⁻³, a **coarse** estimate of the drift (a factor 10 on e) suffices for the seed at all nodes. For L a fine estimate is needed, and only for t ≳ 1.8.

## 4. Prediction [S] for n = 8 (written before the data)

Same 8 rays as `seed-n8/plan_n8.txt`. "Central" = mean of the model and of the measured L(6) multiplied by the model ratio. "Interval" = envelope of the variants (mass, tension, dispersion, flux). Expected σ of the measurement: 0.0075.

| t | β₈ | L(4) | L(6) | **predicted L(8)** | interval | blind 1/n extrapolation | of which flux |
|---|---|---|---|---|---|---|---|
| 1.5046 | 5.317 | 0.217 | off grid | **0.30** | 0.15–0.36 | — | 0.16 |
| 1.6202 | 4.938 | 0.141 | 0.109 | **0.146** | 0.100–0.184 | 0.093 | 0.058 |
| 1.6518 | 4.843 | 0.127 | 0.095 | **0.129** | 0.089–0.154 | 0.078 | 0.043 |
| 1.7868 | 4.477 | 0.085 | 0.057 | **0.077** | 0.039–0.103 | 0.043 | 0.012 |
| 1.7936 | 4.460 | 0.084 | 0.056 | **0.074** | 0.037–0.101 | 0.042 | 0.011 |
| 1.9306 | 4.144 | 0.061 | 0.038 | **0.041** | 0.018–0.055 | 0.027 | 0.003 |
| 1.9482 | 4.106 | 0.058 | 0.036 | **0.038** | 0.016–0.050 | 0.025 | 0.002 |
| 2.1047 | 3.801 | 0.042 | 0.022 | **0.019** | 0.008–0.022 | 0.012 | 0.0003 |

- **Answer: no, L is not expected to keep dropping.** For t ≤ 1.8: L(8) − L(6) = +0.02…+0.04, i.e. 2–3σ above L(6) and 3–5σ above the blind extrapolation. For t ≥ 1.93: L(8) ≈ L(6) within ±0.01.
- Consequence for the n = 8 verdicts: L route below 0.05 expected for t ≥ 1.79; only "< 0.0758" or undecided at t = 1.62 and 1.65; undecided at t = 1.50.
- **What falsifies the model:** L(8) ≤ L(6) − 0.015 on all rays with t ≤ 1.8 (i.e. the blind extrapolation). In that case the dispersion at N_t = 4 is already relativistic and the flux is overestimated.
- The low end of the interval comes from the relativistic dispersion, excluded at n = 4 and 6 but possible at aM ≈ 1.5. The high end from Teper's tension (0.686). At t = 1.50 the NG tower is close to its Hagedorn temperature: the value is unreliable.

## 5. Reproduction and limits

```bash
cd mass_gap_YM   # 1 thread each
.venv/bin/python sign-of-L/l_curves.py   > sign-of-L/out_l_curves.txt     # reads seed-v2-analysis/data_final
.venv/bin/python sign-of-L/gas_model.py  > sign-of-L/out_gas_model.txt    # also writes prediction_n8.json
.venv/bin/python sign-of-L/toys.py       > sign-of-L/out_toys.txt
gcc -O3 -march=native -o sign-of-L/mc/hb3d_aniso flux-box/hb3d_aniso.c -lm
(cd sign-of-L/mc && bash run_mc.sh)      # 3 processes, about 14 min
.venv/bin/python sign-of-L/mc_extensivity.py > sign-of-L/out_mc_extensivity.txt
```

**Not verified.**
- The gas model is [S]: ideal gas, free-boson dispersion, NG tower at short lengths, two-particle states and interactions ignored.
- The masses are read from `coverage-map/` (short plateaus, some flagged "unverified"), not re-measured. Teper's ratios and T_c are quoted from memory.
- The calibration β a√σ = 1.341(1 + 0.88/β) is mine, from three points.
- In the model, the join between the mass table and the scaling law at β = 3.7 produces a step between n = 6 and n = 8: the minimum in n is not located better than "n ≈ 6–12".
- The extensivity test has one chain per point.
- No referee.
