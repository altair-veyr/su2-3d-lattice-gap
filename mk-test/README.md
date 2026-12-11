# MK-TEST — Primo test di un passo di decimazione Migdal–Kadanoff alla Tomboulis (d = 3, b = 2, r = 3/4)
*English version below: [English version](#english-version)*

Agente: Claude Opus 5.5, 3 dic 2026, compito «primo test» di `tomboulis/README.md` §5. Scritto solo in `mk-test/`;
calcoli solo sul portatile (≤ 2 processi a un thread, `nice`), workstation non usato (dopo la ripresa il coordinatore lo ha offerto; l'uso esteso non è stato autorizzato dal sistema di permessi e non è servito), nessun commit, nessuna
installazione. Codice di `seed-reimpl/` usato **in sola lettura** (import di `lattice`, `spinnet`, `amplitudes`,
`su2exact`, `ivl`, `bessel`; copie parametrizzate in β di `twobytwo.py` e `fourbyfour.py`). `amplitudes.single` e
`product` sono usati solo per integrali **globali** sul toro periodico 2×2 completo (mai vertice per vertice, mai su
reticoli con bordo). Stato di review: **non rivisto**.

Etichette: **[D]** dimostrato (qui o nel progetto, con rimando); **[cert]** certificato con ipotesi (intervalli con
arrotondamento verso l'esterno, ipotesi in §8); **[N]** numerico (Monte Carlo, errore statistico a blocchi, 1σ);
**[stima]** stima di fattibilità in virgola mobile.

## 0. Esito

| β | u^W_{4³}(β) (fine) | u_{2³}(c^U(β)) (grosso) | Esito |
|---|---|---|---|
| 1,5 | ≤ 1,860260·10⁻⁵ [cert] | [0,002298078; 0,002298079] [cert] | **vale**, margine ≥ 0,002279476, rapporto ≥ 123 [cert] |
| 1,75 | ≤ 2,209626·10⁻⁴ [cert] | [0,006493628; 0,006493638] [cert] | **vale**, margine ≥ 0,006272666, rapporto ≥ 29 [cert] |
| **3** | 0,00961 ± 0,00053 [N] (lavoro precedente, `montecarlo-flux/`: 0,00955 [N]) | **[0,119541110; 0,121152580] [cert]**; MC 0,12040 ± 0,00062 [N] | **vale numericamente**, rapporto ≈ 12,4, margine ≈ 0,110 ≈ 200σ [N] |

- **β = 3 (il test richiesto): non decidibile in modo certificato con i mezzi attuali, ma il segno numerico è netto.**
  Il lato grosso è certificato a due lati; il lato fine no (§2): con il metodo della fetta la coda di Hölder vale
  già 4,8·10⁶ sul 2³ di Wilson a β = 3, e la catena del progetto u_{4³} ≤ Q₀⁴/Z₄₄₄ sarebbe vuota **anche con ingressi
  esatti** (≈ 0,58 > 1/2 [N]).
- **Variante certificata (β = 1,5 e 1,75, dentro la banda FF):** la disuguaglianza vale con margine ampio e, per il
  criterio dei valori intermedi, esiste α* con R_grosso(α* c^U) = R_fine, con **α* ∈ [0, 1/3]** a β = 1,5 e
  **α* ∈ [0, 1/2]** a β = 1,75 [cert].
- Nessun controesempio a questo passo in nessuno dei β esaminati (1,5–6; §6). Il margine relativo [N] si riduce verso
  l'accoppiamento debole: rapporto grosso/fine ≈ 12 a β = 3, 2,2 a β = 4, 1,2 a β = 6.

## 1. L'oggetto del test

- Peso fine: Wilson SU(2) normalizzato, w_β(U) = e^{(β/2)tr U}/c₀(β) = Σ_n (n+1) r_n(β) χ_n(U), r_n = I_{n+1}(β)/I₁(β)
  (n = 2j). Toro fine 4³, toro grosso 2³ (blocchi 2³, b = 2).
- Peso grosso (estremo superiore di Tomboulis, ζ = b^{d−2} = 2, b²r = 3): f_β² ∝ e^{β tr U}, quindi
  g = f_β²/∫f_β² = w_{2β} e w^U = g*g*g. **[D]** Poiché χ_n * χ_m = δ_{nm} χ_n/(n+1), i coefficienti normalizzati si
  moltiplicano: **c^U_n(β) = r_n(2β)³** (c^U_0 = 1). Valori [stima]: c^U_1 = 0,1832; 0,2354; 0,2850; 0,3722; 0,4437
  a β = 1,5; 1,75; 2; 2,5; 3 (per confronto r₁ di Wilson a β = 3: 0,5679).
- Peso elettrico: u = (1 − Z[z]/Z)/2, z un singolo twist del centro (una pila coclusa di placchette con peso w(−U)).
  Sul toro cubico i twist singoli sono equivalenti per simmetria; il twist del 4³ e quello del 2³ hanno la stessa
  classe z (compatibili con il blocco). **[D, identità twist↔traccia del progetto]** u = Tr(P_odd T^t)/Tr(T^t) con
  T = D^{1/2} W D^{1/2} sulla fetta (D diagonale ∏_ℓ c_{n_ℓ} sulle spin network, W moltiplicazione per i pesi delle
  placchette spaziali). La dimostrazione del progetto usa solo l'espansione in caratteri dei pesi temporali e il
  cambio di variabili del centro, quindi vale per ogni peso di classe positivo con c_n ≥ 0 (qui c^U_n ≥ 0). Sul 2³:
  u = (S2(1)+S2(3))/Σ_e S2(e), S2(e) = Tr(P_e T²) sulla fetta 2×2, settore e = c₁ + 2c₂.
- Disuguaglianza (orientamento di (5.23), R_fine ≥ R_grosso^U): **u^W_{4³}(β; z) ≤ u_{2³}(c^U(β); z)**.
- **[D] Criterio di esistenza.** Sulla curva c(α) = α c^U (peso (1−α) + α w^U > 0) la funzione α ↦ u_{2³}(α c^U) è
  continua su [0,1] (toro finito, Z > 0) e vale 0 in α = 0. Poiché u_fine ≥ 0 (traccia di un operatore positivo), se
  u_fine ≤ u_{2³}(c^U) esiste α* ∈ [0,1] con u_{2³}(α* c^U) = u_fine, cioè R_grosso(α*) = R_fine; se inoltre
  u_{2³}(α₊ c^U) ≥ (maggiorante certificato di u_fine), allora α* ∈ [0, α₊].

## 2. Fattibilità del lato fine a β = 3

Il lato fine richiede un maggiorante (per «vale») o un minorante (per «è violata») di u sul 4³ a β = 3.

1. **Matrice di trasferimento sulla fetta 4×4.** 32 link; l'unico strumento rigoroso del progetto sulla 4×4 sono i
   minoranti a stati prodotto di λ₀ (`seed-reimpl/fourbyfour.py`). Un maggiorante di Tr(P_odd T⁴) richiederebbe la
   coda di Hölder ‖W‖² Tr(D_Q²) con ‖W‖² = (sup w)^{32} ≈ 1,7·10²⁸ a β = 3 [stima, `feasibility.py`]: escluso.
2. **Catena del progetto u_{4³} ≤ Q₀⁴/Z₄₄₄** (Q₀ = Z_odd sul 4×2×2 dalla fetta 2×2, Z₄₄₄ ≥ μ₀⁴; §4). Due ostacoli:
   - *ingressi:* sulla fetta 2×2 la coda di Hölder è ‖W‖² Tr(D_Q²) con ‖W‖² = (sup w)⁸ = 1,14·10⁷ a β = 3 contro
     1,9·10⁴ a β = 1,5 (e c₁² = 0,32 contro 0,12 per unità di etichetta) [stima]. Già per il solo 2³ di Wilson
     `slice22.py` dà a β = 3 una coda 4,8·10⁶ e l'intervallo vuoto u ∈ [3·10⁻⁷; 0,99999933] [cert]; a β = 2
     [0,0721; 0,4135]. Ridurre la coda sotto 10⁻² richiederebbe blocchi con E ≳ 30 (≳ 10⁶ stati per settore) [stima].
   - *la catena stessa:* con ingressi esatti Q₀⁴/Z₄₄₄ = u_{2×2×4}⁴ · e^{D}, D = 4 log Z_{2×2×4} − log Z_{4³}. A β = 3:
     u_{2×2×4} = 0,38480 ± 0,00018 [N] (twist con vortice lungo l'asse lungo), D = 3,267 ± 0,027 [N]
     (integrazione dell'energia di placchetta, 12 nodi), dunque Q₀⁴/Z₄₄₄ ≈ 0,0219 · 26,2 ≈ **0,58 > 1/2** [N]: il
     dimezzamento perde un fattore ≈ 60 rispetto al vero u_{4³} ≈ 0,0096 e il maggiorante è vuoto.
3. **Minorante (per un controesempio).** Servirebbe un maggiorante di Tr T⁴ sul 4×4 (stesso ostacolo del punto 1).

**Conclusione [stima]:** un intervallo certificato utile per u_{4³}(3) non è raggiungibile con i metodi del progetto.
Scelte: (a) **certificazione a β = 1,5 e 1,75**, dove la catena funziona; (b) **lato grosso certificato anche a β = 3**;
(c) **confronto [N] a β = 3** (e scansione) per segno e margine.

## 3. Lato grosso: u_{2³}(c) certificato per un peso a caratteri generali (`slice22.py`)

Stessa base di spin network e stessa formula di inserzione (dimostrata in `insertion-proof/`, rivista in
`review-insertion/`) di `seed-reimpl/twobytwo.py`, con coefficienti arbitrari c_n ≥ 0 e solo m = 0. Per ciascun
settore e (P = stati con E = Σ n_ℓ ≤ EP = 8, Q = complemento):

1. **[D] c_n ≤ c_1^n per n ≥ 1.** r_n(B) ≤ r_1(B)^n è verificato in razionali per n ≤ n₀ e segue per n > n₀ da
   I_{n+1}(B) ≤ (B/2)/(n+1)·I_n(B) (termine a termine) con (B/2)/(n₀+2) ≤ r_1(B); poi si eleva al cubo. Per il peso
   misto α c^U si usa la stessa velocità ρ = c^U_1 (α c_n ≤ c_n ≤ ρ^n).
2. **[D] Troncamento magnetico.** (1−η) w_N ≤ w ≤ (1+η) w_N, N = 10, η = τ/(w_min − τ), τ ≥ Σ_{n>N}(n+1)² c_n (coda
   geometrica dimostrata); per il peso grosso **w_min ≥ min g = e^{−2β}/c₀(2β)** perché w^U = g*(g*g) e ∫ g*g = 1
   (peso misto: (1−α) + α min g). Quindi S2(T) ∈ [(1−η)^{2F} S2(T_N)⁻, (1+η)^{2F} S2(T_N)⁺], F = 4. η ≤ 5,5·10⁻⁸.
3. **[D] Blocchi.** S2(T_N) = PP + 2PQ + QQ, termini ≥ 0. PP calcolato a intervalli; PQ ≤ α_Q Σ_{s∈P} d_s
   (⟨s|W²|s⟩ − Σ_{t∈P}⟨s|W|t⟩²), α_Q = max_{t∈Q} d_t (come in seed-reimpl). **Nuovo:** QQ = Σ_{s,t∈Q} d_s d_t W_st² ≤
   Σ_{s,t∈Q} ½(d_s²+d_t²) W_st² ≤ Σ_{s∈Q} d_s² ⟨s|W²|s⟩, con ⟨s|W_N²|s⟩ **esatto** per EP < E ≤ E1 e ≤ ‖W_N‖² per
   E > E1 (enumerazione fino a EL, coda di Chernoff oltre EL con z ottimizzato). A β = 3: E1 = 12, EL = 32
   (QQ ≤ 4·10⁻⁵ per settore invece di 0,25 con il solo Hölder).
4. u = O/(O + P_pari) cresce con O = S2(1)+S2(3) e decresce con S2(0)+S2(2): estremi in razionali esatti.

**Validazione.** Con il peso di Wilson a β = 3/2 `slice22.py` riproduce i blocchi PP e gli intervalli S2 di
`seed-reimpl/twobytwo_N10.log` (stessi 12 decimali per PP; maggiorante lievemente migliore per lo z ottimizzato) e dà
u^W_{2³}(1,5) ∈ [0,035436972; 0,035867693] [cert]. Il valore certificato del grosso a β = 3 è confermato dal Monte
Carlo indipendente (`mc_twist.c`, Metropolis sul peso w^U, 24 nodi): 0,12040 ± 0,00062 [N].

## 4. Lato fine certificato dove si può (β = 1,5 e 1,75)

Catena del progetto (seed-reimpl §1.4, risultati dimostrati del progetto usati come teoremi, ipotesi (I3)):
Q₀ = (Tr T₀⁴ − Tr T₁⁴)/2 sulla fetta 2×2 (tutti i settori) ≤ (Y₀⁺ − Y₁⁻ + Σ_{e≠0} A_{0,e}⁺)/2 (A_{1,e} ≥ 0);
Z₄₄₄ − Z₄₄₄[z] = 2Q(4,4,4) ≤ 2Q₀⁴ (dimezzamento Q(D_jL) ≤ Q(L)² due volte); Z₄₄₄ ≥ μ₀⁴ (stati prodotto sulla
4×4). Quindi **u^W_{4³} ≤ Q₀⁴/μ₀⁴** (`fine_chain.py`, razionali esatti). A β = 1,5 si usano gli output certificati di
`seed-reimpl/` (identici a `chain.log`: δ = 2u ≤ 3,721·10⁻⁵); a β = 1,75 le copie `fine_twobytwo.py`,
`fine_fourbyfour.py` (stessi metodi; K = 6, E_opt = 8, E_c = 12): Q₀ ≤ 0,154620370, Z₄₄₄ ≥ 2,586712423 [cert].
A β = 2 la stessa catena è inutilizzabile (coda di Hölder sulla 2×2 dell'ordine dell'unità, §2).

## 5. Risultati certificati ([cert], valgono ai singoli β indicati)

| β | u_fine ≤ | u_{2³}(c^U) ∈ | margine ≥ | α₊ con u_{2³}(α₊c^U) ≥ u_fine⁺ | quindi α* ∈ |
|---|---|---|---|---|---|
| 1,5 | 1,860260·10⁻⁵ | [0,002298078; 0,002298079] | 0,002279476 | α₊ = 1/3: u ≥ 2,780569·10⁻⁵ | [0, 1/3] |
| 1,75 | 2,209626·10⁻⁴ | [0,006493628; 0,006493638] | 0,006272666 | α₊ = 1/2: u ≥ 3,854378·10⁻⁴ | [0, 1/2] |
| 2 | — | [0,014791082; 0,014791466] | — | — | — |
| 2,5 | — | [0,051179749; 0,051569766] | — | — | — |
| 3 | — | [0,119541110; 0,121152580] | — | — | — |

Il lato grosso è certificato a tutti i β; il lato fine solo a 1,5 e 1,75.

## 6. Numerico ([N]) a β = 3 e scansione

Integrazione termodinamica sul twist (`mc_twist.c`, `run_ti.py`): peso della pila w(U)^{1−λ} w(−U)^λ,
log(Z[z]/Z) = ∫₀¹ ⟨Σ_pila [log w(−U_p) − log w(U_p)]⟩_λ dλ, nodi di Gauss–Legendre, errori a blocchi (50 blocchi per
nodo) combinati in quadratura. Wilson: heat-bath (Kennedy–Pendleton) + 3 sovrarilassamenti; peso grosso: Metropolis
(6 colpi). Verifica interna: sul 2³ di Wilson a β = 2 heat-bath e Metropolis (sul peso a caratteri) concordano entro
1,4σ; il plaquette medio a piccoli β riproduce I₂/I₁ (0,00763 contro 0,00750 a β = 0,03, errore statistico ≈ 2,6·10⁻⁴; 0,12391 contro
0,12372 a β = 0,5).

| β | u^W_{4³} fine | u_{2³}(c^U) grosso | rapporto grosso/fine |
|---|---|---|---|
| 1,5 | ≤ 1,860260·10⁻⁵ [cert] | 0,002298078 [cert] | ≥ 123 [cert] |
| 1,75 | ≤ 2,209626·10⁻⁴ [cert] | 0,006493628 [cert] | ≥ 29 [cert] |
| 2 | 0,00009 ± 0,00075 [N] (compatibile con 0) | [0,014791082; 0,014791466] [cert] | > 9 a 2σ |
| 2,5 | −0,00008 ± 0,00078 [N] (compatibile con 0) | [0,051179749; 0,051569766] [cert] | > 30 a 2σ |
| **3** | **0,00961 ± 0,00053** [N] | **[0,119541110; 0,121152580]** [cert]; 0,12040 ± 0,00062 [N] | ≈ 12,4 |
| 4 | 0,12901 ± 0,00083 [N] (`montecarlo-flux/`: 0,1277) | 0,28299 ± 0,00075 [N] | ≈ 2,19 |
| 5 | 0,27344 ± 0,00085 [N]; con 32 nodi 0,27103 ± 0,00090 (`montecarlo-flux/`, 9 nodi: 0,2788) | 0,37564 ± 0,00061 [N] | ≈ 1,37–1,39 |
| 6 | 0,35380 ± 0,00069 [N] | 0,42001 ± 0,00051 [N]; con 32 nodi 0,42021 ± 0,00052 | ≈ 1,19 |

Fine: 4³, heat-bath, 16 nodi, 2·10⁶ sweep/nodo a β = 3, 8·10⁵ a 2,5 e 4, 5·10⁵ a 2, 4·10⁵ a 5 e 6. Grosso: 2³,
Metropolis, 24 nodi × 3·10⁵ a β = 3, 16 nodi × 2·10⁵ a 4–6. A β = 2 e 2,5 il valore fine è sotto la risoluzione della
integrazione termodinamica (errore su log R ≈ 1,5·10⁻³), ma il limite a 2σ (≲ 0,0016) è molto sotto il grosso
certificato. **Lettura [N]:** la disuguaglianza vale a tutti i β esaminati; il margine relativo è massimo nella zona
di forte accoppiamento e si riduce verso l'accoppiamento debole (rapporto 12 a β = 3, 2,2 a β = 4, 1,2 a β = 6),
perché entrambi i u tendono a 1/2. Sistematica di quadratura (confronto 16/32 nodi): ≲ 0,003 a β = 5 per il fine,
≲ 0,0003 a β = 6 per il grosso, irrilevante per il segno. Altri dati [N] a β = 3 (§2): u_{2×2×4} = 0,38480 ± 0,00018,
D = 4 log Z_{2×2×4} − log Z_{4³} = 3,267 ± 0,027.

## 7. Verdetto

- **β = 3, 4³ → 2³ (test richiesto): non decidibile in modo certificato con i mezzi attuali**, perché manca un
  maggiorante certificato di u_{4³}(3) (§2: coda di Hölder 10⁷ sulla 2×2 e catena di dimezzamento vuota anche con
  ingressi esatti). **Numericamente la disuguaglianza vale con margine largo**: 0,00961 ± 0,00053 [N] contro
  u_{2³}(c^U) ≥ 0,119541 [cert], rapporto ≈ 12. Il criterio dei valori intermedi dà allora [N + cert] un α* ∈ (0,1)
  sulla curva α c^U.
- **β = 1,5 e 1,75 (variante certificata):** la disuguaglianza **vale [cert]**, con margine ≥ 0,00228 e ≥ 0,00627 e
  α* ∈ [0, 1/3], [0, 1/2].
- Non è un controesempio a nessun β esaminato. Il test è di **un passo** su tori minuscoli con c^L = 0; non riguarda la
  sincronizzazione (5.14) su tori grandi, i passi più profondi, né H2. Il margine ampio dice che, a questo passo,
  il peso superiore di Tomboulis con r = 3/4 è «più ordinato» del Wilson fine per il twist elettrico: l'uguaglianza
  dei rapporti si ottiene con α* sensibilmente minore di 1.

## 8. Ipotesi e cosa NON è verificato

- (I1) IEEE-754 binary64 con arrotondamento al più vicino per + − × ÷ e `math.fsum` correttamente arrotondata
  (allargamento di un ulp per operazione); nessuna BLAS nelle quantità rigorose.
- (I2) Formula di inserzione 2D e prodotto di spin network: dimostrate (`insertion-proof/`, riviste in
  `review-insertion/`); il codice `amplitudes.py` è stato confrontato su campioni, non verificato per intero.
- (I3) Risultati del progetto usati come teoremi: identità twist↔traccia (qui estesa a pesi di classe con c_n ≥ 0 senza
  riscriverne la dimostrazione), lemma di dimezzamento Q(D_jL) ≤ Q(L)², minorante a stati prodotto sulla 4×4.
- Codice nuovo senza revisione esterna: `slice22.py` (peso generale, maggiorazione QQ ≤ Σ d_s²⟨s|W²|s⟩ nuova in
  questo filone, peso misto α), `fine_chain.py`, le copie `fine_*.py` (differiscono dagli originali solo per β e
  percorsi: `diff` in §9), `mc_twist.c`, `run_ti.py`, `energy_defect.py`.
- I numeri [N] hanno solo errore statistico; l'errore di quadratura di Gauss–Legendre è controllato solo con il
  confronto 16/32 nodi a β = 5 (fine) e 6 (grosso) e con la concordanza 0,12040 [N] ⊂ [0,11954; 0,12115] [cert] sul
  grosso a β = 3. A β = 5 il mio valore (0,2710–0,2734) differisce da quello di `montecarlo-flux/` (0,2788, 9 nodi)
  di ≈ 0,006, compatibile con la sua quadratura più rada; non incide sul segno.
- Nessun certificato per il lato fine sopra β = 1,75; a β = 3 resta [N].

## 9. Riproduzione e file

```bash
cd mk-test
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
gcc -O2 -march=native -o mc_twist mc_twist.c -lm
# lato grosso certificato (~75 s ciascuno; beta = 3 raffinato ~6 min)
../.venv/bin/python -u slice22.py out/slice22_coarse_1.5.json coarse 3/2
../.venv/bin/python -u slice22.py out/slice22_coarse_7_4.json coarse 7/4      # idem 2, 5/2, 3
../.venv/bin/python -u slice22.py out/slice22_coarse_3_E12.json coarse 3 8 12 32
ALPHA=1/3 ../.venv/bin/python -u slice22.py out/slice22_coarse_1.5_a1_3.json coarse 3/2
ALPHA=1/2 ../.venv/bin/python -u slice22.py out/slice22_coarse_7_4_a1_2.json coarse 7/4
../.venv/bin/python -u slice22.py out/slice22_wilson_1.5.json wilson 3/2     # validazione; anche 2 e 3
# lato fine certificato
../.venv/bin/python fine_chain.py ../seed-reimpl/twobytwo_N10.json ../seed-reimpl/fourbyfour_K6_E12.json out/fine_chain_b1.5.json
BETA=7/4 ../.venv/bin/python -u fine_twobytwo.py > out/fine_twobytwo_b1.75.log            # ~4 min
BETA=7/4 KG=6 EOPT=8 EC=12 ../.venv/bin/python -u fine_fourbyfour.py > out/fine_fourbyfour_b1.75.log  # ~4 min
../.venv/bin/python fine_chain.py out/fine_twobytwo_b1.75_N10.json out/fine_fourbyfour_b1.75_K6_E12.json out/fine_chain_b1.75.json
# numerico
../.venv/bin/python run_ti.py out/ti.jsonl 4 wilson 3.0 2000000 16 1 101      # ~75 min a un thread
../.venv/bin/python run_ti.py out/ti.jsonl 2 coarse 3.0 300000 24 1 201
../.venv/bin/python run_ti.py out/ti.jsonl 2x2x4 wilson 3.0 1000000 16 1 301
../.venv/bin/python -u energy_defect.py out/defect_b3.json 3.0 200000 12
# scansione: fine 4 wilson {2.0: 500000, 2.5: 800000, 4.0: 800000, 5.0/6.0: 400000} 16 nodi;
#            grosso 2 coarse {4.0, 5.0, 6.0} 200000 16 nodi; controllo 32 nodi a 5 (fine) e 6 (grosso)
../.venv/bin/python run_ti.py out/ti.jsonl 4 wilson 4.0 800000 16 1 601        # ecc.
../.venv/bin/python feasibility.py; ../.venv/bin/python summary.py            # tabelle in out/
diff ../seed-reimpl/twobytwo.py fine_twobytwo.py; diff ../seed-reimpl/fourbyfour.py fine_fourbyfour.py
```

File: `slice22.py` (lato grosso certificato, peso generale e misto), `fine_chain.py`, `fine_twobytwo.py`,
`fine_fourbyfour.py` (lato fine certificato), `mc_twist.c`, `run_ti.py`, `energy_defect.py` (Monte Carlo),
`feasibility.py`, `summary.py`; output in `out/` (`*.json`, `*.log`, `ti.jsonl`, `summary.txt`, `feasibility.log`).

---

## English version

Agent: Claude Opus 5.5, 3 Dec 2026, task "first test" of `tomboulis/README.md` §5. Written only in `mk-test/`;
computations only on the laptop (≤ 2 single-thread processes, `nice`), workstation not used (after the restart the coordinator offered it; extended use was not authorized by the permission system and was not needed), no commit, no installation.
Code from `seed-reimpl/` used **read-only** (imports of `lattice`, `spinnet`, `amplitudes`, `su2exact`, `ivl`,
`bessel`; β-parametrized copies of `twobytwo.py` and `fourbyfour.py`). `amplitudes.single` and `product` are used only
for **global** integrals on the full periodic 2×2 torus (never vertex by vertex, never on lattices with boundary).
Review status: **not reviewed**.

Labels: **[D]** proved (here or in the project, with reference); **[cert]** certified with hypotheses (outward-rounded
intervals, hypotheses in §8); **[N]** numerical (Monte Carlo, binned statistical error, 1σ); **[stima]**
floating-point feasibility estimate.

## 0. Outcome

| β | u^W_{4³}(β) (fine) | u_{2³}(c^U(β)) (coarse) | Outcome |
|---|---|---|---|
| 1.5 | ≤ 1.860260·10⁻⁵ [cert] | [0.002298078; 0.002298079] [cert] | **holds**, margin ≥ 0.002279476, ratio ≥ 123 [cert] |
| 1.75 | ≤ 2.209626·10⁻⁴ [cert] | [0.006493628; 0.006493638] [cert] | **holds**, margin ≥ 0.006272666, ratio ≥ 29 [cert] |
| **3** | 0.00961 ± 0.00053 [N] (earlier work, `montecarlo-flux/`: 0.00955 [N]) | **[0.119541110; 0.121152580] [cert]**; MC 0.12040 ± 0.00062 [N] | **holds numerically**, ratio ≈ 12.4, margin ≈ 0.110 ≈ 200σ [N] |

- **β = 3 (the requested test): not decidable in a certified way with present tools, but the numerical sign is
  clear.** The coarse side is certified on both sides; the fine side is not (§2): with the slice method the Hölder
  tail is already 4.8·10⁶ on the Wilson 2³ at β = 3, and the project chain u_{4³} ≤ Q₀⁴/Z₄₄₄ would be vacuous **even
  with exact inputs** (≈ 0.58 > 1/2 [N]).
- **Certified variant (β = 1.5 and 1.75, inside the FF band):** the inequality holds with a wide margin and, by the
  intermediate-value criterion, there is α* with R_coarse(α* c^U) = R_fine, with **α* ∈ [0, 1/3]** at β = 1.5 and
  **α* ∈ [0, 1/2]** at β = 1.75 [cert].
- No counterexample to this step at any β examined (1.5–6; §6). The relative [N] margin shrinks towards weak
  coupling: coarse/fine ratio ≈ 12 at β = 3, 2.2 at β = 4, 1.2 at β = 6.

## 1. The object of the test

- Fine weight: normalized SU(2) Wilson, w_β(U) = e^{(β/2)tr U}/c₀(β) = Σ_n (n+1) r_n(β) χ_n(U), r_n = I_{n+1}(β)/I₁(β)
  (n = 2j). Fine torus 4³, coarse torus 2³ (2³ blocks, b = 2).
- Coarse weight (Tomboulis upper endpoint, ζ = b^{d−2} = 2, b²r = 3): f_β² ∝ e^{β tr U}, so g = f_β²/∫f_β² = w_{2β}
  and w^U = g*g*g. **[D]** Since χ_n * χ_m = δ_{nm} χ_n/(n+1), normalized coefficients multiply:
  **c^U_n(β) = r_n(2β)³** (c^U_0 = 1). Values [stima]: c^U_1 = 0.1832; 0.2354; 0.2850; 0.3722; 0.4437 at
  β = 1.5; 1.75; 2; 2.5; 3 (for comparison, Wilson r₁ at β = 3: 0.5679).
- Electric weight: u = (1 − Z[z]/Z)/2, z a single centre twist (a coclosed stack of plaquettes with weight w(−U)).
  On the cubic torus all single twists are equivalent by symmetry; the twist on 4³ and on 2³ have the same class z
  (compatible with blocking). **[D, project twist↔trace identity]** u = Tr(P_odd T^t)/Tr(T^t) with T = D^{1/2} W D^{1/2}
  on the slice (D diagonal ∏_ℓ c_{n_ℓ} on spin networks, W multiplication by the space-plaquette weights). The
  project proof only uses the character expansion of the time-like weights and the centre change of variables, so it
  holds for every positive class weight with c_n ≥ 0 (here c^U_n ≥ 0). On 2³: u = (S2(1)+S2(3))/Σ_e S2(e),
  S2(e) = Tr(P_e T²) on the 2×2 slice, sector e = c₁ + 2c₂.
- Inequality (orientation of (5.23), R_fine ≥ R_coarse^U): **u^W_{4³}(β; z) ≤ u_{2³}(c^U(β); z)**.
- **[D] Existence criterion.** On the curve c(α) = α c^U (weight (1−α) + α w^U > 0) the map α ↦ u_{2³}(α c^U) is
  continuous on [0,1] (finite torus, Z > 0) and vanishes at α = 0. Since u_fine ≥ 0 (trace of a positive operator), if
  u_fine ≤ u_{2³}(c^U) there is α* ∈ [0,1] with u_{2³}(α* c^U) = u_fine, i.e. R_coarse(α*) = R_fine; if moreover
  u_{2³}(α₊ c^U) ≥ (certified upper bound of u_fine), then α* ∈ [0, α₊].

## 2. Feasibility of the fine side at β = 3

The fine side needs an upper bound (for "holds") or a lower bound (for "violated") of u on 4³ at β = 3.

1. **Transfer matrix on the 4×4 slice.** 32 links; the only rigorous tool of the project on 4×4 is the product-state
   lower bound on λ₀ (`seed-reimpl/fourbyfour.py`). An upper bound on Tr(P_odd T⁴) would need the Hölder tail
   ‖W‖² Tr(D_Q²) with ‖W‖² = (sup w)^{32} ≈ 1.7·10²⁸ at β = 3 [stima, `feasibility.py`]: ruled out.
2. **Project chain u_{4³} ≤ Q₀⁴/Z₄₄₄** (Q₀ = Z_odd on 4×2×2 from the 2×2 slice, Z₄₄₄ ≥ μ₀⁴; §4). Two obstacles:
   - *inputs:* on the 2×2 slice the Hölder tail is ‖W‖² Tr(D_Q²) with ‖W‖² = (sup w)⁸ = 1.14·10⁷ at β = 3 against
     1.9·10⁴ at β = 1.5 (and c₁² = 0.32 against 0.12 per unit of label) [stima]. Already for the Wilson 2³ alone
     `slice22.py` gives at β = 3 a tail 4.8·10⁶ and the empty interval u ∈ [3·10⁻⁷; 0.99999933] [cert]; at β = 2
     [0.0721; 0.4135]. Bringing the tail below 10⁻² would need blocks with E ≳ 30 (≳ 10⁶ states per sector) [stima].
   - *the chain itself:* with exact inputs Q₀⁴/Z₄₄₄ = u_{2×2×4}⁴ · e^{D}, D = 4 log Z_{2×2×4} − log Z_{4³}. At β = 3:
     u_{2×2×4} = 0.38480 ± 0.00018 [N] (twist with vortex along the long axis), D = 3.267 ± 0.027 [N] (integration
     of the plaquette energy, 12 nodes), hence Q₀⁴/Z₄₄₄ ≈ 0.0219 · 26.2 ≈ **0.58 > 1/2** [N]: halving loses a factor
     ≈ 60 against the true u_{4³} ≈ 0.0096 and the bound is vacuous.
3. **Lower bound (for a counterexample).** It would need an upper bound on Tr T⁴ on 4×4 (same obstacle as item 1).

**Conclusion [stima]:** a useful certified interval for u_{4³}(3) is out of reach with the project's methods.
Choices: (a) **certification at β = 1.5 and 1.75**, where the chain works; (b) **certified coarse side also at β = 3**;
(c) **[N] comparison at β = 3** (and a scan) for sign and margin.

## 3. Coarse side: certified u_{2³}(c) for a general character weight (`slice22.py`)

Same spin-network basis and same insertion formula (proved in `insertion-proof/`, reviewed in `review-insertion/`) as
`seed-reimpl/twobytwo.py`, with arbitrary coefficients c_n ≥ 0 and only m = 0. For each sector e (P = states with
E = Σ n_ℓ ≤ EP = 8, Q = complement):

1. **[D] c_n ≤ c_1^n for n ≥ 1.** r_n(B) ≤ r_1(B)^n is checked in rationals for n ≤ n₀ and follows for n > n₀ from
   I_{n+1}(B) ≤ (B/2)/(n+1)·I_n(B) (term by term) with (B/2)/(n₀+2) ≤ r_1(B); then cube. For the mixed weight α c^U
   the same rate ρ = c^U_1 is used (α c_n ≤ c_n ≤ ρ^n).
2. **[D] Magnetic truncation.** (1−η) w_N ≤ w ≤ (1+η) w_N, N = 10, η = τ/(w_min − τ), τ ≥ Σ_{n>N}(n+1)² c_n (proved
   geometric tail); for the coarse weight **w_min ≥ min g = e^{−2β}/c₀(2β)** because w^U = g*(g*g) and ∫ g*g = 1
   (mixed weight: (1−α) + α min g). Hence S2(T) ∈ [(1−η)^{2F} S2(T_N)⁻, (1+η)^{2F} S2(T_N)⁺], F = 4. η ≤ 5.5·10⁻⁸.
3. **[D] Blocks.** S2(T_N) = PP + 2PQ + QQ, all terms ≥ 0. PP computed with intervals; PQ ≤ α_Q Σ_{s∈P} d_s
   (⟨s|W²|s⟩ − Σ_{t∈P}⟨s|W|t⟩²), α_Q = max_{t∈Q} d_t (as in seed-reimpl). **New:** QQ = Σ_{s,t∈Q} d_s d_t W_st² ≤
   Σ_{s,t∈Q} ½(d_s²+d_t²) W_st² ≤ Σ_{s∈Q} d_s² ⟨s|W²|s⟩, with ⟨s|W_N²|s⟩ **exact** for EP < E ≤ E1 and ≤ ‖W_N‖² for
   E > E1 (enumeration up to EL, Chernoff tail beyond EL with optimized z). At β = 3: E1 = 12, EL = 32 (QQ ≤ 4·10⁻⁵
   per sector instead of 0.25 with Hölder alone).
4. u = O/(O + P_even) increases with O = S2(1)+S2(3) and decreases with S2(0)+S2(2): endpoints in exact rationals.

**Validation.** With the Wilson weight at β = 3/2 `slice22.py` reproduces the PP blocks and the S2 intervals of
`seed-reimpl/twobytwo_N10.log` (same 12 decimals for PP; slightly better upper end because of the optimized z) and
gives u^W_{2³}(1.5) ∈ [0.035436972; 0.035867693] [cert]. The certified coarse value at β = 3 is confirmed by an
independent Monte Carlo (`mc_twist.c`, Metropolis on the weight w^U, 24 nodes): 0.12040 ± 0.00062 [N].

## 4. Certified fine side where possible (β = 1.5 and 1.75)

Project chain (seed-reimpl §1.4, proved project results used as theorems, hypothesis (I3)):
Q₀ = (Tr T₀⁴ − Tr T₁⁴)/2 on the 2×2 slice (all sectors) ≤ (Y₀⁺ − Y₁⁻ + Σ_{e≠0} A_{0,e}⁺)/2 (A_{1,e} ≥ 0);
Z₄₄₄ − Z₄₄₄[z] = 2Q(4,4,4) ≤ 2Q₀⁴ (halving Q(D_jL) ≤ Q(L)² twice); Z₄₄₄ ≥ μ₀⁴ (product states on 4×4). Hence
**u^W_{4³} ≤ Q₀⁴/μ₀⁴** (`fine_chain.py`, exact rationals). At β = 1.5 the certified outputs of `seed-reimpl/` are used
(identical to `chain.log`: δ = 2u ≤ 3.721·10⁻⁵); at β = 1.75 the copies `fine_twobytwo.py`, `fine_fourbyfour.py`
(same methods; K = 6, E_opt = 8, E_c = 12): Q₀ ≤ 0.154620370, Z₄₄₄ ≥ 2.586712423 [cert]. At β = 2 the same chain is
unusable (Hölder tail on 2×2 of order one, §2).

## 5. Certified results ([cert], valid at the single β listed)

| β | u_fine ≤ | u_{2³}(c^U) ∈ | margin ≥ | α₊ with u_{2³}(α₊c^U) ≥ u_fine⁺ | hence α* ∈ |
|---|---|---|---|---|---|
| 1.5 | 1.860260·10⁻⁵ | [0.002298078; 0.002298079] | 0.002279476 | α₊ = 1/3: u ≥ 2.780569·10⁻⁵ | [0, 1/3] |
| 1.75 | 2.209626·10⁻⁴ | [0.006493628; 0.006493638] | 0.006272666 | α₊ = 1/2: u ≥ 3.854378·10⁻⁴ | [0, 1/2] |
| 2 | — | [0.014791082; 0.014791466] | — | — | — |
| 2.5 | — | [0.051179749; 0.051569766] | — | — | — |
| 3 | — | [0.119541110; 0.121152580] | — | — | — |

The coarse side is certified at every β; the fine side only at 1.5 and 1.75.

## 6. Numerics ([N]) at β = 3 and scan

Thermodynamic integration over the twist (`mc_twist.c`, `run_ti.py`): stack weight w(U)^{1−λ} w(−U)^λ,
log(Z[z]/Z) = ∫₀¹ ⟨Σ_stack [log w(−U_p) − log w(U_p)]⟩_λ dλ, Gauss–Legendre nodes, binned errors (50 bins per node)
combined in quadrature. Wilson: heat bath (Kennedy–Pendleton) + 3 overrelaxations; coarse weight: Metropolis (6 hits).
Internal check: on the Wilson 2³ at β = 2 heat bath and Metropolis (on the character weight) agree within 1.4σ; the
mean plaquette at small β reproduces I₂/I₁ (0.00763 against 0.00750 at β = 0.03, statistical error ≈ 2.6·10⁻⁴;
0.12391 against 0.12372 at β = 0.5).

| β | u^W_{4³} fine | u_{2³}(c^U) coarse | ratio coarse/fine |
|---|---|---|---|
| 1.5 | ≤ 1.860260·10⁻⁵ [cert] | 0.002298078 [cert] | ≥ 123 [cert] |
| 1.75 | ≤ 2.209626·10⁻⁴ [cert] | 0.006493628 [cert] | ≥ 29 [cert] |
| 2 | 0.00009 ± 0.00075 [N] (compatible with 0) | [0.014791082; 0.014791466] [cert] | > 9 at 2σ |
| 2.5 | −0.00008 ± 0.00078 [N] (compatible with 0) | [0.051179749; 0.051569766] [cert] | > 30 at 2σ |
| **3** | **0.00961 ± 0.00053** [N] | **[0.119541110; 0.121152580]** [cert]; 0.12040 ± 0.00062 [N] | ≈ 12.4 |
| 4 | 0.12901 ± 0.00083 [N] (`montecarlo-flux/`: 0.1277) | 0.28299 ± 0.00075 [N] | ≈ 2.19 |
| 5 | 0.27344 ± 0.00085 [N]; with 32 nodes 0.27103 ± 0.00090 (`montecarlo-flux/`, 9 nodes: 0.2788) | 0.37564 ± 0.00061 [N] | ≈ 1.37–1.39 |
| 6 | 0.35380 ± 0.00069 [N] | 0.42001 ± 0.00051 [N]; with 32 nodes 0.42021 ± 0.00052 | ≈ 1.19 |

Fine: 4³, heat bath, 16 nodes, 2·10⁶ sweeps/node at β = 3, 8·10⁵ at 2.5 and 4, 5·10⁵ at 2, 4·10⁵ at 5 and 6. Coarse:
2³, Metropolis, 24 nodes × 3·10⁵ at β = 3, 16 nodes × 2·10⁵ at 4–6. At β = 2 and 2.5 the fine value is below the
resolution of the thermodynamic integration (error on log R ≈ 1.5·10⁻³), but the 2σ bound (≲ 0.0016) is far below the
certified coarse value. **[N] reading:** the inequality holds at every β examined; the relative margin is largest in
the strong-coupling region and shrinks towards weak coupling (ratio 12 at β = 3, 2.2 at β = 4, 1.2 at β = 6), because
both u tend to 1/2. Quadrature systematics (16 vs 32 nodes): ≲ 0.003 at β = 5 for the fine side, ≲ 0.0003 at β = 6
for the coarse side, irrelevant for the sign. Further [N] data at β = 3 (§2): u_{2×2×4} = 0.38480 ± 0.00018,
D = 4 log Z_{2×2×4} − log Z_{4³} = 3.267 ± 0.027.

## 7. Verdict

- **β = 3, 4³ → 2³ (requested test): not decidable in a certified way with present tools**, because a certified upper
  bound on u_{4³}(3) is missing (§2: Hölder tail 10⁷ on 2×2 and halving chain vacuous even with exact inputs).
  **Numerically the inequality holds with a wide margin**: 0.00961 ± 0.00053 [N] against u_{2³}(c^U) ≥ 0.119541
  [cert], ratio ≈ 12. The intermediate-value criterion then gives [N + cert] an α* ∈ (0,1) on the curve α c^U.
- **β = 1.5 and 1.75 (certified variant):** the inequality **holds [cert]**, with margin ≥ 0.00228 and ≥ 0.00627 and
  α* ∈ [0, 1/3], [0, 1/2].
- It is not a counterexample at any β examined. The test concerns **one step** on tiny tori with c^L = 0; it does not
  address matching (5.14) on large tori, deeper steps, or H2. The wide margin says that, at this step, Tomboulis's
  upper weight with r = 3/4 is "more ordered" than the fine Wilson weight for the electric twist: equality of the
  ratios is reached at an α* well below 1.

## 8. Hypotheses and what is NOT verified

- (I1) IEEE-754 binary64 with round-to-nearest for + − × ÷ and correctly rounded `math.fsum` (one-ulp widening per
  operation); no BLAS in rigorous quantities.
- (I2) 2D insertion formula and spin-network product: proved (`insertion-proof/`, reviewed in `review-insertion/`);
  the code `amplitudes.py` was compared on samples, not verified in full.
- (I3) Project results used as theorems: twist↔trace identity (here extended to class weights with c_n ≥ 0 without
  rewriting its proof), halving lemma Q(D_jL) ≤ Q(L)², product-state lower bound on 4×4.
- New code without external review: `slice22.py` (general weight, bound QQ ≤ Σ d_s²⟨s|W²|s⟩ new in this thread, mixed
  weight α), `fine_chain.py`, the copies `fine_*.py` (they differ from the originals only in β and paths: `diff` in
  §9), `mc_twist.c`, `run_ti.py`, `energy_defect.py`.
- [N] numbers carry only statistical errors; the Gauss–Legendre quadrature error is checked only by the 16/32-node
  comparison at β = 5 (fine) and 6 (coarse) and by the agreement 0.12040 [N] ⊂ [0.11954; 0.12115] [cert] on the
  coarse side at β = 3. At β = 5 my value (0.2710–0.2734) differs from that of `montecarlo-flux/` (0.2788, 9 nodes)
  by ≈ 0.006, compatible with its sparser quadrature; it does not affect the sign.
- No certificate for the fine side above β = 1.75; at β = 3 it remains [N].

## 9. Reproduction and files

Commands as in the Italian §9 (identical). Files: `slice22.py` (certified coarse side, general and mixed weight),
`fine_chain.py`, `fine_twobytwo.py`, `fine_fourbyfour.py` (certified fine side), `mc_twist.c`, `run_ti.py`,
`energy_defect.py` (Monte Carlo), `feasibility.py`, `summary.py`; outputs in `out/` (`*.json`, `*.log`, `ti.jsonl`,
`summary.txt`, `feasibility.log`).

