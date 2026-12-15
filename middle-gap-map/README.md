# middle-gap-map — Il «buco centrale»: dai certificati (β ≲ 1,81) al gruppo di rinormalizzazione

14 dicembre 2026 · agente Claude Opus 5.5 · **non rivisto**. Nessun commit, nessuna installazione, nessun file scritto fuori da questa cartella. Calcolo: `gapmap.py` (libreria standard, 1 thread, < 1 s) → [`gapmap.txt`](gapmap.txt).

**Etichette.** **[D]** dimostrato: conto aritmetico rifatto qui (`gapmap.py`), oppure enunciato di un lavoro pubblicato e referato letto qui. **[K]** enunciato letto nelle bozze di Sussman–Alpöge (SA) e dichiarato dimostrato dagli autori, ma non verificato: sono bozze LLM, «not satisfactorily vetted» (`sa-3d/src/README.md`). Vale anche per fonti riportate da altre cartelle senza riaprirle qui. **[C]** condizionale o aperto, con l'ipotesi indicata. **[S]** stima, euristica o schizzo (anche gli «sketch» degli autori).

Convenzioni (`review-continuum-dic14/` §7, `coverage-map/` r.28):
- SU(2) di Wilson, β = 4/(g²a). Il peso di SA exp(−βΣ(1 − ½ tr U_p)) coincide con il nostro; il loro accoppiamento iniziale è x₀ = β (YM3_I r.563–571).
- Nostra scala: t = n/β, con n il lato base della scatola n×2n×2n, e ℓ_m = 3,972·t·(1 + 0,9/β).
- Scala di SA: t_SA = ℓ₀/b = 2n/β = 2t, perché BI usa le scatole (l, 2l, 2l) con l = ℓ₀/2a_K e β = L^K·b (YM3_II r.26143–26148, 26249).
- Le citazioni del tipo «YM3_II r.N» rimandano a `sa-3d/src/*.tex`.

## 0. Esito in breve

> **Certificati fino a β ≈ 1,81** (banda continua (0; 1,80], punti isolati 1,80725 e 1,81) [cert, rivisti]. **RG di SA, Teorema D, da β ≥ γ⁻² ≥ (2L)¹⁶⁰² ≥ 10³¹⁴⁴⁷** [K]. Condizioni: L dispari > 2,13·10¹⁹, x_j ≥ γ⁻² a ogni passo, piccolo campo con p₀(g) = A₀(log g⁻²)^𝔭₀, 𝔭₀ ≥ 13. **«Un solo cutoff decide» (BM(1)–(3)) da β > 10^(1,4226·10¹¹)**, con i cubi di BI di oltre 10^(1,89·10¹²) siti [K]. **RG di YM3_alt da β ≥ L·x_s ≥ 10^2048,9** [K]. **RG di Bałaban: soglia non esplicita** («accoppiamento sufficientemente piccolo») [K]. **Buco: da β ≈ 1,81 ad almeno 10³¹⁴⁴⁷, cioè ≥ 31 447 ordini di grandezza;** se si chiede il controllo «decisivo» di BM, ≥ 1,42·10¹¹ ordini.

**Sono tutti minoranti della soglia vera.** Nel testo di SA γ, Θ⋆, K⋆, x_s e β₀ non hanno valori numerici: sono «scelti abbastanza piccoli/grandi». SA dichiarano solo pavimenti, quindi il buco vero è **almeno** questo. Nella scala t il buco non c'è: sia i nostri certificati sia BI vivono a t = O(1). **Il buco è tutto nella risoluzione:** a t fisso servono n = tβ siti per lato.

Grafico testuale (asse: log₁₀ log₁₀ β; ogni tacca moltiplica l'esponente per 10):

```
log10(log10 β):  -1      0       1       2       3       4       5   ...   11      12
                  |-------|-------|-------|-------|-------|-------|--//--|-------|
certificati      ##  (β ≤ 1,81: log10 β = 0,26)
pavimento η, L=13               ......................>| 10^152,9 siti/lato, ogni costante ideale tranne il tasso L^(-K/10)
RG YM3_alt (L ≥ 10^2048,9)      ..............................>| β ≥ 10^2049
Teorema D (γ⁻² ≥ (2L)^1602)     ......................................>| β ≥ 10^31447
BM crit. (2) / (3)              ....................................................>| β > 10^(1,42·10^11) / 10^(6,32·10^11)
                  <-buco->: tutto ciò che sta fra ## e la prima barra | non è coperto da nessun teorema
```

## 1. Sussman–Alpöge: dove parte il controllo e con quali costanti

| Voce | Dove | Enunciato (parafrasi, citazioni ≤ 15 parole) | Numero → β di Wilson | Stato |
|---|---|---|---|---|
| **Teorema D** (Finite renormalisation) | YM3_I r.821–990 | Successioni x_j = L⁻¹x_{j−1} − b_j, \|b_j\| ≤ B♯, con «x_j ≥ γ⁻² (0 ≤ j ≤ K)» (r.836); β = x₀; piccolo campo p₀(g) = A₀(log g⁻²)^𝔭₀, 𝔭₀ ≥ 6r+1, r ≥ 2 | Il RG si applica a ogni passo solo se β_eff ≥ γ⁻² | [K] |
| Costanti di D | YM3_I r.63081 (Prop. II-202-29), r.63127; r.66033 | L dispari «≥ 13», ma «L ≥ 2C_cs(1+4β_s)/(1−2δ_sp)» con C_cs ≥ 24C_E²e²⁴, C_E = 4096 (r.37370) | L ≥ 48·4096²·e²⁴ = 2,1332·10¹⁹ [D, il conto] | [K] |
| γ | YM3_I r.65032, 63351, 70684–70697 | «Take γ sufficiently small»: lista di disuguaglianze implicite, nessun valore | — | [K], non esplicito |
| **BM(7)** | YM3_II r.26250 e Passo 13, r.27108 | L > 48·4096²e²⁴; minimo dispari 21 331 858 733 892 671 083 (ricalcolato identico [D]); pavimenti r ≥ 2, 𝔭₀ ≥ 13, M ≥ L⁷, **γ⁻² ≥ (2L)¹⁶⁰²**, A₀ ≥ 256L⁵A₁, c_b > 4096e¹⁶ | log₁₀γ⁻² ≥ 31447,3 [D, conto]; L = 13 (non ammesso) darebbe 2266,7 | [K]; l'origine dell'esponente 1602 non si trova nei file locali |
| Incoerenza di L | YM3_II r.7592, 9603 | Lista estesa AJ/AD: «L > 4·10¹⁹», da L ≥ 4C_cs ≥ 96C_E²e²⁴ | 96·4096²e²⁴ = 4,266·10¹⁹ ≠ 2,13·10¹⁹ di BM(7); log₁₀γ⁻² ≥ 31929,6 | [D] fattore 2 incoerente nel testo |
| **(M4)(ii)** | YM3_II r.26292 | Per b ≥ γ⁻², lato ℓ con MR(b) ≤ L^m, K con (k0)–(k4), (k6): \|log Z_{K+1} − log Z_K − 𝔎_K\| ≤ 𝔬_K; 𝔬_K ≤ C_bf ℓ³K^{p₀}L^{−K/10} per K ≥ K_bf | Profondità u = ⌈K/1260⌉, s = ⌈K/9⌉; K_bf, Θ⋆, K₀ non esplicite | [K]; in YM3_II è un *input* «granted» (r.26280) |
| Errori di (M4)(ii) | YM3_II r.33790–33830 | ε_fg ∝ N_[u]L^{−(s−u)}, ε_cl ∝ N_[s]√K L^{−(K−s)/2}, R_{t₁} ∝ exp[−c′A₀²y_[u] + C ℓ³] | Il tasso 1/10 viene dal compromesso s = K/9 fra ε_fg e ε_cl (il fattore di volume N_[s] = ℓ³L^{3s}); l'ottimo dello schema è circa 1/9 [D, conto sulle formule] | [K] |
| **Prop. C-361-13(a)** | YM3_II r.26743 | b ≥ γ⁻², LMR(b) ≤ ℓ/2, K ≥ 10 e L^⌈K/1260⌉·b ≥ Θ⋆: \|L³𝔎_K(ℓ) − 𝔎_K(Lℓ)\| ≤ C(Lℓ)³exp[−κ₁ℓL^⌈K/1260⌉] | Θ⋆, C, κ₁ non esplicite | [K] |
| **C-361-13(b)** | YM3_II r.26750 | \|X_{K+1} − X_K\| ≤ L³𝔬_K(ℓ/L) + 𝔬_K(ℓ) + Ce^{…} per K ≥ K⋆; somma ≤ η_K | — | [K] |
| **BM(1)–(3)** | YM3_II r.26236–26246 | Basta una disuguaglianza X_{K₁} ≤ y − η_{K₁} a un solo K₁ ≥ K⋆ | Passo 13: (K−z)log L > 9c_b > 3,2757·10¹¹, quindi β = L^{K−z}·L^z b > **10^(1,4226·10¹¹)** (criterio 2) e > **10^(6,3228·10¹¹)** (criterio 3) [D, conto] | [K] |
| Pavimento di η_K | YM3_II r.26250 (ultima frase), r.27110–27114 | η_K ≥ 48ς♭(L)L⁶(K−z)^{5/2}L^{−(K−z)/10}, indipendente dalle altre costanti | Cubo piccolo con più di 10^152,9 siti per lato a L = 13 (ricalcolato [D]); 10^676,8 a L = 2,13·10¹⁹; β ≳ lato/t_SA | [K] |
| **BM(5)** | YM3_II r.26248 | Come (1)–(3), ma su e stesso | — | [C] sotto (Hess) |
| **BM(6)** | YM3_II r.26249 | D_∞(t), δ_∞(t) dipendono solo da t = ℓ/b; BI ⇔ δ_∞(t₀) < 0,008625 per qualche t₀ | Nessuna costante numerica: è una forma senza cutoff | [K]; il gap resta [C] su BI |
| **BL = C-361-4(1),(3)** | YM3_II r.26211 sgg. | Da BI: «there are β₀>0 and C₊» e, per ogni β ≥ β₀, un l ≤ C₊β con e(l) ≤ 0,069 | β₀ e C₊ non esplicite | [C] su BI |
| **BN(1)** | YM3_II r.26254 sgg. | e(l) ≤ 24βl³: il seme analitico | e(3) ≤ 0,069 solo per β ≤ 1,065·10⁻⁴ [D, conto] | [K] |
| **BN(3),(4)** | YMM2.txt r.53559–53600 (= YM3_II r.26254 sgg.) | Pavimento e(l) ≥ min{0,069; 0,0775e^{−2,6la_K/d∘}}; BI impone ℓ₀ ≥ 0,0895(d₀⋆/κ₀)b | d₀, κ₀ = L(γ_W⁻² + B̄) non esplicite: vincolo inferiore su t, non su β | [K] |
| **Gap (BK)** | YM3_II r.26096 | «The box inequality itself is an additional input» | — | [C] su BI |
| **YM3_alt** | YM3_alt r.239, 8036 | L ≥ L*^su ≥ 10^2048,9 (da L_B ≥ c_fix¹⁰, c_fix ≥ 10^204,89); β ≥ L^K·x_♭ con K ≥ 1 (r.5478) | RG da β ≥ 10^2048,9·x_s; x_s (≥ e²) non esplicito | [K] |
| **(L2su), (L3su), N_c** | YM3_alt r.741, 5535, 7546, 7606 | L^{1/2} ≥ 1,2·10⁴N_c²; L^{1/4} ≥ 10⁴N_c²; N_c = 17(c₁*(1+log L)N_Z P_ρ + 1) ≥ 17 | Da sole: L > 1,2·10¹³ (r.5535), L ≥ (10⁴·17²)⁴ ≈ 7·10²⁵ [D, conto]; dominati da L_B | [K] |
| Gruppi diversi da SU(2) | supplement r.195–200 (da `sa-3d/summary.md`) | — | — | [S], schizzo degli autori |

**Lettura.** Il controllo RG di SA parte solo quando l'accoppiamento effettivo è già minuscolo: β_eff ≥ γ⁻² a ogni passo. L'unica parte con numeri sono i pavimenti delle costanti, cioè limiti inferiori della soglia. Nessun «per β ≥ β₀» del loro testo ha un β₀ numerico.

## 2. Traduzione nella nostra scala

[D, `gapmap.txt` §6]:

| Punto | β | n | t = n/β | t_SA | ℓ_m |
|---|---|---|---|---|---|
| fascia FB, n₀ = 4 | 1,80 | 4 | 2,222 | 4,444 | 13,24 |
| seed-3x3, e(3) | 1,81 | 3 | 1,657 | 3,315 | 9,86 |
| seed-3x3, e(5) | 1,81 | 5 | 2,762 | 5,525 | 16,43 |
| nodo β = 2 (aperto) | 2,00 | 3 | 1,500 | 3,000 | 8,64 |

A t fisso il lato reticolare è n = tβ e, per β grande, ℓ_m → 3,972·t. Il RG di SA non cambia t: la dilatazione di C-361-13(c) conserva (N, β). Al primo passaggio lascia però una teoria effettiva a β_eff ≈ γ⁻² ≥ 10³¹⁴⁴⁷ su un toro di t_SA·β_eff siti per lato. **Il problema residuo è lo stesso problema di partenza, spostato a β ≥ 10³¹⁴⁴⁷:** BI (seme a t = O(1)) va verificata lì, oppure al cutoff K⋆ di BM. Per t: i nostri dati MC danno e < 0,069 già per t ≳ 1,1–1,2 (`review-continuum-dic14/` §7) [N]. Le scale t sono compatibili; il buco è in β.

## 3. Bałaban e Dimock: stabilità UV, per quali β e volumi

- **Bałaban 3D**, CMP 102 (1985) 255–275, Teor. 1, pp. 256–257 [K, da `lit-balaban-twist/` e `lit-uv-fixedbox/`; la scansione su deepblue non dà testo estraibile]. Tori periodici di Wilson a scala fisica finale fissata. Le densità rinormalizzate hanno maggiorante globale e minorante sul piccolo campo, con costanti uniformi nel passo reticolare. L'accoppiamento deve essere piccolo, senza valore numerico. Resta da dimostrare un confronto di Cauchy fra cutoff.
- **Bałaban 4D**, Large field II, CMP 122 (1989), Teor. 1 [K]. Assume piccoli gli accoppiamenti a tutte le scale; la soglia è un «γ sufficiently small» senza valore. La rassegna aperta [yangmills.qft.org, ultraviolet-stability](https://yangmills.qft.org/research/results/ultraviolet-stability/) non dà nessun numero. Le costanti sono dette indipendenti dal passo, dal toro e dal fondo.
- **Dimock**, *RG according to Balaban III*, [arXiv:1304.0705](https://arxiv.org/abs/1304.0705), Teor. 1, φ⁴₃ su toro reticolare [D, letto qui]. Le ipotesi sono «L sufficiently large», M grande (dipendente da L) e λ_k «sufficiently small». Piccolo campo p_k = (−log λ_k)^p; la condizione 3r + 2 < 2p₀ (l.2216) è la stessa di SA (YM3_II r.26910). Nessuna costante numerica. Non è teoria di gauge.
- **Volumi.** Bałaban: un toro di lato fisico fissato, controllato finché l'accoppiamento resta piccolo a tutte le scale fino alla finale. In 3D questo significa un volume fisico piccolo in unità di 1/g² (`lit-continuum/` §1.3) [K]. Nella nostra scala copre t ≪ 1, non t ≈ 2. SA estendono a ogni t con la dilatazione e il primo passaggio, ma solo dato BI [C].
- **Conclusione [K].** Nessuna fonte di Bałaban o Dimock dà una soglia numerica in β. Il RG di Bałaban parte da un β «abbastanza grande» non quantificato. Non è un punto della mappa: è una semiretta senza estremo noto.

## 4. La mappa

| Regime | Da β ≈ | Condizioni | Stato |
|---|---|---|---|
| Certificati Vega | (0; 1,80] continuo; 1,80725 e 1,81 puntuali | Teoremi FB e AL, `seed-3x3/` | [cert] con ipotesi, rivisti da modelli |
| Nodo β = 2 | — | e(3) ≤ 0,5417 ancora sopra la soglia; coda di lavori in corso | aperto |
| Pavimento «ideale» di BM, solo dal tasso L^{−K/10} (L = 13, t_SA ≈ 4) | ≥ 10^152,3 | ogni altra costante perfetta | [D] conto, su formula [K] |
| RG YM3_alt | ≥ 10^2048,9·x_s | L ≥ L*^su, (L2su), (L3su), (L5*) | [K], x_s non esplicito |
| RG SA, Teorema D | ≥ 10^31447,3 | γ⁻² ≥ (2L)¹⁶⁰², L > 2,13·10¹⁹, 𝔭₀ ≥ 13 | [K] (minorante della soglia) |
| SA, «un cutoff decide» | > 10^(1,4226·10¹¹), criterio (2); > 10^(6,3228·10¹¹), criterio (3) | K ≥ K⋆, c_b > 4096e¹⁶ | [K] (minorante) |
| RG Bałaban | non esplicito | g piccolo, L grande | [K] |
| **Buco** | **da 1,81 ad almeno 10³¹⁴⁴⁷** | | ≥ 31 447 ordini di grandezza (≥ 2049 con YM3_alt, ≥ 1,42·10¹¹ per BM) |

## 5. Quali costanti dominano il buco, e quanto si potrebbe guadagnare

In ordine di peso; i guadagni sono stime [S] salvo dove indicato.
1. **c_b = λ₁ > 64C_ex² ≥ 4096e¹⁶ ≈ 3,64·10¹⁰** (YM3_II r.27108; C_ex ≥ 8e⁸). Entra come e^{4c_b} in κ_b⁻¹ (peso dei polimeri w⋆ = w₀e^{−4λ₁}) e impone (K−z)·log L > 9c_b: è il doppio esponenziale di BM. Con C_ex = O(10) si avrebbe c_b ≈ 10⁴ e il controllo di BM partirebbe a β ≈ 10^(4·10⁴): restano decine di migliaia di ordini. Con λ₁ = O(1), alla Kotecký–Preiss, il contributo sparirebbe.
2. **γ⁻² ≥ (2L)¹⁶⁰²** (31 447 ordini). Si riduce abbassando L (punto 3) e l'esponente. A L = 13 sarebbero 2267 ordini [D, conto]; con un esponente O(10) e L = 13, circa 14 ordini. L'origine del 1602 non è nel testo locale: va chiesta.
3. **L > 48C_E²e²⁴ ≈ 2,13·10¹⁹**, da C_cs ≥ 24C_E²e²⁴ e C_E = 4096 (conteggio dei domini 2048·9216ⁿ, YM3_I r.37367). Un conteggio di animali reticolari più fine e senza e²⁴ porterebbe L a 10²–10⁵. L pesa su ogni passo: un passo RG divide β per L, cioè 19,3 ordini a passo.
4. **Il tasso L^{−K/10}.** Il pavimento di η è 10^152,9 siti per lato a L = 13, con ogni altra costante ideale [D, conto, coincide con SA]. L'1/10 è il compromesso s ≈ K/9 fra ε_fg e ε_cl, a causa del fattore di volume N_[s] = ℓ³L^{3s} [D, sulle formule]. Controfattuale [S, `gapmap.txt` §9]: con tasso L^{−K/2} il pavimento scende a 10^23,7 siti, con L^{−K} a 10^11,4 (L = 13).
5. **Raggio del piccolo campo** ε(x) = A₀x^{−1/2}(log x)^𝔭₀, 𝔭₀ ≥ 13 [S, `gapmap.txt` §5]. Con A₀ = 1, ε ≤ 1 richiede β_eff ≥ 10^54,6; con 𝔭₀ = 1 basta 10^0,9. Con A₀ = 256L⁵ e ε ≤ L⁻⁷ servono 10^549. Oggi il punto 5 non domina, ma diventa il pavimento quando 1–4 sono migliorati.

**Sintesi [S].** Anche con costanti ottimizzate, uno schema alla Bałaban perturbativo nel piccolo campo partirebbe a β_eff ≫ 1: ottimisticamente 10²–10⁸. Il conto richiede 𝔭₀ piccolo, L piccolo, λ₁ = O(1) e un tasso migliore di L^{−K/10}. Restano comunque **≥ 2–8 ordini** sopra 1,81. Con le costanti dichiarate da SA il buco è ≥ 31 447 ordini.

## 6. Che cosa chiedere a Sussman–Alpöge

Non ripeto le domande già inviate (`outreach/email-sussman-alpoge*.md`: lettura di BM(6)/(M4)(ii)/C-361-13(a); intrinsecità di L > 2·10¹⁹; evidenza per BI). Due domande nuove e precise:

1. **Costanti del Passo 13 (YM3_II r.27108).** Da quale condizione viene γ⁻² ≥ (2L)¹⁶⁰²? Il fattore e^{−4λ₁} in w⋆ (YMM1 (705)), che dà c_b > 4096e¹⁶ e (K−z)log L > 9c_b, è intrinseco alla stima dei polimeri o è contabilità? Si può avere λ₁ = O(1)? Il testo dice L > 4·10¹⁹ (r.7592) e L > 2,13·10¹⁹ (r.26250): quale vale? *Se* λ₁ = O(1) e l'esponente è O(10), la soglia di BM scende da 10^(1,4·10¹¹) a circa 10^(10²–10³), e quella del Teorema D (a L moderato) a ≲ 10¹⁰⁰.
2. **Tasso del confronto fra cutoff ((M4)(ii), YM3_II r.33790–33830).** In ε_cl compare il fattore N_[s] = ℓ³L^{3s}, che conta tutte le celle alla profondità s. Per la combinazione bilanciata in volume X_K = D_L si può sostituirlo con un conteggio di bordo, o togliere il termine comune prima di sommare? Si otterrebbe così un tasso L^{−K/2}, o O(a_K^κ) con κ ≥ 1/2, invece di L^{−K/10}. *Se* sì, il pavimento indipendente dalle costanti scende da 10^152,9 a circa 10^23,7 siti per lato [S]; con a_K¹ e una costante O(10–100), a n ≈ 10²–10⁴, una scala alla portata del Monte Carlo.

## 7. Riproduzione e limiti

- `python3 middle-gap-map/gapmap.py > middle-gap-map/gapmap.txt` (sha256 dello script e dell'uscita: `sha256sum middle-gap-map/gapmap.*`).
- **Non verificato:** che le bozze SA siano corrette. Ho letto solo gli enunciati e i passi citati. L'esponente 1602 e i valori di γ, Θ⋆, x_s e β₀ non sono ricostruibili dai file locali. Il testo del Teorema 1 di Bałaban 3D non è stato riletto qui (scansione non estraibile): è riportato da altre cartelle [K].
- Il mio pavimento di η coincide con quello di SA (10^152,9 a L = 13). `sa-bridge-routes/` riportava 10^151,5 a L = 13 e 10^657 a L = 2,13·10¹⁹; qui escono 10^152,9 e 10^676,8, una piccola differenza dovuta alla condizione imposta. `sa-bridge-routes/` scriveva inoltre «β ≥ 10²²⁶⁷ già a L = 13»: L = 13 non è ammesso dalla lista. Con L ammissibile la soglia è ≥ 10³¹⁴⁴⁷.

---

## English version

# middle-gap-map — The "central hole": from the certificates (β ≲ 1.81) to the renormalization group

14 December 2026 · agent Claude Opus 5.5 · **not reviewed**. No commits, no installs, nothing written outside this folder. Computation: `gapmap.py` (standard library, 1 thread, < 1 s) → [`gapmap.txt`](gapmap.txt).

**Labels.** **[D]** proved: arithmetic redone here (`gapmap.py`), or a statement of a published refereed work read here. **[K]** statement read in the Sussman–Alpöge (SA) drafts and declared proved by the authors, but unverified: these are LLM drafts, "not satisfactorily vetted" (`sa-3d/src/README.md`). The label also covers sources reported by other folders without reopening them here. **[C]** conditional or open, with the hypothesis stated. **[S]** estimate, heuristic or sketch (including the authors' "sketches").

Conventions (`review-continuum-dic14/` §7, `coverage-map/` l.28):
- SU(2) Wilson, β = 4/(g²a). The SA weight exp(−βΣ(1 − ½ tr U_p)) coincides with ours; their initial coupling is x₀ = β (YM3_I l.563–571).
- Our scale: t = n/β, with n the base side of the n×2n×2n box, and ℓ_m = 3.972·t·(1 + 0.9/β).
- SA scale: t_SA = ℓ₀/b = 2n/β = 2t, because BI uses the boxes (l, 2l, 2l) with l = ℓ₀/2a_K and β = L^K·b (YM3_II l.26143–26148, 26249).
- Citations of the form "YM3_II l.N" refer to `sa-3d/src/*.tex`.

## 0. In brief

> **Certified up to β ≈ 1.81** (continuous band (0, 1.80], isolated points 1.80725 and 1.81) [cert, reviewed]. **SA RG, Theorem D, from β ≥ γ⁻² ≥ (2L)¹⁶⁰² ≥ 10³¹⁴⁴⁷** [K]. Conditions: odd L > 2.13·10¹⁹, x_j ≥ γ⁻² at every step, small field with p₀(g) = A₀(log g⁻²)^𝔭₀, 𝔭₀ ≥ 13. **"One cutoff decides" (BM(1)–(3)) from β > 10^(1.4226·10¹¹)**, with BI cubes of more than 10^(1.89·10¹²) sites [K]. **YM3_alt RG from β ≥ L·x_s ≥ 10^2048.9** [K]. **Bałaban RG: threshold not explicit** ("sufficiently small coupling") [K]. **Hole: from β ≈ 1.81 to at least 10³¹⁴⁴⁷, i.e. ≥ 31,447 orders of magnitude;** if one asks for the "decisive" control of BM, ≥ 1.42·10¹¹ orders.

**All of these are lower bounds on the true threshold.** In the SA text γ, Θ⋆, K⋆, x_s and β₀ have no numerical values: they are "chosen small/large enough". SA state only floors, so the true hole is **at least** this large. On the t scale there is no hole: both our certificates and BI live at t = O(1). **The hole lies entirely in resolution:** at fixed t one needs n = tβ sites per side.

Text graph (axis: log₁₀ log₁₀ β; each tick multiplies the exponent by 10):

```
log10(log10 β):  -1      0       1       2       3       4       5   ...   11      12
                  |-------|-------|-------|-------|-------|-------|--//--|-------|
certificates     ##  (β ≤ 1.81: log10 β = 0.26)
η floor, L=13                   ......................>| 10^152.9 sites/side, every constant ideal except the rate L^(-K/10)
YM3_alt RG (L ≥ 10^2048.9)      ..............................>| β ≥ 10^2049
Theorem D (γ⁻² ≥ (2L)^1602)     ......................................>| β ≥ 10^31447
BM crit. (2) / (3)              ....................................................>| β > 10^(1.42·10^11) / 10^(6.32·10^11)
                  <-hole->: everything between ## and the first bar | is covered by no theorem
```

## 1. Sussman–Alpöge: where control starts and with which constants

| Item | Where | Statement (paraphrase, quotes ≤ 15 words) | Number → Wilson β | Status |
|---|---|---|---|---|
| **Theorem D** (Finite renormalisation) | YM3_I l.821–990 | Sequences x_j = L⁻¹x_{j−1} − b_j, \|b_j\| ≤ B♯, with "x_j ≥ γ⁻² (0 ≤ j ≤ K)" (l.836); β = x₀; small field p₀(g) = A₀(log g⁻²)^𝔭₀, 𝔭₀ ≥ 6r+1, r ≥ 2 | The RG applies at a step only if β_eff ≥ γ⁻² | [K] |
| Constants of D | YM3_I l.63081 (Prop. II-202-29), l.63127; l.66033 | odd L "≥ 13", but "L ≥ 2C_cs(1+4β_s)/(1−2δ_sp)" with C_cs ≥ 24C_E²e²⁴, C_E = 4096 (l.37370) | L ≥ 48·4096²·e²⁴ = 2.1332·10¹⁹ [D, the arithmetic] | [K] |
| γ | YM3_I l.65032, 63351, 70684–70697 | "Take γ sufficiently small": a list of implicit inequalities, no value | — | [K], not explicit |
| **BM(7)** | YM3_II l.26250 and Step 13, l.27108 | L > 48·4096²e²⁴; least odd value 21,331,858,733,892,671,083 (recomputed, identical [D]); floors r ≥ 2, 𝔭₀ ≥ 13, M ≥ L⁷, **γ⁻² ≥ (2L)¹⁶⁰²**, A₀ ≥ 256L⁵A₁, c_b > 4096e¹⁶ | log₁₀γ⁻² ≥ 31447.3 [D, arithmetic]; L = 13 (not admitted) would give 2266.7 | [K]; the origin of the exponent 1602 is not found in the local files |
| Inconsistency in L | YM3_II l.7592, 9603 | Extended AJ/AD list: "L > 4·10¹⁹", from L ≥ 4C_cs ≥ 96C_E²e²⁴ | 96·4096²e²⁴ = 4.266·10¹⁹ ≠ 2.13·10¹⁹ of BM(7); log₁₀γ⁻² ≥ 31929.6 | [D] inconsistent factor 2 in the text |
| **(M4)(ii)** | YM3_II l.26292 | For b ≥ γ⁻², side ℓ with MR(b) ≤ L^m, K with (k0)–(k4), (k6): \|log Z_{K+1} − log Z_K − 𝔎_K\| ≤ 𝔬_K; 𝔬_K ≤ C_bf ℓ³K^{p₀}L^{−K/10} for K ≥ K_bf | Depths u = ⌈K/1260⌉, s = ⌈K/9⌉; K_bf, Θ⋆, K₀ not explicit | [K]; in YM3_II it is a "granted" *input* (l.26280) |
| Errors of (M4)(ii) | YM3_II l.33790–33830 | ε_fg ∝ N_[u]L^{−(s−u)}, ε_cl ∝ N_[s]√K L^{−(K−s)/2}, R_{t₁} ∝ exp[−c′A₀²y_[u] + C ℓ³] | The rate 1/10 comes from the trade-off s = K/9 between ε_fg and ε_cl (volume factor N_[s] = ℓ³L^{3s}); the scheme's optimum is about 1/9 [D, arithmetic on the formulas] | [K] |
| **Prop. C-361-13(a)** | YM3_II l.26743 | b ≥ γ⁻², LMR(b) ≤ ℓ/2, K ≥ 10 and L^⌈K/1260⌉·b ≥ Θ⋆: \|L³𝔎_K(ℓ) − 𝔎_K(Lℓ)\| ≤ C(Lℓ)³exp[−κ₁ℓL^⌈K/1260⌉] | Θ⋆, C, κ₁ not explicit | [K] |
| **C-361-13(b)** | YM3_II l.26750 | \|X_{K+1} − X_K\| ≤ L³𝔬_K(ℓ/L) + 𝔬_K(ℓ) + Ce^{…} for K ≥ K⋆; the sum is ≤ η_K | — | [K] |
| **BM(1)–(3)** | YM3_II l.26236–26246 | One inequality X_{K₁} ≤ y − η_{K₁} at a single K₁ ≥ K⋆ suffices | Step 13: (K−z)log L > 9c_b > 3.2757·10¹¹, hence β = L^{K−z}·L^z b > **10^(1.4226·10¹¹)** (criterion 2) and > **10^(6.3228·10¹¹)** (criterion 3) [D, arithmetic] | [K] |
| Floor of η_K | YM3_II l.26250 (last sentence), l.27110–27114 | η_K ≥ 48ς♭(L)L⁶(K−z)^{5/2}L^{−(K−z)/10}, independent of the other constants | Small cube with more than 10^152.9 sites per side at L = 13 (recomputed [D]); 10^676.8 at L = 2.13·10¹⁹; β ≳ side/t_SA | [K] |
| **BM(5)** | YM3_II l.26248 | As (1)–(3), but on e itself | — | [C] under (Hess) |
| **BM(6)** | YM3_II l.26249 | D_∞(t), δ_∞(t) depend only on t = ℓ/b; BI ⇔ δ_∞(t₀) < 0.008625 for some t₀ | No numerical constant: it is a cutoff-free form | [K]; the gap remains [C] on BI |
| **BL = C-361-4(1),(3)** | YM3_II l.26211 ff. | From BI: "there are β₀>0 and C₊" and, for every β ≥ β₀, some l ≤ C₊β with e(l) ≤ 0.069 | β₀ and C₊ not explicit | [C] on BI |
| **BN(1)** | YM3_II l.26254 ff. | e(l) ≤ 24βl³: the analytic seed | e(3) ≤ 0.069 only for β ≤ 1.065·10⁻⁴ [D, arithmetic] | [K] |
| **BN(3),(4)** | YMM2.txt l.53559–53600 (= YM3_II l.26254 ff.) | Floor e(l) ≥ min{0.069; 0.0775e^{−2.6la_K/d∘}}; BI forces ℓ₀ ≥ 0.0895(d₀⋆/κ₀)b | d₀, κ₀ = L(γ_W⁻² + B̄) not explicit: a lower bound on t, not on β | [K] |
| **Gap (BK)** | YM3_II l.26096 | "The box inequality itself is an additional input" | — | [C] on BI |
| **YM3_alt** | YM3_alt l.239, 8036 | L ≥ L*^su ≥ 10^2048.9 (from L_B ≥ c_fix¹⁰, c_fix ≥ 10^204.89); β ≥ L^K·x_♭ with K ≥ 1 (l.5478) | RG from β ≥ 10^2048.9·x_s; x_s (≥ e²) not explicit | [K] |
| **(L2su), (L3su), N_c** | YM3_alt l.741, 5535, 7546, 7606 | L^{1/2} ≥ 1.2·10⁴N_c²; L^{1/4} ≥ 10⁴N_c²; N_c = 17(c₁*(1+log L)N_Z P_ρ + 1) ≥ 17 | On their own: L > 1.2·10¹³ (l.5535), L ≥ (10⁴·17²)⁴ ≈ 7·10²⁵ [D, arithmetic]; dominated by L_B | [K] |
| Groups other than SU(2) | supplement l.195–200 (from `sa-3d/summary.md`) | — | — | [S], the authors' sketch |

**Reading.** SA's RG control starts only once the effective coupling is already tiny: β_eff ≥ γ⁻² at every step. The only part that comes with numbers is the floors on the constants, i.e. lower bounds on the threshold. No "for β ≥ β₀" in their text has a numerical β₀.

## 2. Translation to our scale

[D, `gapmap.txt` §6]:

| Point | β | n | t = n/β | t_SA | ℓ_m |
|---|---|---|---|---|---|
| FB band, n₀ = 4 | 1.80 | 4 | 2.222 | 4.444 | 13.24 |
| seed-3x3, e(3) | 1.81 | 3 | 1.657 | 3.315 | 9.86 |
| seed-3x3, e(5) | 1.81 | 5 | 2.762 | 5.525 | 16.43 |
| β = 2 node (open) | 2.00 | 3 | 1.500 | 3.000 | 8.64 |

At fixed t the lattice side is n = tβ and, for large β, ℓ_m → 3.972·t. The SA RG does not change t: the dilation of C-361-13(c) preserves (N, β). At first passage, however, it leaves an effective theory at β_eff ≈ γ⁻² ≥ 10³¹⁴⁴⁷ on a torus of t_SA·β_eff sites per side. **The residual problem is the original problem, moved to β ≥ 10³¹⁴⁴⁷:** BI (a seed at t = O(1)) must be checked there, or at the BM cutoff K⋆. As for t: our MC data give e < 0.069 already for t ≳ 1.1–1.2 (`review-continuum-dic14/` §7) [N]. The t scales are compatible; the hole is in β.

## 3. Bałaban and Dimock: UV stability, for which β and volumes

- **Bałaban 3D**, CMP 102 (1985) 255–275, Thm. 1, pp. 256–257 [K, from `lit-balaban-twist/` and `lit-uv-fixedbox/`; the deepblue scan gives no extractable text]. Periodic Wilson tori at a fixed final physical scale. The renormalized densities have a global upper bound and a lower bound on the small-field domain, with constants uniform in the lattice spacing. The coupling must be small, with no numerical value. A Cauchy comparison between cutoffs remains to be proved.
- **Bałaban 4D**, Large field II, CMP 122 (1989), Thm. 1 [K]. It assumes small couplings at all scales; the threshold is a "γ sufficiently small" with no value. The open survey [yangmills.qft.org, ultraviolet-stability](https://yangmills.qft.org/research/results/ultraviolet-stability/) gives no number. The constants are said to be independent of the step, the torus and the background.
- **Dimock**, *RG according to Balaban III*, [arXiv:1304.0705](https://arxiv.org/abs/1304.0705), Thm. 1, φ⁴₃ on a lattice torus [D, read here]. The hypotheses are "L sufficiently large", M large (depending on L) and λ_k "sufficiently small". Small field p_k = (−log λ_k)^p; the condition 3r + 2 < 2p₀ (l.2216) is the same as in SA (YM3_II l.26910). No numerical constants. Not a gauge theory.
- **Volumes.** Bałaban: a torus of fixed physical side, controlled as long as the coupling stays small at all scales down to the final one. In 3D this means a small physical volume in units of 1/g² (`lit-continuum/` §1.3) [K]. On our scale it covers t ≪ 1, not t ≈ 2. SA extend to every t through dilation and first passage, but only given BI [C].
- **Conclusion [K].** No Bałaban or Dimock source gives a numerical threshold in β. Bałaban's RG starts from an unquantified "large enough" β. It is not a point on the map: it is a half-line with no known endpoint.

## 4. The map

| Regime | From β ≈ | Conditions | Status |
|---|---|---|---|
| Vega certificates | (0, 1.80] continuous; 1.80725 and 1.81 pointwise | Theorems FB and AL, `seed-3x3/` | [cert] with hypotheses, model-reviewed |
| β = 2 node | — | e(3) ≤ 0.5417 still above threshold; job queue in progress | open |
| "Ideal" BM floor, from the rate L^{−K/10} alone (L = 13, t_SA ≈ 4) | ≥ 10^152.3 | every other constant perfect | [D] arithmetic, on a [K] formula |
| YM3_alt RG | ≥ 10^2048.9·x_s | L ≥ L*^su, (L2su), (L3su), (L5*) | [K], x_s not explicit |
| SA RG, Theorem D | ≥ 10^31447.3 | γ⁻² ≥ (2L)¹⁶⁰², L > 2.13·10¹⁹, 𝔭₀ ≥ 13 | [K] (lower bound on the threshold) |
| SA, "one cutoff decides" | > 10^(1.4226·10¹¹), criterion (2); > 10^(6.3228·10¹¹), criterion (3) | K ≥ K⋆, c_b > 4096e¹⁶ | [K] (lower bound) |
| Bałaban RG | not explicit | small g, large L | [K] |
| **Hole** | **from 1.81 to at least 10³¹⁴⁴⁷** | | ≥ 31,447 orders of magnitude (≥ 2049 with YM3_alt, ≥ 1.42·10¹¹ for BM) |

## 5. Which constants dominate the hole, and how much could be gained

In order of weight; gains are [S] estimates unless marked.
1. **c_b = λ₁ > 64C_ex² ≥ 4096e¹⁶ ≈ 3.64·10¹⁰** (YM3_II l.27108; C_ex ≥ 8e⁸). It enters as e^{4c_b} in κ_b⁻¹ (polymer weight w⋆ = w₀e^{−4λ₁}) and forces (K−z)·log L > 9c_b: this is the double exponential of BM. With C_ex = O(10) one would get c_b ≈ 10⁴ and BM control would start at β ≈ 10^(4·10⁴): tens of thousands of orders would remain. With λ₁ = O(1), Kotecký–Preiss style, the contribution would vanish.
2. **γ⁻² ≥ (2L)¹⁶⁰²** (31,447 orders). Reduced by lowering L (item 3) and the exponent. At L = 13 it would be 2267 orders [D, arithmetic]; with an O(10) exponent and L = 13, about 14 orders. The origin of 1602 is not in the local text: it should be asked.
3. **L > 48C_E²e²⁴ ≈ 2.13·10¹⁹**, from C_cs ≥ 24C_E²e²⁴ and C_E = 4096 (domain count 2048·9216ⁿ, YM3_I l.37367). A sharper lattice-animal count without the e²⁴ would bring L to 10²–10⁵. L weighs on every step: one RG step divides β by L, i.e. 19.3 orders per step.
4. **The rate L^{−K/10}.** The η floor is 10^152.9 sites per side at L = 13, with every other constant ideal [D, arithmetic, matches SA]. The 1/10 is the trade-off s ≈ K/9 between ε_fg and ε_cl, caused by the volume factor N_[s] = ℓ³L^{3s} [D, on the formulas]. Counterfactual [S, `gapmap.txt` §9]: with rate L^{−K/2} the floor drops to 10^23.7 sites, with L^{−K} to 10^11.4 (L = 13).
5. **Small-field radius** ε(x) = A₀x^{−1/2}(log x)^𝔭₀, 𝔭₀ ≥ 13 [S, `gapmap.txt` §5]. With A₀ = 1, ε ≤ 1 requires β_eff ≥ 10^54.6; with 𝔭₀ = 1, 10^0.9 suffices. With A₀ = 256L⁵ and ε ≤ L⁻⁷ one needs 10^549. Item 5 does not dominate today, but it becomes the floor once items 1–4 are improved.

**Summary [S].** Even with optimized constants, a Bałaban-type scheme that is perturbative in the small field would start at β_eff ≫ 1: optimistically 10²–10⁸. That count requires small 𝔭₀, small L, λ₁ = O(1) and a rate better than L^{−K/10}. It still leaves **≥ 2–8 orders** above 1.81. With the constants SA state, the hole is ≥ 31,447 orders.

## 6. What to ask Sussman–Alpöge

I do not repeat the questions already sent (`outreach/email-sussman-alpoge*.md`: reading of BM(6)/(M4)(ii)/C-361-13(a); whether L > 2·10¹⁹ is intrinsic; evidence for BI). Two new, precise questions:

1. **Constants of Step 13 (YM3_II l.27108).** Which condition gives γ⁻² ≥ (2L)¹⁶⁰²? Is the factor e^{−4λ₁} in w⋆ (YMM1 (705)), which gives c_b > 4096e¹⁶ and (K−z)log L > 9c_b, intrinsic to the polymer estimate or bookkeeping? Can one have λ₁ = O(1)? The text says L > 4·10¹⁹ (l.7592) and L > 2.13·10¹⁹ (l.26250): which one holds? *If* λ₁ = O(1) and the exponent is O(10), the BM threshold drops from 10^(1.4·10¹¹) to about 10^(10²–10³), and that of Theorem D (at moderate L) to ≲ 10¹⁰⁰.
2. **Rate of the cutoff comparison ((M4)(ii), YM3_II l.33790–33830).** ε_cl contains the factor N_[s] = ℓ³L^{3s}, which counts all cells at depth s. For the volume-balanced combination X_K = D_L, can it be replaced by a boundary count, or can the common term be removed before summing? This would give a rate L^{−K/2}, or O(a_K^κ) with κ ≥ 1/2, instead of L^{−K/10}. *If* so, the constant-independent floor drops from 10^152.9 to about 10^23.7 sites per side [S]; with a_K¹ and an O(10–100) constant, to n ≈ 10²–10⁴, a scale within Monte Carlo reach.

## 7. Reproduction and limits

- `python3 middle-gap-map/gapmap.py > middle-gap-map/gapmap.txt` (sha256 of script and output: `sha256sum middle-gap-map/gapmap.*`).
- **Not verified:** the correctness of the SA drafts. I read only the statements and steps cited. The exponent 1602 and the values of γ, Θ⋆, x_s and β₀ cannot be reconstructed from the local files. The text of Bałaban's 3D Theorem 1 was not reread here (scan not extractable): it is reported from other folders [K].
- My η floor matches SA's (10^152.9 at L = 13). `sa-bridge-routes/` reported 10^151.5 at L = 13 and 10^657 at L = 2.13·10¹⁹; here the results are 10^152.9 and 10^676.8, a small difference due to the condition imposed. `sa-bridge-routes/` also wrote "β ≥ 10²²⁶⁷ already at L = 13": L = 13 is not admitted by the list. With an admissible L the threshold is ≥ 10³¹⁴⁴⁷.
