# full-band — gap reticolare per ogni β ∈ (0; 1,80]: piano, forte accoppiamento, certificato del tratto intermedio

> **Nota del referee (RFB, GPT, 12 dic): corretto con correzioni, certificato con ipotesi** (`review-full-band/`; fasi `audit.py arithmetic` e `tail` rieseguite dal coordinatore: identiche). Il criterio vale per entrambi i semi (n₀ = 2, 4); i tre tratti si raccordano senza buchi. Per M ≥ 4: m_M > 0,0765 su (0; 1,80], > 0,3144 su [0,50; 1,425]; limite periodico nelle finestre di V∞ e vuoto OS unico. Dimostrato a mano Δ(2) ≤ 72β² + 1,5β⁴. **Correzioni:** va corretto il verso della disuguaglianza attribuita ad Amos (fonte verificata); la coda del denominatore di Rayleigh va arrotondata per eccesso (ricalcolata: stessi 1442 intervalli); citare il Cor. R per i due minoranti più forti della fascia alta. Riprodotte tutte le 58 celle, l'ancora a β = 0,80 e un punto fuori griglia (1,2125); le 33 celle della fascia alta controllate sui log archiviati, sotto H2–H5. In attesa del referee RSR su `seed-reimpl/`.

> **Referee note (RFB, GPT, 12 Dec): correct with corrections, certified with hypotheses** (audit phases rerun: identical). Criterion valid for both seeds; three stretches overlap without gaps; m_M > 0.0765 on (0, 1.80]. Corrections: direction of the Amos inequality; Rayleigh-denominator tail rounded up (same 1442 intervals); cite Cor. R. All 58 cells, the β = 0.80 anchor and an off-grid point reproduced. Awaiting RSR on `seed-reimpl/`.


*English version below: [English version](#english-version).*

Agente: Claude (Fable 5.2), 12 dicembre 2026. Scritto solo in `full-band/`; nessun commit; nessuna installazione; **nessun calcolo sul
workstation**; solo portatile, processi a 1 thread sotto `nice -n 10`, ciascuno < 5 min (di norma ≤ 4 insieme; per alcune decine di secondi
ne è girato un quinto, leggero). Stato di review: **non rivisto** (né da un referee di altro modello né da un umano).

Etichette: **[D]** dimostrato (qui o nell'articolo `paper-2026/`); **[cert]** certificato con ipotesi (aritmetica rigorosa, ipotesi in §5);
**[N]** numerico; **[S]** stima; **[K]** letto in una fonte (qui: `lit-gap-3d/README.md`, non riaperta). Maggioranti arrotondati per eccesso,
margini e minoranti per difetto. Modello: SU(2), azione di Wilson, peso exp(β/2 · tr U_p), toro periodico 3D, come nell'articolo.

## 0. Esito in breve

- **Il buco fra il forte accoppiamento e β = 1,50 si chiude, e si chiude con poco calcolo** (≈ 3,4 ore-core sul portatile). Per ogni
  β ∈ (0; 1,50] c'è ora una cella chiusa con un seme certificato sotto soglia **[cert, non rivisto]**:
  - **(0; 0,70]**: seme a taglia n₀ = 2, Δ(2; β) < 1/20 (anzi < 0,031 su (0; 0,60]), 18 celle; qui non serve la mappa FF;
  - **[0,50; 1,50]**: seme a taglia n₀ = 4 con lo stesso criterio dell'articolo (mappa FF stretta), 40 celle larghe 0,025;
    Δ(4; β) ≤ 0,009670890603 < δ_s su [0,50; 1,425] e ≤ 0,016781039253 < 0,031 su [1,425; 1,50].
- Insieme alle 33 celle dell'articolo su [1,50; 1,80] questo dà l'enunciato del §6: **gap della matrice di trasferimento uniforme nel
  volume e vuoto unico per ogni β ∈ (0; 1,80]**, con gap > 0,0765 (anzi > 0,153 fino a 1,76) per ogni fetta quadrata di lato M ≥ 4.
- **Che cosa NON è:** non è un teorema dimostrato a mano né verificato da terzi. È un certificato al calcolatore, con le ipotesi del §5
  (fra cui la reimplementazione `seed-reimpl/`, mai rivista, e il codice nuovo di questa cartella). Riguarda il reticolo a β fissato,
  non il limite del continuo (β → ∞), che resta aperto. Prima di dichiararlo serve un referee di un altro modello.

## 1. Il piano dimostrativo

**1.1 Il criterio è lo stesso su tutto (0; 1,80] [D].** Il lemma di raddoppio dell'articolo (Lemma 3.3, `lem:ordinary`) è enunciato per
ogni taglia del seme n₀ ≥ 1 e a β fissato qualunque: Δ(n₀) ≤ ε₀ ≤ δ_s dà m_M > n₀⁻¹ log[1/(Cε₀)], Δ(n₀) ≤ 0,031 dà m_M > (2n₀)⁻¹ log(500/147),
Δ(n₀) ≤ 0,050 dà m_M > (4n₀)⁻¹ log(500/147), per ogni fetta quadrata M ≥ n₀ (C = 147/5, δ_s = log(98/97)). Ho controllato che n₀ sia
libero anche: nella formalizzazione Lean (`lean-pilot/`, `first_row_gap`: «n₀ ≥ 1»); nel Teorema FF («Fix n ≥ 1»); nei Corollari
V∞ e R e nel Teorema OS (enunciati per n₀ o m generici). Quindi **non serve un criterio diverso a forte accoppiamento**: basta un seme
più piccolo. La soglia 0,0554 di `lean-pilot/` non serve.

**1.2 Tre tratti, due sovrapposizioni.**

| Tratto | Seme | Come si maggiora | Celle | Dove |
|---|---|---|---|---|
| (0; 0,70] | Δ(2) = 8B(2,2,2) − B(4,4,4) | direttamente: Δ(2) ≤ 8 log Ẑ₂₂₂ (Lemma 1) | 18 | §2 |
| [0,50; 1,50] | Δ(4) | mappa FF stretta con n = 2 (tori di lato ≤ 4), catena di `seed-reimpl/` | 40 | §3 |
| [1,50; 1,80] | Δ(4) | articolo `paper-2026/` (33 celle, ipotesi H2–H5) | 33 | articolo |

Le celle sono intervalli **chiusi** contigui; i tratti si sovrappongono su [0,50; 0,70] e nel punto 1,50, quindi non ci sono buchi.
In una sovrapposizione si usa il seme che dà il minorante migliore. Perché non basta n₀ = 2 ovunque: il valore vero di Δ(2) supera 1/20
già verso β ≈ 0,73 (piani di spin ½ che avvolgono il toro, ≈ 48 r₁⁴) **[N]**. Perché non serve n₀ = 3: la mappa FF con n = 2 funziona già
da β = 0,5 con margini enormi.

**1.3 Passaggio dai punti alle celle [D].** Come in `band-grid*/`: convessità in β dei logaritmi delle funzioni di partizione «grezze»
(corde per i maggioranti, secanti esterne per i minoranti), più tre fatti elementari nuovi (Lemma 1, F0, F3 qui sotto).

## 2. Forte accoppiamento: seme n₀ = 2 su (0; 0,70]

Notazione: Ẑ = Z/c₀^{3V}, c₀(β) = 2I₁(β)/β, r_n = I_{n+1}(β)/I₁(β); B = log Z; Δ non dipende dalla normalizzazione.

**Lemma 1 [D].** Ẑ(4,4,4) ≥ 1 per ogni β > 0. Quindi **Δ(2; β) ≤ 8 log Ẑ(2,2,2; β)**.
*Dimostrazione.* Ẑ(4,4,4) = Tr T⁴ con T = D^{1/2}WD^{1/2} ≥ 0 sulla fetta 4×4 (articolo, §2.2). La rete di spin banale Ω (funzione
costante 1) ha DΩ = Ω e ⟨Ω, TΩ⟩ = ∫∏_p ŵ(U_p) = Σ_n r_n¹⁶ ≥ 1 (formula di incollamento 2D sul toro 4×4; il termine n = 0 vale 1,
gli altri sono ≥ 0). Dunque λ₀(T) ≥ 1 e Tr T⁴ ≥ λ₀⁴ ≥ 1. ∎

**Lemma 2 (cella) [D].** Sia B_raw(β) = log ∫ e^{βS} dHaar sul toro 2³ (24 placchette): è convessa, B_raw(0) = 0, e
log Ẑ₂₂₂ = B_raw − 24 log c₀. Inoltre log c₀ è convessa con derivata r₁ ≥ 0 (**F0**: c₀ è una funzione generatrice di momenti;
(I₁(β)/β)′ = I₂(β)/β). Allora per t ∈ [s, s′] ⊂ [a, b]:
Δ(2; t) ≤ 8 [ corda_{a,b}(U)(t) − 24 (log c₀(s) + r₁(s)(t − s)) ],
dove U_a, U_b sono maggioranti di B_raw in a, b (U₀ = 0 esatto). Il membro destro è affine in t: il massimo sul pezzo è a un estremo.

**Calcolo [cert].** Ẑ₂₂₂ ≤ Σ_e Tr(P_e T₀²)⁺ sulla fetta 2×2 (`code/twobytwo.py`, copia di `seed-reimpl/` con β come parametro),
a 18 punti; `cells_n2.py` (razionali esatti, 32 pezzi per cella) → `out/cells_n2.log`:

| Celle | max del maggiorante di sup Δ(2) | soglia | margine ≥ | gap per ogni M ≥ 2 |
|---|---|---|---|---|
| (0; 0,05], [0,05; 0,10], …, [0,45; 0,50] (10 celle da 0,05) | 0,024798784190 | 0,031 | 0,006201215810 | m_M > 0,306 |
| [0,50; 0,525], …, [0,575; 0,60] (4 celle da 0,025) | 0,027604196120 | 0,031 | 0,003395803880 | m_M > 0,306 |
| [0,60; 0,625], [0,625; 0,65], [0,65; 0,675] | 0,043085532712 | 0,050 | 0,006914467288 | m_M > 0,153 |
| [0,675; 0,70] | 0,049685635107 | 0,050 | 0,000314364893 | m_M > 0,153 |

Il maggiorante delle celle basse (≈ 0,015) è quasi tutto errore di corda (≈ 6·(larghezza)²): i valori puntuali sono piccolissimi,
p. es. 8 log Ẑ₂₂₂ ≤ 1,172364·10⁻⁶ a β = 0,05 e ≤ 0,012210309840 a β = 0,5 **[cert]**. L'ultima cella ha margine sottile ma è coperta
anche dal §3.

**Proposizione SC (senza calcolatore) [D, con la disuguaglianza di Finner citata a memoria].** Ogni link sta in 4 placchette, quindi
(Hölder generalizzato di Finner 1992) Z_raw(2,2,2) ≤ (∫e^{2β tr U})^{24/4} = c₀(4β)⁶ ≤ e^{12β²}; con log c₀ ≥ β²/8 − β⁴/128 e il Lemma 1:
**Δ(2; β) ≤ 72β² + (3/2)β⁴** per ogni β > 0. Quindi Δ(2) < 1/20 per β ≤ 0,0263 e Δ(2) < δ_s per β ≤ 0,0119, dove
m_M > ½ log[1/(C(72β² + 1,5β⁴))] → ∞ per β → 0. È grossolana (ai punti della griglia il valore certificato è < 0,8 % di questo
maggiorante **[N]**) e **non entra nel certificato**: serve solo a mostrare che l'estremo β → 0 si controlla anche a mano.

**Risposta alla domanda 2 (quale risultato copre (0; β₀]).** Dalla letteratura **[K]**: Osterwalder–Seiler/Seiler danno il gap a β
«abbastanza piccolo» senza soglia numerica; Shen–Zhu–Zhu (β < 1/8) danno il gap del generatore di Langevin, non della matrice di
trasferimento; Cao–Nissim–Sheffield (β < 1/4) danno la **legge d'area** per rettangoli sui tori, non un limite su λ₁/λ₀ in tutto lo
spazio fisico (un gap non ne segue senza un argomento ulteriore); i preprint non riferiti citati nell'articolo danno
β < artanh(1/14) ≈ 0,0716 (gap di trasferimento) e β < 4/7 (gap in una gauge a foresta). **Nessuno serve:** il seme n₀ = 2 dà in proprio
β₀ = 0,0263 a mano **[D]** e β₀ = 0,70 al calcolatore **[cert]**, con le stesse conclusioni dell'articolo (gap su tutto lo spazio fisico,
tutti i settori elettrici, limite periodico, vuoto unico). I Teoremi L/U di `lemma-P-3d/` e `coarse-cert/` riguardano δ e W (rapporti di
twist), non Δ: qui non servono; `coarse-cert/` è usato solo come confronto (§5).

## 3. Tratto intermedio: seme n₀ = 4 su [0,50; 1,50]

**Catena (quella di `seed-reimpl/chain.py`, [D] nelle sue disuguaglianze).** Teorema FF con n = 2: Δ(4) ≤ 4a + 2b + c + 8 log(1+R₂),
funzione monotona di nove ingressi (x̂, ŷ, ẑ, r₀…r₄, R₂) che si ricavano da: Tr(P₀₀T_m²), Tr(P₀₀T_m⁴) (m = 0, 1) e maggioranti delle
tracce cariche Tr(P_eT_m²) sulla fetta 2×2; minoranti di λ₀(T_m) sulla fetta 4×4 (quoziente di Rayleigh di uno stato prodotto g).
Non servono né la fetta 4×2 né tori di lato 8.

**Valori puntuali [cert]** (`out/chain_b*.log`; a β = 1,5 l'uscita è identica riga per riga a `seed-reimpl/chain.log`):

| β | 0,50 | 0,65 | 0,80 | 1,00 | 1,10 | 1,20 | 1,30 | 1,40 | 1,50 |
|---|---|---|---|---|---|---|---|---|---|
| Δ(4) ≤ | 1·10⁻⁹ | 3,9·10⁻⁸ | 8,84·10⁻⁷ | 2,3843·10⁻⁵ | 9,4673·10⁻⁵ | 3,28696·10⁻⁴ | 0,001023188 | 0,002917134 | 0,007767879 |
| ẑ ≤ | 4,823·10⁻⁶ | 3,6403·10⁻⁵ | 1,74702·10⁻⁴ | 9,03389·10⁻⁴ | 0,001793085 | 0,003321436 | 0,005809044 | 0,009683229 | 0,015507458 |

Come previsto, a β più piccolo il seme è **molto** più facile: il tetto FF scende di sette ordini di grandezza fra 1,5 e 0,5.
(Per confronto, Δ(2) diretto vale ≤ 0,0113 a 0,5 ma già ≤ 0,071 a 0,8 e ≤ 0,84 a 1,5: n₀ = 2 non basta oltre ≈ 0,7.)

**Dai punti alle celle [D].** Su un pezzo [s, s′] di una cella [a, b] fra due punti consecutivi della griglia (passo 0,025):
- **F1** (fatto 1 dell'articolo, §6.5): per f = Tr(P₀₀T_m^t), f_raw = c₀^{3V}f è somma di funzioni di partizione twistate ∫e^{βS_z}, quindi
  log-convessa, e non decrescente (derivata nulla in β = 0). Maggiorante: corda dei maggioranti in a, b. Minorante: la migliore fra la
  secante esterna sinistra (valida per β ≥ a), la destra (valida per β ≤ b) e la monotonia. La normalizzazione si toglie con F0
  (tangente di log c₀ da sotto, corda da sopra).
- **F2** (fatto 2 dell'articolo, [D] là, rivisto in `review-band-grid-2*/`): per le tracce cariche a bit magnetico fissato,
  φ = log Tr(P_eT_m²) + 24 log c₀ + 8β è convessa in log β; uso solo φ ≤ max(φ(a), φ(b)) sulla cella. È grossolano (fattore ≤ 1,4) ma le
  tracce cariche entrano al quadrato e non contano.
- **F3** (nuovo): per uno stato di prova g **fissato**, λ₀(T_m; β) ≥ num(β)/den(β) con num(β) = Σ_s d_s(β) E_g[φ_s]² e
  den(β) = ∫∏_p g_p²/ŵ_β. I quadrati E_g[φ_s]² non dipendono da β; d_s(β) = ∏ r_{n_ℓ}(β) è non decrescente (r_n cresce con β: segue
  dalla disuguaglianza di Amos I_{ν+1}/I_ν ≤ x/(ν+½+√(x²+(ν+3/2)²)), **citata a memoria**; controllata numericamente per n ≤ 12);
  den = c₀¹⁶·∫G e^{−βS} è log-convessa. Quindi **λ₀(T_m; β) ≥ num(s)⁻/max(den(s)⁺, den(s′)⁺) per ogni β ∈ [s, s′]**.
  Gli stati di prova sono 81, uno ogni 0,0125: 11 ottimizzati (`fourbyfour.py`) e 70 interpolati linearmente (qualunque g è lecito).
- Ogni maggiorante/minorante è affine sul pezzo; la mappa FF è monotona e si valuta ai maggioranti; 8 pezzi per cella.

**Celle [cert]** (`cells_ff.py` → `out/cells_ff.log`, 40 celle, tutte passano; 68 s):

| Tratto (celle da 0,025) | max del maggiorante di sup Δ(4) | soglia | margine minimo ≥ | gap per ogni M ≥ 4 (minimo sul tratto) |
|---|---|---|---|---|
| [0,50; 1,00] (20 celle) | 0,000898586212 | δ_s | 0,009357913955 | m_M > 0,9084 |
| [1,00; 1,20] (8) | 0,002222392540 | δ_s | 0,008034107628 | m_M > 0,6820 |
| [1,20; 1,40] (8) | 0,008085995469 | δ_s | 0,002170504698 | m_M > 0,3591 |
| [1,40; 1,425] (1) | 0,009670890603 | δ_s | 0,000585609565 | m_M > 0,3144 |
| [1,425; 1,50] (3) | 0,016781039253 | 0,031 | 0,014218960747 | m_M > 0,1530 |

Il maggiorante sulle celle (≈ 5·10⁻⁴ anche dove il valore puntuale è 10⁻⁹) è quasi tutto errore di interpolazione (corda: ≈ 12·h²/8 sui
logaritmi, moltiplicato per 4 in ẑ): una griglia più fitta lo abbassa a piacere, ma non serve per le soglie.

## 4. Costi (domanda 3) e che cosa servirebbe sul workstation

| Voce | Quantità | Tempo misurato [N] |
|---|---|---|
| fetta 2×2 (`twobytwo.py`, E ≤ 8, N = 10) | 51 punti di griglia + 3 di controllo | 8067 s + ≈ 480 s (≈ 2 min 38 s l'uno, < 200 MB) |
| fetta 4×4, stato ottimizzato (`fourbyfour.py`) | 11 | 871 s |
| quadrati di Rayleigh (`ray44.py`) | 81 stati di prova | ≈ 45 min |
| celle (`cells_n2.py`, `cells_ff.py`) e catene | 58 celle | ≈ 1,5 min |
| **Totale** | | **≈ 3,4 ore-core sul portatile** |

**Sul workstation non serve nulla per il certificato.** Dopo il 15 dic sarebbero utili, per la solidità **[S]**: (a) riesecuzione integrale
(`run_all.sh`, ≈ 10 min con 32 thread); (b) robustezza a N = 12 e E ≤ 10 in una decina di punti (≈ 5 ore-core); (c) i test di
`seed-reimpl/tests/` (≈ 1 ora-core); (d) un confronto con la pipeline dell'articolo (kernel CFF4/E10, ipotesi diverse) in ≈ 10 punti
di [0,5; 1,5] (≈ 1 ora-core a punto); (e) facoltativo: griglia a passo 0,0125 (altri 80 punti, ≈ 3,5 ore-core) per portare tutte le
celle sotto δ_s e alzare i minoranti del gap. In tutto ≲ 25 ore-core.

## 5. Ipotesi, controlli, che cosa NON è verificato

**Ipotesi del certificato nuovo (β ≤ 1,50).**
- (I1) IEEE-754 binary64 con arrotondamento al più vicino per le operazioni elementari di Python/numpy e `math.fsum`, allargate di un ulp
  verso l'esterno (nessuna BLAS); (I2) la formula di inserzione 2D e i prodotti di reti di spin di `seed-reimpl/amplitudes.py`
  (derivati a mano e verificati su sottogruppi finiti in `seed-reimpl/tests/`, non dimostrati per esteso là); (I3) i teoremi dimostrati
  dell'articolo (identità twist–traccia, lemma dei blocchi, Teorema FF, lemma di raddoppio, fatti 1–2 di §6.5).
- (N1) correttezza del codice di `seed-reimpl/` (**mai rivisto**) e del codice nuovo (`cells_n2.py`, `cells_ff.py`, `ray44.py`,
  modifiche minime a `twobytwo.py`, `fourbyfour.py`, `chain.py`: solo β come parametro e i percorsi dei file); (N2) la disuguaglianza
  di Amos (letteratura, citata a memoria); la mappa FF è `review-opus/ff_map_check.py` (copia in `code/`).
- Il tratto [1,50; 1,80] eredita le ipotesi (H2)–(H5) dell'articolo.

**Controlli fatti (nessuno è una dimostrazione).**
- A β = 1,5 la catena riproduce `seed-reimpl/chain.log` riga per riga (Δ(4) ≤ 0,007767879) **[cert]**.
- Sviluppo di forte accoppiamento indipendente **[N]** (`check_sc.py`): Ẑ₂₂₂ − 1 ≈ 6r₁⁴ + 32r₁⁶ + 6r₂⁴; a β = 0,05 dà 1,465454·10⁻⁷ contro
  l'intervallo certificato [1,465454; 1,465455]·10⁻⁷; lo scarto cresce come r₁⁸ (0,5 % a β = 0,5).
- Interpolazione **[N]** (`check_interp.py`): a tre β fuori griglia (0,6125; 1,2125; 1,4875) gli intervalli interpolati contengono o
  intersecano quelli puntuali indipendenti, per tutte le 10 quantità.
- Fatti analitici **[N]** (`check_facts.py`): r_n crescente, (log c₀)′ = r₁, convessità sulla griglia, F2 sulla griglia.
- Confronto con `coarse-cert/` **[N]**: dai miei dati a β = 0,6125, 1 − Z_mag/Z₀ sul cubo 2³ ≈ 0,002088, coerente con l'intervallo
  certificato là a β = 0,6129, [0,002078; 0,002108] (che però usa la stessa libreria `seed-reimpl/`).
- Monte Carlo: nessuno nuovo. A β = 1,5 il valore MC dell'articolo della mappa FF (0,00013) sta sotto il tetto.

**Non verificato / limiti.**
- Nessun referee, né di modelli né umano, su questa cartella; `seed-reimpl/` stessa non è mai stata rivista. È il punto debole principale.
- I certificati valgono per ogni β delle celle **solo** tramite F0–F3 e i Lemmi 1–2: una svista lì invaliderebbe le celle, non i punti.
- Non ho riaperto le fonti di letteratura (uso `lit-gap-3d/README.md` e l'articolo).
- Niente per β > 1,80 (limite del metodo a tori di lato ≤ 4, come nell'articolo) e niente sul limite del continuo.
- Solo fette **quadrate** M ≥ n₀ nel punto (a); rettangoli e scatole di ogni forma come nell'articolo (Cor. R, finestre diadiche).

## 6. Verdetto ed enunciato (domanda 5)

**Raggiungibile: sì, ed è già certificato a livello di celle [cert, non rivisto].** Costo: ≈ 3,4 ore-core di portatile più la review.

**Teorema FB (proposto).** Si assumano (I1)–(I3), (N1)–(N2) e, per β ≥ 1,50, (H2)–(H5) dell'articolo. Sia G = SU(2) con azione di Wilson
su tori periodici 3D. Per ogni β ∈ (0; 1,80]:
- (a) m_M(β) > μ(β) per ogni intero M ≥ 4, con μ = 0,306 su (0; 0,50); 0,3144 su [0,50; 1,425]; 0,153 su (1,425; 1,50); 0,544 su
  [1,50; 1,63]; 0,227 su (1,63; 1,76]; 0,0765 su (1,76; 1,80]. In particolare **m_M(β) > 0,0765 uniformemente in β ∈ (0; 1,80] e M ≥ 4**,
  e m_M > 0,153 per β ≤ 1,76. Su (0; 0,70] vale anche per M = 2, 3 (con 0,153). Per β → 0, m_M ≥ ½ log[1/(C(72β²+1,5β⁴))] → ∞ (M ≥ 2).
- (b) per ogni osservabile locale limitata, ⟨A⟩_Λ converge lungo i tori con i tre lati in una finestra [2n₀2^k, 4n₀2^k] (n₀ = 2 per
  β ≤ 0,70, n₀ = 4 altrimenti), a un limite indipendente dalla successione (Cor. V∞);
- (c) la ricostruzione di Osterwalder–Schrader del limite ha vuoto unico e gap ≥ μ(β) (Teorema OS).

*Dimostrazione (schema).* Ogni β sta in una cella chiusa certificata (§2, §3, articolo App. cells) con Δ(n₀; β) sotto una delle tre
soglie; si applicano il Lemma 3.3, il Cor. V∞ e il Teorema OS dell'articolo con quel n₀ (tutti enunciati per n₀ ≥ 1). ∎

Stato: **certificato con ipotesi, non rivisto**. Novità **[K, da `lit-gap-3d/`]**: i risultati noti per il gap di trasferimento
coprono solo il forte accoppiamento (soglie qualitative o < 0,1) e, col nostro articolo, [1,50; 1,80]. Prossimi passi consigliati:
referee GPT (Sol) su `full-band/` (F0–F3, Lemmi 1–2, `cells_*.py`, `ray44.py`) e su `seed-reimpl/`; poi una sezione nel nuovo articolo.

## 7. Riproduzione e file

```bash
cd full-band && NPROC=4 ./run_all.sh        # ≈ 55 min con 4 processi; oppure i singoli passi commentati nello script
```
- `code/` — copie di `seed-reimpl/*.py` (β da variabile d'ambiente `BETA`) e di `review-opus/ff_map_check.py`.
- `run_points.sh`, `run_points_n.sh`, `run_rays.sh`, `run_check.sh`, `run_all.sh` — lanci (1 thread per processo, `nice -n 10`).
- `cells_n2.py` → `out/cells_n2.log`; `cells_ff.py` → `out/cells_ff.log` (righe `POINT` e `CELL`, con gli ingressi del pezzo peggiore).
- `ray44.py` → `out/ray44_*.json` (quadrati E_g[φ_s]², indipendenti da β), `out/ray44_prep.log`, `out/ray44_interp.log`.
- `out/twobytwo_b*.{json,log,time}`, `out/fourbyfour_b*.{json,log,time}`, `out/chain_b*.{json,log}` — dati puntuali.
- `check_sc.py`, `check_facts.py`, `check_interp.py` → `out/check_*.txt` (controlli numerici; `out/check/` punti fuori griglia).

---

## English version

Agent: Claude (Fable 5.2), 12 December 2026. Written only in `full-band/`; no commit; no installation; **nothing was run on workstation**;
laptop only, single-threaded processes under `nice -n 10`, each < 5 min (normally ≤ 4 at a time; for a few tens of seconds a fifth,
light one was running). Review status: **not reviewed** (neither by a referee of another model nor by a human).

Labels: **[D]** proved (here or in the paper `paper-2026/`); **[cert]** certified with hypotheses (rigorous arithmetic, hypotheses in §5);
**[N]** numerical; **[S]** estimate; **[K]** read in a source (here: `lit-gap-3d/README.md`, not reopened). Upper bounds are rounded up,
margins and lower bounds down. Model: SU(2), Wilson action, weight exp(β/2 · tr U_p), periodic 3D torus, as in the paper.

## 0. Outcome in brief

- **The hole between strong coupling and β = 1.50 closes, and it closes cheaply** (≈ 3.4 core-hours on the laptop). For every
  β ∈ (0, 1.50] there is now a closed cell with a certified seed below threshold **[cert, not reviewed]**:
  - **(0, 0.70]**: seed of size n₀ = 2, Δ(2; β) < 1/20 (indeed < 0.031 on (0, 0.60]), 18 cells; the FF map is not needed here;
  - **[0.50, 1.50]**: seed of size n₀ = 4 with the same criterion as the paper (strict FF map), 40 cells of width 0.025;
    Δ(4; β) ≤ 0.009670890603 < δ_s on [0.50, 1.425] and ≤ 0.016781039253 < 0.031 on [1.425, 1.50].
- Together with the 33 cells of the paper on [1.50, 1.80] this gives the statement of §6: **a volume-uniform transfer-matrix gap and a
  unique vacuum for every β ∈ (0, 1.80]**, with gap > 0.0765 (indeed > 0.153 up to 1.76) on every square slice of side M ≥ 4.
- **What it is NOT:** it is not a theorem proved by hand or verified by third parties. It is a computer certificate under the
  hypotheses of §5 (among them the re-implementation `seed-reimpl/`, never reviewed, and the new code of this folder). It concerns the
  lattice at fixed β, not the continuum limit (β → ∞), which remains open. A referee of a different model is needed before claiming it.

## 1. The proof plan

**1.1 The criterion is the same on all of (0, 1.80] [D].** The doubling lemma of the paper (Lemma 3.3, `lem:ordinary`) is stated for
every seed size n₀ ≥ 1 and any fixed β: Δ(n₀) ≤ ε₀ ≤ δ_s gives m_M > n₀⁻¹ log[1/(Cε₀)], Δ(n₀) ≤ 0.031 gives m_M > (2n₀)⁻¹ log(500/147),
Δ(n₀) ≤ 0.050 gives m_M > (4n₀)⁻¹ log(500/147), for every square slice M ≥ n₀ (C = 147/5, δ_s = log(98/97)). I checked that n₀ is free
also: in the Lean formalization (`lean-pilot/`, `first_row_gap`: "n₀ ≥ 1"); in Theorem FF ("Fix n ≥ 1"); in Corollaries V∞ and R and
in Theorem OS (stated for generic n₀ or m). Hence **no different criterion is needed at strong coupling**: a smaller seed suffices.
The 0.0554 threshold of `lean-pilot/` is not needed.

**1.2 Three ranges, two overlaps.**

| Range | Seed | How it is bounded | Cells | Where |
|---|---|---|---|---|
| (0, 0.70] | Δ(2) = 8B(2,2,2) − B(4,4,4) | directly: Δ(2) ≤ 8 log Ẑ₂₂₂ (Lemma 1) | 18 | §2 |
| [0.50, 1.50] | Δ(4) | strict FF map with n = 2 (tori of side ≤ 4), chain of `seed-reimpl/` | 40 | §3 |
| [1.50, 1.80] | Δ(4) | paper `paper-2026/` (33 cells, hypotheses H2–H5) | 33 | paper |

Cells are contiguous **closed** intervals; the ranges overlap on [0.50, 0.70] and at the point 1.50, so there are no holes. In an
overlap one uses the seed giving the better lower bound. Why n₀ = 2 is not enough everywhere: the true value of Δ(2) exceeds 1/20
already near β ≈ 0.73 (spin-½ planes wrapping the torus, ≈ 48 r₁⁴) **[N]**. Why n₀ = 3 is not needed: the FF map with n = 2 already
works from β = 0.5 with huge margins.

**1.3 From points to cells [D].** As in `band-grid*/`: convexity in β of the logarithms of the "raw" partition functions (chords for
upper bounds, exterior secants for lower bounds), plus three new elementary facts (Lemma 1, F0, F3 below).

## 2. Strong coupling: seed n₀ = 2 on (0, 0.70]

Notation: Ẑ = Z/c₀^{3V}, c₀(β) = 2I₁(β)/β, r_n = I_{n+1}(β)/I₁(β); B = log Z; Δ does not depend on the normalization.

**Lemma 1 [D].** Ẑ(4,4,4) ≥ 1 for every β > 0. Hence **Δ(2; β) ≤ 8 log Ẑ(2,2,2; β)**.
*Proof.* Ẑ(4,4,4) = Tr T⁴ with T = D^{1/2}WD^{1/2} ≥ 0 on the 4×4 slice (paper, §2.2). The trivial spin network Ω (the constant
function 1) has DΩ = Ω and ⟨Ω, TΩ⟩ = ∫∏_p ŵ(U_p) = Σ_n r_n¹⁶ ≥ 1 (2D gluing formula on the 4×4 torus; the n = 0 term is 1, the others
are ≥ 0). So λ₀(T) ≥ 1 and Tr T⁴ ≥ λ₀⁴ ≥ 1. ∎

**Lemma 2 (cell) [D].** Let B_raw(β) = log ∫ e^{βS} dHaar on the torus 2³ (24 plaquettes): it is convex, B_raw(0) = 0, and
log Ẑ₂₂₂ = B_raw − 24 log c₀. Moreover log c₀ is convex with derivative r₁ ≥ 0 (**F0**: c₀ is a moment generating function;
(I₁(β)/β)′ = I₂(β)/β). Then for t ∈ [s, s′] ⊂ [a, b]:
Δ(2; t) ≤ 8 [ chord_{a,b}(U)(t) − 24 (log c₀(s) + r₁(s)(t − s)) ],
where U_a, U_b are upper bounds of B_raw at a, b (U₀ = 0 exactly). The right-hand side is affine in t: its maximum on the piece is at
an endpoint.

**Computation [cert].** Ẑ₂₂₂ ≤ Σ_e Tr(P_e T₀²)⁺ on the 2×2 slice (`code/twobytwo.py`, a copy of `seed-reimpl/` with β as a parameter),
at 18 points; `cells_n2.py` (exact rationals, 32 pieces per cell) → `out/cells_n2.log`:

| Cells | max of the bound on sup Δ(2) | threshold | margin ≥ | gap for every M ≥ 2 |
|---|---|---|---|---|
| (0, 0.05], [0.05, 0.10], …, [0.45, 0.50] (10 cells of 0.05) | 0.024798784190 | 0.031 | 0.006201215810 | m_M > 0.306 |
| [0.50, 0.525], …, [0.575, 0.60] (4 cells of 0.025) | 0.027604196120 | 0.031 | 0.003395803880 | m_M > 0.306 |
| [0.60, 0.625], [0.625, 0.65], [0.65, 0.675] | 0.043085532712 | 0.050 | 0.006914467288 | m_M > 0.153 |
| [0.675, 0.70] | 0.049685635107 | 0.050 | 0.000314364893 | m_M > 0.153 |

The bound on the low cells (≈ 0.015) is almost entirely chord error (≈ 6·(width)²): the pointwise values are tiny, e.g.
8 log Ẑ₂₂₂ ≤ 1.172364·10⁻⁶ at β = 0.05 and ≤ 0.012210309840 at β = 0.5 **[cert]**. The last cell has a thin margin but is also covered
by §3.

**Proposition SC (no computer) [D, with Finner's inequality quoted from memory].** Every link lies in 4 plaquettes, hence (Finner's
generalized Hölder inequality, 1992) Z_raw(2,2,2) ≤ (∫e^{2β tr U})^{24/4} = c₀(4β)⁶ ≤ e^{12β²}; with log c₀ ≥ β²/8 − β⁴/128 and Lemma 1:
**Δ(2; β) ≤ 72β² + (3/2)β⁴** for every β > 0. Hence Δ(2) < 1/20 for β ≤ 0.0263 and Δ(2) < δ_s for β ≤ 0.0119, where
m_M > ½ log[1/(C(72β² + 1.5β⁴))] → ∞ as β → 0. It is crude (at the grid points the certified value is < 0.8 % of this bound **[N]**)
and **does not enter the certificate**: it only shows that the end β → 0 can also be controlled by hand.

**Answer to question 2 (which result covers (0, β₀]).** From the literature **[K]**: Osterwalder–Seiler/Seiler give the gap at
"sufficiently small" β with no numerical threshold; Shen–Zhu–Zhu (β < 1/8) give the gap of the Langevin generator, not of the transfer
matrix; Cao–Nissim–Sheffield (β < 1/4) give the **area law** for rectangles on tori, not a bound on λ₁/λ₀ on the whole physical space
(a gap does not follow without a further argument); the unrefereed preprints quoted in the paper give β < artanh(1/14) ≈ 0.0716
(transfer gap) and β < 4/7 (gap in a forest gauge). **None is needed:** the seed n₀ = 2 gives on its own β₀ = 0.0263 by hand **[D]** and
β₀ = 0.70 by computer **[cert]**, with the same conclusions as the paper (gap on the whole physical space, all electric sectors,
periodic limit, unique vacuum). Theorems L/U of `lemma-P-3d/` and `coarse-cert/` concern δ and W (twist ratios), not Δ: they are not
needed here; `coarse-cert/` is used only as a comparison (§5).

## 3. Intermediate range: seed n₀ = 4 on [0.50, 1.50]

**Chain (that of `seed-reimpl/chain.py`, [D] in its inequalities).** Theorem FF with n = 2: Δ(4) ≤ 4a + 2b + c + 8 log(1+R₂), a
monotone function of nine inputs (x̂, ŷ, ẑ, r₀…r₄, R₂) obtained from: Tr(P₀₀T_m²), Tr(P₀₀T_m⁴) (m = 0, 1) and upper bounds of the charged
traces Tr(P_eT_m²) on the 2×2 slice; lower bounds of λ₀(T_m) on the 4×4 slice (Rayleigh quotient of a product state g). Neither the
4×2 slice nor tori of side 8 are needed.

**Pointwise values [cert]** (`out/chain_b*.log`; at β = 1.5 the output is identical line by line to `seed-reimpl/chain.log`):

| β | 0.50 | 0.65 | 0.80 | 1.00 | 1.10 | 1.20 | 1.30 | 1.40 | 1.50 |
|---|---|---|---|---|---|---|---|---|---|
| Δ(4) ≤ | 1·10⁻⁹ | 3.9·10⁻⁸ | 8.84·10⁻⁷ | 2.3843·10⁻⁵ | 9.4673·10⁻⁵ | 3.28696·10⁻⁴ | 0.001023188 | 0.002917134 | 0.007767879 |
| ẑ ≤ | 4.823·10⁻⁶ | 3.6403·10⁻⁵ | 1.74702·10⁻⁴ | 9.03389·10⁻⁴ | 0.001793085 | 0.003321436 | 0.005809044 | 0.009683229 | 0.015507458 |

As expected, at smaller β the seed is **much** easier: the FF ceiling drops by seven orders of magnitude between 1.5 and 0.5.
(For comparison, the direct Δ(2) is ≤ 0.0113 at 0.5 but already ≤ 0.071 at 0.8 and ≤ 0.84 at 1.5: n₀ = 2 is not enough beyond ≈ 0.7.)

**From points to cells [D].** On a piece [s, s′] of a cell [a, b] between two consecutive grid points (step 0.025):
- **F1** (fact 1 of the paper, §6.5): for f = Tr(P₀₀T_m^t), f_raw = c₀^{3V}f is a sum of twisted partition functions ∫e^{βS_z}, hence
  log-convex, and non-decreasing (zero derivative at β = 0). Upper bound: chord of the upper bounds at a, b. Lower bound: the best of
  the left exterior secant (valid for β ≥ a), the right one (valid for β ≤ b) and monotonicity. The normalization is removed with F0
  (tangent of log c₀ from below, chord from above).
- **F2** (fact 2 of the paper, [D] there, reviewed in `review-band-grid-2*/`): for charged traces at fixed magnetic bit,
  φ = log Tr(P_eT_m²) + 24 log c₀ + 8β is convex in log β; I only use φ ≤ max(φ(a), φ(b)) on the cell. This is crude (factor ≤ 1.4) but
  the charged traces enter squared and do not matter.
- **F3** (new): for a **fixed** trial state g, λ₀(T_m; β) ≥ num(β)/den(β) with num(β) = Σ_s d_s(β) E_g[φ_s]² and
  den(β) = ∫∏_p g_p²/ŵ_β. The squares E_g[φ_s]² do not depend on β; d_s(β) = ∏ r_{n_ℓ}(β) is non-decreasing (r_n increases with β: this
  follows from Amos' inequality I_{ν+1}/I_ν ≤ x/(ν+½+√(x²+(ν+3/2)²)), **quoted from memory**; checked numerically for n ≤ 12);
  den = c₀¹⁶·∫G e^{−βS} is log-convex. Hence **λ₀(T_m; β) ≥ num(s)⁻/max(den(s)⁺, den(s′)⁺) for every β ∈ [s, s′]**.
  There are 81 trial states, one every 0.0125: 11 optimized (`fourbyfour.py`) and 70 linearly interpolated (any g is admissible).
- Every upper/lower bound is affine on the piece; the FF map is monotone and is evaluated at the upper bounds; 8 pieces per cell.

**Cells [cert]** (`cells_ff.py` → `out/cells_ff.log`, 40 cells, all pass; 68 s):

| Range (cells of 0.025) | max of the bound on sup Δ(4) | threshold | minimum margin ≥ | gap for every M ≥ 4 (minimum on the range) |
|---|---|---|---|---|
| [0.50, 1.00] (20 cells) | 0.000898586212 | δ_s | 0.009357913955 | m_M > 0.9084 |
| [1.00, 1.20] (8) | 0.002222392540 | δ_s | 0.008034107628 | m_M > 0.6820 |
| [1.20, 1.40] (8) | 0.008085995469 | δ_s | 0.002170504698 | m_M > 0.3591 |
| [1.40, 1.425] (1) | 0.009670890603 | δ_s | 0.000585609565 | m_M > 0.3144 |
| [1.425, 1.50] (3) | 0.016781039253 | 0.031 | 0.014218960747 | m_M > 0.1530 |

The bound on the cells (≈ 5·10⁻⁴ even where the pointwise value is 10⁻⁹) is almost entirely interpolation error (chord: ≈ 12·h²/8 on the
logarithms, multiplied by 4 in ẑ): a finer grid lowers it at will, but this is not needed for the thresholds.

## 4. Costs (question 3) and what would be needed on workstation

| Item | Quantity | Measured time [N] |
|---|---|---|
| 2×2 slice (`twobytwo.py`, E ≤ 8, N = 10) | 51 grid points + 3 validation points | 8067 s + ≈ 480 s (≈ 2 min 38 s each, < 200 MB) |
| 4×4 slice, optimized state (`fourbyfour.py`) | 11 | 871 s |
| Rayleigh squares (`ray44.py`) | 81 trial states | ≈ 45 min |
| cells (`cells_n2.py`, `cells_ff.py`) and chains | 58 cells | ≈ 1.5 min |
| **Total** | | **≈ 3.4 core-hours on the laptop** |

**Nothing is needed on workstation for the certificate.** After 15 Dec the following would be useful for robustness **[S]**: (a) a full
rerun (`run_all.sh`, ≈ 10 min with 32 threads); (b) robustness at N = 12 and E ≤ 10 at about ten points (≈ 5 core-hours); (c) the tests
of `seed-reimpl/tests/` (≈ 1 core-hour); (d) a comparison with the paper's pipeline (CFF4/E10 kernels, different hypotheses) at ≈ 10
points of [0.5, 1.5] (≈ 1 core-hour per point); (e) optional: a grid of step 0.0125 (80 more points, ≈ 3.5 core-hours) to bring all
cells below δ_s and raise the gap lower bounds. In all ≲ 25 core-hours.

## 5. Hypotheses, checks, what is NOT verified

**Hypotheses of the new certificate (β ≤ 1.50).**
- (I1) IEEE-754 binary64 round-to-nearest for the elementary operations of Python/numpy and `math.fsum`, widened outward by one ulp
  (no BLAS); (I2) the 2D insertion formula and the spin-network products of `seed-reimpl/amplitudes.py` (derived by hand and verified
  on finite subgroups in `seed-reimpl/tests/`, not proved in full there); (I3) the proved theorems of the paper (twist–trace identity,
  block lemma, Theorem FF, doubling lemma, facts 1–2 of §6.5).
- (N1) correctness of the code of `seed-reimpl/` (**never reviewed**) and of the new code (`cells_n2.py`, `cells_ff.py`, `ray44.py`,
  minimal changes to `twobytwo.py`, `fourbyfour.py`, `chain.py`: only β as a parameter and the file paths); (N2) Amos' inequality
  (literature, quoted from memory); the FF map is `review-opus/ff_map_check.py` (copy in `code/`).
- The range [1.50, 1.80] inherits hypotheses (H2)–(H5) of the paper.

**Checks performed (none is a proof).**
- At β = 1.5 the chain reproduces `seed-reimpl/chain.log` line by line (Δ(4) ≤ 0.007767879) **[cert]**.
- Independent strong-coupling expansion **[N]** (`check_sc.py`): Ẑ₂₂₂ − 1 ≈ 6r₁⁴ + 32r₁⁶ + 6r₂⁴; at β = 0.05 it gives 1.465454·10⁻⁷ against
  the certified interval [1.465454, 1.465455]·10⁻⁷; the deviation grows like r₁⁸ (0.5 % at β = 0.5).
- Interpolation **[N]** (`check_interp.py`): at three off-grid β (0.6125, 1.2125, 1.4875) the interpolated intervals contain or
  intersect the independent pointwise ones, for all 10 quantities.
- Analytic facts **[N]** (`check_facts.py`): r_n increasing, (log c₀)′ = r₁, convexity on the grid, F2 on the grid.
- Comparison with `coarse-cert/` **[N]**: from my data at β = 0.6125, 1 − Z_mag/Z₀ on the cube 2³ ≈ 0.002088, consistent with the
  interval certified there at β = 0.6129, [0.002078, 0.002108] (which however uses the same `seed-reimpl/` library).
- Monte Carlo: none new. At β = 1.5 the paper's MC value of the FF map (0.00013) lies below the ceiling.

**Not verified / limitations.**
- No referee, model or human, on this folder; `seed-reimpl/` itself has never been reviewed. This is the main weak point.
- The certificates hold for every β of the cells **only** through F0–F3 and Lemmas 1–2: a slip there would invalidate the cells, not
  the points.
- I did not reopen the literature sources (I use `lit-gap-3d/README.md` and the paper).
- Nothing for β > 1.80 (limit of the method on tori of side ≤ 4, as in the paper) and nothing on the continuum limit.
- Only **square** slices M ≥ n₀ in item (a); rectangles and boxes of every shape as in the paper (Cor. R, dyadic windows).

## 6. Verdict and statement (question 5)

**Reachable: yes, and it is already certified at the level of cells [cert, not reviewed].** Cost: ≈ 3.4 laptop core-hours plus review.

**Theorem FB (proposed).** Assume (I1)–(I3), (N1)–(N2) and, for β ≥ 1.50, (H2)–(H5) of the paper. Let G = SU(2) with Wilson action on
periodic 3D tori. For every β ∈ (0, 1.80]:
- (a) m_M(β) > μ(β) for every integer M ≥ 4, with μ = 0.306 on (0, 0.50); 0.3144 on [0.50, 1.425]; 0.153 on (1.425, 1.50); 0.544 on
  [1.50, 1.63]; 0.227 on (1.63, 1.76]; 0.0765 on (1.76, 1.80]. In particular **m_M(β) > 0.0765 uniformly in β ∈ (0, 1.80] and M ≥ 4**,
  and m_M > 0.153 for β ≤ 1.76. On (0, 0.70] it also holds for M = 2, 3 (with 0.153). As β → 0, m_M ≥ ½ log[1/(C(72β²+1.5β⁴))] → ∞ (M ≥ 2).
- (b) for every bounded local observable, ⟨A⟩_Λ converges along tori with the three sides in a window [2n₀2^k, 4n₀2^k] (n₀ = 2 for
  β ≤ 0.70, n₀ = 4 otherwise), to a limit independent of the sequence (Cor. V∞);
- (c) the Osterwalder–Schrader reconstruction of the limit has a unique vacuum and gap ≥ μ(β) (Theorem OS).

*Proof (sketch).* Every β lies in a certified closed cell (§2, §3, paper App. cells) with Δ(n₀; β) below one of the three thresholds;
apply Lemma 3.3, Cor. V∞ and Theorem OS of the paper with that n₀ (all stated for n₀ ≥ 1). ∎

Status: **certified with hypotheses, not reviewed**. Novelty **[K, from `lit-gap-3d/`]**: the known results for the transfer gap cover
only strong coupling (qualitative thresholds or < 0.1) and, with our paper, [1.50, 1.80]. Recommended next steps: GPT (Sol) referee on
`full-band/` (F0–F3, Lemmas 1–2, `cells_*.py`, `ray44.py`) and on `seed-reimpl/`; then a section in the new paper.

## 7. Reproduction and files

```bash
cd full-band && NPROC=4 ./run_all.sh        # ≈ 55 min with 4 processes; or the single steps commented in the script
```
- `code/` — copies of `seed-reimpl/*.py` (β from the environment variable `BETA`) and of `review-opus/ff_map_check.py`.
- `run_points.sh`, `run_points_n.sh`, `run_rays.sh`, `run_check.sh`, `run_all.sh` — launchers (1 thread per process, `nice -n 10`).
- `cells_n2.py` → `out/cells_n2.log`; `cells_ff.py` → `out/cells_ff.log` (`POINT` and `CELL` lines, with the inputs of the worst piece).
- `ray44.py` → `out/ray44_*.json` (squares E_g[φ_s]², independent of β), `out/ray44_prep.log`, `out/ray44_interp.log`.
- `out/twobytwo_b*.{json,log,time}`, `out/fourbyfour_b*.{json,log,time}`, `out/chain_b*.{json,log}` — pointwise data.
- `check_sc.py`, `check_facts.py`, `check_interp.py` → `out/check_*.txt` (numerical checks; `out/check/` off-grid points).
