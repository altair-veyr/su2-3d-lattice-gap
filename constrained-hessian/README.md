# CH — L'Hessiano vincolato di un passo di blocking attorno ai fondi piatti

> **Nota del referee (RCH, GPT, 11 dic): corretto con correzioni per il modello gaussiano b = 2** (`review-constrained-hessian/`; `verify.py` rieseguito dal coordinatore: identico). Corretto il passaggio assiale–Landau; confermati rango 21V/4, gap uniforme e stima di Chebyshev; il maggiorante scende sotto 459/140000 da L = 146 [D]; L = 118 resta [C] (la griglia in double non certifica lo spettro più stretto). Scarto fra i tre metodi ≤ 1,5·10⁻¹². Formula chiusa del Jacobiano esatta, il suo predominio asintotico da dimostrare. Media lineare riscontrata in Dimock (arXiv:1712.10029, p. 26); i PDF di Bałaban non erano accessibili: attribuzione letterale aperta. Il blocking conserva F_k: confronto con Wilson, ε_j e U restano aperti.

> **Referee note (RCH, GPT, 11 Dec): correct with corrections for the Gaussian b = 2 model** (`verify.py` rerun: identical). Axial–Landau step corrected; rank, uniform gap and Chebyshev bound confirmed; threshold L = 146 [D], L = 118 [C]. Linear average found in Dimock (arXiv:1712.10029); Bałaban PDFs not accessible. Comparison with Wilson, ε_j and U remain open.


[D] dimostrato · [C] certificato con ipotesi, oppure aperto/condizionale (specificato ogni volta) · [N] numerico (double) · [S] euristico · [K] fonte. **Non rivisto da un referee.** Nessun nuovo certificato sul nucleo: U resta aperto.

## 0. Esito, in parole semplici

Un passo di rinormalizzazione "a blocchi" divide i gradi di libertà del reticolo fine in due: le medie sui blocchi 2³ (che diventano il campo del reticolo grosso) e le fluttuazioni a media nulla dentro i blocchi (che vengono integrate). La domanda era: l'integrale sulle fluttuazioni "sa" se il toro è twistato oppure no? Se lo sapesse in modo estensivo (proporzionale al volume) saremmo di nuovo nell'ostacolo di Tomboulis.

Risposta, a livello gaussiano (cioè al primo ordine attorno alle configurazioni piatte):

1. **[D]** Il vincolo di blocco toglie esattamente i modi "pericolosi". Nel settore banale ci sono 9 modi costanti (toroni) che nel settore twistato non esistono; dopo il vincolo il numero di modi di fluttuazione è lo stesso nei due settori, 21V/4, e nessuno è a costo zero. I toroni e le olonomie non spariscono: restano tutti nel campo grosso.
2. **[D]** L'Hessiano delle fluttuazioni ha un gap uniforme: spettro in [8√3 − 12, 12] ⊂ [1,856, 12] in unità reticolari, per ogni taglia del toro e ogni fondo piatto (banale, twistato, toroni abeliani). **[N]** Il valore osservato è [2, 12].
3. **[D]** Di conseguenza il fattore gaussiano di fluttuazione è lo stesso nei due settori a meno di un errore esponenzialmente piccolo nella taglia, con costanti esplicite (§3). **[N]** Il valore vero è molto più piccolo del maggiorante: per il passo 16³ → 8³ la differenza fra settore twistato e banale è al più 6,0·10⁻⁴ in modulo; per 32³ → 16³ è 1,6·10⁻⁹. Il maggiorante dimostrato scende sotto la soglia di U (459/140000) solo da L = 146.
4. **Che cosa NON è.** Non è una stima di ε_j e non dimostra U. Dice che un passo di fluttuazione gaussiano non crea differenze estensive fra i settori; il confronto fra l'azione efficace così ottenuta e l'azione di Wilson al passo successivo (le correzioni di reticolo, P_UV) resta intero. È un passo vero ma parziale (§5–§6).

## 1. Impostazione [D]

Toro L³, L pari, SU(2), azione di Wilson. Nel settore twistato m ∈ Z₂³∖{0} uso condizioni al bordo twistate (equivalenti ai segni B_p): esiste una configurazione piatta U^B con azione zero (RUVT, esatto su 3³). Scrivo U = U^B·exp(i a·σ/2), a ∈ su(2) per link. Al secondo ordine S = (β/8)‖d_B a‖² + O(a³), con d_B la derivata esterna covariante nel fibrato aggiunto piatto. Il fattore β/8 è comune ai settori e, a rango uguale, non conta nelle differenze.

Il fibrato aggiunto piatto si spezza in tre fibrati in linea reali: la componente di colore c vede un carattere χ_c ∈ {0,1}³ (1 = antiperiodica in quella direzione). Settore banale: χ_c = 0 per le tre componenti. Settore m: le tre χ_c sono i tre vettori non nulli con χ·m = 0 (mod 2). (Le olonomie sono 1, iσ₁, iσ₂, iσ₃ a meno del segno; con la forma simplettica ω su Z₂², χ_c(μ) = ω(a_μ, e_c) e l'identità ω(a,e)ω(b,c) + ω(b,e)ω(c,a) + ω(c,e)ω(a,b) = 0 in dimensione 2 dà χ_c·m = 0.) Quindi twist singolo m = e_i: caratteri con 1, 1, 2 direzioni antiperiodiche; |m| = 2: 1, 2, 3; |m| = 3: 2, 2, 2. Lo stesso formalismo copre i toroni abeliani: le componenti cariche vedono fasi continue θ ∈ T³.

Da qui in poi tutto è **per componente**: campi scalari reali (o complessi per θ generico) sul toro con fase e^{iθ_ν} al giro, θ = πχ.

## 2. Il vincolo effettivo e i modi che restano

**Media di blocco (Bałaban) [S per la citazione, D per il resto].** Per il link grosso c = (y, μ), y ∈ 2Z³, la media di Bałaban è la media su x ∈ B(y) dei trasporti U(Γ_{y,x})·U(x → x + 2e_μ)·U(Γ_{y+2e_μ, x+2e_μ})⁻¹, con Γ contorni fissi dentro il blocco. (Definizione citata a memoria da Bałaban, CMP 95/96 (1984), 98 e 99 (1985); non ho riaperto le fonti. Qualsiasi media covariante la cui linearizzazione in gauge assiale di blocco è la Q qui sotto dà gli stessi risultati; pesi diversi cambiano solo le costanti.) Linearizzando attorno a un fondo piatto, in gauge piatta nel blocco:

- (Q̃a)(c) = (Qa)(c) − [(τa)(y + 2e_μ) − (τa)(y)], con
- (Qa)(y, μ) = Σ_{x∈B(y)} [a_μ(x) + a_μ(x + e_μ)] (somma sui due link di ogni retta; a meno di 1/16),
- (τa)(y) = media su x ∈ B(y) di a(Γ_{y,x}), (Q₀λ)(y) = media di blocco di λ.

Valgono Q d = d′Q₀ e Q̃ dλ = d′(λ ristretto ai siti grossi). Il gauge assiale di blocco (a = 0 sui 7 link dell'albero dei contorni di ogni blocco) annulla τ.

**L'integrale di fluttuazione.** Φ_θ := log ∫ da δ(Q̃a) exp(−½‖da‖²) / (volume del gruppo di gauge residuo {λ = 0 sui siti grossi}).

**Proposizione 1 (forma assiale = forma di Landau) [D].** A meno di costanti indipendenti dal settore e locali di blocco,

Φ_θ = −½ log det(QQ*) − ½ log det(K | ker Q) + log det(M),

dove K = d*d + d P₀ d* su ker Q, M = P₀ d₀*d₀ P₀ su ker Q₀ (P₀ = proiettore sulle funzioni a media di blocco nulla; M è l'operatore di Faddeev–Popov).
*Prova.* Ogni a si scrive in modo unico come a_ax + dλ con a_ax assiale e λ nullo sui siti grossi (Jacobiano 1, triangolare); su a_ax vale Q̃ = Q, quindi Φ = log ∫_{Ax} da δ(Qa)e^{−½‖da‖²}. In alternativa a = a_ax + dλ′ con λ′ ∈ ker Q₀ (unica; λ′ = λ − Q₀λ è una mappa lineare locale di blocco, uguale in ogni settore); allora Qa = Qa_ax e l'integrale ∫ da δ(Qa)e^{−½‖da‖²} si fattorizza nella forma assiale per il volume dell'orbita. Su ker Q il nucleo di d è esattamente G = d(ker Q₀) (vedi Prop. 2), K è diagonale a blocchi rispetto a G ⊕ G^⊥, uguale a d*d su G^⊥ e isospettrale a M su G; il volume dell'orbita è det(M)^{1/2}. ∎
**[N]** Verifica: le differenze Φ_χ − Φ_0 calcolate nella forma assiale (senza alcuna base) e nella forma di Landau coincidono a 10⁻¹² su 4³ e 8³ per i sette caratteri (`output_small.txt`).

**Proposizione 2 (modi) [D].** Per componente, con V = L³, V′ = V/8:
- Q ha rango 3V′ in ogni settore; dim ker Q = 3V − 3V′.
- Su ker Q, da = 0 implica a = dλ con λ ∈ ker Q₀ (più una costante nel settore banale). *Prova:* a chiusa = dλ + h con h armonica (h = 0 se χ ≠ 0; h costante se χ = 0). Qa = d′Q₀λ + Qh; Qh = 16h è armonica sul reticolo grosso, d′Q₀λ è esatta, quindi entrambe nulle: h = 0 e Q₀λ è covariantemente costante.
- Quindi i **modi armonici (toroni) sono esclusi dal vincolo**: 3 per componente nel settore banale (9 in tutto), 0 nel twistato, ma in entrambi i casi il numero di modi di fluttuazione fisici è 2(V − V′) per componente, **rango comune D = 6(V − V′) = 21V/4**, tutti con Hessiano strettamente positivo. Le direzioni di gauge residue sono V − V′ per componente in entrambi i settori.
- Che cosa resta nel campo grosso: 3V′ variabili per componente, cioè il campo di gauge grosso con i suoi modi di gauge, le sue olonomie e (settore banale) i toroni. Tutta la differenza fra Z_k e Z₀ passa al reticolo grosso.

**[N]** Conteggi verificati su 4³ e 8³: armonici 3/0, rango di Q 24 e 192, zeri di gauge 56 e 448, rango 112 e 896.

## 3. Gap, raggio, coniugazione locale, stima del determinante

**Teorema 1 (gap uniforme) [D].** Per ogni L pari e ogni fondo piatto (ogni θ ∈ T³):
(a) M ha spettro in [2, 12].
(b) Il Laplaciano di Hodge Δ_H = d*d + dd* ristretto a ker Q è ≥ 2.
(c) K ristretto a ker Q ha spettro in [8√3 − 12, 12], 8√3 − 12 = 1,8564…
**[N]** Osservato: K | ker Q ha spettro in [2, 12] (minimo 2,0000 nel settore banale; 2,152 e 2,584 nei settori twistati su 8³).

*Prova.* (a) Per λ a media nulla in ogni blocco, ‖d₀λ‖² ≥ somma sui soli link interni ai blocchi; in gauge piatta di blocco è il Laplaciano libero sul cubo {0,1}³, autovalori 2(e₁ + e₂ + e₃), e la media nulla esclude lo zero: ≥ 2‖λ‖² (Poincaré intrablocco). Sopra: ‖d₀λ‖² ≤ 12‖λ‖².
(b) Identità di Weitzenböck sul reticolo cubico con connessione piatta: ⟨a, Δ_H a⟩ = Σ_μ Σ_ν ‖∇_ν a_μ‖². Fisso μ e divido il reticolo in tubi di sezione 2×2 lungo μ. Scrivo a_μ = ā_μ + ã_μ, ā_μ = media sulla fetta trasversa 2×2. I link trasversi interni alla fetta danno Σ_{ν≠μ}‖∇_ν a_μ‖² ≥ 2‖ã_μ‖² (Laplaciano del quadrato, autovalori 0, 2, 2, 4). Lungo μ: ‖∇_μ a_μ‖² ≥ ‖∇_μ ā_μ‖². Sul tubo ā_μ è una funzione f sulla retta e il vincolo dice f(2j) + 2f(2j+1) + f(2j+2) = 0. Con g_j = f(2j), f(2j+1) = −(g_j + g_{j+1})/2 e, in Fourier (c = cos P), energia longitudinale = 4(5 + 3c)|ĝ|², norma = 2(3 + c)|ĝ|², rapporto 2(5 + 3c)/(3 + c) ≥ 2.
(c) ⟨a, Ka⟩ = ⟨a, Δ_H a⟩ − ‖Π₀ d*a‖², Π₀ = media di blocco. La somma di d*a sul blocco è il flusso uscente, Σ_μ 2(g^μ_{j+1} − g^μ_{j−1}); per Cauchy–Schwarz ‖Π₀d*a‖² ≤ (3/2) Σ_μ Σ_tubi Σ_j (g_{j+1} − g_{j−1})², simbolo 6(1 − c²). Quindi sulla parte ā: [4(5 + 3c) − 6(1 − c²)]/[2(3 + c)] = (7 + 6c + 3c²)/(3 + c) ≥ 8√3 − 12 (minimo in c = −3 + 4√3/3); sulla parte ã resta 2. Sopra: K ≤ Δ_H ≤ 12. ∎

**Base locale [D].** ker Q₀ ha la base ortonormale di Haar di blocco (7 per blocco). ker Q ha la base locale B (21 per blocco): per ogni μ, i 6 vettori "Haar trasverso non costante × posizione lungo μ" (ortonormali, supporto nel blocco) e un vettore costante sulla sezione con profilo (−½, 1, −½)/√6 lungo μ (supporto: il blocco e una fetta del precedente). La matrice di Gram B*B ha spettro in [2/3, 4/3], e **det(QQ*)/det(B*B) è una costante** (64 per momento di blocco con la base non normalizzata; verificato [N]). Quindi

Φ_θ = −½ log det S_θ + log det M_θ + cost.,  S = B*KB.

- S: dimensione 21V/8 per componente, **raggio r = 2 blocchi** (25 coefficienti di Fourier non nulli, [N]), spettro in [(2/3)(8√3 − 12), 16] ⊂ [1,237, 16] **[D]**; in [1,319, 12,014] **[C]** (`cert_gap.py`: griglia 96³/2 con resto del secondo ordine; ipotesi: aritmetica double, errori LAPACK/FFT ≪ 10⁻⁶; niente intervalli); osservato [4/3, 12] **[N]**.
- M: dimensione 7V/8 per componente, **raggio r = 1 blocco**, spettro in [2, 12] **[D]**.

**Coniugazione locale [D].** Q, Q₀, d, P₀, B sono costruiti con trasporti piatti locali. S_θ e M_θ sono lo stesso nucleo invariante per traslazioni di blocco su Z³, riavvolto sul toro con la fase e^{iθ·n} per l'avvolgimento n. In Fourier: N_θ = ⊕_φ N(φ), φ = (2πn + θ)/h, h = L/2, con N(φ) polinomio trigonometrico di grado r.

**Lemma 2 (determinante) [D].** Sia N_θ come sopra, di dimensione D, raggio r, spettro in [c, C], e m* = ⌈h/r⌉ = ⌈L/(2r)⌉. Allora Tr p(N_θ) = Tr p(N_0) per ogni polinomio p di grado < m*, e

|log det N_θ − log det N_0| ≤ 4D q^{m*}/[m*(1 − q)],  q = (√C − √c)/(√C + √c).

Vale anche la forma di RUVT, 2Dρ^{m*}/[m*(1 − ρ)] con ρ = 1 − c/C, che è più debole.
*Prova.* tr N(φ)^m è un polinomio trigonometrico di grado ≤ mr in ogni φ_ν; la somma sulla griglia di passo 2π/h annulla tutte le frequenze non multiple di h, e la frequenza zero non dipende da θ. Quindi per mr < h le tracce coincidono. Per x ∈ [c, C], x = A(1 + q² − 2qt) con t ∈ [−1, 1], e log x = log A − 2Σ_{j≥1} q^j T_j(t)/j; troncando a j < m* l'errore uniforme è ≤ 2q^{m*}/[m*(1 − q)], e ciascuna delle due tracce contribuisce al più D volte tanto. La forma con ρ si ottiene dalla serie di log(1 − (1 − x/C)). ∎

**Teorema 3 (passo gaussiano) [D].** Per ogni settore twistato m, sommando sulle tre componenti,

|Φ_m − Φ_0| ≤ 3·(½E_S + E_M),  E_S = 4·(21V/8)·q_S^{⌈L/4⌉}/[⌈L/4⌉(1 − q_S)],  E_M = 4·(7V/8)·q_M^{L/2}/[(L/2)(1 − q_M)],

con q_M = (√12 − √2)/(√12 + √2) ≤ 0,4203 e q_S ≤ 0,5649 [D] (oppure q_S ≤ 0,5022 [C]). Lo stesso vale, per componente, per ogni fondo piatto abeliano (toroni): il fattore di fluttuazione è costante sull'intero spazio dei moduli delle connessioni piatte a meno di questo errore.

| L | maggiorante [D] | maggiorante con costanti [C] | forma ρ (RUVT) |
|---|---|---|---|
| 64 | 6,38·10¹ | 8,50 | 1,84·10⁵ |
| 128 | 2,75·10⁻² | 5,58·10⁻⁴ | 1,14·10⁵ |
| 160 | 4,45·10⁻⁴ | 3,53·10⁻⁶ | 7,02·10⁴ |
| 256 | 1,27·10⁻⁹ | 5,99·10⁻¹³ | 1,11·10⁴ |

Il maggiorante scende sotto 459/140000 da L = 146 [D] (L = 118 con le costanti [C]) e sotto 10⁻⁶ da L = 206 (166). La forma con ρ non scende sotto la soglia per L ≤ 800. (Valori arrotondati per eccesso; `output_cert.txt`.)

**Valori veri [N]** (`output_decay.txt`; Δ_j = Φ(χ con j direzioni antiperiodiche) − Φ(0), per componente):

| passo | Δ₁ | twist singolo (2Δ₁ + Δ₂) | \|m\| = 2 (Δ₁ + Δ₂ + Δ₃) | \|m\| = 3 (3Δ₂) |
|---|---|---|---|---|
| 4³ → 2³ | −3,772·10⁻¹ | −1,494 | −2,207 | −2,219 |
| 8³ → 4³ | −3,380·10⁻² | −1,352·10⁻¹ | −2,026·10⁻¹ | −2,027·10⁻¹ |
| 12³ → 6³ | −2,024·10⁻³ | −8,095·10⁻³ | −1,214·10⁻² | −1,214·10⁻² |
| 16³ → 8³ | −9,977·10⁻⁵ | −3,991·10⁻⁴ | −5,986·10⁻⁴ | −5,986·10⁻⁴ |
| 20³ → 10³ | −4,398·10⁻⁶ | −1,759·10⁻⁵ | −2,639·10⁻⁵ | −2,639·10⁻⁵ |
| 24³ → 12³ | −1,802·10⁻⁷ | −7,208·10⁻⁷ | −1,081·10⁻⁶ | −1,081·10⁻⁶ |
| 32³ → 16³ | −2,66·10⁻¹⁰ | −1,06·10⁻⁹ | −1,58·10⁻⁹ | −1,58·10⁻⁹ |

Il segno alterna come (−1)^{h+1} (per h = 3, 5, 7 è positivo). La parte dominante è esplicita **[D]**: il Jacobiano del vincolo dà, per direzione antiperiodica, −h² log[(1 + (−q₀)^h)/(1 − (−q₀)^h)] con q₀ = 3 − 2√2, cioè tasso arccosh 3 = 1,763 per blocco (0,881 per sito); il resto (Hessiano e Faddeev–Popov) decade più in fretta. Il tasso osservato fra L = 16 e 28 è 0,78–0,81 per sito (0,93–0,95 tolto il fattore di volume). Per confronto, la stessa differenza per il determinante **non vincolato** non decade affatto: −2,73 a L = 8, −4,12 a L = 16, −5,51 a L = 32 (cresce come log L: è l'effetto dei modi lenti). Toroni: il massimo di |Φ_L(θ) − Φ_L(0)| su una griglia 5³ di θ è raggiunto in θ = (π, π, π) e coincide con Δ₃.

## 4. Che cosa manca per il passo completo

Identità esatta da tenere presente: Z_k(fine) = ∫ dV e^{−S′_k(V)}, quindi F_k è conservata esattamente dal blocking. Il contenuto del passo è la **struttura di S′**: "S′_k e S′_0 sono lo stesso funzionale locale, a meno di termini che avvolgono il toro". I Teoremi 1–3 lo provano per la costante di vuoto gaussiana sui fondi piatti. Mancano:

1. **Fondi non piatti a piccolo campo [C, aperto].** Per V grosso con plaquette vicine a 1 l'Hessiano è una perturbazione locale di quello piatto; il gap 1,856 lascia margine, ma la stima va fatta (coniugazione locale solo approssimata, basi a decadimento esponenziale per il minimizzante U_min(V)).
2. **Jacobiani [C, aperto].** Misura di Haar in coordinate a, Jacobiano del δ non lineare, Faddeev–Popov non lineare: sono funzionali locali e covarianti, quindi ci si aspetta la stessa cancellazione; non è scritto.
3. **Termini non gaussiani [C, aperto].** Espansione a cluster della parte interagente con parametro β^{−1/2}: è il cuore del lavoro di Bałaban, qui da rifare con il controllo dei termini che avvolgono il toro.
4. **Grandi campi [C, aperto].** Regioni di grande campo, comprese quelle che avvolgono il toro; nel formalismo a condizioni twistate non ci sono tagli, ma le stime vanno rifatte nei settori twistati.
5. **Modi conservati e olonomie [D a livello gaussiano].** Non sono un ostacolo al passo di fluttuazione: il vincolo li esclude e il rango è comune (Prop. 2). Restano nel campo grosso fino all'ultima scala, dove non sono gaussiani.
6. **Normalizzazione comune [D a livello gaussiano].** Il fattore det(QQ*)^{−1/2} dipende dalla convenzione ∫ dV δ(V − Ū) = 1; è incluso, ed è anzi il termine dominante della dipendenza dal settore.
7. **Il confronto con Wilson (P_UV) [C, aperto; è il punto decisivo].** ε_j = F_{k,j+1} − F_{k,j} confronta l'azione di Wilson a due cutoff. Dopo un passo esatto, S′ non è l'azione di Wilson a β_j: ne differisce per termini irrilevanti che in unità reticolari sono di ordine 1. La loro influenza su F_k è piccola solo perché F_k è dominata dai modi di lunghezza d'onda ~ L; euristicamente ε_j = O(1/β_j) + O(1/L_j²), sommabile geometricamente **[S]**, con segno ignoto (`puv-sign/`). Una stima brutale |F_k[S′] − F_k[S_W]| ≤ 2 sup|S′ − S_W| è estensiva: qui si ricade nell'ostacolo.

**Il controllo gaussiano basta in qualche regime? No.** (i) A piccolo campo e β grande dà solo il punto 5–6 e la costante di vuoto; (ii) il regime in cui tutto è gaussiano fino all'ultima scala è ℓ → 0, dove il settore twistato è isolato e quello periodico ha i toroni: lì r_k → 0 e F_k → ∞ **[S]**, il verso opposto a U; (iii) U vive a ℓ dell'ordine di Λ, dove gli ultimi passi (L_j dell'ordine di ℓ, β_j = 4L_j/ℓ non grande) non sono perturbativi. Enunciato condizionale preciso **[C]**: se (H1) per j ≥ J le azioni efficaci nei settori sono localmente coniugate a meno di code ≤ C V_j e^{−κL_j} (piccolo campo + grandi campi, cioè i punti 1–4), e (H2) vale una stima di stabilità non estensiva di F_k rispetto ai termini irrilevanti, |F_k[S_j^{eff}] − F_k[S_W(β_j)]| ≤ η_j con Σ η_j piccola, allora ε_j ≤ η_j + η_{j+1} + C V_j e^{−κL_j} è sommabile. (H2) è P_UV e non segue da nulla di quanto è qui.

**Contabilità [N].** Per l'ultimo passo verso un reticolo grosso n, la dipendenza gaussiana dal settore (in modulo, il peggiore dei tre tipi di twist) è 0,203 per n = 4, 1,3·10⁻² per n = 6, 6,0·10⁻⁴ per n = 8, 2,7·10⁻⁵ per n = 10, contro la soglia 3,28·10⁻³; i passi precedenti contribuiscono in serie geometrica. Quindi i termini che avvolgono il toro sono trascurabili rispetto a U solo per reticoli grossi con n ≥ 8.

## 5. Verdetto

- **Dimostrato [D]:** equivalenza assiale/Landau (Prop. 1); rango comune 21V/4 ed esclusione dei toroni (Prop. 2); gap uniforme [8√3 − 12, 12] per K, [2, 12] per M e per Δ_H vincolato (Teor. 1); raggio 2 blocchi e coniugazione locale; stima esponenziale del rapporto dei determinanti con costanti esplicite, uniforme su tutti i fondi piatti (Lemma 2, Teor. 3); forma chiusa del termine dominante.
- **Certificato con ipotesi [C]:** spettro di S in [1,319, 12,014] (double, senza intervalli).
- **Numerico [N]:** spettro osservato [2, 12]; tabelle delle differenze; accordo fra tre calcoli indipendenti (assiale denso, Landau denso, Bloch) a 10⁻¹² su 4³ e 8³.
- **Aperto [C]:** punti 1–4 e 7 del §4; U.
- **È un passo vero verso U?** Sì, ma piccolo. Toglie due obiezioni concrete: la discrepanza dei modi zero (9 contro 0) non rompe il passo di fluttuazione, e la costante di vuoto gaussiana non genera differenze estensive fra i settori. Il meccanismo (località + coniugazione locale ⇒ cancellazione fino all'avvolgimento) è l'antidoto corretto all'ostacolo di Tomboulis, ed è ora provato con costanti in un caso non banale. **Ma non aggira P_UV**: il confronto con l'azione di Wilson a cutoff diverso richiede il controllo non perturbativo dei termini irrilevanti nei settori twistati (Bałaban esteso, `lit-balaban-twist/`), e lì l'errore torna estensivo se non si usa una stima di stabilità infrarossa che non abbiamo.
- **Limiti:** la definizione della media di Bałaban è citata a memoria; il maggiorante rigoroso è utile solo da L = 146 (il valore vero è trascurabile già a L = 16); nessuna stima oltre l'ordine gaussiano.

## File e riproduzione

- `chlib.py` — operatori (forma di Bloch su una cella e forma densa sul toro); `batch.py` — versione vettorizzata.
- `check_small.py` → `output_small.txt`: 4³ → 2³ e 8³ → 4³, ranghi, spettri, tre calcoli indipendenti (≈ 20 s).
- `check_decay.py` → `output_decay.txt`: differenze per settore fino a L = 32, tasso, toroni, confronto non vincolato (≈ 1 min).
- `cert_gap.py` → `output_cert.txt`: spettro di S su tutto il toro di Bloch e tabella dei maggioranti (≈ 4 min).

```sh
cd constrained-hessian
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
../.venv/bin/python -B check_small.py 4 8 > output_small.txt
../.venv/bin/python -B check_decay.py > output_decay.txt
../.venv/bin/python -B cert_gap.py 96 > output_cert.txt
```

---

## English version

# CH — The constrained Hessian of one blocking step around flat backgrounds

[D] proved · [C] certified with hypotheses, or open/conditional (stated each time) · [N] numerical (double) · [S] heuristic · [K] source. **Not refereed.** No new certificate on the nucleus: U remains open.

## 0. Outcome, in plain words

A block renormalization step splits the degrees of freedom of the fine lattice in two: the averages over 2³ blocks (which become the coarse-lattice field) and the mean-zero fluctuations inside the blocks (which are integrated out). The question was: does the fluctuation integral "know" whether the torus is twisted? If it knew extensively (proportionally to the volume) we would be back at Tomboulis's obstacle.

Answer, at Gaussian level (first order around flat configurations):

1. **[D]** The block constraint removes exactly the "dangerous" modes. The trivial sector has 9 constant modes (torons) which do not exist in the twisted sector; after the constraint the number of fluctuation modes is the same in both sectors, 21V/4, and none is free of cost. Torons and holonomies do not disappear: they all stay in the coarse field.
2. **[D]** The fluctuation Hessian has a uniform gap: spectrum in [8√3 − 12, 12] ⊂ [1.856, 12] in lattice units, for every torus size and every flat background (trivial, twisted, abelian torons). **[N]** The observed range is [2, 12].
3. **[D]** Hence the Gaussian fluctuation factor is the same in the two sectors up to an error exponentially small in the size, with explicit constants (§3). **[N]** The true value is far smaller than the bound: for the step 16³ → 8³ the difference between a twisted and the trivial sector is at most 6.0·10⁻⁴ in absolute value; for 32³ → 16³ it is 1.6·10⁻⁹. The proved bound drops below the threshold of U (459/140000) only from L = 146.
4. **What it is NOT.** It is not a bound on ε_j and it does not prove U. It says that one Gaussian fluctuation step creates no extensive difference between sectors; the comparison between the resulting effective action and the Wilson action at the next step (lattice corrections, P_UV) is untouched. It is a real but partial step (§4–§5).

## 1. Setup [D]

Torus L³, L even, SU(2), Wilson action. In the twisted sector m ∈ Z₂³∖{0} I use twisted boundary conditions (equivalent to the signs B_p): there is a flat configuration U^B with zero action (RUVT, exact on 3³). Write U = U^B·exp(i a·σ/2), a ∈ su(2) per link. To second order S = (β/8)‖d_B a‖² + O(a³), with d_B the covariant exterior derivative in the flat adjoint bundle. The factor β/8 is common to the sectors and, at equal rank, drops out of differences.

The flat adjoint bundle splits into three real line bundles: colour component c sees a character χ_c ∈ {0,1}³ (1 = antiperiodic in that direction). Trivial sector: χ_c = 0 for all three. Sector m: the three χ_c are the three nonzero vectors with χ·m = 0 (mod 2). (The holonomies are 1, iσ₁, iσ₂, iσ₃ up to sign; with the symplectic form ω on Z₂², χ_c(μ) = ω(a_μ, e_c) and the identity ω(a,e)ω(b,c) + ω(b,e)ω(c,a) + ω(c,e)ω(a,b) = 0 in dimension 2 gives χ_c·m = 0.) So single twist m = e_i: characters with 1, 1, 2 antiperiodic directions; |m| = 2: 1, 2, 3; |m| = 3: 2, 2, 2. The same formalism covers abelian torons: charged components see continuous phases θ ∈ T³.

From here on everything is **per component**: real scalar fields (complex for generic θ) on the torus with phase e^{iθ_ν} around each cycle, θ = πχ.

## 2. The effective constraint and the modes that remain

**Block average (Bałaban) [S for the citation, D for the rest].** For the coarse link c = (y, μ), y ∈ 2Z³, Bałaban's average is the mean over x ∈ B(y) of the transports U(Γ_{y,x})·U(x → x + 2e_μ)·U(Γ_{y+2e_μ, x+2e_μ})⁻¹, with Γ fixed contours inside the block. (Definition quoted from memory from Bałaban, CMP 95/96 (1984), 98 and 99 (1985); I did not reopen the sources. Any covariant average whose linearization in block axial gauge is the Q below gives the same results; different weights change only the constants.) Linearizing around a flat background, in a gauge flat on the block:

- (Q̃a)(c) = (Qa)(c) − [(τa)(y + 2e_μ) − (τa)(y)], with
- (Qa)(y, μ) = Σ_{x∈B(y)} [a_μ(x) + a_μ(x + e_μ)] (sum over the two links of each line; up to 1/16),
- (τa)(y) = mean over x ∈ B(y) of a(Γ_{y,x}), (Q₀λ)(y) = block mean of λ.

One has Q d = d′Q₀ and Q̃ dλ = d′(λ restricted to coarse sites). Block axial gauge (a = 0 on the 7 links of the contour tree of each block) kills τ.

**The fluctuation integral.** Φ_θ := log ∫ da δ(Q̃a) exp(−½‖da‖²) / (volume of the residual gauge group {λ = 0 on coarse sites}).

**Proposition 1 (axial form = Landau form) [D].** Up to sector-independent, block-local constants,

Φ_θ = −½ log det(QQ*) − ½ log det(K | ker Q) + log det(M),

where K = d*d + d P₀ d* on ker Q, M = P₀ d₀*d₀ P₀ on ker Q₀ (P₀ = projector onto functions with zero block mean; M is the Faddeev–Popov operator).
*Proof.* Every a is uniquely a_ax + dλ with a_ax axial and λ vanishing on coarse sites (Jacobian 1, triangular); on a_ax one has Q̃ = Q, so Φ = log ∫_{Ax} da δ(Qa)e^{−½‖da‖²}. Alternatively a = a_ax + dλ′ with λ′ ∈ ker Q₀ (unique; λ′ = λ − Q₀λ is a block-local linear map, the same in every sector); then Qa = Qa_ax and ∫ da δ(Qa)e^{−½‖da‖²} factorizes into the axial form times the orbit volume. On ker Q the kernel of d is exactly G = d(ker Q₀) (see Prop. 2), K is block diagonal with respect to G ⊕ G^⊥, equal to d*d on G^⊥ and isospectral to M on G; the orbit volume is det(M)^{1/2}. ∎
**[N]** Check: the differences Φ_χ − Φ_0 computed in the axial form (no basis at all) and in the Landau form agree to 10⁻¹² on 4³ and 8³ for the seven characters (`output_small.txt`).

**Proposition 2 (modes) [D].** Per component, with V = L³, V′ = V/8:
- Q has rank 3V′ in every sector; dim ker Q = 3V − 3V′.
- On ker Q, da = 0 implies a = dλ with λ ∈ ker Q₀ (plus a constant in the trivial sector). *Proof:* a closed = dλ + h with h harmonic (h = 0 if χ ≠ 0; h constant if χ = 0). Qa = d′Q₀λ + Qh; Qh = 16h is harmonic on the coarse lattice, d′Q₀λ is exact, so both vanish: h = 0 and Q₀λ is covariantly constant.
- Hence the **harmonic modes (torons) are excluded by the constraint**: 3 per component in the trivial sector (9 in all), 0 in the twisted one, but in both cases the number of physical fluctuation modes is 2(V − V′) per component, **common rank D = 6(V − V′) = 21V/4**, all with strictly positive Hessian. The residual gauge directions are V − V′ per component in both sectors.
- What stays in the coarse field: 3V′ variables per component, i.e. the coarse gauge field with its gauge modes, its holonomies and (trivial sector) the torons. The whole difference between Z_k and Z₀ is passed on to the coarse lattice.

**[N]** Counts verified on 4³ and 8³: harmonic 3/0, rank of Q 24 and 192, gauge zeros 56 and 448, rank 112 and 896.

## 3. Gap, range, local conjugacy, determinant bound

**Theorem 1 (uniform gap) [D].** For every even L and every flat background (every θ ∈ T³):
(a) M has spectrum in [2, 12].
(b) The Hodge Laplacian Δ_H = d*d + dd* restricted to ker Q is ≥ 2.
(c) K restricted to ker Q has spectrum in [8√3 − 12, 12], 8√3 − 12 = 1.8564…
**[N]** Observed: K | ker Q has spectrum in [2, 12] (minimum 2.0000 in the trivial sector; 2.152 and 2.584 in twisted sectors on 8³).

*Proof.* (a) For λ with zero mean on every block, ‖d₀λ‖² ≥ the sum over links internal to blocks; in a block-flat gauge this is the free Laplacian on the cube {0,1}³, eigenvalues 2(e₁ + e₂ + e₃), and zero mean excludes zero: ≥ 2‖λ‖² (intrablock Poincaré). Above: ‖d₀λ‖² ≤ 12‖λ‖².
(b) Weitzenböck identity on the cubic lattice with a flat connection: ⟨a, Δ_H a⟩ = Σ_μ Σ_ν ‖∇_ν a_μ‖². Fix μ and split the lattice into tubes of cross-section 2×2 along μ. Write a_μ = ā_μ + ã_μ, ā_μ = mean over the transverse 2×2 slice. Transverse links internal to the slice give Σ_{ν≠μ}‖∇_ν a_μ‖² ≥ 2‖ã_μ‖² (Laplacian of the square, eigenvalues 0, 2, 2, 4). Along μ: ‖∇_μ a_μ‖² ≥ ‖∇_μ ā_μ‖². On the tube ā_μ is a function f on the line and the constraint reads f(2j) + 2f(2j+1) + f(2j+2) = 0. With g_j = f(2j), f(2j+1) = −(g_j + g_{j+1})/2 and, in Fourier (c = cos P), longitudinal energy = 4(5 + 3c)|ĝ|², norm = 2(3 + c)|ĝ|², ratio 2(5 + 3c)/(3 + c) ≥ 2.
(c) ⟨a, Ka⟩ = ⟨a, Δ_H a⟩ − ‖Π₀ d*a‖², Π₀ = block mean. The sum of d*a over the block is the outgoing flux, Σ_μ 2(g^μ_{j+1} − g^μ_{j−1}); by Cauchy–Schwarz ‖Π₀d*a‖² ≤ (3/2) Σ_μ Σ_tubes Σ_j (g_{j+1} − g_{j−1})², symbol 6(1 − c²). Hence on the ā part: [4(5 + 3c) − 6(1 − c²)]/[2(3 + c)] = (7 + 6c + 3c²)/(3 + c) ≥ 8√3 − 12 (minimum at c = −3 + 4√3/3); on the ã part 2 remains. Above: K ≤ Δ_H ≤ 12. ∎

**Local basis [D].** ker Q₀ has the orthonormal block Haar basis (7 per block). ker Q has the local basis B (21 per block): for each μ, the 6 vectors "non-constant transverse Haar × position along μ" (orthonormal, supported in the block) and one vector constant on the cross-section with profile (−½, 1, −½)/√6 along μ (support: the block and one slice of the previous one). The Gram matrix B*B has spectrum in [2/3, 4/3], and **det(QQ*)/det(B*B) is a constant** (64 per block momentum with the unnormalized basis; checked [N]). Therefore

Φ_θ = −½ log det S_θ + log det M_θ + const.,  S = B*KB.

- S: dimension 21V/8 per component, **range r = 2 blocks** (25 nonzero Fourier coefficients, [N]), spectrum in [(2/3)(8√3 − 12), 16] ⊂ [1.237, 16] **[D]**; in [1.319, 12.014] **[C]** (`cert_gap.py`: grid 96³/2 with second-order remainder; hypotheses: double arithmetic, LAPACK/FFT errors ≪ 10⁻⁶; no intervals); observed [4/3, 12] **[N]**.
- M: dimension 7V/8 per component, **range r = 1 block**, spectrum in [2, 12] **[D]**.

**Local conjugacy [D].** Q, Q₀, d, P₀, B are built from local flat transports. S_θ and M_θ are the same block-translation-invariant kernel on Z³, wrapped onto the torus with the phase e^{iθ·n} for winding n. In Fourier: N_θ = ⊕_φ N(φ), φ = (2πn + θ)/h, h = L/2, with N(φ) a trigonometric polynomial of degree r.

**Lemma 2 (determinant) [D].** Let N_θ be as above, of dimension D, range r, spectrum in [c, C], and m* = ⌈h/r⌉ = ⌈L/(2r)⌉. Then Tr p(N_θ) = Tr p(N_0) for every polynomial p of degree < m*, and

|log det N_θ − log det N_0| ≤ 4D q^{m*}/[m*(1 − q)],  q = (√C − √c)/(√C + √c).

RUVT's form, 2Dρ^{m*}/[m*(1 − ρ)] with ρ = 1 − c/C, also holds and is weaker.
*Proof.* tr N(φ)^m is a trigonometric polynomial of degree ≤ mr in each φ_ν; summing over the grid of step 2π/h kills all frequencies that are not multiples of h, and the zero frequency does not depend on θ. So for mr < h the traces coincide. For x ∈ [c, C], x = A(1 + q² − 2qt) with t ∈ [−1, 1], and log x = log A − 2Σ_{j≥1} q^j T_j(t)/j; truncating at j < m* the uniform error is ≤ 2q^{m*}/[m*(1 − q)], and each of the two traces contributes at most D times that. The ρ form follows from the series of log(1 − (1 − x/C)). ∎

**Theorem 3 (Gaussian step) [D].** For every twisted sector m, summing over the three components,

|Φ_m − Φ_0| ≤ 3·(½E_S + E_M),  E_S = 4·(21V/8)·q_S^{⌈L/4⌉}/[⌈L/4⌉(1 − q_S)],  E_M = 4·(7V/8)·q_M^{L/2}/[(L/2)(1 − q_M)],

with q_M = (√12 − √2)/(√12 + √2) ≤ 0.4203 and q_S ≤ 0.5649 [D] (or q_S ≤ 0.5022 [C]). The same holds, per component, for every abelian flat background (torons): the fluctuation factor is constant over the whole moduli space of flat connections up to this error.

| L | bound [D] | bound with [C] constants | ρ form (RUVT) |
|---|---|---|---|
| 64 | 6.38·10¹ | 8.50 | 1.84·10⁵ |
| 128 | 2.75·10⁻² | 5.58·10⁻⁴ | 1.14·10⁵ |
| 160 | 4.45·10⁻⁴ | 3.53·10⁻⁶ | 7.02·10⁴ |
| 256 | 1.27·10⁻⁹ | 5.99·10⁻¹³ | 1.11·10⁴ |

The bound drops below 459/140000 from L = 146 [D] (L = 118 with the [C] constants) and below 10⁻⁶ from L = 206 (166). The ρ form does not drop below the threshold for L ≤ 800. (Values rounded up; `output_cert.txt`.)

**True values [N]** (`output_decay.txt`; Δ_j = Φ(χ with j antiperiodic directions) − Φ(0), per component):

| step | Δ₁ | single twist (2Δ₁ + Δ₂) | \|m\| = 2 (Δ₁ + Δ₂ + Δ₃) | \|m\| = 3 (3Δ₂) |
|---|---|---|---|---|
| 4³ → 2³ | −3.772·10⁻¹ | −1.494 | −2.207 | −2.219 |
| 8³ → 4³ | −3.380·10⁻² | −1.352·10⁻¹ | −2.026·10⁻¹ | −2.027·10⁻¹ |
| 12³ → 6³ | −2.024·10⁻³ | −8.095·10⁻³ | −1.214·10⁻² | −1.214·10⁻² |
| 16³ → 8³ | −9.977·10⁻⁵ | −3.991·10⁻⁴ | −5.986·10⁻⁴ | −5.986·10⁻⁴ |
| 20³ → 10³ | −4.398·10⁻⁶ | −1.759·10⁻⁵ | −2.639·10⁻⁵ | −2.639·10⁻⁵ |
| 24³ → 12³ | −1.802·10⁻⁷ | −7.208·10⁻⁷ | −1.081·10⁻⁶ | −1.081·10⁻⁶ |
| 32³ → 16³ | −2.66·10⁻¹⁰ | −1.06·10⁻⁹ | −1.58·10⁻⁹ | −1.58·10⁻⁹ |

The sign alternates as (−1)^{h+1} (positive for h = 3, 5, 7). The dominant part is explicit **[D]**: the constraint Jacobian gives, per antiperiodic direction, −h² log[(1 + (−q₀)^h)/(1 − (−q₀)^h)] with q₀ = 3 − 2√2, i.e. rate arccosh 3 = 1.763 per block (0.881 per site); the rest (Hessian and Faddeev–Popov) decays faster. The observed rate between L = 16 and 28 is 0.78–0.81 per site (0.93–0.95 with the volume factor removed). For comparison, the same difference for the **unconstrained** determinant does not decay at all: −2.73 at L = 8, −4.12 at L = 16, −5.51 at L = 32 (it grows like log L: the effect of the slow modes). Torons: the maximum of |Φ_L(θ) − Φ_L(0)| over a 5³ grid of θ is attained at θ = (π, π, π) and coincides with Δ₃.

## 4. What is missing for the full step

Exact identity to keep in mind: Z_k(fine) = ∫ dV e^{−S′_k(V)}, so F_k is exactly preserved by blocking. The content of the step is the **structure of S′**: "S′_k and S′_0 are the same local functional, up to terms that wind around the torus". Theorems 1–3 prove this for the Gaussian vacuum constant on flat backgrounds. Missing:

1. **Non-flat small-field backgrounds [C, open].** For coarse V with plaquettes close to 1 the Hessian is a local perturbation of the flat one; the gap 1.856 leaves room, but the estimate must be done (local conjugacy only approximate, exponentially decaying bases for the minimizer U_min(V)).
2. **Jacobians [C, open].** Haar measure in the a coordinates, Jacobian of the nonlinear δ, nonlinear Faddeev–Popov: these are local covariant functionals, so the same cancellation is expected; it is not written.
3. **Non-Gaussian terms [C, open].** Cluster expansion of the interacting part with parameter β^{−1/2}: the core of Bałaban's work, to be redone here with control of the terms that wind around the torus.
4. **Large fields [C, open].** Large-field regions, including those winding around the torus; with twisted boundary conditions there are no cuts, but the estimates must be redone in the twisted sectors.
5. **Conserved modes and holonomies [D at Gaussian level].** They do not obstruct the fluctuation step: the constraint excludes them and the rank is common (Prop. 2). They stay in the coarse field down to the last scale, where they are not Gaussian.
6. **Common normalization [D at Gaussian level].** The factor det(QQ*)^{−1/2} depends on the convention ∫ dV δ(V − Ū) = 1; it is included, and is in fact the dominant term of the sector dependence.
7. **The comparison with Wilson (P_UV) [C, open; the decisive point].** ε_j = F_{k,j+1} − F_{k,j} compares the Wilson action at two cutoffs. After one exact step, S′ is not the Wilson action at β_j: it differs by irrelevant terms that are of order 1 in lattice units. Their influence on F_k is small only because F_k is dominated by modes of wavelength ~ L; heuristically ε_j = O(1/β_j) + O(1/L_j²), geometrically summable **[S]**, with unknown sign (`puv-sign/`). A brute-force bound |F_k[S′] − F_k[S_W]| ≤ 2 sup|S′ − S_W| is extensive: this is where one falls back into the obstacle.

**Is Gaussian control enough in some regime? No.** (i) At small field and large β it only gives items 5–6 and the vacuum constant; (ii) the regime in which everything is Gaussian down to the last scale is ℓ → 0, where the twisted sector is isolated and the periodic one has the torons: there r_k → 0 and F_k → ∞ **[S]**, the direction opposite to U; (iii) U lives at ℓ of the order of Λ, where the last steps (L_j of the order of ℓ, β_j = 4L_j/ℓ not large) are not perturbative. Precise conditional statement **[C]**: if (H1) for j ≥ J the effective actions in the sectors are locally conjugate up to tails ≤ C V_j e^{−κL_j} (small field + large fields, i.e. items 1–4), and (H2) a non-extensive stability bound of F_k with respect to irrelevant terms holds, |F_k[S_j^{eff}] − F_k[S_W(β_j)]| ≤ η_j with Σ η_j small, then ε_j ≤ η_j + η_{j+1} + C V_j e^{−κL_j} is summable. (H2) is P_UV and follows from nothing here.

**Bookkeeping [N].** For the last step onto a coarse lattice n, the Gaussian sector dependence (absolute value, worst of the three twist types) is 0.203 for n = 4, 1.3·10⁻² for n = 6, 6.0·10⁻⁴ for n = 8, 2.7·10⁻⁵ for n = 10, against the threshold 3.28·10⁻³; earlier steps contribute a geometric series. So the terms that wind around the torus are negligible with respect to U only for coarse lattices with n ≥ 8.

## 5. Verdict

- **Proved [D]:** axial/Landau equivalence (Prop. 1); common rank 21V/4 and exclusion of torons (Prop. 2); uniform gap [8√3 − 12, 12] for K, [2, 12] for M and for the constrained Δ_H (Thm. 1); range 2 blocks and local conjugacy; exponential bound on the determinant ratio with explicit constants, uniform over all flat backgrounds (Lemma 2, Thm. 3); closed form of the dominant term.
- **Certified with hypotheses [C]:** spectrum of S in [1.319, 12.014] (double, no intervals).
- **Numerical [N]:** observed spectrum [2, 12]; tables of differences; agreement of three independent computations (dense axial, dense Landau, Bloch) to 10⁻¹² on 4³ and 8³.
- **Open [C]:** items 1–4 and 7 of §4; U.
- **Is it a real step towards U?** Yes, but a small one. It removes two concrete objections: the zero-mode mismatch (9 versus 0) does not break the fluctuation step, and the Gaussian vacuum constant generates no extensive difference between sectors. The mechanism (locality + local conjugacy ⇒ cancellation up to winding) is the right antidote to Tomboulis's obstacle, and is now proved with constants in a non-trivial case. **But it does not bypass P_UV**: the comparison with the Wilson action at a different cutoff requires non-perturbative control of the irrelevant terms in the twisted sectors (extended Bałaban, `lit-balaban-twist/`), and there the error becomes extensive again unless one has an infrared stability bound, which we do not have.
- **Limits:** the definition of Bałaban's average is quoted from memory; the rigorous bound is useful only from L = 146 (the true value is negligible already at L = 16); no estimate beyond Gaussian order.

## Files and reproduction

- `chlib.py` — operators (Bloch form on one cell and dense form on the torus); `batch.py` — vectorized version.
- `check_small.py` → `output_small.txt`: 4³ → 2³ and 8³ → 4³, ranks, spectra, three independent computations (≈ 20 s).
- `check_decay.py` → `output_decay.txt`: sector differences up to L = 32, rate, torons, unconstrained comparison (≈ 1 min).
- `cert_gap.py` → `output_cert.txt`: spectrum of S over the whole Bloch torus and table of bounds (≈ 4 min).

```sh
cd constrained-hessian
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
../.venv/bin/python -B check_small.py 4 8 > output_small.txt
../.venv/bin/python -B check_decay.py > output_decay.txt
../.venv/bin/python -B cert_gap.py 96 > output_cert.txt
```
