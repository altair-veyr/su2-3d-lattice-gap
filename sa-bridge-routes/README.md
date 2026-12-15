# sa-bridge-routes — Le strade aperte dal ponte con Sussman–Alpöge

> **Nota del referee (RR2, GPT, 12 dic) sulla SEZIONE 2: corretto con correzioni** (`review-sa-bridge-routes-2/`; `check.py` rieseguito dal coordinatore). Lemma A dimostrato; §2.8 dà il gap reticolare uniforme sotto le ipotesi dichiarate. Per il gap basta una coppia di tori per ciascun β; la prova del limite di δ_K usa anche le scale successive; un solo t* dà il gap lungo la relativa successione di β. **Budget sufficienti dimostrati, col fattore 0,1401: 0,04461 per δ e 0,03508 per X a L = 13.** P3 resta aperta; la stabilità UV pubblicata di Bałaban lascia da controllare il difetto bilanciato. Ising 2D riprodotto (massimo 0,3333 su 60 casi). La SEZIONE 3 non è ancora rivista.


> **Nota del referee (RR1, GPT, 12 dic) sulla SEZIONE 1: corretto con correzioni** (`review-sa-bridge-routes/`; `check.py` rieseguito dal coordinatore). R1 dà il gap reticolare uniforme lungo il raffinamento assumendo (PER) e la disuguaglianza al limite; la soglia 1/160 viene da Δ ≤ 8δ_SA e dal criterio Δ < 1/20. Il limite periodico di BM(6) segue nella bozza senza (Hess) (verificato). **Correzione:** il maggiorante dimostrato è δ_SA ≤ 0,1401·Δ (il fattore 0,1386 usa la ricorrenza quadratica oltre il dominio verificato). Anomalia G3/G4 (+0,00105 ± 0,00033, χ² = 55,6 su 30 punti) confermata, causa indeterminata. La SEZIONE 2 non è ancora rivista.

> **Referee note (RR1, GPT, 12 Dec) on SECTION 1: correct with corrections** (`check.py` rerun by the coordinator). R1 confirmed under (PER) and the limit inequality; BM(6)'s periodic limit does not use (Hess). Correction: the proved bound is δ_SA ≤ 0.1401·Δ (not 0.1386). G3/G4 anomaly confirmed, cause undetermined. Section 2 not yet reviewed.


*English version below: [English version](#english-version)*

Claude Fable 5.2, 12 dicembre 2026. **Stato di review: non rivisto.** Analisi più un piccolo script di contabilità numerica
(`routes.py` → `out_routes.txt`, 1 thread, < 1 s, legge solo `coverage-map/map5_deltas.json`). **Nessun certificato nuovo.**
Scritto solo in `sa-bridge-routes/`. `review-sa-bridge/` era vuota al momento della scrittura (referee GPT non ancora arrivato);
`hess-check/` non esisteva e non ne duplico il lavoro.

**Etichette.** [D] dimostrato/dedotto qui o in un filone citato (elementare salvo indicazione); [D|A] dedotto **assumendo**
enunciati [A]; [A] affermato da Sussman–Alpöge (SA), non verificato da noi; [K] letto alla fonte (riga di
`sa-3d/src/YM3_II.tex`, HEAD del 27 nov); [N] numerico (Monte Carlo, errori statistici); [S] modello o stima; [C] aperto.
Le fonti SA sono di terzi, scritte in gran parte da LLM e dichiarate non verificate dagli autori: qui solo parafrasi e rimandi.

## 0. Esito in breve

1. **Attenzione a due «δ» diversi [K+D].** Il δ di BM(6) è l'**eccesso di energia libera del cubo periodico**,
   δ_SA = log Z − |N|·P (r.17731), non il nostro difetto di twist δ = 1 − Z_k/Z₀. Che δ_G2 ≈ 0,006 a ℓ_m = 8 sia vicino
   alla soglia 0,00625 è una **coincidenza numerica**. Il dizionario corretto è δ_SA(n) = Σ_{j≥0} 8^{−(j+1)} Δ(2^j n) [D], da
   cui Δ/8 ≤ δ_SA ≤ 0,1386·Δ quando Δ < 1/20.
2. **Strada 1 (senza (Hess)) — la migliore.** BM(6) riguarda solo cubi **periodici** e usa solo il confronto fra due cutoff
   sui tori periodici ((M4)(ii)): niente settori twistati, niente box misti, niente (Hess) [K]. Teorema condizionale minimo
   (§1): *[convergenza di δ_K sui cubi periodici, affermata da SA] + [δ_∞(t\*) < 1/160 in un punto] ⇒ gap uniforme nel cutoff*,
   con il nostro lemma di raddoppio al posto della loro parte infrarossa. Numericamente [N/S], a taglie ℓ_m = 9–11 la
   stima superiore a 2σ di δ_SA è 0,42–0,87 della soglia 1/160 (0,31–0,63 di 0,008625); a ℓ_m = 8 **non** c'è margine.
3. **Strada 2 (P3 come calcolo finito) — chiusa.** È il Teor. BM(1),(5) di SA («un cutoff decide»); il solo margine impone
   più di 10¹⁵¹ siti per lato per **ogni** L ammesso (ricalcolato: L = 13 dà 10^151,5). L'esponente 1/10 è in a, non in L:
   L piccolo non aiuta. Il certificato a n = 2 non è utilizzabile come Δ_K.
4. **Strada 3 (BI e i nostri dati).** BI riguarda solo l'ultimo passo del nostro telescopio (toro n×2n×2n). La parte di
   twist del limite su e è ≤ 0,018 a 2σ in tutti i 15 punti n = 4, 6, 8, ℓ_m = 6–11: margine ≥ 3,9 su 0,069, limitato dal
   rumore [N]; con le energie misurate e ≈ 10⁻⁵ a ℓ_m = 8 [N+S]. Nel modello il bordo di BI è a ℓ_m(l) ≈ 4,4 [S].
5. **Verdetto.** La strada 1 riduce le ipotesi SA a **un solo enunciato periodico**; resta P3 nella forma δ, che è il contenuto
   non perturbativo. Primo lemma: §5.

---

## 1. Strada 1 — La via senza (Hess): BM(6)

**Che cosa chiede esattamente BM(6) [K, r.26249; prova r.27100].**
- *Quale δ:* δ_K(ℓ) = log Z(N³) − N³·P(β), con P = inf log Z/|N| su tutte le scatole (r.17731), N = ℓ/a_K, β = L^K b. È una
  quantità del solo settore periodico (classe 0).
- *Quali geometrie:* cubi periodici di lato fisico ℓ ∈ 2L^ℤ, cioè lato reticolare N = 2L^{m+K}; L blocco dispari ammesso
  (L ≥ 13 negli enunciati di esistenza, L > 2,13·10¹⁹ per le soglie esplicite, BM(7)).
- *Quale successione:* β_K = L^K b, b > 0 reale qualsiasi; il limite δ_∞ dipende solo da t = ℓ/b = N/β (la nostra ℓ = 4t).
- *Che cosa afferma [A]:* il difetto a L pieghe D_L(N) = L³F(N³) − F((LN)³) converge con tasso C·K^{p₀}·L^{−K/10};
  δ_K → δ_∞ uniformemente sui compatti di etichette; δ_∞ continua; dicotomia: δ_∞ ≥ 0,008625 ovunque, oppure
  δ_∞(t₀) < 0,008625 in un punto e allora decadimento esponenziale per t ≥ 2t₀ (⇔ BI).
- *Che cosa usa [K]:* BM(1), cioè (M4)(ii) sui due tori ℓ e Lℓ, più disuguaglianze esatte su un reticolo
  (C-361-6(1), C-361-7(c)). **Non** usa (Hess); la clausola con (Hess) è la (5).
- *Limite [D]:* la convergenza è per D_L e δ, non per Δ = D₂: il cubo doppio 4L^m non è L-adico. Non serve: Δ ≤ 8δ.

**Lemma R1.a (dizionario δ_SA ↔ Δ) [D].** Poiché Δ(n) = 8 log Z(n³) − log Z((2n)³) ≥ 0, log Z(n³)/n³ decresce lungo i
raddoppi e la somma telescopica dà δ_SA(n) = Σ_{j≥0} 8^{−(j+1)} Δ(2^j n). Quindi Δ(n) = 8δ_SA(n) − δ_SA(2n) ≤ 8δ_SA(n).
Con il lemma di raddoppio Δ(2n) ≤ 16Δ(n)² [D, rivisto, `scale-question/`]: se Δ(n) < 1/20 allora δ_SA(n) ≤ 0,1386·Δ(n)
< 0,00693 < 0,008625 (`out_routes.txt` §A). Conseguenze: (i) δ_SA < 1/160 ⇒ Δ < 1/20; (ii) Δ < 1/20 su un reticolo ⇒ su
quel reticolo vale anche il criterio δ di SA; (iii) il limite su δ_SA ottenuto dal raddoppio è sotto 1/160 se e solo se
Δ < 0,04556. I due criteri differiscono di un fattore fra 1 e 1,38.

**Teorema R1 (forma più debole che so formulare) [D|A].** Ipotesi:
- **(PER) [A]** per un L dispari, ogni ℓ ∈ 2L^ℤ e b in un compatto: δ_K(ℓ) → δ_∞(ℓ/b) uniformemente, δ_∞ continua
  (prima metà di BM(6); è conseguenza del solo confronto periodico (M4)(ii));
- **(P3δ) [C]** esiste t\* con δ_∞(t\*) < 1/160.

Allora per ogni b e ℓ = 2L^m con ℓ/b = t\* esiste K₁ tale che per K ≥ K₁ il reticolo di Wilson a β_K = L^K b soddisfa
Δ(2L^{m+K}; β_K) ≤ 8δ_K < 1/20, e il lemma di raddoppio [D, rivisto; criterio astratto in Lean] dà un gap della matrice di
trasferimento uniforme nel volume, m/g² > 0,306/(4t\*), **uniforme in K**. Con la soglia di SA 0,008625 al posto di 1/160
la conclusione passa da δ ≤ x₀/8 ⇒ e ≤ 0,069 (C-361-6(1)) e dal Teor. BH (rivisto da due referee-modello,
`review-sa-bh/`, `review-sa-bh-gpt/`). Per ogni β grande (la (C) letterale) serve in più il decadimento di BM(6) [A].
*Prova.* Convergenza uniforme + continuità danno δ_K < 1/160 definitivamente; poi Lemma R1.a(i). ∎

**Che cosa si guadagna e che cosa no [D].** Rispetto al ponte di `sa-bridge/` spariscono (Hess), AS(2)–(4), i box misti e
ogni controllo UV dei settori twistati: resta **un** enunciato sul settore periodico. La parte infrarossa è nostra e
verificata. Non si guadagna nulla su P3: senza (PER) l'ipotesi «Δ(2L^{m+K}; L^K b) < 1/20 per ogni K grande» basta da sola
(è (C) lungo una successione); (PER) la trasforma in **una** disuguaglianza sull'oggetto limite, aperta in t. I twist
restano utili solo come **strumento di misura**: su ogni reticolo Δ ≤ W + Δ⁰ [D].

**I nostri numeri soddisfano (P3δ) «con margine» a taglia più grande? [N/S]** (`out_routes.txt` §B). Stima superiore:
Δ ≤ W_hi + 2σ + Δ⁰, con W_hi nella forma subadditiva troncata a δ ≥ 0, Δ⁰ = 8·10⁻⁴ [S, `coverage-map/` Sez. 4], poi Lemma R1.a.

| n | ℓ_m | t = n/β | Δ (sup. 2σ) | δ_SA ≤ | / (1/160) | / 0,008625 |
|---|---|---|---|---|---|---|
| 4 | 9 / 10 / 11 | 1,652 / 1,794 / 1,931 | 0,0248 / 0,0225 / 0,0361 | 0,00327 / 0,00295 / 0,00486 | 0,53 / 0,48 / 0,78 | 0,38 / 0,35 / 0,57 |
| 6 | 9 / 10 / 11 | 1,787 / 1,948 / 2,105 | 0,0317 / 0,0278 / 0,0200 | 0,00423 / 0,00369 / 0,00261 | 0,68 / 0,60 / 0,42 | 0,50 / 0,43 / 0,31 |
| 8 | 9 | 1,872 | 0,0396 | 0,00538 | 0,87 | 0,63 |
| 6 | 8 | 1,620 | 0,0508 | 0,00705 | 1,13 | 0,82 |
| 4, 8, 12 | 8 | 1,505 / 1,692 / 1,777 | > 0,0554 | nessuna conclusione | — | — |

Lettura: **a ℓ_m = 8 non c'è margine** (siamo sul bordo di U); **a ℓ_m = 9–11 la disuguaglianza regge a 2σ** con rapporto
0,42–0,87, **limitato dal rumore** di G3, G4 (σ ≈ 0,002 ciascuno) e dal valore di modello di Δ⁰, non dalla fisica (nel
modello di stringa W cala come e^{−σ·area}). Limiti: (i) n = 4, 6, 8 non sono K → ∞; (ii) a t fisso la scatola a cutoff
finito è più grande in ℓ_m di quella limite (ℓ_m/ℓ = 0,993(1 + 0,9/β)): il punto n = 6, ℓ_m = 10 ha t = 1,948, il cui
limite è ℓ_m = 7,74, sotto il bordo. La traduzione in t\* usa quindi la stabilità in n a ℓ_m fisso (κ ≈ 1, ±20 %, n = 4–12)
[N] come ipotesi di lavoro [S]: t\* ≈ 2,3–2,8 (ℓ_m limite 9–11), ℓ\* = 4t\* ≈ 9–11; (iii) Δ⁰ è di modello; (iv) G3, G4 non
sono compatibili con zero in media: +0,00105 ± 0,00033 su 30 punti, χ² = 55,6 (§F): un piccolo difetto reale o un
sistematico da capire.

**Verdetto strada 1.** Formulabile e la più economica in ipotesi. Avvicina al gap nel senso logico (toglie (Hess) e i twist
dal lato UV), non in quello sostanziale: (PER) è una bozza LLM non verificata e (P3δ) è aperta.

## 2. Strada 2 — P3 come calcolo finito

**È già un teorema di SA, con il conto dei costi [K].** BM(1) (r.26236–26240): |X_{K'} − X_K| ≤ η_K per K ≥ K⋆, quindi
«X_{K₁} ≤ y − η_{K₁} a un solo K₁» decide; BM(5) lo ripete per e sotto (Hess). BM(7) (r.26250): η_K ≥ 48·ς(L)·L⁶·k^{5/2}·L^{−k/10}
indipendentemente dalle altre costanti.

**Ricalcolo [N, `out_routes.txt` §D].** Imponendo η ≤ y₀ = L³·0,069/8, il lato minimo L^k vale: 10^151,5 (L = 13),
10^156,4 (L = 33), 10^166,4 (L = 101), 10^212 (L = 10⁴ + 1), 10^657 (L = 2,13·10¹⁹). Concorda con il «più di 10¹⁵²» di SA
ed è **crescente** in L: il minimo è al più piccolo L.

**L piccolo (L = 2)? [K+D]** No: L deve essere dispari (≥ 13); il nostro fattore 2 è un raddoppio infrarosso, non un
blocco RG. E non servirebbe: il tasso L^{−K/10} = a_K^{1/10} è una potenza del passo, indipendente da L. Con errore C·a^p e
margine 0,01 servono n ≥ (C/0,01)^{1/p} siti (§E): p = 1/10 dà 10²⁰ già con C = 1.

**Costanti stimabili? [K]** No: fra le condizioni di soglia c'è γ^{−2} ≥ (2L)^{1602} (r.27108), cioè β ≥ 10^{2267} già a
L = 13, prima che K⋆ scatti.

**E con il tasso fisico? [N+S]** I dati mostrano una correzione di scala 0,9/β (ordine a). Se un teorema desse C·a con
C fra 1 e 100, servirebbero n ≈ 10²–10⁴: Monte Carlo sì, certificato no (i nostri certificati arrivano a n = 2).

**Il lato grosso certificato come Δ_K? [D]** No, per tre ragioni. (i) n = 2, β = 0,6129 è accoppiamento forte, fuori da
K ≥ K⋆. (ii) È il membro K + m = 0 della successione 2L^j a t = 3,263, ma lontano dal limite: il bordo di U è a ℓ = 11,2 per
n = 2 contro 6,1–6,9 per n = 4–8 [N]. (iii) Non c'è monotonia in K (§4b). Resta utile come ancora esatta: lungo quella
successione il termine K = 0 è certificato (W ≤ 0,0256, Δ⁰ ≤ 6,6·10⁻⁴) e i successivi (n = 26, β ≈ 8; ℓ_m ≈ 14) sarebbero
enormemente sotto soglia [S], ma nulla lo dimostra.

**Verdetto strada 2.** Chiusa con le costanti di SA; richiederebbe un tasso di ordine a con costante O(10) **e** certificati
a n ≈ 10², entrambi fuori portata.

## 3. Strada 3 — Dove SA usano BI e che cosa dicono i nostri dati

**Dove entra BI [K].** Definizione C-361-2 (r.26144–26148): e(l_K) ≤ x₀ ≤ 0,069 a ogni K ≥ K₀, a β = L^K b, l_K = ℓ₀/2a_K.
È dichiarata ipotesi esterna (r.26096) ed è la premessa di: BK = C-361-3 (r.26157: stato unico, limite unico, vuoto unico,
gap, legge d'area), BL = C-361-4 (r.26211: trasporto fra etichette), le equivalenze BM(4),(6), e delle parti su confinamento
(r.186). Lettura spettrale (Oss. C-361-18, r.26152): BI equivale, a meno di costanti, a una **somma termica**
r = Σ_{i≥1}(λ_i/λ₀)^{l} piccola sulla sezione 2l×2l (r ≤ 0,0351 basta).

**Traduzione [D].** e(l) è il terzo passo del nostro telescopio (toro l×2l×2l, peso 1): e ≤ 2(−log p₀,₃) + d⁰₃, con
1 − p₀,₃ ≤ δ_G4. BI è quindi **meno esigente** di U ∧ N: non vede i due tori più piccoli, che dominano W.

**Dati [N] (`out_routes.txt` §B, C).**
- *Parte di twist:* 2(−log(1 − δ_G4)) a δ_G4 + 2σ è ≤ 0,018 in tutti i 15 punti (n = 4, 6, 8; ℓ_m(l) = 6–11; t = 1,19–2,11):
  margine ≥ 3,9 su 0,069, **anche a ℓ_m = 6, 7 dove U fallisce** (W ≈ 0,2–0,9). Il margine è il rumore di G4.
- *Con le energie misurate* (`coverage-map/` Sez. 4): sulla sezione 2l×2l a ℓ_m(l) = 8, l·E₁ = 11,6 (n = 4) e 12,8 (n = 6),
  quindi r ≈ 10⁻⁵ e e ≈ 10⁻⁵ [N per le energie, S per il conteggio degli stati]: quattro ordini sotto 0,069.
- *Bordo di BI nel modello [S]:* r = 0,035 a ℓ_m(l) ≈ 4,4 (t ≈ 1,1; ℓ₀/b ≈ 2,2), dominato dai toreleoni. **Non misurato.**

**Come offrire i dati a SA (proposta).** (1) Una tabella nelle loro variabili: lato N, β, t = N/β, forma della scatola,
classe z, r[z] ± errore, per N = 2 (certificato, tre cifre), 3, 4, 6, 8, 12. (2) Le energie E_G, E_F sulle sezioni, da cui la
somma termica della loro Oss. C-361-18. (3) Dichiarare i limiti: Monte Carlo, N ≤ 12, β ≤ 6,8, nessun K → ∞; è evidenza
che vale il secondo ramo della dicotomia BM(6), non una prova. (4) Offrire la misura che a loro serve e che noi non
abbiamo: e(l) come somma termica a t(l) ≈ 1,0–1,5 per N = 4, 6, 8, 12, per localizzare il bordo di BI. (5) In cambio
chiedere: stato di (PER) senza (Hess), e la domanda 2 di `sa-bridge/` §4.

**Verdetto strada 3.** I dati sostengono BI con ampio margine a taglie ℓ_m(l) ≥ 6 [N/S]; utile come scambio, non come prova.

## 4. Altre strade

**(a) Etichetta migliorata [D|A + N].** Per l'uniformità sui compatti in (PER), la successione β_K = L^K b + c ha lo stesso
limite. I dati indicano c ≈ 0,9 (ℓ_m ∝ n/(β − 0,9) al primo ordine): toglie la correzione dominante. Utile per estrapolare,
non per dimostrare.

**(b) Monotonia o convessità in K [N].** Chiusa. A t fisso, per n ≥ 4 il difetto di twist **cresce** con n (ℓ_m cala con β):
i valori a cutoff finito stanno sotto il limite, il verso sbagliato per un certificato. Da n = 2, 3 a n = 4 invece cala.

**(c) BH a β fisso con il nostro seme [D, rivisto].** Già fatto (`review-sa-bh*/`): sulla banda [1,50; 1,80] dà stato
periodico unico e legge d'area. È un risultato reticolare; usare e ≤ 0,069 invece di X < 1/20 allargherebbe un poco la banda
[S], senza toccare il continuo.

**(d) P3 come problema spettrale a volume finito [D|A].** Per BM(6) e l'Oss. C-361-18, P3 dice che la somma termica
dell'Hamiltoniano del continuo sul toro ℓ×ℓ, a tempo ℓ, è sotto una soglia numerica: cioè ℓ·E₁(ℓ) grande a **una** taglia
intermedia. Non è perturbativo: le stime a priori di BM(6) (δ_∞(ρt) ≤ 3ρ²δ_∞(t), t^{−3}δ_∞ non crescente) non portano il
regime di piccolo t (δ ≈ log(1/t) + 2,09) sotto 0,008625. Ma è un problema su un Hamiltoniano a volume finito e a una sola
taglia (terreno di Lüscher–van Baal; `small-volume-3d/`). L'operatore limite esiste solo sotto (Hess) (AS(3)).

**(e) Finestra intermedia di β.** Irrilevante per il continuo. Per ogni β reticolare la dicotomia a β fisso (C-361-6(2))
più la continuità in β danno una copertura finita di [1,80; β₀] solo se il gap vale a ogni β: nessuna informazione nuova.

**(f) Controlli incrociati a basso costo [proposta].** I nostri certificati a n = 2 verificano al computer enunciati esatti
di SA su un reticolo (per esempio log(1 + r) ≤ e ≤ 2 log(1 + r)); le costanti dei cubi piccoli di AS(5) (r ≈ 0,10868·t)
si possono confrontare con Monte Carlo a piccolo t (non abbiamo dati). Aumenta la fiducia nel dizionario.

## 5. Verdetto complessivo e primo lemma

**Strada più promettente: la 1.** Enunciato: *(PER) + (P3δ) ⇒ gap 3D uniforme nel cutoff lungo le successioni di SA.*
Ipotesi minime: un solo enunciato UV, periodico, senza (Hess) e senza twist; una sola disuguaglianza al limite; infrarosso
nostro e verificato. Onestà: (PER) è [A] (bozza LLM non verificata; non segue dalla stabilità UV pubblicata di Bałaban, che
dà stime di volume, non la convergenza delle differenze); (P3δ) è [C] ed è tutto il contenuto non perturbativo; i nostri
dati la sostengono [N/S] a ℓ_m = 9–11, non a ℓ_m = 8.

**Primo lemma concreto.**
- **R1.a [D, qui, da far rivedere]:** δ_SA(n) = Σ 8^{−(j+1)}Δ(2^j n); Δ < 1/20 ⇒ δ_SA ≤ 0,1386·Δ.
- **R1.b [da scrivere]:** isolare (PER) come scatola nera. *Se per i tori ℓ e Lℓ vale |D_{L,K+1} − D_{L,K}| ≤ C·K^{p₀}·L^{−K/10}
  uniformemente sui compatti di etichette, allora δ_K(ℓ) converge uniformemente a una δ_∞(t) continua.* La prova usa solo
  disuguaglianze esatte su un reticolo (δ = Σ_s L^{−3(s+1)}D_L(L^s N); δ(ρN) ≤ 3ρ²δ(N)) e convergenza dominata; nessun RG.
  Poi un referee indipendente controlla la derivazione di quell'unica ipotesi da (M4)(ii) (r.26292, 26743, 27100).

**Misura più utile [S].** Portare σ(δ_G3), σ(δ_G4) a ≈ 3·10⁻⁴ a ℓ_m = 9, 10 per n = 6, 8, e misurare Δ⁰: il rapporto a 2σ
scenderebbe da 0,4–0,9 verso ≈ 0,2 della soglia.

## 6. Limiti e riproduzione

Non verificato: nessuna prova di SA (solo enunciati e schemi di prova letti alle righe citate); il lemma Δ(2n) ≤ 16Δ(n)²
è usato come dimostrato altrove; Δ⁰ è di modello; la tabella di §1 è Monte Carlo con errori solo statistici; il modello di
§3 (stringa di Nambu–Goto + glueball 0⁺⁺ e 2^±) non conta tutti gli stati. Riproduzione: `python3 sa-bridge-routes/routes.py`.

---

## English version

# sa-bridge-routes — The routes opened by the bridge to Sussman–Alpöge

Claude Fable 5.2, 12 December 2026. **Review status: not reviewed.** Analysis plus a small numerical bookkeeping script
(`routes.py` → `out_routes.txt`, 1 thread, < 1 s, reads only `coverage-map/map5_deltas.json`). **No new certificate.**
Written only in `sa-bridge-routes/`. `review-sa-bridge/` was empty at the time of writing (GPT referee not yet in);
`hess-check/` did not exist and its work is not duplicated here.

**Labels.** [D] proved/deduced here or in a cited folder (elementary unless stated); [D|A] deduced **assuming** [A]
statements; [A] asserted by Sussman–Alpöge (SA), not verified by us; [K] read at the source (line of
`sa-3d/src/YM3_II.tex`, HEAD of 27 Nov, cited as l.); [N] numerical (Monte Carlo, statistical errors); [S] model or estimate;
[C] open. The SA sources belong to third parties, are largely LLM-written and are declared unvetted by their authors: only
paraphrases and pointers here.

## 0. In brief

1. **Beware of two different "δ" [K+D].** The δ of BM(6) is the **free-energy excess of the periodic cube**,
   δ_SA = log Z − |N|·P (l.17731), not our twist deficit δ = 1 − Z_k/Z₀. That δ_G2 ≈ 0.006 at ℓ_m = 8 is close to the
   threshold 0.00625 is a **numerical coincidence**. The correct dictionary is δ_SA(n) = Σ_{j≥0} 8^{−(j+1)} Δ(2^j n) [D], hence
   Δ/8 ≤ δ_SA ≤ 0.1386·Δ when Δ < 1/20.
2. **Route 1 (without (Hess)) — the best one.** BM(6) concerns **periodic** cubes only and uses only the two-cutoff
   comparison on periodic tori ((M4)(ii)): no twisted sectors, no mixed boxes, no (Hess) [K]. Minimal conditional theorem
   (§1): *[convergence of δ_K on periodic cubes, asserted by SA] + [δ_∞(t\*) < 1/160 at one point] ⇒ cutoff-uniform gap*,
   with our doubling lemma replacing their infrared part. Numerically [N/S], at sizes ℓ_m = 9–11 the 2σ upper estimate of
   δ_SA is 0.42–0.87 of the threshold 1/160 (0.31–0.63 of 0.008625); at ℓ_m = 8 there is **no** margin.
3. **Route 2 (P3 as a finite computation) — closed.** It is SA's Thm. BM(1),(5) ("one cutoff decides"); the margin alone
   forces more than 10¹⁵¹ sites per side for **every** admitted L (recomputed: L = 13 gives 10^151.5). The exponent 1/10 is in
   a, not in L: a small L does not help. The n = 2 certificate cannot serve as Δ_K.
4. **Route 3 (BI and our data).** BI concerns only the last step of our telescope (torus n×2n×2n). The twist part of the
   bound on e is ≤ 0.018 at 2σ at all 15 points n = 4, 6, 8, ℓ_m = 6–11: margin ≥ 3.9 on 0.069, noise-limited [N]; with the
   measured energies e ≈ 10⁻⁵ at ℓ_m = 8 [N+S]. In the model the BI edge is at ℓ_m(l) ≈ 4.4 [S].
5. **Verdict.** Route 1 reduces the SA hypotheses to **a single periodic statement**; what remains is P3 in δ form, which
   is the non-perturbative content. First lemma: §5.

---

## 1. Route 1 — The way without (Hess): BM(6)

**What exactly BM(6) requires [K, l.26249; proof l.27100].**
- *Which δ:* δ_K(ℓ) = log Z(N³) − N³·P(β), with P = inf log Z/|N| over all boxes (l.17731), N = ℓ/a_K, β = L^K b. It is a
  quantity of the periodic sector only (class 0).
- *Which geometries:* periodic cubes of physical side ℓ ∈ 2L^ℤ, i.e. lattice side N = 2L^{m+K}; L an admitted odd block
  factor (L ≥ 13 in the existence statements, L > 2.13·10¹⁹ for the explicit thresholds, BM(7)).
- *Which sequence:* β_K = L^K b, any real b > 0; the limit δ_∞ depends only on t = ℓ/b = N/β (our ℓ = 4t).
- *What it asserts [A]:* the L-fold defect D_L(N) = L³F(N³) − F((LN)³) converges with rate C·K^{p₀}·L^{−K/10};
  δ_K → δ_∞ uniformly on compact sets of labels; δ_∞ is continuous; dichotomy: δ_∞ ≥ 0.008625 everywhere, or
  δ_∞(t₀) < 0.008625 at one point and then exponential decay for t ≥ 2t₀ (⇔ BI).
- *What it uses [K]:* BM(1), i.e. (M4)(ii) on the two tori ℓ and Lℓ, plus exact one-lattice inequalities
  (C-361-6(1), C-361-7(c)). It does **not** use (Hess); the clause with (Hess) is (5).
- *Limitation [D]:* convergence is for D_L and δ, not for Δ = D₂: the doubled cube 4L^m is not L-adic. It is not needed:
  Δ ≤ 8δ.

**Lemma R1.a (dictionary δ_SA ↔ Δ) [D].** Since Δ(n) = 8 log Z(n³) − log Z((2n)³) ≥ 0, log Z(n³)/n³ decreases along
doublings and the telescoping sum gives δ_SA(n) = Σ_{j≥0} 8^{−(j+1)} Δ(2^j n). Hence Δ(n) = 8δ_SA(n) − δ_SA(2n) ≤ 8δ_SA(n).
With the doubling lemma Δ(2n) ≤ 16Δ(n)² [D, reviewed, `scale-question/`]: if Δ(n) < 1/20 then δ_SA(n) ≤ 0.1386·Δ(n)
< 0.00693 < 0.008625 (`out_routes.txt` §A). Consequences: (i) δ_SA < 1/160 ⇒ Δ < 1/20; (ii) Δ < 1/20 on a lattice ⇒ SA's δ
criterion also holds on that lattice; (iii) the bound on δ_SA obtained from doubling is below 1/160 if and only if
Δ < 0.04556. The two criteria differ by a factor between 1 and 1.38.

**Theorem R1 (the weakest form I can state) [D|A].** Hypotheses:
- **(PER) [A]** for one odd L, every ℓ ∈ 2L^ℤ and b in a compact set: δ_K(ℓ) → δ_∞(ℓ/b) uniformly, δ_∞ continuous
  (first half of BM(6); a consequence of the periodic comparison (M4)(ii) alone);
- **(P3δ) [C]** there is t\* with δ_∞(t\*) < 1/160.

Then for every b and ℓ = 2L^m with ℓ/b = t\* there is K₁ such that for K ≥ K₁ the Wilson lattice at β_K = L^K b satisfies
Δ(2L^{m+K}; β_K) ≤ 8δ_K < 1/20, and the doubling lemma [D, reviewed; abstract criterion in Lean] gives a transfer-matrix gap
uniform in the volume, m/g² > 0.306/(4t\*), **uniform in K**. With SA's threshold 0.008625 in place of 1/160 the conclusion
goes through δ ≤ x₀/8 ⇒ e ≤ 0.069 (C-361-6(1)) and Thm. BH (reviewed by two model referees, `review-sa-bh/`,
`review-sa-bh-gpt/`). For every large β (the literal (C)) one needs in addition the decay in BM(6) [A].
*Proof.* Uniform convergence + continuity give δ_K < 1/160 eventually; then Lemma R1.a(i). ∎

**What is gained and what is not [D].** Compared with the bridge of `sa-bridge/`, (Hess), AS(2)–(4), the mixed boxes and
any UV control of twisted sectors disappear: **one** statement on the periodic sector remains. The infrared part is ours
and checked. Nothing is gained on P3: without (PER) the hypothesis "Δ(2L^{m+K}; L^K b) < 1/20 for every large K" suffices
by itself (it is (C) along a sequence); (PER) turns it into **one** inequality on the limit object, open in t. Twists
remain useful only as a **measuring tool**: on every lattice Δ ≤ W + Δ⁰ [D].

**Do our numbers satisfy (P3δ) "with margin" at a larger size? [N/S]** (`out_routes.txt` §B). Upper estimate:
Δ ≤ W_hi + 2σ + Δ⁰, with W_hi in the subadditive form truncated at δ ≥ 0, Δ⁰ = 8·10⁻⁴ [S, `coverage-map/` Sec. 4], then
Lemma R1.a.

| n | ℓ_m | t = n/β | Δ (2σ upper) | δ_SA ≤ | / (1/160) | / 0.008625 |
|---|---|---|---|---|---|---|
| 4 | 9 / 10 / 11 | 1.652 / 1.794 / 1.931 | 0.0248 / 0.0225 / 0.0361 | 0.00327 / 0.00295 / 0.00486 | 0.53 / 0.48 / 0.78 | 0.38 / 0.35 / 0.57 |
| 6 | 9 / 10 / 11 | 1.787 / 1.948 / 2.105 | 0.0317 / 0.0278 / 0.0200 | 0.00423 / 0.00369 / 0.00261 | 0.68 / 0.60 / 0.42 | 0.50 / 0.43 / 0.31 |
| 8 | 9 | 1.872 | 0.0396 | 0.00538 | 0.87 | 0.63 |
| 6 | 8 | 1.620 | 0.0508 | 0.00705 | 1.13 | 0.82 |
| 4, 8, 12 | 8 | 1.505 / 1.692 / 1.777 | > 0.0554 | no conclusion | — | — |

Reading: **at ℓ_m = 8 there is no margin** (we are on the U edge); **at ℓ_m = 9–11 the inequality holds at 2σ** with ratio
0.42–0.87, **limited by the noise** of G3, G4 (σ ≈ 0.002 each) and by the model value of Δ⁰, not by the physics (in the
string model W falls like e^{−σ·area}). Limits: (i) n = 4, 6, 8 are not K → ∞; (ii) at fixed t the finite-cutoff box is
larger in ℓ_m than the limit one (ℓ_m/ℓ = 0.993(1 + 0.9/β)): the point n = 6, ℓ_m = 10 has t = 1.948, whose limit is
ℓ_m = 7.74, below the edge. The translation into t\* therefore uses the stability in n at fixed ℓ_m (κ ≈ 1, ±20 %, n = 4–12)
[N] as a working hypothesis [S]: t\* ≈ 2.3–2.8 (limit ℓ_m 9–11), ℓ\* = 4t\* ≈ 9–11; (iii) Δ⁰ is a model value; (iv) G3, G4
are not compatible with zero on average: +0.00105 ± 0.00033 over 30 points, χ² = 55.6 (§F): a small real deficit or a
systematic effect to be understood.

**Verdict on route 1.** It can be stated, and it is the cheapest in hypotheses. It brings the gap closer in the logical
sense (it removes (Hess) and the twists from the UV side), not in substance: (PER) is an unvetted LLM draft and (P3δ) is open.

## 2. Route 2 — P3 as a finite computation

**It is already an SA theorem, with the cost count [K].** BM(1) (l.26236–26240): |X_{K'} − X_K| ≤ η_K for K ≥ K⋆, so
"X_{K₁} ≤ y − η_{K₁} at a single K₁" decides; BM(5) repeats this for e under (Hess). BM(7) (l.26250):
η_K ≥ 48·ς(L)·L⁶·k^{5/2}·L^{−k/10} independently of the other constants.

**Recomputation [N, `out_routes.txt` §D].** Imposing η ≤ y₀ = L³·0.069/8, the least side L^k is: 10^151.5 (L = 13),
10^156.4 (L = 33), 10^166.4 (L = 101), 10^212 (L = 10⁴ + 1), 10^657 (L = 2.13·10¹⁹). This agrees with SA's "more than 10¹⁵²"
and is **increasing** in L: the minimum is at the smallest L.

**Small L (L = 2)? [K+D]** No: L must be odd (≥ 13); our factor 2 is an infrared doubling, not an RG block. And it would
not help: the rate L^{−K/10} = a_K^{1/10} is a power of the spacing, independent of L. With an error C·a^p and margin 0.01
one needs n ≥ (C/0.01)^{1/p} sites (§E): p = 1/10 gives 10²⁰ already with C = 1.

**Estimable constants? [K]** No: among the threshold conditions is γ^{−2} ≥ (2L)^{1602} (l.27108), i.e. β ≥ 10^{2267}
already at L = 13, before K⋆ applies.

**And with the physical rate? [N+S]** The data show a scale correction 0.9/β (order a). If a theorem gave C·a with C
between 1 and 100, one would need n ≈ 10²–10⁴: Monte Carlo yes, certificate no (our certificates reach n = 2).

**The certified coarse side as Δ_K? [D]** No, for three reasons. (i) n = 2, β = 0.6129 is strong coupling, outside
K ≥ K⋆. (ii) It is the member K + m = 0 of the sequence 2L^j at t = 3.263, but far from the limit: the U edge is at ℓ = 11.2
for n = 2 against 6.1–6.9 for n = 4–8 [N]. (iii) There is no monotonicity in K (§4b). It remains useful as an exact anchor:
along that sequence the K = 0 term is certified (W ≤ 0.0256, Δ⁰ ≤ 6.6·10⁻⁴) and the next ones (n = 26, β ≈ 8; ℓ_m ≈ 14) would
be enormously below threshold [S], but nothing proves it.

**Verdict on route 2.** Closed with SA's constants; it would need a rate of order a with an O(10) constant **and**
certificates at n ≈ 10², both out of reach.

## 3. Route 3 — Where SA use BI and what our data say

**Where BI enters [K].** Definition C-361-2 (l.26144–26148): e(l_K) ≤ x₀ ≤ 0.069 at every K ≥ K₀, at β = L^K b,
l_K = ℓ₀/2a_K. It is declared an external input (l.26096) and is the premise of: BK = C-361-3 (l.26157: unique state, unique
limit, unique vacuum, gap, area law), BL = C-361-4 (l.26211: transport between labels), the equivalences BM(4),(6), and the
parts on confinement (l.186). Spectral reading (Rem. C-361-18, l.26152): BI is, up to constants, a small **thermal sum**
r = Σ_{i≥1}(λ_i/λ₀)^{l} over the cross-section 2l×2l (r ≤ 0.0351 suffices).

**Translation [D].** e(l) is the third step of our telescope (torus l×2l×2l, weight 1): e ≤ 2(−log p₀,₃) + d⁰₃, with
1 − p₀,₃ ≤ δ_G4. So BI is **less demanding** than U ∧ N: it does not see the two smaller tori, which dominate W.

**Data [N] (`out_routes.txt` §B, C).**
- *Twist part:* 2(−log(1 − δ_G4)) at δ_G4 + 2σ is ≤ 0.018 at all 15 points (n = 4, 6, 8; ℓ_m(l) = 6–11; t = 1.19–2.11):
  margin ≥ 3.9 on 0.069, **even at ℓ_m = 6, 7 where U fails** (W ≈ 0.2–0.9). The margin is the noise of G4.
- *With the measured energies* (`coverage-map/` Sec. 4): on the cross-section 2l×2l at ℓ_m(l) = 8, l·E₁ = 11.6 (n = 4) and
  12.8 (n = 6), hence r ≈ 10⁻⁵ and e ≈ 10⁻⁵ [N for the energies, S for the state count]: four orders below 0.069.
- *BI edge in the model [S]:* r = 0.035 at ℓ_m(l) ≈ 4.4 (t ≈ 1.1; ℓ₀/b ≈ 2.2), dominated by torelons. **Not measured.**

**How to offer the data to SA (proposal).** (1) A table in their variables: side N, β, t = N/β, box shape, class z,
r[z] ± error, for N = 2 (certified, three digits), 3, 4, 6, 8, 12. (2) The energies E_G, E_F on the cross-sections, hence
the thermal sum of their Rem. C-361-18. (3) State the limits: Monte Carlo, N ≤ 12, β ≤ 6.8, no K → ∞; it is evidence that
the second branch of the BM(6) dichotomy holds, not a proof. (4) Offer the measurement they need and we do not have: e(l)
as a thermal sum at t(l) ≈ 1.0–1.5 for N = 4, 6, 8, 12, to locate the BI edge. (5) In return ask: the status of (PER)
without (Hess), and question 2 of `sa-bridge/` §4.

**Verdict on route 3.** The data support BI with a wide margin at sizes ℓ_m(l) ≥ 6 [N/S]; useful as an exchange, not as a proof.

## 4. Other routes

**(a) Improved label [D|A + N].** By the uniformity on compact sets in (PER), the sequence β_K = L^K b + c has the same
limit. The data point to c ≈ 0.9 (ℓ_m ∝ n/(β − 0.9) to first order): it removes the leading correction. Useful for
extrapolating, not for proving.

**(b) Monotonicity or convexity in K [N].** Closed. At fixed t, for n ≥ 4 the twist deficit **grows** with n (ℓ_m falls
with β): finite-cutoff values lie below the limit, the wrong direction for a certificate. From n = 2, 3 to n = 4 it falls.

**(c) BH at fixed β with our seed [D, reviewed].** Already done (`review-sa-bh*/`): on the band [1.50, 1.80] it gives a
unique periodic state and an area law. It is a lattice result; using e ≤ 0.069 instead of X < 1/20 would widen the band a
little [S], without touching the continuum.

**(d) P3 as a finite-volume spectral problem [D|A].** By BM(6) and Rem. C-361-18, P3 says that the thermal sum of the
continuum Hamiltonian on the torus ℓ×ℓ, at time ℓ, is below a numerical threshold: i.e. ℓ·E₁(ℓ) is large at **one**
intermediate size. It is not perturbative: the a priori bounds of BM(6) (δ_∞(ρt) ≤ 3ρ²δ_∞(t), t^{−3}δ_∞ non-increasing) do
not bring the small-t regime (δ ≈ log(1/t) + 2.09) below 0.008625. But it is a problem about a finite-volume Hamiltonian
at a single size (Lüscher–van Baal territory; `small-volume-3d/`). The limit operator exists only under (Hess) (AS(3)).

**(e) Intermediate β window.** Irrelevant for the continuum. For every lattice β, the fixed-β dichotomy (C-361-6(2)) plus
continuity in β give a finite cover of [1.80, β₀] only if the gap holds at every β: no new information.

**(f) Cheap cross-checks [proposal].** Our n = 2 certificates verify by computer exact one-lattice statements of SA (e.g.
log(1 + r) ≤ e ≤ 2 log(1 + r)); the small-cube constants of AS(5) (r ≈ 0.10868·t) can be compared with Monte Carlo at small
t (we have no data). This raises confidence in the dictionary.

## 5. Overall verdict and first lemma

**Most promising route: route 1.** Statement: *(PER) + (P3δ) ⇒ cutoff-uniform 3D gap along SA's sequences.* Minimal
hypotheses: a single UV statement, periodic, without (Hess) and without twists; a single inequality at the limit; an
infrared part that is ours and checked. Honesty: (PER) is [A] (an unvetted LLM draft; it does not follow from Bałaban's
published UV stability, which gives volume bounds, not convergence of differences); (P3δ) is [C] and is the whole
non-perturbative content; our data support it [N/S] at ℓ_m = 9–11, not at ℓ_m = 8.

**First concrete lemma.**
- **R1.a [D, here, to be refereed]:** δ_SA(n) = Σ 8^{−(j+1)}Δ(2^j n); Δ < 1/20 ⇒ δ_SA ≤ 0.1386·Δ.
- **R1.b [to be written]:** isolate (PER) as a black box. *If for the tori ℓ and Lℓ one has
  |D_{L,K+1} − D_{L,K}| ≤ C·K^{p₀}·L^{−K/10} uniformly on compact sets of labels, then δ_K(ℓ) converges uniformly to a
  continuous δ_∞(t).* The proof uses only exact one-lattice inequalities (δ = Σ_s L^{−3(s+1)}D_L(L^s N); δ(ρN) ≤ 3ρ²δ(N)) and
  dominated convergence; no RG. Then an independent referee checks the derivation of that single hypothesis from (M4)(ii)
  (l.26292, 26743, 27100).

**Most useful measurement [S].** Bring σ(δ_G3), σ(δ_G4) down to ≈ 3·10⁻⁴ at ℓ_m = 9, 10 for n = 6, 8, and measure Δ⁰: the
2σ ratio would drop from 0.4–0.9 towards ≈ 0.2 of the threshold.

## 6. Limits and reproduction

Not verified: no SA proof (only statements and proof outlines read at the cited lines); the lemma Δ(2n) ≤ 16Δ(n)² is used
as proved elsewhere; Δ⁰ is a model value; the table of §1 is Monte Carlo with statistical errors only; the model of §3
(Nambu–Goto string + 0⁺⁺ and 2^± glueballs) does not count all states. Reproduction: `python3 sa-bridge-routes/routes.py`.

---

# SEZIONE 2 (12 dic 2026) — Strada 1: lemma R1.b, Bałaban pubblicato, P3 pulita, enunciato finale

*English version of this section below: [Section 2 (English)](#section-2-12-dec-2026--route-1-lemma-r1b-published-bałaban-clean-p3-final-statement)*

Claude Fable 5.2, 12 dicembre 2026. **Stato di review: non rivisto** (la Sezione 1 è in revisione da RR1, non attesa).
Dimostrazioni scritte qui più contabilità numerica (`routes2.py` → `out_routes2.txt`, 1 thread, pochi secondi, solo libreria
standard). **Nessun certificato.** Etichette come in Sezione 1. Letti: `review-sa-bridge/` (RSB), `review-trace-bound/` (RTB),
YM3_II r.26292–26304, 26743–26751, 27028, 27100–27106. Tengo conto di RSB: X_K(b,ℓ) = D_L(ℓ/(L·a_K)) (tori ℓ/L e ℓ), e il
resto di (M4)(ii) contiene K^{p₀}.

## 2.0 Esito in breve

1. **R1.b è dimostrato [D], in forma più forte del previsto.** Non serve alcun tasso: basta che il difetto a L pieghe
   D_L(2L^j; β) **converga** lungo j → ∞ a t = 2L^j/β fisso, uniformemente su un compatto di t. Con un lemma di crescita
   d'area dimostrato qui (Lemma A, costante 3q² − 3q + 1, la stessa di SA) si ottiene δ ≤ D_L/(L − 1)³ su ogni reticolo;
   quindi **basta una sola coppia di tori (N, LN)** e non serve nemmeno la serie per δ.
2. **Forma minima del teorema [D|H].** (H) convergenza uniforme di D_L(2L^j; 2L^j/t) a ξ(t) su [t₁, L·t₁]; (P3) max ξ <
   (L − 1)³/160. Allora per **ogni** β grande c'è un cubo con Δ < 1/20 e ℓ ≤ 4L·t₁, quindi m/g² > 0,306/(4L·t₁). Con (H),
   (P3) in un solo punto t\* la conclusione vale lungo β_j = 2L^j/t\*.
3. **Bałaban pubblicato non basta [K via RTB + a memoria].** Dà stabilità (limiti bilaterali di volume), non convergenza;
   e già la limitatezza di D_L richiede un controtermine con densità comune sui due tori, che RTB non ha trovato nel testo
   del 1985. (H) resta un enunciato non pubblicato: oggi solo nella bozza SA ((M4)(ii) + Prop. C-361-13(a)).
4. **P3 nei nostri dati [N/S].** Basta W + Δ⁰ < 0,04556 al limite (per esempio W ≤ 0,0415 e Δ⁰ ≤ 0,004). Sostenuta a 2σ a
   ℓ_m = 9–11 (rapporto 0,42–0,87), non a ℓ_m = 8. L'anomalia G3/G4 non cambia il verdetto: vale al più il 9 % del budget
   (18 % a +3σ), ma limita il margine ottenibile finché non è capita.

## 2.1 Quadro e fatti usati

Z(n₁,n₂,n₃; β): funzione di partizione di Wilson SU(2) sul toro periodico, Haar di probabilità; F = log Z. Le costanti
additive dell'azione si cancellano in tutto ciò che segue. Fatti standard usati:
- **(F1) [K, classico; citato a memoria: Osterwalder–Seiler 1978, Lüscher 1977]** in ogni direzione Z = Tr T_A^n, con T_A
  operatore autoaggiunto **positivo** di classe traccia sulla sezione A. Quindi, con autovalori λ₀ ≥ λ₁ ≥ … ≥ 0,
  F(A,n) = n·log λ₀(A) + G(n;A), G(n;A) = log Σ_i (λ_i/λ₀)^n ≥ 0 **non crescente** in n; e D_q ≥ 0 per ogni intero q ≥ 2.
- **(F2) [K, classico; a memoria]** limite termodinamico con errore di superficie: esiste P(β) = lim F/|B|, e lo stesso vale
  per tubi e lastre (limiti iterati uguali).

Da (F1) e (F2): P = inf F/|B|, e l'eccesso δ(B) = F(B) − |B|·P è ≥ 0. Per q ≥ 2 intero, D_q(N) = q³F(N³) − F((qN)³).

## 2.2 Lemma R1.a (dizionario), verificato [D]

**Enunciato.** Per ogni N ≥ 1, β > 0 e intero q ≥ 2: δ(N³) = Σ_{s≥0} q^{−3(s+1)} D_q(q^s N), e D_q(N) = q³δ(N³) − δ((qN)³).
In particolare (q = 2) δ(n) = Σ_j 8^{−(j+1)} Δ(2^j n) e Δ/8 ≤ δ.
*Prova.* F(q^s N)/(q^s N)³ − F(q^{s+1}N)/(q^{s+1}N)³ = D_q(q^s N)/(q^{3(s+1)}N³). Sommando su s < S e mandando S → ∞, il
secondo termine tende a P per (F2). La seconda identità è la definizione di δ. ∎
Con Δ(2n) ≤ 16Δ(n)² [D, rivisto]: Δ < 1/20 ⇒ δ ≤ 0,1386·Δ (Sezione 1). Unico punto delicato: l'esistenza di P lungo q^s N,
cioè (F2).

## 2.3 Lemma A (crescita d'area dell'eccesso) [D]

**Enunciato.** Per ogni N ≥ 1, β > 0 e intero q ≥ 1: δ((qN)³) ≤ (3q² − 3q + 1)·δ(N³).
*Prova.* Notazione: ε(a,b) = log λ₀(a,b) − ab·P ≥ 0 (eccesso per unità di lunghezza del tubo di sezione a×b), così che
δ(a,b,n) = n·ε(a,b) + G(n;a,b); ε₁(a) = lim δ(a,n₂,n₃)/(n₂n₃) ≥ 0 (eccesso per unità d'area della lastra). Sia δ₀ = δ(N³).
(1) Allungare un lato: δ(qn₁,n₂,n₃) − δ(n₁,n₂,n₃) = (q−1)n₁ε(n₂,n₃) + G(qn₁) − G(n₁) ≤ (q−1)n₁ε(n₂,n₃).
(2) Dividendo (1) per n₃ → ∞: ε(qn₁,n₂) ≤ ε(n₁,n₂) + (q−1)n₁ε₁(n₂).
(3) ε₁ è non crescente: ε₁(a) = lim G(a;n₂,n₃)/(n₂n₃), perché a·ε(n₂,n₃)/(n₂n₃) → 0, e G è non crescente in a.
(4) N·ε(N,N) ≤ δ₀ e N²·ε₁(N) ≤ N·ε(N,N) ≤ δ₀ (da G ≥ 0, dividendo per n₃ → ∞).
(5) Da (2)–(4): N·ε(qN,N) ≤ q·δ₀ e N·ε(qN,qN) ≤ N·ε(N,N) + 2(q−1)N²ε₁(N) ≤ (2q−1)·δ₀.
(6) δ(qN,N,N) ≤ q·δ₀ per (1),(4); δ(qN,qN,N) ≤ (q−1)N·ε(qN,N) + δ(qN,N,N) ≤ q²·δ₀;
    δ((qN)³) ≤ (q−1)N·ε(qN,qN) + δ(qN,qN,N) ≤ [(q−1)(2q−1) + q²]·δ₀. ∎
È la costante di SA in C-361-6(1) (r.26256), ritrovata in modo indipendente per q intero. Controllo numerico della forma
2D (δ(qN,qN) ≤ (2q−1)δ(N,N)) sul toro di Ising esatto: rapporto massimo 0,34 su 60 casi (`out_routes2.txt` §J) [N].

**Corollario A [D].** D_L(N) = L³δ(N) − δ(LN) ≥ (L−1)³·δ(N). Quindi su **ogni** reticolo
Δ(N) ≤ 8·δ(N³) ≤ 8·D_L(N)/(L−1)³.

## 2.4 Lemma R1.b [D]

Notazione: per b > 0, ℓ = 2L^m, K con m + K ≥ 0: N = ℓ·L^K, β = L^K·b; δ_K(b,ℓ) = δ(N³; β);
X_K(b,Lℓ) = D_L(N; β) (tori N e LN). Tutto dipende solo dal reticolo (N, β), con t = N/β = ℓ/b.

**Enunciato.** Sia L ≥ 2 intero, J un compatto di etichette, ℓ = 2L^m. Si assuma:
**(H)** per ogni s ≥ 1, X_K(b, L^sℓ) converge per K → ∞, uniformemente per b ∈ J.
Allora: (a) δ_K(b,ℓ) → δ_∞ := Σ_{s≥1} L^{−3s}·X_∞(b,L^sℓ) uniformemente su J; (b) X_∞ e δ_∞ dipendono solo da t = ℓ/b e sono
continue in t; (c) (L−1)³δ_∞ ≤ X_∞(·,Lℓ) ≤ L³δ_∞; (d) per ogni S ≥ 1 e K grande,
|δ_K − δ_∞| ≤ Σ_{s≤S} L^{−3s}·sup_J|X_K − X_∞|(L^sℓ) + 6B·L^{1−S}/(L−1)⁴, con B = sup_{K,J} X_K(b,Lℓ).
*Prova.* Per R1.a (q = L), δ_K(b,ℓ) = Σ_{s≥1} L^{−3s}X_K(b,L^sℓ). Ogni termine converge uniformemente per (H). Maggiorante:
X_K(b,L^sℓ) = D_L(L^{s−1}N) ≤ L³δ(L^{s−1}N) ≤ 3L^{2s+1}δ(N) (Lemma A) e δ(N) ≤ X_K(b,Lℓ)/(L−1)³ ≤ B/(L−1)³ (Corollario A);
B è finito perché X_K(·,Lℓ) è continua in b a K fisso e converge uniformemente. Quindi L^{−3s}X_K(b,L^sℓ) ≤ 3B·L^{1−s}/(L−1)³,
sommabile e uniforme in K e b: criterio di Weierstrass, (a) e (d). (b): le coppie (b,ℓ) e (Lb,Lℓ) nominano gli stessi
reticoli, quindi il limite dipende da ℓ/b; limite uniforme di funzioni continue di b. (c): Corollario A al limite. ∎

**Che cosa precisa.** *Successioni:* β_K = L^K·b, lato N_K = 2L^{m+K}, cioè t = N/β fisso. *Taglie:* cubi periodici di lato
2L^j; per δ servono tutte le coppie (L^{s−1}ℓ, L^sℓ), s ≥ 1; per il teorema del gap **basta s = 1**. *Costanti:* nessuna
esplicita; nessun tasso. Con L = 13 la serie è dominata dal primo termine: il resto dopo s = 1 è ≤ 2,9·10⁻⁴·B.

**(H) dalla bozza SA [A].** (M4)(ii) (r.26292–26298): log Z_{K+1,ℓ} − log Z_{K,ℓ} = 𝔎_K + O(ℓ³K^{p₀}L^{−K/10}); Prop. C-361-13(a)
(r.26745): le costanti di vuoto dei tori ℓ e Lℓ hanno la stessa densità a meno di un errore esponenziale. Insieme danno
|X_{K+1} − X_K| sommabile (C-361-13(b)), cioè (H). Condizioni [K]: etichetta b ≥ γ^{−2} e lato ≥ 2M·R(b) dopo la dilatazione,
K ≥ K_bf; L dispari ammesso. Né (Hess) né classi twistate.

## 2.5 Tutti i β grandi

**Via nostra [D|H].** Per (b) e la prova di §2.8, se (P3) vale su un intero periodo [t₁, L·t₁], ogni β grande ha un cubo
buono: Λ = 4L·t₁. È lo stesso argomento di SA (r.27106). Da un solo punto t\* a un periodo intero **non** si passa con i
nostri lemmi: i raddoppi del reticolo danno taglie 2^j·N, non L-adiche, e (H) non le copre.
**Via SA [A] (RSB §4).** BL(1) (r.26214): BI a una etichetta ⇒ per ogni β ≥ β₀ un l ≤ C₊β con e(l) ≤ 0,069; poi thm:crit dà
Δ(8l) ≤ 0,04194, Λ = 32·C₊. Ma la prova di BL(1) (r.27028) usa un **secondo** fattore di blocco L′ con log L/log L′
irrazionale e la convergenza dei cumulanti (M4)(i): più ipotesi UV di (H).
**Scelta.** Per l'enunciato minimo conviene chiedere (P3) su un periodo: i dati lo sostengono allo stesso modo, perché W
cala con la taglia (ℓ_m = 9, 10, 11 tutti sotto soglia).

## 2.6 (PER)/(H) dalla letteratura pubblicata?

**Risposta: no [K via RTB; resto a memoria, da verificare alla fonte].**
- *Che cosa è pubblicato.* Bałaban, CMP 102 (1985), Teor. 1: controllo **bilaterale** di log Z^rin sul toro periodico 3D,
  uniforme nel passo, con Z^rin = e^{−E(Λ)}·Z_Wilson [verificato da RTB sul testo, pp. 256–257]. A memoria: la serie
  CMP 1983–1989 contiene solo stime di stabilità di questo tipo, non l'esistenza del limite né confronti fra cutoff.
- *Pezzo mancante 1: convergenza.* (H) chiede che la combinazione bilanciata L³·log Z(N) − log Z(LN) **converga** in K. La
  stabilità dà al più che resti **limitata**. Limitatezza ⇒ compattezza (limiti lungo sottosuccessioni), che è
  `compactness-argument/`; allora P3 andrebbe chiesta per ogni punto limite, cioè limsup_K < soglia: un'ipotesi su tutti i
  K, non una disuguaglianza su un oggetto limite.
- *Pezzo mancante 2: densità di vuoto comune.* Anche la sola limitatezza di D_L richiede L³E(Λ_N) − E(Λ_{LN}) limitato in K.
  RTB (punto 1) ha trovato che il testo del 1985 **non** fornisce un controtermine comune per sito: E(Λ) contiene integrali
  gaussiani vincolati sull'intero toro. È esattamente ciò che in SA fanno (M4)(ii) (identificazione con costanti di vuoto
  locali) e C-361-13(a) (confronto fra due tori).
- *Pezzo mancante 3: resto che tende a zero.* Serve che, tolta la parte di vuoto, l'incremento fra cutoff K e K + 1 a taglia
  fisica fissa sia sommabile in K. Il tasso L^{−K/10} **non** serve (§2.4): basta la sommabilità.
- *Non mancano:* twist, box misti, (Hess), tori anisotropi (servono solo cubi di lato 2L^j, compatibili con i blocchi).

**Conseguenza.** R1 è condizionale a **un** enunciato UV non pubblicato, (H), più P3. Il bersaglio per uno specialista è
netto: «sul toro periodico 3D di lato fisico fisso, L³·log Z(N) − log Z(LN) converge quando il passo tende a zero».

## 2.7 P3 in forma pulita, e i dati

**Forme equivalenti o sufficienti [D].**
- (P3X) ξ(t\*) < (L−1)³/160, ξ = lim D_L. È quella che entra nel teorema.
- (P3δ) δ_∞(t\*) < (L−1)³/(160·L³) ⇒ (P3X) ⇒ δ_∞(t\*) < 1/160 (per (c)). Con L = 13 il fattore è 0,787.
- **Nelle variabili misurate**, su un reticolo: Δ ≤ W + Δ⁰ e δ ≤ 0,1386·Δ; quindi δ < 1/160 se **W + Δ⁰ < 0,04556**, per
  esempio W ≤ 0,0415 e Δ⁰ ≤ 0,004 (U chiedeva 0,0459: budget più stretto del 10 %). In forma grezza: tutti i difetti di twist
  ≤ 0,0029 su tutte le geometrie e Δ⁰ ≤ 0,004. Con il fattore 0,787: W + Δ⁰ < 0,0365 [stesso lemma].
- P3 è un'affermazione sul **limite** a t fisso; i dati sono a n finito e a ℓ_m fisso.

**Che cosa sostengono i dati [N/S]** (tabella di Sezione 1 §1): a ℓ_m = 9, 10, 11 la stima a 2σ di δ è 0,42–0,87 di 1/160
per n = 4, 6, 8; rispetto alla soglia più severa (fattore 0,787) i due punti peggiori (n = 8, ℓ_m = 9: 0,87; n = 4,
ℓ_m = 11: 0,78) **non** hanno margine a 2σ, gli altri sì (0,53–0,87 dopo la correzione). A ℓ_m = 8 nessun margine.
Taglia consigliata: ℓ_m ≈ 10 (t\* ≈ 2,5; ℓ\* ≈ 10), o il periodo intero da lì in su.

**Che cosa manca.** (1) n = 12 (e 16) a ℓ_m = 9, 10 con **tutte** le geometrie: oggi a n = 12 ci sono solo G1, G2 a ℓ_m = 8
con errore dell'80 %. (2) G3, G4 a σ ≈ 3·10⁻⁴. (3) Δ⁰ misurato e non di modello. (4) L'estrapolazione n → ∞ a t fisso
(con l'etichetta spostata β − 0,9, Sezione 1 §4a).

**L'anomalia G3/G4 [N]** (`out_routes2.txt` §G). Media +0,00105 ± 0,00033 (3,2σ, 30 punti). Per sottogruppi: ℓ_m ≥ 9:
+0,00140 ± 0,00044; ℓ_m = 8: +0,0002 ± 0,0008; ℓ_m ≤ 7: +0,0009 ± 0,0006; n = 4: +0,0015 ± 0,0005; n = 6: +0,0001 ± 0,0005;
n = 8: +0,0021 ± 0,0009. **Non cala con la taglia** e manca a n = 6: è più probabilmente un sistematico (quadratura di un
integrando quasi dispari, errori sottostimati: χ² = 45 su 29 gradi di libertà) che un difetto fisico [S]. **Non cambia il
verdetto:** come pavimento di W vale 0,0043 (9 % del budget; 0,0082 = 18 % a +3σ) ed è già dentro le stime a 2σ. Cambia la
strategia: finché non è capita, il rapporto con la soglia non può scendere sotto ≈ 0,1–0,2, quindi va chiarita **prima** di
investire in statistica (test: stessa misura con griglia di quadratura raddoppiata a n = 4, ℓ_m = 10).

## 2.8 Enunciato finale (per l'articolo; testo inglese nella versione inglese, §2.8)

*In italiano.* **Teorema.** Sia L ≥ 2 intero. (H): D_L(2L^j; 2L^j/t) converge per j → ∞ a ξ(t), uniformemente per
t ∈ [t₁, L·t₁]. (P3): max ξ < (L−1)³/160. Allora esiste β₁ tale che per ogni β ≥ β₁ c'è un cubo periodico di lato N = 2L^j,
N/β ∈ [t₁, L·t₁], con Δ(N; β) < 1/20; quindi Wilson SU(2) 3D ha a ogni β ≥ β₁ un gap di matrice di trasferimento uniforme
nel volume, con m/g² > 0,306/(4L·t₁). Se (H) e (P3) valgono solo in t\*, la conclusione vale lungo β_j = 2L^j/t\* con
0,306/(4t\*).
*Prova.* ξ è continua (limite uniforme di funzioni continue), quindi esiste j₁ con D_L(2L^j; 2L^j/t) < (L−1)³/160 per
j ≥ j₁ e t nell'intervallo. Ogni β ≥ 2L^{j₁}/t₁ si scrive 2L^j/t con j ≥ j₁, t ∈ [t₁, L·t₁). Corollario A: Δ ≤ 8D_L/(L−1)³ <
1/20. Lemma di raddoppio e conversione [D, rivisti: `scale-question/`, `review-scale-question/`]. ∎
Ipotesi: (H) è [A] (bozza SA, per L dispari ammesso; non pubblicata); (P3) è [C] con evidenza [N/S]. Tutto il resto è [D].

## 2.9 Limiti

Non rivisto. (F1), (F2) e la descrizione della serie di Bałaban sono citati a memoria (solo CMP 102, Teor. 1 è stato
verificato sul testo, da RTB). Il Lemma A è nuovo qui e va sottoposto a un referee; il controllo di Ising è solo una
verifica di plausibilità della forma 2D. Nessuna prova di SA è stata verificata. La conversione «Δ < 1/20 ⇒ m/g² > 0,306/ℓ»
è usata come dimostrata altrove. Riproduzione: `python3 sa-bridge-routes/routes2.py`.

---

# Section 2 (12 Dec 2026) — Route 1: Lemma R1.b, published Bałaban, clean P3, final statement

Claude Fable 5.2, 12 December 2026. **Review status: not reviewed** (Section 1 is under review by RR1, not awaited).
Proofs written here plus numerical bookkeeping (`routes2.py` → `out_routes2.txt`, 1 thread, a few seconds, standard library
only). **No certificate.** Labels as in Section 1. Read: `review-sa-bridge/` (RSB), `review-trace-bound/` (RTB), YM3_II
l.26292–26304, 26743–26751, 27028, 27100–27106. RSB is taken into account: X_K(b,ℓ) = D_L(ℓ/(L·a_K)) (tori ℓ/L and ℓ), and
the remainder of (M4)(ii) contains K^{p₀}.

## 2.0 In brief

1. **R1.b is proved [D], in a stronger form than planned.** No rate is needed: it suffices that the L-fold defect
   D_L(2L^j; β) **converges** as j → ∞ at fixed t = 2L^j/β, uniformly on a compact set of t. With an area-growth lemma proved
   here (Lemma A, constant 3q² − 3q + 1, the same as SA's) one gets δ ≤ D_L/(L − 1)³ on every lattice; so **a single pair of
   tori (N, LN) suffices** and even the series for δ is not needed.
2. **Minimal form of the theorem [D|H].** (H) uniform convergence of D_L(2L^j; 2L^j/t) to ξ(t) on [t₁, L·t₁]; (P3) max ξ <
   (L − 1)³/160. Then for **every** large β there is a cube with Δ < 1/20 and ℓ ≤ 4L·t₁, hence m/g² > 0.306/(4L·t₁). With (H),
   (P3) at a single point t\* the conclusion holds along β_j = 2L^j/t\*.
3. **Published Bałaban is not enough [K via RTB + from memory].** It gives stability (two-sided volume bounds), not
   convergence; and even boundedness of D_L needs a counterterm with a common density on the two tori, which RTB did not
   find in the 1985 text. (H) remains an unpublished statement: today only in the SA draft ((M4)(ii) + Prop. C-361-13(a)).
4. **P3 in our data [N/S].** W + Δ⁰ < 0.04556 at the limit suffices (e.g. W ≤ 0.0415 and Δ⁰ ≤ 0.004). Supported at 2σ at
   ℓ_m = 9–11 (ratio 0.42–0.87), not at ℓ_m = 8. The G3/G4 anomaly does not change the verdict: it is worth at most 9 % of
   the budget (18 % at +3σ), but it limits the attainable margin until it is understood.

## 2.1 Setting and facts used

Z(n₁,n₂,n₃; β): SU(2) Wilson partition function on the periodic torus, probability Haar measure; F = log Z. Additive
constants of the action cancel in everything below. Standard facts used:
- **(F1) [K, classical; cited from memory: Osterwalder–Seiler 1978, Lüscher 1977]** in every direction Z = Tr T_A^n, with
  T_A a **positive** self-adjoint trace-class operator on the cross-section A. Hence, with eigenvalues λ₀ ≥ λ₁ ≥ … ≥ 0,
  F(A,n) = n·log λ₀(A) + G(n;A), G(n;A) = log Σ_i (λ_i/λ₀)^n ≥ 0 **non-increasing** in n; and D_q ≥ 0 for every integer q ≥ 2.
- **(F2) [K, classical; from memory]** thermodynamic limit with a surface error: P(β) = lim F/|B| exists, and likewise for
  tubes and slabs (iterated limits agree).

From (F1) and (F2): P = inf F/|B|, and the excess δ(B) = F(B) − |B|·P is ≥ 0. For integer q ≥ 2, D_q(N) = q³F(N³) − F((qN)³).

## 2.2 Lemma R1.a (dictionary), checked [D]

**Statement.** For every N ≥ 1, β > 0 and integer q ≥ 2: δ(N³) = Σ_{s≥0} q^{−3(s+1)} D_q(q^s N), and
D_q(N) = q³δ(N³) − δ((qN)³). In particular (q = 2) δ(n) = Σ_j 8^{−(j+1)} Δ(2^j n) and Δ/8 ≤ δ.
*Proof.* F(q^s N)/(q^s N)³ − F(q^{s+1}N)/(q^{s+1}N)³ = D_q(q^s N)/(q^{3(s+1)}N³). Sum over s < S and let S → ∞; the second
term tends to P by (F2). The second identity is the definition of δ. ∎
With Δ(2n) ≤ 16Δ(n)² [D, reviewed]: Δ < 1/20 ⇒ δ ≤ 0.1386·Δ (Section 1). The only delicate point is the existence of P
along q^s N, i.e. (F2).

## 2.3 Lemma A (area growth of the excess) [D]

**Statement.** For every N ≥ 1, β > 0 and integer q ≥ 1: δ((qN)³) ≤ (3q² − 3q + 1)·δ(N³).
*Proof.* Notation: ε(a,b) = log λ₀(a,b) − ab·P ≥ 0 (excess per unit length of the tube of cross-section a×b), so that
δ(a,b,n) = n·ε(a,b) + G(n;a,b); ε₁(a) = lim δ(a,n₂,n₃)/(n₂n₃) ≥ 0 (excess per unit area of the slab). Let δ₀ = δ(N³).
(1) Stretching one side: δ(qn₁,n₂,n₃) − δ(n₁,n₂,n₃) = (q−1)n₁ε(n₂,n₃) + G(qn₁) − G(n₁) ≤ (q−1)n₁ε(n₂,n₃).
(2) Dividing (1) by n₃ → ∞: ε(qn₁,n₂) ≤ ε(n₁,n₂) + (q−1)n₁ε₁(n₂).
(3) ε₁ is non-increasing: ε₁(a) = lim G(a;n₂,n₃)/(n₂n₃), because a·ε(n₂,n₃)/(n₂n₃) → 0, and G is non-increasing in a.
(4) N·ε(N,N) ≤ δ₀ and N²·ε₁(N) ≤ N·ε(N,N) ≤ δ₀ (from G ≥ 0, dividing by n₃ → ∞).
(5) From (2)–(4): N·ε(qN,N) ≤ q·δ₀ and N·ε(qN,qN) ≤ N·ε(N,N) + 2(q−1)N²ε₁(N) ≤ (2q−1)·δ₀.
(6) δ(qN,N,N) ≤ q·δ₀ by (1),(4); δ(qN,qN,N) ≤ (q−1)N·ε(qN,N) + δ(qN,N,N) ≤ q²·δ₀;
    δ((qN)³) ≤ (q−1)N·ε(qN,qN) + δ(qN,qN,N) ≤ [(q−1)(2q−1) + q²]·δ₀. ∎
This is SA's constant in C-361-6(1) (l.26256), recovered independently for integer q. Numerical check of the 2D form
(δ(qN,qN) ≤ (2q−1)δ(N,N)) on the exact Ising torus: largest ratio 0.34 over 60 cases (`out_routes2.txt` §J) [N].

**Corollary A [D].** D_L(N) = L³δ(N) − δ(LN) ≥ (L−1)³·δ(N). Hence on **every** lattice
Δ(N) ≤ 8·δ(N³) ≤ 8·D_L(N)/(L−1)³.

## 2.4 Lemma R1.b [D]

Notation: for b > 0, ℓ = 2L^m, K with m + K ≥ 0: N = ℓ·L^K, β = L^K·b; δ_K(b,ℓ) = δ(N³; β);
X_K(b,Lℓ) = D_L(N; β) (tori N and LN). Everything depends only on the lattice (N, β), with t = N/β = ℓ/b.

**Statement.** Let L ≥ 2 be an integer, J a compact set of labels, ℓ = 2L^m. Assume:
**(H)** for every s ≥ 1, X_K(b, L^sℓ) converges as K → ∞, uniformly for b ∈ J.
Then: (a) δ_K(b,ℓ) → δ_∞ := Σ_{s≥1} L^{−3s}·X_∞(b,L^sℓ) uniformly on J; (b) X_∞ and δ_∞ depend only on t = ℓ/b and are
continuous in t; (c) (L−1)³δ_∞ ≤ X_∞(·,Lℓ) ≤ L³δ_∞; (d) for every S ≥ 1 and large K,
|δ_K − δ_∞| ≤ Σ_{s≤S} L^{−3s}·sup_J|X_K − X_∞|(L^sℓ) + 6B·L^{1−S}/(L−1)⁴, with B = sup_{K,J} X_K(b,Lℓ).
*Proof.* By R1.a (q = L), δ_K(b,ℓ) = Σ_{s≥1} L^{−3s}X_K(b,L^sℓ). Each term converges uniformly by (H). Majorant:
X_K(b,L^sℓ) = D_L(L^{s−1}N) ≤ L³δ(L^{s−1}N) ≤ 3L^{2s+1}δ(N) (Lemma A) and δ(N) ≤ X_K(b,Lℓ)/(L−1)³ ≤ B/(L−1)³ (Corollary A);
B is finite because X_K(·,Lℓ) is continuous in b at fixed K and converges uniformly. So L^{−3s}X_K(b,L^sℓ) ≤ 3B·L^{1−s}/(L−1)³,
summable and uniform in K and b: Weierstrass test, (a) and (d). (b): the pairs (b,ℓ) and (Lb,Lℓ) name the same lattices,
so the limit depends on ℓ/b; a uniform limit of continuous functions of b. (c): Corollary A in the limit. ∎

**What it makes precise.** *Sequences:* β_K = L^K·b, side N_K = 2L^{m+K}, i.e. fixed t = N/β. *Sizes:* periodic cubes of
side 2L^j; for δ all pairs (L^{s−1}ℓ, L^sℓ), s ≥ 1, are needed; for the gap theorem **s = 1 suffices**. *Constants:* none
explicit; no rate. With L = 13 the series is dominated by its first term: the remainder after s = 1 is ≤ 2.9·10⁻⁴·B.

**(H) from the SA draft [A].** (M4)(ii) (l.26292–26298): log Z_{K+1,ℓ} − log Z_{K,ℓ} = 𝔎_K + O(ℓ³K^{p₀}L^{−K/10});
Prop. C-361-13(a) (l.26745): the vacuum constants of the tori ℓ and Lℓ have the same density up to an exponential error.
Together they make |X_{K+1} − X_K| summable (C-361-13(b)), i.e. (H). Conditions [K]: label b ≥ γ^{−2} and side ≥ 2M·R(b)
after the dilation, K ≥ K_bf; L an admitted odd factor. Neither (Hess) nor twisted classes.

## 2.5 Every large β

**Our way [D|H].** By (b) and the proof in §2.8, if (P3) holds on a whole period [t₁, L·t₁], every large β has a good
cube: Λ = 4L·t₁. It is the same argument as SA's (l.27106). One **cannot** pass from a single point t\* to a whole period
with our lemmas: lattice doublings give sizes 2^j·N, not L-adic, and (H) does not cover them.
**SA's way [A] (RSB §4).** BL(1) (l.26214): BI at one label ⇒ for every β ≥ β₀ some l ≤ C₊β with e(l) ≤ 0.069; then
thm:crit gives Δ(8l) ≤ 0.04194, Λ = 32·C₊. But the proof of BL(1) (l.27028) uses a **second** block factor L′ with
log L/log L′ irrational and the convergence of cumulants (M4)(i): more UV hypotheses than (H).
**Choice.** For the minimal statement it is better to ask (P3) on a period: the data support it equally, because W
falls with the size (ℓ_m = 9, 10, 11 all below threshold).

## 2.6 (PER)/(H) from the published literature?

**Answer: no [K via RTB; the rest from memory, to be checked at the source].**
- *What is published.* Bałaban, CMP 102 (1985), Thm. 1: **two-sided** control of log Z^ren on the periodic 3D torus,
  uniform in the spacing, with Z^ren = e^{−E(Λ)}·Z_Wilson [checked by RTB on the text, pp. 256–257]. From memory: the
  CMP 1983–1989 series contains only stability bounds of this kind, not the existence of the limit nor cutoff comparisons.
- *Missing piece 1: convergence.* (H) asks that the balanced combination L³·log Z(N) − log Z(LN) **converge** in K.
  Stability gives at most that it stays **bounded**. Boundedness ⇒ compactness (limits along subsequences), which is
  `compactness-argument/`; P3 would then have to be asked of every limit point, i.e. limsup_K < threshold: a hypothesis on
  all K, not an inequality on a limit object.
- *Missing piece 2: common vacuum density.* Even boundedness of D_L needs L³E(Λ_N) − E(Λ_{LN}) bounded in K. RTB (item 1)
  found that the 1985 text does **not** provide a common per-site counterterm: E(Λ) contains constrained Gaussian
  integrals over the whole torus. This is exactly what (M4)(ii) (identification with local vacuum constants) and
  C-361-13(a) (two-torus comparison) do in SA.
- *Missing piece 3: a vanishing remainder.* Once the vacuum part is removed, the increment between cutoffs K and K + 1 at
  fixed physical size must be summable in K. The rate L^{−K/10} is **not** needed (§2.4): summability suffices.
- *Not missing:* twists, mixed boxes, (Hess), anisotropic tori (only cubes of side 2L^j are needed, compatible with blocks).

**Consequence.** R1 is conditional on **one** unpublished UV statement, (H), plus P3. The target for a specialist is
sharp: "on the periodic 3D torus of fixed physical side, L³·log Z(N) − log Z(LN) converges as the spacing tends to zero".

## 2.7 P3 in clean form, and the data

**Equivalent or sufficient forms [D].**
- (P3X) ξ(t\*) < (L−1)³/160, ξ = lim D_L. This is the one entering the theorem.
- (P3δ) δ_∞(t\*) < (L−1)³/(160·L³) ⇒ (P3X) ⇒ δ_∞(t\*) < 1/160 (by (c)). With L = 13 the factor is 0.787.
- **In measured variables**, on a lattice: Δ ≤ W + Δ⁰ and δ ≤ 0.1386·Δ; hence δ < 1/160 if **W + Δ⁰ < 0.04556**, e.g.
  W ≤ 0.0415 and Δ⁰ ≤ 0.004 (U asked for 0.0459: a 10 % tighter budget). In crude form: all twist deficits ≤ 0.0029 on all
  geometries and Δ⁰ ≤ 0.004. With the factor 0.787: W + Δ⁰ < 0.0365 [same lemma].
- P3 is a statement about the **limit** at fixed t; the data are at finite n and fixed ℓ_m.

**What the data support [N/S]** (table of Section 1 §1): at ℓ_m = 9, 10, 11 the 2σ estimate of δ is 0.42–0.87 of 1/160
for n = 4, 6, 8; against the stricter threshold (factor 0.787) the two worst points (n = 8, ℓ_m = 9: 0.87; n = 4,
ℓ_m = 11: 0.78) have **no** margin at 2σ, the others do (0.53–0.87 after the correction). At ℓ_m = 8 there is no margin.
Recommended size: ℓ_m ≈ 10 (t\* ≈ 2.5; ℓ\* ≈ 10), or the whole period from there upwards.

**What is missing.** (1) n = 12 (and 16) at ℓ_m = 9, 10 with **all** geometries: today n = 12 has only G1, G2 at ℓ_m = 8
with an 80 % error. (2) G3, G4 at σ ≈ 3·10⁻⁴. (3) Δ⁰ measured rather than modelled. (4) The n → ∞ extrapolation at fixed t
(with the shifted label β − 0.9, Section 1 §4a).

**The G3/G4 anomaly [N]** (`out_routes2.txt` §G). Mean +0.00105 ± 0.00033 (3.2σ, 30 points). By subgroup: ℓ_m ≥ 9:
+0.00140 ± 0.00044; ℓ_m = 8: +0.0002 ± 0.0008; ℓ_m ≤ 7: +0.0009 ± 0.0006; n = 4: +0.0015 ± 0.0005; n = 6: +0.0001 ± 0.0005;
n = 8: +0.0021 ± 0.0009. It does **not fall with the size** and is absent at n = 6: more likely a systematic effect
(quadrature of a nearly odd integrand, underestimated errors: χ² = 45 on 29 degrees of freedom) than a physical deficit
[S]. **It does not change the verdict:** as a floor of W it is worth 0.0043 (9 % of the budget; 0.0082 = 18 % at +3σ) and
it is already inside the 2σ estimates. It changes the strategy: until it is understood the ratio to the threshold cannot
go below ≈ 0.1–0.2, so it should be clarified **before** investing in statistics (test: the same measurement with a
doubled quadrature grid at n = 4, ℓ_m = 10).

## 2.8 Final statement (for the paper)

*Paragraph.* The doubling criterion reduces the mass gap of the three-dimensional SU(2) Wilson theory, uniformly in the
lattice spacing, to a statement about periodic partition functions alone. Two inputs are needed. The first is
ultraviolet and purely periodic: at fixed physical size, the volume-balanced defect between a cube and the cube L times
larger has a limit as the spacing tends to zero. It involves no twisted sector and no convexity hypothesis on the
fluctuation integrals; it is asserted, for admitted odd L, in the renormalization-group construction of Sussman and
Alpöge (unpublished, not independently verified), and it is strictly more than the published ultraviolet stability
bounds of Bałaban, which give boundedness but not convergence. The second input is a single numerical inequality on the
limit, which is the non-perturbative content (it is equivalent in strength to their box inequality) and which our Monte
Carlo data support at physical sizes ℓ ≈ 9–11 in units of 1/g². Everything else, namely the comparison of the L-fold
defect with the doubling defect and the infrared doubling argument, is proved here on each finite lattice.

**Theorem (conditional).** Let L ≥ 2 be an integer, and for N ≥ 1, β > 0 let Z(N; β) be the partition function of the SU(2)
Wilson action on the periodic lattice N³, with D_L(N; β) = L³ log Z(N; β) − log Z(LN; β). Assume that for some t₁ > 0:
**(H)** D_L(2L^j; 2L^j/t) converges as j → ∞ to a function ξ(t), uniformly for t ∈ [t₁, L·t₁];
**(P3)** max_{[t₁, L·t₁]} ξ < (L − 1)³/160.
Then there is β₁ such that for every β ≥ β₁ there is a periodic cube of side N = 2L^j with N/β ∈ [t₁, L·t₁] and
Δ(N; β) = 8 log Z(N; β) − log Z(2N; β) < 1/20. Consequently, for every β ≥ β₁ the transfer matrix has a spectral gap
uniform in the volume, with m/g² > 0.306/(4L·t₁) (where g²a = 4/β). If (H) and (P3) hold only at one point t\*, the same
conclusion holds along β_j = 2L^j/t\*, with constant 0.306/(4t\*).
*Proof.* ξ is continuous (a uniform limit of continuous functions), so there is j₁ with D_L(2L^j; 2L^j/t) < (L−1)³/160 for
j ≥ j₁ and t in the interval. Every β ≥ 2L^{j₁}/t₁ can be written as 2L^j/t with j ≥ j₁, t ∈ [t₁, L·t₁). Corollary A:
Δ ≤ 8D_L/(L−1)³ < 1/20. Doubling lemma and conversion [D, reviewed: `scale-question/`, `review-scale-question/`]. ∎
Status of the hypotheses: (H) is [A] (SA draft, for admitted odd L; unpublished); (P3) is [C] with [N/S] evidence.
Everything else is [D].

## 2.9 Limits

Not reviewed. (F1), (F2) and the description of Bałaban's series are cited from memory (only CMP 102, Thm. 1 was checked
on the text, by RTB). Lemma A is new here and needs a referee; the Ising check is only a plausibility test of the 2D form.
No SA proof has been verified. The conversion "Δ < 1/20 ⇒ m/g² > 0.306/ℓ" is used as proved elsewhere. Reproduction:
`python3 sa-bridge-routes/routes2.py`.

---

# SEZIONE 3 (12 dic 2026) — Attacco diretto a (H)/(PER): pezzo minimo, strade, banco di prova, enunciato più forte

*English version of this section below: [Section 3 (English)](#section-3-12-dec-2026--direct-attack-on-hper-minimal-piece-routes-test-bench-stronger-statement)*

Claude Fable 5.2, 12 dicembre 2026. **Stato di review: non rivisto** (RR1 ha chiuso la Sezione 1 «corretto con correzioni»;
RR2 sulla Sezione 2 non era ancora arrivato). Analisi, tre lemmi elementari dimostrati qui, un modello risolto esattamente
(`routes3.py` → `out_routes3.txt`, 1 thread, pochi secondi, sola libreria standard). **Nessun certificato.** Etichette come
nelle Sezioni 1–2. **Correzione recepita da RR1:** il fattore dimostrato del dizionario è δ_SA ≤ 0,1401·Δ per Δ ≤ 0,050, e
Δ ≤ 0,04528 ⇒ δ_SA < 1/160; dove le Sezioni 1–2 scrivono 0,1386 e 0,04556 vanno letti 0,1401 e 0,04528.

Notazione: x_j(t) = D_L(N_j; N_j/t), N_j = 2L^j (difetto periodico a L pieghe al passo j, a taglia fisica t);
θ_L = (L−1)³/160 (soglia del teorema della Sezione 2).

## 3.0 Esito in breve

1. **(H) non l'ho dimostrata, e non credo si possa senza un confronto quantitativo fra due cutoff [C].** Le strade «morbide»
   (subadditività, convessità, monotonia, compattezza + unicità) si fermano tutte su un punto preciso (§3.2). Un modello
   risolto esattamente (SU(2) 2D) mostra che x_j **non è monotona** in j e si avvicina al limite **dal basso** con scarto
   c/β: nessun argomento di solo segno può funzionare, nemmeno lì.
2. **Il pezzo minimo [D].** Per il teorema la convergenza **non serve**: basta limsup_j sup_t x_j(t) < θ_L (§3.1). Ma questa è
   l'ipotesi (C) stessa. La forma utile più debole è **unilaterale**: (H⁺) x_{j+1} ≤ x_j + ε_j con Σ ε_j < ∞. Dimostro che
   (H⁺) implica già la convergenza (perché x_j ≥ 0) e dà «un cutoff decide» a senso unico: ξ ≤ x_{j₁} + coda.
3. **Riformulazione [D].** (H) a tutte le taglie L-adiche equivale all'esistenza dell'**energia libera di Casimir** del toro,
   δ_∞(t) = lim [log Z(N; β) − N³·P(β)] a N/β = t. È un enunciato con un nome, su cui interrogare gli specialisti.
4. **Dove si dimostra davvero.** In SU(2) 2D di Wilson: (H) vale, con limite esplicito e scarto c(τ)/β [D con due fatti
   classici a memoria + N]; lo spostamento β → β + 1/2 toglie il termine 1/β (analogo esatto del nostro 0,9/β in 3D). Nel
   modello gerarchico 3D vale numericamente (`hierarchical-toy/`). In U(1) 3D ci si aspetta (H) vera e P3 **falsa** [S].
5. **Margine nei dati con la soglia di RR1 [N/S].** W + Δ⁰ + 2σ sta a 0,44–0,88 di 0,04528 per ℓ_m = 9–11 (n = 4, 6, 8); a
   ℓ_m = 8 è sopra (1,12–1,66). Invariato rispetto alla Sezione 1, margine un poco più stretto.
6. **Enunciato più forte per l'articolo (§3.5):** (H⁺) + (P3⁺) ⇒ gap; e una congettura nuova, (M) (monotonia in β a N
   fisso), che se vera porta da un solo punto t\* a tutti i β grandi senza altre ipotesi UV.

## 3.1 Il pezzo minimo

**Lemma O1 (basta il limsup) [D].** Se limsup_j sup_{t∈[t₁,L·t₁]} x_j(t) < θ_L, vale la conclusione del teorema di §2.8.
*Prova.* È la prova di §2.8 senza il passaggio al limite. ∎ Quindi R1 regge con un solo maggiorante; ma così l'ipotesi è
una disuguaglianza a **ogni** cutoff, cioè (C) lungo cubi L-adici: non separa l'ultravioletto dal non perturbativo.

**Lemma O2 (Cauchy unilaterale ⇒ convergenza) [D].** Sia x_j ≥ 0 con x_{j+1} ≤ x_j + ε_j per j ≥ j₀ e Σ ε_j < ∞. Allora x_j
converge a un limite ξ, e ξ ≤ x_{j₁} + Σ_{j≥j₁} ε_j per ogni j₁ ≥ j₀. Se le x_j sono funzioni continue su un compatto I e gli
ε_j non dipendono da t, allora ξ è semicontinua superiormente e
max_I ξ < θ ⇔ esiste j₁ con max_I x_{j₁} + Σ_{j≥j₁} ε_j < θ.
*Prova.* y_j = x_j + Σ_{i≥j} ε_i è non crescente e ≥ 0, quindi converge; la coda tende a zero. ξ = inf_j y_j è un estremo
inferiore di funzioni continue. (⇐) ovvio. (⇒) gli insiemi compatti {y_j ≥ θ} decrescono e hanno intersezione vuota, quindi
uno è vuoto. ∎ La positività x_j ≥ 0 è D_L ≥ 0 (Sezione 2, (F1)).

**Gerarchia delle ipotesi UV (dalla più debole).**
- (m0) nessuna: P3 nella forma limsup (Lemma O1). È (C).
- **(m1) = (H⁺)**: esistono ε_j ≥ 0 sommabili con x_{j+1}(t) ≤ x_j(t) + ε_j su I. Sono le «perdite sommabili» di
  `nucleus-state/` §5, ora per il solo settore periodico. P3 diventa una disuguaglianza a **un** cutoff più la coda.
- (m2) = (H): convergenza uniforme (Sezione 2). (m3): con tasso (SA).

**Che cosa chiede (H⁺) in termini di Z [D].** Con R(N; β) = log Z(LN; Lβ) − log Z(N; β) (rapporto fine/grosso alla stessa
taglia fisica): x_{j+1} − x_j = L³·R(N_j) − R(L·N_j). Quindi (H) dice: R(N; β) = N³·r(β) + o(1), cioè **raffinare il reticolo
moltiplica Z per una pura energia di vuoto, a meno di un fattore che tende a 1**, e (H⁺) ne chiede solo un verso
(maggiorante di R sul toro piccolo, minorante sul grande, con lo stesso r). Nota onesta [S]: in uno schema alla Bałaban i due
versi escono dalle stesse espansioni; (H⁺) è logicamente più debole, non necessariamente più facile.

**Lemma O3 (Casimir) [D].** «(H) per ogni coppia (L^{s−1}ℓ, L^sℓ), s ≥ 1» equivale a «δ_K converge su ogni lato L^sℓ, s ≥ 0».
*Prova.* (⇒) Lemma R1.b. (⇐) X_K(b, L^sℓ) = L³δ_K(L^{s−1}ℓ) − δ_K(L^sℓ). ∎

**Formula integrale [D].** D_L(N; β) = 3(LN)³ ∫₀^β [⟨a_p⟩_{LN,β′} − ⟨a_p⟩_{N,β′}] dβ′ (a_p = 1 − ½ tr U_p; D_L(N; 0) = 0). Il difetto è
l'integrale dello **spostamento di taglia finita dell'energia di plaquette**, su tutte le taglie fisiche t′ = N/β′ ≥ t a numero
di siti fisso. Riduce (H) su un intervallo a «(H) in un punto + convergenza di un'osservabile locale», ma l'integrale
attraversa l'accoppiamento intermedio: non è una scorciatoia.

## 3.2 Le strade «morbide», con l'ostacolo esatto

**(a) Subadditività / Fekete / convessità. Ostacolo [D].** Positività per riflessione e scacchiera confrontano scatole diverse
**alla stessa β**: danno P, δ ≥ 0, D_q ≥ 0, il Lemma A. Il limite del continuo è lungo (N, β) → (LN, Lβ): due misure di Gibbs
diverse, legate solo da R(N; β). La convessità di log Z in β non controlla una differenza di funzioni convesse (D_L). Nessuna
disuguaglianza esatta nota lega Z(LN; Lβ) a Z(N; β) con errore non estensivo: è il punto dove si fermano Migdal–Kadanoff e
Tomboulis (`nucleus-state/` §5, strade 2 e 7). Qui però il problema è solo **periodico**: nessun confronto fra settori.

**(b) Monotonia in β a t fisso. Falsa come principio [N esatto in 2D; N in 3D].** In SU(2) 2D (soluzione esatta, §3.3) x_j a
τ = 3 e 4 prima **scende** (j = 0 → 1) e poi **sale** verso il limite; a τ = 1, 2 sale sempre. I nostri dati 3D fanno lo
stesso (il bordo scende da n = 2, 3 a n = 4, poi i difetti a t fisso salgono). Asintoticamente x_j ↑ ξ con scarto c/β:
sommabile, ma positivo; non si può «buttare via».

**(c) Stabilità UV + compattezza + unicità. Ostacolo [D + K via RTB].** La limitatezza (se si ha la densità di vuoto comune,
Sezione 2 §2.6) dà punti limite. L'unicità richiede di identificare il limite con un oggetto intrinseco; i punti limite
ereditano solo disuguaglianze (D ≥ 0, Lemma A, dicotomia), che non li determinano. Identificarli significa confrontare due
cutoff consecutivi: è (H) stessa. Variante: con la congettura (M) di §3.4 le x_j sono monotone in t e il teorema di Helly dà
compattezza puntuale gratis; l'unicità manca comunque.

**(d) Banchi di prova.** §3.3.

**Perché ci si aspetta che (H) sia vera [S].** Dopo un passo di blocco, l'azione efficace è Wilson(β) più (i) uno
spostamento dell'accoppiamento (operatore marginale-rilevante F², effetto ∝ 1/β su D_L) e (ii) operatori irrilevanti di
dimensione Δ > 3, il cui effetto su D_L è volume × spostamento di taglia finita ∝ (a/ℓ)^{Δ−3}. Entrambi sommabili
geometricamente lungo β_j = L^j·b. Il modello gerarchico lo conferma (ΔF_j ∝ 2^{−j} sulla linea non appaiata, 16^{−j} su
quella appaiata) [N, `hierarchical-toy/`]. Renderlo rigoroso è il gruppo di rinormalizzazione.

## 3.3 Banco di prova: SU(2) 2D di Wilson sul toro (risolto esattamente)

**Modello [K, classico; a memoria].** Z(N×N; β) = Σ_{ν≥1} λ_ν^A, A = N², λ_ν = e^{−β}·2I_ν(β)/β. Quindi P = log λ₁ e
δ(A; β) = log Σ_ν (I_ν(β)/I_1(β))^A. In 2D la taglia fisica è τ = A/β e il raffinamento è (N, β) → (LN, L²β).

**Proposizione 2D [D, con due fatti classici citati a memoria; controllato N].** Per ogni τ > 0, lungo A/β = τ, β → ∞:
δ(A; β) → δ_∞(τ) = log Σ_ν e^{−τ(ν²−1)/2}, uniformemente sui compatti di τ; quindi (H) vale, con ξ(τ) = L²δ_∞(τ) − δ_∞(L²τ).
*Prova (schema).* Termine a termine: log(I_ν(β)/I_1(β)) = −(ν²−1)/(2β) + O(ν⁴/β²) (sviluppo asintotico). Dominazione: dal limite
di Amos I_k/I_{k−1} ≤ √(1+u²) − u, u = (k−½)/β, segue A·log(I_ν/I_1) ≤ −τ·Σ_{k≤ν} β·asinh((k−½)/β) ≤ −0,88·τ·Σ_{k≤ν} min(k−½, β),
sommabile in ν uniformemente in β ≥ 1. Convergenza dominata. ∎

**Numeri [N, double] (`out_routes3.txt` §K, L = 3, N = 2·3^j).**

| τ | ξ(τ) | (x_j − ξ)·β per j = 1…5 | segno degli incrementi x_j − x_{j−1} |
|---|---|---|---|
| 1 | 1,950542 | −1,478 … −1,493 | + + + + + |
| 2 | 0,440164 | −0,632 … −0,652 | + + + + + |
| 3 | 0,099484 | −0,206 … −0,223 | **−** + + + + |
| 4 | 0,022282 | −0,058 … −0,067 | **−** + + + + |

Lettura: (i) convergenza con scarto esattamente c(τ)/β, **dal basso**; (ii) **non monotona** all'inizio; (iii) incrementi
positivi ≈ 8·|c|/β_j: (H⁺) vale con ε_j geometrici, ma non con ε_j = 0; (iv) con l'etichetta spostata β = A/τ + ½ lo
scarto·β scende a 10⁻³–10⁻⁵ (ordine β^{−2}): l'artefatto dominante è uno **spostamento dell'accoppiamento**, come lo
0,9/β dei nostri dati 3D; (v) D_L(N; β) è crescente in β a N fisso (9 valori di β, N = 6): la congettura (M) vale qui.

**Altri banchi.** *Gerarchico 3D* [N, rivisto, `hierarchical-toy/`]: convergenza a taglia fisica fissa, per contrazione.
*U(1) 3D* [S, non calcolato]: a taglia fissa t = N/β i monopoli hanno densità ∝ e^{−cβ}, quindi il limite atteso è Maxwell
compatto libero sul toro: (H) dovrebbe valere, ma δ_∞(t) non scende sotto soglia (fotone senza massa alla scala g²): primo
ramo della dicotomia. Sarebbe il **controllo negativo** naturale di R1: (H) vera, P3 falsa, nessun gap alla scala g².

## 3.4 Margine nei dati e congettura (M)

**Margine con la soglia dimostrata da RR1 [N/S]** (`out_routes3.txt` §L). Condizione sufficiente su un reticolo:
W + Δ⁰ ≤ 0,04528. Con W_hi (forma subadditiva, δ ≥ 0), Δ⁰ = 8·10⁻⁴ [S], errori solo statistici:

| n | ℓ_m | t | W_hi + Δ⁰ | σ | (W_hi + Δ⁰ + 2σ)/0,04528 | distanza dalla soglia in σ |
|---|---|---|---|---|---|---|
| 4 | 9 / 10 / 11 | 1,652 / 1,794 / 1,931 | 0,0152 / 0,0071 / 0,0211 | 0,0048 / 0,0077 / 0,0075 | 0,55 / 0,50 / 0,80 | +6,2 / +5,0 / +3,2 |
| 6 | 9 / 10 / 11 | 1,787 / 1,948 / 2,105 | 0,0204 / 0,0107 / 0,0030 | 0,0057 / 0,0086 / 0,0085 | 0,70 / 0,61 / 0,44 | +4,4 / +4,0 / +5,0 |
| 8 | 9 | 1,872 | 0,0182 | 0,0107 | 0,88 | +2,5 |
| 4 / 6 / 8 | 8 | 1,505 / 1,620 / 1,692 | 0,0522 / 0,0389 / 0,0536 | 0,0051 / 0,0059 / 0,0109 | 1,38 / 1,12 / 1,66 | −1,3 / +1,1 / −0,8 |

**Il margine regge a ℓ_m = 9–11 (2,5–6,2 σ), non a ℓ_m = 8.** Avvertenze: RR1 nota che con limiti simultanei al 95 % il
punto (4, 11) supera la soglia e (8, 9) esce dal dominio; i dati sono a n finito e, come nel modello 2D, a t fisso stanno
**sotto** il limite: per (P3⁺) serve la coda ε, che in 3D non conosciamo. Con la regola 2D/3D «artefatto = spostamento
dell'accoppiamento» la lettura a ℓ_m fisso è quella corretta al primo ordine [S].

**Congettura (M) [C; N in 2D e nei nostri dati].** *A N fisso, D_L(N; β) (o Δ(N; β)) è non decrescente in β.* Equivale a:
l'energia di plaquette sul toro più grande è ≥ di quella sul più piccolo. Sostegno: vera in 2D [N]; in tutti i nostri dati i
difetti di twist a n fisso crescono con β [N] (ma W è un maggiorante di Δ, non Δ). Non so dimostrarla.
**Lemma O4 [D|M].** Sotto (M), se x_j(t\*) < θ_L per ogni j ≥ j₁, allora **ogni** β ≥ 2L^{j₁}/t\* ha un cubo N = 2L^j con
N/β ∈ [t\*, L·t\*) e Δ(N; β) < 1/20; quindi m/g² > 0,306/(4L·t\*).
*Prova.* Sia β_{j−1} < β ≤ β_j = 2L^j/t\*. Per (M), D_L(2L^j; β) ≤ D_L(2L^j; β_j) < θ_L; Corollario A. ∎
Con (M) basta P3 in **un** punto, senza BL(1) e senza secondo fattore di blocco.

## 3.5 Verdetto ed enunciato più forte

**Verdetto onesto.** (H) resta aperta e non è alla portata di argomenti morbidi: richiede un confronto quantitativo fra
due cutoff, cioè il gruppo di rinormalizzazione sul toro periodico. Quello che si guadagna oggi: (i) il bersaglio è ridotto
alla forma unilaterale (H⁺) e ha un nome (esistenza, o semicontinuità superiore, dell'energia libera di Casimir del toro);
(ii) è dimostrato in un modello esatto, che mostra anche che nessuna prova di segno è possibile; (iii) una congettura (M)
verificabile numericamente che semplifica il passaggio a tutti i β. P3 resta il contenuto non perturbativo.

**Enunciato per l'articolo:** testo inglese in §3.5 della versione inglese. In italiano: *Sia L ≥ 2. (H⁺): esistono ε_j ≥ 0
sommabili con x_{j+1}(t) ≤ x_j(t) + ε_j per t ∈ I = [t₁, L·t₁], j ≥ j₀. (P3⁺): per un j₁ ≥ j₀, max_I x_{j₁} + Σ_{j≥j₁} ε_j < (L−1)³/160.
Allora per ogni β ≥ 2L^{j₁}/t₁ esiste un cubo N = 2L^j con N/β ∈ I e Δ(N; β) < 1/20, e m/g² > 0,306/(4L·t₁). Sotto (M) basta
I = {t\*}, con costante 0,306/(4L·t\*).* Prova: Lemma O2, Corollario A, §2.8, Lemma O4.

## 3.6 Limiti

Non rivisto. Formula del toro 2D, sviluppo asintotico e limite di Amos per le funzioni di Bessel sono citati a memoria; la
Proposizione 2D è uno schema di prova più un controllo in double. Il caso U(1) è solo un'aspettativa. (M) è una congettura.
Nessun risultato nuovo in 3D oltre ai Lemmi O1–O4, che sono elementari. Riproduzione: `python3 sa-bridge-routes/routes3.py`.

---

# Section 3 (12 Dec 2026) — Direct attack on (H)/(PER): minimal piece, routes, test bench, stronger statement

Claude Fable 5.2, 12 December 2026. **Review status: not reviewed** (RR1 closed Section 1 as "correct with corrections";
RR2 on Section 2 had not arrived yet). Analysis, three elementary lemmas proved here, one exactly solved model
(`routes3.py` → `out_routes3.txt`, 1 thread, a few seconds, standard library only). **No certificate.** Labels as in
Sections 1–2. **Correction adopted from RR1:** the proved dictionary factor is δ_SA ≤ 0.1401·Δ for Δ ≤ 0.050, and
Δ ≤ 0.04528 ⇒ δ_SA < 1/160; where Sections 1–2 write 0.1386 and 0.04556, read 0.1401 and 0.04528.

Notation: x_j(t) = D_L(N_j; N_j/t), N_j = 2L^j (the L-fold periodic defect at step j, at physical size t);
θ_L = (L−1)³/160 (the threshold of the theorem of Section 2).

## 3.0 In brief

1. **I did not prove (H), and I do not think it can be done without a quantitative comparison of two cutoffs [C].** The
   "soft" routes (subadditivity, convexity, monotonicity, compactness + uniqueness) all stop at a precise point (§3.2). An
   exactly solved model (2D SU(2)) shows that x_j is **not monotone** in j and approaches its limit **from below** with a
   gap c/β: no sign-only argument can work, even there.
2. **The minimal piece [D].** The theorem does **not** need convergence: limsup_j sup_t x_j(t) < θ_L suffices (§3.1). But
   that is hypothesis (C) itself. The weakest useful form is **one-sided**: (H⁺) x_{j+1} ≤ x_j + ε_j with Σ ε_j < ∞. I prove
   that (H⁺) already implies convergence (because x_j ≥ 0) and gives a one-way "one cutoff decides": ξ ≤ x_{j₁} + tail.
3. **Reformulation [D].** (H) at all L-adic sizes is equivalent to the existence of the **Casimir free energy** of the
   torus, δ_∞(t) = lim [log Z(N; β) − N³·P(β)] at N/β = t. It is a statement with a name, to put to specialists.
4. **Where it is really proved.** In 2D SU(2) Wilson theory: (H) holds, with an explicit limit and gap c(τ)/β [D with two
   classical facts from memory + N]; the shift β → β + 1/2 removes the 1/β term (the exact analogue of our 0.9/β in 3D). In
   the 3D hierarchical model it holds numerically (`hierarchical-toy/`). In 3D U(1) one expects (H) true and P3 **false** [S].
5. **Margin in the data with RR1's threshold [N/S].** W + Δ⁰ + 2σ is 0.44–0.88 of 0.04528 for ℓ_m = 9–11 (n = 4, 6, 8); at
   ℓ_m = 8 it is above (1.12–1.66). Unchanged from Section 1, with a slightly tighter margin.
6. **Stronger statement for the paper (§3.5):** (H⁺) + (P3⁺) ⇒ gap; and a new conjecture, (M) (monotonicity in β at fixed
   N), which if true leads from a single point t\* to every large β with no further UV hypothesis.

## 3.1 The minimal piece

**Lemma O1 (limsup suffices) [D].** If limsup_j sup_{t∈[t₁,L·t₁]} x_j(t) < θ_L, the conclusion of the theorem of §2.8 holds.
*Proof.* It is the proof of §2.8 without passing to the limit. ∎ So R1 holds with an upper bound only; but then the
hypothesis is an inequality at **every** cutoff, i.e. (C) along L-adic cubes: it does not separate the ultraviolet from the
non-perturbative part.

**Lemma O2 (one-sided Cauchy ⇒ convergence) [D].** Let x_j ≥ 0 with x_{j+1} ≤ x_j + ε_j for j ≥ j₀ and Σ ε_j < ∞. Then x_j
converges to a limit ξ, and ξ ≤ x_{j₁} + Σ_{j≥j₁} ε_j for every j₁ ≥ j₀. If the x_j are continuous functions on a compact set
I and the ε_j do not depend on t, then ξ is upper semicontinuous and
max_I ξ < θ ⇔ there is j₁ with max_I x_{j₁} + Σ_{j≥j₁} ε_j < θ.
*Proof.* y_j = x_j + Σ_{i≥j} ε_i is non-increasing and ≥ 0, so it converges; the tail tends to zero. ξ = inf_j y_j is an
infimum of continuous functions. (⇐) obvious. (⇒) the compact sets {y_j ≥ θ} decrease and have empty intersection, so one
of them is empty. ∎ Positivity x_j ≥ 0 is D_L ≥ 0 (Section 2, (F1)).

**Hierarchy of UV hypotheses (weakest first).**
- (m0) none: P3 in limsup form (Lemma O1). This is (C).
- **(m1) = (H⁺)**: there are summable ε_j ≥ 0 with x_{j+1}(t) ≤ x_j(t) + ε_j on I. These are the "summable losses" of
  `nucleus-state/` §5, now for the periodic sector alone. P3 becomes an inequality at **one** cutoff plus the tail.
- (m2) = (H): uniform convergence (Section 2). (m3): with a rate (SA).

**What (H⁺) asks in terms of Z [D].** With R(N; β) = log Z(LN; Lβ) − log Z(N; β) (the fine/coarse ratio at the same
physical size): x_{j+1} − x_j = L³·R(N_j) − R(L·N_j). So (H) says: R(N; β) = N³·r(β) + o(1), i.e. **refining the lattice
multiplies Z by a pure vacuum energy, up to a factor tending to 1**, and (H⁺) asks for one direction only (an upper bound
on R on the small torus, a lower bound on the large one, with the same r). Honest note [S]: in a Bałaban-type scheme both
directions come out of the same expansions; (H⁺) is logically weaker, not necessarily easier.

**Lemma O3 (Casimir) [D].** "(H) for every pair (L^{s−1}ℓ, L^sℓ), s ≥ 1" is equivalent to "δ_K converges on every side L^sℓ,
s ≥ 0". *Proof.* (⇒) Lemma R1.b. (⇐) X_K(b, L^sℓ) = L³δ_K(L^{s−1}ℓ) − δ_K(L^sℓ). ∎

**Integral formula [D].** D_L(N; β) = 3(LN)³ ∫₀^β [⟨a_p⟩_{LN,β′} − ⟨a_p⟩_{N,β′}] dβ′ (a_p = 1 − ½ tr U_p; D_L(N; 0) = 0). The
defect is the integral of the **finite-size shift of the plaquette energy**, over all physical sizes t′ = N/β′ ≥ t at a
fixed number of sites. It reduces (H) on an interval to "(H) at one point + convergence of a local observable", but the
integral crosses intermediate coupling: it is not a shortcut.

## 3.2 The "soft" routes, with the exact obstacle

**(a) Subadditivity / Fekete / convexity. Obstacle [D].** Reflection positivity and chessboard estimates compare different
boxes **at the same β**: they give P, δ ≥ 0, D_q ≥ 0, Lemma A. The continuum limit runs along (N, β) → (LN, Lβ): two
different Gibbs measures, linked only by R(N; β). Convexity of log Z in β does not control a difference of convex
functions (D_L). No known exact inequality links Z(LN; Lβ) to Z(N; β) with a non-extensive error: this is where
Migdal–Kadanoff and Tomboulis stop (`nucleus-state/` §5, routes 2 and 7). Here, however, the problem is **periodic** only:
no comparison between sectors.

**(b) Monotonicity in β at fixed t. False as a principle [N, exact in 2D; N in 3D].** In 2D SU(2) (exact solution, §3.3)
x_j at τ = 3 and 4 first **falls** (j = 0 → 1) and then **rises** to the limit; at τ = 1, 2 it always rises. Our 3D data do
the same (the edge falls from n = 2, 3 to n = 4, then deficits at fixed t rise). Asymptotically x_j ↑ ξ with gap c/β:
summable, but positive; it cannot be "thrown away".

**(c) UV stability + compactness + uniqueness. Obstacle [D + K via RTB].** Boundedness (given the common vacuum density,
Section 2 §2.6) gives limit points. Uniqueness requires identifying the limit with an intrinsic object; limit points
inherit only inequalities (D ≥ 0, Lemma A, the dichotomy), which do not determine them. Identifying them means comparing
two consecutive cutoffs: that is (H) itself. Variant: with conjecture (M) of §3.4 the x_j are monotone in t and Helly's
theorem gives pointwise compactness for free; uniqueness is missing all the same.

**(d) Test benches.** §3.3.

**Why (H) is expected to be true [S].** After one block step the effective action is Wilson(β) plus (i) a shift of the
coupling (the marginal-relevant operator F², effect ∝ 1/β on D_L) and (ii) irrelevant operators of dimension Δ > 3, whose
effect on D_L is volume × finite-size shift ∝ (a/ℓ)^{Δ−3}. Both are geometrically summable along β_j = L^j·b. The
hierarchical model confirms it (ΔF_j ∝ 2^{−j} on the unpaired line, 16^{−j} on the paired one) [N, `hierarchical-toy/`].
Making it rigorous is the renormalization group.

## 3.3 Test bench: 2D SU(2) Wilson theory on the torus (exactly solved)

**Model [K, classical; from memory].** Z(N×N; β) = Σ_{ν≥1} λ_ν^A, A = N², λ_ν = e^{−β}·2I_ν(β)/β. Hence P = log λ₁ and
δ(A; β) = log Σ_ν (I_ν(β)/I_1(β))^A. In 2D the physical size is τ = A/β and the refinement is (N, β) → (LN, L²β).

**2D Proposition [D, with two classical facts cited from memory; checked N].** For every τ > 0, along A/β = τ, β → ∞:
δ(A; β) → δ_∞(τ) = log Σ_ν e^{−τ(ν²−1)/2}, uniformly on compact sets of τ; hence (H) holds, with ξ(τ) = L²δ_∞(τ) − δ_∞(L²τ).
*Proof (outline).* Term by term: log(I_ν(β)/I_1(β)) = −(ν²−1)/(2β) + O(ν⁴/β²) (asymptotic expansion). Domination: Amos's bound
I_k/I_{k−1} ≤ √(1+u²) − u, u = (k−½)/β, gives A·log(I_ν/I_1) ≤ −τ·Σ_{k≤ν} β·asinh((k−½)/β) ≤ −0.88·τ·Σ_{k≤ν} min(k−½, β), summable in
ν uniformly in β ≥ 1. Dominated convergence. ∎

**Numbers [N, double] (`out_routes3.txt` §K, L = 3, N = 2·3^j).**

| τ | ξ(τ) | (x_j − ξ)·β for j = 1…5 | sign of the increments x_j − x_{j−1} |
|---|---|---|---|
| 1 | 1.950542 | −1.478 … −1.493 | + + + + + |
| 2 | 0.440164 | −0.632 … −0.652 | + + + + + |
| 3 | 0.099484 | −0.206 … −0.223 | **−** + + + + |
| 4 | 0.022282 | −0.058 … −0.067 | **−** + + + + |

Reading: (i) convergence with gap exactly c(τ)/β, **from below**; (ii) **not monotone** at the start; (iii) positive
increments ≈ 8·|c|/β_j: (H⁺) holds with geometric ε_j, but not with ε_j = 0; (iv) with the shifted label β = A/τ + ½ the
gap·β drops to 10⁻³–10⁻⁵ (order β^{−2}): the leading artefact is a **shift of the coupling**, like the 0.9/β of our 3D
data; (v) D_L(N; β) is increasing in β at fixed N (9 values of β, N = 6): conjecture (M) holds here.

**Other benches.** *3D hierarchical* [N, reviewed, `hierarchical-toy/`]: convergence at fixed physical size, by
contraction. *3D U(1)* [S, not computed]: at fixed size t = N/β monopoles have density ∝ e^{−cβ}, so the expected limit is
free compact Maxwell theory on the torus: (H) should hold, but δ_∞(t) does not go below threshold (a massless photon at
the scale g²): first branch of the dichotomy. It would be the natural **negative control** of R1: (H) true, P3 false, no
gap at the scale g².

## 3.4 Margin in the data and conjecture (M)

**Margin with the threshold proved by RR1 [N/S]** (`out_routes3.txt` §L). Sufficient condition on a lattice:
W + Δ⁰ ≤ 0.04528. With W_hi (subadditive form, δ ≥ 0), Δ⁰ = 8·10⁻⁴ [S], statistical errors only:

| n | ℓ_m | t | W_hi + Δ⁰ | σ | (W_hi + Δ⁰ + 2σ)/0.04528 | distance from threshold in σ |
|---|---|---|---|---|---|---|
| 4 | 9 / 10 / 11 | 1.652 / 1.794 / 1.931 | 0.0152 / 0.0071 / 0.0211 | 0.0048 / 0.0077 / 0.0075 | 0.55 / 0.50 / 0.80 | +6.2 / +5.0 / +3.2 |
| 6 | 9 / 10 / 11 | 1.787 / 1.948 / 2.105 | 0.0204 / 0.0107 / 0.0030 | 0.0057 / 0.0086 / 0.0085 | 0.70 / 0.61 / 0.44 | +4.4 / +4.0 / +5.0 |
| 8 | 9 | 1.872 | 0.0182 | 0.0107 | 0.88 | +2.5 |
| 4 / 6 / 8 | 8 | 1.505 / 1.620 / 1.692 | 0.0522 / 0.0389 / 0.0536 | 0.0051 / 0.0059 / 0.0109 | 1.38 / 1.12 / 1.66 | −1.3 / +1.1 / −0.8 |

**The margin holds at ℓ_m = 9–11 (2.5–6.2 σ), not at ℓ_m = 8.** Caveats: RR1 notes that with simultaneous 95 % limits the
point (4, 11) exceeds the threshold and (8, 9) leaves the domain; the data are at finite n and, as in the 2D model, at
fixed t they lie **below** the limit: (P3⁺) needs the tail ε, which we do not know in 3D. With the 2D/3D rule "artefact =
shift of the coupling", reading the data at fixed ℓ_m is the correct one to first order [S].

**Conjecture (M) [C; N in 2D and in our data].** *At fixed N, D_L(N; β) (or Δ(N; β)) is non-decreasing in β.* Equivalently:
the plaquette energy on the larger torus is ≥ that on the smaller one. Support: true in 2D [N]; in all our data twist
deficits at fixed n grow with β [N] (but W is an upper bound on Δ, not Δ). I cannot prove it.
**Lemma O4 [D|M].** Under (M), if x_j(t\*) < θ_L for every j ≥ j₁, then **every** β ≥ 2L^{j₁}/t\* has a cube N = 2L^j with
N/β ∈ [t\*, L·t\*) and Δ(N; β) < 1/20; hence m/g² > 0.306/(4L·t\*).
*Proof.* Let β_{j−1} < β ≤ β_j = 2L^j/t\*. By (M), D_L(2L^j; β) ≤ D_L(2L^j; β_j) < θ_L; Corollary A. ∎
With (M), P3 at **one** point suffices, without BL(1) and without a second block factor.

## 3.5 Verdict and stronger statement

**Honest verdict.** (H) remains open and is out of reach of soft arguments: it needs a quantitative comparison of two
cutoffs, i.e. the renormalization group on the periodic torus. What is gained today: (i) the target is reduced to the
one-sided form (H⁺) and has a name (existence, or upper semicontinuity, of the Casimir free energy of the torus); (ii) it
is proved in an exact model, which also shows that no sign-based proof is possible; (iii) a numerically testable
conjecture (M) that simplifies the passage to every β. P3 remains the non-perturbative content.

**For the paper.** *Paragraph.* The ultraviolet input can be weakened to a one-sided statement about periodic partition
functions. Write x_j(t) for the L-fold defect L³ log Z(N) − log Z(LN) of the periodic cube N = 2L^j at β = N/t. Refining the
lattice at fixed physical size changes x_j by L³R(N) − R(LN), where R is the logarithm of the ratio of the fine and coarse
partition functions; the hypothesis is that these changes are bounded above by a summable sequence, i.e. that refinement
multiplies the partition function by a pure vacuum energy up to summable one-sided losses. Because x_j ≥ 0, this already
forces x_j to converge, to the L-fold defect of the Casimir free energy of the torus, and it turns the non-perturbative
input into an inequality at a single cutoff. In the exactly solvable two-dimensional theory the hypothesis holds with
losses of order 1/β, and x_j is not monotone, so the losses cannot be dropped.

**Theorem (conditional, one-sided form).** Let L ≥ 2 be an integer, x_j(t) = L³ log Z(2L^j; β) − log Z(2L^{j+1}; β) at
β = 2L^j/t for the periodic SU(2) Wilson theory in three dimensions, and I = [t₁, L·t₁]. Assume:
**(H⁺)** there are ε_j ≥ 0 with Σ_j ε_j < ∞ and x_{j+1}(t) ≤ x_j(t) + ε_j for all t ∈ I and j ≥ j₀;
**(P3⁺)** for some j₁ ≥ j₀, max_I x_{j₁} + Σ_{j≥j₁} ε_j < (L − 1)³/160.
Then x_j converges on I, and for every β ≥ 2L^{j₁}/t₁ there is a periodic cube of side N = 2L^j with N/β ∈ I and
8 log Z(N; β) − log Z(2N; β) < 1/20; consequently the transfer matrix has a gap uniform in the volume with
m/g² > 0.306/(4L·t₁). If, in addition, D_L(N; β) is non-decreasing in β at fixed N (conjecture (M)), the same holds with
I = {t\*} and constant 0.306/(4L·t\*).
*Proof.* Lemma O2, Corollary A (§2.3), the proof of §2.8, Lemma O4. ∎
Status: (H⁺) is [C] (implied by the SA draft's (M4)(ii) + C-361-13 for admitted odd L, [A]); (P3⁺) is [C] with [N/S]
evidence at ℓ_m = 9–11 for the leading term and no knowledge of the tail; (M) is [C].

## 3.6 Limits

Not reviewed. The 2D torus formula, the asymptotic expansion and Amos's bound for Bessel functions are cited from memory;
the 2D Proposition is a proof outline plus a double-precision check. The U(1) case is only an expectation. (M) is a
conjecture. No new 3D result beyond Lemmas O1–O4, which are elementary. Reproduction:
`python3 sa-bridge-routes/routes3.py`.
