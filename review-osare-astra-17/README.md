# Referto · OSA17 (controesempio con azione lineare alla regola d'induzione)

Referee: Claude Opus (famiglia diversa dall'autore, GPT Astra). Oggetto: [`osare-astra-17/README.md`](../osare-astra-17/README.md), [`check.py`](../osare-astra-17/check.py), [`check.txt`](../osare-astra-17/check.txt). Data: 22 dic 2026.

**Verdetto: corretto con correzioni.** Non ho trovato errori matematici: l'enunciato del §1 è dimostrato, con i suoi numeri. Le correzioni riguardano portata, precedenti ed esposizione. La costruzione si può semplificare.

| Punto | Verdetto |
|---|---|
| 1. Modello | corretto |
| 2. Positività e trasferimento | corretto |
| 3. Formula dei piani e valore di G | corretto (il minorante vero è un po' migliore: 0,449274) |
| 4. Stime in b, varianza | corretto; evitabile in gran parte (correzione 6) |
| 5. Asintotica a volume fisso | corretto; vale solo per b enorme (correzione 1) |
| 6. Nessun seme all'arrivo | rispettata (correzione 7) |
| 7. Significato | corretto ma stretto (correzioni 1, 2, 5) |
| 8. Priorità | da correggere (3, 4) |

Etichette: [D] dimostrato, [cert] certificato con ipotesi, [N] numerico, [S] euristico. Script: [`indep.py`](indep.py), uscita [`indep.txt`](indep.txt). Non importa `check.py`.

## 1. Che cosa ho rifatto

**Modello [D].** E_p è funzione di classe di un gruppo compatto, somma su facce, lineare in b. Sulle facce normali all'asse i agisce solo la componente finita i. La simmetria cubica vale permutando insieme assi e componenti, come dichiarato: è una simmetria combinata, e la funzione di faccia non è la stessa per le tre orientazioni. E_p ≥ 0 con uguaglianza solo se z = 0 e u = 1, quindi il minimo è unico.

**Positività [D].** a_i, D e u sono di tipo positivo, quindi lo è anche exp[bc a_i + bλD(1+u)]. Il trasferimento è il prodotto dei nuclei per la proiezione di gauge, con la radice del peso spaziale ai due lati: positivo e a traccia finita. Tr T^L ricostruisce Z anche per lati 1 e 2, con link che si riavvolgono. Controllo [N] su una componente Z₂: Z(1,2,2) calcolata con il tempo lungo due direzioni diverse coincide, autovalori ≥ 0 entro l'arrotondamento.

**Piani [D].** Z_A = m^A(1+d r^A) e p_A coincidono con l'enumerazione esatta su tutte le configurazioni di link in 13 tori (q ≤ 5, lati da 1). Il conteggio è verificato con union-find sull'incidenza link–facce in 3D per s = 1, 2, 3, 4, 8:
- in e: 8s piani di area 2s², meno 4s di area 4s²;
- in Δ: 24s piani di area s², meno 6s di area 4s²;
- il termine di volume si cancella in entrambi.

**Incremento [D].** Eliminando y si ottiene R(r) = r(2+30r)/(1+31r²). H' ha il segno di 1−x. I segni della perturbazione sono −bM_sε ≤ e−e₀ ≤ bM_sε, quindi il costo su G è (2β+β)M₈ε ≤ 3·1,80·M₈ε. Con intervalli razionali applicati direttamente a y(β) e y(2β), sull'intera finestra:

Δ(4) ≤ 0,001983616, e(4) ≤ 0,000005151, e(8) ≤ 0,000041199, **G(8) ≥ 0,449274**.

È coerente con il minorante 0,447477860409 dell'autore, che usa gli estremi arrotondati di r.

**Stime in b [D].** Rifatte a mano:
- P_rect − P_cube = (2c/3)(p_{4s²} − p_{2s²}) nel modello 0. L'area minima è 2, quindi s = 1 è incluso.
- p − p_A ≤ 5/6: per r ≥ 1/6 basta p ≤ (31/32)(5/6); per r < 1/6 la frazione è al più 37/67.
- L'errore di pendenza è 0,0012996 per b ≤ 4, inclusi b = 0 e 0 < b < h. Per b ≥ 4 basta la monotonia di −F'.
- La varianza condizionata è al più quella libera divisa per la probabilità dell'evento (≥ 1/q). Seguono i tetti 11907,03 e 11022,49, sotto 12100.
- [N] I valori veri nel modello 0 sono molto più piccoli: |e'|/(24s³) ≤ 0,54 e Var ≤ 260.

**Volume fisso [D].**
- Le facce scelte sono 2v−2. Con i quattro vincoli trasversi si hanno 6v−2 coordinate normali, da cui l'esponente 3v−1.
- La regione vicina alle triple centrali pesa O(η): r²dr per r², per b⁻²r⁻⁴.
- La probabilità di piattezza è q^{2−2v} per componente. Ho verificato il rango 2v−2 della cobordo modulo 2, 3 e un primo grande su cinque tori.
- q^{6−6v}λ^{1−3v} = q^{12v}, che si cancella in e. Dunque la costante dopo log b coincide davvero con quella di Wilson per ogni s ≥ 3 fissato. La scelta λ = q⁻⁶ è fatta apposta per questo.

## 2. Che cosa significa

**Meccanismo.** Nella banda il fattore SU(2) è inerte (coupling effettivo λβ ≈ 2·10⁻⁹). Conta solo una pila di teorie Z₃₂ bidimensionali. La loro area di correlazione 1/(−log r) cresce come e^{cb}/32: da β a 2β aumenta di 14–16 volte [N], contro il fattore 4 della scala canonica in 3D (a ∝ 1/β). In più, 31 modi crescono insieme. Il modello 0 non ha transizioni di fase a volume infinito e ha tensione di stringa positiva a ogni b [D]. La regola quindi fallisce anche senza transizioni e con confinamento a ogni b: manca il controllo **quantitativo** della scala.

**Dimostrazioni escluse.** Quelle che usano soltanto, insieme:
- positività di riflessione e trasferimento positivo in ogni direzione, raddoppio a β fisso;
- azione di placchetta di tipo positivo, lineare in b; convessità e analiticità a volume finito;
- |F'| ≤ 6v, e ≤ 24bs³, il tetto di varianza su 3×6×6;
- i semi come **disuguaglianze** (anche e(3;2) ≤ 0,0551112, vedi correzione 5);
- l'asintotica a volume fisso senza soglia né uniformità.

In particolare è esclusa la strada (A) del prompt (Grönwall o varianza in b, più semi a β) se usa solo questi ingredienti.

**Dimostrazioni non escluse.** Quelle che usano almeno uno dei fatti seguenti:
- il peso esplicito di SU(2) (rapporti di Bessel, 6j/9j, valori esatti dei semi);
- una sola funzione di placchetta, uguale su tutte le facce;
- una legge di scala quantitativa, per esempio un minorante di tipo b⁻² per la tensione di stringa;
- un controllo ultravioletto uniforme nella taglia o con soglia esplicita;
- la legge condizionata del singolo link di OSA16 (cambio di segno, m_j ∈ [0,4]), di cui il modello conserva solo la conseguenza numerica.

**La frase conclusiva del README** («esclude la deduzione dalle sole proprietà del §1») è esatta e non più ampia di quanto provato. Manca però l'avvertenza sulla soglia dell'asintotica (correzione 1).

**Rispetto a OSA15 e Prop. 3.** È un'aggiunta reale: chiude proprio le vie che il referto di OSA15 lasciava aperte (linearità, analiticità, Lipschitz, e ≤ 24βl³). I due risultati sono complementari e nessuno contiene l'altro. OSA15 conserva a ogni β la legge esatta di Wilson ma non la linearità; OSA17 fa il contrario. Un modello che conservi entrambe è Wilson stesso.

**Bastava un esempio più semplice?** Sì, in parte [D, `indep.py` I]:

| Variante | Δ(4) ≤ | G(8) ≥ | Nota |
|---|---:|---:|---|
| q=10, c=7/5, senza SU(2) | 0,037025469 | 0,070244 | solo piani; \|e'\| ≤ 24s³ immediato |
| q=13, c=3/2, senza SU(2) | 0,029427324 | 0,201151 | come sopra |
| q=13, c=3/2, λ=13⁻⁶, con SU(2) | 0,030572926 | 0,173656 | tutte le proprietà di OSA17, asintotica inclusa |
| U(1)³ connesso, g=((1+cos θ)/2)¹⁰⁰, c=19/10 | 0,007607955 | 0,198380 | gruppo connesso; vedi sotto |

- Con c ≤ 3/2 si ha (2c/3)p < 1, quindi il lemma del 5/6 non serve. Il fattore SU(2) serve solo per l'asintotica e per il minimo unico.
- La variante U(1)³ mostra che il gruppo finito non è essenziale. Per essa Δ, e e G sono [D] sulla finestra (uso la monotonia in b dei coefficienti, disuguaglianza di Ginibre, citata a memoria). Il limite su |e'| è solo [N] (massimo 0,473 su griglia). La varianza non è controllata, e la sua asintotica **non** è quella di Wilson: ha modi nulli in più.

## 3. Correzioni

Righe di `osare-astra-17/README.md`, parte italiana; le righe della parte inglese sono nella versione inglese qui sotto.

1. **[media, portata] r. 21 e r. 102 (§1, §5), «anche la costante dopo log b coincide».** Aggiungere che l'accordo comincia solo per λb grande, λ = 2⁻³⁰. Per ogni b ∈ [6, 10⁵] si ha e(8;b) ≥ 108,601 [D], sul plateau 32 log 32. Il §5 dice «nessuna uniformità», ma non quanto è lontana la soglia. Con una soglia ultravioletta moderata, l'asintotica escluderebbe questo modello.
2. **[media, portata] r. 122, «Che cosa non è dimostrato».** Aggiungere alle proprietà non conservate: la scala canonica a ∝ 1/β nella banda, e il fatto che SU(2) vi è inerte. Dire che il gruppo sconnesso non è essenziale (variante U(1)³).
3. **[media, citazione] r. 116, «Priorità», Asorey et al.** hep-lat/9305022 riguarda il modello a orologio **unidimensionale** per q → ∞ (dall'abstract), non una «traccia in 2D». Correggere in «traccia di catena 1D, formalmente analoga». Il PDF non era raggiungibile: l'eq. 4 non è verificata.
4. **[media, precedente mancante] r. 116: van Enter–Shlosman**, [cond-mat/0306362](https://arxiv.org/abs/cond-mat/0306362), CMP 255 (2005) 21–32. Dimostrano transizioni del primo ordine in d ≥ 3 per gauge continui con azione ((1+L)/2)^p, lineare nella temperatura inversa, con positività di riflessione e analogia con Potts. Non trattano e né (R_G), ma mostrano già che un'azione lineare, positiva e a simmetria continua può cambiare regime bruscamente. Da citare.
5. **[lieve, rafforzamento] r. 16. Semi oltre la finestra.** Il modello soddisfa anche e(3;2) ≤ 0,0551112 di OSA10: vale e(3;2) ≤ 0,0029339 [D]. Conviene dirlo, perché toglie l'obiezione «basta aggiungere i semi certificati fino a 2».
6. **[lieve, semplificazione] rr. 70–85 (§4).** Con q = 13, c = 3/2, λ = 13⁻⁶ si evitano il lemma del 5/6 e la distinzione r ≷ 1/6. Rapporto di pendenza ≤ 0,933706, varianza ≤ 7659,51.
7. **[lieve] r. 3, «Regola rispettata».** È vero che non entra alcun seme a 2β. Va detto però che il modello è risolto esattamente anche a 2β (y → y²): per un controesempio è legittimo, ma non è un metodo trasferibile a Wilson.
8. **[lieve, etichetta] r. 122, «[C] La regola per Wilson resta aperta».** Un problema aperto non è una congettura: togliere [C].
9. **[lieve] r. 112 (§6), check.py.** Dichiarare che controlla solo l'aritmetica e la ricorrenza di un piano a y = 22. Non controlla il conteggio dei piani, la positività né il §5. Il conteggio è ora in `indep.py` B.
10. **[lieve, link] rr. 85 e 89.** `osare-astra-16/README.md#L25` punta a una riga vuota; `osare-astra-15/README.md#L28` punta alla nota su b ≥ 1 e non alle coordinate.

## 4. Priorità e letture

Ricerca web mirata: pile di piani bidimensionali come controesempio di scala; gauge non lineari con transizioni del primo ordine. Nessun riscontro dello stesso enunciato. Gli ingredienti (traccia 2D, Potts, piani disaccoppiati) sono elementari o noti. **Priorità da verificare.**

- **Letto:** gli abstract di 2207.08339, 2607.02434, 1803.01950, hep-lat/9305022; le parti sul gauge di cond-mat/0306362; le righe citate di `YM3_II.tex`, che corrispondono all'uso fattone.
- **Non verificato:** Hexagon §9.2, Grover, rStation, la scheda OpenAI.

`check.py` rieseguito: uscita identica.

## 5. In una v3 della nota?

Sì, ma breve: un'osservazione dopo la Prop. 3, mezza pagina, con la variante q = 13 e le correzioni 1, 2 e 4. Messaggio: «né la legge esatta a β fisso (OSA15) né la linearità con le stime morbide in β (OSA17) bastano; serve un'informazione quantitativa sulla scala». Non è un progresso verso (R_G) per Wilson.

Riproduzione (circa 20 s, 1 thread):

```bash
OMP_NUM_THREADS=1 nice .venv/bin/python -B review-osare-astra-17/indep.py
```

---

## English version

# Review · OSA17 (a counterexample with linear action to the induction rule)

Referee: Claude Opus (a different family from the author, GPT Astra). Object: [`osare-astra-17/README.md`](../osare-astra-17/README.md), [`check.py`](../osare-astra-17/check.py), [`check.txt`](../osare-astra-17/check.txt). Date: 22 Dec 2026.

**Verdict: correct with corrections.** I found no mathematical error: the statement of §1 is proved, with its numbers. The corrections concern scope, precedents and exposition. The construction can be simplified.

| Item | Verdict |
|---|---|
| 1. Model | correct |
| 2. Positivity and transfer matrix | correct |
| 3. Plane formula and value of G | correct (the true lower bound is slightly better: 0.449274) |
| 4. Estimates in b, variance | correct; largely avoidable (correction 6) |
| 5. Fixed-volume asymptotics | correct; holds only for enormous b (correction 1) |
| 6. No seed at the arrival coupling | respected (correction 7) |
| 7. Meaning | correct but narrow (corrections 1, 2, 5) |
| 8. Priority | to be corrected (3, 4) |

Labels: [D] proved, [cert] certified with hypotheses, [N] numerical, [S] heuristic. Script: [`indep.py`](indep.py), output [`indep.txt`](indep.txt). It does not import `check.py`.

## 1. What I redid

**Model [D].** E_p is a class function of a compact group, summed over faces, linear in b. On faces normal to axis i only the finite component i acts. Cubic symmetry holds when axes and components are permuted together, as declared: it is a combined symmetry, and the face function is not the same for the three orientations. E_p ≥ 0 with equality only if z = 0 and u = 1, so the minimum is unique.

**Positivity [D].** a_i, D and u are of positive type, hence so is exp[bc a_i + bλD(1+u)]. The transfer operator is the product of the kernels times the gauge projection, with the square root of the spatial weight on both sides: positive and trace class. Tr T^L recovers Z also for sides 1 and 2, with wrapping links. Check [N] on one Z₂ component: Z(1,2,2) computed with time along two different directions agrees, eigenvalues ≥ 0 up to rounding.

**Planes [D].** Z_A = m^A(1+d r^A) and p_A agree with exact enumeration over all link configurations on 13 tori (q ≤ 5, sides from 1). The counting is verified by union-find on the 3D link–face incidence for s = 1, 2, 3, 4, 8:
- in e: 8s planes of area 2s², minus 4s of area 4s²;
- in Δ: 24s planes of area s², minus 6s of area 4s²;
- the volume term cancels in both.

**Increment [D].** Eliminating y gives R(r) = r(2+30r)/(1+31r²). H' has the sign of 1−x. The perturbation signs are −bM_sε ≤ e−e₀ ≤ bM_sε, so the cost on G is (2β+β)M₈ε ≤ 3·1.80·M₈ε. With rational intervals applied directly to y(β) and y(2β), on the whole window:

Δ(4) ≤ 0.001983616, e(4) ≤ 0.000005151, e(8) ≤ 0.000041199, **G(8) ≥ 0.449274**.

This is consistent with the author's lower bound 0.447477860409, which uses rounded endpoints for r.

**Estimates in b [D].** Redone by hand:
- P_rect − P_cube = (2c/3)(p_{4s²} − p_{2s²}) in model 0. The smallest area is 2, so s = 1 is included.
- p − p_A ≤ 5/6: for r ≥ 1/6 the bound p ≤ (31/32)(5/6) suffices; for r < 1/6 the fraction is at most 37/67.
- The slope error is 0.0012996 for b ≤ 4, including b = 0 and 0 < b < h. For b ≥ 4 monotonicity of −F' suffices.
- The conditional variance is at most the free one divided by the probability of the event (≥ 1/q). This gives the ceilings 11907.03 and 11022.49, below 12100.
- [N] The true values in model 0 are much smaller: |e'|/(24s³) ≤ 0.54 and Var ≤ 260.

**Fixed volume [D].**
- There are 2v−2 selected faces. With the four transverse constraints this gives 6v−2 normal coordinates, hence the exponent 3v−1.
- The region near the central triples weighs O(η): r²dr times r², times b⁻²r⁻⁴.
- The probability of flatness is q^{2−2v} per component. I verified the rank 2v−2 of the coboundary modulo 2, 3 and a large prime on five tori.
- q^{6−6v}λ^{1−3v} = q^{12v}, which cancels in e. So the constant after log b really does agree with Wilson's for every fixed s ≥ 3. The choice λ = q⁻⁶ is made for this purpose.

## 2. What it means

**Mechanism.** In the band the SU(2) factor is inert (effective coupling λβ ≈ 2·10⁻⁹). Only a stack of two-dimensional Z₃₂ theories matters. Their correlation area 1/(−log r) grows like e^{cb}/32: from β to 2β it increases 14–16 times [N], against the factor 4 of canonical 3D scaling (a ∝ 1/β). In addition, 31 modes grow together. Model 0 has no phase transition in infinite volume and a positive string tension at every b [D]. So the rule fails even without transitions and with confinement at every b: what is missing is **quantitative** control of the scale.

**Proofs excluded.** Those that use only, jointly:
- reflection positivity and a positive transfer operator in every direction, doubling at fixed β;
- a plaquette action of positive type, linear in b; convexity and analyticity at finite volume;
- |F'| ≤ 6v, e ≤ 24bs³, the variance ceiling on 3×6×6;
- the seeds as **inequalities** (including e(3;2) ≤ 0.0551112, see correction 5);
- fixed-volume asymptotics without threshold or uniformity.

In particular, route (A) of the prompt (Grönwall or variance in b, plus seeds at β) is excluded if it uses only these ingredients.

**Proofs not excluded.** Those that use at least one of the following:
- the explicit SU(2) weight (Bessel ratios, 6j/9j, exact seed values);
- a single plaquette function, the same on all faces;
- a quantitative scaling law, for example a lower bound of type b⁻² on the string tension;
- ultraviolet control that is uniform in the size or has an explicit threshold;
- the single-link conditional law of OSA16 (sign flip, m_j ∈ [0,4]), of which the model keeps only the numerical consequence.

**The concluding sentence of the README** (“excludes a deduction from the properties in §1 alone”) is exact and no broader than what is proved. What is missing is the caveat on the threshold of the asymptotics (correction 1).

**Relative to OSA15 and Prop. 3.** It is a real addition: it closes precisely the routes that the OSA15 review left open (linearity, analyticity, Lipschitz, e ≤ 24βl³). The two results are complementary and neither contains the other. OSA15 keeps the exact Wilson law at each β but not linearity; OSA17 does the opposite. A model that keeps both is Wilson itself.

**Was a simpler example enough?** Yes, in part [D, `indep.py` I]:

| Variant | Δ(4) ≤ | G(8) ≥ | Note |
|---|---:|---:|---|
| q=10, c=7/5, without SU(2) | 0.037025469 | 0.070244 | planes only; \|e'\| ≤ 24s³ immediate |
| q=13, c=3/2, without SU(2) | 0.029427324 | 0.201151 | as above |
| q=13, c=3/2, λ=13⁻⁶, with SU(2) | 0.030572926 | 0.173656 | all the properties of OSA17, asymptotics included |
| connected U(1)³, g=((1+cos θ)/2)¹⁰⁰, c=19/10 | 0.007607955 | 0.198380 | connected group; see below |

- With c ≤ 3/2 one has (2c/3)p < 1, so the 5/6 lemma is not needed. The SU(2) factor serves only for the asymptotics and the unique minimum.
- The U(1)³ variant shows that the finite group is not essential. For it Δ, e and G are [D] on the window (I use monotonicity in b of the coefficients, Ginibre's inequality, cited from memory). The bound on |e'| is only [N] (maximum 0.473 on a grid). The variance is not controlled, and its asymptotics are **not** Wilson's: it has extra zero modes.

## 3. Corrections

Line numbers refer to the English part of `osare-astra-17/README.md`; those of the Italian part are in the Italian version above.

1. **[medium, scope] ll. 144 and 225 (§1, §5), “even the constant after log b agrees”.** Add that the agreement starts only for large λb, λ = 2⁻³⁰. For every b ∈ [6, 10⁵] one has e(8;b) ≥ 108.601 [D], on the plateau 32 log 32. Section 5 says “no uniformity” but not how far away the threshold is. With a moderate ultraviolet threshold, the asymptotics would exclude this model.
2. **[medium, scope] l. 245, “What is not proved”.** Add to the properties not preserved: canonical scaling a ∝ 1/β in the band, and the fact that SU(2) is inert there. Say that the disconnected group is not essential (U(1)³ variant).
3. **[medium, citation] l. 239, “Priority”, Asorey et al.** hep-lat/9305022 concerns the **one-dimensional** clock model as q → ∞ (from the abstract), not a “2D trace”. Correct to “trace of a 1D chain, formally analogous”. The PDF could not be reached: eq. 4 is not verified.
4. **[medium, missing precedent] l. 239: van Enter–Shlosman**, [cond-mat/0306362](https://arxiv.org/abs/cond-mat/0306362), CMP 255 (2005) 21–32. They prove first-order transitions in d ≥ 3 for continuous gauge models with action ((1+L)/2)^p, linear in the inverse temperature, using reflection positivity and the analogy with Potts. They do not treat e or (R_G), but they already show that a linear, positive action with continuous symmetry can change regime abruptly. To be cited.
5. **[minor, strengthening] l. 139. Seeds beyond the window.** The model also satisfies e(3;2) ≤ 0.0551112 of OSA10: e(3;2) ≤ 0.0029339 holds [D]. Worth saying, since it removes the objection “just add the certified seeds up to 2”.
6. **[minor, simplification] ll. 193–208 (§4).** With q = 13, c = 3/2, λ = 13⁻⁶ one avoids the 5/6 lemma and the case split r ≷ 1/6. Slope ratio ≤ 0.933706, variance ≤ 7659.51.
7. **[minor] l. 126, “Rule observed”.** It is true that no seed at 2β enters. But it should be said that the model is solved exactly at 2β as well (y → y²): legitimate for a counterexample, but not a method transferable to Wilson.
8. **[minor, label] l. 245, “[C] The rule for Wilson remains open”.** An open problem is not a conjecture: remove [C].
9. **[minor] l. 235 (§6), check.py.** Declare that it checks only the arithmetic and the recurrence of one plane at y = 22. It does not check the plane counting, positivity or §5. The counting is now in `indep.py` B.
10. **[minor, links] ll. 208 and 212.** `osare-astra-16/README.md#L25` points to an empty line; `osare-astra-15/README.md#L28` points to the remark on b ≥ 1, not to the coordinates.

## 4. Priority and readings

Targeted web search: stacks of two-dimensional planes as a scaling counterexample; nonlinear gauge models with first-order transitions. No match for the same statement. The ingredients (2D trace, Potts, decoupled planes) are elementary or known. **Priority to be verified.**

- **Read:** the abstracts of 2207.08339, 2607.02434, 1803.01950, hep-lat/9305022; the gauge parts of cond-mat/0306362; the cited lines of `YM3_II.tex`, which match the use made of them.
- **Not verified:** Hexagon §9.2, Grover, rStation, the OpenAI record.

`check.py` rerun: identical output.

## 5. In a v3 of the note?

Yes, but briefly: a remark after Prop. 3, half a page, with the q = 13 variant and corrections 1, 2 and 4. Message: “neither the exact law at fixed β (OSA15) nor linearity with soft estimates in β (OSA17) is enough; quantitative information on the scale is needed”. It is not progress towards (R_G) for Wilson.

Reproduction (about 20 s, 1 thread):

```bash
OMP_NUM_THREADS=1 nice .venv/bin/python -B review-osare-astra-17/indep.py
```
