# PAP · Articolo per la revisione umana: gap e unicità per SU(2) 3D su β ∈ [1,50; 1,80]

*English version below: [English version](#english-version)*

Prima stesura: Claude Opus 5.5, 4 dicembre 2026 (`prompts/PAP-articolo-opus.md`). **Revisione: Claude Opus 5.5, 5 dicembre
2026**, su richiesta del coordinatore. Ha integrato tre referee: `review-lemmaV/` (Claude Opus), `review-lemmaV-gpt/` (GPT Sol)
e `review-paper-astra/` (GPT Astra). **Seconda revisione** (stesso giorno): correzioni della verifica finale `review-paper-final/` (GPT Sol) e dati dell'autore. Ho scritto solo in `paper-2026/` (`paper.tex`, `refs.bib`, `README.md`); nessun commit,
nessuna installazione, niente workstation. Calcoli: solo l'estrazione dei dati della cella [1,74; 1,75] e degli intervalli Monte
Carlo dai log esistenti, più gli hash SHA-256.

**Autore:** Alberto Francescato (Independent researcher; contatto nel frontespizio del paper).

**Stato:** bozza rivista tre volte (la terza aggiunge il confinamento sulla banda tramite il Teorema BH di SA, §5). Le revisioni sono solo di modelli (tabella 3 del paper); nessuna revisione umana.

## Riassunto (italiano)

L'articolo (`paper.tex` → `paper.pdf`, 32 pagine, in inglese) enuncia e dimostra, **dato il certificato**, il risultato più
solido del progetto. Riguarda SU(2) Wilson in 3D, per **ogni** β ∈ [1,50; 1,80], con copertura continua in 33 celle chiuse.
Le fasce sono I₁ = [1,50; 1,63], I₂ = (1,63; 1,76], I₃ = (1,76; 1,80]; i valori sono in unità di reticolo, arrotondati per
difetto.
- **(a) Fette quadrate.** Gap uniforme nel volume su ogni fetta M×M con M ≥ 4: m_M > 0,544 su I₁, > 0,227 su I₂, > 0,0765
  su I₃. Sulle prime due fasce il valore viene dal Corollario R, più forte del lemma ordinario (0,3028 e 0,1530).
- **(b) Fette rettangolari.** Gap sulle fette con i due lati in una finestra comune [4·2^k, 16·2^k]: > 0,544, > 0,227, > 0,019.
  Sono comprese tutte le fette con lato minimo ≥ 4 e rapporto ≤ 2.
- **(c) Limite di volume.** Limite unico lungo i tori periodici con **tutti e tre** i lati in una finestra comune
  [8·2^k, 16·2^k], indipendente dalla successione ammessa. L'errore è doppiamente esponenziale nel numero k di raddoppi.
  Non è un'affermazione sull'unicità di tutte le misure di Gibbs.
- **(d) Vuoto.** La ricostruzione di Osterwalder–Schrader del limite, fatta con le osservabili gauge-invarianti, ha vuoto
  unico e gap ≥ μ(β). **La condizione «solo schizzo» è stata tolta:** la prova completa in tempo discreto del referee GPT è
  ora nel §4.3 (Teorema 4.7). L'ho controllata passo per passo e non ho trovato buchi; dettagli più sotto.

## Che cosa cambia rispetto alla prima stesura

- **Priorità.** Nel §18 di Sussman–Alpöge il Teorema BI(a) usa X(l) = 8F(l,l,l) − F(2l,2l,2l), cioè proprio il nostro
  Δ(l). Il Teorema BH dichiara, a un solo β e sotto la «condizione del cubo» X(l₀) ≤ 1/20, conseguenze **più forti** delle
  nostre: unico stato di Gibbs periodico, tutte le scatole, gap su ogni sezione con lati ≥ 2l₀, legge dell'area. Il nostro
  seme Δ(4; β) < 0,050 = 1/20 soddisfa quella condizione con l₀ = 4. Ho trovato il Teorema BH leggendo
  `sa-3d/src/YMM2.txt`; i referee non lo avevano segnalato.
- **Rivendicazione ridimensionata.** Il Lemma V e il Teorema OS sono ora presentati come una prova indipendente ed
  elementare, con costanti esplicite, di enunciati **più deboli** di quelli (non verificati) di SA. Restano nostri il seme
  certificato sulla banda e la riduzione FF.
- **Testo.** Tutti i `\todo{}` sono stati chiusi: sono diventati correzioni oppure limiti dichiarati.

## Elenco delle modifiche (referee → stato)

Sigle: **RLV** = `review-lemmaV/` (Claude Opus); **RLVG** = `review-lemmaV-gpt/` (GPT Sol); **AST** = `review-paper-astra/`
(GPT Astra, punti 1–12).

| # | Modifica richiesta | Referee | Stato |
|---|---|---|---|
| 1 | Forma bilineare per ‖A‖_T (Lemma 4.1 nuovo, con prova); sup su direzioni e fette; convenzione τ = 0 | RLV, RLVG | applicata |
| 2 | Convenzione «cubo di lato ≤ m ⇒ τ ≤ m»; definizione di spessore; riduzione a osservabili gauge-invarianti per media di gauge | RLV, RLVG | applicata |
| 3 | Lemma V: s = t − τ, convergenza assoluta della traccia, scatole intermedie senza avvolgimento | RLVG | applicata |
| 4 | V∞ enunciato con finestre comuni a tutti e tre i lati; controesempi (9,17,17), (15,16,17); misura limite via variazione totale; stati di vuoto delle fette | RLVG, AST 1 | applicata |
| 5 | Cor. R: copertura diadica esatta ((4,16) sì, (7,21) no); ogni quadrato M ≥ 4 è coperto | RLVG, RLV | applicata |
| 6 | Clustering: t = tratto libero fra i supporti; norma piena; solo osservabili gauge-invarianti | RLV, RLVG | applicata |
| 7 | **Prova completa OS** (gluing, norma OS centrata, limite, quoziente, completamento, gap): Teorema 4.7; (d) non più condizionale | RLVG, AST 2 | applicata dopo controllo passo per passo (vedi sotto) |
| 8 | Apertura del §4: stato preciso per enunciato, al posto di «non rivisto» | RLVG, RLV, AST 2 | applicata |
| 9 | Didascalia della tabella 1: valori numerici al posto di «(>1)»; nota sul limite banale 2‖A‖_∞; minimi come intervalli racchiusi, non arrotondati al più vicino | RLVG | applicata |
| 10 | Teorema 6.1 alle giunzioni 1,63 e 1,76: si usa la cella di sinistra (regola del minimo fra le celle che contengono β) | AST 5, RLVG | applicata; fasce rese disgiunte I₁, I₂, I₃ |
| 11 | Abstract: i minoranti rettangolari non sono «più deboli» sulle prime due fasce; sui quadrati si usa il maggiore | AST 7 | applicata, e da qui il miglioramento (a): 0,544 e 0,227 |
| 12 | Titolo con «volume-uniform transfer-matrix gap»; abstract (iii) con tutti e tre i lati nella finestra; errore doppiamente esponenziale in k | AST 1 | applicata |
| 13 | Ipotesi: H1 come elenco di risultati analitici; certificati separati; H2 con le verifiche dei raggi CG e il limite della sostituzione di stringhe; H3 con thread singolo e versione BLAS **non registrata** (dichiarata come ipotesi sull'ambiente); H4 con errore di `math.log` < 10⁻¹⁵ e allargamento 10⁻¹⁵ | AST 3 | applicata; la versione BLAS non è ricostruibile dai log |
| 14 | Lemma M: margini distinti (≥ 0,2035 e ≥ 0,2001); disuguaglianze esatte r₄(β) ≤ r₄(b) e O(β) ≤ Z₄₂₂^sup(β)(1 − q(b))/2 | AST 3 | applicata |
| 15 | Cella lavorata [1,74; 1,75] (Esempio 5.6) con i nove ingressi del sottointervallo peggiore, letti dal log | AST 5 | applicata |
| 16 | Definizione di «cella certificata»; P_q, Z_q[m], N_i, Q, O definiti prima del §5.1; rapporti di Bessel rinominati u_n (prima r_n, in conflitto con gli squilibri r₀…r₄) | AST 10 | applicata |
| 17 | Argomenti espliciti dei due simboli 6j nella formula di inserzione; distinzione fra somma finita a etichette fisse e sviluppo del peso con troncamento e coda | AST 10 | applicata |
| 18 | Identità di purezza e significato di Ẑ, ρ_i, R vicino al primo enunciato | AST 10 | applicata (§1.1, §2.4) |
| 19 | SA: citare il Teorema BI(a) (X = Δ, soglia 1/20), la Def. 19.1, il Teorema BK(1)(b,c); precisare «Gibbs uniqueness» | AST 6 | applicata; aggiunto il Teorema BH (vedi sopra) |
| 20 | Togliere la sintesi «fattore 2,6» | AST 6 | applicata; le soglie sono elencate una per una, con la loro natura |
| 21 | Frase in grassetto: principio generale a Dobrushin–Shlosman / Martinelli–Olivieri, raddoppio quadratico del difetto di gauge a SA | AST 11 | applicata |
| 22 | Shen–Zhu–Zhu: decadimento spaziale e gap di Langevin, distinto dalla matrice di trasferimento | AST 11 | applicata |
| 23 | Citazioni aggiunte: Wilson 1974, Knabe 1988, de Forcrand–von Smekal (trasformata twist → flusso) | AST 11 | applicata; Knabe citato a memoria con il link del referee |
| 24 | A β = 1,50: tre tetti puntuali con provenienza (0,008817 CFF4; 0,007767879 senza BLAS; 0,001531471807 migliorato) | AST 11 | applicata |
| 25 | Monte Carlo con incertezze e chiarezza su quale grandezza si confronta | AST 11 | applicata: intervalli [16 %, 84 %] da `fluxfree-L4/analysis_out.txt`; si confronta il valore della mappa FF, la stessa grandezza maggiorata dal certificato |
| 26 | Che cosa dipende da SU(2) | AST 9 | applicata (§7) |
| 27 | Tabella delle verifiche dei modelli (oggetto, metodo, dati condivisi, limiti) | AST 8 | applicata (tabella 2, §8) |
| 28 | Persona responsabile e contatto scientifico | AST 8 | applicata nella seconda revisione (S19) |
| 29 | Archivio immutabile, manifesto, due comandi con esiti attesi | AST 4 | **parziale**: App. C ora ha il livello 1 (verifica dai dati archiviati, con esiti attesi) e il livello 2 (rigenerazione dai kernel); hash estesi agli output dei referee. Archivio e manifesto vanno creati al momento dell'invio |
| 30 | Ricostruzione indipendente degli ingressi delle 10 celle di [1,50; 1,60] | AST 4 | **non fatta** (fuori dal mio ambito di scrittura); dichiarata come limite nel §7 e nella tabella 2 |
| 31 | Alleggerire la pagina: tabella lunga delle celle in appendice (App. B), indice solo a un livello, TODO risolti | AST 12 | applicata |
| 32 | Hash in un file manifesto copiabile | AST 12 | **respinta per ora**: il compito ammette solo `paper.tex`, `refs.bib` e `README.md`. Gli hash restano nell'App. C; il manifesto va prodotto con l'archivio |
| 33 | Prova del lemma ordinario: con il maggiorante razionale grezzo Δ(8) ≤ 0,0546 > 0,050; la frase «Δ ≤ 0,050 sulle scale iniziali» vale con le orbite dell'App. A | RLV | applicata (nota nella prova) |
| 34 | Etichette di riesame della mappa stretta e del §4 aggiornate | RLV, RLVG | applicata |
| 35 | Tetto 4,87·10⁻⁷ a β = 1,50 con Taylor | RLVG | applicata come nota; il valore principale resta 4,9·10⁻⁷, valido con il metodo del paper |
| 36 | Gap rettangolare a β = 1,50: > 1,014 (il valore a k = 1 è 1,02918…) | RLV, RLVG | applicata (Osservazione 6.2) |
| 37 | Nucleo spettrale del Lemma V formalizzato in Lean (matrici reali finite) | RLV, RLVG | citato nello stato del §4 e nell'App. C |
| 38 | Rivista (JSP, poi CMP) | AST | non riguarda il testo; lasciata al committente |

## Terza revisione: confinamento sulla banda (Teorema BH di Sussman–Alpöge), 5 dicembre 2026

Fonte: `review-sa-bh/README.md` (referee Claude Opus del Teorema BH, sigla **RBH**), in particolare §6 (enunciato), §8 e la
correzione del passo 12. Compito del coordinatore, approvato dal committente.

**Numerazione.** La nuova sezione è il §5, quindi dal vecchio §5 in poi tutto scala di uno. Il certificato del seme ora è il
§6, il teorema principale è il Teorema 7.1 (prima 6.1), i limiti sono il §8 e la dichiarazione IA il §9. Le voci delle
revisioni precedenti, qui sopra, usano la numerazione vecchia.

**Etichetta di stato da aggiornare.** Lo stato di BH è in una sola macro del preambolo:
`\newcommand{\bhstatus}{verified by one referee (Claude, ...); independent second check pending (...)}`. Quando il referee
GPT (`review-sa-bh-gpt/`) avrà concluso, basta cambiare questa riga; il testo usa la macro in tutti i punti pertinenti
(§1.1, §1.2, §5, Teorema 5.2, §8). Le tabelle del paper sono ora: 1 costanti del §4, 2 costanti di BH, 3 verifiche, 4 celle.

| # | Modifica | Fonte | Stato |
|---|---|---|---|
| T1 | Nuova sezione 5 «Area law and uniqueness for all box shapes». Contiene: attribuzione e citazione per sezione di SA §18 (Teoremi BH, BI; Prop. 18.7, 18.16(c); YMM1 IV-18-28/38), con parafrasi e senza ripubblicare il testo; definizioni di e, X, criterio, θ = 12,9 x₀, Λ, condizione del cubo | RBH §1, §6 | applicata |
| T2 | Lemma 5.1: il nostro Δ coincide con il loro X (fattore e^{−β} per plaquette che si cancella, 8·3l³ = 3(2l)³; stesso telescopio); e(4) ≤ Δ(4) ≤ ε₀ ≤ 0,0449 ≤ 0,069, quindi il criterio vale con x₀ = ε₀ | RBH §1 | applicata (dimostrato) |
| T3 | Come è stata verificata la catena di BH: lettura riga per riga, completamenti (Lemma 18.20(a)), **correzione del passo 12** (il cubo 2^k l come seconda scatola: (h) non dipende da YMM1), Prop. 18.22 per funzioni boreliane, 81 costanti ricalcolate; parti non verificate; avvertenza sulla stessa famiglia | RBH §2, §5, §7 | applicata |
| T4 | Teorema 5.2 sulla banda: (a) gap su ogni sezione con lati ≥ 8, > 0,5087 / 0,2295 / 0,1365; (b) ⟨·⟩_∞ = limite dei cubi, unico stato di Gibbs periodico, convergenza per scatole di ogni forma con tasso 5,42 θ^{N/16}; (c) legge dell'area con σ > 0,0896 / 0,0547 / 0,0431, e versione elementare (Prop. 18.7, senza la ricorrenza numerica) con σ > 0,0635 / 0,0286 / 0,0170 | RBH §6 | applicata |
| T5 | Tabella 2 delle costanti per fascia (e punto β = 1,50), **ricalcolata da me** con logaritmi decimali a 50 cifre dai valori esatti θ = 12,9 ε₀: i minoranti finali coincidono con RBH | RBH §6 | applicata |
| T6 | Osservazione di confronto e portata: BH migliora il gap su I₃ e di poco su I₂; su I₁ e per lati 4–7 resta migliore il nostro Teorema 7.1, che non dipende da SA. È legge dell'area sul reticolo a β fisso, nulla sul continuo; unicità solo fra stati periodici | RBH §4, §6 | applicata |
| T7 | Abstract, punto (v), e introduzione (§1.1, §1.2): tolto «non abbiamo controllato le loro prove»; ora la catena di §18 è verificata da un referee, con il secondo controllo in corso | coordinatore | applicata |
| T8 | §8 (limiti), tabella delle verifiche, cartelle e comandi dell'App. C (comando `bh_constants.py`, esito atteso «FAILED: none»), due nuovi hash | coordinatore | applicata |
| T9 | Etichetta di stato «verified by one referee (Claude); independent second check pending» nella macro `\bhstatus` | coordinatore | applicata; da aggiornare dopo `review-sa-bh-gpt/` |

**Piccole discrepanze trovate nel ricalcolo (non cambiano nulla di pubblicato).** In `review-sa-bh/bh_constants.out` alcuni
valori intermedi sono stampati arrotondati nella direzione sbagliata. Per esempio θ ≤ 0,130663, mentre 12,9 × 0,010128943967
= 0,1306633…; e Λ ≥ 2,035131, mentre il valore esatto è 2,0351309…. Nella tabella del §6 di RBH, Λ ≥ 0,91809 su I₂ supera il
valore esatto 0,9180899…. Nel paper ho usato θ arrotondato per eccesso e Λ per difetto. I minoranti finali a quattro
decimali sono invariati.

## Seconda revisione: verifica finale di Sol e dati dell'autore (5 dicembre 2026)

Fonte: `review-paper-final/README.md` (GPT Sol, sigla **RPF**, «Sol, verifica finale»). Verdetto: «correzioni sostanziali
prima della lettura umana»; le conclusioni (a)–(d) del Teorema 6.1 reggono, (d) sotto le stesse ipotesi (H2)–(H5). Dati
dell'autore forniti dal committente tramite il coordinatore.

| # | Modifica | Referee | Stato |
|---|---|---|---|
| S1 | Teorema 4.7, Step 1: riflessione dei link orientati, (θU)(b) = U(θb) con U(b̄) = U(b)⁻¹. I link temporali sono invertiti, quelli spaziali conservati, la fetta 0 fissata punto per punto; plaquette miste invertite (a meno di rotazione ciclica). Blocchi ancorati con K̂_F = K_F/λ₀^{ℓ_F}, distanza OS, gluing esplicito sulla fetta fisica a distanza zero (prima su L², poi compressione con P_G K_F = K_F P_G = K_F) | Sol, verifica finale | applicata |
| S2 | §2.2: il trasferimento grezzo ha lo stesso spettro non nullo di c₀^{\|E_s\|}D^{1/2}W_mD^{1/2}; il fattore si cancella nei rapporti spettrali | Sol, verifica finale | applicata |
| S3 | §5.5: log-convessità per Q_raw = c₀^{3V}Q e O_raw = c₀^{3V}O; definiti D_raw e H = S_spaz + V/t ≥ 0; passo a^{1−θ}b^θ ≤ (1−θ)a + θb sul fattore moltiplicativo; media sui due bit magnetici (Hölder); corde sui logaritmi grezzi | Sol, verifica finale | applicata |
| S4 | Lemma 3.3: tetto grossolano Δ(8) ≤ 0,054610 per il seme 0,050 (non usato nella prova). La prova usa l'Appendice A: 4x+2y+z ≤ 0,044267520 < 0,050 al passo intermedio. Ho ricalcolato entrambi i numeri con frazioni esatte: confermati | Sol, verifica finale | applicata (anche nell'App. A) |
| S5 | Etichette di revisione di 4.7 e 6.1 e tabella delle verifiche (nuove righe per la verifica finale) | Sol, verifica finale | applicata |
| S6 | SA: F_SA = log Z − 3β\|n\|, quindi X = Δ; confronto con BH circoscritto alla portata geometrica e alle conclusioni aggiuntive (BH non dà i nostri minoranti né un enunciato OS esplicito); Def. 19.1 con il difetto direzionale e(l_K) | Sol, verifica finale | applicata |
| S7 | §7: n/β ≳ 1,9 è una stima numerica nel modello a stringa efficace | Sol, verifica finale | applicata |
| S8 | §7: la disuguaglianza di scatola richiede ε₀ sotto una soglia applicabile e darebbe un gap sui quadrati con M ≥ n(β) | Sol, verifica finale | applicata |
| S9 | §7: estensione ad altri gruppi solo sotto le proprietà analitiche (peso a parte reale, trasferimento verificato) | Sol, verifica finale | applicata |
| S10 | Lemma M: «is false» → «numerical evidence indicates failure for SU(2)»; r₄ = (1 − Y₁/Y₀)/(1 + Y₁/Y₀) esplicito | Sol, verifica finale | applicata |
| S11 | u_n ≤ u₁ⁿ dalla disuguaglianza di Turán (rapporti decrescenti); variante termine a termine con β/6 ≤ u₁ asserito sulla banda | Sol, verifica finale | applicata |
| S12 | Il fattore max(u₁¹⁴, max_{E=12} d_s) è un tetto della norma della diagonale elettrica omessa | Sol, verifica finale | applicata |
| S13 | Monte Carlo: «percentili approssimati», propagazione gaussiana indipendente con clipping | Sol, verifica finale | applicata |
| S14 | Tabella delle verifiche: «full exact rebuild» precisato (ricostruzione dai log, 12 punti esterni riusati come registrato) | Sol, verifica finale | applicata |
| S15 | §1.1: «every finite volume» ristretto alle fette di (a) e (b) | Sol, verifica finale | applicata |
| S16 | Oss. 6.2: vincolo τ_i ≤ 16 per il tetto a k = 2; valore a k = 1 racchiuso in [1,029185569625102; 1,029185569625103] | Sol, verifica finale | applicata |
| S17 | Didascalia della tabella 1: confronto esatto B‖A‖_T < 2‖A‖_∞ | Sol, verifica finale | applicata |
| S18 | 6 underfull hbox eliminati (testo a bandiera nelle note di stato, nella didascalia, nell'esempio e nelle appendici); tolta la macro `\todo` non più usata | coordinatore, Sol | applicata: 0 errori, 0 riferimenti indefiniti, 0 overfull, 0 underfull |
| S19 | Autore: Alberto Francescato, «Independent researcher», contatto email (con `\thanks`). §8: l'autore ha diretto il progetto e si assume la responsabilità del testo; dimostrazioni, codice, calcoli e revisioni prodotti con assistenza IA (Claude, GPT, DeepSeek) | committente | applicata; nessun segnaposto rimasto |
| S20 | H1 come elenco identificabile, con rinvii a livello di file o record per raggi CG, sostituzioni di geometria e vettori di prova | Sol, verifica finale | **parziale**: H1 è un elenco esplicito e H2 rinvia a `certify-ff/README.md` (CFF2–CFF4); i rinvii a livello di singolo record non sono fatti |
| S21 | Anticipare Ẑ, ρ_i, R e il costo 8 log(1+R₂) vicino al primo enunciato | Sol, verifica finale (AST 10) | **parziale, invariata**: la purezza è in §1.1, le altre definizioni restano in §2.4 e §5.1 |

## Controllo della prova OS (punto 7 e S1)

Ho verificato ogni passo della prova di RLVG prima di togliere la condizione su (d):
- **Riflessione.** I pesi di Wilson sono invarianti per riflessione (tr U⁻¹ = tr U in SU(2); Haar è invariante per
  inversione), quindi il nucleo riflesso è l'aggiunto: K_{ΘF} = K_F*.
- **Gluing a r = 0.** Le variabili della fetta 0 si integrano una volta sola e le due metà W^{1/2} si ricompongono.
- **Fetta finita.** Vale q_r = ⟨v_G, Q^r v_F⟩. Siccome Q ≥ 0, QP = P e Q ≤ e^{−m(S)} su (1 − P), segue la stima centrata.
  Inoltre ⟨Ω, v_F⟩ = conj⟨F⟩.
- **Limite.** Tutte le quantità sono attese di osservabili locali limitate, quindi si passa al limite con V∞(iii) e il
  gap uniforme da (a).
- **Ricostruzione.** Buona definizione e contrattività di [F] ↦ [τ₁F] seguono da q₂ ≤ q₀ (la stima centrata con r = 2).
  Simmetria da Θτ₁ = τ₋₁Θ e dall'invarianza per traslazioni; positività da q₁ ≥ |⟨F⟩|².
- **Gap.** I vettori centrati sono densi in Ω^⊥ (proiezione di un insieme denso), e la forma si estende per continuità;
  unicità del vuoto dal confronto ‖ψ⊥‖² ≤ e^{−μ}‖ψ⊥‖².

Portata, dichiarata nel testo (corretta dopo RPF): la prova lavora nell'algebra delle osservabili gauge-invarianti (lo
spazio ricostruito è quello fisico, e così si evita il caso delicato a r = 0 segnalato da RLVG) e sul limite lungo le finestre
comuni di (c). Applicata a Wilson, (d) eredita le ipotesi (H2)–(H5) del certificato tramite il gap uniforme di (a).

**Stato:** dimostrato (come funzione delle ipotesi del teorema); scritto da GPT Sol, controllato da Claude Opus e confermato nella verifica finale di Sol, con riflessione e gluing resi espliciti (S1). Nessun controllo umano.

## Affermazioni e fonti nel progetto

| Affermazione nell'articolo | Etichetta | Fonte | Revisione |
|---|---|---|---|
| Identità twist–traccia (Teor. 2.1) | dimostrato | `paper-ff/` Teor. 1 | modelli: `review-day2/`, `review-twist/` |
| Lemma ordinario, mappa stretta, soglie (Lemmi 3.1–3.3, App. A) | dimostrato | `paper-ff/` Lemma 2, `lemma-u1/` | R2/R3; RLV, RLVG (aritmetica) |
| Lemmi 4.1–4.3, Cor. 4.4 (V∞), Cor. 4.5 (R) | dimostrato (dato un seme) | `complete-theory/` §§C.1–C.4 | RLV (Claude Opus), RLVG (GPT Sol) |
| Prop. 4.6 (clustering), Teor. 4.7 (OS) | dimostrato | prova in `review-lemmaV-gpt/` | RLVG + controllo di Claude Opus in questa revisione |
| Costanti della tabella 1 | dimostrato dato il certificato | `complete-theory/lemma_v.py`, `review-lemmaV/rlv_check.py`, `review-lemmaV-gpt/recompute.py` | tre ricalcoli concordi |
| Lemma dei blocchi, Teorema FF | dimostrato | `paper-ff/` Lemma 3, Teor. 4 | Sonnet, GPT |
| Formula di inserzione | dimostrato | `insertion-proof/` | GPT |
| Lemma M su 2×2×4 | certificato con ipotesi | `lemma-M/` | GPT |
| Interpolazione nelle celle | dimostrato | `band-grid/`, `band-grid-2/` | `review-band-grid-2/` |
| 33 celle (App. B), cella lavorata | certificato con ipotesi | `band-grid*/cells-final.log` | [1,60; 1,80] DeepSeek + GPT; [1,50; 1,60] solo statica + replay della mappa |
| Teorema 6.1 | dimostrato dato il certificato | assemblaggio nel §6 | RLV, RLVG; lettura editoriale AST |
| Priorità SA (BI, BH, BK, Def. 19.1, Prop. 18.2) | — | `sa-3d/src/YMM2.txt`, `sa-3d/src/s19.txt` | letto |
| Teorema 5.2 (legge dell'area, ogni sezione, ogni scatola) | dimostrato dato il certificato, dato SA §18 | `review-sa-bh/` | un referee (Claude); secondo controllo GPT in corso |
| Monte Carlo | numerico | `fluxfree-L4/analysis_out.txt` | — |

## Punti da verificare prima di mandarlo a un umano

1. Autore, affiliazione («Independent researcher») e contatto ora nel frontespizio e nel §8: controllare che siano come desiderato.
2. Un controllo di una terza famiglia (DeepSeek) o di un umano del Teorema 4.7 (OS): finora è stato scritto e confermato da
   GPT Sol e controllato da Claude Opus.
3. La ricostruzione indipendente degli ingressi delle 10 celle di [1,50; 1,60].
4. Le ipotesi H2–H5: kernel non reimplementati sulla banda; versione BLAS non registrata.
5. Le conversioni di normalizzazione per Park e Romanov: sono dichiarate come «non controllate», ma conviene controllarle.
6. Il confronto con il Teorema BH di SA: se è corretto, rende più debole la nostra rivendicazione (3). Un lettore umano
   dovrebbe decidere quanto spazio dare al Lemma V.
7. L'archivio immutabile con manifesto (App. C).
8. La fragilità: margine 4,79·10⁻⁵ sotto 0,031 sulla cella [1,74; 1,75]; margine 1,27·10⁻⁴ sotto δ_s su [1,59; 1,60].
9. L'esito del referee GPT del Teorema BH (`review-sa-bh-gpt/`): poi aggiornare la macro `\bhstatus`. Il testo di SA e il primo referee sono della stessa famiglia (Claude).

## Dove riprendere

- Far controllare il Teorema 4.7 da un terzo modello (DeepSeek) o da un umano.
- Ricostruire gli ingressi di [1,50; 1,60] adattando `review-band-grid-2-full/rebuild_all.py`.
- Preparare l'archivio di invio: sorgenti, log, ancore Rayleigh, versioni delle librerie, manifesto SHA-256.
- Rileggere l'intero articolo con un modello diverso da Claude e da GPT Sol.

## File

`paper.tex`, `refs.bib` (44 voci: 29 di `biblio-2026/` più 15 aggiunte), `paper.pdf` (32 pagine), file ausiliari di
LaTeX. Compilazione: `pdflatex paper && bibtex paper && pdflatex paper && pdflatex paper`. Nessun errore, nessun
riferimento indefinito, nessun overfull né underfull box, nessun `\todo` rimasto.

---

## English version

First draft: Claude Opus 5.5, 4 December 2026 (`prompts/PAP-articolo-opus.md`). **Revision: Claude Opus 5.5, 5 December
2026**, at the coordinator's request. It integrates three referee reports: `review-lemmaV/` (Claude Opus),
`review-lemmaV-gpt/` (GPT Sol) and `review-paper-astra/` (GPT Astra). **Second revision** (same day): corrections from the final check `review-paper-final/` (GPT Sol) and author details. I wrote only in `paper-2026/` (`paper.tex`,
`refs.bib`, `README.md`); no commit, no installation, no workstation. Computations: only the extraction of the data of the cell
[1.74, 1.75] and of the Monte Carlo ranges from existing logs, plus SHA-256 hashes.

**Author:** Alberto Francescato (Independent researcher; contact on the paper's title page).

**Status:** thrice-revised draft (the third adds confinement on the band via SA's Theorem BH, §5). Reviews are by models only (Table 3 of the paper); no human review.

## Summary (English)

The paper (`paper.tex` → `paper.pdf`, 32 pages, in English) states and proves, **given the certificate**, the project's most
solid result. It concerns 3D SU(2) Wilson, for **every** β ∈ [1.50, 1.80], with continuous coverage by 33 closed cells. The
ranges are I₁ = [1.50, 1.63], I₂ = (1.63, 1.76], I₃ = (1.76, 1.80]; values are in lattice units, rounded down.
- **(a) Square slices.** Volume-uniform gap on every M×M slice with M ≥ 4: m_M > 0.544 on I₁, > 0.227 on I₂, > 0.0765 on
  I₃. On the first two ranges the value comes from Corollary R, which is stronger than the ordinary lemma (0.3028 and
  0.1530).
- **(b) Rectangular slices.** Gap on slices whose two sides lie in a common window [4·2^k, 16·2^k]: > 0.544, > 0.227,
  > 0.019. This includes all slices with shorter side ≥ 4 and aspect ratio ≤ 2.
- **(c) Volume limit.** Unique limit along periodic tori with **all three** sides in a common window [8·2^k, 16·2^k],
  independent of the admissible sequence. The error is doubly exponential in the number k of doublings. This is not a
  statement about uniqueness of all Gibbs measures.
- **(d) Vacuum.** The Osterwalder–Schrader reconstruction of the limit, built from gauge-invariant observables, has a unique
  vacuum and gap ≥ μ(β). **The "sketch only" condition has been removed:** the GPT referee's complete discrete-time proof is
  now in §4.3 (Theorem 4.7). I checked it step by step and found no gap; details below.

## What changes from the first draft

- **Priority.** In §18 of Sussman–Alpöge, Theorem BI(a) uses X(l) = 8F(l,l,l) − F(2l,2l,2l), which is exactly our Δ(l).
  Theorem BH asserts, at a single β and under the "cube condition" X(l₀) ≤ 1/20, consequences **stronger** than ours: a unique
  periodic Gibbs state, all boxes, a gap on every section with sides ≥ 2l₀, and an area law. Our seed Δ(4; β) < 0.050 = 1/20
  meets that condition with l₀ = 4. I found Theorem BH by reading `sa-3d/src/YMM2.txt`; the referees had not flagged it.
- **Narrower claim.** Lemma V and the OS theorem are now presented as an independent, elementary proof, with explicit
  constants, of statements **weaker** than SA's (unverified) ones. The certified seed on the band and the FF reduction remain
  ours.
- **Text.** All `\todo{}` items have been closed: each became a correction or a stated limitation.

## List of changes (referee → status)

Abbreviations: **RLV** = `review-lemmaV/` (Claude Opus); **RLVG** = `review-lemmaV-gpt/` (GPT Sol); **AST** =
`review-paper-astra/` (GPT Astra, items 1–12).

| # | Requested change | Referee | Status |
|---|---|---|---|
| 1 | Bilinear form for ‖A‖_T (new Lemma 4.1, with proof); sup over directions and slices; τ = 0 convention | RLV, RLVG | applied |
| 2 | Convention "cube of side ≤ m ⇒ τ ≤ m"; definition of thickness; reduction to gauge-invariant observables by gauge averaging | RLV, RLVG | applied |
| 3 | Lemma V: s = t − τ, absolute convergence of the trace, intermediate boxes without wrapping | RLVG | applied |
| 4 | V∞ stated with windows common to all three sides; counterexamples (9,17,17), (15,16,17); limit measure via total variation; slice-vacuum states | RLVG, AST 1 | applied |
| 5 | Cor. R: exact dyadic coverage ((4,16) yes, (7,21) no); every square M ≥ 4 is covered | RLVG, RLV | applied |
| 6 | Clustering: t = free segment between the supports; full norm; gauge-invariant observables only | RLV, RLVG | applied |
| 7 | **Complete OS proof** (gluing, centred OS norm, limit, quotient, completion, gap): Theorem 4.7; (d) no longer conditional | RLVG, AST 2 | applied after a step-by-step check (see below) |
| 8 | Opening of §4: precise status per statement instead of "not reviewed" | RLVG, RLV, AST 2 | applied |
| 9 | Caption of Table 1: numerical values instead of "(>1)"; note on the trivial bound 2‖A‖_∞; minima given as enclosures, not rounded to nearest | RLVG | applied |
| 10 | Theorem 6.1 at the junctions 1.63 and 1.76: use the left cell (minimum rule over the cells containing β) | AST 5, RLVG | applied; ranges made disjoint I₁, I₂, I₃ |
| 11 | Abstract: the rectangular bounds are not "weaker" on the first two ranges; squares use the larger one | AST 7 | applied, which gives the improvement in (a): 0.544 and 0.227 |
| 12 | Title with "volume-uniform transfer-matrix gap"; abstract (iii) with all three sides in the window; error doubly exponential in k | AST 1 | applied |
| 13 | Hypotheses: H1 as a list of analytic results; certified inputs separate; H2 with the CG-radius checks and the limits of the string substitution; H3 with single-thread runs and the BLAS version **not recorded** (stated as an assumption on the environment); H4 with `math.log` error < 10⁻¹⁵ and widening 10⁻¹⁵ | AST 3 | applied; the BLAS version cannot be recovered from the logs |
| 14 | Lemma M: separate margins (≥ 0.2035 and ≥ 0.2001); exact inequalities r₄(β) ≤ r₄(b) and O(β) ≤ Z₄₂₂^sup(β)(1 − q(b))/2 | AST 3 | applied |
| 15 | Worked cell [1.74, 1.75] (Example 5.6) with the nine inputs of the worst subinterval, read from the log | AST 5 | applied |
| 16 | Definition of "certified cell"; P_q, Z_q[m], N_i, Q, O defined before §5.1; Bessel ratios renamed u_n (formerly r_n, clashing with the imbalances r₀…r₄) | AST 10 | applied |
| 17 | Explicit arguments of the two 6j symbols in the insertion formula; distinction between the finite sum at fixed labels and the weight expansion with truncation and tail | AST 10 | applied |
| 18 | Purity identity and meaning of Ẑ, ρ_i, R near the first statement | AST 10 | applied (§1.1, §2.4) |
| 19 | SA: cite Theorem BI(a) (X = Δ, threshold 1/20), Def. 19.1, Theorem BK(1)(b,c); clarify "Gibbs uniqueness" | AST 6 | applied; Theorem BH added (see above) |
| 20 | Drop the "factor 2.6" summary | AST 6 | applied; thresholds are listed one by one, with their nature |
| 21 | Bold sentence: general principle credited to Dobrushin–Shlosman / Martinelli–Olivieri, quadratic doubling of the gauge defect to SA | AST 11 | applied |
| 22 | Shen–Zhu–Zhu: spatial decay and Langevin gap, distinct from the transfer matrix | AST 11 | applied |
| 23 | Citations added: Wilson 1974, Knabe 1988, de Forcrand–von Smekal (twist → flux transform) | AST 11 | applied; Knabe cited from memory with the referee's link |
| 24 | At β = 1.50: three pointwise ceilings with provenance (0.008817 CFF4; 0.007767879 BLAS-free; 0.001531471807 improved) | AST 11 | applied |
| 25 | Monte Carlo with uncertainties and clarity on which quantity is compared | AST 11 | applied: [16 %, 84 %] ranges from `fluxfree-L4/analysis_out.txt`; the comparison is with the value of the FF map, the same quantity the certificate bounds |
| 26 | What depends on SU(2) | AST 9 | applied (§7) |
| 27 | Table of model verifications (object, method, shared inputs, limits) | AST 8 | applied (Table 2, §8) |
| 28 | Responsible person and scientific contact | AST 8 | applied in the second revision (S19) |
| 29 | Immutable archive, manifest, two commands with expected outcomes | AST 4 | **partial**: App. C now has level 1 (verification from archived data, with expected outcomes) and level 2 (regeneration from the kernels); hashes extended to the referee outputs. The archive and manifest must be created at submission |
| 30 | Independent rebuild of the inputs of the 10 cells of [1.50, 1.60] | AST 4 | **not done** (outside my writing scope); stated as a limitation in §7 and in Table 2 |
| 31 | Lighten the page: long cell table moved to the appendix (App. B), one-level table of contents, TODOs resolved | AST 12 | applied |
| 32 | Hashes in a copyable manifest file | AST 12 | **rejected for now**: the task allows only `paper.tex`, `refs.bib` and `README.md`. The hashes stay in App. C; the manifest should be produced with the archive |
| 33 | Ordinary-lemma proof: with the crude rational majorant Δ(8) ≤ 0.0546 > 0.050; the sentence "Δ ≤ 0.050 on the earlier scales" holds with the orbits of App. A | RLV | applied (note in the proof) |
| 34 | Review labels for the tight map and §4 updated | RLV, RLVG | applied |
| 35 | Ceiling 4.87·10⁻⁷ at β = 1.50 with Taylor | RLVG | applied as a note; the main value stays 4.9·10⁻⁷, which is valid with the paper's method |
| 36 | Rectangular gap at β = 1.50: > 1.014 (the k = 1 value is 1.02918…) | RLV, RLVG | applied (Remark 6.2) |
| 37 | Spectral core of Lemma V formalized in Lean (finite real matrices) | RLV, RLVG | cited in the status of §4 and in App. C |
| 38 | Journal (JSP, then CMP) | AST | not about the text; left to the commissioner |

## Third revision: confinement on the band (Theorem BH of Sussman–Alpöge), 5 December 2026

Source: `review-sa-bh/README.md` (Claude Opus referee of Theorem BH, abbreviated **RBH**), in particular §6 (statement), §8
and the step-12 correction. Coordinator's task, approved by the commissioner.

**Numbering.** The new section is §5, so everything from the old §5 on shifts by one. The seed certificate is now §6, the
main theorem is Theorem 7.1 (formerly 6.1), the limitations are §8 and the AI statement is §9. The items of the earlier
revisions above use the old numbering.

**Status label to update.** The status of BH is in a single preamble macro:
`\newcommand{\bhstatus}{verified by one referee (Claude, ...); independent second check pending (...)}`. When the GPT referee
(`review-sa-bh-gpt/`) has concluded, changing this line is enough; the text uses the macro in every relevant place (§1.1,
§1.2, §5, Theorem 5.2, §8). The paper's tables are now: 1 constants of §4, 2 BH constants, 3 verifications, 4 cells.

| # | Change | Source | Status |
|---|---|---|---|
| T1 | New Section 5 "Area law and uniqueness for all box shapes". It contains: attribution and section-level citation of SA §18 (Theorems BH, BI; Props. 18.7, 18.16(c); YMM1 IV-18-28/38), paraphrased without republishing the text; definitions of e, X, the criterion, θ = 12.9 x₀, Λ and the cube condition | RBH §1, §6 | applied |
| T2 | Lemma 5.1: our Δ coincides with their X (the factor e^{−β} per plaquette cancels, 8·3l³ = 3(2l)³; same telescope); e(4) ≤ Δ(4) ≤ ε₀ ≤ 0.0449 ≤ 0.069, so the criterion holds with x₀ = ε₀ | RBH §1 | applied (proved) |
| T3 | How the BH chain was checked: line-by-line reading, completions (Lemma 18.20(a)), **step-12 correction** (cube 2^k l as second box: (h) does not depend on YMM1), Prop. 18.22 for Borel functions, 81 constants recomputed; unverified parts; same-family caution | RBH §2, §5, §7 | applied |
| T4 | Theorem 5.2 on the band: (a) gap on every section with sides ≥ 8, > 0.5087 / 0.2295 / 0.1365; (b) ⟨·⟩_∞ = limit of the cubes, unique periodic Gibbs state, convergence for boxes of every shape with rate 5.42 θ^{N/16}; (c) area law with σ > 0.0896 / 0.0547 / 0.0431, and elementary version (Prop. 18.7, without the numerical recursion) with σ > 0.0635 / 0.0286 / 0.0170 | RBH §6 | applied |
| T5 | Table 2 of per-range constants (and the point β = 1.50), **recomputed by me** with 50-digit decimal logarithms from the exact values θ = 12.9 ε₀: the final lower bounds agree with RBH | RBH §6 | applied |
| T6 | Comparison and scope remark: BH improves the gap on I₃ and slightly on I₂; on I₁ and for sides 4–7 our Theorem 7.1, which does not depend on SA, stays better. It is an area law on the lattice at fixed β, nothing on the continuum; uniqueness only among periodic states | RBH §4, §6 | applied |
| T7 | Abstract, item (v), and introduction (§1.1, §1.2): removed "we have not checked their proofs"; the §18 chain is now checked by one referee, with the second check in progress | coordinator | applied |
| T8 | §8 (limitations), verification table, folders and commands of App. C (command `bh_constants.py`, expected outcome "FAILED: none"), two new hashes | coordinator | applied |
| T9 | Status label "verified by one referee (Claude); independent second check pending" in the macro `\bhstatus` | coordinator | applied; to be updated after `review-sa-bh-gpt/` |

**Small discrepancies found in the recomputation (nothing published changes).** In `review-sa-bh/bh_constants.out` some
intermediate values are printed rounded in the wrong direction. For example θ ≤ 0.130663, whereas 12.9 × 0.010128943967 =
0.1306633…; and Λ ≥ 2.035131, whereas the exact value is 2.0351309…. In the table of RBH §6, Λ ≥ 0.91809 on I₂ exceeds the
exact value 0.9180899…. In the paper I used θ rounded up and Λ rounded down. The final four-decimal lower bounds are
unchanged.

## Second revision: Sol's final check and author details (5 December 2026)

Source: `review-paper-final/README.md` (GPT Sol, abbreviated **RPF**, "Sol, final check"). Verdict: "substantial
corrections before human review"; conclusions (a)–(d) of Theorem 6.1 hold, (d) under the same hypotheses (H2)–(H5). Author
details provided by the commissioner via the coordinator.

| # | Change | Referee | Status |
|---|---|---|---|
| S1 | Theorem 4.7, Step 1: reflection on oriented links, (θU)(b) = U(θb) with U(b̄) = U(b)⁻¹. Temporal links are reversed, spatial ones preserved, slice 0 fixed pointwise; mixed plaquettes reversed (up to cyclic rotation). Anchored blocks with K̂_F = K_F/λ₀^{ℓ_F}, OS distance, explicit gluing on the physical slice at distance zero (first on L², then compression with P_G K_F = K_F P_G = K_F) | Sol, final check | applied |
| S2 | §2.2: the raw transfer matrix has the same nonzero spectrum as c₀^{\|E_s\|}D^{1/2}W_mD^{1/2}; the factor cancels in spectral ratios | Sol, final check | applied |
| S3 | §5.5: log-convexity for Q_raw = c₀^{3V}Q and O_raw = c₀^{3V}O; D_raw and H = S_spat + V/t ≥ 0 defined; step a^{1−θ}b^θ ≤ (1−θ)a + θb on the multiplication factor; average over the two magnetic bits (Hölder); chords on raw logarithms | Sol, final check | applied |
| S4 | Lemma 3.3: coarse ceiling Δ(8) ≤ 0.054610 for the seed 0.050 (not used in the proof). The proof uses Appendix A: 4x+2y+z ≤ 0.044267520 < 0.050 at the intermediate step. I recomputed both numbers with exact fractions: confirmed | Sol, final check | applied (also in App. A) |
| S5 | Review labels of 4.7 and 6.1 and the verification table (new rows for the final check) | Sol, final check | applied |
| S6 | SA: F_SA = log Z − 3β\|n\|, hence X = Δ; comparison with BH restricted to geometric scope and additional conclusions (BH gives neither our lower bounds nor an explicit OS statement); Def. 19.1 with the directional defect e(l_K) | Sol, final check | applied |
| S7 | §7: n/β ≳ 1.9 is a numerical estimate within the effective-string model | Sol, final check | applied |
| S8 | §7: the box inequality needs ε₀ below an applicable threshold and would give a gap on squares with M ≥ n(β) | Sol, final check | applied |
| S9 | §7: extension to other groups only under the analytic properties (real-part weight, verified transfer matrix) | Sol, final check | applied |
| S10 | Lemma M: "is false" → "numerical evidence indicates failure for SU(2)"; r₄ = (1 − Y₁/Y₀)/(1 + Y₁/Y₀) made explicit | Sol, final check | applied |
| S11 | u_n ≤ u₁ⁿ from the Turán inequality (decreasing ratios); termwise variant with β/6 ≤ u₁ asserted on the band | Sol, final check | applied |
| S12 | The factor max(u₁¹⁴, max_{E=12} d_s) bounds the norm of the omitted electric diagonal | Sol, final check | applied |
| S13 | Monte Carlo: "approximate percentiles", independent Gaussian propagation with clipping | Sol, final check | applied |
| S14 | Verification table: "full exact rebuild" qualified (rebuild from logs, 12 exterior points reused as recorded) | Sol, final check | applied |
| S15 | §1.1: "every finite volume" restricted to the slices of (a) and (b) | Sol, final check | applied |
| S16 | Rem. 6.2: support constraint τ_i ≤ 16 for the k = 2 ceiling; k = 1 value enclosed in [1.029185569625102, 1.029185569625103] | Sol, final check | applied |
| S17 | Caption of Table 1: exact comparison B‖A‖_T < 2‖A‖_∞ | Sol, final check | applied |
| S18 | 6 underfull hboxes removed (ragged right in the status notes, caption, example and appendices); unused `\todo` macro removed | coordinator, Sol | applied: 0 errors, 0 undefined references, 0 overfull, 0 underfull |
| S19 | Author: Alberto Francescato, "Independent researcher", e-mail contact (via `\thanks`). §8: the author directed the project and takes responsibility for the text; proofs, code, computations and reviews produced with AI assistance (Claude, GPT, DeepSeek) | commissioner | applied; no placeholder left |
| S20 | H1 as an identifiable list, with file- or record-level references for CG radii, geometry substitutions and trial vectors | Sol, final check | **partial**: H1 is an explicit list and H2 points to `certify-ff/README.md` (CFF2–CFF4); record-level references are not given |
| S21 | Move Ẑ, ρ_i, R and the cost 8 log(1+R₂) close to the first statement | Sol, final check (AST 10) | **partial, unchanged**: purity is in §1.1, the other definitions stay in §2.4 and §5.1 |

## Check of the OS proof (item 7 and S1)

I verified every step of RLVG's proof before removing the condition on (d):
- **Reflection.** The Wilson weights are reflection invariant (tr U⁻¹ = tr U in SU(2); Haar measure is inversion
  invariant), so the reflected kernel is the adjoint: K_{ΘF} = K_F*.
- **Gluing at r = 0.** The slice-0 variables are integrated once, and the two halves W^{1/2} recombine.
- **Finite slice.** q_r = ⟨v_G, Q^r v_F⟩. Since Q ≥ 0, QP = P and Q ≤ e^{−m(S)} on (1 − P), the centred bound follows.
  Moreover ⟨Ω, v_F⟩ = conj⟨F⟩.
- **Limit.** All quantities are expectations of bounded local observables, so the limit follows from V∞(iii) and the uniform
  gap from (a).
- **Reconstruction.** Well-definedness and contractivity of [F] ↦ [τ₁F] follow from q₂ ≤ q₀ (the centred bound with r = 2).
  Symmetry follows from Θτ₁ = τ₋₁Θ and translation invariance; positivity from q₁ ≥ |⟨F⟩|².
- **Gap.** The centred vectors are dense in Ω^⊥ (projection of a dense set), and the form extends by continuity; uniqueness
  of the vacuum follows from comparing ‖ψ⊥‖² ≤ e^{−μ}‖ψ⊥‖².

Scope, stated in the text (corrected after RPF): the proof works in the algebra of gauge-invariant observables (so the
reconstructed space is the physical one, which also avoids the delicate r = 0 case flagged by RLVG) and on the limit along the
common windows of (c). Applied to Wilson theory, (d) inherits the certificate hypotheses (H2)–(H5) through the uniform gap of
(a).

**Status:** proved (as a function of the theorem's hypotheses); written by GPT Sol, checked by Claude Opus and confirmed in Sol's final check, with reflection and gluing made explicit (S1). No human check.

## Claims and their sources in the project

| Claim in the paper | Label | Source | Review |
|---|---|---|---|
| Twist–trace identity (Thm 2.1) | proved | `paper-ff/` Thm 1 | models: `review-day2/`, `review-twist/` |
| Ordinary lemma, tight map, thresholds (Lemmas 3.1–3.3, App. A) | proved | `paper-ff/` Lemma 2, `lemma-u1/` | R2/R3; RLV, RLVG (arithmetic) |
| Lemmas 4.1–4.3, Cor. 4.4 (V∞), Cor. 4.5 (R) | proved (given a seed) | `complete-theory/` §§C.1–C.4 | RLV (Claude Opus), RLVG (GPT Sol) |
| Prop. 4.6 (clustering), Thm 4.7 (OS) | proved | proof in `review-lemmaV-gpt/` | RLVG + Claude Opus check in this revision |
| Constants of Table 1 | proved given the certificate | `complete-theory/lemma_v.py`, `review-lemmaV/rlv_check.py`, `review-lemmaV-gpt/recompute.py` | three agreeing recomputations |
| Block lemma, FF theorem | proved | `paper-ff/` Lemma 3, Thm 4 | Sonnet, GPT |
| Insertion formula | proved | `insertion-proof/` | GPT |
| Lemma M on 2×2×4 | certified with hypotheses | `lemma-M/` | GPT |
| Cell interpolation | proved | `band-grid/`, `band-grid-2/` | `review-band-grid-2/` |
| 33 cells (App. B), worked cell | certified with hypotheses | `band-grid*/cells-final.log` | [1.60, 1.80] DeepSeek + GPT; [1.50, 1.60] static review + map replay only |
| Theorem 6.1 | proved given the certificate | assembly in §6 | RLV, RLVG; editorial reading AST |
| SA priority (BI, BH, BK, Def. 19.1, Prop. 18.2) | — | `sa-3d/src/YMM2.txt`, `sa-3d/src/s19.txt` | read |
| Theorem 5.2 (area law, every section, every box) | proved given the certificate, given SA §18 | `review-sa-bh/` | one referee (Claude); second GPT check in progress |
| Monte Carlo | numerical | `fluxfree-L4/analysis_out.txt` | — |

## Points to check before sending it to a human

1. Author, affiliation ("Independent researcher") and contact are now on the title page and in §8: check that they are as intended.
2. A check by a third model family (DeepSeek) or by a human of Theorem 4.7 (OS): so far it was written and confirmed by GPT
   Sol and checked by Claude Opus.
3. The independent rebuild of the inputs of the 10 cells of [1.50, 1.60].
4. Hypotheses H2–H5: kernels not re-implemented on the band; BLAS version not recorded.
5. The normalization conversions for Park and Romanov: they are stated as "not checked", but it is worth checking them.
6. The comparison with SA's Theorem BH: if it is correct, it weakens our claim (3). A human reader should decide how much space
   Lemma V deserves.
7. The immutable archive with manifest (App. C).
8. Fragility: margin 4.79·10⁻⁵ below 0.031 on the cell [1.74, 1.75]; margin 1.27·10⁻⁴ below δ_s on [1.59, 1.60].
9. The outcome of the GPT referee of Theorem BH (`review-sa-bh-gpt/`): then update the macro `\bhstatus`. The SA text and the first referee are from the same family (Claude).

## Where to resume

- Have Theorem 4.7 checked by a third model (DeepSeek) or by a human.
- Rebuild the inputs of [1.50, 1.60] by adapting `review-band-grid-2-full/rebuild_all.py`.
- Prepare the submission archive: sources, logs, Rayleigh anchors, library versions, SHA-256 manifest.
- Reread the whole paper with a model other than Claude and GPT Sol.

## Files

`paper.tex`, `refs.bib` (44 entries: 29 from `biblio-2026/` plus 15 added), `paper.pdf` (32 pages), LaTeX auxiliary
files. Build: `pdflatex paper && bibtex paper && pdflatex paper && pdflatex paper`. No errors, no undefined references, no
overfull or underfull boxes, no `\todo` left.

## Quarta revisione (5 dic, coordinatore) / Fourth revision (5 Dec, coordinator)
Correzioni di formulazione del referee GPT Astra (`review-thm47-astra/`), applicate dal coordinatore: (A1) definizione della
riflessione sui link orientati (link temporali invertiti, spaziali conservati); (A2) nel gluing, «ogni blocco commuta con P_G»
invece di «ogni blocco coincide con la propria compressione». Ricompilato senza errori.
Wording corrections from the GPT Astra referee (`review-thm47-astra/`), applied by the coordinator: (A1) definition of the reflection
on oriented links (temporal links inverted, spatial ones preserved); (A2) in the gluing, "each block commutes with P_G" instead of
"each block equals its own compression". Recompiled without errors.

## Da fare prima dell'invio / To do before submission
- [x] Appendice C: il «Livello 1» ora dice «pochi minuti in tutto; il passo più lungo, `rebuild_all.py`, circa 98 s» (7 dic).
- [x] Controllato (7 dic) con un confronto parola per parola (sequenze ≥ 12 parole) fra `paper.tex`, `review-sa-bh/`,
      `review-sa-bh-gpt/`, `complete-theory/`, `sa-3d/summary.md` e `sa-3d/src/`: la sequenza comune più lunga è di 23 parole
      (un'ipotesi con formula, «cube of n/2 layers and every periodic box…»); il resto sono frammenti di formule o tabelle
      numeriche. Nessuna citazione eccessiva.
- [x] File della workstation recuperati e manifesto rigenerato (7 dic, 1262 file, `sha256sum -c` OK; commit 0f4a447).
- [x] Ricostruzione indipendente delle 10 celle di [1,50; 1,60]: **Livello 1** (7 dic, `recon-150-160/`, 10/10 celle OK,
      FF uguale a ≤ 1e-12, rieseguito dal coordinatore) e **Livello 2** (workstation, 7 dic 18:22: kernel rigenerati → punti, supporto CFB
      1,65 e celle **byte-identici** agli archiviati; ricostruzione razionale 10/10 OK; `recon-150-160/out/SUMMARY_level2.txt (private repository)`; il «level1 exit=1» lì dentro è il Livello 1 lanciato sulla workstation senza un log archiviato, già fatto con successo in locale). (Versione BLAS della workstation registrata il 7 dic in
      `archive-2026/ENVIRONMENT.md`: scipy-openblas 0.3.34.237.2.)
- [x] Teorema BH: secondo referee (GPT Sol, `review-sa-bh-gpt/`) concorde; `\bhstatus` aggiornato (5 dic).
- [x] Teorema 4.7: terzo controllo (GPT Astra) concorde, correzioni applicate (5 dic).
(English: Appendix C timing; check quotations of Sussman–Alpöge; retrieve workstation-only files and regenerate the manifest; independent
reconstruction of the [1.50; 1.60] cells; workstation BLAS version. Done: second BH referee, third check of Theorem 4.7.)
