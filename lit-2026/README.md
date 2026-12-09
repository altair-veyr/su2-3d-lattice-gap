# LIT2 — Ricognizione della letteratura per il gap reticolare e il continuo (4 dicembre 2026)

Autore: agente Claude (Sonnet 5.5), subentrato a GPT Sol (crediti esauriti prima di scrivere). Solo ricerca web e lettura; nessun calcolo, nessun commit, nessuna installazione, niente workstation. Non riesaminato da altri. [English version below](#english-version)

**Etichette di lettura.** [letto] = testo aperto e letto (PDF/HTML), con indicazione del passo; [abstract] = solo pagina arXiv/rivista con riassunto; [a memoria] = conoscenza non verificata ora (da non usare senza controllo); [secondaria] = notizia di stampa/blog, non fonte primaria; [dedotto] = ragionamento mio, non letto in alcuna fonte; [calcolo] = numero ricalcolato qui. Rigore matematico: [D] dimostrato nella fonte (non da noi), [D | ip] con ipotesi dichiarate, [N] numerico, [C] congettura. Nessun risultato di questo file è stato ricontrollato da noi: ogni [D] è «dimostrato secondo la fonte».

**Avvertenza sulle fonti.** Il periodo 2025–2026 è denso di preprint di qualità molto diversa (alcuni ritirati da arXiv, alcuni di autori non verificabili, alcuni di una IA). In fondo (§8) c'è la lista di ciò che NON va usato come base. Per ogni voce sotto, le sole fonti che ho aperto sono quelle marcate [letto]/[abstract].

## Esito in breve

1. **Bałaban (domanda 1).** Per Yang–Mills non abeliano in d = 3, 4 la serie di Bałaban (11 articoli, 1984–89, CMP) dà stabilità UV su toro di volume fisico fisso, a accoppiamento «sufficientemente piccolo», **senza costanti numeriche**. Le esposizioni moderne di Dimock (I–III) trattano **φ⁴₃ scalare**, NON Yang–Mills; la versione gauge completa moderna è solo **abeliana** (QED₃: Dimock, arXiv:2009.01156, enunciato ½ ≤ Z/Z₀ ≤ 3/2 [letto: Rome lectures, Teor. 3]). In una conferenza del 2013 lo stesso Dimock indica per YM in d = 3,4 «limiti sulle densità efficaci» e «solo limite superiore di stabilità», con la nota che manca l'articolo sul flusso dell'accoppiamento al second'ordine perturbativo [letto: slide]. **Nessun testo fornisce un β\* esplicito.** Una nota utile di Dimock: la piccolezza dell'accoppiamento corrente e_k basta e «si può sempre ottenere fermando prima l'iterazione» — è esattamente la logica del nostro piano UV (arrivare a β\* e fermarsi).
2. **Novità di rilievo (domanda 7).** (a) **OpenAI, 28 ott 2026: costruzione in Lean di YM puro in 4D come limite di scala di Wilson**, per ogni gruppo semplice compatto, **segue «l'approccio generale di Bałaban con molti miglioramenti»**, ma senza gap e senza unicità del limite a volume infinito; valutata dal gruppo Douglas–Jaffe–Nissim–Rajasekaran (10 nov 2026) [letto: assessment-1.pdf, Parte I]. Non è 3D né gap, ma è il primo testo che renda disponibile (in Lean) una analisi UV alla Bałaban: da leggere per il piano UV (§1, §7). (b) **Shen, 28 nov 2026 (arXiv:2611.39042):** gap in 3D con **un** accoppiamento arbitrario e gli altri due piccoli; **non** copre il caso isotropo. (c) **Misumi, 1 dic 2026 (arXiv:2612.00849):** gap e stato legato di glueball per SU(2) a accoppiamento debole su ℝ²×T² con flusso di 't Hooft; a N fisso, nessun continuo. (d) **Ding–Huang–Yang (arXiv:2611.04908):** decadimento esponenziale per O(N), N ≥ 3, in 2D a ogni β.
3. **Nulla rende superata l'architettura a tre piani.** Nessuna fonte aperta dimostra il gap per SU(2) 3D isotropo a accoppiamento intermedio (§7). I risultati più vicini (Shen, Misumi, Piazza–Shen 2D) non coprono la fascia infrarossa.
4. **Ostruzione Z₂ (domanda 4).** Quasi tutto è già teorema: dualità Wegner/BDI, legge dell'area per β < β_c (Lebowitz–Pfister), limite per perimetro per β > β_c (Aizenman 2025, Teor. 9.1, **letto**), nitidezza (ABF 1987, Duminil-Copin–Tassion 2016), continuità della magnetizzazione di Ising 3D (Aizenman–Duminil-Copin–Sidoravicius 2015), decadimento esponenziale delle correlazioni troncate di Ising per ogni β ≠ β_c (Duminil-Copin–Goswami–Raoufi). Valore: K_c(Ising) = 0,221654626(5) [Ferrenberg–Xu–Landau, numerico], quindi β_c(gauge Z₂) = ½ ln coth K_c ≈ **0,76141** [calcolo], coerente con la finestra 0,7614 usata in `z2-backgrounds/`. Resta aperto (e non l'ho trovato): valore **rigoroso** di β_c con intervallo, e continuità della tensione superficiale (= tensione di stringa) a β_c.
5. **Prove assistite dal computer (domanda 6):** esiste una linea viva e rigorosa di RG con aritmetica di intervalli (Koch–Wittwer; **Ebel–Kennedy–Rychkov 2506.03247**, TRG 2D con «hat-tensor», 63 settori, CMP 2026; Pei 2609.38220, RG gerarchico con intervalli), ma **non** per teorie di gauge né in 3D. Meurice (2612.06189, 3 dic) propone una roadmap TRG per il gap YM: è una proposta, non un risultato.

---

## 1. Bałaban e seguito (priorità massima: piano UV)

### 1.1 Che cosa è dimostrato (e che cosa no)

| Risultato | Riferimento | Stato di lettura | Utilità |
|---|---|---|---|
| Stabilità UV per YM puro non abeliano in d = 3 e 4 (gruppo di Lie compatto semisemplice) su toro di volume fisico fisso, uniformemente nel passo ε = L⁻ᴺ, a g piccolo; metodo: blocchi di lato L, mediazione, campo di fondo variazionale, divisione campi piccoli/grandi, espansioni di cluster. Serie: *Propagators and renormalization transformations…* I, II (CMP 95, 96, 1984); *Averaging operations…* (98, 1985); *Spaces of regular gauge field configurations…* (99, 1985); *Propagators… background field* (99, 1985); ***Ultraviolet stability of three-dimensional lattice pure gauge field theories*, CMP 102 (1985) 255–275, DOI 10.1007/BF01229380**; *The variational problem and background fields…* (102, 1985, 277); *RG approach to lattice gauge field theories I* (109, 1987, 249; **solo 4D, approssimazione di piccolo campo e rinormalizzazione dell'accoppiamento**); *II. Cluster expansions* (116, 1988); *Convergent renormalization expansions* (119, 1988); *Large field renormalization I, II* (122, 1989, 175; 355) | Elenco in Chatterjee, arXiv:1803.01950 (bibliografia; lì: «stabilità UV di teorie di gauge non abeliane in 3 e 4 D … stabilita da Bałaban in una lunga serie» **[letto]**); Dimock slide 2013 («YM d = 3,4: UV, 11 articoli, 1984–89») **[letto]** | [letto] elenco; [a memoria] enunciati precisi. L'abstract del lavoro 3D del 1985 non è accessibile online (schede senza abstract) | UV (fondamento) |
| **Che cosa Bałaban ottiene per YM**, secondo Dimock (slide «The renormalization group according to Balaban», Zurigo, 27 mag 2013, ethz.ch/…/Dimock.pdf): «limiti sulle densità efficaci lungo il flusso RG» e «**limite superiore di stabilità**»; caveat: «manca l'articolo sul flusso dell'accoppiamento al second'ordine perturbativo» | Dimock 2013 | **[letto]** (slide, non articolo; non so se la lacuna sia stata colmata) | UV: attenzione, il «limite inferiore» e la parte perturbativa potrebbero non essere pubblici |
| Per il solo φ⁴₃ scalare: limiti superiore e inferiore su Z/Z₀ (Glimm–Jaffe 1973 superiore; Bałaban 1983 entrambi; Brydges–Dimock–Hurd 1995 nuova prova del superiore) | Dimock 2013 slide, p. «History» | [letto] | UV (confronto) |
| Che cosa **non** c'è: limite continuo (solo stabilità/compattezza, quindi sottosequenze); volume infinito; funzioni di correlazione e cappi di Wilson; gap; costanti numeriche. «Non esiste ancora una costruzione del limite continuo di una teoria di gauge su reticolo in d > 2 in cui i cappi di Wilson abbiano comportamento non banale» (stato al 2018) | Chatterjee 1803.01950 §5, pp. 12–13 | **[letto]** | UV/continuo: limiti dell'ipotesi |
| **Federbush** (approccio a celle di fase, 5 articoli + Federbush–Williamson) | Elencati in Chatterjee 1803.01950, bibl. | [letto] solo l'elenco | Alternativa a Bałaban; nessun enunciato letto |
| **Magnen–Rivasseau–Sénéor**, *Construction of YM₄ with an infrared cutoff*, CMP 155 (1993) 325–383, DOI 10.1007/BF02097397: funzioni di Schwinger di SU(2) puro in 4D, settore topologico banale, **taglio IR fisso, nessun taglio UV**, gauge assiale regolarizzato; identità di Slavnov verificate non perturbativamente | Riassunto da ricerca (MaRDI/Scilit/typeset.io) | [abstract] | Alternativa continua; taglio IR mai rimosso: non serve al gap |

### 1.2 Esposizioni moderne

| Risultato | Riferimento | Stato | Utilità |
|---|---|---|---|
| Dimock, *The RG according to Balaban* **I. Small fields**, arXiv:1108.1335 (Rev. Math. Phys. 25, 2013); **II. Large fields**, arXiv:1212.5562 (J. Math. Phys. 54, 2013); **III. Convergence**, arXiv:1304.0705 (Ann. Henri Poincaré 15, 2014). **Tutte e tre trattano il modello scalare φ⁴ sul toro 3D, non Yang–Mills**; sono un'esposizione del metodo (divisione campi grandi/piccoli, mediazione a blocchi, espansione, convergenza, limite di stabilità). La serie ha tre parti (I–III), non più | pagine arXiv | [abstract] ×3 | UV: lessico e struttura, non enunciati gauge |
| Dimock, *Multiscale block averaging for QED in d=3*, arXiv:1712.10029 (propagatori e minimizzanti multiscala per fermioni e campi di gauge; regolarità locale dei minimizzanti) | pagina arXiv | [abstract] | UV: versione **abeliana** del campo di fondo |
| Dimock, *Ultraviolet regularity for QED in d=3* arXiv:1512.04373 e *Nonperturbative renormalization of scalar QED in d=3* arXiv:1502.02946 | titoli (ricerca) | [a memoria] / titolo | idem |
| **Dimock, *Ultraviolet stability for QED in d=3*, arXiv:2009.01156** (78 pp.; «controllo completo del flusso RG a accoppiamento debole», limite di stabilità UV in volume finito fisso) e **Lectures on the UV problem for QED in d=3, Roma Tre, 17 ott 2022**: **Teorema 3**: per e sufficientemente piccolo e controtermini scelti come nel Teor. 2, **½ ≤ Z(N,e)/Z(N,0) ≤ 3/2 per ogni N** (cubo unitario). Osservazioni: la piccolezza di e «potrebbe essere rilassata»; l'essenziale è che l'accoppiamento corrente e_k sia piccolo, «sempre ottenibile fermando prima l'iterazione»; funzioni di correlazione, limite continuo e volume infinito «problemi per il futuro» | www.nsm.buffalo.edu/~dimock/Rome.final.pdf | **[letto]** (intro, indice, §8.3 e Teor. 3); abstract per 2009.01156 | UV: **modello più vicino a ciò che serve**, ma abeliano e con e «piccolo» non numerico |
| Dybalski–Stottmeister–Tanimoto, *The Bałaban variational problem in the non-linear sigma model*, arXiv:2403.09800 (Rev. Math. Phys. 2024): problema variazionale di Bałaban per il σ-modello O(4) in 2D, con mappa di contrazione di Banach ed espansioni a passeggiata aleatoria; Goswami, arXiv:2204.08252 (Ann. Henri Poincaré 25, 2065–2085, 2024): lo stesso per σ-modelli non lineari 2D | pagine arXiv | [abstract] ×2 | UV: campo di fondo non abeliano, solo 2D e bosonico |
| **Dybalski–Stottmeister–Tanimoto, *Towards an understanding of the Yang–Mills Existence and Mass Gap problem*, arXiv:2612.00046 (27 nov 2026)**: discorso non tecnico, **nessun risultato nuovo**; «il problema del gap sembra aver resistito a tutti gli sforzi umani e dell'IA»; propone che il campo di fondo risolva il problema variazionale di Bałaban e il confronto delle tracce dell'anomalia; cita Bałaban 1985b, 1987, Dimock I–III, Chatterjee 2019; riferisce un lavoro in preparazione «small field contributions … φ⁴₃ in the Bałaban–Dimock approach» (DST26) | arXiv HTML | **[letto]** | UV/continuo: stato dichiarato del campo; tre nomi che lavorano oggi su Bałaban |
| Chatterjee, *The leading term of the Yang–Mills free energy*, arXiv:1602.01222 (U(N) e d ≥ 2); Brennecke, arXiv:2511.07297 (v2 giu 2026, J. Stat. Phys.): forma esplicita della costante K_d | pagine arXiv | [abstract] (Brennecke) | UV: energia libera dominante, utile per normalizzare Z |
| **OpenAI, costruzione Lean di YM puro 4D** (sottomessa 27/28 ott 2026): per ogni gruppo di matrici chiuso con algebra di Lie semplice (SU(2) specializzato in `ConcreteSU2.lean`), limite di scala di Wilson su toro di lato L_p, passo a_N; mappa RG esplicita per i termini marginali «seguendo l'approccio generale di Bałaban ma con molti miglioramenti» (fissazione di gauge invariante per simmetrie discrete); i correlatori di osservabili locali sono di Cauchy in N **a volume fisso**; limite a volume infinito solo per sottosequenza; **niente gap, niente unicità, niente cappi di Wilson/legge dell'area, niente misura di probabilità del continuo**; il rapporto non dà costanti numeriche dell'accoppiamento (solo β/log(1/a) → pendenza positiva). Valutazione (10 nov 2026, Douglas–Jaffe–Nissim–Rajasekaran, revisione parziale: «non comprendiamo ancora la dimostrazione»); il manoscritto informale (1147 p.) non è pubblico | github.com/yang-mills-group/YM (docs/assessment-1.pdf) e …/OpenAI-YM-20261028; sintesi stampa: pasqualepillitteri.it (secondaria) | **[letto]** assessment-1.pdf Parte I §§4, 5, 8 (testo estratto); README del repo; i file Lean **non** letti | **UV, forse decisivo**: se le stime RG sono esplicite nei file Lean, sono costanti verificate. Da leggere per primo (§7) |

### 1.3 Che cosa servirebbe per un β\* fissato ≈ 10–50 con costanti esplicite

[dedotto, non letto in alcuna fonte] Nessuna fonte aperta dà un valore numerico del g² «sufficientemente piccolo» di Bałaban o di Dimock. Per i nostri scopi (partire da β grande, scendere con decomposizione gaussiana esatta a β\*) occorrerebbe: (i) **enunciare le stime di Bałaban a passo finito**: dopo k passi, azione efficace = azione classica più termini marginali (rinormalizzazione dell'accoppiamento; la «lacuna» segnalata da Dimock 2013) più polimeri di norma ≤ C·e^{−κ·(diametro)}, con C, κ, L esplicite; (ii) **fermarsi prima** (osservazione di Dimock: basta e_k piccolo), quindi non serve il limite continuo; (iii) **un volume fisico fisso** (toro) è già quanto Bałaban dà: è il caso del nostro seme; (iv) **rendere esplicite tre cose**: la taglia minima del blocco L (nelle slide L «grande dispari»), la soglia di campo piccolo/grande, la costante degli espansioni di cluster in funzione di d = 3, G = SU(2). Il punto (i) è il più duro; l'unica fonte moderna che potrebbe contenere costanti esplicite è il codice Lean di OpenAI (4D, a verificare). Per d = 3 il problema è super-rinormalizzabile (l'accoppiamento g² ha dimensione di massa): il flusso dell'accoppiamento è triviale rispetto a 4D, e l'unico effetto dell'UV è un'energia libera e controtermini finiti [a memoria].

### 1.4 Etichettatura sintetica per il piano UV

- **[D | ip]** Stabilità UV (limite superiore su Z) per SU(2) 3D in volume fisico fisso a g² piccolo non numerico: Bałaban 1985 [a memoria per l'enunciato esatto; letto che esiste, Chatterjee/Dimock].
- **[C]** Limite inferiore, correlatori, cappi di Wilson: non nella serie 3D secondo quanto letto.
- **[D | ip]** Analogo completo abeliano (QED₃): Dimock 2009.01156.
- **[stima]** Esistenza di un'analisi RG verificata in Lean in 4D (OpenAI): [letto] come dichiarata dal gruppo di valutazione, non verificata da noi.

---

## 2. Via hamiltoniana

(Il filone è di `hamiltonian/`; qui solo i riferimenti verificati.)

| Risultato | Riferimento | Stato | Utilità |
|---|---|---|---|
| **Shen, *Anisotropic lattice Yang–Mills: mass gap at semi-strong couplings*, arXiv:2611.39042 (28 nov 2026, math.PR)**: in 3D, SU(N), azione di Wilson su scatola con bordo libero, **β₁₂ arbitrario**, e N²·max(β₁₃, β₂₃) ≤ b\* (costante assoluta; nel testo letto non è data in forma numerica); conclusione: |Cov(W_p, W_p')| ≤ C N² e^{−m d(p,p')}, **m = ½ log 2, C indipendente da N, β₁₂ e dalla scatola** (decadimento di covarianze di tracce di placchette, non gap spettrale diretto); unicità della misura di Gibbs; estensioni in d ≥ 4 (Teor. 1.2) e un caso 3D «a scacchiera» con metà dei β arbitrari (Teor. 1.3). Metodo: **soluzione esatta di YM 2D** (Driver, Lévy) sui piani 12 + argomento di repliche e scambio alla Ising/percolazione per le placchette verticali; non Bakry–Émery | arXiv HTML | **[letto]** Teor. 1.1 e metodo (estratto); abstract | Seme/medio: tecnica **nuova** che regge un accoppiamento arbitrario. [dedotto] Non copre il limite hamiltoniano a_t → 0: lì le placchette temporali hanno β grande e quelle spaziali β piccolo, cioè due grandi e uno piccolo, l'opposto |
| Chatterjee, *A short proof of confinement in three-dimensional lattice gauge theories with a central U(1)*, arXiv:2602.00436 (31 gen 2026, v2 giu 2026; Adv. Nonlin. Stud.): per gruppi con U(1) centrale (es. U(n)) in 3D, confinamento con potenziale logaritmico a ogni β, da Fröhlich + Glimm–Jaffe; bound esponenziale in area e parametri di perimetro | arXiv | [abstract] | Ostruzione: non copre SU(2) |
| Piazza–Shen, arXiv:2610.35286 (26 ott 2026): LSI per YM 2D SU(N) a ogni β, uniforme in volume (argomento a due scale) | arXiv | [abstract]; letto per intero in `lit-curvature/` | medio/seme (2D) |
| Cao–Nissim–Sheffield arXiv:2509.04688 (β_W < 1/4 con gauge assiale su strati); Shen–Zhu–Zhu arXiv:2204.12737 (β_W < 1/8) | — | letti in `lit-curvature/` (non riaperti) | seme |
| Misumi, arXiv:2612.00849 (1 dic 2026): vedi §7 — **euclideo**, non usa la hamiltoniana di Kogut–Susskind | — | [letto] parziale | medio (flusso 't Hooft) |
| Fisica (non rigorosa) sulla hamiltoniana KS in 2+1D: arXiv:hep-lat/0207019 (variazionale SU(2), SU(3) migliorata), arXiv:1804.01304 («ΔE ∼ g²» da hamiltoniana ridotta, campo medio), arXiv:1802.06198 (gap a accoppiamento debole (2+1)D SU(2)), arXiv:hep-lat/9312060 (vuoti esatti a placchette indipendenti, hamiltoniana modificata), arXiv:2506.00755 (orbifold → KS) | ricerca | [abstract/titolo], non rigorosi | solo orientamento |
| Disuguaglianze di Poincaré/log-Sobolev per lo stato fondamentale su gruppi compatti | — | **non trovato nulla di nuovo** nel 2023–26 oltre a Piazza–Shen (misura di Gibbs 2D, non stato fondamentale); LSI su gruppi di Lie compatti (L. Gross) e Bakry–Émery sono classici [a memoria] | — |

**Ricerca negativa.** Non ho trovato **alcun** teorema rigoroso sul gap della hamiltoniana di Kogut–Susskind SU(2)/SU(N) su reticolo spaziale 2D (né anisotropa) in letteratura aperta al 4 dic 2026. Risultato esatto di Shen sull'anisotropia: vedi sopra.

---

## 3. Göpfert–Mack e monopoli, vortici di centro

| Risultato | Riferimento | Stato | Utilità |
|---|---|---|---|
| **U(1) 3D (azione di Villain), confinamento e gap a ogni β**: Göpfert–Mack, *Proof of confinement of static quarks in 3-dimensional U(1) lattice gauge theory for all values of the coupling constant*, CMP 82 (1982) 545–606, DOI 10.1007/BF01961240; dualità con un ferromagnete a ℤ; descritto da Chatterjee 2602.00436 come positività della tensione di stringa a ogni accoppiamento in formulazione Villain | pagina Euclid (solo prima pagina), Chatterjee | [letto] prima pagina; testo completo letto in `virial-lit/` | Ostruzione/continuo: unico teorema 3D «a ogni β» per un gruppo di gauge compatto connesso (abeliano) |
| Brydges–Federbush (gas di Coulomb/Debye, CMP 73, 1980) e Fröhlich–Spencer (massless phases, CMP 83, 1982) | — | [a memoria] non riaperti | meccanismo di Debye = massa dei monopoli |
| **Chatterjee, *A probabilistic mechanism for quark confinement*, arXiv:2006.16229 (CMP 385, 2021, 1007–1039, DOI 10.1007/s00220-021-04086-y)**: definisce la simmetria del centro su reticolo e dimostra che **simmetria del centro non rotta ⇒ confinamento**; condizione sufficiente: centro non banale e decadimento esponenziale delle correlazioni con condizioni al bordo arbitrarie ⇒ simmetria non rotta | arXiv | [abstract] | **Ostruzione/medio**: lega il nostro SO(3) × ℤ₂ a un teorema |
| Borgs–Seiler, *Lattice Yang–Mills theory at nonzero temperature and the confinement problem*, CMP 91 (1983) 329–380: limiti superiori e inferiori sul punto critico per spin-modelli associati | pagina Euclid/Microsoft | [abstract] | Ostruzione (finite T) |
| Chatterjee, *A short proof … central U(1)*, arXiv:2602.00436 | — | [abstract] | non copre SU(2) |
| Tomboulis, Kovács–Tomboulis (vortici di centro, decimazioni): vedi `tomboulis/README.md` | — | non riaperti qui | ostruzione |
| Orland, *Confinement for all couplings in a ℤ₂ lattice gauge theory*, arXiv:1908.09178 (J. Phys. A, DOI 10.1088/1751-8121/ab766a): **modello modificato** (variabili di link in [−1,1]), area law a ogni accoppiamento | arXiv | [abstract] | **Non è** il gauge ℤ₂ standard: non usare |

**Estensione a gruppi non abeliani / SO(3).** Nessun teorema aperto trovato: il meccanismo di Göpfert–Mack sfrutta la struttura abeliana (gas di monopoli = gas di Coulomb); SU(2) non ha U(1) centrale. [dedotto] La via naturale per SU(2) 3D è il centro ℤ₂ (Chatterjee 2006.16229) più un controllo dei vortici.

---

## 4. ℤ₂ e Ising 3D (rendere rigorosa l'ostruzione)

| Risultato | Riferimento | Stato | Utilità |
|---|---|---|---|
| **Dualità** gauge ℤ₂ (d = 3) ↔ Ising 3D: e^{2β\*} = coth β (equivalentemente tanh β\* = e^{−2β}), con β\* l'accoppiamento di Ising duale; il valore di aspettazione di un cappio di Wilson di superficie S = ⟨T_S⟩ con T_S = operatore di disordine in Ising | Aizenman 2025, Teor. 9.2 (eq. 9.8–9.9) | **[letto]** | Ostruzione |
| **Legge dell'area per β < β_c** (esattamente nella regione in cui l'Ising duale ha ordine a lungo raggio); ∏ A_b ≤ e^{−α(β)ℓ²} con α > 0; α(β) → tensione superficiale di Ising duale | Lebowitz–Pfister, *Surface tension and phase coexistence*, PRL 46 (1981) [a memoria per i dati], citato in Aizenman 2025, Teor. 9.1 (9.5) | **[letto]** (via Aizenman) | Ostruzione |
| **Legge del perimetro per β > β_c**: ∏ A_b ≥ e^{−m(β)ℓ} con m < ∞; **transizione nitida** area ↔ perimetro per il gauge ℤ₂ su ℤ³; prova mediante correnti aleatorie | **Aizenman, *Geometric analysis of Ising models, Part III*, arXiv:2509.02850 (Math. Phys. Anal. Geom. 28, 32, 2025, DOI 10.1007/s11040-025-09528-w), Teor. 9.1, §9.3** (versione rielaborata di un lavoro del 1982) | **[letto]** §9 | Ostruzione: la transizione gauge ℤ₂ 3D è nitida; vale per ogni β > β_c (nessun intervallo escluso) |
| **Nitidezza** della transizione di Ising: χ < ∞ per β < β_c; M⁺ ≥ √((β²−β_c²)/β²) per β > β_c; decadimento esponenziale per β < β_c | Aizenman–Barsky–Fernández, J. Stat. Phys. 47 (1987) 343–374 [a memoria per l'abstract; la referenza compare in Aizenman 2025 **[letto]**]; **Duminil-Copin–Tassion, arXiv:1502.03050 (CMP 343, 2016, 725)** | [abstract] (DCT) | Ostruzione |
| **Continuità** della magnetizzazione spontanea di Ising in 3D (a β_c): **Aizenman–Duminil-Copin–Sidoravicius, arXiv:1311.1937, CMP 334 (2015) 719** (nearest-neighbour su ℤ³ e oltre; correnti aleatorie in volume infinito) | arXiv | [abstract] | Ostruzione: transizione continua in senso di magnetizzazione. [dedotto] Da qui non segue direttamente la continuità della tensione superficiale/di stringa del gauge ℤ₂ a β_c |
| **Decadimento esponenziale delle correlazioni troncate di Ising per ogni β ≠ β_c** (ordinato incluso), in ogni d: **Duminil-Copin–Goswami–Raoufi, arXiv:1808.00439**, CMP 374 (2020) 891–921, DOI 10.1007/s00220-019-03633-y | ricerca (riassunto) e riferimento in Aizenman 2025 [letto: solo la voce bibliografica] | [abstract] | Ostruzione: lato ordinato di Ising = fase confinata del gauge. [dedotto] Gli osservabili duali sono energie (placchette), non spin: serve una traduzione, non fatta qui |
| **Valore critico**: K_c(Ising 3D) = 0,221654626(5) (Ferrenberg–Xu–Landau, arXiv:1806.03558, Monte Carlo + reweighting, [N]); β_c(gauge ℤ₂) = ½ ln coth K_c **≈ 0,76141** [calcolo]; **nessun valore rigoroso con intervallo trovato** | arXiv 1806.03558 | [abstract] / [calcolo] | Ostruzione: finestra 0,7614 già usata in `z2-backgrounds/`. `s_c`: non ho trovato nel README di `z2-backgrounds/` una definizione; riferisco β_c(gauge ℤ₂) |
| Chatterjee, *Wilson loops in Ising lattice gauge theory*, arXiv:1811.09770 (CMP): cappio di Wilson a accoppiamento debole in **4D** | arXiv | [abstract] | non 3D |
| Duncan–Schweinhart, *A sharp deconfinement transition for Potts lattice gauge theory in codimension two*, CMP 406 (2025) 164 | citato in Aizenman 2025 | [letto] solo citazione | analogo |

**Convenzione.** La β del gauge ℤ₂ di cui sopra moltiplica Σ σσσσ; non va confusa con la β_W di SU(2).

---

## 5. Metodi multiscala e accoppiamento forte

| Risultato | Riferimento | Stato | Utilità |
|---|---|---|---|
| Bauerschmidt–Bodineau–Dagallier: nessun risultato su teorie di gauge trovato. Disponibili: Bauerschmidt–Bodineau, *A very simple proof of the LSI for high temperature spin systems*, arXiv:1907.12308 (titolo da ricerca, sede non verificata); **Bauerschmidt–Dagallier, *Log-Sobolev inequality for the φ⁴₂ and φ⁴₃ measures*, arXiv:2202.02295, CPAM 77 (2024) 2579–2612**: LSI uniforme nel regolarizzante reticolare, **per ogni accoppiamento in volume finito**, uniforme in volume nelle fasi ad alta temperatura; criterio di Polchinski + disuguaglianza di correlazione di Ising con campi esterni generali + Perron–Frobenius + disuguaglianze scheletro; **Bauerschmidt–Bodineau–Dagallier, *Stochastic dynamics and the Polchinski equation*, arXiv:2307.07619 (Prob. Surveys 21, 2024)** | pagine arXiv e ricerca | [abstract]/titolo | Medio: schema a due scale della LSI uniforme (stesso schema ripreso da Piazza–Shen) |
| Shen–Zhu–Zhu, arXiv:2204.12737 (CMP 400, 2023): gap a accoppiamento forte per YM reticolare in ogni d > 1; |β| < 1/(16(d−1)) per SU(N) | ricerca + `lit-curvature/` | [letto] in `lit-curvature/` | Seme |
| Cao–Nissim–Sheffield, arXiv:2509.04688 (β_W < 1/4); arXiv:2505.16585; Nissim, arXiv:2510.22788 | `lit-curvature/` | [letto]/[abstract] lì | Seme |
| **Shen 2611.39042** (anisotropo) | vedi §2 | [letto] parziale | Seme/medio |
| **Adhikari–Cao, *Correlation decay for finite lattice gauge theories at weak coupling*, arXiv:2202.10375, Ann. Probab. 53 (2025) 140–174, DOI 10.1214/24-AOP1702**: decadimento esponenziale delle correlazioni per funzioni di Wilson invarianti di gauge, **gruppi finiti (anche non abeliani), accoppiamento debole**; non è SU(2) continuo, quindi lo «spazio di β» è l'opposto del nostro seme | arXiv e rivista | [abstract] | Nessuna (diverso regime) |
| Chandra–Chevyrev–Hairer–Shen: **2D** *Langevin dynamic for the 2D Yang–Mills measure*, arXiv:2006.04987 (Publ. IHÉS 136, 2022, 1–147): spazio degli stati e processo di Markov per il flusso del calore stocastico YM 2D; **3D** *Stochastic quantisation of Yang–Mills–Higgs in 3D*, arXiv:2201.03487 (Invent. Math. 237, 2024, 541–696): spazio degli stati su T³, **soluzioni locali nel tempo**, controtermini unici per covarianza di gauge in legge, possibile esplosione in tempo finito; **YMH, non YM puro**; nessuna misura invariante né gap | arXiv | [abstract] ×2 | Continuo |
| **Bringmann–Cao–Hairer–Zhao, arXiv:2611.03640 (2 nov 2026)**: **prima costruzione della misura YMH non abeliana 2D su toro** per quantizzazione stocastica, calcolo paracontrollato covariante, per ogni accoppiamento fissato; unica misura invariante | arXiv | [abstract] | Continuo (2D, con Higgs) |
| Cao–Chatterjee, arXiv:2111.12813; Chatterjee, arXiv:2401.10507 (limite di scala di SU(2) YMH, gaussiano massivo, v3 gen 2026) | `lit-continuum/` | [abstract] lì | Continuo |
| **Chatterjee 2006.16229** (centro non rotto ⇒ confinamento) | vedi §3 | [abstract] | Ostruzione |
| Ding–Huang–Yang, *Exponential decay for the two-dimensional Heisenberg model*, arXiv:2611.04908 (3 nov 2026): O(N), N ≥ 3, **a ogni β > 0**, per N reale > 2 con zuppa di loop su grafo metrico e isomorfismo di Lupu; Pei, arXiv:2611.01532 (stabilità sotto piccola anisotropia) | arXiv | [abstract] ×2 | Medio (analogo senza parametro piccolo; il metodo è specifico di O(N)) |

---

## 6. Prove assistite dal computer (stat-mech rigorosa e teorie di gauge)

| Risultato | Riferimento | Stato | Che cosa scala |
|---|---|---|---|
| **Ebel–Kennedy–Rychkov, *Tensor Renormalization Group Meets Computer Assistance*, arXiv:2506.03247 (v2 22 giu 2026; CMP 2026, DOI 10.1007/s00220-026-05741-y)**: mappa TRG «2×1», «hat-tensor» (scatola finita-dimensionale, funzione maestra del flusso), disuguaglianze in norma di Hilbert–Schmidt, aritmetica di intervalli (anche per le funzioni di Bessel); teorema: tensori con scostamenti ≤ 0,02 in **63 settori ortogonali** fluiscono al punto fisso ad alta temperatura; applicazione alla fase ad alta T di Ising 2D e XY 2D; codice aperto | arXiv | [abstract] | Scalabilità: dimensione finita fissata; **non** gauge, non 3D |
| **Pei, arXiv:2609.38220 (27 set 2026)**: ordine di spin-glass su reticolo diamante gerarchico (n = 4 = Migdal–Kadanoff 3D), prova assistita (Gaussiane, n ∈ {3,4,5,7,8}) con aritmetica di intervalli e disuguaglianza di Rogozin; soglie 0,89–0,98 della T_c numerica | arXiv | [abstract] | RG gerarchico a una variabile effettiva; scala molto bene |
| Koch–Wittwer (punto fisso non gaussiano per modelli scalari gerarchici), Lanford (Feigenbaum), Eckmann–Koch–Wittwer (mappe che conservano l'area): scuola classica di punti fissi dimostrati con computer; Rigorous computer-assisted bounds on renormalisation fixed point functions, arXiv:2103.05991; *Validated enclosure of renormalization fixed points via Chebyshev series and the DFT*, arXiv:2409.20457; rassegna *The evolution of computer-assisted proof in analysis*, arXiv:2603.15073 | risultati di ricerca (titoli) | [a memoria]/titolo | RG in dimensione finita: ottimo; in dimensione infinita richiede un modello gerarchico o troncamento certificato |
| **Meurice, *Roadmap for proving the Yang–Mills gap with the Tensor Renormalization Group*, arXiv:2612.06189 (3 dic 2026)**: proposta a tappe (convergenza di somme su rappresentazioni, analiticità, matrice di trasferimento; limiti facili; zeri di Fisher che non pizzicano l'asse reale, spaziatura Re ln 2/(2π) raddoppiando L; test numerico 2D O(3)); riferisce la sottomissione OpenAI e la sua valutazione; fornisce una bibliografia TRG gauge 2024–26 | arXiv + HTML | **[letto]** HTML (riassunto) | Medio: è l'unica proposta pubblica parallela alla nostra; **nessun risultato** |
| Formalizzazione: Douglas–Hoback–Mei–Nissim, *Formalization of QFT*, arXiv:2603.15770 (campo libero bosonico 4D, assiomi di Glimm–Jaffe in Lean 4); OpenAI/Yang–Mills group (§1, §7); `ym-lean/` del progetto | arXiv | [abstract] | Prova verificata ≠ certificato numerico, ma complementare |
| Zeri di Fisher: Bazavov et al. 2009/2012, Denbleyker et al. 2014 | citati da Meurice | [letto] solo come elenco | Medio (diagnosi, non prova) |

**Che cosa scala (dedotto).** Funzionano (i) dimensioni finite e modelli ridotti (gerarchici o TRG a settori finiti), (ii) disuguaglianze con costanti esplicite e aritmetica di intervalli su pochi parametri. Non esistono (nelle fonti aperte) né certificati assistiti dal computer per gap di teorie di gauge reticolari non abeliane né RG rigorosa assistita in 3D. Ciò colloca il nostro piano medio come lavoro nuovo, non come applicazione di un metodo esistente.

---

## 7. Stato dell'arte 2023–2026 sul gap/confinamento di SU(2) 3D a accoppiamento intermedio

**Risposta breve.** Nessuna fonte aperta dimostra il gap, né il confinamento, per SU(2) 3D isotropo a β intermedio. Nessun pezzo dell'architettura è reso inutile. Cose da tenere d'occhio:

| Fatto | Riferimento | Stato | Effetto sull'architettura |
|---|---|---|---|
| Il gap per d ≥ 3 era dimostrato solo a accoppiamento forte (β_W < 1/8 SZZ; < 1/4 CNS). Il caso a **un** accoppiamento arbitrario è nuovo (Shen, 28 nov 2026); **non** è isotropo | Shen 2611.39042 | [letto] Teor. 1.1 | Il seme certificato (β ≈ 1,5–1,8, `band-grid*/`) rimane oltre 1/4; tecnica potenziale per il piano medio [dedotto]: 2D esatto + scambio |
| **Misumi, arXiv:2612.00849 (1 dic 2026, 51 pp.)**: SU(2) di Wilson su ℝ²×T² con **flusso magnetico di 't Hooft**; per g₀ piccolo e N ≥ 2 fissato: vuoto in volume infinito riflessione-positivo che preserva i due centri, **decadimento esponenziale e legge dell'area |⟨Tr U(C)/2⟩| ≤ [tanh(βN²)]^{A(C)}**, gap a_m_gap → ω₀ = 2 arcsinh(sin(π/2N)) per g₀ → 0, **glueball come stato legato di due torelon** sotto soglia (energia di legame esplicita positiva); metodo euclideo: bound globale sull'azione (dovuto al twist), integrazione esatta del campo ℤ₂ residuo, espansione convergente attorno al gaussiano, nucleo 2PI di Bethe–Salpeter; **non** usa Bałaban né Kogut–Susskind; **nessun limite continuo**; costanti dipendenti da N, «g₀ sufficientemente piccolo» non numerico; verificato con intervalli solo per N ∈ {2,3,4,6,8,12,16} la positività di un segno | arXiv HTML | **[letto]** primi 100000 su ~286000 caratteri (ottenuto da riassunto dell'HTML, non riletto integralmente) | Vicino per il tema 't Hooft e ℤ₂ (`z2-backgrounds/`), ma 4D e debole accoppiamento: non copre la fascia |
| **Costruzione OpenAI 4D** (28 ott 2026, valutata 10 nov): limite di scala di Wilson per ogni gruppo semplice compatto, YM puro 4D, volume fisico fisso, Cauchy in N; sottosequenza a volume infinito; senza gap | assessment-1.pdf | **[letto]** Parte I | **Rafforza** il piano UV (stesso programma di Bałaban, ora in Lean, a controllare se la versione 3D e le costanti sono estraibili); non tocca fascia IR |
| **O(N) 2D a ogni β**: Ding–Huang–Yang (arXiv:2611.04908) | — | [abstract] | Analogo senza parametro piccolo: dimostra che un gap a ogni β è raggiungibile con idee non perturbative; il metodo non si trasferisce a SU(2) 3D |
| **LSI di YM 2D a ogni β**: Piazza–Shen (2610.35286) | — | [abstract] + `lit-curvature/` | Medio/seme in 2D; ostruzione §7 (β^{1/3} per SU(4)) |
| Misura YMH 2D costruita (Bringmann–Cao–Hairer–Zhao 2611.03640) | — | [abstract] | Continuo (2D) |
| Roadmap TRG per YM (Meurice 2612.06189) | — | [letto] | Concorrente del piano medio (proposta) |
| Dybalski–Stottmeister–Tanimoto (2612.00046): «problema aperto» | — | [letto] | Conferma: nessun risultato nuovo |

**Da non usare come base** (§8). **Che cosa verificare entro breve:** (1) i sorgenti Lean di OpenAI (`YangMills.WilsonRegularity`, `YangMills.WilsonFamily`) per estrarre, se esistono, costanti esplicite della stabilità UV; (2) la lacuna segnalata da Dimock 2013 (flusso dell'accoppiamento): la costruzione OpenAI la colma? [da chiedere/verificare].

---

## 8. Fonti NON affidabili (da non usare come base)

- arXiv:2506.00284 (Jacobsen, SU(3) 4D «esistenza e gap»): **ritirato da arXiv** per mancanza di qualità [letto: pagina].
- arXiv:2605.02156 («Lattice Gauge Theory and Wilson-Loop Confinement: A Statistical-Mechanical Survey»): **v3 ritirata** per autori non verificabili [letto: pagina].
- arXiv:2606.19362 (Faizal–Shabir, «costruzione 4D SU(N) con gap e confinamento»; Fortschr. Phys. 74, e70097): affermazione di gap uniforme e area law nel continuo; **non riconosciuta** da fonti che io abbia visto; non usare.
- arXiv:2406.16881 (Farinelli, math.GM, 2024): confinamento «se esiste il gap», non rigoroso a quanto leggibile.
- arXiv:2005.00899 e 2509.03513 (Faria da Veiga–O'Carroll): limiti di stabilità per U(N) e proprietà di SU(N) in 4D (e 3D); già giudicati «non riconosciuti» in `lit-continuum/`; non usati.
- arXiv:2611.11534 (Mihajlovic, 414 pp., non refereed, codice su Zenodo): contiene «un funzionale di condizionamento a tre link certificato fino a β_W = 0,354»; l'autore stesso afferma che la costruzione 4D e il limite spettrale positivo «non sono stabiliti». **Da non usare**, ma curiosità: valore di β lontano dalla nostra fascia.
- Giornalismo/blog sul caso OpenAI (dataconomy, officechai, explainx, mindstudio ecc.): [secondaria]; una nota di stampa afferma che «Bałaban ha completato il lavoro in 1 e 2 dimensioni», cosa incompatibile con la bibliografia reale (tre e quattro dimensioni): errore della fonte.
- GitHub «GeWoHu/su2-lattice-gap-perturbation» (espansione di gap a volume fisso a accoppiamento forte, «review richiesta»): non verificato.

---

## 9. I 5 testi da leggere per primi, per piano

**UV (β grande → β\*)**
1. Dimock, *Lectures on the UV problem for QED in d=3* (Roma Tre 2022), www.nsm.buffalo.edu/~dimock/Rome.final.pdf (Teor. 3, §8) e arXiv:2009.01156.
2. Yang–Mills group, *Validation of the OpenAI Yang–Mills construction* (10 nov 2026), github.com/yang-mills-group/YM/docs/assessment-1.pdf, §4 e Lean `YangMills.WilsonRegularity`.
3. Bałaban, CMP 102 (1985) 255 (3D UV stability) + 102 (1985) 277 (problema variazionale) + 122 (1989) 175, 355 (grandi campi). [a memoria per i contenuti]
4. Dimock, *The RG according to Balaban* I–III, arXiv:1108.1335, 1212.5562, 1304.0705 (φ⁴₃: struttura della dimostrazione).
5. Dybalski–Stottmeister–Tanimoto arXiv:2403.09800 e 2612.00046; Chatterjee arXiv:1803.01950 §5.

**Piano medio (fascia IR a taglia fisica fissa, certificata)**
1. Ebel–Kennedy–Rychkov, arXiv:2506.03247 (CMP 2026).
2. Piazza–Shen, arXiv:2610.35286 (schema a due scale).
3. Bauerschmidt–Dagallier, arXiv:2202.02295 + BBD, arXiv:2307.07619 (Polchinski + Perron–Frobenius).
4. Meurice, arXiv:2612.06189 (roadmap; zeri di Fisher).
5. Pei, arXiv:2609.38220 (aritmetica di intervalli in RG) e Ding–Huang–Yang 2611.04908 (assenza di parametro piccolo).

**Seme (β ≈ 1,5–1,8)**
1. Shen–Zhu–Zhu arXiv:2204.12737. 2. Cao–Nissim–Sheffield arXiv:2509.04688. 3. Shen arXiv:2611.39042. 4. Chatterjee arXiv:2006.16229. 5. Adhikari–Cao arXiv:2202.10375.

**Continuo**
1. Chatterjee arXiv:1803.01950 §5. 2. Chandra–Chevyrev–Hairer–Shen arXiv:2201.03487. 3. Bringmann–Cao–Hairer–Zhao arXiv:2611.03640. 4. Yang–Mills group assessment-1.pdf. 5. Dybalski–Stottmeister–Tanimoto arXiv:2612.00046.

**Ostruzione ℤ₂**
1. Aizenman, arXiv:2509.02850 §9 (Teor. 9.1–9.2). 2. Duminil-Copin–Tassion arXiv:1502.03050. 3. Aizenman–Duminil-Copin–Sidoravicius arXiv:1311.1937. 4. Duminil-Copin–Goswami–Raoufi arXiv:1808.00439. 5. Ferrenberg–Xu–Landau arXiv:1806.03558.

## Limiti

Non ho letto per intero alcun articolo di Bałaban (inaccessibili online); gli enunciati precisi del 1985 sono [a memoria]. Misumi 2612.00849 e Shen 2611.39042 sono stati letti solo in parte (HTML estratto). Il rapporto OpenAI è letto solo nella Parte I; i file Lean non sono stati aperti. Molti arXiv del 2026 sono troppo recenti per avere una revisione indipendente: «[D]» significa «dimostrato secondo la fonte».

---

# English version

LIT2 — Literature survey for the lattice gap and the continuum (4 Dec 2026). Author: Claude agent (Sonnet 5.5), replacing GPT Sol (credits exhausted before writing). Web search and reading only; no computation, no commit, no install, no workstation. Not reviewed. **Labels:** [read] opened and read (PDF/HTML); [abstract] only the arXiv/journal summary; [from memory] not re-verified now; [secondary] press/blog; [deduced] my reasoning; [computed] number recomputed here. Every [D] means "proved according to the source", not re-checked by us.

## Summary

1. **Bałaban (Q1).** For non-abelian Yang–Mills in d = 3, 4 the Bałaban series (11 CMP papers, 1984–89) gives UV stability on a torus of fixed physical volume at "sufficiently small" coupling, **with no numerical constants**. Dimock's modern expositions I–III (arXiv:1108.1335, 1212.5562, 1304.0705) treat **scalar φ⁴₃, not Yang–Mills**; the full modern gauge version is **abelian** only (QED₃, arXiv:2009.01156: ½ ≤ Z/Z₀ ≤ 3/2, Theorem 3 of the Rome lectures [read]). In a 2013 talk Dimock lists for YM d = 3,4 "bounds on effective densities" and "upper stability bound" only, noting that the paper on the second-order coupling flow is missing [read: slides]. **No text gives an explicit β\*.** Useful remark in Dimock's lectures: smallness of the running coupling e_k suffices and can always be arranged by stopping the iteration earlier — exactly the logic of our UV floor.
2. **Notable news (Q7).** (a) **OpenAI, 28 Oct 2026: Lean construction of pure 4D YM** as scaling limit of Wilson lattice theory, any simple compact group, "following the general approach of Bałaban with many improvements"; no gap, no uniqueness of the infinite-volume limit; assessed by the Douglas–Jaffe–Nissim–Rajasekaran group (10 Nov 2026) [read: assessment-1.pdf, Part I]. Not 3D, no gap, but the first source making a Bałaban-type UV analysis available (in Lean): read it for the UV floor. (b) **Shen, 28 Nov 2026 (arXiv:2611.39042):** 3D gap with **one** arbitrary coupling and the other two small; does **not** cover the isotropic case. (c) **Misumi, 1 Dec 2026 (arXiv:2612.00849):** SU(2) gap and glueball bound state at weak coupling on ℝ²×T² with 't Hooft flux; fixed N, no continuum. (d) **Ding–Huang–Yang (arXiv:2611.04908):** exponential decay for 2D O(N), N ≥ 3, at every β.
3. **Nothing makes the three-floor architecture obsolete.** No open source proves a gap for isotropic 3D SU(2) at intermediate coupling.
4. **ℤ₂ obstruction (Q4).** Nearly all is theorem: Wegner/BDI duality, area law for β < β_c (Lebowitz–Pfister), perimeter law for β > β_c (Aizenman 2025, Thm 9.1, **read**), sharpness (ABF 1987; Duminil-Copin–Tassion 2016), continuity of 3D Ising magnetization (ADS 2015), exponential decay of truncated Ising correlations for all β ≠ β_c (Duminil-Copin–Goswami–Raoufi). Value: K_c(Ising) = 0.221654626(5) (Ferrenberg–Xu–Landau, numerical) so β_c(ℤ₂ gauge) = ½ ln coth K_c ≈ **0.76141** [computed], consistent with the 0.7614 window in `z2-backgrounds/`. Not found: a rigorous interval for β_c, and continuity of the surface (string) tension at β_c.
5. **Computer-assisted proofs (Q6):** a live rigorous RG line with interval arithmetic exists (Koch–Wittwer; **Ebel–Kennedy–Rychkov 2506.03247**, 2D TRG with "hat-tensor", 63 sectors; Pei 2609.38220), but **not** for gauge theories or 3D. Meurice (2612.06189) proposes a TRG roadmap: a proposal, not a result.

## 1. Bałaban and follow-up (UV floor)

| Result | Reference | Reading | Use |
|---|---|---|---|
| UV stability for pure non-abelian YM, d = 3, 4, fixed-volume torus, uniform in spacing ε = L⁻ᴺ, small g; block averaging, variational background field, small/large field split, cluster expansions. Key 3D paper: **Bałaban, CMP 102 (1985) 255–275, DOI 10.1007/BF01229380**; 4D: CMP 109 (1987) 249 (small-field approximation and coupling renormalization **in 4D only**); large fields CMP 122 (1989) 175, 355. Full list in Chatterjee arXiv:1803.01950 bibliography | Chatterjee 1803.01950; Dimock slides 2013 | [read] list; [from memory] exact statements; the 1985 abstract is not online | UV |
| What Bałaban gives for YM per Dimock (Zurich slides 27 May 2013): bounds on effective densities of the RG flow and an **upper stability bound**; caveat: paper on second-order coupling flow missing | ethz.ch/…/Dimock.pdf | [read] (slides) | UV: lower bound and perturbative part may not be public |
| What is **not** there: continuum limit (only subsequences), infinite volume, correlators and Wilson loops, gap, numerical constants | Chatterjee 1803.01950 §5 pp. 12–13 | [read] | limits |
| Federbush (phase cells); Magnen–Rivasseau–Sénéor CMP 155 (1993) 325 (SU(2) 4D, fixed IR cutoff, no UV cutoff, DOI 10.1007/BF02097397) | Chatterjee bibliography; search summaries | [read] list / [abstract] | alternatives, not for gap |
| Dimock I–III (φ⁴₃ only), arXiv:1108.1335, 1212.5562, 1304.0705; QED₃: 1712.10029, 2009.01156 (Thm 3: ½ ≤ Z/Z₀ ≤ 3/2), Rome lectures 2022 | arXiv, nsm.buffalo.edu | [abstract]; [read] lectures | UV: closest model but abelian |
| Dybalski–Stottmeister–Tanimoto 2403.09800 and Goswami 2204.08252 (variational problem, 2D sigma models); DST 2612.00046 (non-technical, no new results; "gap problem has resisted all human and AI efforts") | arXiv | [abstract]; [read] 2612.00046 | UV |
| **OpenAI Lean construction (4D)** + assessment (10 Nov 2026): explicit RG map for marginal terms "following Bałaban with many improvements"; Cauchy in N at fixed volume; subsequential infinite volume; no gap/uniqueness/Wilson loops; no numeric coupling constant given | github.com/yang-mills-group/YM, …/OpenAI-YM-20261028 | [read] assessment Part I §§4, 5, 8; Lean not read | **UV, possibly decisive** |

**What an explicit β\* ≈ 10–50 would require** [deduced]: finite-step statements of Bałaban's estimates with explicit L, small/large-field threshold, cluster-expansion constants for d = 3, SU(2); stopping the iteration early (Dimock's remark) so no continuum limit is needed; fixed physical torus is already what Bałaban gives. The closest source that could contain explicit constants is OpenAI's Lean code (4D; to check). In d = 3 the theory is super-renormalizable (g² has mass dimension), so the coupling flow is trivial compared with 4D [from memory].

## 2. Hamiltonian route

Shen 2611.39042 [read, Thm 1.1]: 3D, SU(N), **β₁₂ arbitrary**, N² max(β₁₃, β₂₃) ≤ b\* (absolute constant, no numerical value in the text read); |Cov(W_p, W_p')| ≤ C N² e^{−m d}, m = ½ log 2, C independent of N, β₁₂ and box; Gibbs uniqueness; method: exact 2D YM solvability + replica/switching, not Bakry–Émery. [Deduced] It does not cover the Hamiltonian limit a_t → 0 (two large, one small coupling there: the opposite). Chatterjee 2602.00436 [abstract]: confinement for central-U(1) groups in 3D. Piazza–Shen 2610.35286: 2D LSI at all β. **Negative search:** no rigorous gap theorem for the Kogut–Susskind SU(2)/SU(N) Hamiltonian on a 2D spatial lattice (isotropic or anisotropic) found in open literature as of 4 Dec 2026; only physics papers (hep-lat/0207019, 1804.01304, 1802.06198, hep-lat/9312060, 2506.00755). No new ground-state Poincaré/LSI results found beyond classical ones.

## 3. Göpfert–Mack and monopoles

Göpfert–Mack, CMP 82 (1982) 545–606, DOI 10.1007/BF01961240: confinement/string tension > 0 for 3D U(1) Villain at all couplings [read first page; full text read in `virial-lit/`]. Brydges–Federbush, Fröhlich–Spencer: [from memory]. **Chatterjee arXiv:2006.16229 (CMP 385, 2021)**: unbroken center symmetry ⇒ confinement [abstract]. Borgs–Seiler CMP 91 (1983) 329 [abstract]. Chatterjee 2602.00436 [abstract]: central U(1) only. Orland 1908.09178: **modified** ℤ₂ model, do not use. No open theorem for non-abelian or SO(3); [deduced] the route for SU(2) is the ℤ₂ center (Chatterjee) plus vortex control.

## 4. ℤ₂ and 3D Ising

All from Aizenman, arXiv:2509.02850 §9 [read]: duality e^{2β\*} = coth β (Thm 9.2); area law for β < β_c, with α(β) = dual Ising surface tension (Lebowitz–Pfister, Thm 9.1 eq. 9.5); perimeter-law lower bound for β > β_c (new, Thm 9.1 eq. 9.6, §9.3): **sharp transition** for the ℤ₂ gauge model on ℤ³. Sharpness: ABF 1987, Duminil-Copin–Tassion arXiv:1502.03050 [abstract]. Continuity of magnetization: Aizenman–Duminil-Copin–Sidoravicius arXiv:1311.1937 [abstract]. Exponential decay of truncated correlations for all β ≠ β_c: Duminil-Copin–Goswami–Raoufi arXiv:1808.00439 [abstract; duality translation to energy observables not done]. K_c = 0.221654626(5) (arXiv:1806.03558, numerical) ⇒ β_c(gauge) ≈ 0.76141 [computed]; no rigorous interval found. I found no definition of `s_c` in `z2-backgrounds/README.md`; I report β_c(ℤ₂ gauge). The ℤ₂ β multiplies Σσσσσ, not the SU(2) β_W.

## 5. Multiscale and strong coupling

No Bauerschmidt–Bodineau(–Dagallier) result on gauge theories found; available: Bauerschmidt–Dagallier arXiv:2202.02295 (CPAM 77, 2024; φ⁴₂,₃ LSI uniform in lattice regularisation, any coupling in finite volume), BBD survey arXiv:2307.07619. Shen–Zhu–Zhu 2204.12737 (β_W < 1/8), Cao–Nissim–Sheffield 2509.04688 (< 1/4), Nissim 2510.22788: as in `lit-curvature/`. Adhikari–Cao arXiv:2202.10375 (Ann. Probab. 53, 2025): correlation decay for **finite** gauge groups at weak coupling [abstract]. Chandra–Chevyrev–Hairer–Shen: 2D arXiv:2006.04987 (Publ. IHÉS 136, 2022); 3D YMH arXiv:2201.03487 (Invent. Math. 237, 2024; local-in-time solutions, possible blow-up, no invariant measure/gap, not pure YM) [abstract]. Bringmann–Cao–Hairer–Zhao arXiv:2611.03640: first 2D non-abelian YMH measure on the torus, any fixed coupling [abstract]. Ding–Huang–Yang 2611.04908 and Pei 2611.01532 (2D O(N)).

## 6. Computer-assisted proofs

Ebel–Kennedy–Rychkov arXiv:2506.03247 (CMP 2026): 2×1 TRG map, hat-tensor, tensors within 0.02 in 63 sectors flow to the high-T fixed point; 2D Ising/XY [abstract]. Pei arXiv:2609.38220: spin-glass order on hierarchical diamond lattices with interval arithmetic [abstract]. Classical fixed-point proofs (Lanford, Koch–Wittwer, Eckmann–Koch–Wittwer) and 2103.05991, 2409.20457, 2603.15073 [title only/from memory]. Meurice arXiv:2612.06189 TRG roadmap, a proposal [read HTML]. Douglas et al. arXiv:2603.15770 (Lean free field) [abstract]. **What scales** [deduced]: finite-dimensional boxes and few-parameter inequalities with intervals. No computer-assisted gap certificate for non-abelian lattice gauge theory and no rigorous 3D RG were found: our middle floor is new work.

## 7. State of the art 2023–2026 for SU(2) 3D at intermediate coupling

No open source proves gap or confinement for isotropic 3D SU(2) at intermediate β; no floor of our architecture is obsolete. Items: Shen (not isotropic); Misumi arXiv:2612.00849 [read first ~100k of ~286k characters]: SU(2) on ℝ²×T² with 't Hooft flux, small g₀, fixed N ≥ 2, exponential clustering and area bound |⟨TrU(C)/2⟩| ≤ tanh(βN²)^{A(C)}, gap → ω₀ = 2 arcsinh(sin(π/2N)), two-torelon glueball bound state, Euclidean, no Bałaban, no continuum; OpenAI 4D (strengthens the UV floor); 2D O(N) at all β and 2D YM LSI at all β (analogues without small parameter); Meurice TRG roadmap (competing proposal). **To check soon:** the OpenAI Lean sources (`YangMills.WilsonRegularity`, `YangMills.WilsonFamily`) for explicit UV constants; whether the OpenAI construction fills the coupling-flow gap noted by Dimock in 2013.

## 8. Sources NOT to rely on

arXiv:2506.00284 (withdrawn); 2605.02156 (v3 withdrawn, unverifiable authorship); 2606.19362 (Faizal–Shabir, unrecognized claim); 2406.16881 (Farinelli, math.GM); 2005.00899, 2509.03513 (Faria da Veiga–O'Carroll, not recognized); 2611.11534 (Mihajlovic, 414 pp. unrefereed; "three-link conditioning functional certified through Wilson coupling 0.354", states the 4D construction is "not established"); press/blogs on OpenAI [secondary; one claims Bałaban finished 1D and 2D work, contradicting the bibliography]; GitHub GeWoHu/su2-lattice-gap-perturbation (unverified).

## 9. Five texts to read first, per floor

**UV:** (1) Dimock, Rome lectures 2022 (nsm.buffalo.edu/~dimock/Rome.final.pdf) + arXiv:2009.01156; (2) assessment-1.pdf §4 + Lean `YangMills.WilsonRegularity`; (3) Bałaban CMP 102 (1985) 255, 277; CMP 122 (1989) 175, 355; (4) Dimock I–III; (5) DST 2403.09800, 2612.00046; Chatterjee 1803.01950 §5.
**Middle:** (1) Ebel–Kennedy–Rychkov 2506.03247; (2) Piazza–Shen 2610.35286; (3) Bauerschmidt–Dagallier 2202.02295 + 2307.07619; (4) Meurice 2612.06189; (5) Pei 2609.38220, Ding–Huang–Yang 2611.04908.
**Seed:** SZZ 2204.12737; CNS 2509.04688; Shen 2611.39042; Chatterjee 2006.16229; Adhikari–Cao 2202.10375.
**Continuum:** Chatterjee 1803.01950 §5; CCHS 2201.03487; BCHZ 2611.03640; assessment-1.pdf; DST 2612.00046.
**ℤ₂ obstruction:** Aizenman 2509.02850 §9; Duminil-Copin–Tassion 1502.03050; ADS 1311.1937; DGR 1808.00439; Ferrenberg–Xu–Landau 1806.03558.

**Limits.** No Bałaban paper read in full (not online); the exact 1985 statements are from memory. Misumi and Shen read only in part; OpenAI assessment read only Part I, Lean not opened; many 2026 preprints lack independent review.
