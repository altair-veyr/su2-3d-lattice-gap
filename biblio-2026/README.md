# BIB — Bibliografia mirata e verifica di novità (4 dicembre 2026)

Autore: agente Claude (Sonnet 5.5). Solo ricerca web e lettura; nessun calcolo, commit, installazione, workstation. Non riesaminato da altri. Completa `lit-2026/README.md` e `novelty/` (non li ripete). [English version below](#english-version)

**Etichette di lettura.** [letto] = testo (PDF/HTML) aperto, passo indicato; [abstract] = solo pagina arXiv/rivista/scheda; [a memoria] = non verificato ora, da non usare senza controllo; [dedotto] = ragionamento mio; [calcolo] = conversione fatta qui. Le voci in `refs.bib` sono solo quelle la cui scheda o il cui testo ho aperto in questa sessione; chi non ho potuto aprire è dichiarato.

**Convenzione di β.** Nostro peso: exp(β Σ_p ½ tr U_p), somma sulle plaquette orientate una sola volta, SU(2). Shen–Zhu–Zhu (SZZ) e Cao–Nissim–Sheffield (CNS) usano exp(N β_S Σ Re Tr Q_p), cioè per SU(2) **β = 4 β_S** [letto: SZZ eq. (1.1)–(1.2); CNS eq. (1.1)–(1.2)]. Romanov usa β_W = N²β_S, uguale al nostro per SU(2) [letto]. Park (W_p = N⁻¹ Re tr U_p, azione spaziale exp(−β Σ(1−W_p)), nucleo temporale exp((β/N) Re tr u); per SU(2) coincide col nostro β) [letto, eq. 1.1].

## Verdetto sulla domanda 1 (novità)

**Nuovo, con riserve dichiarate.** Non ho trovato nessuna prova rigorosa e incondizionata (nemmeno assistita dal computer, nemmeno non referata) di gap di massa, decadimento esponenziale o unicità dello stato a volume infinito per SU(2) Wilson 3D (né 4D) a β ≈ 1,5–1,8. Le soglie rigorose più alte che ho trovato, convertite, sono 0,071 (Park, preprint), 0,125 (SZZ), 0,25 (CNS, solo legge dell'area), 0,33 e 0,571 (Romanov, non referato), tutte ≤ 0,6, cioè **almeno un fattore 2,6 sotto la nostra fascia**. Il solo lavoro che tocchi la fascia è Sussman–Alpöge (SA): SU(2) 3D, schema "seme a taglia fissa + raddoppio", ma il gap è **condizionato** a una disuguaglianza (BI) non dimostrata alle β della fascia, il testo è scritto in gran parte da LLM e dichiaratamente non verificato [letto: README GitHub; sa-3d/summary.md]. Perché «con riserve»: (i) non ho potuto leggere Osterwalder–Seiler 1978 né Seiler 1982 né le note di Brydges (scansione senza testo), quindi le soglie numeriche delle espansioni classiche restano non estratte; (ii) l'indicizzazione 2026 è incompleta; (iii) i testi non referati sono dati «secondo l'autore».

**Cosa NON è nuovo (da dire nell'articolo).** Lo schema «criterio a volume finito + raddoppio» in 3D con SU(2) ha precedenti diretti: SA (ottobre 2026) e Remondière (novembre 2026), come già mostra `novelty/verdict.md`; e il metodo generale ha precedenti classici (Dobrushin–Shlosman, Martinelli–Olivieri). La rivendicazione prudente è **i semi certificati alle β della fascia**, non il criterio.

## D1 — Quanto arrivano le espansioni e i metodi rigorosi (β nostro)

| Riferimento | Che cosa dimostra | Lettura | β coperto (nostra norm.) | Come citarlo |
|---|---|---|---|---|
| Osterwalder–Seiler, Ann. Phys. 110 (1978) 440 | Per accoppiamento forte sufficientemente piccolo: espansione a cluster convergente uniforme in volume, gap (clustering), unicità/limite termodinamico, analiticità, legge dell'area | [abstract] + descrizione in SZZ §1 e Chatterjee §4–5 [letto]; testo non letto | «β piccolo», nessun valore numerico dichiarato nelle fonti lette; la dimostrazione è solo abbozzata in OS78 (SZZ) | «Classico, β non esplicito» |
| Seiler, LNP 159 (1982) | Monografia sulle tecniche | [abstract]/scheda | non estratto | Idem |
| Münster, Nucl. Phys. B 190 (1981) | Serie di accoppiamento forte per il gap fino a g⁻¹⁶ (SU(2), SU(3), Z₂, Z₃), formali | [abstract] | Non rigoroso, nessun resto controllato | Solo confronto numerico, non teorema |
| Shen–Zhu–Zhu, CMP 400 (2023), arXiv:2204.12737 | Unicità, LSI/Poincaré, decadimento esponenziale, gap, per |β_S| < 1/(16(d−1)) (SU(N)) | **[letto]** (PDF: ipotesi 1.1, eq. 1.3, §1) | **β < 1/(4(d−1)) = 1/8 in 3D** [calcolo] | Riferimento di partenza refereed con costante esplicita |
| Cao–Nissim–Sheffield, arXiv:2509.04688 | Legge dell'area (non gap diretto) per β_S < 1/(8(d−1)) | **[letto]** (Def. 1.4, Teor. 1.6, Oss. 1.5: soglia doppia di SZZ) | **β < 1/(2(d−1)) = 1/4 in 3D** [calcolo] | Preprint |
| Romanov (vixra 2610.0069) | SU(2) 3D in gauge «foresta»: unicità, gap m ≥ −log(7β/4) per β < 4/7; soglie 1/3 (senza gauge fixing) | [letto] abstract, intro | **β < 4/7 ≈ 0,571**; dipende da input non referati di Bhattacharjee–Bhattacharya | Non referato; non citare come base |
| Park, Zenodo 24363113 (19 nov 2026) | Gap della matrice di trasferimento in volume finito, tori L ≥ 3, uniforme in volume e N, λ₁/λ₀ ≤ 2 tanh β/(1−12 tanh β) per tanh β < 1/14 | [letto] abstract, §1.1; dichiara aiuto di Codex e Claude | **β < artanh(1/14) ≈ 0,0716** [calcolo] | Preprint non referato |
| Adhikari–Cao, Ann. Probab. 53 (2025) 140 | Decadimento di correlazioni, gruppi finiti, accoppiamento debole | [abstract] | Regime opposto, gruppo finito | Solo «lavori affini» |
| Chatterjee, arXiv:1803.01950 | Panoramica: area law a β piccolo (OS78) ≠ prova di confinamento; Göpfert–Mack U(1) 3D a ogni β; non abeliano a β grande «sfuggente» | **[letto]** §4–5 | – | Per inquadrare la novità |
| Tomboulis (hep-lat/0409019, 0707.2179); Kanazawa 0805.2742 | Pretesa di confinamento SU(2) a ogni β; critiche in appendice di Kanazawa | [abstract/titoli] | «ogni β», non accettata | Non usare come base; menzionare solo se richiesto |
| Sussman–Alpöge (GitHub) | SU(2) 3D: UV alla Bałaban + seme a taglia fissa + raddoppio; gap sotto la box inequality BI | [letto] README; PDF/riassunto in `sa-3d/summary.md` | Seme analitico solo β < 1/6 (Prop. 18.2) [da sa-3d]; fascia = condizionato | Citare come precedente dello schema; mai come risultato non condizionato |

Da fare se resta tempo (non fatto): leggere OS78 e Seiler 1982 per estrarre una soglia; leggere Park §6 e Cohen (aixiv 2611.02636, soglia tra π/16 e 1/5 secondo `novelty/sources.md`, non riletta).

## D2 — «Seme a taglia fissa + raddoppio»: chi ha usato un criterio a volume finito

| Riferimento | Che cosa dimostra | Lettura | Come citarlo |
|---|---|---|---|
| Dobrushin–Shlosman, J. Stat. Phys. 46 (1987) 983 | Dodici condizioni equivalenti di «analiticità completa» si verificano su un numero finito di volumi di taglia limitata | [abstract INIS]; testo non letto | «Criteri costruttivi a volume finito per Gibbs» |
| Dobrushin, Teor. Veroyatn. 15 (1970) 458 | Esistenza/unicità di campi con specificazione data (condizione di Dobrushin) | [abstract/scheda] | Per Lemma V (unicità) |
| Martinelli–Olivieri, CMP 161 (1994) 447 | Nell'attrattivo, convergenza veloce di Glauber ⇔ debole dipendenza dal bordo; vale per Ising a ogni T > T_c | **[abstract letto]** | Criterio a volume finito ⇒ equilibrio |
| Martinelli, LNM 1717 (1999) 93 | Rassegna con i criteri di mixing | scheda | Rassegna |
| Fröhlich–Spencer, CMP 88 (1983) 151 | Localizzazione di Anderson a grande disordine; è l'origine della scala multipla | [abstract] | Analogo concettuale (analisi multiscala) |
| Knabe 1988 (J. Stat. Phys. 52, 627) [a memoria]; Gosset–Mozgunov 2015 (arXiv:1512.00088, [abstract]); Lemm–Xiang (arXiv:2112.07756, [letto pagina]) | Criteri di taglia finita per il gap di Hamiltoniane quantistiche frustration-free: gap su taglia ℓ sopra soglia ⇒ gap termodinamico | [abstract] | Precedente più vicino al criterio per il nostro gap (hamiltoniano) |
| Bałaban (box / finite-size) | Non ho trovato né aperto un enunciato di criterio a volume finito di Bałaban per teorie di gauge | non verificato | Non citare in questo senso |
| Nuovi (non referati): Remondière (Zenodo 24287758), George, Bhattacharjee et al., SA | Criteri di raddoppio/purezza per gauge SU(2) 3D e 4D | `novelty/sources.md` (non riaperti qui) | Precedenti diretti, citare con la tag «non referato» |

**Risposta a «chi ha usato un criterio a volume finito per teorie di gauge?»** Prima del 2026 non ho trovato nessun enunciato rigoroso. Nel 2026 tre ricerche non referate: SA (SU(2) 3D), Remondière (3D), Bhattacharjee et al. (SU(2) 4D). Per lo spin e il quantistico esistono precedenti classici.

## D3 — Prove assistite dal computer: forma e standard

| Riferimento | Che cosa dimostra | Lettura | Come citarlo / lezione per l'articolo |
|---|---|---|---|
| Lanford, Bull. AMS 6 (1982) 427 | Feigenbaum: punto fisso con stime numeriche rigorose | [abstract/scheda] | Capostipite; osservazione di Lanford: giustificare anche arrotondamento e sistema [abstract] |
| Koch–Schenkel–Wittwer, SIAM Rev. (1996) | Proposta di scrivere la prova in Prolog per renderla leggibile; elenco di prove assistite in analisi | [abstract], DOI 10.1137/S0036144595284180 | Idea: pubblicare codice in forma leggibile |
| Ebel–Kennedy–Rychkov, arXiv:2506.03247 (CMP 2026) | Mappa TRG 2×1, hat-tensor, 63 settori: flusso al punto fisso, Ising/XY 2D alta T | [abstract] | Modello di presentazione: teorema → mappa maestra → disuguaglianze → codice aperto |
| Pei, arXiv:2609.38220 | Ordine di spin-glass su reticolo gerarchico, intervalli, codice e certificati con tag su GitHub | [abstract] | Standard: certificati e codice con tag |
| Romanov (vixra) | Certificato Hessiano in aritmetica razionale esatta + intervalli con arrotondamento verso l'esterno | [letto] abstract | Linea guida: parte esatta, parte arrotondata verso l'esterno |
| Park, Zenodo | Dichiarazione dell'uso di Codex e Claude (sezione «Use of AI-assisted tools») | [letto] | Modello di trasparenza |
| Douglas–Rajasekaran (Lean, 2026) e OpenAI 4D (Lean) | Verifica formale di correlazioni U(n); costruzione 4D | `novelty/`, `lit-2026/` | Complementarità prova formale / certificato numerico |

**Standard, in sintesi [dedotto da questi testi].** (a) separare la riduzione analitica (con ipotesi esplicite) dal controllo finito; (b) arrotondamento verso l'esterno e aritmetica esatta dove possibile; (c) codice e certificati pubblicati con tag/versione; (d) dichiarare uso di IA; (e) tabelle di costanti con valori e ordine di grandezza; (f) distinguere dimostrato / certificato con ipotesi / numerico.

## D4 — Unicità del limite di volume e del vuoto

| Riferimento | Che cosa dimostra | Lettura | Come citarlo accanto al Lemma V |
|---|---|---|---|
| Dobrushin 1970; Dobrushin–Shlosman 1987 | Condizioni di unicità e loro verifica a volume finito | [abstract] | «Lemma V è di tipo Dobrushin–Shlosman: …» |
| Martinelli–Olivieri 1994 | Unicità/decadimento ⇔ debole dipendenza dal bordo (attrattivo) | [abstract letto] | Confronto: noi non siamo attrattivi |
| SZZ 2023 | Unicità a volume infinito per Langevin a β piccolo; Cor. gap | [letto] | Soglia 1/8 in 3D |
| Lüscher, CMP 54 (1977) 283 | Matrice di trasferimento autoaggiunta e strettamente positiva per teorie di gauge reticolari | [abstract/scheda] | Per il passaggio da correlazioni a gap |
| SA (YM3_II, BK) e OpenAI 4D | Unicità condizionata (BI); OpenAI: solo sottosequenza a volume infinito, niente unicità | [letto] | Non assumere unicità già nota in nessuno dei due |

## D5 — Spin network / base dei caratteri

| Riferimento | Che cosa dimostra | Lettura | Come citarlo |
|---|---|---|---|
| Kogut–Susskind, PRD 11 (1975) 395 | Hamiltoniana di Wilson, rappresentazione per caratteri/rappresentazioni sui link | scheda | Origine |
| Lüscher 1977 | Matrice di trasferimento | scheda | Per T = M K M |
| Robson–Webber, Z. Phys. C 7 (1980) 53 | Soluzione esatta U(1), SU(2), SU(3) su una placchetta | [abstract Springer] (pagine 53–60, non 161) | Piccoli reticoli esatti |
| Burgio et al., hep-lat/9906036 | Base ortonormale gauge-invariante, SU(2) 2+1 e 3+1 D in forma chiusa | [abstract letto] | Base dei caratteri/spin network |
| Anishetty–Mathur–Raychowdhury, J. Phys. A 43 (2010) 035403 | Formulazione a prepotenziali SU(3) | [abstract] | Solo come metodo affine |
| Raychowdhury–Stryker, arXiv:1912.06133 | Base LSH (loop-string-hadron) per SU(2) | [abstract] | Formulazione alternativa gauge-invariante |
| Davoudi–Raychowdhury–Shaw, PRD 104 (2021) 074505 | Confronto di basi SU(2) in 1+1 D | [abstract] | Confronto |
| Bauer et al., arXiv:2307.11829 | Base per SU(2) in gauge ad albero, valida a ogni accoppiamento | [abstract] | Alternativa a ogni accoppiamento |

Non verificati: un lavoro «Anishetty–Sreeraj» sul gap di SU(2) (nessuna scheda trovata sotto quel titolo); Creutz PRD 15 (1977) 1128 (pagina non aperta).

## Fonti non aperte o non riuscite
Brydges (Les Houches 1984, PDF scansionato senza testo), OS78 e Seiler 1982 (solo schede), Park §§5–6 e Romanov (letti solo i riassunti iniziali), tutti gli articoli di Bałaban.

---

# English version

BIB — Targeted bibliography and novelty check (4 Dec 2026). Author: Claude agent (Sonnet 5.5). Web search and reading only. Not reviewed. Completes `lit-2026/README.md` and `novelty/`. **Labels:** [read] text opened; [abstract] page/summary only; [from memory] unverified; [deduced]; [computed]. `refs.bib` contains only entries whose page or text I opened this session.

**β convention.** Ours: exp(β Σ_p ½ tr U_p). SZZ and CNS use exp(N β_S Σ Re Tr Q_p), so for SU(2) **β = 4 β_S** [read]. Romanov's β_W equals ours for SU(2); Park's β coincides with ours for SU(2) [read].

## Verdict on Question 1 (novelty)

**New, with stated caveats.** I found no rigorous unconditional proof (computer-assisted or not, refereed or not) of a mass gap, exponential decay or uniqueness of the infinite-volume state for SU(2) Wilson 3D (or 4D) at β ≈ 1.5–1.8. The highest rigorous thresholds found, converted: 0.071 (Park, preprint), 0.125 (SZZ), 0.25 (CNS, area law only), 0.33 and 0.571 (Romanov, unrefereed) — all at least a factor 2.6 below our range. The only work touching the range is Sussman–Alpöge: SU(2) 3D, "fixed-size seed + doubling", but the gap is **conditional** on a box inequality not proved at these β, and the text is largely LLM-written and not vetted. Caveats: Osterwalder–Seiler 1978, Seiler 1982 and Brydges' notes could not be read (so numeric thresholds of classical expansions are not extracted); 2026 indexing is incomplete; unrefereed statements are "according to the author".

**What is NOT new.** The scheme "finite-volume criterion + doubling" in 3D SU(2) has direct 2026 precedents (SA, Remondière) and classical ones (Dobrushin–Shlosman, Martinelli–Olivieri). The prudent claim is the **certified seeds at the band β values**, not the criterion.

## Tables (summary; details in the Italian text above)

- **Q1 thresholds (our β):** SZZ 1/8 in 3D [read, refereed]; CNS 1/4 [read, area law]; Romanov 4/7 [unrefereed]; Park artanh(1/14)≈0.0716 [read, unrefereed, AI-assisted]; OS78 "β small", non-explicit [abstract]; Münster formal series to g⁻¹⁶ [abstract]; Tomboulis claims all β, not accepted [abstract].
- **Q2 finite-volume criteria:** Dobrushin–Shlosman 1987 (conditions checkable on finitely many bounded volumes) [abstract]; Martinelli–Olivieri 1994 [abstract read]; Fröhlich–Spencer 1983 (multiscale ancestry) [abstract]; Knabe / Gosset–Mozgunov / Lemm–Xiang for quantum spin gaps [abstract]; no Bałaban finite-size criterion statement found; for gauge theories only the unrefereed 2026 works (SA, Remondière, Bhattacharjee et al.).
- **Q3 computer-assisted proofs:** Lanford 1982, Koch–Schenkel–Wittwer 1996, Ebel–Kennedy–Rychkov 2506.03247, Pei 2609.38220, Romanov (exact rational + outward-rounded intervals), Park (AI-use disclosure). Standards: separate analytic reduction from finite check; outward rounding; open code and tagged certificates; disclose AI use; label proved / certified-with-hypotheses / numerical.
- **Q4 uniqueness:** Dobrushin 1970, Dobrushin–Shlosman 1987, Martinelli–Olivieri 1994, SZZ 2023 (3D threshold 1/8), Lüscher 1977 (transfer matrix); SA's uniqueness is conditional (BI); OpenAI 4D gives only subsequence limits.
- **Q5 spin-network / character basis:** Kogut–Susskind 1975, Lüscher 1977, Robson–Webber 1980 (Z. Phys. C 7, 53–60), Burgio et al. hep-lat/9906036, Anishetty–Mathur–Raychowdhury (SU(3)), Raychowdhury–Stryker 1912.06133 (LSH), Davoudi–Raychowdhury–Shaw 2009.11802, Bauer et al. 2307.11829.

**Not opened or failed:** Brydges 1984 (scanned PDF), OS78 and Seiler 1982 (records only), all Bałaban papers, full text of Park §§5–6 and Romanov.

---

## Aggiunta del coordinatore (4 dic, 17:05): Osterwalder–Seiler 1978 letto

Il committente ha procurato il PDF di Osterwalder–Seiler, *Gauge field theories on a lattice*, Ann. Phys. 110 (1978) 440–471
(ricevuto il 17 giugno 1977). **[letto]** §3: i Teoremi 3.1, 3.5, 3.6 e 3.7 (espansione a cluster, gap, limite di volume
infinito, analiticità in 1/g₀²) valgono per «g₀ sufficientemente grande». Le costanti dei lemmi combinatori (3.2–3.4) non sono
esplicite, quindi **non si può leggere una soglia numerica**. Il gap vale m ≥ 4(ln g₀² − ln β_OS), con β_OS costante
combinatoria non specificata. Normalizzazione: il peso exp((1/2g₀²) Σ_p χ(U_p)) con il carattere fondamentale di SU(2)
corrisponde a β = 1/g₀² nella nostra convenzione. Seiler 1982 resta non letto. Il PDF non è copiato nel progetto (diritti
dell'editore): è in `~/vega/` sul portatile del committente.

## Coordinator's addition (4 Dec, 5:05 pm): Osterwalder–Seiler 1978 read

The user supplied the PDF of Osterwalder–Seiler, *Gauge field theories on a lattice*, Ann. Phys. 110 (1978) 440–471
(received 17 June 1977). **[read]** §3: Theorems 3.1, 3.5, 3.6 and 3.7 (cluster expansion, gap, infinite-volume limit,
analyticity in 1/g₀²) hold for "g₀ sufficiently large". The constants of the combinatorial lemmas (3.2–3.4) are not explicit,
so **no numerical threshold can be read off**. The gap satisfies m ≥ 4(ln g₀² − ln β_OS), with β_OS an unspecified combinatorial
constant. Normalization: the weight exp((1/2g₀²) Σ_p χ(U_p)) with the fundamental character of SU(2) corresponds to β = 1/g₀²
in our convention. Seiler 1982 is still unread. The PDF is not copied into the project (publisher's rights): it is in `~/vega/`
on the user's laptop.
