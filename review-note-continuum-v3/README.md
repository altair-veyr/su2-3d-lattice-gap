# RNC3 — Referto indipendente sulla nota v3

**Verdetto: pronta con correzioni, prima del deposito.** La Prop. 9.4 riprende correttamente l'enunciato quantitativo di OSA15, ma deve distinguere le due normalizzazioni e documentare il seme. La Prop. 9.5 è dimostrabile con l'azione indicata. Nella dimostrazione abbreviata vanno identificati il modello disaccoppiato, l'intervallo effettivo dell'incremento e il risultato asintotico usato. I no-go stabiliscono insufficienza di ipotesi su classi precise e lasciano aperta la regola per Wilson.

**Verifica.** Ho confrontato il diff v2→v3, il sorgente, le voci bibliografiche, i numeri delle proposizioni nel PDF e il README della bozza. Ho ricostruito la Prop. 9.5 dall'azione della nota prima di usare i referti per il confronto. Ho verificato la deduzione finale e le costanti di OSA15, letto la sua prova di volume finito e confrontato i due referti precedenti. Ho letto le ipotesi delle celle in hexagon:2612.03348v2 dal sorgente locale. Il referto riguarda il testo nuovo e i rinvii indicati. Le righe di matrice, i certificati Wilson, Lean, la variante $q=13$ e i teoremi delle fonti esterne non sono stati ricalcolati. [Nota](../note-continuum-2026-v3/note.tex#L451) · [PDF](../note-continuum-2026-v3/note.pdf) · [OSA15](../osare-astra-15/README.md#L5) · [ROA15](../review-osare-astra-15/README.md) · [OSA17](../osare-astra-17/README.md#L5) · [ROA17](../review-osare-astra-17/README.md) · [Celle e ipotesi](../paper-new-2026-v2/paper.tex#L525)

Le correzioni sono numerate sotto. I blocchi inglesi **1–10** pronti da incollare sono nella seconda metà del documento, con gli stessi numeri. Le righe sono di `note-continuum-2026-v3/note.tex` salvo indicazione.

1. **Rr. 474–480 | media | Prop. 9.4, fonte e normalizzazione.** La finestra è $n=4$, $1.76<\beta\le1.80$, cioè $t\in[20/9,25/11)$. La prova OSA15 dà $\exp e(8;b)\ge b/C$ e $3^{10}C<B=10^{28000}$. Una rampa mollificata, crescente da $2.5$ a $3$, piatta fino a $4$, poi con pendenza $-1/2$ fino a zero, dà $\phi(2\beta)\ge B$ e raccordo entro $5B$. Quindi $e_\phi(8;2\beta)>10$ è **dimostrato**. Da F1 e Lemma A′ seguono $e(4)\le\Delta(4)$ e $e(8)\le56\Delta(4)$. La costante dichiarata usa $64$ e la sottrazione è corretta. Il seme è **certificato con ipotesi (H2)–(H5)**, il tetto $0.0449$ arrotonda per eccesso la cella $I_3$ con $0.044888407760$. Il modello con $h=0$ coincide col Wilson **nella stessa normalizzazione** nelle due code. Con $h''=6|\phi''|$ ciascun $\log Z$ è convesso e lo scarto assoluto nelle code è estensivo e affine. Un raccordo imposto a $\beta_0\ge5B$ è coperto, il pavimento citato della bozza alternativa è fuori da questa verifica. Un pavimento di un percorso S–A e una soglia valida per una stima UV sono oggetti diversi. [OSA15, deduzione e varianti](../osare-astra-15/README.md#L56) · [Cella e stato](../paper-new-2026/paper.tex#L488) · [Ipotesi](../paper-new-2026/paper.tex#L119)

2. **Rr. 483–503 | alta | Prop. 9.5, modello, piani e incremento.** Il gruppo, il peso e la geometria bastano a ricostruire il modello una volta indicati il prodotto di Haar di probabilità e $E=\sum_pE_p$. La simmetria cubica permuta congiuntamente assi e fattori finiti. Il minimo unico è della funzione di placchetta. Le configurazioni piatte sul toro hanno olonomie libere. Il potenziale è centrale e il peso ha coefficienti di carattere non negativi per chiusura per prodotti e serie esponenziale a coefficienti positivi. Il trasferimento è il prodotto dei nuclei positivi dei link spaziali, ristretto tramite il proiettore di Haar e con il peso spaziale ai due lati. La traccia finita segue dalla somma dei coefficienti con molteplicità, che è il valore del nucleo all'identità. La stessa integrazione dà $\operatorname{Tr}T^L$ anche per $L=1,2$ con identificazioni periodiche. I tagli speculari fra fette usano i nuclei positivi, quelli su fette il condizionamento. La formula del piano e il conteggio nel blocco 2 danno $e_0$, non $e$ per $\lambda>0$. Il tetto $0.4112$ è valido e lasco, come il pavimento $0.936$. La frase «to about $0.45$» è scorretta sull'intera finestra. $32H(r(2\beta)^{128})\in[0.449398561494,1.297580435338]$, **dimostrato**. Il minimo dichiarato $0.447477$ per $G$ è valido. Il controllo indipendente dà $G>0.449274965302$, con costo della perturbazione $<0.000123596192$.

3. **R. 502 | alta | Prop. 9.5, stime globali e limite.** Le stime valgono per tutti gli $s$ interi positivi e $b\ge0$, con derivata a zero per estensione analitica reale. Ho ricavato i momenti del piano dal condizionamento a somma nulla. Ne segue $F_0''/M\le K=qc^2/4$ per $M$ facce. Poiché $F-F_0\in[-bM\epsilon,0]$, $\epsilon=2\lambda$, due secanti di passo $10^{-4}$ confrontano le derivate normalizzate con errore $<0.002$ su $[0,4]$. Vicino a zero la secante sinistra di passo $b$ ha errore $Kb/2+\epsilon$, e a zero basta la media Haar. La formula di $p_A$ nel blocco 3 mostra che $p_A$ aumenta con $A$, $p-p_A\le5/6$ per $A\ge2$: per $r\ge1/6$ usare $p\le5/6$, altrimenti usare $p\le1$, porre $A=2$ e valutare la frazione crescente in $r$ in $1/6$. Si ottiene $|e'|/M_s<1$ con $M_s=24s^3$. Per $b\ge4$ la media normalizzata di energia è non crescente e $<0.06$ in entrambe le scatole, quindi il modulo della loro differenza è $<0.06$. Positività dà $e\ge0$, e $e(s;0)=0$ dà il tetto integrato. Per la varianza, con $M=324$, per $b\le4$ dominare la densità rispetto al modello 0 per $(1-4M\epsilon)^{-1}$ e centrare separatamente $E_0$ e la perturbazione (quest'ultima al centro del suo intervallo). Applicare $(u+v)^2\le3u^2/2+3v^2$. Per $b\ge4$ usare $E^2\le(c+\epsilon)ME$. Entrambi i tetti sono sotto $110^2$, **dimostrato**.
   
   Per $b\to\infty$ a volume fisso, il conteggio piatto e la cancellazione nel blocco 3 sono indipendenti dalla forma del toro. Ho controllato l'equivalente Wilson su rettangoli di lati $\ge3$ tramite la prova locale: in gauge d'albero $2v-2$ curvature fungono da coordinate Haar triangolari oltre a tre olonomie assiali. Sul luogo piatto regolare l'energia ha Hessiano normale positivo, controllando sia le curvature scelte sia i tre commutatori, tramite le superfici dei rettangoli fondamentali. Le curvature danno $6v-6$ normali e l'allineamento delle olonomie altre quattro. Vicino alle triple centrali, sia $r_*$ il massimo delle norme delle parti immaginarie. Il vettore massimo dà $O(r_*^2dr_*)$, le due coordinate longitudinali $O(r_*^2)$ e i quattro integrali trasversi $O_T(b^{-2}r_*^{-4})$. Moltiplicando per $O_T(b^{-3v+3})$ dalle curvature, il contributo riscalato a $r_*<\eta$ è $O_T(\eta)$. Il limite gaussiano regolare è quindi finito e positivo con potenza $3v-1$. La sola frase sulla cancellazione della nota lascia impliciti sia la potenza sia $q^{6-6v}$. Sostituire il rinvio con un riferimento stabile al §5 o riportare il lemma con prova. [Equivalente e trattamento delle triple centrali](../osare-astra-17/README.md#L89)

4. **Rr. 49, 77, 471, 506, 515, 522 | alta | portata dei no-go.** «Quantitative information … is needed» e «must enter» sono interpretazioni. La conclusione dimostrata è la non implicazione dagli specifici pacchetti di ipotesi. La rapida variazione dell'area caratteristica spiega il modello 0. Si può rendere rigoroso anche il confronto numerico definendo l'area tramite $1/(-\log r)$, con rapporto in $[14.215187356233,15.559948873733]$ dalle celle razionali. Il confronto con $4$ usa il quadrato della variazione di passo canonica Wilson. L'incremento non richiede una transizione, e l'esempio perturbato non ne dimostra l'assenza. Per la soglia UV dichiarare il pianoro verificato e il carattere puntuale del limite. «Only when $\lambda b$ is large» non è una condizione necessaria dimostrata con criterio d'errore definito. In (A), presentare il seme più regolarità come via sufficiente, con il margine di CP′, e la regola con tutte le ipotesi del lemma, incluso il raccordo. Il seme direzionale $e<0.05$ è sufficiente con il cambio di scala, e non equivale alla richiesta su $\delta$ alla stessa taglia. Ridurre «weakest» a «a sufficient step rule» alle rr. 49 e 452, oppure limitarlo alla famiglia confrontata a r. 459. [Precedente referto sulla falsa equivalenza di scala](../review-middle-induction/README.md#L38) · [Ipotesi del lemma](../note-continuum-2026-v3/note.tex#L461)

5. **Rr. 467–469 e 509–511 | alta per il segno, media per la notazione | Prop. 3 e Prop. 4.** Definire $e_\phi$ al posto di $e'$ per evitare la lettura come derivata. La crescita illimitata riguarda un bump senza vincolo di monotonia. La 9.4 tratta il diverso caso crescente con raccordo esplicito, non dimostra crescita illimitata a soglia fissata. Precisare quali semi restano invariati. In 2D il risultato dimostrato riguarda serie complete, errore $O_\tau(1/\beta)$ e raffinamento $(A,\beta)\mapsto(4A,4\beta)$ a $\tau=A/\beta$. $e^\pm$ ed $e_\infty$ sono indefiniti nella nota. Il valore $\kappa=1/2$ è riportato come confronto a un loop nel filone. La perdita negativa sul raggio spostato è **numerica** sui nodi calcolati, come riconosce il referto, e va rimossa dalla proposizione. [Fonte 2D](../induction-rule/README.md#L152) · [Referto 2D](../review-middle-induction/README.md#L42)

6. **Rr. 77, 282, 441, 449, 513, 522, 524 e 567 | media | copertura e cronologia.** La prova per celle copre $[1.80,2]$ per $e(3)\le0.061199$, **certificato con ipotesi**, e il risultato aggiuntivo a coupling fissato è su $(1.80,2]$. Questo non è il seme direzionale $0.05$ né una copertura di tutti i nodi di un raggio. Conservare separatamente il ponte, i singoli certificati e le loro taglie. La soglia spettrale $0.1301$ richiede $s\ge20000$ e il gap vale per lati almeno $2s$. Il testo della v2 sul nodo isolato descrive soltanto la procedura OSA10. La previsione di costo oltre $2$ è una stima storica per pipeline e taglie specifiche. Per il confronto col pavimento usare $\log_{10}\beta_{\rm floor}-\log_{10}2$ se si aggiorna la base a $2$, oppure etichettare le cifre relative a $1.81$ come storiche. [Celle, condizioni e referto](../paper-new-2026-v2/paper.tex#L525) · [Soglia razionale](../paper-new-2026-v2/paper.tex#L273) · [Stima storica](../continuum-push/README.md#L363)

7. **R. 506 e `refs.bib`, voce `vanEnterShlosman2005` | media | precedente e voce bibliografica.** Ho aperto l'articolo pubblicato. Il Teorema 5 dimostra una transizione del primo ordine per azioni di placchetta a pozzo stretto, con potenza $p$ abbastanza grande e dimensione almeno tre. L'Eq. (5) esplicita il caso $U(1)$ con potenziale proporzionale a $-[(1+\cos\theta_p)/2]^p$. La prova usa positività per riflessione e stime a scacchiera, con non derivabilità dell'energia libera e coesistenza di stati con densità di energia diverse. È un precedente per cambi di regime con azione lineare nella temperatura inversa di una funzione di placchetta fissata. Non riguarda l'azione Wilson standard o il test quantitativo a volume finito. Il titolo nella bozza è quello della versione arXiv, da aggiornare a quello pubblicato. [Versione pubblicata, Eq. (5), Teorema 5 e bibliografia](https://pure.rug.nl/ws/files/2890625/2005CommMathPhysvEnter.pdf)

8. **Rr. 469, 493–506, 513 | media | priorità e rinvii.** Ricerca mirata su arXiv (obiettivo dicembre 2025–dicembre 2026, filtro e indicizzazione incompleti) e Hexagon con «weak coupling torus partition function», «flat connections», «lattice gauge reparametrization induction», «linear action reflection positivity» e «purity finite-size criterion». Ho confrontato le bibliografie di lavoro e i riferimenti pertinenti. S–A usa già gauge d'albero e olonomie piatte per l'asintotica del cubo. OSA15 usa costanti bilaterali esplicite su rettangoli. La Prop. 3, con la variante crescente discussa nel referto v2, e la stima di `monotonicity-cert/` precedono rispettivamente il no-go col bump e l'analisi dei punti centrali. Il calcolo del piano è l'usuale sviluppo in caratteri su un toro 2D. Il caso continuo 2D consultato illustra il precedente metodologico e ha un diverso peso. Brennecke tratta il termine principale $U(N)$ su scatole, con condizioni al bordo, e non fornisce queste stime bilaterali $SU(2)$ su tori fissati. La bibliografia di van Enter–Shlosman, rif. 35, conduce anche al precedente Potts gauge 4D sulla discontinuità della tensione di stringa. Il bootstrap di OpenAI, l'estensione di Grover, il criterio totale per rettangoli di rStation e il criterio direzionale di S–A sono precedenti a coupling fissato. I parametri termici e temporali lì usati non equivalgono al cambiamento del coupling Wilson nella regola. Nessun riscontro dello stesso test OSA15/17 nelle fonti aperte. **Priorità da verificare.** Il PDF pubblico Hexagon 2612.03348v2 non era accessibile via web e il sorgente locale è la base del controllo. Per OpenAI sono consultabili la scheda e i rinvii di Grover e rStation. S–A, albero · S–A, asintotica · S–A, criterio · [Asintotica locale](../monotonicity-cert/README.md#L70) · [Brennecke](https://arxiv.org/abs/2511.07297) · [Toro 2D ed espansione per rappresentazioni](https://arxiv.org/abs/hep-th/9304015) · [Grover](https://arxiv.org/pdf/2611.07400) · [rStation](https://rstation.ai/problems/yang_mills/papers/4) · [Scheda OpenAI](https://github.com/openai/math/tree/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026)

9. **Rr. 72, 504, 530–532, 564–567 e README v3 | media | revisioni e attribuzioni.** Distinguere autore del risultato, redattore e referee. Claude Opus ha famiglia diversa da Astra come referee dei risultati. RNC3 ha famiglia diversa da Claude Opus come referee del testo nuovo, e la stessa di Astra come revisore matematico. Il referto riguarda le aggiunte e i raccordi controllati. La variante $q=13$ va presentata come osservazione del referto precedente con rinvio oppure tolta dal riepilogo principale. La doppia frase di responsabilità è ridondante. Nel README mantenere lo stato di bozza e aggiornare lo stato di revisione dopo aver integrato le correzioni, con rinvii pubblici stabili a prove e referti. [Dichiarazione attuale](../note-continuum-2026-v3/note.tex#L529) · [README della bozza](../note-continuum-2026-v3/README.md)

10. **Rr. 452–455, 483–491, 513 e 515 | lieve | lingua e simboli.** Definire $P_Q$ come media di metà traccia per faccia e distinguere la pressione $P$ dell'introduzione. Uniformare $N$ e $n$ o esplicitare la taglia di integrazione. Nella 9.5 aggiungere $n=4$ e $t\in[20/9,25/11)$ al confronto con $(R_G)$. Esplicitare la misura di varianza e precisare che $T\ge0$ significa semidefinito, anche a $b=0$. Usare «The rule and the ultraviolet comparison» per la lettura e «rectangular slices with both sides …» per il risultato spettrale. I titoli «Proposition 3» e «Proposition 4» sono numeri della fonte e nel PDF diventano rispettivamente 9.3 e 9.6. Indicizzare via label e togliere il numero ripetuto dal titolo.

**Riproduzione.** [check.py](check.py) usa soltanto frazioni esatte e code esplicite per esponenziali e logaritmi. Le parentesi in [check.txt](check.txt) sono intervalli arrotondati verso l'esterno. Per le righe «upper bound» si legge l'estremo destro, per «lower bound» quello sinistro. Sono controlli **dimostrati** delle disuguaglianze aritmetiche, separati dalle ipotesi sui certificati Wilson.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B review-note-continuum-v3/check.py
```

## English version

**Verdict: ready with corrections, before deposit.** Proposition 9.4 reproduces the quantitative OSA15 statement, but should distinguish the two normalizations and document the seed. The action in Proposition 9.5 proves the stated result. Its abbreviated proof should identify the decoupled model, give the actual range of the increment and state the asymptotic result it uses. The no-go results establish the insufficiency of specified hypotheses on specified classes and leave the Wilson rule open.

**Checks performed.** I compared the v2→v3 diff, the source, bibliography, proposition numbering in the PDF and the draft README. I reconstructed Proposition 9.5 from the action in the note before consulting the referee reports for comparison. I checked the final deduction and constants of OSA15, read its finite-volume proof and compared both earlier reports. I read the cell hypotheses of hexagon:2612.03348v2 in the local source. This review covers the additions and the specified cross-references. I did not recompute the matrix rows, Wilson certificates, Lean, the $q=13$ variant or the theorems of the external sources. [Note](../note-continuum-2026-v3/note.tex#L451) · [PDF](../note-continuum-2026-v3/note.pdf) · [OSA15](../osare-astra-15/README.md#L5) · [ROA15](../review-osare-astra-15/README.md) · [OSA17](../osare-astra-17/README.md#L5) · [ROA17](../review-osare-astra-17/README.md) · [Cells and hypotheses](../paper-new-2026-v2/paper.tex#L525)

The numbered corrections below include paste-ready English LaTeX. Lines refer to the v3 source unless noted.

### 1. Lines 474–480 | medium | Proposition 9.4, source and normalization

The window is $n=4$, $1.76<\beta\le1.80$, or $t\in[20/9,25/11)$. OSA15 proves $\exp e(8;b)\ge b/C$ and $3^{10}C<B=10^{28000}$. A mollified ramp rising from $2.5$ to $3$, flat up to $4$, then decreasing with slope $-1/2$ to zero gives $\phi(2\beta)\ge B$ and rejoins the identity by $5B$. Thus $e_\phi(8;2\beta)>10$ is **proved**. F1 and Lemma A′ give $e(4)\le\Delta(4)$ and $e(8)\le56\Delta(4)$. The stated constant uses the valid weaker factor $64$. The seed is **certified with hypotheses (H2)–(H5)**. Its ceiling $0.0449$ rounds up the cell $I_3$ bound $0.044888407760$. With $h=0$ the model agrees with Wilson in the same normalization on both tails. With $h''=6|\phi''|$ the log partition functions are convex and the absolute difference on the tails is extensive and affine. The construction covers a prescribed matching cutoff $\beta_0\ge5B$. The lower floor quoted for the alternative draft lies outside this check. A floor of an S–A route and a valid UV estimate with a specified threshold are distinct. [OSA15, deduction and variants](../osare-astra-15/README.md#L56) · [Cell and status](../paper-new-2026/paper.tex#L488) · [Hypotheses](../paper-new-2026/paper.tex#L119)

**Replace the sentence starting “If moreover” and the status line, keeping the proposition delimiters.**

~~~latex
If moreover $\Delta(4;\beta)\le0.0449$ throughout this window, then
$e_\phi(4;\beta)<0.05$ and $G_\phi(8,\beta)>4454/625$,
where $G_\phi(s,\beta)=e_\phi(s;2\beta)-e_\phi(s;\beta)$.
Thus both the threshold trap and $(R_G)$ fail at the step from the seed.
These defect bounds hold also after multiplication of the weight by
$\exp(Vh(\beta))$, where $V$ is the number of sites and
$h''=6|\phi''|$. This normalization makes $\log Z$ convex.
On both tails the normalized measures and balanced defects agree with
Wilson; in the convex normalization the absolute log partition function
can differ by an extensive affine term.

% Place the following after \end{proposition}.
\status{\proved\ for $e_\phi(8;2\beta)>10$ and for the implication
from the seed; the seed is \cert\ under (H2)--(H5) of
\cite{Francescato2026v2}, Theorem~8.2 and its cell data on
$I_3=(1.76,1.80]$}{OSA15, checked by Claude Opus with corrections.
The proof uses explicit finite-volume bounds and allows exact matching
of the normalized law above any prescribed $\beta_0\ge5\cdot10^{28000}$.
It gives no decision for matching imposed at the much lower floor
quoted for the alternative draft in Section~\ref{sec:gapmap}.
The reparametrization is smooth; linearity, analyticity in the nominal
coupling and the Wilson slope bounds are outside the inputs preserved.}
~~~

### 2. Lines 483–503 | high | Proposition 9.5, model, planes and increment

The action specifies the model once probability Haar and $E=\sum_pE_p$ are stated. Cubic symmetry permutes axes and finite factors simultaneously. The plaquette energy has a unique minimum, while flat torus configurations have free holonomies. Nonnegative character coefficients of the central weight follow from closure under products and exponentiation. The product of positive spatial-link kernels is restricted by the Haar projector and sandwiched by the spatial weight. Its finite trace follows from the kernel value at the identity, where the coefficients sum with their multiplicities. The same integration gives $\operatorname{Tr}T^L$ for $L=1,2$ with periodic identifications. Bond reflections use the positive kernels and site reflections use conditioning. The plane formula and counts give $e_0$. The stated ceiling $0.4112$ and floor $0.936$ are valid loose bounds. The phrase “to about $0.45$” misstates the range. The **proved** interval for $32H(r(2\beta)^{128})$ is $[0.449398561494,1.297580435338]$. The stated lower bound $0.447477$ holds for $G$. The independent calculation yields $G>0.449274965302$, with perturbation cost $<0.000123596192$.

**Replace the proof opening through the discussion of the increment, then append block 3.**

~~~latex
Use independent probability Haar on each oriented link, with the reverse
link its inverse. Put $q=32$, $d=q-1$, $c=7/4$, $\lambda=q^{-6}$ and
$\epsilon=2\lambda$. A link takes values in $SU(2)\times(\mathbb Z/q)^3$.
For a plaquette normal to axis $i$, let $u$ be half the trace of the
$SU(2)$ curvature and $z$ its finite curvature. Set $E=\sum_p E_p$ with
\[
E_p=c(1-\mathbf1_{z_i=0})+\lambda[2-\mathbf1_{z=0}(1+u)] .
\]
Cubic symmetries permute the finite factors with the axes. The minimum
of $E_p$ occurs precisely at identity curvature. The two indicators
are averages of characters, and $1+u$ is of positive type. Closure under
products and the exponential series gives a central plaquette weight
of positive type. In each time direction, take the product of the
positive link convolution kernels, project onto the gauge-invariant
slice space by Haar averaging, and multiply by the square root of the
spatial weight on either side. The product commutes with the projection.
The resulting transfer operator $T$ is positive semidefinite and trace
class. The periodic integral is $\operatorname{Tr}T^L$ at time length
$L$, with periodic identifications also at $L=1,2$. Bond-plane reflection
positivity follows by contracting the two halves with the positive
kernels, and site-plane positivity by conditioning on the slice fields.
In particular $(\operatorname{Tr}T^s)^2\ge\operatorname{Tr}T^{2s}$.

Write a subscript $0$ for the model at $\lambda=0$. Each active finite
component then lives in independent coordinate planes. Their Haar
plaquette curvatures are uniform subject to zero total curvature in
$\mathbb Z/q$; the shifts generated by links span the zero-sum subspace,
as can be seen using a dual spanning tree. Projection onto zero sum
with the $q$ characters gives the area-$A$ partition function
$m^A(1+dr^A)$, where $m=(1+d e^{-cb})/q$ and
$r=(e^{cb}-1)/(e^{cb}+d)$. In the directional defect the planes normal
to the short side cancel, and the other two orientations supply $2s$
planes each. Hence, with $H(x)=2\log(1+dx)-\log(1+dx^2)$,
\[
e_0(s;b)=4sH(r^{2s^2}),\qquad
\Delta_0(s;b)=24s\log(1+dr^{s^2})-6s\log(1+dr^{4s^2}).
\]
For a box with $M$ plaquettes, $-bM\epsilon\le F-F_0\le0$, where
$F=\log Z$. In either balanced defect this bounds the absolute error
by $bM_s\epsilon$, with $M_s=24s^3$, the number of plaquettes in
the larger box. The increment at $s=8$ therefore incurs an error of
at most $3\beta M_8\epsilon<1.3\cdot10^{-4}$.
On the stated window, $0.3934\le r(\beta)\le0.4111$ and
$0.93656<r(2\beta)<0.94441$. The inequalities
$t-t^2/2\le\log(1+t)\le t$ and the monotonicity of $H$ verify
the initial ceilings. At $s=8$, $r(\beta)^{128}<10^{-49}$ and
$0.00022733<r(2\beta)^{128}<0.00066093$. Keeping the tighter
endpoint bounds from the rational exponential and logarithm estimates
in the accompanying check gives $0.44939<32H(r(2\beta)^{128})<1.29759$.
Together with the perturbation bound this proves the claimed loss.
~~~

### 3. Line 502 | high | Proposition 9.5, global estimates and asymptotics

The bounds hold for every positive integer $s$ and $b\ge0$, with real analytic extension at zero. Conditioning the plane on zero curvature sum gives $F_0''/M\le K=qc^2/4$ for $M$ plaquettes. The sign of $F-F_0$ bounds the comparison of normalized derivatives by $0.002$ using secants of step $10^{-4}$ on $[0,4]$. Near zero the left secant of step $b$ costs at most $Kb/2+\epsilon$. At zero the difference of the Haar means suffices. The formula below makes $p_A$ increasing in $A$. For $r\ge1/6$ use $p\le5/6$. For $r<1/6$ use $p\le1$ and maximize the remaining fraction at $A=2$ and $r=1/6$. This yields $|e'|/M_s<1$. After $b=4$ the mean normalized energy decreases and is below $0.06$ in both boxes, so their difference is bounded in absolute value by $0.06$. Positivity gives $e\ge0$, and $e(s;0)=0$ yields the integrated bound. On the box with $M=324$, for $b\le4$ the density relative to the reference model is at most $(1-4M\epsilon)^{-1}$. Center $E_0$ at its old mean and the perturbation at the midpoint of its range, then use $(u+v)^2\le3u^2/2+3v^2$. For $b\ge4$, use $E^2\le(c+\epsilon)ME$. Both bounds are below $110^2$, **proved**.

For the fixed-volume limit, the finite flat count and its cancellation are independent of shape. I checked the Wilson equivalent on fixed rectangles with sides $\ge3$ from the local proof. After tree gauge fixing, $2v-2$ curvatures serve as triangular Haar coordinates in addition to three axial holonomies. On the regular flat locus the energy controls the chosen curvatures and three commutators via the fundamental rectangular surfaces, giving a positive normal Hessian. The curvatures supply $6v-6$ normal variables and the alignment of the holonomies another four. Near central triples, if $r_*$ is the maximum norm of the imaginary parts, the largest vector contributes $O(r_*^2dr_*)$, the two longitudinal variables $O(r_*^2)$ and the four transverse integrals $O_T(b^{-2}r_*^{-4})$. Including $O_T(b^{-3v+3})$ from the curvatures, the rescaled contribution from $r_*<\eta$ is $O_T(\eta)$. Thus the regular Gaussian limit is finite and positive with power $3v-1$. The draft leaves both this power and $q^{6-6v}$ implicit. Use a stable reference to the proof of the equivalent or include the lemma and its proof. [Local proof, including the central triples](../osare-astra-17/README.md#L89)

**Append inside the proof.**

~~~latex
For the global bounds, $0\le E\le(c+\epsilon)M$ gives real
analyticity of $F$ at finite volume, with $F'=-\langle E\rangle$ and
$F''=\operatorname{Var}_b(E)$. In the reference model, the zero-sum
constraint on each plane has probability at least $1/q$ under the
tilted independent plaquette law. Centering at the unconditional
mean and using independence between planes gives $F_0''/M\le K=qc^2/4$.
For $h=10^{-4}$, convex secants and $F-F_0\in[-bM\epsilon,0]$
give $|F'-F_0'|/M\le Kh/2+(4+h)\epsilon/h<0.002$ on $[h,4]$.
For $0<b<h$ use a left secant of length $b$, and at zero compare
Haar means. The reference probability of a nonzero curvature in a
plane of area $A$ is
\[
p_A=p\frac{1-r^{A-1}}{1+dr^A},\qquad p=d(1-r)/q .
\]
It increases with $A$, and $p-p_A\le5/6$ for $A\ge2$ by separating
$r\ge1/6$ from $r\le1/6$. Thus $e_0'/M_s=(2c/3)
(p_{4s^2}-p_{2s^2})$ lies in $[0,(2c/3)(5/6)]$. The two derivative
errors leave $|e'|/M_s<1$. For $b\ge4$, $-F'/M$ is decreasing
and is bounded by $cd/(e^{4c}+d)+0.002<0.06$ at $b=4$.
This also gives $|e'|<M_s$ there. Integrate from $e(s;0)=0$.

On $3\times6\times6$, $M=324$. For $b\le4$, the density with
respect to the reference law is at most $(1-4M\epsilon)^{-1}$.
Centering $E_0$ at its reference mean and the perturbation at the
midpoint of its range gives
\[
\operatorname{Var}_b(E)\le
\frac{3KM}{2(1-4M\epsilon)}+\frac34(M\epsilon)^2<110^2 .
\]
For $b\ge4$, $\langle E^2\rangle\le(c+\epsilon)M\langle E\rangle
<0.06(c+\epsilon)M^2<110^2$.

For a fixed torus of $v$ sites with sides at least three, use the
Wilson equivalent $Z_W(b)\sim A_T b^{-(3v-1)}$ in the normalization
$E_W=\sum_p(1-u)$, with $0<A_T<\infty$ (OSA17, Section~5).
Each finite component has $q^{v-1}$ tree assignments and $q^3$ flat
holonomy assignments among $q^{3v}$ link assignments. On the resulting
flat event for all three components, $E=\lambda E_W$;
off that event the energy is at least $2\lambda$. Consequently
\[
 Z(b)=q^{6-6v}Z_W(\lambda b)+O(e^{-2\lambda b}),\qquad
 Z(b)/Z_W(b)\sim q^{6-6v}\lambda^{1-3v}=q^{12v}.
\]
The volume term in the logarithm cancels in $e$. This proves the
pointwise limit at each fixed $s\ge3$.
~~~

### 4. Lines 49, 77, 471, 506, 515, 522 | high | logical scope

“Quantitative information … is needed” and “must enter” are interpretations. The proved conclusions are non-implications for the specified packages of premises. Rapid growth of the characteristic area explains the reference model. With area defined by $1/(-\log r)$, the ratio is rigorously in $[14.215187356233,15.559948873733]$ from rational cells. The factor $4$ is the square of the change in canonical Wilson lattice spacing. The reference increment needs no transition, and the coupled model does not establish absence of a transition. State the checked plateau and pointwise nature of the limit. “Only when $\lambda b$ is large” does not establish a necessary condition at a defined accuracy. Present the ray seed and regularity as sufficient in (A), with the CP′ margin and every hypothesis of the induction lemma, including the junction. The directional seed $e<0.05$ is sufficient with the change in size and is not equivalent to the $\delta$ condition at the same size. Change “weakest” to “a sufficient step rule” in lines 49 and 452, or limit it to the family compared in line 459. [Earlier review of the scale interpretation](../review-middle-induction/README.md#L38) · [Lemma hypotheses](../note-continuum-2026-v3/note.tex#L461)

**Abstract parenthesis.**

~~~latex
(the counterexamples exclude deductions of the step rule from the
specified reparametrization-invariant inputs, or from the stated
combination of reflection positivity, linear coupling dependence,
finite-volume regularity, seed ceilings and pointwise asymptotics)
~~~

**Version changes and transition into the two propositions.**

~~~latex
The added propositions delimit two sets of inputs for a proof of
$(R_G)$. Proposition~\ref{prop:nogo15} uses the normalized Wilson law
at a reparametrized coupling and fixes both ends of that
reparametrization. Proposition~\ref{prop:nogo17} uses a different local
gauge action with linear coupling dependence.
~~~

**Replace the scope paragraph, adding the historical sentence from block 7 if desired.**

~~~latex
\noindent\textbf{Scope of the counterexamples.}
Propositions~\ref{prop:nogo} and~\ref{prop:nogo15} exclude a deduction
from the stated fixed-coupling inputs invariant under reparametrization,
even with convexity of the log partition functions after the
specified extensive correction. Proposition~\ref{prop:nogo17} excludes a deduction
from the joint assumptions of local reflection positivity, linear
coupling dependence, real analyticity and convexity of finite-volume
log partition functions, the stated Lipschitz and variance estimates,
the stated seed ceilings and fixed-volume agreement of the directional
defect in the limit of infinite coupling. The reference planes have
characteristic area $1/(-\log r)$, which grows by a factor between 14
and 16 across the coupling step; this explains the large loss in this
example. The perturbing coupling is $\lambda\beta<2\cdot10^{-9}$ in the
seed window. In the full example $e(8;b)\ge108.6$ for $6\le b\le10^5$,
despite the pointwise limiting agreement of the defects. The Wilson
rule remains open. Arguments can use further inputs, for example the
specific Wilson plaquette weight, exact seed values, one plaquette
function shared by all orientations, or a quantitative ultraviolet
estimate with a size range and a threshold.
~~~

**Replace “Reading”.**

~~~latex
\noindent\textbf{The rule and the ultraviolet comparison.}
The step rule is sufficient for the induction in
Lemma~\ref{lem:rule} under its seed and domain hypotheses. The
ultraviolet comparison cited in Section~\ref{sec:uvpert} concerns
admitted sequences and a summable tail for a cubic observable. An
application to this induction requires a comparison for its directional
defect, its steps and the junction to the ultraviolet range. The
counterexamples exclude the specified sets of inputs. Quantitative
control of the scale is one possible route to a Wilson estimate.
~~~

**Replace the opening of (A) up to “What exists”.**

~~~latex
A sufficient route is a seed $\delta(N^3;N/t_*)\le\eta<1/160$
on the relevant ray, together with $(B_K)$ and the margin in
Theorem~\ref{thm:CPp}. A seed on the band as in (S) gives the other
route of Corollary~\ref{cor:band}. A directional seed can be used via
the change of size in Section~\ref{sec:rank2}. The step rule $(R_G)$
gives an induction under the initial intervals, coverage and
junction requirements of Lemma~\ref{lem:rule}. The no-go results show
that the specified invariant or structural inputs do not suffice to
establish this rule for their respective classes of models.
~~~

### 5. Lines 467–469 and 509–511 | high for the sign, medium for notation | Propositions 3 and 4

Define $e_\phi$ in place of $e'$ to avoid the derivative reading. Unbounded growth concerns a bump without a monotonicity requirement. Proposition 9.4 addresses a monotone bump with explicit matching and does not prove unbounded growth at a fixed cutoff. State which seeds persist. The proved 2D result concerns complete sums, an $O_\tau(1/\beta)$ error and the step $(A,\beta)\mapsto(4A,4\beta)$ at fixed $\tau=A/\beta$. The draft leaves $e^\pm$ and $e_\infty$ undefined. The source reports $\kappa=1/2$ in its one-loop comparison. Negative shifted-ray loss is **numerical** on computed nodes, as the earlier review records, and belongs outside the proposition. [2D source](../induction-rule/README.md#L152) · [2D review](../review-middle-induction/README.md#L42)

~~~latex
Write $e_\phi(s;\beta)=e(s;\phi(\beta))$ and choose the bump around
the target coupling $2\beta$, away from the initial seed at $\beta$.
Then $e_\phi(2n;2\beta)$ becomes arbitrarily large as $B$ increases
in this construction. The monotone construction with a specified
matching cutoff is treated in Proposition~\ref{prop:nogo15}.
~~~

**Replace the statement of 9.6 and its numerical status text.**

~~~latex
For two-dimensional Wilson $SU(2)$ let $S_A=\sum_{\nu\ge1}u_\nu^A$
with $u_\nu=I_\nu(\beta)/I_1(\beta)$, and
$e_2=2\log S_A-\log S_{2A}$. Let $S_A^\pm$ be the lower and upper
sums obtained from the two-sided Riccati bounds on $-\log u_\nu$,
and set $e^\pm=2\log S_A^\pm-\log S_{2A}^{\mp}$.
The limit profile $e_\infty(\tau)$ uses
$S_\infty(\tau)=\sum_{\nu\ge1}\exp[-\tau(\nu^2-1)/2]$ in the same
logarithmic difference at $\tau$ and $2\tau$. For fixed
$\tau=A/\beta>0$ the full series satisfy
$|e^\pm(A,\beta)-e_\infty(\tau)|\le C(\tau)\tau/\beta$.
In particular $e_2(4A;4\beta)\le e_2(A;\beta)+R(A,\beta)$ with
$R=e^+(4A,4\beta)-e^-(A,\beta)=O_\tau(1/\beta)$.

% Place the following after the proposition.
The computed values are numerical, including the comparison with the
one-loop choice $\kappa=1/2$ and the negative loss observed at the
sampled nodes of the shifted step $\beta\mapsto4\beta-3/2$.
~~~

### 6. Lines 77, 282, 441, 449, 513, 522, 524 and 567 | medium | coverage and chronology

The cell proof covers $[1.80,2]$ for $e(3)\le0.061199$, **certified with hypotheses**, and adds fixed-coupling results on $(1.80,2]$. It supplies neither the directional ceiling $0.05$ nor all the nodes of a ray. Preserve the bridge and individual certificates as separate results, with their scales. The spectral threshold $0.1301$ requires $s\ge20000$ and the resulting gap is for sides at least $2s$. The isolated-node description applies to the OSA10 procedure alone. The projected cost beyond $2$ is a historical estimate for specific sizes and pipelines. When updating the comparison base to $2$, use $\log_{10}\beta_{\rm floor}-\log_{10}2$ or identify the figures relative to $1.81$ as historical. [Cells, conditions and review](../paper-new-2026-v2/paper.tex#L525) · [Rational threshold](../paper-new-2026-v2/paper.tex#L273) · [Historical estimate](../continuum-push/README.md#L363)

**Section 6 node description and (A) data summary.**

~~~latex
The OSA10 computations are pointwise. At $\beta=2$ they give
$e(3;2)\le0.055111183994$ and, after the change of size,
$e(5;2)\le0.033876918202<0.05$, the node $(5;2)$ on $t_*=5/2$.
The later cell computation in \cite{Francescato2026new} gives
$e(3;\beta)\le0.061199$ throughout $[1.80,2]$ under its stated
certificate hypotheses. The bridge to $1.80725$, the pointwise ray
bounds and the cell computation use different observables or targets.
The later nodes $(6;2.4)$, $(7;2.8)$ and $(8;3.2)$ on this ray
remain outside these certificates.
~~~

**Table at line 441 and replacement opening for the comparison at line 449.**

~~~latex
Fixed-coupling seed coverage & $(0,1.80]$ and $(1.80,2]$ &
\cite{Francescato2026v2,Francescato2026new}; \cert\ under the
respective hypotheses. For ray bounds see Section~\ref{sec:cseed}\\

% Prose following the table.
The later fixed-coupling certificates reach $\beta=2$. The
quoted Sussman--Alp\"oge floors refer to the conditions of specific
renormalisation paths; the logarithmic separation from $\beta=2$
is the quoted floor in $\log_{10}\beta$ minus $\log_{10}2$.
~~~

**Spectral criterion pointer and route (B) opening.**

~~~latex
The fixed-coupling spectral criterion of \cite{Francescato2026new}
gives a gap on rectangular slices with both sides at least $2s$
from an admissible seed at side $s$. For example, $e(s)\le0.1301$
is sufficient for $s\ge20000$ under the structural hypotheses.
At $\beta=2$ the node certificate gives a gap above $0.427936$
on slices with both sides at least six. These are fixed-coupling
applications.

\paragraph{(B) A cutoff seed with a quantitative ultraviolet tail.}
This route requires a certified cutoff with
$x_J(t)+E_J<\theta_L=(L-1)^3/160$, where
$x_J=D_L(N_J,\beta_J)$, and an explicit tail bound
$E_J=\sum_{j\ge J}\varepsilon_j$ for that cutoff, observable and
sequence. The fixed-coupling band through $\beta=2$ supplies a
different seed ceiling. The cost estimates in
\texttt{continuum-push/}, Section~2, are historical projections for
particular implementations and sizes. The coupling range attainable
with further development remains to be determined.
~~~

Use the route (B) opening in place of the old text through “one cutoff decides” and end that paragraph with the existing discussion of its UV inputs, omitting the final “either … or route A” sentence.

### 7. Line 506 and the van Enter–Shlosman BibTeX entry | medium | historical scope and bibliographic record

I opened the published paper. Theorem 5 proves a first-order transition for narrow-well plaquette actions with sufficiently large power $p$ in dimension at least three. Eq. (5) spells out the $U(1)$ case with potential proportional to $-[(1+\cos\theta_p)/2]^p$. The proof uses reflection positivity and chessboard estimates and yields nondifferentiability of the free energy and Gibbs states with different energy densities. It is precedent for a change of regime with inverse temperature multiplying a fixed plaquette potential. It addresses neither the standard Wilson action nor the finite-volume quantitative test. The draft uses the arXiv title instead of the published title. [Published paper, Eq. (5), Theorem 5 and references](https://pure.rug.nl/ws/files/2890625/2005CommMathPhysvEnter.pdf)

~~~latex
For comparison, van Enter and Shlosman \cite[Eq.~(5), Theorem~5]{vanEnterShlosman2005}
prove thermodynamic first-order transitions in dimension at least
three for sufficiently nonlinear narrow-well plaquette potentials,
including the $U(1)$ interaction proportional to
$-[(1+\cos\theta_p)/2]^p$ at large $p$. Their result concerns phase
coexistence for those actions. The loss tested here is a finite-volume
difference across a prescribed coupling step.
~~~

~~~bibtex
@article{vanEnterShlosman2005,
  author = {van Enter, Aernout C. D. and Shlosman, Senya B.},
  title = {Provable First-Order Transitions for Nonlinear Vector and
           Gauge Models with Continuous Symmetries},
  journal = {Communications in Mathematical Physics},
  volume = {255},
  pages = {21--32},
  year = {2005},
  doi = {10.1007/s00220-004-1286-1}
}
~~~

### 8. Lines 469, 493–506, 513 | medium | priority and references

I searched arXiv (target December 2025–December 2026, incomplete date filtering and indexing) and Hexagon with “weak coupling torus partition function”, “flat connections”, “lattice gauge reparametrization induction”, “linear action reflection positivity” and “purity finite-size criterion”. I compared the project bibliographies and relevant references. S–A already use tree gauge and flat holonomies for cube asymptotics. OSA15 uses explicit two-sided constants on rectangles. Proposition 3, with the monotone variant discussed in the v2 review, and the local estimate in the monotonicity certificate precede the bump and the analysis of central triples, respectively. The plane calculation is the usual 2D torus character expansion. The 2D continuum example consulted is a methodological antecedent with a different weight. Brennecke studies the leading $U(N)$ free energy in boxes with boundary conditions and does not supply these bilateral fixed-torus $SU(2)$ bounds. Reference 35 of van Enter–Shlosman also leads to the 4D Potts gauge precedent on discontinuity of string tension. The OpenAI bootstrap, Grover’s extension, the rStation total criterion for rectangles and the S–A directional criterion are fixed-coupling precedents. Their time or thermal parameters are different from changing the Wilson coupling in this rule. I found no matching OSA15/17 test in the opened sources. **Priority remains to be verified.** Public Hexagon 2612.03348v2 was unavailable through the web tool, so the local source supports the comparison. For OpenAI, the listing and the references in Grover and rStation are available. S–A, tree gauge · S–A, asymptotics · S–A, criterion · [Local asymptotics](../monotonicity-cert/README.md#L70) · [Brennecke](https://arxiv.org/abs/2511.07297) · [2D torus and representation expansion](https://arxiv.org/abs/hep-th/9304015) · [Grover](https://arxiv.org/pdf/2611.07400) · [rStation](https://rstation.ai/problems/yang_mills/papers/4) · [OpenAI listing](https://github.com/openai/math/tree/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026)

**Add to the spectral pointer and the counterexample discussion, respectively. Use the already defined bibliography keys in the later article.**

~~~latex
The fixed-coupling purity bootstrap comes from
\cite{OpenAIHaldane2026}; Grover extends it to higher-dimensional
hypercubes \cite{Grover2026}. For rectangular slices, compare the
total-purity criterion of \cite{ClaudeOspina2026} and the directional
criterion of \cite[Theorem~BH]{SussmanAlpoge2026}.
The coupling-step obstructions concern a separate implication.

The construction in Proposition~\ref{prop:nogo15} quantifies the
reparametrization argument of Proposition~\ref{prop:nogo} with
explicit rectangular partition-function bounds and a prescribed
matching cutoff. The plane computation in Proposition~\ref{prop:nogo17}
uses the two-dimensional torus character expansion. The combination
of the plane loss and the fixed-volume Wilson comparison is the
feature used for the stated coupling-step counterexample.
~~~

### 9. Lines 72, 504, 530–532, 564–567 and the v3 README | medium | review and attribution

Distinguish result producer, writer and reviewer. Claude Opus is a different-family referee of the results by Astra. RNC3 is a different-family referee of the additions drafted by Claude Opus and shares the GPT family with Astra as an additional mathematical reviewer. This review covers the additions and checked cross-references. Put the $q=13$ variant in an attributed remark with a reference, or remove it from the main summary. The repeated responsibility sentence is redundant. Keep draft status and update the README to record review after corrections are applied, with stable public references to the proofs and reports. [Current declaration](../note-continuum-2026-v3/note.tex#L529) · [Draft README](../note-continuum-2026-v3/README.md)

~~~latex
% Replace the 9.5 status line. The q=13 variant can be cited separately.
\status{\proved}{GPT Astra supplied the construction; Claude Opus
checked it in \texttt{review-osare-astra-17/}, with corrections.
RNC3 checked the reconstruction, arithmetic and scope in the v3 draft.}

% Attribution paragraph.
GPT Astra supplied the two constructions, which Claude Opus checked
in their original records and then adapted for this draft. RNC3,
a GPT model review, independently checked the v3 additions and the
specified cross-references, including the reconstruction and
arithmetic of Proposition~\ref{prop:nogo17}. This is a different-family
review of the additions drafted by Claude Opus. The mathematical
reviewer shares the GPT family with Astra. The review does not certify
the Wilson matrix rows or constitute a review of the full manuscript.

% Replace the corresponding last column of each review-table row.
% 9.4
Claude Opus: correct with corrections. RNC3: statement, seed
provenance and deduction checked against OSA15.\\
% 9.5
Claude Opus: correct with corrections. RNC3: construction and
arithmetic checked independently; corrections to proof text and scope.\\
% Spectral criterion
Claude Opus: correct with editorial corrections; Lean checks the
indicated implications. See also \cite{Francescato2026new} for the
fixed-coupling cell results and their separate review status.\\
~~~

### 10. Lines 452–455, 483–491, 513 and 515 | minor | language and symbols

Define $P_Q$ as the mean half-trace per plaquette and distinguish the pressure $P$ of the introduction. Use consistent $N,n$ or specify the size in the integral. Add $n=4$ and $t\in[20/9,25/11)$ for the comparison of Proposition 9.5 with $(R_G)$. Specify the variance law and that $T\ge0$ is semidefinite, including at $b=0$. Use “The rule and the ultraviolet comparison” for the reading and “rectangular slices with both sides …” for the spectral result. “Proposition 3” and “Proposition 4” are source numbers and appear in the PDF as 9.3 and 9.6. Refer by label and remove the repeated number from the title.

~~~latex
Let $P_Q(b)$ be the Wilson expectation of the half-trace averaged
over the plaquettes of the box $Q$. For any size $s$, the rectangular
box has $12s^3$ plaquettes and the cube has $24s^3$, giving
\[
G(s,\beta)=24s^3\int_\beta^{2\beta}
[P_{s\times2s\times2s}(b)-P_{(2s)^3}(b)]\,db .
\]
The induction step from $n$ uses $s=2n$.

% In Proposition 9.5, before the displayed bounds on the window:
Here $\operatorname{Var}_{3\times6\times6,b}$ is taken in the
normalized Gibbs law at coupling $b$. For the step from $n=4$,
the window $1.76<\beta\le1.80$ corresponds to
$t\in[20/9,25/11)$.
~~~

**Reproduction.** [check.py](check.py) uses exact fractions and explicit exponential and logarithmic tails. Brackets in [check.txt](check.txt) are rounded outward. Use the right endpoint for an “upper bound” and the left endpoint for a “lower bound”. These arithmetic inequalities are **proved**, independently of the Wilson certificate assumptions.

~~~bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B review-note-continuum-v3/check.py
~~~
