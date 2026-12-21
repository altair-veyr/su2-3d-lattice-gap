# OSA15 · Monotonia del coupling e regola di induzione

**Rivisto da Claude Opus 5.5 ([`review-osare-astra-15/`](../review-osare-astra-15/README.md)): corretto con correzioni; le 9 correzioni sono applicate qui (21 dic 2026, coordinatore).** Nessuna cambia i numeri dell'enunciato. [D] dimostrato, [cert] certificato con ipotesi. Scelta (b).

### Enunciato

[D] Esiste un diffeomorfismo crescente liscio del semiasse positivo con

$$B=10^{28000},\quad \phi(x)\ge x,\quad \phi'(x)\ge 1/2,\quad
\phi(x)=x\quad(x\le2\ \text{or}\ x\ge5B).$$

Per Wilson SU(2) 3D periodico valutato a $\phi(\beta)$, pongo $e_\phi(s;\beta)=e(s;\phi(\beta))$, $e(s;b)=2\log Z_b(s,2s,2s)-\log Z_b(2s,2s,2s)$. Su **tutta** la finestra

$$n=4,\qquad 1.76<\beta\le1.80,\qquad t=n/\beta\in[20/9,25/11)$$

si ha $e_\phi(8;2\beta)>10$ (il referee ottiene anzi $>5527$) **[D], senza ipotesi**. Assumendo inoltre il seme cubico $\Delta(4;\beta)\le0.0449$, **[D] dato il seme [cert] (H2)–(H5)**:

$$e_\phi(4;\beta)<0.05,\qquad G_\phi(8,\beta)=e_\phi(8;2\beta)-e_\phi(8;\beta)>4454/625>0.0228094.$$

Quindi falliscono sia la trappola sia $(R_G)$ al passo dal seme. [cert] Il seme è l'unico input computazionale esterno alla prova, dalle celle $I_3$ del [paper, rr. 487–491](../paper-new-2026/paper.tex#L487), con le ipotesi (H2)–(H5) di v2 [richiamate qui](../paper-new-2026/paper.tex#L119), assunte in blocco e non riverificate. Uso una banda già certificata, senza interpolare nodi. **Due varianti.** Il modello che coincide esattamente con Wilson per $\beta\ge5B$ e il modello reso convesso aggiungendo $vh(\beta)$ (fine dell'Applicazione) sono due varianti diverse: nelle code il log $Z$ assoluto differisce di $v$ per una funzione affine, e coincidono solo le misure normalizzate e le grandezze bilanciate (difetti, $e$, $G$). L'enunciato vale per entrambe.

### Prova [D] · Stima di volume finito

Su un toro rettangolare di lati interi almeno 3 siano $v$ il volume e $A$ la massima area di una faccia. Uso Haar di probabilità, quaternioni unitari, distanza euclidea in quattro dimensioni e $Z_b=\int e^{-bE}$ con $E=\frac12\sum_p|1-U_p|^2$. Per $b\ge1$, $k=2v-2$, dimostro

$$\frac{1}{256^2\,64^k\,3^{3v}}\le b^{3v-1}Z_b\le 100 A^2\,4^k.$$

L'ipotesi $b\ge1$ serve solo nel minorante ($a\le1/2$: massa della palla $\ge a^3/8$ e corda della calotta $\le2$). Il maggiorante vale per ogni $b>0$, con costante effettiva $24A^2\,4^k$ (il $100$ è lasco).

**Coordinate.** Fisso a identità i link non avvolgenti in direzione 1 ovunque, in 2 sul piano $x_1=0$, in 3 sulla retta $x_1=x_2=0$. È un albero ricoprente. Condizionando sui link dell'albero, la trasformazione di gauge dalla radice moltiplica gli altri link a sinistra e destra per costanti, preservando Haar prodotto. Restano $k+3$ variabili, fra cui i tre link di ritorno sugli assi $H_i$, olonomie basate nell'origine.

Per il maggiorante si possono sostituire i $k$ link residui con altrettante placchette distinte, conservando Haar prodotto. Ecco l'ordine di ricostruzione.

1. Sul piano $x_1=0$ propago tutti i link 3 dalla retta iniziale lungo 2 con facce 23 senza ritorno in 2. Ricostruisco poi i ritorni 2 partendo da $H_2$ lungo 3 con facce 23 di ritorno in 2, senza ritorno in 3.
2. Propago tutti i link 2 e 3 dal piano lungo 1 con facce 12 e 13 senza ritorno in 1.
3. Propago i ritorni 1 da $H_1$ lungo un albero del piano trasverso con le facce di ritorno in 1 corrispondenti agli archi dell'albero.

Ogni faccia introduce un solo link ignoto, eventualmente invertito, fra fattori già noti. Questo prova l'asserzione per invarianza di Haar.

**Maggiorante.** Spendo metà dell'azione sulle facce selezionate. Per distanza cordale $u$ dall'identità la densità di Haar è $(2/\pi)u^2\sqrt{1-u^2/4}$ su $[0,2]$ (coordinate polari su $S^3$, $u=2\sin(\theta/2)$). Ogni integrale è quindi al più $\int_0^\infty(2/\pi)u^2e^{-bu^2/4}du=4b^{-3/2}/\sqrt\pi$.

Per l'altra metà pongo $x_i=\operatorname{Im}H_i$. Il bordo del rettangolo fondamentale $ij$ ha olonomia commutatore, prodotto di facce coniugate (aggiungere le celle riga per riga cancellando i lati comuni prima dell'identificazione periodica). La distanza da 1 è $|H_iH_j-H_jH_i|=2|x_i\times x_j|$. Per disuguaglianza triangolare bi-invariante e Cauchy, sommando sui tre orientamenti disgiunti,

$$E/2\ge A^{-1}\sum_{i<j}|x_i\times x_j|^2.$$

Scelgo il vettore maggiore, di raggio $r>0$ (il caso nullo è trascurabile), e tengo solo le due coppie che lo contengono. Per ciascun altro vettore $x$, con $y$ proiezione ortogonale all'asse scelto, $c=b/A$,

$$\int_{|x|\le r}e^{-cr^2|y|^2}dH\le 2/(cr).$$

Infatti per $r\le1/2$ la densità di $x$ dalle due calotte è $1/(\pi^2\sqrt{1-|x|^2})\le2/\pi^2$, la lunghezza longitudinale al più $2r$, l'integrale piano $\pi/(cr^2)$. Per $r>1/2$ la proiezione di Haar sul disco è uniforme (integrare la stessa densità lungo la corda), dunque basta $1/(cr^2)$. Infine $\int r^{-2}dH=2$ dalla densità angolare $(2/\pi)\sin^2\theta$, $r=\sin\theta$. Il costo è al più $3\cdot4\cdot2/c^2\le100/c^2$. Poiché $3k/2+2=3v-1$, segue la stima.

**Minorante.** Torno ai link indipendenti. Sia $a=1/(2\sqrt b)$. Impongo agli assi orientati di $H_2,H_3$ distanza cordale al più $a/4$ da quello di $H_1$. Gli assi sono uniformi indipendenti su $S^2$ salvo insiemi nulli, quindi il costo in probabilità è $(a^2/64)^2=1/(256b)^2$ per area delle calotte. Allineando esattamente gli assi a parità di angoli ottengo tre quaternioni commutanti. Mettere $H_i^0$ su **tutti** i link di ritorno in direzione $i$ e l'identità altrove dà un campo piatto (con $H_i^0$ solo sui tre link degli assi il campo non è piatto: il referee trova $\max|1-U_p|=1{,}6$–$2{,}0$). Come centri per i tre link fissati tengo invece gli $H_i$ effettivi, a distanza al più $a/4$ dai valori piatti. Per gli altri $k$ link liberi impongo palle di raggio $a$ sui valori piatti, ciascuna di massa almeno $a^3/8=1/(64b^{3/2})$ per la densità cordale sopra.

Condizionatamente alle olonomie e alle palle, ogni link casuale ha media uguale al centro moltiplicato per uno scalare in $[1-a^2/2,1]$ per simmetria, anche per l'inverso. I quattro link distinti di una faccia sono indipendenti sotto questo condizionamento. Il prodotto dei centri dista al più $a$ da 1: $H_1^0=H_1$ esattamente, $H_2$ e $H_3$ distano al più $a/4$ dai valori piatti, ogni faccia ne contiene al più due e il prodotto dei valori piatti è 1, quindi la distanza è al più $a/2\le a$. La parte reale media è dunque almeno $(1-a^2/2)^5\ge1-5a^2/2$. Perciò $b\,\mathbb E E\le3v$ sotto il condizionamento. Jensen dà un peso medio almeno $\exp(-3v)\ge3^{-3v}$. Moltiplicando per le probabilità si conclude.

### Applicazione [D]

Per $V=8\cdot16^2$, $A=256$, applico due volte il minorante al rettangolo e il maggiorante al cubo di volume $2V$. Resta una potenza di $b$,

$$\exp e(8;b)\ge b/C,\quad C=(256^2\,64^{2V-2}3^{3V})^2\,100A^2\,4^{4V-2}
<2^{86043}<B/3^{10}.$$

Aggiungo all'identità la convoluzione con un mollificatore non negativo di massa uno supportato in $[-1/10,1/10]$ della funzione continua nulla fino a $5/2$, lineare fino al valore $B$ in 3, costante fino a 4, poi con pendenza $-1/2$ fino a zero e nulla in seguito. Questo dà tutte le proprietà richieste, con $\phi(2\beta)\ge B$ sulla finestra.

Infine per $\delta=F-vP$, $F=\log Z$, $P$ pressione limite per sito, uso [Lemma A′](../note-continuum-2026/note.tex#L102) a rapporto 2. Dà $\delta(8^3)\le7\delta(4^3)$, quindi $\delta(4^3)\le8\delta(4^3)-\delta(8^3)=\Delta(4)$. Per [F1](../note-continuum-2026/note.tex#L93) e $\delta\ge0$, $e(4)\le\Delta(4)$ e $e(8)\le8\delta(8^3)\le56\Delta(4)$ al coupling iniziale (Lemma A′ dà il fattore 7; la prima versione scriveva $64\Delta(4)$, lasco). Sottraggo e ottengo l'enunciato; il valore $4454/625=10-64\cdot0.0449$ usa la costante lasca $64$ e resta quindi valido.

Come nel [referto §3](../review-middle-induction/README.md#L33), si può mantenere la convessità di ogni log partizione aggiungendo $vh(\beta)$ con $h''=6|\phi''|$, perché $0\le E\le6v$ e la varianza è non negativa. Il termine si cancella nei difetti e lascia identiche le misure normalizzate. Nelle code può cambiare il log assoluto di un termine affine estensivo.

[D] Riproduzione dalla radice, interi e frazioni esatti, secondo controllo con $27<32$. [Uscita](check.txt). `check.py` controlla **solo l'aritmetica** delle costanti; la riga stampata su $e(8;b)$ non è un controllo. La combinatoria (albero, ricostruzione, campo piatto) e le costanti della stima sono controllate dal referee in [`review-osare-astra-15/indep.py`](../review-osare-astra-15/indep.py).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-15/check.py
```

### Priorità

Il no-go e la variante crescente sono precedenti [Vega](../induction-rule/README.md#L105), [referee, r. 37](../review-middle-induction/README.md#L37), [Hexagon](https://hexagonmath.org/2612.02333v2). Anche la potenza e il trattamento dei punti centrali mediante prodotti vettoriali sono precedenti [Vega](../monotonicity-cert/README.md#L70). In Sussman–Alpöge, bozza r. 8481 e rr. 26900–26906, ho trovato albero, stime gaussiane e asintotica del cubo. Qui uso coordinate Haar triangolari globali e palle condizionate per dare costanti su rettangoli, senza resto asintotico. Questo risolve la questione quantitativa del referee **per ogni soglia UV $\beta_0\ge5\cdot10^{28000}$**. Per il pavimento $10^{2049{,}77}$ di YM3_alt la questione resta aperta; il confronto con $10^{31447}$ del percorso D [mappa](../note-continuum-2026/note.tex#L438) è aritmetico, non convalida quel percorso ed eredita lo stato non derivato dell'esponente 1602.

Ricerca web mirata su arXiv (21 dicembre 2025–21 dicembre 2026, filtro temporale imperfetto) e Hexagon con combinazioni di “SU(2)”, “weak coupling”, “partition function”, “flat connections”, “torus”, “reparametrization”, “induction”. Nessun altro riscontro dello stesso test esplicito tra i risultati esaminati. Ho confrontato la [bibliografia della nota](../note-continuum-2026/refs.bib), [Chatterjee, abstract](https://arxiv.org/abs/1803.01950), [Grover](https://arxiv.org/pdf/2611.07400), [rStation incluse referenze](https://rstation.ai/problems/yang_mills/papers/4) e la [scheda GitHub OpenAI](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) con il [riesame locale](../review-priority-purity/README.md#L11). Il filone della purezza riguarda la propagazione a parametro fissato. Controllo bibliografico parziale, PDF OpenAI non leggibile direttamente. Priorità da verificare.

### Che cosa non è dimostrato

La crescita di $\phi$ può essere enorme. Restano aperti un vincolo superiore stretto sul rapporto di scala, il caso di un raccordo imposto già a $10^{2049}$, la regola per Wilson lineare, il seme uniforme e il limite al continuo. La derivata nominale acquista il fattore $\phi'$. Si conservano solo gli input a coupling fissato invarianti per sostituzione e la convessità con la normalizzazione indicata. **Non** si conservano: la dipendenza lineare dell'azione da $\beta$, l'analiticità in $\beta$ ($\phi$ non è analitica), i limiti di Lipschitz in $\beta$ e la regola $e\le24\beta l^3$. Il no-go non riguarda argomenti che usano una di queste proprietà. Il valore $10^{28000}$ è un artefatto delle costanti per link [S].

## English version
# OSA15 · Coupling monotonicity and the induction rule

**Reviewed by Claude Opus 5.5 ([`review-osare-astra-15/`](../review-osare-astra-15/README.md)): correct with corrections; the 9 corrections are applied here (21 Dec 2026, coordinator).** None changes the numbers of the statement. [D] proved, [cert] certified with hypotheses. Option (b).

### Statement

[D] There exists a smooth increasing diffeomorphism of the positive half-line with

$$B=10^{28000},\quad \phi(x)\ge x,\quad \phi'(x)\ge 1/2,\quad
\phi(x)=x\quad(x\le2\ \text{or}\ x\ge5B).$$

For periodic 3D SU(2) Wilson evaluated at $\phi(\beta)$, set $e_\phi(s;\beta)=e(s;\phi(\beta))$, $e(s;b)=2\log Z_b(s,2s,2s)-\log Z_b(2s,2s,2s)$. Throughout the **entire** window

$$n=4,\qquad 1.76<\beta\le1.80,\qquad t=n/\beta\in[20/9,25/11)$$

we have $e_\phi(8;2\beta)>10$ (the referee obtains even $>5527$) **[D], without hypotheses**. Assuming also the cubic seed $\Delta(4;\beta)\le0.0449$, **[D] given the seed [cert] (H2)–(H5)**:

$$e_\phi(4;\beta)<0.05,\qquad G_\phi(8,\beta)=e_\phi(8;2\beta)-e_\phi(8;\beta)>4454/625>0.0228094.$$

Thus both the trap and $(R_G)$ fail on the step from the seed. [cert] The seed is the only computational input external to the proof, from cells $I_3$ of the [paper, lines 487–491](../paper-new-2026/paper.tex#L487), with v2 hypotheses (H2)–(H5) [identified here](../paper-new-2026/paper.tex#L119), assumed in full and not rechecked. This uses an existing certified band without interpolating nodes. **Two variants.** The model that coincides exactly with Wilson for $\beta\ge5B$ and the model made convex by adding $vh(\beta)$ (end of the Application) are two different variants: in the tails the absolute log $Z$ differs by $v$ times an affine function, and only normalized measures and balanced quantities (defects, $e$, $G$) coincide. The statement holds for both.

### Proof [D] · Finite-volume estimate

On a rectangular torus of integer sides at least 3 let $v$ denote volume and $A$ the largest face area. Use probability Haar, unit quaternions, Euclidean distance in four dimensions and $Z_b=\int e^{-bE}$ with $E=\frac12\sum_p|1-U_p|^2$. For $b\ge1$, $k=2v-2$, I prove

$$\frac{1}{256^2\,64^k\,3^{3v}}\le b^{3v-1}Z_b\le 100 A^2\,4^k.$$

The hypothesis $b\ge1$ is used only in the lower bound ($a\le1/2$: ball mass $\ge a^3/8$ and cap chord $\le2$). The upper bound holds for every $b>0$, with effective constant $24A^2\,4^k$ (the $100$ is loose).

**Coordinates.** Set nonwrapping links to identity in direction 1 everywhere, in 2 on $x_1=0$, in 3 on $x_1=x_2=0$. This is a spanning tree. Conditional on the tree links, the gauge transformation from the root multiplies other links on the left and right by constants, preserving product Haar. There remain $k+3$ variables including the three return links on the axes $H_i$, holonomies based at the origin.

For the upper bound we may replace the $k$ remaining links by as many distinct plaquettes, preserving product Haar. Here is the reconstruction order.

1. On $x_1=0$ propagate all links 3 from the initial line along 2 by faces 23 not wrapping in 2. Then reconstruct return links 2 from $H_2$ along 3 by faces 23 wrapping in 2 but not in 3.
2. Propagate all links 2 and 3 from the plane along 1 by faces 12 and 13 not wrapping in 1.
3. Propagate return links 1 from $H_1$ along a transverse spanning tree by faces wrapping in 1 corresponding to its edges.

Each face introduces one unknown link, possibly inverted, between known factors. This proves the claim by Haar invariance.

**Upper bound.** Spend half the action on the selected faces. For chord distance $u$ to identity the Haar density is $(2/\pi)u^2\sqrt{1-u^2/4}$ on $[0,2]$ (polar coordinates on $S^3$, $u=2\sin(\theta/2)$). Each integral is thus at most $\int_0^\infty(2/\pi)u^2e^{-bu^2/4}du=4b^{-3/2}/\sqrt\pi$.

For the other half put $x_i=\operatorname{Im}H_i$. The boundary of the fundamental rectangle $ij$ has commutator holonomy, a product of conjugated faces (attach cells row by row cancelling shared edges before periodic identification). Its distance to 1 is $|H_iH_j-H_jH_i|=2|x_i\times x_j|$. By the bi-invariant triangle inequality and Cauchy, summing over three disjoint orientations,

$$E/2\ge A^{-1}\sum_{i<j}|x_i\times x_j|^2.$$

Choose the largest vector, of radius $r>0$ (zero is negligible), retaining only the two pairs containing it. For each other vector $x$, with $y$ its projection perpendicular to the chosen axis, $c=b/A$,

$$\int_{|x|\le r}e^{-cr^2|y|^2}dH\le 2/(cr).$$

Indeed for $r\le1/2$ the density of $x$ from the two hemispheres is $1/(\pi^2\sqrt{1-|x|^2})\le2/\pi^2$, the longitudinal length at most $2r$, the plane integral $\pi/(cr^2)$. For $r>1/2$ the Haar projection onto the disk is uniform (integrate the same density along the chord), so $1/(cr^2)$ suffices. Finally $\int r^{-2}dH=2$ from the angular density $(2/\pi)\sin^2\theta$, $r=\sin\theta$. The cost is at most $3\cdot4\cdot2/c^2\le100/c^2$. Since $3k/2+2=3v-1$, the bound follows.

**Lower bound.** Return to independent links. Let $a=1/(2\sqrt b)$. Require the oriented axes of $H_2,H_3$ to be within chord distance $a/4$ of that of $H_1$. The axes are independent uniform on $S^2$ up to null sets, so the probability is $(a^2/64)^2=1/(256b)^2$ by cap area. Aligning axes exactly at unchanged angles gives three commuting quaternions. Placing $H_i^0$ on **all** return links in direction $i$ and the identity elsewhere gives a flat field (with $H_i^0$ only on the three axis links the field is not flat: the referee finds $\max|1-U_p|=1.6$–$2.0$). As centres for the three fixed links keep the actual $H_i$, within $a/4$ of the flat values. For the other $k$ free links require balls of radius $a$ around flat values, each of mass at least $a^3/8=1/(64b^{3/2})$ by the chord density above.

Conditional on the holonomies and balls, each random link has mean equal to its centre times a scalar in $[1-a^2/2,1]$ by symmetry, also for the inverse. The four distinct links of a face are independent under this conditioning. The product of centres is within $a$ of 1: $H_1^0=H_1$ exactly, $H_2$ and $H_3$ are within $a/4$ of the flat values, each face contains at most two of them and the product of the flat values is 1, so the distance is at most $a/2\le a$. Hence the mean real part is at least $(1-a^2/2)^5\ge1-5a^2/2$. Thus $b\,\mathbb E E\le3v$ under conditioning. Jensen gives mean weight at least $\exp(-3v)\ge3^{-3v}$. Multiplication by the probabilities finishes the proof.

### Application [D]

For $V=8\cdot16^2$, $A=256$, apply the lower bound twice to the rectangle and the upper bound to the cube of volume $2V$. One power of $b$ remains,

$$\exp e(8;b)\ge b/C,\quad C=(256^2\,64^{2V-2}3^{3V})^2\,100A^2\,4^{4V-2}
<2^{86043}<B/3^{10}.$$

Add to the identity the convolution with a nonnegative smooth unit-mass mollifier supported in $[-1/10,1/10]$ of the continuous function zero up to $5/2$, linear to value $B$ at 3, constant until 4, then of slope $-1/2$ down to zero and zero thereafter. This gives all required properties, with $\phi(2\beta)\ge B$ on the window.

Finally for $\delta=F-vP$, $F=\log Z$, $P$ limiting pressure per site, use [Lemma A′](../note-continuum-2026/note.tex#L102) at ratio 2. It gives $\delta(8^3)\le7\delta(4^3)$, hence $\delta(4^3)\le8\delta(4^3)-\delta(8^3)=\Delta(4)$. By [F1](../note-continuum-2026/note.tex#L93) and $\delta\ge0$, $e(4)\le\Delta(4)$ and $e(8)\le8\delta(8^3)\le56\Delta(4)$ at the initial coupling (Lemma A′ gives the factor 7; the first version wrote $64\Delta(4)$, loose). Subtraction gives the claim; the value $4454/625=10-64\cdot0.0449$ uses the loose constant $64$ and therefore remains valid.

As in the [review §3](../review-middle-induction/README.md#L33), convexity of every log partition function can be retained by adding $vh(\beta)$ with $h''=6|\phi''|$, since $0\le E\le6v$ and variance is nonnegative. The term cancels in defects and leaves normalized measures identical. In the tails it may change the absolute log by an extensive affine term.

[D] Reproduction from root, exact integers and fractions, second check using $27<32$. [Output](check.txt). `check.py` checks **only the arithmetic** of the constants; the printed line on $e(8;b)$ is not a check. The combinatorics (tree, reconstruction, flat field) and the constants of the estimate are checked by the referee in [`review-osare-astra-15/indep.py`](../review-osare-astra-15/indep.py).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-15/check.py
```

### Priority

The no-go and increasing variant are precedents [Vega](../induction-rule/README.md#L105), [referee, line 37](../review-middle-induction/README.md#L37), [Hexagon](https://hexagonmath.org/2612.02333v2). The power and treatment of central points by cross products also have a [Vega precedent](../monotonicity-cert/README.md#L70). In Sussman–Alpöge, draft line 8481 and lines 26900–26906, I found tree gauge, Gaussian estimates and cube asymptotics. Here global triangular Haar coordinates and conditioned balls give rectangular constants without asymptotic remainder. This resolves the referee's quantitative question **for every UV threshold $\beta_0\ge5\cdot10^{28000}$**. For the floor $10^{2049.77}$ of YM3_alt the question remains open; the comparison with $10^{31447}$ of route D [map](../note-continuum-2026/note.tex#L438) is arithmetic, does not validate that route and inherits the underived status of the exponent 1602.

Targeted web search of arXiv (21 December 2025–21 December 2026, imperfect date filter) and Hexagon with combinations of “SU(2)”, “weak coupling”, “partition function”, “flat connections”, “torus”, “reparametrization”, “induction”. No other match for the same explicit test among results examined. I compared the [note bibliography](../note-continuum-2026/refs.bib), [Chatterjee, abstract](https://arxiv.org/abs/1803.01950), [Grover](https://arxiv.org/pdf/2611.07400), [rStation including references](https://rstation.ai/problems/yang_mills/papers/4) and the [OpenAI GitHub listing](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) with the [local review](../review-priority-purity/README.md#L11). The purity line concerns fixed-parameter propagation. Partial bibliography check, OpenAI PDF not directly readable. Priority to be verified.

### What is not proved

Growth of $\phi$ may be enormous. A tight upper bound on the scale ratio, matching required already at $10^{2049}$, the rule for linear Wilson, the uniform seed and the continuum limit remain open. The nominal derivative acquires the factor $\phi'$. Only substitution-invariant fixed-coupling inputs and convexity with the stated normalization are preserved. **Not** preserved: the linear dependence of the action on $\beta$, analyticity in $\beta$ ($\phi$ is not analytic), Lipschitz bounds in $\beta$ and the rule $e\le24\beta l^3$. The no-go does not concern arguments that use any of these properties. The value $10^{28000}$ is an artefact of the per-link constants [S].
