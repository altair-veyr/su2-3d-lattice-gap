# OSA17 · Un controesempio con azione lineare (B)

**Regola rispettata. Nessun seme oltre il coupling di partenza.** Il §3 calcola l'incremento mediante una funzione razionale del solo parametro spettrale iniziale. Il §5 è un confronto asintotico separato e non entra nel calcolo. **[D] Dimostrato. Rivisto da Claude Opus ([`review-osare-astra-17/`](../review-osare-astra-17/README.md)): corretto con correzioni, qui applicate (22 dic 2026, coordinatore); nessun numero dell'enunciato cambia.** Il modello è risolto esattamente anche a $2\beta$ ($y\mapsto y^2$, §3): per un controesempio è legittimo, ma non è un metodo trasferibile a Wilson. Tutti i limiti qui dedotti sono [D]. Nessun input [cert] o [N]. Le soglie del progetto sono termini di confronto.

## 1. Enunciato e ipotesi

Su tori periodici 3D con Haar prodotto di probabilità, scrivo $F=\log Z$, $Z=\int\exp(-bE)$, $b\ge0$, $M=3v$ placchette in volume $v$. Pongo

$$e(s;b)=2F(s,2s,2s)-F(2s,2s,2s),\qquad \Delta(s;b)=8F(s,s,s)-F(2s,2s,2s).$$

**[D]** Esiste una singola azione locale di pura gauge, con simmetria cubica (permutando anche i fattori finiti), lineare in $b$, analitica a volume finito, positiva per riflessione in ogni direzione, tale che per **tutto** $1.76<\beta\le1.80$, $n=4$, $t\in[20/9,25/11)$,

$$\Delta(4;\beta)\le0.001985730600,\quad e(4;\beta)\le0.000005150281,\quad e(8;\beta)\le0.000041198731,$$
$$G(8,\beta)=e(8;2\beta)-e(8;\beta)\ge0.447477860409>19\cdot0.0228094.$$

Falliscono sia [$(R_G)$](../note-continuum-2026/note.tex#L449) sia la conclusione $e(8;2\beta)\le0.05$. Per «stessi semi» intendo le **stesse disuguaglianze** di partenza, incluso il [tetto cubico della cella I3](../paper-new-2026/paper.tex#L488). I maggioranti di partenza qui sopra valgono già da zero fino a $1.80$. Anche $e(6;\beta)\le0.000017380715$ in tale intervallo. Oltre la finestra il modello rispetta pure la disuguaglianza certificata a 2, $e_W(3;2)\le0.0551112$ (OSA10): per esso $e(3;2)\le0.0029339$ ([referee, `indep.py` E](../review-osare-astra-17/indep.txt)). Aggiungere i semi certificati fino a 2, come disuguaglianze, non basta quindi a escluderlo. Il modello soddisfa inoltre

$$|F'|\le6v,\quad |e'(s;b)|\le24s^3,\quad 0\le e(s;b)\le24bs^3,\quad
\operatorname{Var}_{3,6,6}(E)<110^2<170^2$$

per ogni $b\ge0$ e $s$ intero positivo. Per ogni $s\ge3$ fissato, $e(s;b)-e_W(s;b)\to0$ per $b\to\infty$, con $W$ Wilson SU(2) usuale. Dunque anche la costante dopo $\log b$ coincide. **Attenzione alla soglia:** l'accordo comincia solo per $\lambda b$ grande, con $\lambda=2^{-30}$. Per ogni $b\in[6,10^5]$ si ha invece $e(8;b)\ge108.601$ [D, [referee, `indep.py` H](../review-osare-astra-17/indep.txt)], sul pianoro $32\log32$. Un'asintotica con soglia ultravioletta moderata escluderebbe questo modello. Il gruppo e l'azione differiscono da quelli di Wilson.

## 2. Modello e positività [D]

Siano $q=32$, $d=q-1$, $c=7/4$, $\lambda=q^{-6}$ ed $\epsilon=2\lambda$. A ogni link assegno un elemento di $SU(2)\times(\mathbb Z/q)^3$. Su una faccia normale all'asse $i$ siano $u=\operatorname{tr}U_p/2$ e $z$ le curvature continua (in traccia) e finita. Scrivo $a_i=1_{z_i=0}$, $D=1_{z=0}$. Sommo sulle facce

$$E_p=c(1-a_i)+\lambda[2-D(1+u)].$$

Il secondo termine accoppia le componenti sulla stessa faccia, è in $[0,\epsilon]$ e rende l'identità l’unico minimo assoluto della funzione di placchetta. L'inversione non cambia il peso. Indico con pedice 0 il modello col solo termine $c(1-a_i)$. Su **ogni** scatola

$$-bM\epsilon\le F-F_0\le0,\qquad
|e-e_0|,\ |\Delta-\Delta_0|\le b M_s\epsilon,\quad M_s=24s^3,$$

poiché i due lati di ogni differenza hanno lo stesso numero di facce contando le molteplicità.

Il peso di placchetta è, a meno di una costante positiva, $\exp[bc a_i+b\lambda D(1+u)]$. Gli indicatori sono medie di caratteri delle componenti finite e $u$ è un carattere normalizzato. Prodotti tensoriali e serie esponenziale danno una somma assolutamente convergente a coefficienti non negativi di caratteri normalizzati. Quindi il kernel $w(gh^{-1})$ è positivo, per sviluppo in elementi di matrice. Nel taglio fra fette, fissati a identità i link attraverso il taglio mediante gauge, ogni faccia attraversata dà proprio tale kernel tra i due link spaziali. Equivalentemente, integrando i link temporali si ottiene la proiezione di Haar sulle funzioni gauge invarianti della fetta. Il prodotto dei kernel commuta con tale proiezione per centralità e invarianza simultanea agli estremi. Il trasferimento è questo prodotto proiettato, moltiplicato da entrambi i lati per la radice del peso spaziale. È positivo e a traccia finita (la somma dei pesi di traccia del singolo kernel è $w(1)$). La sua traccia alla potenza della lunghezza temporale ricostruisce $Z$ per integrazione delle fette. Questo dà positività per riflessione fra fette (sui campi fisici, contraendo le due metà con kernel positivi), e per il taglio sulle fette basta condizionare sui dati comuni. Vale in ogni direzione. In particolare $\operatorname{Tr}T^{2s}\le(\operatorname{Tr}T^s)^2$, quindi $e\ge0$.

## 3. Dal parametro iniziale alla violazione [D]

Nel modello 0 le facce normali a $i$ usano solo la componente $i$ nei piani ortogonali. I piani sono indipendenti, i link inutilizzati integrano a uno. In un piano toroidale di area $A$ le curvature di Haar sono uniformi a somma nulla modulo $q$. Infatti un link crea incrementi opposti su due facce adiacenti, che lungo un albero duale generano tutte le configurazioni a somma nulla, e le fibre hanno uguale cardinalità. Per un solo sito duale la curvatura è nulla. Inserendo il vincolo con i $q$ caratteri si ottiene

$$Z_A=m^A(1+d r^A),\quad m=(1+d e^{-cb})/q,\quad
r=(y-1)/(y+d),\quad y=\exp(cb).$$

Il coefficiente banale è $m$, gli altri sono $mr$. Scrivendo $H(x)=2\log(1+d x)-\log(1+d x^2)$, il termine di volume si cancella. I piani trasversi al lato corto si cancellano anch'essi in $e_0$. Le altre due famiglie contano ciascuna $2s$ piani per scatola. Pertanto

$$e_0(s;b)=4sH(r^{2s^2}),\quad
\Delta_0(s;b)=24s\log(1+d r^{s^2})-6s\log(1+d r^{4s^2}).$$

Per $r=r(\beta)$ si ha $a=0.3934\le r\le B=0.4111$ sulla finestra per monotonia e Taylor (§6). Ne seguono i tetti di partenza, usando $96d B^{16}$ per $\Delta_0(4)$ e $8sd B^{2s^2}$ per $e_0(s)$, più $1.80M_s\epsilon$.

La linearità in $b$ manda $y$ in $y^2$. Eliminando $y$ si ottiene la mappa crescente $R(r)=r(2+30r)/(1+31r^2)$ e quindi l'identità di incremento

$$G_0(8,\beta)=32[H(R(r)^{128})-H(r^{128})].$$

Il difetto cresce perché l'esponente di area resta fisso nel passo in coupling e il rapporto spettrale si avvicina a uno. $H$ cresce su $[0,1]$ per derivazione (il segno è quello di $1-x$). Con $x=R(a)^{128}$ e $t-t^2/2\le\log(1+t)\le t$ per $t\ge0$,

$$G(8,\beta)\ge32[2dx-(dx)^2-dx^2-2dB^{128}]-3(1.80)M_8\epsilon.$$

L'ultimo costo è al più $0.000123596192$. Questo dimostra il limite del §1 usando soltanto la banda iniziale di $r$. Nessun dato di partizione esterno.

## 4. Regolarità quantitativa [D]

$0\le E\le(c+\epsilon)M<2M$ dà $Z$ intera, positiva sull'asse reale, $F$ reale analitica, $F'=-\langle E\rangle$, $F''=\operatorname{Var} E$. Per esempio $Z$ non si annulla per $|\operatorname{Im} b|<\pi/[(c+\epsilon)M]$ per rotazione nel semipiano destro. Con $P=1+F'/M$ si conserva esattamente $e'=M_s(P_{\rm rect}-P_{\rm cube})$.

**Curvatura di riferimento.** Nel piano 0 le curvature sono indipendenti di peso singolo proporzionale a $\exp[-bc1_{z_i\ne0}]$, poi condizionate a somma nulla, evento di probabilità $(1+d r^A)/q\ge1/q$. Misurando lo scarto dalla media non condizionata, la varianza condizionata del costo totale è al più $qAc^2/4$. Per indipendenza dei piani $0\le F_0''/M\le K=qc^2/4$.

**Confronto delle pendenze.** Per $0\le b\le4$, $h=10^{-4}$, la convessità racchiude $F'$ fra le secanti sinistra e destra. Dal §2, normalizzando per $M$, l'errore rispetto alle secanti di $F_0$ è al più $(4+h)\epsilon/h$ (entrambi gli errori in $F$ hanno lo stesso segno). Quindi

$$|F'-F_0'|/M\le Kh/2+(4+h)\epsilon/h<0.002.$$

Per $0<b<h$ uso a sinistra la secante su $[0,b]$, con errore $Kb/2+\epsilon$. A zero basta la differenza delle medie di Haar, al più $\epsilon$ per faccia.

La probabilità di curvatura attiva non nulla in un piano 0 è
$p_A=p(1-r^{A-1})/(1+d r^A)$, $p=d/(y+d)=d(1-r)/q$, per la stessa proiezione sui caratteri fissando una faccia non nulla. Cresce con $A$ fino a $p$. Per $A\ge2$,

$$0\le p-p_A=p\frac{r^{A-1}(1+dr)}{1+dr^A}\le5/6.$$

Per $r\ge1/6$ basta $p$. Altrimenti la frazione è massima per $A=2$ e cresce in $r$ fino a $1/6$ (numeratore della derivata $1+2dr-dr^2$), dove è sotto $5/6$. Dunque $e_0'/M_s=(2c/3)(p_{4s^2}-p_{2s^2})\in[0,(2c/3)(5/6)]$. Aggiungere due errori di $0.002$ lascia il modulo sotto uno. Per $b\ge4$, $-F'/M$ decresce ed è tra zero e $cd/(\exp(4c)+d)+0.002<0.06$ in ogni scatola. Ne segue il limite su $|e'|$ ovunque e per integrazione quello su $e$.

**Varianza.** Su $3\times6\times6$, $M=324$. Fino a $b=4$ la densità rispetto alla misura 0 è al più $\exp(4M\epsilon)\le1/(1-4M\epsilon)$. Centrando $E_0$ alla sua vecchia media e la perturbazione al centro del suo intervallo, $(u+v)^2\le3u^2/2+3v^2$ dà

$$\operatorname{Var} E\le\frac{3KM}{2(1-4M\epsilon)}+\frac34(M\epsilon)^2<110^2.$$

Da 4 in poi basta $\langle E^2\rangle\le(c+\epsilon)M\langle E\rangle<0.06(c+\epsilon)M^2<110^2$. Questo verifica anche il [tetto di OSA16](../osare-astra-16/README.md#L26).

**Variante più semplice (referee, [`indep.py` I](../review-osare-astra-17/indep.txt)) [D].** Con $q=13$, $c=3/2$, $\lambda=13^{-6}$ valgono tutte le proprietà del §1, asintotica inclusa. Poiché $2c/3\le1$, si evitano il limite $5/6$ e la distinzione $r\gtrless1/6$: rapporto di pendenza $\le0.933706$, varianza $\le7659.51$, $\Delta(4)\le0.030572926$, $e(4)\le0.001145854$, $G(8)\ge0.173656$ su tutta la finestra.

## 5. Confronto a volume fisso [D]

Per ogni toro rettangolare fissato di lati almeno 3, con Wilson normalizzato da $E_W=\sum(1-u)$, vale $Z_W(b)\sim A_T b^{-(3v-1)}$, $0<A_T<\infty$. Dettaglio l'argomento di [monotonicity-cert](../monotonicity-cert/README.md#L70) con le [coordinate di OSA15](../osare-astra-15/README.md#L30).

Dopo gauge d'albero restano tre olonomie assiali $H_i$ e $2v-2$ facce indipendenti come coordinate Haar. In breve, fissare i link senza ritorno lungo 1, poi lungo 2 sul piano iniziale e lungo 3 sulla retta iniziale. Dalle facce 23 ricostruire sul piano i link 3 e poi i ritorni 2 dall'asse, dalle 12 e 13 propagare i link trasversi lungo 1, infine ricostruire i ritorni 1 dall'asse lungo un albero trasverso. Ogni faccia scelta introduce un solo link incognito con misura Haar invariata.

Il luogo piatto ha facce scelte banali e olonomie commutanti (realizzarle su tutti i ritorni). L’energia controlla sia la somma dei quadrati delle distanze cordali delle facce scelte da 1, sia $\sum_{i<j}|x_i\times x_j|^2$, $x_i=\operatorname{Im}H_i$, a costanti positive del toro. Infatti la distanza da 1 del commutatore è $2|x_i\times x_j|$ e il bordo del rettangolo fondamentale è prodotto di facce coniugate, per cancellazione dei lati interni. Applicare triangolare e Cauchy. Dove $x_i\ne0$, l'allineamento degli altri due vettori col suo asse impone quattro vincoli trasversi indipendenti (due componenti ortogonali per ciascun quaternione, anche ai poli centrali). Con le facce scelte si hanno $6v-2$ coordinate normali. L'energia liscia si annulla sul luogo piatto e la minorazione quadratica rende positivo l'Hessiano normale. Fuori da un intorno delle triple centrali, una partizione dell'unità e il cambio delle normali in $b^{-1/2}$ volte le variabili gaussiane danno per convergenza dominata un limite riscalato finito, positivo su ogni pezzo piatto aperto. Lontano dai minimi il costo è esponenziale.

Per $\max|x_i|=r_*<\eta<1/2$ le densità vettoriali sono limitate. Le facce scelte costano $O_T(b^{-3v+3})$ per integrazione gaussiana in tre dimensioni ciascuna. Il vettore massimo dà $O(r_*^2\,dr_*)$, le due coordinate longitudinali $O(r_*^2)$, le quattro trasverse $O_T(b^{-2}r_*^{-4})$ per i prodotti vettoriali. Quindi questa regione pesa $O_T(\eta)$ dopo riscalatura. Togliendo il cutoff si ottiene l'equivalente dichiarato.

Per una componente finita la probabilità di piattezza è $q^{v-1+3-3v}$, contando i valori sull'albero e le tre olonomie libere. Per tutte e tre è $q^{6-6v}$. Su tale evento $E=\lambda E_W$, altrimenti almeno una faccia costa almeno $2\lambda$. Quindi

$$Z(b)=q^{6-6v} Z_W(\lambda b)+O(e^{-2\lambda b}),\qquad
Z(b)/Z_W(b)\sim q^{6-6v}\lambda^{1-3v}=q^{12v}.$$

Il logaritmo del fattore si cancella nelle differenze bilanciate. Questa è la ragione della scelta di $\lambda$. Nessuna uniformità nella taglia o nella soglia di ingresso, che è lontanissima ($\lambda b\gg1$, $\lambda=2^{-30}$; vedi §1).

## 6. Riproduzione [D]

[Script](check.py) e [uscita](check.txt), dalla radice

~~~bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-17/check.py
~~~

Frazioni esatte, tetti per eccesso e pavimenti per difetto a 12 decimali. Per $\exp z$ si somma fino al grado 24, con coda dal termine 25 di ragione al più $z/26$. Controllo aritmetico separato con $(1+z/k)^k\le\exp z\le(1-z/k)^{-k}$, $k=4096$, quadrato diretto di $y$ e $\log(1+t)\ge t/(1+t)$. Dà $G\ge0.182726975815$. Verifico anche $Z_A$ e $p_A$ senza Fourier a $y=22$ nella banda iniziale per $A=1,\ldots,256$. Partendo dalla massa unitaria in zero, il peso intero di ogni residuo della somma diventa a ogni passo il totale precedente più $(y-1)$ volte il proprio peso precedente. Per l'ultima faccia non nulla e somma zero si conta il peso precedente fuori da zero. Questi controlli affiancano la prova delle identità sopra. `check.py` controlla **solo** l'aritmetica e la ricorrenza di un piano a $y=22$: non il conteggio dei piani, la positività né il §5. Il conteggio dei piani è verificato in [`indep.py` B](../review-osare-astra-17/indep.py) del referee.

## Priorità

Ricerca mirata il 22/12/2026 su arXiv (22/12/2025–22/12/2026, filtri web imperfetti, anche riscontri anteriori) e Hexagon con “Potts lattice gauge”, “layered gauge”, “torus partition function”, “doubling defect”, “purity bootstrap”, “Wilson coupling induction”. Precedenti per gli ingredienti sono la traccia di catena 1D, formalmente analoga, del [modello a orologio unidimensionale per $q\to\infty$ di Asorey et al.](https://arxiv.org/abs/hep-lat/9305022) (letto solo l'abstract), il [gauge di Potts](https://arxiv.org/abs/2207.08339) e le [correlazioni di Duncan–Schweinhart](https://arxiv.org/abs/2607.02434). Precedente concettuale: [van Enter–Shlosman](https://arxiv.org/abs/cond-mat/0306362) (Commun. Math. Phys. 255 (2005) 21–32) dimostrano transizioni del primo ordine in dimensione $\ge3$ per modelli di gauge a simmetria continua con azione abbastanza non lineare nella traccia, ma lineare nella temperatura inversa. Non trattano $e$ né $(R_G)$, ma mostrano già che linearità nel coupling e positività non impediscono un cambio brusco di regime. Ho confrontato la [nota Hexagon §9.2](https://hexagonmath.org/2612.02333v2), la [bibliografia locale](../note-continuum-2026/refs.bib), [Chatterjee, abstract](https://arxiv.org/abs/1803.01950), [OSA15 e limiti del suo argomento](../review-osare-astra-15/README.md#L44). Qui cambia l'azione a coefficiente lineare, senza riparametrizzazione. Rispetto a [OSA12](../osare-astra-12/README.md#L11) uso lo spettro esatto dei piani per un controesempio, senza confrontare azioni efficaci di Wilson come nelle [vie chiuse](../nucleus-state/README.md#L82).

Sussman–Alpöge rr. 18756–18762 assumono il controllo di scatola, vedi bibliografia rr. 43207–43217. [Grover](https://arxiv.org/pdf/2611.07400) e [rStation](https://rstation.ai/problems/yang_mills/papers/4), incluse sezioni bibliografiche, riguardano la propagazione della purezza. Per OpenAI ho potuto controllare la [scheda](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf), i [rimandi secondari](https://mathcommunity.github.io/oai-math-revised/papers/The-periodic-spin-one-Haldane-gap-September-24-2026/) e il [riesame locale](../review-priority-purity/README.md#L11), senza verifica diretta del PDF e della sua bibliografia. Nessun riscontro dello stesso test quantitativo nelle parti consultate. **Priorità da verificare.**

## Che cosa non è dimostrato

La regola per Wilson SU(2) 3D resta aperta. Il controesempio esclude la deduzione dalle sole proprietà del §1, anche con l'asintotica del §5. Non conserva i valori esatti dei semi Wilson, la legge condizionata del singolo link, il gruppo connesso o un'unica rappresentazione fondamentale identica per tutte le facce. Non conserva nemmeno la scala canonica $a\propto1/\beta$: nella banda il fattore SU(2) è inerte (coupling effettivo $\lambda\beta\approx2\cdot10^{-9}$) e conta solo una pila di teorie $\mathbb Z_{32}$ bidimensionali, la cui area di correlazione cresce di 14–16 volte da $\beta$ a $2\beta$ [N, referee], contro 4 della scala canonica. Il gruppo sconnesso non è essenziale: una variante $U(1)^3$ dà $G(8)\ge0.198380$ ([referee, §2](../review-osare-astra-17/README.md), con la disuguaglianza di Ginibre citata a memoria; per essa il limite su $|e'|$ è solo [N], la varianza non è controllata e l'asintotica non è quella di Wilson). Restano quindi possibili prove che usino il peso esplicito di SU(2), una legge di scala quantitativa o un controllo ultravioletto uniforme o con soglia esplicita. Non si postula l'insieme di tutte le possibili monotonie Wilson. Occorre un'ipotesi che escluda, per esempio, la crescita dei molti modi finiti del §3 nella fascia considerata. Non segue che un dato coefficiente perturbativo sia necessario o sufficiente.

# English version · OSA17 · A counterexample with linear action (B)

**Rule observed. No seed beyond the starting coupling.** Section 3 computes the increment through a rational function of the starting spectral parameter alone. Section 5 is a separate asymptotic comparison that does not enter the calculation. **[D] Proved. Reviewed by Claude Opus ([`review-osare-astra-17/`](../review-osare-astra-17/README.md)): correct with corrections, applied here (22 Dec 2026, coordinator); no number in the statement changes.** The model is solved exactly at $2\beta$ as well ($y\mapsto y^2$, §3): legitimate for a counterexample, but not a method transferable to Wilson. All bounds derived here are [D]. No [cert] or [N] input. Project thresholds serve as benchmarks.

## 1. Statement and hypotheses

On periodic 3D tori with product probability Haar measure write $F=\log Z$, $Z=\int\exp(-bE)$, $b\ge0$, with $M=3v$ plaquettes in volume $v$. Set

$$e(s;b)=2F(s,2s,2s)-F(2s,2s,2s),\qquad \Delta(s;b)=8F(s,s,s)-F(2s,2s,2s).$$

**[D]** There is a single local pure gauge action with cubic symmetry (permuting the finite factors as well), linear in $b$, analytic at finite volume and reflection positive in every direction, such that throughout $1.76<\beta\le1.80$, $n=4$, $t\in[20/9,25/11)$,

$$\Delta(4;\beta)\le0.001985730600,\quad e(4;\beta)\le0.000005150281,\quad e(8;\beta)\le0.000041198731,$$
$$G(8,\beta)=e(8;2\beta)-e(8;\beta)\ge0.447477860409>19\cdot0.0228094.$$

Both [$(R_G)$](../note-continuum-2026/note.tex#L449) and the conclusion $e(8;2\beta)\le0.05$ fail. “Same seeds” means the **same starting inequalities**, including the [cubic bound for cell I3](../paper-new-2026/paper.tex#L488). The starting upper bounds above hold all the way from zero to $1.80$. Also $e(6;\beta)\le0.000017380715$ on that interval. Beyond the window the model also satisfies the certified inequality at 2, $e_W(3;2)\le0.0551112$ (OSA10): here $e(3;2)\le0.0029339$ ([referee, `indep.py` E](../review-osare-astra-17/indep.txt)). Adding the certified seeds up to 2, as inequalities, therefore does not exclude it. The model further satisfies

$$|F'|\le6v,\quad |e'(s;b)|\le24s^3,\quad 0\le e(s;b)\le24bs^3,\quad
\operatorname{Var}_{3,6,6}(E)<110^2<170^2$$

for every $b\ge0$ and positive integer $s$. For each fixed $s\ge3$, $e(s;b)-e_W(s;b)\to0$ as $b\to\infty$, with $W$ standard Wilson SU(2). Thus even the constant after $\log b$ agrees. **Mind the threshold:** the agreement starts only for large $\lambda b$, with $\lambda=2^{-30}$. For every $b\in[6,10^5]$ one has instead $e(8;b)\ge108.601$ [D, [referee, `indep.py` H](../review-osare-astra-17/indep.txt)], on the plateau $32\log32$. Asymptotics with a moderate ultraviolet threshold would exclude this model. The group and action differ from Wilson's.

## 2. Model and positivity [D]

Let $q=32$, $d=q-1$, $c=7/4$, $\lambda=q^{-6}$ and $\epsilon=2\lambda$. Each link carries an element of $SU(2)\times(\mathbb Z/q)^3$. On a face normal to axis $i$ let $u=\operatorname{tr}U_p/2$ and $z$ be the traced continuous and finite curvatures respectively. Write $a_i=1_{z_i=0}$, $D=1_{z=0}$. Sum over faces

$$E_p=c(1-a_i)+\lambda[2-D(1+u)].$$

The second term couples the components on the same face, belongs to $[0,\epsilon]$ and makes the identity the unique absolute minimum of the plaquette function. Inversion preserves the weight. Subscript 0 denotes the model with only $c(1-a_i)$. On **every** box

$$-bM\epsilon\le F-F_0\le0,\qquad
|e-e_0|,\ |\Delta-\Delta_0|\le b M_s\epsilon,\quad M_s=24s^3,$$

since both sides of each difference have equal plaquette counts with multiplicities.

Up to a positive constant the plaquette weight is $\exp[bc a_i+b\lambda D(1+u)]$. The indicators are averages of finite characters and $u$ is a normalized character. Tensor products and the exponential series give an absolutely convergent sum of normalized characters with nonnegative coefficients. Hence $w(gh^{-1})$ is a positive kernel by matrix element expansion. For a cut between slices, gauging the crossing links to the identity gives precisely this kernel between the two spatial links of each crossing face. Equivalently, integrating the temporal links gives the Haar projection onto gauge invariant slice functions. The product of kernels commutes with the projection by centrality and simultaneous invariance at the endpoints. The transfer operator is this projected product multiplied on both sides by the square root of the spatial weight. It is positive and trace class (the trace weights of each kernel sum to $w(1)$). The trace of its power at the temporal length recovers $Z$ by slice integration. This gives reflection positivity between slices (on physical fields, contracting the halves with positive kernels), and for a cut on slices it suffices to condition on the shared data. This works in all directions. In particular $\operatorname{Tr}T^{2s}\le(\operatorname{Tr}T^s)^2$, hence $e\ge0$.

## 3. From the initial parameter to the violation [D]

In model 0 faces normal to $i$ use only component $i$ in the perpendicular planes. The planes are independent and unused links integrate to one. In a toroidal plane of area $A$, Haar curvatures are uniform subject to zero sum modulo $q$. Indeed a link creates opposite increments on adjacent faces, which generate all zero-sum configurations along a dual spanning tree, and the fibres have equal size. For one dual site the curvature vanishes. Inserting the constraint with the $q$ characters gives

$$Z_A=m^A(1+d r^A),\quad m=(1+d e^{-cb})/q,\quad
r=(y-1)/(y+d),\quad y=\exp(cb).$$

The trivial coefficient is $m$, the others are $mr$. Write $H(x)=2\log(1+d x)-\log(1+d x^2)$. The volume term cancels. Planes transverse to the short side also cancel in $e_0$. Each of the other two families has $2s$ planes per box. Thus

$$e_0(s;b)=4sH(r^{2s^2}),\quad
\Delta_0(s;b)=24s\log(1+d r^{s^2})-6s\log(1+d r^{4s^2}).$$

For $r=r(\beta)$ one has $a=0.3934\le r\le B=0.4111$ on the window by monotonicity and Taylor (§6). This gives the starting bounds using $96d B^{16}$ for $\Delta_0(4)$ and $8sd B^{2s^2}$ for $e_0(s)$, plus $1.80M_s\epsilon$.

Linearity in $b$ sends $y$ to $y^2$. Eliminating $y$ gives the increasing map $R(r)=r(2+30r)/(1+31r^2)$ and hence the increment identity

$$G_0(8,\beta)=32[H(R(r)^{128})-H(r^{128})].$$

The defect grows because the area exponent stays fixed during the coupling step and the spectral ratio approaches one. $H$ increases on $[0,1]$ by differentiation (the sign is that of $1-x$). With $x=R(a)^{128}$ and $t-t^2/2\le\log(1+t)\le t$ for $t\ge0$,

$$G(8,\beta)\ge32[2dx-(dx)^2-dx^2-2dB^{128}]-3(1.80)M_8\epsilon.$$

The last cost is at most $0.000123596192$. This proves the bound of §1 using only the initial band of $r$. No external partition data.

## 4. Quantitative regularity [D]

$0\le E\le(c+\epsilon)M<2M$ gives entire $Z$, positive on the real axis, real analytic $F$, $F'=-\langle E\rangle$, $F''=\operatorname{Var} E$. For example $Z$ has no zeros for $|\operatorname{Im} b|<\pi/[(c+\epsilon)M]$ by rotation into the right half-plane. With $P=1+F'/M$ one retains exactly $e'=M_s(P_{\rm rect}-P_{\rm cube})$.

**Reference curvature.** In a plane of model 0 take independent curvatures with single weight proportional to $\exp[-bc1_{z_i\ne0}]$, then condition on zero sum, an event of probability $(1+d r^A)/q\ge1/q$. Measuring deviations from the unconditioned mean bounds the conditional variance of the total cost by $qAc^2/4$. Independence of planes gives $0\le F_0''/M\le K=qc^2/4$.

**Slope comparison.** For $0\le b\le4$, $h=10^{-4}$, convexity brackets $F'$ between left and right secants. By §2, normalizing by $M$, their error relative to the secants of $F_0$ is at most $(4+h)\epsilon/h$ (both errors in $F$ have the same sign). Hence

$$|F'-F_0'|/M\le Kh/2+(4+h)\epsilon/h<0.002.$$

For $0<b<h$ use the left secant on $[0,b]$, with error $Kb/2+\epsilon$. At zero use the difference of Haar means, at most $\epsilon$ per face.

The probability of nonzero active curvature in a plane of model 0 is
$p_A=p(1-r^{A-1})/(1+d r^A)$, $p=d/(y+d)=d(1-r)/q$, by the same character projection fixing a nonzero face. It increases with $A$ to $p$. For $A\ge2$,

$$0\le p-p_A=p\frac{r^{A-1}(1+dr)}{1+dr^A}\le5/6.$$

For $r\ge1/6$ use $p$. Otherwise the fraction is largest for $A=2$ and increases in $r$ up to $1/6$ (derivative numerator $1+2dr-dr^2$), where it is below $5/6$. Thus $e_0'/M_s=(2c/3)(p_{4s^2}-p_{2s^2})\in[0,(2c/3)(5/6)]$. Adding two errors of $0.002$ keeps the modulus below one. For $b\ge4$, $-F'/M$ decreases and lies between zero and $cd/(\exp(4c)+d)+0.002<0.06$ in every box. This proves the bound on $|e'|$ everywhere and by integration the one on $e$.

**Variance.** On $3\times6\times6$, $M=324$. Up to $b=4$ the density relative to measure 0 is at most $\exp(4M\epsilon)\le1/(1-4M\epsilon)$. Centering $E_0$ at its old mean and the perturbation at the midpoint of its range, $(u+v)^2\le3u^2/2+3v^2$ gives

$$\operatorname{Var} E\le\frac{3KM}{2(1-4M\epsilon)}+\frac34(M\epsilon)^2<110^2.$$

From 4 onwards use $\langle E^2\rangle\le(c+\epsilon)M\langle E\rangle<0.06(c+\epsilon)M^2<110^2$. This also verifies the [OSA16 ceiling](../osare-astra-16/README.md#L26).

**Simpler variant (referee, [`indep.py` I](../review-osare-astra-17/indep.txt)) [D].** With $q=13$, $c=3/2$, $\lambda=13^{-6}$ all properties of §1 hold, asymptotics included. Since $2c/3\le1$, the $5/6$ bound and the case split $r\gtrless1/6$ are avoided: slope ratio $\le0.933706$, variance $\le7659.51$, $\Delta(4)\le0.030572926$, $e(4)\le0.001145854$, $G(8)\ge0.173656$ on the whole window.

## 5. Fixed-volume comparison [D]

On each fixed rectangular torus with sides at least 3, with Wilson normalized by $E_W=\sum(1-u)$, one has $Z_W(b)\sim A_T b^{-(3v-1)}$, $0<A_T<\infty$. I give the argument of [monotonicity-cert](../monotonicity-cert/README.md#L70) using the [OSA15 coordinates](../osare-astra-15/README.md#L115).

After tree gauge fixing, three axial holonomies $H_i$ and $2v-2$ independent faces remain as Haar coordinates. Briefly, fix nonwrapping links along 1, then along 2 in the initial plane and along 3 on the initial line. From faces 23 reconstruct links 3 on the plane and then wrapping links 2 from the axis, from 12 and 13 propagate transverse links along 1, finally reconstruct wrapping links 1 from the axis along a transverse tree. Each selected face introduces a single unknown link with unchanged Haar measure.

The flat locus has trivial selected faces and commuting holonomies (realize them on all wrapping links). The energy controls both the sum of squared chordal distances of selected faces from 1 and $\sum_{i<j}|x_i\times x_j|^2$, $x_i=\operatorname{Im}H_i$, up to positive torus constants. Indeed the commutator distance from 1 is $2|x_i\times x_j|$ and the fundamental rectangle boundary is a product of conjugated faces by cancellation of interior edges. Apply the triangle and Cauchy inequalities. Where $x_i\ne0$, alignment of the other two vectors with its axis imposes four independent transverse constraints (two orthogonal components per quaternion, even at central poles). Together with the selected faces this gives $6v-2$ normal coordinates. The smooth energy vanishes on the flat locus and the quadratic lower bound makes the normal Hessian positive. Outside a neighbourhood of central triples, a partition of unity and rescaling normals by $b^{-1/2}$ give by dominated convergence a finite rescaled limit, positive on every open flat patch. Away from the minima the cost is exponential.

For $\max|x_i|=r_*<\eta<1/2$ vector densities are bounded. The selected faces cost $O_T(b^{-3v+3})$ by Gaussian integration in three dimensions each. The largest vector contributes $O(r_*^2\,dr_*)$, the two longitudinal coordinates $O(r_*^2)$, the four transverse ones $O_T(b^{-2}r_*^{-4})$ by the cross products. Thus this region weighs $O_T(\eta)$ after rescaling. Removing the cutoff proves the claimed equivalent.

For one finite component the probability of flatness is $q^{v-1+3-3v}$, counting tree values and three free holonomies. For all three it is $q^{6-6v}$. On this event $E=\lambda E_W$, otherwise at least one face costs at least $2\lambda$. Thus

$$Z(b)=q^{6-6v} Z_W(\lambda b)+O(e^{-2\lambda b}),\qquad
Z(b)/Z_W(b)\sim q^{6-6v}\lambda^{1-3v}=q^{12v}.$$

The logarithm of the factor cancels in balanced differences. This explains the choice of $\lambda$. No uniformity in size or onset threshold, which is extremely far away ($\lambda b\gg1$, $\lambda=2^{-30}$; see §1).

## 6. Reproduction [D]

[Script](check.py) and [output](check.txt), from the root

~~~bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-17/check.py
~~~

Exact fractions, upper bounds rounded up and lower bounds down to 12 decimals. For $\exp z$ sum through degree 24, bounding the tail from term 25 with ratio at most $z/26$. A separate arithmetic check uses $(1+z/k)^k\le\exp z\le(1-z/k)^{-k}$, $k=4096$, directly squaring $y$ and using $\log(1+t)\ge t/(1+t)$. It gives $G\ge0.182726975815$. I also check $Z_A$ and $p_A$ without Fourier analysis at $y=22$ in the starting band for $A=1,\ldots,256$. Starting from unit mass at zero, the integer weight of each residue of the sum becomes at each step the previous total plus $(y-1)$ times its own previous weight. For a nonzero last face and zero sum, count the previous weight outside zero. These checks complement the proof of the identities above. `check.py` checks **only** the arithmetic and the recurrence of one plane at $y=22$: not the plane counting, positivity or §5. The plane counting is verified in the referee's [`indep.py` B](../review-osare-astra-17/indep.py).

## Priority

Targeted search on 22/12/2026 on arXiv (22/12/2025–22/12/2026, imperfect web filters, also earlier hits) and Hexagon with “Potts lattice gauge”, “layered gauge”, “torus partition function”, “doubling defect”, “purity bootstrap”, “Wilson coupling induction”. Precedents for ingredients include the formally analogous trace of a 1D chain in the [one-dimensional clock model as $q\to\infty$ of Asorey et al.](https://arxiv.org/abs/hep-lat/9305022) (abstract only), [Potts gauge theory](https://arxiv.org/abs/2207.08339) and [correlations by Duncan–Schweinhart](https://arxiv.org/abs/2607.02434). Conceptual precedent: [van Enter–Shlosman](https://arxiv.org/abs/cond-mat/0306362) (Commun. Math. Phys. 255 (2005) 21–32) prove first-order transitions in dimension $\ge3$ for gauge models with continuous symmetry whose action is sufficiently nonlinear in the trace but linear in the inverse temperature. They treat neither $e$ nor $(R_G)$, but already show that linearity in the coupling and positivity do not prevent an abrupt change of regime. I compared the [Hexagon note §9.2](https://hexagonmath.org/2612.02333v2), the [local bibliography](../note-continuum-2026/refs.bib), [Chatterjee, abstract](https://arxiv.org/abs/1803.01950), [OSA15 and the limits of its argument](../review-osare-astra-15/README.md#L44). Here the action changes with a linear coefficient and no reparametrization. Relative to [OSA12](../osare-astra-12/README.md#L11) I use the exact plane spectrum for a counterexample, avoiding comparison of effective Wilson actions as in the [closed routes](../nucleus-state/README.md#L82).

Sussman–Alpöge lines 18756–18762 assume box control, see bibliography lines 43207–43217. [Grover](https://arxiv.org/pdf/2611.07400) and [rStation](https://rstation.ai/problems/yang_mills/papers/4), including bibliography sections, concern purity propagation. For OpenAI I could check the [record](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf), [secondary references](https://mathcommunity.github.io/oai-math-revised/papers/The-periodic-spin-one-Haldane-gap-September-24-2026/) and [local review](../review-priority-purity/README.md#L11), without direct verification of the PDF and its references. No match for this quantitative test in the portions checked. **Priority to be verified.**

## What is not proved

The rule for Wilson SU(2) in 3D remains open. The counterexample excludes a deduction from the properties in §1 alone, even with the asymptotics of §5. It does not preserve exact Wilson seed values, the single-link conditional law, the connected group or a single identical fundamental representation on all faces. Nor does it preserve canonical scaling $a\propto1/\beta$: in the band the SU(2) factor is inert (effective coupling $\lambda\beta\approx2\cdot10^{-9}$) and only a stack of two-dimensional $\mathbb Z_{32}$ theories matters, whose correlation area grows by a factor 14–16 from $\beta$ to $2\beta$ [N, referee], against 4 for canonical scaling. The disconnected group is not essential: a $U(1)^3$ variant gives $G(8)\ge0.198380$ ([referee, §2](../review-osare-astra-17/README.md), with Ginibre's inequality cited from memory; for it the bound on $|e'|$ is only [N], the variance is not controlled and the asymptotics are not Wilson's). Proofs using the explicit SU(2) weight, a quantitative scaling law, or ultraviolet control that is uniform or has an explicit threshold therefore remain possible. No assumption of every possible Wilson monotonicity is made. One needs a hypothesis excluding, for instance, the growth of the many finite modes in §3 in the band of interest. No particular perturbative coefficient follows as necessary or sufficient.
