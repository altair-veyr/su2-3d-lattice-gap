# OSA5 · Il seme e il quarto cumulante

14 dicembre 2026 · Non rivisto. [D] dimostrato (eventuali ipotesi esplicite), [N] numerico, [C] aperto. Nessun nuovo certificato Wilson 3D.

**Risultato [D].** Si può ammettere $e\le0.07583$ aumentando la scala. Una seconda riduzione identifica esattamente il costo delle variabili fini di due sezioni. Per l'interpolazione basta una regione senza zeri di esponente arbitrariamente piccolo se si aumentano ordine e taglia. **[C]** Mancano sia il seme uniforme sia quella regione.

## 1 · Un seme più debole [D]

[CP](../continuum-push/README.md#L48), [S1, D1–D4](../bh-foundation/README.md#L97), [OSA4](../osare-astra-4/README.md#L8), [referee Opus](../review-osare-astra-4/README.md#L45). SU(2) Wilson periodico 3D, Haar normalizzata, $S=\sum_p\mathrm{tr}(U_p)/2$, $F=\log\int e^{\beta S}$, $F_m=F(m,m,m)$, $\delta_m=F_m-m^3P$ con pressione infinita P. Pongo
$$
D(s;a,b)=2F(s,a,b)-F(2s,a,b),\quad e(l)=D(l;2l,2l),\quad\Delta_l=8F_l-F_{2l}.
$$

**Passo ottimo su una sezione fissa.** Con $p_i=\lambda_i^s/\sum_j\lambda_j^s$ per gli autovalori del trasferimento positivo, $u=\sum p_i^2=e^{-D}$. Quindi
$$
1-e^{-D(2s;a,b)}=2\sum_{i<j}(p_ip_j)^2/u^2
\le 2(\sum_{i<j}p_ip_j)^2/u^2=(e^D-1)^2/2 .
$$
Uguaglianza a rango due. Sia $W(A)=1/(1-(A-1)^2/2)$ per $1\le A<1+\sqrt2$. Partendo da $A\ge\exp e(l)$ formare
$$
B=A^2 W(A),\quad C=B^2 W(B),\qquad
\exp e(2l)\le W(C),\quad \exp\Delta_{2l}\le W(A)^4W(B)^2W(C).
$$
Infatti $B,C$ maggiorano gli esponenziali di $D(l;4l,2l),D(l;4l,4l)$. Allungando un lato trasverso si usa $F(l,2a,b)\le2F(l,a,b)$ e il costo residuo è $D(a;2l,b)$, con $a=2l$. Poi si raddoppia il tempo e si sommano i tre difetti con pesi 4,2,1. L'ottimalità a rango due non implica ottimalità simultanea.

[D] [check.py](check.py), [check.txt](check.txt) · $e(l)\le x\Rightarrow\exp\Delta_{ql}\le1.022,\ \exp e(ql)\le1.01$.

| $x$ | 0.050 | 0.069 | 0.075 | 0.0758 | 0.07583 |
|---|---:|---:|---:|---:|---:|
| $q$ | 4 | 16 | 64 | 512 | 4096 |

Taylor fino a 18 con coda $\le2x^{19}/19!$, arrotondamento superiore a multipli di $10^{-15}$. La coppia di limiti è invariante per l'iterazione. Per telescopio $\delta_{ql}\le0.022/7<1/160$. Questo dà P3* sui nodi a taglia moltiplicata per q quando $l_j=t\beta_j$ esattamente. Viceversa P3* dà $e\le\Delta\le8\delta<0.05$.

**Teorema condizionale [D].** Siano $h,t>0$, $\beta_j=jh$, $l_j/\beta_j\to t$ interi in taglia, $e(l_j;\beta_j)\le x$ definitivamente. Per $n=q\max_{j-1\le i\le j+2} l_i$ chiedere su $[\beta_{j-1},\beta_{j+2}]$
$$
\tag{K4} h^4\Delta_n^{(4)}=h^4[8\kappa_4(S_n)-\kappa_4(S_{2n})]\le0.6 .
$$
Ai nodi D1 dà $0\le\Delta_n\le8(1.01)0.022/7$ definitivamente. Sul passo centrale i pesi positivi sommano a $1+u/2$ e il prodotto nodale è $u(2+u)$, $u=y(1-y)$, $y=(\beta-\beta_j)/h$. Quindi per ogni β grande, $n/\beta\to qt$ e
$$
\Delta_n\le(9/8)8(1.01)0.022/7+3(0.6)/128=119367/2800000<0.04264 .
$$
Il guadagno costa taglia fisica e sposta (K4). Per $x=0.05$ conviene mantenere il più stretto $0.0402$ di Opus.

## 2 · Come verificare il seme

**Due sezioni [D].** Per l pari nel solo toro $l\times2l\times2l$, sia J la densità congiunta delle configurazioni spaziali opposte. Col nucleo simmetrico non negativo $A=T^{l/2}$ si ha $J(x,y)=A(x,y)^2/\mathrm{Tr}(A^2)$ tagliando il toro. Su quattro sezioni siano $P_2=J(x,y)J(x',y')$ e $Q_2=J(x,y')J(x',y)$. Per l'affinità $H(P,Q)=\int\sqrt{PQ}$ si ottiene
$$
e^{-e(l)}=H(P_2,Q_2)=\mathrm{Tr}(A^4)/\mathrm{Tr}(A^2)^2,\qquad
e(l)\le 2I_J(X;Y).
$$
Infatti con marginale μ, $\sqrt\mu$ è un vettore unitario, quindi $\|A\|_{\rm op}/\|A\|_{\rm HS}\ge H(J,\mu\otimes\mu)\ge\exp(-I_J/2)$ per Jensen sul logaritmo, e basta la quarta potenza. Così $I_J\le0.0375$ nat basta per $q=64$. Per l dispari il primo risultato del §1 resta valido.

**Errore necessario [D].** Applicare a ogni sezione la stessa proiezione grossolana, indicare con c i dati conservati e con barre le leggi proiettate. Disintegrando,
$$
e(l)=-\log H(\bar P_2,\bar Q_2)-\log(1-d),\quad
d=\frac{\int\sqrt{\bar P_2\bar Q_2}(c)[1-H(P_2(\cdot|c),Q_2(\cdot|c))]\,dc}{H(\bar P_2,\bar Q_2)} .
$$
La proiezione da sola dà un minorante. Basta che il primo termine sia $\le0.05$ e $d\le0.024$ (usare $-\log(1-d)\le d/(1-d)$). Il costo si somma in log su proiezioni annidate. Una via [C] è maggiorare il deficit condizionale medio a risoluzione $2^{-r}$ in unità di l con $C4^r e^{-c_0 2^r}$, includendo il peso delle eccezioni sotto la misura inclinata della formula. Serve anche il termine grossolano uniforme. Una stima per poche correlazioni locali non controlla questa affinità.

**Taglie iniziali [D].** A $t=1$, $l=\beta=4,6$, sostituire ogni peso traslato $\exp[\beta(1+\mathrm{tr}U_p/2)]$ col Taylor di grado 31,43 rispettivamente. L'errore nel log di ciascuna partizione è $\le0.001$ per il cubo doppio e metà per la scatola, da $24l^3(2l)^{k+1}/((k+1)!(1-2l/(k+2)))$ per il cubo. Gli integrali polinomiali sono razionali per momenti uniformi su $S^3$ (momenti dispari nulli, pari da gaussiane divise per il momento radiale). Basta maggiorare il rapporto polinomiale scatola²/cubo con $\exp(0.074)$ per ottenere $e\le0.075$. Manca la contrazione con errore controllato, potenzialmente enorme.

**Propagazione [D condizionale].** Per ogni intero $m\ge4$ sia $E_m=e(m;m/t)$. Basta $E_4,E_6\le0.05$ e
$$
E_m-E_{2\lfloor m/4\rfloor}\le c/m,\quad m\ge8\ \text{pari/even},\quad c\le0.1 .
$$
Risalendo fino a 4 o 6 il costo è $\le c/4$. Occorre includere $m=4r+2$, altrimenti restano buchi sulla griglia $h=2/t$. Questa stima [C] è indipendente dalla disintegrazione a reticolo fisso. Nei manoscritti SA Prop. C-361-13 e (M4)(ii), rr. 26743–52, 26809–18 il confronto a sorgente nulla cancella costanti locali su due cubi a rapporto L. Thm. C-361-5(1–7), rr. 26233–50 offre, sotto le ipotesi della costruzione, un criterio a un cutoff per BI, una variante rettangolare sotto (Hess) e una dicotomia per $\delta_\infty$. La soglia dichiarata supera $10^{10^{11}}$ siti per lato. Non fornisce né il valore iniziale né questo confronto a fattore due.

## 3 · Analiticità e cumulanti

**[D] Disco ridotto.** Per $m/\beta\in[a,b]\subset(0,\infty)$, $V=m^3$, $G(z)=e^{-3Vz}Z_m(z)$, si ha uniformemente
$$
\log G(s)=-3V\log s+O_{a,b}(V),\qquad \beta/4\le s\le2\beta .
$$
Per il minorante fissare un albero massimale (cambi di variabili Haar ai vertici), restringere i $2V+1$ link residui a distanza $s^{-1/2}$ dall'identità, massa $\ge c s^{-3/2}$ ciascuno, costo limitato per faccia. Per il maggiorante fissare i link temporali tranne la chiusura, tenere solo le $2(m-1)m^2$ facce temporali non di chiusura, integrare dall'ultima fetta. Ogni integrale è $\le C s^{-3/2}$ dalla densità $\sin^2\theta$ e $1-\cos\theta\ge2\theta^2/\pi^2$. Il difetto $O(m^2\log s)$ è assorbito.

Per convessità e monotonia $|(\log G)'|\le C_{a,b} V/\beta$ su $[\beta/2,\beta]$ (secante da $\beta/4$). Nel disco senza zeri di raggio $R\le\beta/2$, $\Re\log(G(z)/G(\beta))\le C_{a,b}VR/\beta$ per triangolare. Il coefficiente di Fourier della parte reale sottratta dal maggiorante ha modulo al più la media, dunque
$$
|F_m^{(k)}(\beta)|\le 2 k! C_{a,b} V/(\beta R^{k-1}),\quad k\ge2 .
$$
Basta $R/\beta^{2/3}\to\infty$ per (K4) a passo fisso. Con $R=c\beta$ segue $|\kappa_4(\beta S_m)|\le48 C_{a,b} V/c^3$. Alternativamente basta, per ogni orientazione iniziale, la somma dei moduli dei cumulanti connessi di quattro $\beta\,\mathrm{tr}U_p/2$ sulle altre tre facce, ripetizioni incluse, $\le C$ (totale $\le3CV$), o anche $o(\beta)$ per (K4).

**Aggirare (K4) [D].** Per $R=\beta^p$, $0<p<1$, scegliere k pari fisso con $(k-1)p>2$. Su k nodi consecutivi centrati sul passo, il resto è $O_k(h^k\beta^{2-(k-1)p})=o(1)$. La somma dei moduli dei pesi ha massimo finito sull'intervallo unitario. Si rende il contributo nodale arbitrariamente piccolo con altri raddoppi fissi prima di scegliere n comune (la mappa $W(C)-1=O((A-1)^2)$ contrae vicino a 1, oppure D4). Il disco serve sui due nuovi cubi per tutta la finestra.

## 4 · Portata del piccolo campo

**[D] Gaussiano e coefficiente formale.** Tolti gradienti e modi armonici, il rotore ha rango $d=2N_c'(V-1)$ (due polarizzazioni per momento non nullo, $N_c'=1,3$ colori algebrici). Per $X$ normale standard e B simmetrica il log generatore di $X^tBX/2$ è $-\mathrm{Tr}\log(1-zB)/2$, quindi $\kappa_4=3\mathrm{Tr}B^4$. Per l'azione riscalata B è l'identità, (K4) prima del fattore $h^4$ vale $-42N_c'/\beta^4$.

Per SU(2) porre $U=\exp(i g A\cdot\sigma/2)$, $g^2=4/\beta$. A olonomia banale e modo zero escluso, $\beta(1-\mathrm{tr}U_p/2)=|dA_p|^2/2+O(g)$ con $dA_p$ rotore lineare. Wick connesso dà solo cicli di quattro vertici quadratici, sommandoli si ritrova la traccia sopra, contatti inclusi. Il termine dispari svanisce. Anche il coefficiente $g^2$ è $O(V)$ nel settore perturbativo così vincolato. In gauge trasverso lineare il log della partizione ha a quest'ordine $-\langle V_4\rangle+\langle V_3^2\rangle_c/2$ più Haar e determinante FP, con $V_j$ vertici di grado j. Il quartico e i termini quadratici locali costano $O(V)$ perché $V^{-1}\sum_{p\ne0}\hat p^{-2}=O(1)$ per gusci, $\hat p_\mu=2\sin(p_\mu/2)$. Ogni cubico ha almeno una differenza (anche il fantasma per sommazione per parti nel determinante di divergenza della variazione di gauge). I cappi interni che lasciano una linea a momento zero spariscono. La coppia cubica per volume è limitata da
$$
\frac C{V^2}\sum_{p+q+r=0}'\frac{\hat p^2+\hat q^2+\hat r^2}{\hat p^2\hat q^2\hat r^2}=O(1)
$$
per cancellazione e due somme indipendenti. Il vertice FP quadratico in A ha una contrazione fantasma e una di A, entrambe limitate. Inserire quattro azioni totali equivale a $\beta^4\partial_\beta^4$ a volume fisso, quindi $c_m g^2$ diventa $24c_m g^2$. Questo conteggio super-rinormalizzabile non stima il resto.

**Limiti [C].** [Bałaban, CMP 102, (3)–(5)](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/46460/220_2005_Article_BF01229380.pdf?sequence=1#page=2) controlla densità efficaci reali con controtermini. Per usare i cluster occorrerebbe sommabilità dopo quattro derivate, oppure convergenza del log complesso inclusa l'integrazione finale. SA, sf-coin(a,b), rr. 1466–85 tratta sotto (H) supporti separati e specifica limiti per sovrapposizioni. Nessuno dei due passi qui letti dà (K4).

[BL e covarianze](https://arxiv.org/pdf/1106.0709) richiedono ipotesi di convessità da verificare nelle carte. Il gauge assiale lascia olonomie piatte, i modi costanti non commutanti iniziano al quartico. Per Helffer–Sjöstrand servirebbero stime spaziali dell'inverso e delle sue derivate. La sola curvatura positiva di Bakry–Émery non basta per somme generiche [D]. Aggiungere al potenziale gaussiano $\epsilon(\sum X_i/\sqrt V)^4$, $\epsilon>0$. Hessiana $\ge I$, ma per rotazione il cumulante della somma è $V^2$ volte quello unidimensionale, con derivata in zero da destra $-24$ per momenti gaussiani. Condizionando bisogna inoltre controllare le fluttuazioni delle medie e varianze condizionali. Scartare grandi campi di probabilità p costa al più $O(p(\beta V)^4)$ per espansione in momenti, quindi $p=O(\beta^{-13})$ basterebbe per estensività. Nessuna equivalenza stabilita con un problema aperto noto, nessuna falsificazione.

## 5 · Riproduzione [N]

[SU(2) 2D](../lemma-P-2d/README.md#L27), $Z=\sum_{j\ge1}(2I_j(\beta)/\beta)^{m^2}$. Per $m=\beta=4,6$, $\beta^4 F^{(4)}$ vale numericamente 55.61167308, 225.14242556 (16 contro 32 termini e serie indipendente, scarto sotto $2\,10^{-11}$, coda non certificata). U(1) libero 3D [D] 378,1290, senza settori di flusso. [test.py](test.py) e [output.txt](output.txt) preesistenti, [riesecuzione identica](replay.txt). Heat bath SU(2) 3D sui cubi, partenza fredda, 400 scarti, 12000 misure, jackknife a blocchi 400 (controllo 200). $\kappa_4(\beta S)/V$ rispettivamente $15.4\pm37.8,-77.6\pm110.0$ (un errore standard stimato, termalizzazione non verificata). Inconcludente.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python osare-astra-5/check.py
nice .venv/bin/python osare-astra-5/test.py
```

# English version

OSA5 · The seed and the fourth cumulant

14 December 2026 · Unreviewed. [D] proved (hypotheses explicit where applicable), [N] numerical, [C] open. No new 3D Wilson certificate.

**Result [D].** One can allow $e\le0.07583$ by increasing the scale. A second reduction identifies the exact cost of the fine variables on two slices. For interpolation a zero-free region of arbitrarily small positive exponent suffices if order and size are increased. **[C]** Both the uniform seed and such a region are missing.

## 1 · A weaker seed [D]

[CP](../continuum-push/README.md#L48), [S1, D1–D4](../bh-foundation/README.md#L97), [OSA4](../osare-astra-4/README.md#L8), [Opus review](../review-osare-astra-4/README.md#L45). Periodic 3D Wilson SU(2), normalized Haar, $S=\sum_p\mathrm{tr}(U_p)/2$, $F=\log\int e^{\beta S}$, $F_m=F(m,m,m)$, $\delta_m=F_m-m^3P$ with infinite-volume pressure P. Set
$$
D(s;a,b)=2F(s,a,b)-F(2s,a,b),\quad e(l)=D(l;2l,2l),\quad\Delta_l=8F_l-F_{2l}.
$$

**Optimal step on a fixed section.** With $p_i=\lambda_i^s/\sum_j\lambda_j^s$ for the positive transfer eigenvalues, $u=\sum p_i^2=e^{-D}$. Thus
$$
1-e^{-D(2s;a,b)}=2\sum_{i<j}(p_ip_j)^2/u^2
\le 2(\sum_{i<j}p_ip_j)^2/u^2=(e^D-1)^2/2 .
$$
Equality at rank two. Let $W(A)=1/(1-(A-1)^2/2)$ for $1\le A<1+\sqrt2$. Starting at $A\ge\exp e(l)$ form
$$
B=A^2 W(A),\quad C=B^2 W(B),\qquad
\exp e(2l)\le W(C),\quad \exp\Delta_{2l}\le W(A)^4W(B)^2W(C).
$$
Indeed $B,C$ bound the exponentials of $D(l;4l,2l),D(l;4l,4l)$. Doubling a transverse side uses $F(l,2a,b)\le2F(l,a,b)$ and leaves cost $D(a;2l,b)$, with $a=2l$. Then double time and sum the three defects with weights 4,2,1. Rank-two optimality does not imply simultaneous optimality.

[D] [check.py](check.py), [check.txt](check.txt) · $e(l)\le x\Rightarrow\exp\Delta_{ql}\le1.022,\ \exp e(ql)\le1.01$.

| $x$ | 0.050 | 0.069 | 0.075 | 0.0758 | 0.07583 |
|---|---:|---:|---:|---:|---:|
| $q$ | 4 | 16 | 64 | 512 | 4096 |

Taylor through 18 with tail $\le2x^{19}/19!$, rounding up to multiples of $10^{-15}$. The pair of bounds is invariant under iteration. Telescoping gives $\delta_{ql}\le0.022/7<1/160$. This yields P3* on the nodes at size multiplied by q when $l_j=t\beta_j$ exactly. Conversely P3* gives $e\le\Delta\le8\delta<0.05$.

**Conditional theorem [D].** Let $h,t>0$, $\beta_j=jh$, $l_j/\beta_j\to t$ with integer sizes, $e(l_j;\beta_j)\le x$ eventually. For $n=q\max_{j-1\le i\le j+2} l_i$ require on $[\beta_{j-1},\beta_{j+2}]$
$$
\tag{K4} h^4\Delta_n^{(4)}=h^4[8\kappa_4(S_n)-\kappa_4(S_{2n})]\le0.6 .
$$
At the nodes D1 gives $0\le\Delta_n\le8(1.01)0.022/7$ eventually. On the central step positive weights sum to $1+u/2$ and the nodal product is $u(2+u)$, $u=y(1-y)$, $y=(\beta-\beta_j)/h$. Thus for every large β, $n/\beta\to qt$ and
$$
\Delta_n\le(9/8)8(1.01)0.022/7+3(0.6)/128=119367/2800000<0.04264 .
$$
The gain costs physical size and shifts (K4). For $x=0.05$ retain Opus's tighter $0.0402$.

## 2 · How to test the seed

**Two slices [D].** For even l in just the $l\times2l\times2l$ torus, let J be the joint density of opposite spatial configurations. With the symmetric nonnegative kernel $A=T^{l/2}$ cutting the torus gives $J(x,y)=A(x,y)^2/\mathrm{Tr}(A^2)$. On four slices let $P_2=J(x,y)J(x',y')$ and $Q_2=J(x,y')J(x',y)$. For affinity $H(P,Q)=\int\sqrt{PQ}$ one obtains
$$
e^{-e(l)}=H(P_2,Q_2)=\mathrm{Tr}(A^4)/\mathrm{Tr}(A^2)^2,\qquad
e(l)\le 2I_J(X;Y).
$$
Indeed with marginal μ, $\sqrt\mu$ is a unit vector, hence $\|A\|_{\rm op}/\|A\|_{\rm HS}\ge H(J,\mu\otimes\mu)\ge\exp(-I_J/2)$ by Jensen on the logarithm, and the fourth power suffices. Thus $I_J\le0.0375$ nats suffices for $q=64$. For odd l the first result of §1 still applies.

**Required error [D].** Apply the same coarse projection to each slice, write c for retained data and bars for projected laws. Disintegration gives
$$
e(l)=-\log H(\bar P_2,\bar Q_2)-\log(1-d),\quad
d=\frac{\int\sqrt{\bar P_2\bar Q_2}(c)[1-H(P_2(\cdot|c),Q_2(\cdot|c))]\,dc}{H(\bar P_2,\bar Q_2)} .
$$
Projection alone gives a lower bound. It suffices that the first term be $\le0.05$ and $d\le0.024$ (use $-\log(1-d)\le d/(1-d)$). Costs add in log over nested projections. One route [C] is to bound the mean conditional deficit at resolution $2^{-r}$ in units of l by $C4^r e^{-c_0 2^r}$, including exceptional mass under the tilted law in the formula. The uniform coarse term is also needed. A few local correlations do not control this affinity.

**Starting sizes [D].** At $t=1$, $l=\beta=4,6$, replace each shifted weight $\exp[\beta(1+\mathrm{tr}U_p/2)]$ by Taylor degree 31,43 respectively. Log partition error is $\le0.001$ for the doubled cube and half for the box, by $24l^3(2l)^{k+1}/((k+1)!(1-2l/(k+2)))$ for the cube. Polynomial integrals are rational by uniform moments on $S^3$ (odd moments vanish, even ones from Gaussians divided by the radial moment). Bounding the polynomial box²/cube ratio by $\exp(0.074)$ suffices for $e\le0.075$. The potentially enormous contraction with controlled error is missing.

**Propagation [D conditional].** For every integer $m\ge4$ let $E_m=e(m;m/t)$. It suffices that $E_4,E_6\le0.05$ and
$$
E_m-E_{2\lfloor m/4\rfloor}\le c/m,\quad m\ge8\ \text{pari/even},\quad c\le0.1 .
$$
Tracing back to 4 or 6 costs $\le c/4$. Including $m=4r+2$ avoids holes on the grid $h=2/t$. This estimate [C] is separate from fixed-lattice disintegration. In the SA manuscripts Prop. C-361-13 and (M4)(ii), lines 26743–52, 26809–18 zero-source comparison cancels local constants on two cubes of ratio L. Thm. C-361-5(1–7), lines 26233–50 offers, under the construction assumptions, a one-cutoff BI criterion, a rectangular variant under (Hess) and a dichotomy for $\delta_\infty$. The stated threshold exceeds $10^{10^{11}}$ sites per side. It supplies neither the initial value nor this factor-two comparison.

## 3 · Analyticity and cumulants

**[D] Smaller disk.** For $m/\beta\in[a,b]\subset(0,\infty)$, $V=m^3$, $G(z)=e^{-3Vz}Z_m(z)$, uniformly
$$
\log G(s)=-3V\log s+O_{a,b}(V),\qquad \beta/4\le s\le2\beta .
$$
For the lower bound fix a spanning tree (Haar changes at vertices), restrict the remaining $2V+1$ links to distance $s^{-1/2}$ from identity, mass $\ge c s^{-3/2}$ each, bounded cost per face. For the upper bound fix temporal links except closure, retain only the $2(m-1)m^2$ nonclosing temporal faces, integrate from the last slice. Each integral is $\le C s^{-3/2}$ by density $\sin^2\theta$ and $1-\cos\theta\ge2\theta^2/\pi^2$. The $O(m^2\log s)$ deficit is absorbed.

By convexity and monotonicity $|(\log G)'|\le C_{a,b} V/\beta$ on $[\beta/2,\beta]$ (secant from $\beta/4$). In a zero-free disk of radius $R\le\beta/2$, $\Re\log(G(z)/G(\beta))\le C_{a,b}VR/\beta$ by triangle inequality. The Fourier coefficient of the upper bound minus that real part has modulus at most its mean, hence
$$
|F_m^{(k)}(\beta)|\le 2 k! C_{a,b} V/(\beta R^{k-1}),\quad k\ge2 .
$$
$R/\beta^{2/3}\to\infty$ suffices for fixed-step (K4). With $R=c\beta$ we get $|\kappa_4(\beta S_m)|\le48 C_{a,b} V/c^3$. Alternatively it suffices for each initial orientation to bound the absolute sum of connected cumulants of four $\beta\,\mathrm{tr}U_p/2$ over the other three faces, repetitions included, by C (total $\le3CV$), or even $o(\beta)$ for (K4).

**Bypassing (K4) [D].** For $R=\beta^p$, $0<p<1$, choose fixed even k with $(k-1)p>2$. On k consecutive nodes centered on the step the remainder is $O_k(h^k\beta^{2-(k-1)p})=o(1)$. The absolute weight sum has finite maximum on the unit interval. Make the nodal contribution arbitrarily small by further fixed doublings before choosing common n (the map $W(C)-1=O((A-1)^2)$ contracts near 1, or use D4). The disk is required on both new cubes throughout the window.

## 4 · Scope of small fields

**[D] Gaussian and formal coefficient.** Removing gradients and harmonic modes gives curl rank $d=2N_c'(V-1)$ (two polarizations per nonzero momentum, $N_c'=1,3$ algebra colors). For standard normal X and symmetric B the log generator of $X^tBX/2$ is $-\mathrm{Tr}\log(1-zB)/2$, hence $\kappa_4=3\mathrm{Tr}B^4$. For the scaled action B is identity, (K4) before multiplication by $h^4$ equals $-42N_c'/\beta^4$.

For SU(2) put $U=\exp(i g A\cdot\sigma/2)$, $g^2=4/\beta$. At trivial holonomy with zero mode excluded, $\beta(1-\mathrm{tr}U_p/2)=|dA_p|^2/2+O(g)$ with linear curl $dA_p$. Connected Wick contractions give only four-quadratic-vertex cycles, summing to the trace above including contacts. The odd term vanishes. Even the $g^2$ coefficient is $O(V)$ in this constrained perturbative sector. In linear transverse gauge the log partition at this order contains $-\langle V_4\rangle+\langle V_3^2\rangle_c/2$ plus Haar and FP determinant, with degree j vertices $V_j$. Quartic and local quadratic terms cost $O(V)$ since $V^{-1}\sum_{p\ne0}\hat p^{-2}=O(1)$ by shells, $\hat p_\mu=2\sin(p_\mu/2)$. Each cubic carries at least one difference (also for ghosts by summation by parts in the determinant of the divergence of the gauge variation). Tadpoles leaving one zero-momentum line vanish. The cubic pair per volume is bounded by
$$
\frac C{V^2}\sum_{p+q+r=0}'\frac{\hat p^2+\hat q^2+\hat r^2}{\hat p^2\hat q^2\hat r^2}=O(1)
$$
by cancellation and two independent sums. The FP vertex quadratic in A has one ghost and one A contraction, both bounded. Four total action insertions amount to $\beta^4\partial_\beta^4$ at fixed volume, so $c_m g^2$ becomes $24c_m g^2$. This superrenormalizable counting does not estimate the remainder.

**Limits [C].** [Bałaban, CMP 102, (3)–(5)](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/46460/220_2005_Article_BF01229380.pdf?sequence=1#page=2) bounds real effective densities with counterterms. Using clusters requires summability after four derivatives or complex log convergence including final integration. SA, sf-coin(a,b), lines 1466–85 treats separated supports under (H) and specifies limitations for overlaps. Neither step read here gives (K4).

[BL and covariances](https://arxiv.org/pdf/1106.0709) require convexity hypotheses to be checked in charts. Axial gauge leaves flat holonomies, noncommuting constant modes start at quartic order. Helffer–Sjöstrand would require spatial estimates on the inverse and its derivatives. Positive Bakry–Émery curvature alone is insufficient for general sums [D]. Add $\epsilon(\sum X_i/\sqrt V)^4$, $\epsilon>0$, to the Gaussian potential. Hessian $\ge I$, yet by rotation the sum cumulant is $V^2$ times the one-dimensional one, with right derivative at zero $-24$ by Gaussian moments. Conditioning also requires controlling fluctuations of conditional means and variances. Dropping large fields of probability p costs at most $O(p(\beta V)^4)$ by moment expansion, so $p=O(\beta^{-13})$ would suffice for extensivity. No established equivalence with a known open problem, no disproof.

## 5 · Reproduction [N]

[2D SU(2)](../lemma-P-2d/README.md#L27), $Z=\sum_{j\ge1}(2I_j(\beta)/\beta)^{m^2}$. For $m=\beta=4,6$, numerical $\beta^4 F^{(4)}$ is 55.61167308, 225.14242556 (16 versus 32 terms and independent series, discrepancy below $2\,10^{-11}$, tail uncertified). Free 3D U(1) [D] 378,1290, excluding flux sectors. Preexisting [test.py](test.py) and [output.txt](output.txt), [identical replay](replay.txt). 3D SU(2) heat bath on cubes, cold start, 400 discarded, 12000 measurements, block jackknife 400 (check 200). Respective $\kappa_4(\beta S)/V$ estimates $15.4\pm37.8,-77.6\pm110.0$ (one estimated standard error, thermalization unchecked). Inconclusive.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python osare-astra-5/check.py
nice .venv/bin/python osare-astra-5/test.py
```

