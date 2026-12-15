# OSA4 · Quattro punti sulla semiretta

13 dicembre 2026 · Non rivisto. [D] dimostrato, anche sotto ipotesi esplicite, [cert] certificato con ipotesi, [N] numerico, [C] congettura, [S] scenario. Nessun nuovo [cert]. **Il gap uniforme nel continuo resta aperto.** Il risultato principale è un sostituto locale di (Mδ) per semirette fitte. Vale anche per semi che oscillano in β.

Uso SU(2) Wilson periodico 3D e le [convenzioni CP](../continuum-push/README.md#L48). Sul cubo di lato n scrivo $F_n=\log Z_n$, $\delta_n=F_n-n^3P$, $\Delta_n=8F_n-F_{2n}$. Uso [D1–D4](../bh-foundation/README.md#L113) e il criterio a
$e(l)=2\log Z(l,2l,2l)-F_{2l}$ di Sussman–Alpöge, YMM2 §18, (57), nella versione verificata nel progetto. Le deduzioni sotto sono mie.

## 1 · Interpolare dopo il raddoppio

**Idea.** A ogni β campionato si conosce il seme a una taglia diversa. Allargare quattro scatole alla stessa taglia costa poco dopo due raddoppi. Si può allora interpolare un solo difetto finito. I due coefficienti negativi aiutano.

**[D] Criterio.** Siano $\beta_j=jh$, $h>0$, $l_j/\beta_j\to t>0$ con $l_j$ interi. Per ogni j grande si assuma

1. $e(l_j;\beta_j)\le0.05$. Basta [P3* di CP](../continuum-push/README.md#L157) su questa griglia perché $e\le\Delta\le8\delta$.
2. Con $n=4\max_{i=j-1}^{j+2} l_i$, sul solo intervallo $[\beta_{j-1},\beta_{j+2}]$ valga
$$
 h^4\left(8\kappa_4(S_n)-\kappa_4(S_{2n})\right)\le0.6,\qquad
 S_n=\sum_p\tfrac12\operatorname{tr}U_p .
$$
Qui $\kappa_4$ è il quarto momento centrato meno tre volte la varianza al quadrato nella misura di Wilson alla β corrente.

Allora **per ogni β grande** esiste $n/\beta\to4t$ con $\Delta_n<0.0449$. In particolare $n/\beta\le5t$ definitivamente e $m/g^2>0.306/(20t)$ per il [criterio del progetto](../continuum-push/README.md#L55). Si tratta di uniformità reticolare, senza costruzione della teoria limite.

*Prova.* D4 dà $\delta_{4l_i}\le0.01655(12.9\cdot0.05)^4$. Per D1 la densità non cresce allungando i lati, e $(n/(4l_i))^3\le1.01$ definitivamente. Quindi ai quattro nodi
$$
 0\le\Delta_n\le B=8\cdot1.01\cdot0.01655\cdot0.645^4 .
$$
In $x=(\beta-\beta_j)/h\in[0,1]$ i pesi esterni di Lagrange sui nodi $-1,0,1,2$ sono non positivi e sommano a $-x(1-x)/2$. Il cubico è al più $5B/4$. Il prodotto del resto è $x(1-x)(2+x(1-x))\le9/16$, positivo all'interno. Per derivazione sotto l'integrale finito $F_n^{(4)}=\kappa_4(S_n)$. Dunque
$$
 \Delta_n\le5B/4+3\cdot0.6/128<0.0430 .
$$
Questo prova la tesi. Anche semi $e\le0.069$ bastano sostituendo 4 con 16 nella taglia e 5 con 17 nel limite su $n/\beta$, poiché $0.8901^{16}<0.645^4$.

**Che cosa chiedere all'UV.** [C] Basterebbe $|\kappa_4(\beta S_m)|=O(m^3)$ per $m=n,2n$ a taglia fisica in un compatto positivo. Si avrebbe $O(1/\beta)$ per il quarto cumulante grezzo, senza cancellare i volumi. La stessa prova vale su griglie non uniformi con passi consecutivi di rapporto tendente a 1 e passo $o(\beta^{1/4})$ sotto questa [C]. Infatti i pesi riscalati convergono uniformemente a quelli sopra e il resto tende a zero. Non copre una griglia geometrica.

**[D] Condizione sufficiente alternativa.** Basta che per i due cubi Z sia senza zeri nel disco complesso di centro β e raggio $R=\beta^p$, $3/4<p<1$. Sottrarre $3m^3z$ da $\log Z_m(z)$ dà una funzione analitica con parte reale non positiva. Al centro la perdita è $O(m^3\log\beta)$ restringendo ogni link a distanza $\beta^{-1/2}$ dall'identità (massa Haar almeno $c\beta^{-3/2}$ per link, costo d'azione limitato per placchetta). Il quarto coefficiente è in modulo al più due volte questa perdita divisa per $R^4$, prendendo il coefficiente di Fourier della parte reale su cerchi interni e usando la media. Quindi $F_m^{(4)}=o(1)$. Nessuna regione simile è provata qui per Wilson.

**Banco e verdetto.** [D] Per $d$ gaussiane indipendenti di precisione β, $F=-d\log\beta/2+\mathrm{cost.}$ dà $3d/\beta^4$. La convessità da sola lascia invece $F=\log\cosh(k(\beta-b))$ con $-F^{(4)}(b)=2k^4$, il segno pericoloso del cubo grande. [N] Sul modello del §2, interpolando $\delta$ in $\sqrt\beta$ a passo 1, gli errori assoluti al centro per $j=8,16,32$ sono circa $1.37\,10^{-5},8.65\,10^{-7},2.96\,10^{-8}$ (dettagli sotto). La via elimina il problema del segno fra nodi. Resta il seme lungo tutta la griglia.

## 2 · Raffinare con una correzione additiva

**[D] SU(2) Wilson 2D.** Una piccola variazione della scala consente il confronto termine per termine. Uso lo [sviluppo sul toro e il lemma di Riccati](../lemma-P-2d/README.md#L27), con **eccesso di log Z**, distinto dal deficit di twist lì indicato con δ. Per area A,
$$
 D(A,b)=\log\sum_{j\ge0} u_j(b)^A,\quad u_j=\prod_{k=1}^j R_k,\quad R_k=I_{k+1}/I_k.
$$
Per $b>1$, $r\ge1$, $0<b'\le r^2(b-1)$,
$$
 D(r^2 A,b')\le D(A,b).
$$
Infatti con $a=k+1/2$ si ha $R_k(x)\le e^{-\operatorname{arsinh}(a/x)}$ e $R_k(b)\ge y=e^{-\operatorname{arsinh}(a/(b-1))}$. Per quest'ultima stima y parte da zero a 1 e
$$
 y'/y=\frac a{(b-1)\sqrt{(b-1)^2+a^2}}\le\frac{2a}{b(b-1)}=(1-2ay/b-y^2)/y
$$
poiché $a\ge1.5$ e $b\le2\sqrt{(b-1)^2+a^2}$. Confrontare con Riccati. La concavità di arsinh dà $R_k(b')^{r^2}\le y$. Moltiplicare e sommare. Da un solo seme quadrato di lato N basta scegliere $N'=\lceil N\sqrt{b'/(b-1)}\rceil$ per ogni $b'\ge b$. La perdita asintotica nel lato fisico rispetto al seme è un fattore $\sqrt{b/(b-1)}$.

**Banco.** [N] Per $A=4b$, valori di D in ordine grossolano, raffinato a $4b$, raffinato a $4(b-1)$, arrotondati al più vicino:

|b|base|4b|4(b−1)|
|---|---|---|---|
|4|0.00123554|0.00204831|0.00023923|
|64|0.00236214|0.00244696|0.00222407|

**Verdetto.** [S] In 3D cercare $\delta_{rN}(r(\beta-c))\le\delta_N(\beta)$ per $r\in[2,4]$, $rN$ intero, con c fisso positivo. Per coprire β reali servirebbe anche una fascia, ad esempio $r(\beta-c-1)\le\beta'\le r(\beta-c)$ (aumentare 1 se necessario per l'arrotondamento). L'iterazione diadica costa una quantità finita in $\beta/2^j$ perché la perdita al passo j è $c/2^j$ partendo da j=0. In 3D manca l'ordinamento dei pesi dopo il blocco, già il [confronto delle azioni](../nucleus-state/README.md#L82) lascia errori estensivi. Nessun trasferimento dal seme a 1.80.

## 3 · Il flusso alla scala fisica

**[D] Dal seme al flusso.** Per qualunque intero $n\ge3$ con $\Delta_n\le0.0449$, porre $s=\log(1/0.00028)/4$. Per ogni $M\ge n$,
$$
 z_-(M,M,M)\le e^{-sM^2/n^2},\qquad E_{\rm odd}(M)\ge sM/n^2,\qquad
 \sigma/g^4\ge s\beta^2/(16n^2)
$$
per la tensione come esponente d'area nei limiti di cubi. Qui $E$ è in unità reticolari, quindi $E_{\rm odd}/g^2$ in unità fisiche è $\beta E_{\rm odd}/4$. Con $n\le5t\beta$ il limite inferiore fisico cresce almeno come $sM/(100t^2\beta)$.

*Prova per riscalamento.* Nella [prova OSA3](../osare-astra-3/README.md#L19) con le [precisazioni ROA3](../review-osare-astra-3/README.md#L25) sostituire la base 4 con n e $L=8h$ con $2nh$, h diadico. La mappa stretta su $e(n)$ dà ancora $12.9e(2n)<0.274$. I tempi iniziali 16,20 diventano $4n,5n$, poi $26hL,34hL$ sono interi. Tutte le stime usano rapporti, $u_L=L\log(\lambda_0/\lambda_-)$ e difetti adimensionali. I tre intervalli in M iniziano a $n,4n,32n$ e l'esponente finale è $h^2(M/L)^2=M^2/(4n^2)$. S2 e S4 concludono. Costanti [cert] ereditate.

**[D] Ritorno parziale con una sola sezione.** Sulla fetta $(2l)^2$ assumere $\sum_{j>0}e^{-lE_j/2}\le0.30$ e $lE_j\ge5$ sia per gli eccitati neutri sia per ogni stato dispari in almeno una direzione. Allora $e(l)\le2\sum_{j>0}e^{-lE_j}\le0.60e^{-5/2}<0.060$ dalla traccia normalizzata al vuoto. D4 dà $\delta_{16l}\le0.01655\cdot0.8901^{16}<1/160$. Questo basta per P3δ lungo la successione se il limite esiste, e per il §1 con la variante 16. Un minorante dispari $E\ge cM/\beta^2$ paga la sua parte se $2c(l/\beta)^2\ge5$. Applicarlo dopo aver ottenuto il seme sarebbe circolare.

**Banco e limite.** [D] Tre eccitati con $e^{-lE/2}=1/13$ danno $e^{e(l)}=7396/7141$. Aggiungere invece un doppietto neutro indipendente con energie $0,\epsilon$ conserva il minimo dispari e aggiunge $2\log(1+e^{-l\epsilon})-\log(1+e^{-2l\epsilon})\to\log2$ per $l\epsilon\to0$. È un ostacolo spettrale, non un modello Wilson. Lo scenario U(1) 3D del quesito con $\sigma/g^4\to0$ esclude proprio semi uniformi se valgono le analoghe implicazioni d'area. Qui si usa il centro di ordine due di SU(2) e si richiedono dati termici e neutri indipendenti. Il solo flusso non chiude P3.

**Priorità.** §1. Cercare prima un limite in modulo per il cumulante connesso di quattro azioni riscalate, sommato su tre posizioni a placchetta iniziale fissa, sui soli cubi n e 2n. Per traslazione un limite $o(\beta)$ per orientazione basta già a passo fisso. Verificare nel settore di piccolo campo se la stima sopravvive all'integrazione dei modi costanti. Restano anche i grandi campi e il seme.

**Riproduzione** dalla radice, [script](check.py) e [output](check.out).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-4/check.py
```

[N] Bessel scalate fino a indice 24, controllo indipendente con serie decimali a 55 cifre fino a indice 12, scarto massimo osservato sotto $3\,10^{-16}$ sui raffinamenti. Per l'interpolazione $n=2(j+2)$, centro $j+1/2$. Per entrambi i test la coda da indice 13 è al più $q^{12}/(1-q)$ con $q=\exp[-n^2\operatorname{arsinh}(1.5/b)]$ per il rapporto di Riccati (qui b è il coupling effettivo). [N] Scarto massimo osservato sui residui di interpolazione rispetto alle serie decimali inferiore a $5\,10^{-16}$, senza garanzia di intervallo.

## English version

# OSA4 · Four points on the ray

13 December 2026 · Unreviewed. [D] proved, including implications under explicit hypotheses, [cert] certified with hypotheses, [N] numerical, [C] conjecture, [S] scenario. No new [cert]. **The uniform continuum gap remains open.** The main result is a local replacement for (Mδ) on densely sampled rays. It also works for seeds oscillating in β.

I use periodic 3D Wilson SU(2) and the [CP conventions](../continuum-push/README.md#L48). On a cube of side n write $F_n=\log Z_n$, $\delta_n=F_n-n^3P$, $\Delta_n=8F_n-F_{2n}$. I use [D1–D4](../bh-foundation/README.md#L113) and the criterion at
$e(l)=2\log Z(l,2l,2l)-F_{2l}$ of Sussman–Alpöge, YMM2 §18, (57), in the version checked in this project. The deductions below are mine.

## 1 · Interpolate after doubling

**Idea.** At each sampled β we know the seed at a different size. Enlarging four boxes to the same size costs little after two doublings. We can then interpolate a single finite defect. The two negative coefficients help.

**[D] Criterion.** Let $\beta_j=jh$, $h>0$, $l_j/\beta_j\to t>0$ with integral $l_j$. For every sufficiently large j assume

1. $e(l_j;\beta_j)\le0.05$. [CP's P3*](../continuum-push/README.md#L157) on this grid suffices since $e\le\Delta\le8\delta$.
2. With $n=4\max_{i=j-1}^{j+2} l_i$, on just the interval $[\beta_{j-1},\beta_{j+2}]$ assume
$$
 h^4\left(8\kappa_4(S_n)-\kappa_4(S_{2n})\right)\le0.6,\qquad
 S_n=\sum_p\tfrac12\operatorname{tr}U_p .
$$
Here $\kappa_4$ is the fourth central moment minus three times the squared variance in the Wilson measure at the current β.

Then **for every large β** there exists $n/\beta\to4t$ with $\Delta_n<0.0449$. In particular $n/\beta\le5t$ eventually and $m/g^2>0.306/(20t)$ by the [project criterion](../continuum-push/README.md#L55). This gives lattice uniformity without constructing the limiting theory.

*Proof.* D4 gives $\delta_{4l_i}\le0.01655(12.9\cdot0.05)^4$. By D1 the density does not increase when sides grow, and $(n/(4l_i))^3\le1.01$ eventually. Thus at the four nodes
$$
 0\le\Delta_n\le B=8\cdot1.01\cdot0.01655\cdot0.645^4 .
$$
At $x=(\beta-\beta_j)/h\in[0,1]$ the outer Lagrange weights on nodes $-1,0,1,2$ are nonpositive and sum to $-x(1-x)/2$. The cubic is at most $5B/4$. The remainder product is $x(1-x)(2+x(1-x))\le9/16$, positive in the interior. Differentiating under the finite integral gives $F_n^{(4)}=\kappa_4(S_n)$. Hence
$$
 \Delta_n\le5B/4+3\cdot0.6/128<0.0430 .
$$
This proves the claim. Even seeds $e\le0.069$ suffice upon replacing 4 by 16 in the size and 5 by 17 in the bound on $n/\beta$, since $0.8901^{16}<0.645^4$.

**What to ask of the UV.** [C] It would suffice to have $|\kappa_4(\beta S_m)|=O(m^3)$ for $m=n,2n$ with physical size in a compact positive interval. This gives $O(1/\beta)$ for the raw fourth cumulant without volume cancellation. The same proof works on nonuniform grids with consecutive step ratios tending to 1 and step $o(\beta^{1/4})$ under this [C]. Indeed the rescaled weights converge uniformly to the above ones and the remainder tends to zero. This does not cover geometric grids.

**[D] Alternative sufficient condition.** It suffices that for both cubes Z have no zeros in the complex disc centered at β of radius $R=\beta^p$, $3/4<p<1$. Subtracting $3m^3z$ from $\log Z_m(z)$ gives an analytic function with nonpositive real part. At the center the loss is $O(m^3\log\beta)$ by restricting each link to distance $\beta^{-1/2}$ from the identity (Haar mass at least $c\beta^{-3/2}$ per link, bounded action cost per plaquette). The fourth coefficient has modulus at most twice this loss divided by $R^4$, by taking the Fourier coefficient of the real part on interior circles and using the mean value property. Thus $F_m^{(4)}=o(1)$. No such region is proved here for Wilson.

**Test and verdict.** [D] For $d$ independent Gaussians of precision β, $F=-d\log\beta/2+\mathrm{const.}$ gives $3d/\beta^4$. Convexity alone allows $F=\log\cosh(k(\beta-b))$ with $-F^{(4)}(b)=2k^4$, the dangerous sign for the large cube. [N] In the model of §2, interpolating $\delta$ in $\sqrt\beta$ with step 1, absolute midpoint errors for $j=8,16,32$ are about $1.37\,10^{-5},8.65\,10^{-7},2.96\,10^{-8}$ (details below). This route eliminates the sign issue between nodes. The seed on the entire grid remains necessary for this argument.

## 2 · Refine with an additive correction

**[D] 2D Wilson SU(2).** A small scale change allows termwise comparison. I use the [torus expansion and Riccati lemma](../lemma-P-2d/README.md#L27), with **log Z excess**, distinct from the twist deficit called δ there. For area A,
$$
 D(A,b)=\log\sum_{j\ge0} u_j(b)^A,\quad u_j=\prod_{k=1}^j R_k,\quad R_k=I_{k+1}/I_k.
$$
For $b>1$, $r\ge1$, $0<b'\le r^2(b-1)$,
$$
 D(r^2 A,b')\le D(A,b).
$$
Indeed with $a=k+1/2$ we have $R_k(x)\le e^{-\operatorname{arsinh}(a/x)}$ and $R_k(b)\ge y=e^{-\operatorname{arsinh}(a/(b-1))}$. For the latter bound y starts at zero at 1 and
$$
 y'/y=\frac a{(b-1)\sqrt{(b-1)^2+a^2}}\le\frac{2a}{b(b-1)}=(1-2ay/b-y^2)/y
$$
since $a\ge1.5$ and $b\le2\sqrt{(b-1)^2+a^2}$. Compare with Riccati. Concavity of arsinh gives $R_k(b')^{r^2}\le y$. Multiply and sum. From a single square seed of side N choose $N'=\lceil N\sqrt{b'/(b-1)}\rceil$ for every $b'\ge b$. The asymptotic physical side cost relative to the seed is a factor $\sqrt{b/(b-1)}$.

**Test.** [N] For $A=4b$, D values in order coarse, refined at $4b$, refined at $4(b-1)$, rounded to nearest:

|b|base|4b|4(b−1)|
|---|---|---|---|
|4|0.00123554|0.00204831|0.00023923|
|64|0.00236214|0.00244696|0.00222407|

**Verdict.** [S] In 3D seek $\delta_{rN}(r(\beta-c))\le\delta_N(\beta)$ for $r\in[2,4]$, integral $rN$, fixed positive c. To cover real β one would also need a band, e.g. $r(\beta-c-1)\le\beta'\le r(\beta-c)$ (increase 1 if necessary for rounding). Dyadic iteration costs a finite amount in $\beta/2^j$ since the loss at step j is $c/2^j$ starting at j=0. In 3D there is no available ordering of weights after blocking, and [action comparison](../nucleus-state/README.md#L82) already leaves extensive errors. No transport from the seed at 1.80.

## 3 · Flux at physical scale

**[D] From seed to flux.** For any integer $n\ge3$ with $\Delta_n\le0.0449$, put $s=\log(1/0.00028)/4$. For every $M\ge n$,
$$
 z_-(M,M,M)\le e^{-sM^2/n^2},\qquad E_{\rm odd}(M)\ge sM/n^2,\qquad
 \sigma/g^4\ge s\beta^2/(16n^2)
$$
for tension as an area exponent in cube limits. Here $E$ is in lattice units, so physical $E_{\rm odd}/g^2$ is $\beta E_{\rm odd}/4$. With $n\le5t\beta$ the physical lower bound grows at least as $sM/(100t^2\beta)$.

*Proof by rescaling.* In the [OSA3 proof](../osare-astra-3/README.md#L19) with the [ROA3 clarifications](../review-osare-astra-3/README.md#L25) replace base 4 by n and $L=8h$ by $2nh$, h dyadic. The tight map on $e(n)$ still gives $12.9e(2n)<0.274$. Initial times 16,20 become $4n,5n$, then $26hL,34hL$ are integers. All bounds use ratios, $u_L=L\log(\lambda_0/\lambda_-)$ and dimensionless defects. The three M intervals start at $n,4n,32n$ and the final exponent is $h^2(M/L)^2=M^2/(4n^2)$. S2 and S4 conclude. Inherited [cert] constants.

**[D] Partial converse with a single section.** On the $(2l)^2$ slice assume $\sum_{j>0}e^{-lE_j/2}\le0.30$ and $lE_j\ge5$ both for neutral excitations and for every state odd in at least one direction. Then $e(l)\le2\sum_{j>0}e^{-lE_j}\le0.60e^{-5/2}<0.060$ by the vacuum-normalized trace. D4 gives $\delta_{16l}\le0.01655\cdot0.8901^{16}<1/160$. This suffices for P3δ along the sequence if the limit exists, and for §1 with the 16 variant. An odd bound $E\ge cM/\beta^2$ covers its part if $2c(l/\beta)^2\ge5$. Applying it after obtaining the seed would be circular.

**Test and limitation.** [D] Three excitations with $e^{-lE/2}=1/13$ give $e^{e(l)}=7396/7141$. Adding an independent neutral doublet with energies $0,\epsilon$ preserves the odd minimum and adds $2\log(1+e^{-l\epsilon})-\log(1+e^{-2l\epsilon})\to\log2$ as $l\epsilon\to0$. This is a spectral obstruction, not a Wilson model. The 3D U(1) scenario in the question with $\sigma/g^4\to0$ excludes uniform seeds if the analogous area implications hold. Here we use the order-two center of SU(2) and require independent thermal and neutral data. Flux alone does not close P3.

**Priority.** §1. First seek a bound on the absolute value of the connected cumulant of four rescaled actions summed over three positions at a fixed initial plaquette, on cubes n and 2n only. By translation invariance an $o(\beta)$ bound per orientation already suffices at fixed step. Check in the small-field sector whether the estimate survives integration over constant modes. Large fields and the seed also remain.

**Reproduction** from the root, [script](check.py) and [output](check.out).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-4/check.py
```

[N] Scaled Bessel functions through index 24, independent check with 55-digit decimal series through index 12, maximum observed discrepancy below $3\,10^{-16}$ on refinements. For interpolation $n=2(j+2)$, midpoint $j+1/2$. For both tests the tail from index 13 is at most $q^{12}/(1-q)$ with $q=\exp[-n^2\operatorname{arsinh}(1.5/b)]$ by the Riccati ratio (here b is the actual coupling). [N] Maximum observed discrepancy in interpolation residuals relative to decimal series below $5\,10^{-16}$, without interval guarantee.
