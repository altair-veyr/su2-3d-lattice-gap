# OSA6 · Due sezioni a n = 4, 6

**Non rivisto.** [D] dimostrato, [N] numerico, [S] scenario. Il test più promettente a $\ell_m=9$ usa solo due tracce, senza gap o conteggio. Le misure suggeriscono il passaggio a 0.05, senza certificazione. A 8 il risultato dipende molto di più dalle ipotesi.

### 1 · Che cosa misurare [D]

[OSA5 §§1–2](../osare-astra-5/README.md#L7), [twist §1](../center-twist/README.md#L27). SU(2) Wilson 3D periodico, Haar normalizzata, $l=n$ pari, sezione $(2n)^2$, trasferimento positivo con nucleo simmetrico non negativo. Scrivo $Z(u)=\mathrm{Tr}\,T^u$, $A=T^{n/2}$, $E_i=-\log(\lambda_i/\lambda_0)$, $p_i=\lambda_i^n/Z(n)$. Per $J=A(x,y)^2/Z(n)$, $\mu(x)=T^n(x,x)/Z(n)$, affinità $H=\int\sqrt{J\mu\mu}$,
$$
s=-\log p_0=\log(1+\sum_{i>0}e^{-nE_i}),\quad
s\le e=2\log Z(n)-\log Z(2n)=-\log\sum p_i^2\le 2s\le-4\log H\le2I_J .
$$
Infatti $p_0^2\le\sum p_i^2\le p_0$, $\sqrt{p_0}=\|A\|_{op}/\|A\|_{HS}\ge H$ per il vettore unitario $\sqrt\mu$, poi Jensen. Il peso eccitato è $1-e^{-s}$. Inoltre $2s-e=\log(1+\sum_{i>0}e^{-2nE_i})\le(e^s-1)^2$. Quindi a soglia comune su $e,2s,2I$ la richiesta su I è la più forte. Per $q=4,512,64$ uso rispettivamente 0.05, 0.0758, 0.075.

La via diretta per e integra la placchetta media P su tutti gli orientamenti, $e'=24n^3(P_n-P_{2n})$ in β, $e(0)=0$. È un solo termine di Δ. Per s si può estrapolare $\log Z(n)-(n/u)\log Z(u)$ per $u\to\infty$ (da sotto), oppure controllare la coda come sotto. Per I servirebbe
$$
\mathbb E_J\log\frac{A(X,Y)^2 Z(n)}{T^n(X,X)T^n(Y,Y)} .
$$
Si potrebbero integrare in β i log delle partizioni a bordi fissati per ogni coppia campionata (pesi spaziali di bordo dimezzati per slab, derivate medie dell'azione, origine Haar). Costo di molte simulazioni interne e bias di quadratura. Nessuna stima affidabile qui. La stima non parametrica su $8n^2$ link SU(2) per sezione è impraticabile con questi campioni. Proiettare su pochi loop dà solo un minorante per Jensen.

### 2 · Una soglia senza gap [D]

Adatto [OSA2 §3](../osare-astra-2/README.md#L49) a **tutti** i settori. Pongo $r_i=e^{-nE_i/2}$, $R=\sum_{i>0}r_i$,
$$
K=e^{4L}=Z(n/2)^4/Z(2n)=(1+R)^4/(1+\sum_{i>0}r_i^4).
$$
Poiché $\sum r_i^4\le\min(R,R^4)$ sugli eccitati, da $L\le h$ segue $R\le a_0=e^{4h/3}-1$. Itero otto volte $a\gets\min(a,e^h(1+a^4)^{1/4}-1)$. Con $nE_i\ge g$ per ogni eccitato,
$$
e\le2s\le U(h,g)=2\log(1+\min(a^2,a e^{-g/2})).
$$
Basta $g=0$ per usare il quadrato. **Se $K\le1.79$ allora $e<0.05$**. Infatti $1.22^3>1.79$, dunque $R<0.22$, poi $1.158^4>1.79(1+0.22^4)$ dà $R<0.158$ e $2R^2<0.05$. Il guadagno è quadratico quando R è piccolo. Il solo gap lascia arbitraria la molteplicità.

### 3 · Dati e distanze [N/S]

Blocchi, [metodo](../coverage-map/nS_analyze2.py), [scala](../coverage-map/twistlib.py). $t=n/\beta$, $\ell_m=3.972t(1+0.9/\beta)$, quindi 8 a n=4 cade appena fuori dalla fascia. Ruoto $2n\times n\times2n$ per e. Per L integro $6n^3(P_{n/2}-P_{2n})$. Spline cubica da zero, nodi 0.5, 1, poi passo 0.25 fino a 3 o 4. Quattro catene, errore massimo tra fusioni di 1,2,4 blocchi, propagazione lineare con nodi e volumi indipendenti. e e L condividono il cubo. Controllo con quadratura separata della spline e [L pubblicata](../coverage-map/out4_nS.csv) entro $10^{-6}$ ai quattro punti. Le stime negative restano visibili. Scarto assoluto trapezi–spline fino a 0.043 per e e 0.008 per L nei punti tabulati.

$U_+=U(L+2\sigma_L,0)$, margini soglia meno $U_+$ arrotondati in basso. Si leggono anche come margini su s dimezzandoli rispetto a soglie dimezzate. Nessuna copertura garantita, nessuna interpolazione dei limiti tra punti.

|n|t|ℓ_m|e ± σ|L ± σ|U₊|.05|.0758|.075|
|---|---|---|---|---|---|---|---|---|
|4|1.505|8|.0334±.1164|.1797±.0277|.137089|−.0871|−.0613|−.0621|
|4|1.652|9|−.0102±.1106|.0904±.0263|.046689|.0033|.0291|.0283|
|6|1.620|8|−.0031±.1239|.1328±.0286|.086101|−.0362|−.0104|−.0112|
|6|1.787|9|.0025±.1204|.0735±.0278|.037555|.0124|.0382|.0374|
|4|1.6|8.64|.0011±.1123|.1143±.0267|.065671|−.0157|.0101|.0093|
|4|2|11.52|.0272±.1020|.0081±.0242|.006708|.0432|.0690|.0682|
|4|2.5|15.52|.0542±.0939|−.0185±.0222|.001363|.0486|.0744|.0736|
|6|1.6|7.88|.0036±.1243|.1445±.0287|.098190|−.0482|−.0224|−.0232|
|6|2|10.33|.0114±.1159|.0330±.0265|.016033|.0339|.0597|.0589|
|6|2.5|13.65|.0236±.1075|.0059±.0241|.006161|.0438|.0696|.0688|

A 9 aggiungendo anche lo scarto assoluto di quadratura a h si ottiene 0.048560 / 0.042023. A 8 con h a +2σ basterebbe $g=4.71/4.23$ rispettivamente. [S] Con $g=8$ comune, $2s\le0.009734$ in tutti i punti della tabella nello stesso scenario +2σ.

### 4 · Quanto suggeriscono gli stati osservati [N/S]

[Fit 4](../coverage-map/out4_flux_energies_n4.csv), [6](../coverage-map/out4_flux_energies_n6.csv), [qualità](../coverage-map/out4_flux_analysis.txt), [§6](../coverage-map/README.md#L459). A 9 i minimi 12.35 e 14.29 sono su altre sezioni. Modello indicativo con un glueball G e due flussi Fx,Fy, una banda per specie, $E^2=M^2+4\sum_j\sin^2(\pi k_j/(2n))$, tutti i residui modulo $2n$ in due direzioni per G, solo trasversa per ogni flusso. Intervallo spostando insieme le tre masse di ±1 errore. Mancano altri canali, interazioni e controllo della dispersione. Alcuni flussi a n=4 e G a (4,9) sono fit a due punti. Le barre non coprono questi effetti.

|n|ℓ_m|nM_G|$10^6s$ [S]|$10^6e$ [S]|G4 [N]|$2s$ max [S]|
|---|---|---|---|---|---|---|
|4|8|11.590±.071|104 [96,112]|207|−.00086±.00161|.006462|
|4|9|12.375±.075|48 [44,53]|96|.00179±.00159|.010603|
|6|8|12.840±.449|31 [21,45]|61|−.00337±.00194|.002068|
|6|9|15.435±.059|2.52 [2.38,2.67]|5.05|.00511±.00171|.017221|

Ultima colonna indipendente dal conteggio delle bande. Per [G4](../coverage-map/map7_deltas.json) singolo twist $d=2P(\text{bit dispari})$, la simmetria e l'unione danno peso carico $y\le d$. Se il gap **neutro** è almeno $g_0=nM_G-2\sigma$ in unità n, allora $s\le\log(1+a e^{-g_0/2})-\log(1-y)$ per condizionamento sul neutro. Uso L e d a +2σ. La molteplicità equivalente neutra $\sum_{i>0,0\text{ flusso}}e^{nM_G-nE_i}$ con gap assunto pari al centrale può arrivare nel limite $a e^{nM_G/2}$ a 88,75,129,310 rispettivamente. Il dato G4 a (6,9) è circa 3σ sopra zero, in tensione col modello ($d\le2s$). A (6,8) il valore negativo abbassa molto il limite di scenario. Nessuno dei fit prova un minorante.

### 5 · Verdetto e piano [S]

L'affinità scambiata riscrive e. La traccia breve dà un obiettivo di prova più accessibile di I, e qui statisticamente più preciso di e. A n=4, β=2.4216 proverei $Z(2)^4\le1.79 Z(8)$ sulla sezione 8×8. Con pesi traslati $e^{\beta(1+\mathrm{tr}U_p/2)}$ i fattori costanti si cancellano. Troncare al grado k dà errore relativo per plaquette rispetto al polinomio al più $b=(2\beta)^{k+1}/[(k+1)!(1-2\beta/(k+2))]$ per $k+2>2\beta$. Basta $Z_k(2)^4(1+b)^{1536}\le1.79 Z_k(8)$, integrando per momenti Haar razionali come in OSA5. Per $k=26$ si ha $1536b<10^{-6}$ (controllo razionale). Manca la contrazione con errori diretti. A 8 conviene tentare direttamente e o provare anche il gap. Piccolo campo richiederebbe un limite integrato anche sulle configurazioni escluse. Nessuna uniformità in n.

[Script](measure.py), [medie ed errori salvati](plaquettes.json), [output](out.txt). [Piano](plan.py), [416 lavori](jobs.txt) **non lanciati**, [costo](cost.txt). Misura diretta indipendente delle due placchette su griglia β passo 0.125 fino a 2.75/3.75, quattro catene, 2000 sweep termici poi 0.388–3.76 / 1.456–16.4 milioni di sweep totali per nodo e volume. Obiettivo σ finale 0.015, controllare dimezzando i nodi e rifondendo i blocchi. [Ipotesi di costo](../flux-box/nS_jobs.py) 1 μs/sito-sweep, $2\tau=1.4$, varianza interpolata, allocazione inversa al volume. Circa 8.4 / 158 ore-core. Sul sistema di destinazione con [eseguibile già compilato](../flux-box/run_flux.py), dispatcher dalla sua cartella con JOBFILE e OUT assoluti. Passare OUT a measure.py per sostituire solo e. Riproduzione dalla radice senza simulazioni

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python -B osare-astra-6/measure.py
nice .venv/bin/python -B osare-astra-6/plan.py
~~~

## English version · Two slices at n = 4, 6

**Unreviewed.** [D] proved, [N] numerical, [S] scenario. The most promising test at $\ell_m=9$ uses just two traces without a gap or counting. Measurements suggest a pass at 0.05 without certification. At 8 the conclusion is much more sensitive to assumptions.

### 1 · What to measure [D]

[OSA5 §§1–2](../osare-astra-5/README.md#L7), [twist §1](../center-twist/README.md#L27). Periodic 3D Wilson SU(2), normalized Haar, even $l=n$, slice $(2n)^2$, positive transfer with symmetric nonnegative kernel. Write $Z(u)=\mathrm{Tr}\,T^u$, $A=T^{n/2}$, $E_i=-\log(\lambda_i/\lambda_0)$, $p_i=\lambda_i^n/Z(n)$. For $J=A(x,y)^2/Z(n)$, $\mu(x)=T^n(x,x)/Z(n)$, affinity $H=\int\sqrt{J\mu\mu}$,
$$
s=-\log p_0=\log(1+\sum_{i>0}e^{-nE_i}),\quad
s\le e=2\log Z(n)-\log Z(2n)=-\log\sum p_i^2\le 2s\le-4\log H\le2I_J .
$$
Indeed $p_0^2\le\sum p_i^2\le p_0$, $\sqrt{p_0}=\|A\|_{op}/\|A\|_{HS}\ge H$ using the unit vector $\sqrt\mu$, then Jensen. The excited probability is $1-e^{-s}$. Also $2s-e=\log(1+\sum_{i>0}e^{-2nE_i})\le(e^s-1)^2$. Thus for a common threshold on $e,2s,2I$ the I condition is strongest. For $q=4,512,64$ I use 0.05, 0.0758, 0.075 respectively.

Direct measurement of e integrates the mean plaquette P over all orientations, $e'=24n^3(P_n-P_{2n})$ in β, $e(0)=0$. This is one term of Δ. For s extrapolate $\log Z(n)-(n/u)\log Z(u)$ as $u\to\infty$ (from below), or control the tail as below. I would require
$$
\mathbb E_J\log\frac{A(X,Y)^2 Z(n)}{T^n(X,X)T^n(Y,Y)} .
$$
One could integrate fixed-boundary log partitions in β for each sampled pair (half spatial boundary weights per slab, mean action derivatives, Haar origin). Many inner simulations and quadrature bias would be involved. No reliable estimate here. Nonparametric estimation on $8n^2$ SU(2) links per slice is impractical with these samples. Projecting to a few loops gives only a lower bound by Jensen.

### 2 · A threshold without a gap [D]

I adapt [OSA2 §3](../osare-astra-2/README.md#L49) to **all** sectors. Set $r_i=e^{-nE_i/2}$, $R=\sum_{i>0}r_i$,
$$
K=e^{4L}=Z(n/2)^4/Z(2n)=(1+R)^4/(1+\sum_{i>0}r_i^4).
$$
Since $\sum r_i^4\le\min(R,R^4)$ over excited states, $L\le h$ gives $R\le a_0=e^{4h/3}-1$. Iterate $a\gets\min(a,e^h(1+a^4)^{1/4}-1)$ eight times. With $nE_i\ge g$ for every excitation,
$$
e\le2s\le U(h,g)=2\log(1+\min(a^2,a e^{-g/2})).
$$
Taking $g=0$ suffices for the square. **If $K\le1.79$ then $e<0.05$**. Indeed $1.22^3>1.79$, hence $R<0.22$, then $1.158^4>1.79(1+0.22^4)$ gives $R<0.158$ and $2R^2<0.05$. The gain is quadratic for small R. A gap alone leaves arbitrary multiplicity.

### 3 · Data and margins [N/S]

Blocks, [method](../coverage-map/nS_analyze2.py), [scale](../coverage-map/twistlib.py). $t=n/\beta$, $\ell_m=3.972t(1+0.9/\beta)$, so 8 at n=4 lies just outside the range. Rotate $2n\times n\times2n$ for e. For L integrate $6n^3(P_{n/2}-P_{2n})$. Cubic spline from zero, nodes 0.5, 1, then steps of 0.25 to 3 or 4. Four chains, largest error over merges of 1,2,4 blocks, linear propagation with independent nodes and volumes. e and L share the cube. Checked by separate spline quadrature and against [published L](../coverage-map/out4_nS.csv) within $10^{-6}$ at the four points. Negative estimates retained. Absolute trapezoid–spline differences up to 0.043 for e and 0.008 for L at tabulated points.

$U_+=U(L+2\sigma_L,0)$, margins are threshold minus $U_+$ rounded down. Halving them gives margins for s against half thresholds. No guaranteed coverage or interpolation of bounds between points.

|n|t|ℓ_m|e ± σ|L ± σ|U₊|.05|.0758|.075|
|---|---|---|---|---|---|---|---|---|
|4|1.505|8|.0334±.1164|.1797±.0277|.137089|−.0871|−.0613|−.0621|
|4|1.652|9|−.0102±.1106|.0904±.0263|.046689|.0033|.0291|.0283|
|6|1.620|8|−.0031±.1239|.1328±.0286|.086101|−.0362|−.0104|−.0112|
|6|1.787|9|.0025±.1204|.0735±.0278|.037555|.0124|.0382|.0374|
|4|1.6|8.64|.0011±.1123|.1143±.0267|.065671|−.0157|.0101|.0093|
|4|2|11.52|.0272±.1020|.0081±.0242|.006708|.0432|.0690|.0682|
|4|2.5|15.52|.0542±.0939|−.0185±.0222|.001363|.0486|.0744|.0736|
|6|1.6|7.88|.0036±.1243|.1445±.0287|.098190|−.0482|−.0224|−.0232|
|6|2|10.33|.0114±.1159|.0330±.0265|.016033|.0339|.0597|.0589|
|6|2.5|13.65|.0236±.1075|.0059±.0241|.006161|.0438|.0696|.0688|

At 9 adding the absolute quadrature difference to h as well gives 0.048560 / 0.042023. At 8 with h at +2σ, $g=4.71/4.23$ respectively would suffice. [S] With common $g=8$, $2s\le0.009734$ at every tabulated point in the same +2σ scenario.

### 4 · What the observed states suggest [N/S]

[Fits 4](../coverage-map/out4_flux_energies_n4.csv), [6](../coverage-map/out4_flux_energies_n6.csv), [quality](../coverage-map/out4_flux_analysis.txt), [§6](../coverage-map/README.md#L459). At 9 the minima 12.35 and 14.29 are on other slices. Illustrative model with one glueball G and two fluxes Fx,Fy, one band per species, $E^2=M^2+4\sum_j\sin^2(\pi k_j/(2n))$, all residues modulo $2n$ in two directions for G, only transverse for each flux. Range from shifting all three masses together by ±1 error. Other channels, interactions and dispersion control are missing. Some fluxes at n=4 and G at (4,9) are two-point fits. The bars exclude these effects.

|n|ℓ_m|nM_G|$10^6s$ [S]|$10^6e$ [S]|G4 [N]|$2s$ max [S]|
|---|---|---|---|---|---|---|
|4|8|11.590±.071|104 [96,112]|207|−.00086±.00161|.006462|
|4|9|12.375±.075|48 [44,53]|96|.00179±.00159|.010603|
|6|8|12.840±.449|31 [21,45]|61|−.00337±.00194|.002068|
|6|9|15.435±.059|2.52 [2.38,2.67]|5.05|.00511±.00171|.017221|

Last column independent of band counting. For single twist [G4](../coverage-map/map7_deltas.json) $d=2P(\text{odd bit})$, symmetry and the union bound give charged probability $y\le d$. If the **neutral** gap is at least $g_0=nM_G-2\sigma$ in n units, then $s\le\log(1+a e^{-g_0/2})-\log(1-y)$ by conditioning on the neutral sector. I use L and d at +2σ. With the central gap assumed, the bound $a e^{nM_G/2}$ on effective neutral multiplicity $\sum_{i>0,0\text{ flux}}e^{nM_G-nE_i}$ reaches 88,75,129,310 respectively. G4 at (6,9) is about 3σ above zero, in tension with the model ($d\le2s$). At (6,8) the negative value strongly lowers the scenario bound. No fit proves a lower bound.

### 5 · Verdict and plan [S]

The swapped affinity rewrites e. The short trace provides a more accessible proof target than I and is statistically more precise here than e. At n=4, β=2.4216 I would try to prove $Z(2)^4\le1.79 Z(8)$ on the 8×8 slice. With shifted weights $e^{\beta(1+\mathrm{tr}U_p/2)}$ the constant factors cancel. Truncation at degree k gives relative error per plaquette with respect to the polynomial at most $b=(2\beta)^{k+1}/[(k+1)!(1-2\beta/(k+2))]$ for $k+2>2\beta$. It suffices to show $Z_k(2)^4(1+b)^{1536}\le1.79 Z_k(8)$ using rational Haar moments as in OSA5. For $k=26$ we have $1536b<10^{-6}$ (rational check). Contraction with directed error bounds is missing. At 8 try e directly or also prove the gap. Small fields would require an integrated bound on excluded configurations too. No uniformity in n.

[Script](measure.py), [saved means and errors](plaquettes.json), [output](out.txt). [Plan](plan.py), [416 jobs](jobs.txt) **not launched**, [cost](cost.txt). Independent direct measurement of both plaquettes on a β grid with step 0.125 to 2.75/3.75, four chains, 2000 thermalization sweeps then 0.388–3.76 / 1.456–16.4 million total sweeps per node and volume. Target final σ 0.015, check by thinning nodes by two and reblocking. [Cost assumptions](../flux-box/nS_jobs.py) 1 μs/site-sweep, $2\tau=1.4$, interpolated variance, inverse volume allocation. About 8.4 / 158 core-hours. On target system with [binary precompiled](../flux-box/run_flux.py), dispatcher from its directory with absolute JOBFILE and OUT. Pass OUT to measure.py to replace only e. Reproduction from root without simulations

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python -B osare-astra-6/measure.py
nice .venv/bin/python -B osare-astra-6/plan.py
~~~
