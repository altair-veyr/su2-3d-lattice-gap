# OSA2 · Quali livelli servono davvero?

> **Nota del referee (ROA2, GPT, 12 dic): corretto con correzioni** (`review-osare-astra-2/`; `check.py` rieseguito dal coordinatore). Unicità e propagazione analitica corrette con correzioni (arrotondamento, scala); la forte perdita di precisione è dimostrata, il costo effettivo a ℓ_m = 9 resta da quantificare. **Criterio P3 corretto sotto le ipotesi dichiarate:** soglie +2σ a ℓ_m = 9 9,19 / 9,55 / 10,13 (n = 4 / 6 / 8); con g = 11, U ≤ 0,03460 / 0,04022 / 0,04545. La mappa §6 di `coverage-map/` usa le stesse formule, pesi e soglie; i fit n = 4, 6 passano il test numerico ma lasciano scoperti i neutri più bassi non misurati; n = 8 senza spettro. P3 e il lemma uniforme g ≥ 11 restano aperti.

> **Referee note (ROA2, GPT, 12 Dec): correct with corrections** (`check.py` rerun). P3 criterion correct under its hypotheses; thresholds 9.19 / 9.55 / 10.13 at ℓ_m = 9; §6 of `coverage-map/` consistent. P3 and the uniform lemma g ≥ 11 remain open.


12 dicembre 2026 · Non rivisto. [D] dimostrato (anche implicazioni), [C] congettura, [N] numerico, [S] scenario. Nessun certificato Wilson nuovo. Uso $s=\ell=4n/\beta=4t$ di [OSA §§2–3](../osare-astra/README.md#L39). La scala corretta $\ell_m$ dei dati è diversa. Lavoro su identificazione spettrale, propagazione e P3. (M) resta aperta.

## 1 · Un controllo della coda a tempo dimezzato

L'idea è misurare quanti stati possono sfuggire alla spettroscopia. Sulle tre sezioni $n^2,2n\times n,(2n)^2$ del [telescopio](../nucleus-state/README.md#L45) prendo $n$ pari, $E_j=-\log(\lambda_j/\lambda_0)$, $x_j=e^{-nE_j/2}$, $x_0=1$, $Q_p=\sum x_j^p$. Pongo
$$
 L=\log Z(n/2)-\tfrac14\log Z(2n)=\log Q_1-\tfrac14\log Q_4,\qquad
 d=2\log Q_2-\log Q_4,\qquad \Delta=4d_1+2d_2+d_3 .
$$
Qui $Z$ varia solo nel tempo. Uso il [dato integrato](../coverage-map/nS_analyze2.py#L3) **senza trascurare il tempo finito**.

**[D]** Da $Q_4\le Q_1$ segue $\log Q_1\le4L/3$. Da $Q_2^2\le Q_1^{4/3}Q_4^{2/3}$ (Hölder) segue $d\le4L/3$ e quindi (B) di OSA se i tre $L$ sono limitati a una taglia. Per l'arrotondamento usare il pari immediatamente inferiore e la monotonia della densità di $\log Z$ per trasferire il limite su $\delta$ al sito successivo ([Lemma A](../sa-bridge-routes/README.md#L474), $\delta=\log Z-PV\le\Delta$ sul cubo). Viceversa (B) a taglia minore di $s/2$ limita gli $L$ per monotonia e $\delta\ge0$.

**[D] Identificazione.** Se $L\le l$, il contributo di $nE_j>R$ a $Q_p$ è al più $e^{4l/3-(p-1)R/2}$ per $p=2,4$. Al più $e^{4l/3+R/2}$ livelli restano. Basta che le due somme troncate sulle tre sezioni convergano per tagli arbitrariamente grandi per identificare $\Delta$ alla taglia in questione. Il solo cubo basta per l'entropia come in OSA. [N] Per $l=1,R=40$ l'errore su $\Delta$ da troncamento è sotto $1.10\,10^{-7}$ (log 1-Lipschitz sopra 1, pesi 4,2,1). [C] Su cubi piccoli cercare $L=O(1+|\log s|)$ nel limite e convergenza dei livelli inclusi i flussi. Il calcolo a $n$ fisso di [OSA §1](../osare-astra/README.md#L11) non è uniforme. Non ottengo questi due input per Wilson.

## 2 · Continuare dati esatti da taglie che tendono a zero

**[D] Settore esplicito.** In un sottolimite di OSA con (B) a $a>0$, sia $\delta(a^3)\le B$ nel senso di limsup e $K=B/a^3$. Sui rettangoli reali di lati $u,v,w>a$ la densità dà $0\le\delta\le Kuvw$. Allora
$$
 h(s)=\exp(f(s)-Ks^3),\quad f(s)=\delta(s,s,s)
$$
si estende con modulo $\le1$ a $|\arg(s-a)|<\pi/6$.

Infatti $e^{\delta-Kuvw}$ è olomorfa e limitata da 1 in ciascun semipiano $\Re u>a$ con le altre variabili reali, per la maggiorazione alla parte reale di OSA. In coordinate $u=a+e^z$ ecc. sono strisce di semiampiezza $\pi/2$. Convolvere sulle tre rette reali con gaussiane normalizzate di varianza $\epsilon$. Le funzioni intere risultanti hanno modulo $\le1$ per vettori immaginari su un asse di lunghezza $<\pi/2$ (spostare il contorno, i lati lontani svaniscono). Il limite vale sull'inviluppo convesso per le tre rette applicate lungo ogni segmento fra vettori immaginari, parametrizzando con $x+iy_0+iz(y_1-y_0)$, $0\le\Re z\le1$. Per $\epsilon$ fissato la convoluzione è limitata sulla striscia dal modulo del nucleo integrato. Sulla diagonale estrarre per famiglia normale e usare la convergenza reale. Non si presume che il logaritmo sia olomorfo nel settore.

**[D] Dati con errore.** Per $H$ di modulo $\le1$ nel settore e $\le\eta<1$ su $(a,a+b]$,
$$
 |H(a+T)|\le\eta^\omega,\qquad \omega=\tfrac2\pi\arcsin((b/T)^3),\quad T>b .
$$
Infatti $z=(s-a)^3$ dà il semipiano destro. Dopo il taglio $[0,b^3]$, $\sqrt{z^2-b^6}$ lo riporta al semipiano, col taglio sull'intervallo immaginario $\pm ib^3$. Integrare il nucleo di Poisson su questo intervallo per maggiorare $\log|H|$ (principio del massimo per subarmoniche superiormente limitate, estremi e infinito di misura nulla).

Per due limiti usare $H=(h_1(s)^8h_2(2s)-h_2(s)^8h_1(2s))/2$. Se le $\Delta$ differiscono di al più $2\eta$ sull'intervallo, la stessa stima $\eta$ vale per $H$ perché i prodotti reali sono in $(0,1]$ e il rapporto ha logaritmo $\Delta_1-\Delta_2$. A $s=a+T$ segue
$$
 |\Delta_1-\Delta_2|\le 2e^{16Ks^3}\eta^\omega
$$
dal minimo dei prodotti. Si può anche confrontare con $f_2=0$. Per una stima serve un riferimento già piccolo a destinazione e un errore sufficiente a coprire lo scarto. [N] Per $b=1,3,6,8$ e $T=9$, una cifra guadagnata su $H$ costa rispettivamente circa 1145, 42, 5,2 e 2 cifre iniziali. [D] L'esponente d'ordine cubico è inevitabile per la sola classe limitata, come mostra $e^{-b^3/(s-a)^3}$ sul reale (elevare a potenza intera). Sotto (B) nessuna singolarità reale interna. La perdita quantitativa è già grave senza transizioni.

**[D] Nuova unicità al bordo.** Supporre per $s_k=k^{-p}$, $0<p<1/6$, che $\Delta$ converga a ogni $s_k$ e i limiti siano $O(1+\log k)$. Allora convergono tutti gli osservabili di OSA §2 a ogni $s>0$. Non occorre accumulazione interna.

Estrarre diagonalmente usando (B) a ogni $s_k$. Confrontare due limiti a $s$ fissato, scegliendo $a=s_m$, $K=O(m^{3p}\log m)$ per il Lemma A. Nel semipiano $H$ si annulla a $z_k=(s_k-a)^3$ per $m/4\le k\le m/2$. Dividere per i fattori $(z-z_k)/(z+z_k)$ conserva il limite di modulo 1 (Schwarz nel disco iterato). A $z=(s-a)^3$ il prodotto è al più $\exp(-2\sum z_k/z)\le\exp(-c_s m^{1-3p})$ per $m$ grande. Domina il costo $e^{16Ks^3}$, quindi le $\Delta$ coincidono. Concludere per crescita d'area come in OSA. [S] Questo premia dati esatti a taglie piccole fitte. Una mera asintotica o una griglia geometrica non soddisfa questa prova.

## 3 · P3 con un solo minorante spettrale per sezione

**[D]** Sia $g$ un minorante comune di $nE_j$ per gli eccitati neutri. Se $L_i\le l_i$, iniziare con $A=e^{4l_i/3}-1$ e iterare cinque volte
$$
 A\gets\min(A,e^{l_i}(1+A^4)^{1/4}-1).
$$
Resta $Q_1-1\le A_i$ perché $Q_4-1\le(Q_1-1)^4$. Il peso eccitato neutro relativo al vuoto a tempo $n$ è quindi al più $A_i e^{-g/2}$. Sia $y_i=1-p_{0,i}$ la probabilità non neutra e $Y\ge\sum w_i y_i$, $w=(8,4,2)$, $Y<2$. La purezza è almeno il quadrato della probabilità del vuoto, che è almeno $(1-y_i)/(1+A_i e^{-g/2})$ prima del quadrato. Ne segue
$$
 \Delta\le U(g)=-2\log(1-Y/2)+\sum_i w_i\log(1+A_i e^{-g/2}).
$$
Infatti $\prod(1-y_i)^{w_i/2}\ge1-Y/2$. Si spende un unico budget. [D] Ad esempio $Y\le0.037$, $A_i\le0.16$, $g\ge11$ bastano, poiché $U\le0.037/(1-0.037/2)+2.24/240<0.05$ ($e^{5.5}>240$ per la serie fino al grado 12).

**Banco [N/S].** Uso [§3](../coverage-map/README.md#L224), [§4](../coverage-map/README.md#L281), [§5](../coverage-map/README.md#L368), [twist](../coverage-map/map5_deltas.json) e [integrali](../coverage-map/out4_nS.csv). Con $a,b,c,d,e,f$ qui soltanto per G1–G4,G1d,G2d, uso $Y=4a+b+c+2d+2e+f$ a 8 e $8a+2b+2c+2d$ a 9. Infatti $4y$ somma i tre deficit e il doppio è al più la somma dei singoli per unione degli eventi di flusso dispari. Sommo prima di trattare il rumore, senza troncare misure negative. Errori di Y in quadratura assumendo gruppi indipendenti. Scenario +2 con $Y,L_i$ tutti alzati di due errori pubblicati. Nessuna copertura simultanea garantita, sistematici spline e correlazioni non controllati.

[N/S] $g_*$ risolve $U=0.05$ (serve $g>g_*$), al centro e a +2. Ultime colonne a +2 assumendo $g=12$. Maggioranti verso l'alto, margini verso il basso. $\Delta/7$ è un indicatore reticolare, uguale alla media pesata di von Neumann **solo al limite** sotto OSA, con peso $24u^{-4}/7$ su $[1,2]$.

|$\ell_m$|n|Y ± σ|$g_*$|$g_*$ +2|$U/7$|$1/140-U/7$|
|---|---|---|---|---|---|---|
|8|4|.0430 ± .0042|12.64|∞|.00910|−.00195|
|8|6|.0239 ± .0049|9.52|11.09|.00631|.00084|
|8|8|.0480 ± .0085|15.04|∞|.01074|−.00360|
|9|4|.0143 ± .0048|7.73|9.19|.00436|.00278|
|9|6|.0195 ± .0057|7.53|9.55|.00524|.00191|
|9|8|.0155 ± .0107|6.96|10.13|.00603|.00111|

∞ indica budget esaurito dal solo Y. [S] A 9 i fit di [§4](../coverage-map/out4_flux_analysis.txt#L12) suggeriscono $nE_G$ circa 12–15 per $n=4,6$, con alcuni soli due punti. Non escludono livelli inferiori. A $n=12$ manca la terna di sezioni. [N] Controlli double in [test.py](test.py), [output](out.txt). Confronto con W centrale di §5 a 8 entro .0006 (maggiorazione del prodotto), seconda formula per $\omega$ entro $10^{-15}$, residuo di bisezione sotto $10^{-13}$ per radici finite. Dalla radice

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-2/test.py
~~~

**Verdetto.** Preferisco il test diretto a 9. [C] Prossimo lemma sulle tre sezioni per $\ell_m$ vicino a 9 e $n$ grande, dimostrare $\| (T/\lambda_0)^n(P_0-P_{\rm vac})\|\le e^{-11}$ con proiettori neutro e di vuoto. Prima misurare a $n=8,12$ i livelli neutri in tutti i canali, i tre $L$ e soprattutto G1 (coefficiente 8). Un livello sotto 11 falsificherebbe quel bersaglio. Restano da provare anche i limiti su Y e A uniformi. Nessun gap uniforme dimostrato.

# English version · Which levels do we actually need?

12 December 2026 · Unreviewed. [D] proved (including implications), [C] conjecture, [N] numerical, [S] scenario. No new Wilson certificate. I use $s=\ell=4n/\beta=4t$ from [OSA §§2–3](../osare-astra/README.md#L39). The corrected data scale $\ell_m$ differs. I address spectral identification, propagation and P3. (M) remains open.

## 1 · Controlling the tail at half time

The idea is to measure how many states spectroscopy could miss. On the three sections $n^2,2n\times n,(2n)^2$ of the [telescope](../nucleus-state/README.md#L45) take even $n$, $E_j=-\log(\lambda_j/\lambda_0)$, $x_j=e^{-nE_j/2}$, $x_0=1$, $Q_p=\sum x_j^p$. Set
$$
 L=\log Z(n/2)-\tfrac14\log Z(2n)=\log Q_1-\tfrac14\log Q_4,\qquad
 d=2\log Q_2-\log Q_4,\qquad \Delta=4d_1+2d_2+d_3 .
$$
Here only time varies in $Z$. I use the [integrated observable](../coverage-map/nS_analyze2.py#L3) **retaining the finite-time correction**.

**[D]** Since $Q_4\le Q_1$, $\log Q_1\le4L/3$. By $Q_2^2\le Q_1^{4/3}Q_4^{2/3}$ (Hölder), $d\le4L/3$, giving OSA's (B) if all three $L$ are bounded at one size. For rounding take the nearest even integer below and use monotonicity of the density of $\log Z$ to transfer the bound on $\delta$ to the next site ([Lemma A](../sa-bridge-routes/README.md#L474), $\delta=\log Z-PV\le\Delta$ on the cube). Conversely (B) at a size below $s/2$ bounds the $L$ by monotonicity and $\delta\ge0$.

**[D] Identification.** If $L\le l$, the contribution from $nE_j>R$ to $Q_p$ is at most $e^{4l/3-(p-1)R/2}$ for $p=2,4$. At most $e^{4l/3+R/2}$ levels remain. Convergence of both truncated sums on all three sections for arbitrarily large cutoffs identifies $\Delta$ at that size. The cube alone suffices for entropy as in OSA. [N] For $l=1,R=40$ the truncation error on $\Delta$ is below $1.10\,10^{-7}$ (log is 1-Lipschitz above 1, weights 4,2,1). [C] On small cubes seek $L=O(1+|\log s|)$ in the limit and convergence of levels including fluxes. The fixed-$n$ argument of [OSA §1](../osare-astra/README.md#L11) lacks uniformity. I do not establish either input for Wilson.

## 2 · Continuing exact data from sizes approaching zero

**[D] Explicit sector.** In an OSA subsequential limit with (B) at $a>0$, take $\delta(a^3)\le B$ in the limsup sense and $K=B/a^3$. On real boxes with sides $u,v,w>a$ density gives $0\le\delta\le Kuvw$. Then
$$
 h(s)=\exp(f(s)-Ks^3),\quad f(s)=\delta(s,s,s)
$$
extends with modulus $\le1$ to $|\arg(s-a)|<\pi/6$.

Indeed $e^{\delta-Kuvw}$ is holomorphic and bounded by 1 in each half-plane $\Re u>a$ with the other variables real, by OSA's bound at the real part. Coordinates $u=a+e^z$ and similarly for the other sides give strips of half-width $\pi/2$. Convolve on the three real lines with normalized Gaussians of variance $\epsilon$. The resulting entire functions have modulus $\le1$ for imaginary vectors on one axis of length $<\pi/2$ (shift the contour, the distant sides vanish). This bound holds on the convex hull by the three-lines theorem along every segment between imaginary vectors, parametrized by $x+iy_0+iz(y_1-y_0)$, $0\le\Re z\le1$. For fixed $\epsilon$ the integrated absolute kernel bounds the convolution on the strip. Extract on the diagonal by normality and use real convergence. Holomorphy of the logarithm in the sector is not assumed.

**[D] Noisy data.** For $H$ of modulus $\le1$ in the sector and $\le\eta<1$ on $(a,a+b]$,
$$
 |H(a+T)|\le\eta^\omega,\qquad \omega=\tfrac2\pi\arcsin((b/T)^3),\quad T>b .
$$
Indeed $z=(s-a)^3$ gives the right half-plane. After cutting along $[0,b^3]$, $\sqrt{z^2-b^6}$ maps back to the half-plane with the cut on the imaginary interval between $\pm ib^3$. Integrate the Poisson kernel over this interval to bound $\log|H|$ (maximum principle for subharmonic functions bounded above, endpoints and infinity of measure zero).

For two limits use $H=(h_1(s)^8h_2(2s)-h_2(s)^8h_1(2s))/2$. If the $\Delta$ differ by at most $2\eta$ on the interval, the bound $\eta$ holds for $H$ because the real products lie in $(0,1]$ and their ratio has logarithm $\Delta_1-\Delta_2$. At $s=a+T$ the minimum of the products gives
$$
 |\Delta_1-\Delta_2|\le 2e^{16Ks^3}\eta^\omega .
$$
One may also compare to $f_2=0$. A useful bound requires a reference already small at the destination and an error within the available margin. [N] For $b=1,3,6,8$ and $T=9$, gaining one digit on $H$ costs about 1145, 42, 5.2 and 2 initial digits respectively. [D] Cubic order in the exponent is unavoidable for the bounded class alone, as seen from $e^{-b^3/(s-a)^3}$ on the real axis (take integer powers). Under (B) there is no interior real singularity. Quantitative loss is already severe without transitions.

**[D] New boundary uniqueness.** Suppose for $s_k=k^{-p}$, $0<p<1/6$, that $\Delta$ converges at every $s_k$ and the limits are $O(1+\log k)$. Then all OSA §2 observables converge at every $s>0$. No interior accumulation is needed.

Extract diagonally using (B) at each $s_k$. Compare two limits at fixed $s$, choosing $a=s_m$, $K=O(m^{3p}\log m)$ by Lemma A. In the half-plane $H$ vanishes at $z_k=(s_k-a)^3$ for $m/4\le k\le m/2$. Dividing by factors $(z-z_k)/(z+z_k)$ preserves the modulus bound 1 (iterated Schwarz lemma on the disk). At $z=(s-a)^3$ the product is at most $\exp(-2\sum z_k/z)\le\exp(-c_s m^{1-3p})$ for large $m$. This dominates the cost $e^{16Ks^3}$, hence the $\Delta$ coincide. Conclude by area growth as in OSA. [S] This rewards exact data at densely spaced small sizes. An asymptotic expansion alone or a geometric grid does not meet the conditions of this proof.

## 3 · P3 with one spectral lower bound per section

**[D]** Let $g$ lower bound $nE_j$ for neutral excitations on all sections. If $L_i\le l_i$, start with $A=e^{4l_i/3}-1$ and iterate five times
$$
 A\gets\min(A,e^{l_i}(1+A^4)^{1/4}-1).
$$
We retain $Q_1-1\le A_i$ since $Q_4-1\le(Q_1-1)^4$. Thus the neutral excited weight relative to the vacuum at time $n$ is at most $A_i e^{-g/2}$. Let $y_i=1-p_{0,i}$ denote non-neutral probability and $Y\ge\sum w_i y_i$, $w=(8,4,2)$, $Y<2$. Purity is at least the square of the vacuum probability, which before squaring is at least $(1-y_i)/(1+A_i e^{-g/2})$. Hence
$$
 \Delta\le U(g)=-2\log(1-Y/2)+\sum_i w_i\log(1+A_i e^{-g/2}).
$$
Indeed $\prod(1-y_i)^{w_i/2}\ge1-Y/2$. This uses a single budget. [D] For instance $Y\le0.037$, $A_i\le0.16$, $g\ge11$ suffice since $U\le0.037/(1-0.037/2)+2.24/240<0.05$ ($e^{5.5}>240$ by the series through degree 12).

**Test [N/S].** I use [§3](../coverage-map/README.md#L224), [§4](../coverage-map/README.md#L281), [§5](../coverage-map/README.md#L368), [twists](../coverage-map/map5_deltas.json) and [integrals](../coverage-map/out4_nS.csv). With $a,b,c,d,e,f$ here only for G1–G4,G1d,G2d, I use $Y=4a+b+c+2d+2e+f$ at 8 and $8a+2b+2c+2d$ at 9. Indeed $4y$ sums the three deficits and the double is bounded by the sum of singles by a union bound on odd flux events. I sum before handling noise, without clipping negative measurements. Y errors in quadrature assume independent groups. Scenario +2 raises $Y,L_i$ by two reported errors each. No guaranteed simultaneous coverage, uncontrolled spline systematics and correlations.

[N/S] $g_*$ solves $U=0.05$ (need $g>g_*$), centrally and at +2. Last columns at +2 assume $g=12$. Upper estimates rounded up, margins down. $\Delta/7$ is a lattice proxy, equal to the weighted von Neumann mean **only in the limit** under OSA, with weight $24u^{-4}/7$ on $[1,2]$.

|$\ell_m$|n|Y ± σ|$g_*$|$g_*$ +2|$U/7$|$1/140-U/7$|
|---|---|---|---|---|---|---|
|8|4|.0430 ± .0042|12.64|∞|.00910|−.00195|
|8|6|.0239 ± .0049|9.52|11.09|.00631|.00084|
|8|8|.0480 ± .0085|15.04|∞|.01074|−.00360|
|9|4|.0143 ± .0048|7.73|9.19|.00436|.00278|
|9|6|.0195 ± .0057|7.53|9.55|.00524|.00191|
|9|8|.0155 ± .0107|6.96|10.13|.00603|.00111|

∞ means Y alone exhausts the budget. [S] At 9 the fits of [§4](../coverage-map/out4_flux_analysis.txt#L12) suggest $nE_G$ around 12–15 for $n=4,6$, some with only two points. They do not exclude lower levels. At $n=12$ the triple of sections is missing. [N] Double precision checks in [test.py](test.py), [output](out.txt). Comparison with central W of §5 at 8 within .0006 (product bound), second formula for $\omega$ within $10^{-15}$, bisection residual below $10^{-13}$ for finite roots. From the repository root

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-2/test.py
~~~

**Verdict.** I favor the direct test at 9. [C] Next lemma on the three sections near $\ell_m=9$ for large $n$, prove $\| (T/\lambda_0)^n(P_0-P_{\rm vac})\|\le e^{-11}$ with neutral and vacuum projectors. First measure neutral levels in all channels at $n=8,12$, the three $L$ and especially G1 (coefficient 8). A level below 11 would falsify this target. Uniform bounds on Y and A also remain to be proved. No uniform gap proved.
