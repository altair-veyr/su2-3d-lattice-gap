# OSA12 · Due coupling nella stessa serie

Non rivisto. [D] dimostrato, anche sotto ipotesi dichiarate, [cert] certificato con ipotesi, [N] numerico, [C] congettura, [S] scenario. Nessun nuovo [cert]. **Risultato** [D] confronto uniforme su un intervallo nel giocattolo 2D (§1). Il passo Wilson 3D rimane [C].

[Nota](../note-continuum-2026/note.tex#L424), [regola](../induction-rule/README.md#L67), [correzioni](../review-middle-induction/README.md#L25). Pongo $N=2n$, $P=Z(N,2N,2N)^2$, $Q=Z(2N,2N,2N)$, $e(N;b)=\log(P/Q)(b)$. Si vuole

$$G=e(N;2b)-e(N;b)\le 0.0228094,\qquad t=n/b.$$

[D] Con $e(n;b)\le0.05$ e le ipotesi del raddoppio basta perché $e(N;b)\le0.0271906$. Servono ancora semi su intervalli che coprano la base, tutti i passi usati e il raccordo alla coda. Il [nodo isolato](../note-continuum-2026/note.tex#L264) aggiorna la [mappa](../middle-gap-map/README.md#L80). Non assumo controllo UV nella fascia. Il [no-go](../review-middle-induction/README.md#L33) permette di usare la dipendenza lineare di Wilson. Tengo entrambe le normalizzazioni, problema segnalato da [§5](../nucleus-state/README.md#L82) e dalle rassegne [dicembre](../lit-stato-dic14/README.md#L33) e 3D.

## 1 · Sommare prima di confrontare

[D] Assorbire una costante comune nell'azione. Ogni geometria ha $M=24N^3$ placchette in totale e $X=\sum(1+\mathrm{tr}\,U_p/2)\in[0,2M]$. Con Haar indipendenti sulle geometrie, porre $Y=2X_P+X_Q$, $W=X_P+2X_Q$. Allora

$$e^G=\frac{P(2b)Q(b)}{P(b)Q(2b)}=\frac{\mathbb E e^{bY}}{\mathbb E e^{bW}}.$$

A estremo destro $B$, scrivere $u_k=\mathbb E(BY)^k/k!$, $v_k=\mathbb E(BW)^k/k!$, $H_j=\sum_{k\le j}(c v_k-u_k)$. Basta

$$H_0,\dots,H_K\ge0,\quad K+1>L=6MB,\quad H_K\ge u_K L/(K+1-L),\quad c\le1.0228094.$$

Infatti per $x=b/B\in[0,1]$ il polinomio differenza vale $(1-x)\sum_{j<K}H_jx^j+H_Kx^K$. La coda negativa costa al più $x^Ku_K L/(K+1-L)$ per rapporto successivo. Quindi $G\le\log c\le c-1$. Il confronto ammette ordini sfavorevoli. La riparametrizzazione cambia i pesi 2 e 1 e distrugge il comune fattore $x^k$. Si può limitare la richiesta a $[a,B]$ espandendo in $b-a$ con misure pesate da $e^{aY},e^{aW}$ senza normalizzarle e $L=6M(B-a)$.

**SU(2) 2D [D].** Sostituire $P=Z_{12}^2,Q=Z_{24}$ (aree), $M=24,B=2,K=384,L=288$. È il sottopasso in coupling su geometria fissa. Sul raggio 2D $A/b$ fisso corrisponde al bersaglio da area 6 a 12. Dalla [formula dei caratteri](../note-continuum-2026/note.tex#L283), con normalizzazione di singola placchetta $I_1(2x)/x$ (integrare $2\sin^2\theta/\pi$ contro $e^{2x\cos\theta}$),

$$Z_A(2x)=e^{2Ax}\sum_{d\ge1}(I_d(2x)/x)^A.$$

Nel codice i coefficienti esponenziali di $dI_d(2x)/x$ per $k=2j+d-1$ sono $\binom{k}{j}d/(j+d)=\binom{k}{j}-\binom{k}{j-1}$, zero altrove. Bastano $d\le1+K/A$. Prodotti per convoluzione binomiale, fattore comune $\mathrm{lcm}(1,\ldots,33)^{48}$ nei due prodotti misti. La ricorrenza intera per $10^6 k! H_k$ (stesso fattore) verifica tutte le condizioni con **$c=1.013103$**, dunque **$G\le0.013103$ su $[0,2]$**. Al grado 262 invece $u_k/v_k>1.023$, e al grado 270 supera $1.024>e^{0.0228094}$ (usare $e^x\le1/(1-x)$).

[N] $G(12,2)\simeq0.0130172183$. Per $b=2,3,4$ scarto massimo osservato su $e$ rispetto alla somma Bessel diretta fino a $d=80$ circa $2.5\,10^{-16}$. [C] Provare la condizione sui prefissi in 3D su finestre utili. Già $N=10,B=2$ dà $L=288000$ [D]. Il costo principale è la contrazione degli integrali di Haar ad alto ordine.

## 2 · Una barriera lungo il tempo fisico

[D] Alternativa per R0, più debole del budget su G. Tenere la sezione $(4n)^2$ e muovere il tempo intero $j=n,\dots,2n$ insieme a $b_j=j/t$. Sia $D_j=2\log Z(j)-\log Z(2j)$ su tale sezione a $b_j$. Per [OSA5](../osare-astra-5/README.md#L19), con $A=e^{0.05}$, $W(z)=(1-(z-1)^2/2)^{-1}$, $B=A^2W(A)$, $C=B^2W(B)$ si ha $D_n\le\log C$. Usare la barriera

$$H(j)=(n/j)^2[0.20+(\log C-0.20)(2-j/n)].$$

[C] Solo nella fascia $D_j\le H(j)$ chiedere

$$D_{j+1}-D_j\le H(j+1)-H(j)+3(H(j)-D_j)/j.$$

[D] Per $n\ge3$, $1-3/j\ge0$ e per induzione $D_{2n}\le0.05$. Il termine finale lascia spendere parte del margine. Il fattore quadratico modella l'area fisica trasversa che cala. Per misurare il membro sinistro separare il cambio di tempo a $b_j$ (non positivo perché le probabilità spettrali normalizzate elevate a potenza maggiore si concentrano, ossia per convessità di $\log\mathrm{Tr}\,T^s$) e l'integrale a tempo $j+1$ fino a $b_{j+1}$ di $2\langle X\rangle_{j+1}-\langle X\rangle_{2j+2}$. Qui una riparametrizzazione inserisce $\phi'$ e cambia gli estremi effettivi. Il segno del primo termine da solo non controlla il secondo.

[N] Test dei §§2–3 su scalare reale periodico 3D con precisione $-\Delta+b^{-2}$, $t=7$. Per ogni impulso trasverso $p$, $\omega=2\,\mathrm{arsinh}(\sqrt{\hat p^2+b^{-2}}/2)$, $\hat p_i=2\sin(p_i/2)$. Il contributo a D è $\log\coth(j\omega/2)$ perché il prodotto temporale degli autovalori è $2(\cosh(j\omega)-1)$ per fattorizzazione sulle radici dell'unità. Con margine $1/j$ anziché $3/j$ il test fallisce su tutte le taglie (scarto massimo circa +0.01042). Con $3/j$ passa per $n=4,6,8,12,24$ (massimo sinistra meno destra circa −0.000876). Le pendenze di $\log D$ contro $\log j$ nelle due mezze ottave a $n=24$ sono circa −2.065 e −2.032. Il modello incorpora già la scala nella massa. [S] Un modo quasi zero isolato potrebbe impedire la diluizione per area in Wilson.

## 3 · Zeri con segno

[D] Per Wilson sostituire ogni esponenziale $e^{sX}$ con $(1+sX/r)^r$ prima di integrare, nelle geometrie P e Q separatamente, usando X totale. Convergenza uniforme sui compatti per X limitato. I polinomi hanno stesso grado r e termine noto 1. Per fattorizzazione

$$G=\lim_{r\to\infty}\int f_b\,d(\nu_P-\nu_Q),\quad f_b(z)=\log|(z-2b)/(z-b)|,$$

con misure di conteggio degli zeri con molteplicità. [C] Raggruppare prima per celle, conservare il segno dentro ciascuna e maggiorare la somma delle parti positive degli integrali di cella entro il budget in limsup. [D] Un disco libero da solo non basta per funzioni generali, dato che moltiplicare il rapporto per $e^{as}$ cambia G di $ab$ senza zeri nuovi (esempio analitico, non Wilson). Diversamente da [K4](../osare-astra-5/README.md#L32) si stimano direttamente i due estremi nominali, che il bump del no-go sposta.

[N] Nel gaussiano si usano gli zeri del determinante, con peso $-1/2$. Sul cubo separare frequenze temporali pari e dispari. Le pari coincidono con la scatola, quindi G è la somma dispari meno pari di $\tfrac12\log[(1+4b^2\lambda)/(1+b^2\lambda)]$ per $\lambda$ autovalore di $-\Delta$. A $n=24$, $G\simeq0.009378$, ma accoppiare per rango crescente e sommare i moduli costa 8.605, ancora 0.935 dopo somme in blocchi di $N^2$ coppie. Anche la somma delle parti positive supera il budget (metà della variazione più metà di G). Scarto massimo osservato dalla formula temporale sui cinque n circa $2.2\,10^{-13}$. Questi raggruppamenti falliscono già nel test. Resta da trovare una cancellazione più globale.

## Scelta e riproduzione

[S] Priorità al §1. Prima di contrarre momenti, testare $N=10,B=2$ con campioni Wilson delle due leggi miste all'estremo. Infatti [D] $\sum_{k\le j}u_k/\sum_k u_k$ è la media sotto densità proporzionale a $e^{BY}$ della CDF di Poisson di parametro $BY$ in j (espandere la CDF), analogamente per W. Cercare dove il rapporto delle due CDF supera $c/e^G$, stimando G separatamente per integrazione delle placchette. Questo può scartare finestre, non certificare code rare. Gli scarti [N] sopra sono controlli incrociati, senza garanzia d'errore.

[Script](test.py) · [Output](output.txt)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-12/test.py > osare-astra-12/output.txt
```

## English version

# OSA12 · Two couplings in one series

Not reviewed. [D] proved, including under stated hypotheses, [cert] certified with hypotheses, [N] numerical, [C] conjecture, [S] scenario. No new [cert]. **Result** [D] uniform interval comparison in the 2D toy (§1). The 3D Wilson step remains [C].

[Note](../note-continuum-2026/note.tex#L424), [rule](../induction-rule/README.md#L67), [corrections](../review-middle-induction/README.md#L25). Set $N=2n$, $P=Z(N,2N,2N)^2$, $Q=Z(2N,2N,2N)$, $e(N;b)=\log(P/Q)(b)$. The target is

$$G=e(N;2b)-e(N;b)\le 0.0228094,\qquad t=n/b.$$

[D] Given $e(n;b)\le0.05$ and the doubling hypotheses this suffices since $e(N;b)\le0.0271906$. One still needs seeds on intervals covering the base, all steps used and a junction to the tail. The [isolated node](../note-continuum-2026/note.tex#L264) updates the [map](../middle-gap-map/README.md#L80). I assume no UV control in the band. The [no-go](../review-middle-induction/README.md#L33) allows use of linear Wilson dependence. I retain both normalizations, an issue raised in [§5](../nucleus-state/README.md#L82) and the [December](../lit-stato-dic14/README.md#L33) and 3D surveys.

## 1 · Sum before comparing

[D] Absorb a common constant into the action. Each geometry has $M=24N^3$ plaquettes in total and $X=\sum(1+\mathrm{tr}\,U_p/2)\in[0,2M]$. With independent Haar variables on the geometries, put $Y=2X_P+X_Q$, $W=X_P+2X_Q$. Then

$$e^G=\frac{P(2b)Q(b)}{P(b)Q(2b)}=\frac{\mathbb E e^{bY}}{\mathbb E e^{bW}}.$$

At right endpoint $B$, write $u_k=\mathbb E(BY)^k/k!$, $v_k=\mathbb E(BW)^k/k!$, $H_j=\sum_{k\le j}(c v_k-u_k)$. It suffices that

$$H_0,\dots,H_K\ge0,\quad K+1>L=6MB,\quad H_K\ge u_K L/(K+1-L),\quad c\le1.0228094.$$

Indeed for $x=b/B\in[0,1]$ the difference polynomial equals $(1-x)\sum_{j<K}H_jx^j+H_Kx^K$. The negative tail costs at most $x^Ku_K L/(K+1-L)$ by successive ratios. Thus $G\le\log c\le c-1$. Unfavorable orders are allowed. Reparametrization changes weights 2 and 1 and breaks the common $x^k$ factor. One can restrict the test to $[a,B]$ by expanding in $b-a$ with unnormalized weights $e^{aY},e^{aW}$ and $L=6M(B-a)$.

**SU(2) 2D [D].** Substitute $P=Z_{12}^2,Q=Z_{24}$ (areas), $M=24,B=2,K=384,L=288$. This tests the coupling substep at fixed geometry. On the 2D ray of fixed $A/b$ it corresponds to the target of an area step from 6 to 12. By the [character formula](../note-continuum-2026/note.tex#L283), with single plaquette normalization $I_1(2x)/x$ (integrate $2\sin^2\theta/\pi$ against $e^{2x\cos\theta}$),

$$Z_A(2x)=e^{2Ax}\sum_{d\ge1}(I_d(2x)/x)^A.$$

In the code the exponential coefficients of $dI_d(2x)/x$ for $k=2j+d-1$ are $\binom{k}{j}d/(j+d)=\binom{k}{j}-\binom{k}{j-1}$, zero elsewhere. Only $d\le1+K/A$ contribute. Products use binomial convolution, with common factor $\mathrm{lcm}(1,\ldots,33)^{48}$ in both mixed products. The integer recurrence for $10^6 k! H_k$ (same factor) verifies all conditions with **$c=1.013103$**, hence **$G\le0.013103$ on $[0,2]$**. At degree 262 instead $u_k/v_k>1.023$, and at degree 270 it exceeds $1.024>e^{0.0228094}$ (use $e^x\le1/(1-x)$).

[N] $G(12,2)\simeq0.0130172183$. For $b=2,3,4$ maximum observed discrepancy on $e$ against the direct Bessel sum through $d=80$ about $2.5\,10^{-16}$. [C] Prove the prefix condition in 3D on useful windows. Already $N=10,B=2$ gives $L=288000$ [D]. The main cost is contracting high-order Haar integrals.

## 2 · A barrier along physical time

[D] Alternative for R0, weaker than the G budget. Keep the $(4n)^2$ slice and move integer time $j=n,\dots,2n$ together with $b_j=j/t$. Let $D_j=2\log Z(j)-\log Z(2j)$ on this slice at $b_j$. By [OSA5](../osare-astra-5/README.md#L19), with $A=e^{0.05}$, $W(z)=(1-(z-1)^2/2)^{-1}$, $B=A^2W(A)$, $C=B^2W(B)$ one has $D_n\le\log C$. Use the barrier

$$H(j)=(n/j)^2[0.20+(\log C-0.20)(2-j/n)].$$

[C] Only in the band $D_j\le H(j)$ ask for

$$D_{j+1}-D_j\le H(j+1)-H(j)+3(H(j)-D_j)/j.$$

[D] For $n\ge3$, $1-3/j\ge0$ and induction gives $D_{2n}\le0.05$. The last term allows spending some slack. The square models shrinking transverse physical area. To measure the left side separate the time change at $b_j$ (nonpositive since normalized spectral probabilities concentrate under higher powers, equivalently by convexity of $\log\mathrm{Tr}\,T^s$) and the integral at time $j+1$ up to $b_{j+1}$ of $2\langle X\rangle_{j+1}-\langle X\rangle_{2j+2}$. Reparametrization inserts $\phi'$ here and changes the effective endpoints. The sign of the first term alone cannot control the second.

[N] Test of §§2–3 on a periodic real 3D scalar with precision $-\Delta+b^{-2}$, $t=7$. For each transverse momentum $p$, $\omega=2\,\mathrm{arsinh}(\sqrt{\hat p^2+b^{-2}}/2)$, $\hat p_i=2\sin(p_i/2)$. The contribution to D is $\log\coth(j\omega/2)$ since the temporal eigenvalue product is $2(\cosh(j\omega)-1)$ by factorization over roots of unity. With slack $1/j$ instead of $3/j$ the test fails at every size (maximum discrepancy about +0.01042). With $3/j$ it passes for $n=4,6,8,12,24$ (maximum left minus right about −0.000876). Slopes of $\log D$ against $\log j$ in the two half octaves at $n=24$ are about −2.065 and −2.032. The model already encodes the scale in its mass. [S] An isolated near-zero mode could prevent area dilution in Wilson.

## 3 · Signed zeros

[D] For Wilson replace each exponential $e^{sX}$ by $(1+sX/r)^r$ before integrating, separately on geometries P and Q, using total X. Convergence is uniform on compact sets by boundedness of X. The polynomials have equal degree r and constant term 1. By factorization

$$G=\lim_{r\to\infty}\int f_b\,d(\nu_P-\nu_Q),\quad f_b(z)=\log|(z-2b)/(z-b)|,$$

Here the measures count zeros with multiplicity. [C] Group by cells first, keep signs inside each and bound the sum of positive parts of cell integrals within budget in the limsup. [D] A zero-free disc alone cannot suffice for general functions since multiplying the ratio by $e^{as}$ changes G by $ab$ without new zeros (analytic example, outside Wilson). Unlike [K4](../osare-astra-5/README.md#L32) this estimates the two nominal endpoints directly, which the no-go bump moves.

[N] In the Gaussian use determinant zeros with weight $-1/2$. Split temporal frequencies on the cube into even and odd. The even ones coincide with the box, so G is the odd minus even sum of $\tfrac12\log[(1+4b^2\lambda)/(1+b^2\lambda)]$ for eigenvalues $\lambda$ of $-\Delta$. At $n=24$, $G\simeq0.009378$, yet pairing by increasing rank and summing absolute values costs 8.605, still 0.935 after summing in blocks of $N^2$ pairs. Even the positive parts exceed budget (half the variation plus half G). Maximum observed discrepancy from the temporal formula over the five n about $2.2\,10^{-13}$. These groupings already fail the test. More global cancellation remains to be found.

## Choice and reproduction

[S] Prioritize §1. Before contracting moments, test $N=10,B=2$ with Wilson samples of both mixed laws at the endpoint. Indeed [D] $\sum_{k\le j}u_k/\sum_k u_k$ is the expectation under density proportional to $e^{BY}$ of the Poisson CDF with parameter $BY$ at j (expand the CDF), similarly for W. Look for where the ratio of the two CDFs exceeds $c/e^G$, estimating G independently by plaquette integration. This can rule out windows, without certifying rare tails. The [N] discrepancies above are cross-checks without error guarantees.

[Script](test.py) · [Output](output.txt)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-12/test.py > osare-astra-12/output.txt
```

