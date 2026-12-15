# OSA · Il difetto dai soli cubi

> **Nota del referee (Opus, 12 dic): corretto con correzioni** (`review-osare-astra/`; `check_M.py` rieseguito dal coordinatore: identico salvo i tempi). (M) ai due estremi corretta [D] (costante 3q³n²(β/4)^{4n} per n ≥ 5; a β grande toroni e punti centrali trattati bene, βD₂′ → 7; controlli: 2D esatto βD_q′ → (q²−1)/2, MC 3D su 1³ e 2³); (M) nel regime intermedio resta [C]. Teorema di propagazione corretto con correzioni: analiticità nella taglia riscalata u = n/β su una striscia, uniforme in β; la prova di f = O(t²) va arrotondata per difetto (o si cita SA C-361-6(1)); «primo t_k come a» solo per t_k crescenti. P3 come entropia < 1/140 corretto. Guadagno per il programma limitato: nessuna nuova ipotesi UV dimostrata.

> **Referee note (Opus, 12 Dec): correct with corrections** (`check_M.py` rerun: identical up to timings). (M) at both ends correct; intermediate regime open. Propagation theorem correct with corrections (analyticity in u = n/β; rounding direction; increasing t_k). Entropy form of P3 correct. Limited gain: no new UV hypothesis proved.


12 dicembre 2026 · Non rivisto. [D] dimostrato, anche come implicazione con ipotesi esplicite, [C] congettura, [N] numerico, [S] intuizione. **Gap uniforme aperto.**

**Risultato principale [D].** Un controllo finito, anche enorme, del difetto a una taglia fisica rende analitici in taglia tutti i limiti di sottosuccessione alle taglie maggiori. Per identificarli basta la convergenza di un solo numero spettrale per cubo su un insieme con punto di accumulazione interno. Il numero è l'entropia di von Neumann. La sua media su un'ottava decide il test del gap.

**Fonti locali lette.** Convenzioni e trasferimento in Sussman–Alpöge, YM3 II, rr. 17725–31, confronto C-361-6(1) r. 26256, BM(6) enunciato r. 26249 e prova r. 27100. BM(6) è una rivendicazione della bozza, qui non assunta. Uso il [criterio di raddoppio](../nucleus-state/README.md#L33), il [Lemma A](../sa-bridge-routes/README.md#L474) e le [correzioni RR2](../review-sa-bridge-routes-2/README.md#L9). Il budget 0,04461 riguarda una condizione sufficiente su $W+\Delta^0$ per passare a $\delta<1/160$. Qui testo direttamente $\Delta<1/20$.

Scrivo $F=\log Z$ periodico, Haar di probabilità, azione $A=\sum_p(1-\mathrm{tr}(U_p)/2)$, $\delta=F-PV$ con $P=\inf F/V$, $D_q(n)=q^3F(n^3)-F((qn)^3)$, $\Delta=D_2$, $t=n/\beta$, $\ell=4t$. Interi $q\ge2$. Tutti i confronti geometrici sono alla stessa $\beta$.

## 1 · (M) ai due estremi

**[D]** Per ogni $n\ge3$ fissato, $D_q'(\beta)>0$ vicino a zero per $\beta>0$ e per $\beta$ abbastanza grande. Più precisamente
$$
\lim_{\beta\to\infty}\beta D_q'(\beta)=q^3-1,\qquad
D_q(n)=3q^3n^2(\beta/4)^{4n}+O_n(\beta^{4n+1})\quad(n\ge5,\ \beta\downarrow0)
$$
a $q$ fisso. Il primo coefficiente viene dalla dimensione della varietà dei vuoti regolari.

**Piccola $\beta$.** $D_q$ è analitico reale, nullo a zero e strettamente positivo altrove per $\beta>0$. Infatti allungando un lato da $n$ a $qn$ si prende $-\log\sum_i p_i^q$ coi pesi normalizzati degli autovalori di $T^n$. Ci sono almeno due pesi positivi. Sullo spazio invariante di gauge il trasferimento è la convoluzione elettrica fra due moltiplicatori positivi invertibili. La convoluzione ha coefficienti strettamente positivi in ogni spin, per lo sviluppo esponenziale nel carattere fondamentale e la decomposizione delle potenze tensoriali. Quindi il primo coefficiente non nullo ha segno positivo.

Per il valore esplicito, tolto lo scalare del vuoto elettrico, su un link di spin $k/2$ l'autovalore è $(\beta/2)^k/(k+1)!+O(\beta^{k+1})$ (molteplicità uno dello spin massimo, divisione per la dimensione). Sulla sezione $a\times b$ con $a,b\ge5$ ogni rete non vuota invariante contiene un ciclo, perché nessun vertice può avere grado uno. Costo minimo $\sum k=4$, con $ab$ stati, i bordi delle plaquette, ciascuno con un solo accoppiamento invariante. Il resto costa almeno 5 e pesa $O(\beta^5)$ in traccia: i termini del carattere di ordine $r$ hanno somma delle dimensioni con molteplicità $2^r$, quindi la coda totale è dominata dalla coda esponenziale a volume fisso. I moltiplicatori $1+O(\beta)$ alterano ciascun autovalore di un fattore $1+O(\beta)$ per min-max (confrontare $K^{1/2}D^2K^{1/2}$ con $K$). Il difetto direzionale inizia con $qab(\beta/4)^{4n}$. Sommare con pesi $q^2,q,1$ sulle sezioni $n^2,qn\times n,(qn)^2$.

**Grande $\beta$, inclusi i punti singolari.** Fissare un albero massimale contenente i tre assi uscenti dall'origine senza gli spigoli di chiusura. Resta Haar prodotto su $2V+1$ link, di cui tre olonomie $H_i$ generatrici. Per ogni altro generatore dell'albero dividere la sua olonomia per la parola ordinata nelle $H_i$ con gli stessi avvolgimenti. Chiamare $Y$ questi $2V-2$ residui. La misura resta prodotto e, in norma matriciale euclidea,
$$
 A\asymp_n \sum |Y-1|^2+\sum_{i<j}|H_iH_j-H_jH_i|^2 .
$$
Infatti residui e commutatori sono parole nel sottogruppo normale generato dalle facce (la presentazione del toro ha quoziente $\mathbb Z^3$). Reciprocamente imporli banali annulla tutte le facce. Per ciascuna delle finitissime parole usare la disuguaglianza triangolare sui prodotti di coniugati, poi elevare al quadrato.

Scrivere $H_i$ come quaternioni con parte vettoriale $v_i$. I commutatori misurano $2|v_i\times v_j|$. Fuori dalle otto triple centrali gli zeri sono regolari di codimensione $d=6V-6+4$: fissato un asse non centrale, gli altri due elementi devono stare sul suo cerchio, due vincoli trasversi ciascuno. La comparabilità dà Hessiana normale positiva. Nelle carte centrali con $r=\max|v_i|<\eta<1/2$, integrare prima $Y$, poi per i due vettori minori una coordinata parallela di lunghezza al più $2r$ e due gaussiane trasverse. Il contributo a $Z$ è al più
$$
 C_n\beta^{-3V+3}\int_0^\eta r^2 [r/(\beta r^2)]^2\,dr
 = C_n\eta\,\beta^{-3V+1}.
$$
Vale anche con inserzione $\beta A$ usando $x e^{-x}\le C e^{-x/2}$. Sulla parte regolare con taglio liscio, riscalare le normali di $\sqrt\beta$ e applicare convergenza dominata gaussiana. Il limite di $\beta^{d/2} Z$ è positivo e finito togliendo il taglio per la stima sopra, quello con inserzione è $d/2$ volte tanto. Dunque $\beta\langle A\rangle\to3V-1$. Sottrarre fra i volumi dà il segno asserito.

**Banco e verdetto.** [D] In 2D (M) vale a ogni $\beta$: nella [somma esatta](../sa-bridge-routes/README.md#L874) i pesi sono proporzionali a $(I_j/I_1)^{n^2}$, $j\ge1$. Ogni rapporto $r=I_{j+1}/I_j$ cresce: dalle serie $r'=1-(2j+1)r/\beta-r^2$, positivo all'inizio e con $r''>0$ a ogni zero di $r'$. Quindi lo score (derivata logaritmica del peso grezzo) cresce con $j$, mentre i pesi decrescono ($r<1$). La derivata di $-\log\sum p_j^{q^2}$ è $q^2$ volte la differenza delle medie dello score sotto $p$ e sotto i pesi ripotenziati, positiva per ordinamento. Le serie fattoriali consentono la derivazione. [C] In 3D testare $\beta(\langle A\rangle_{qn}-q^3\langle A\rangle_n)$ contro $7$ per $q=2$ e cercare cambi di segno intermedi. Nessuna uniformità in $n$ nella prova, in particolare a $\beta\sim n$.

## 2 · Casimir da un insieme di taglie corto

**[D] Teorema di propagazione.** Sia $\beta\to\infty$ in una famiglia qualsiasi. Assumere
$$
 (B)\qquad \sup_\beta D_q(\lfloor a\beta\rfloor;\beta)<\infty,\quad a>0
$$
per la coda della famiglia. Considerare i cubi $n=\lfloor t\beta\rfloor$. Ogni successione ha una sottosuccessione con limiti localmente uniformi e reali analitici su $t>a$ per $\delta(n^3)$, tutti i $D_p(n)$ interi $p\ge2$ e
$$
 S_\beta(n)=-\mathrm{Tr}\,\rho\log\rho,\qquad \rho=T_{n,n}^n/Z(n^3).
$$
Se **uno** fra $\delta$, $D_q$, $S_\beta$ converge su un insieme con punto di accumulazione in $(a,\infty)$, convergono tutti sull'intero intervallo. Si può usare il solo $D_q$ su una successione $t_k\to t_0$ di punti distinti, prendendo il primo come $a$ se $a<t_0$. Il limite è lungo la famiglia scelta.

**Prova.** Il Lemma A dà $\delta(\lfloor a\beta\rfloor^3)\le D_q/(q-1)^3$. Su rettangoli di lati riscalati in $[a,R]$, la monotonia della densità $F/V$ limita $\delta$ con una costante dipendente solo da $B,a,R$. Interpolare $E=\exp\delta$ in una coordinata $u$, lasciando intere le altre due lunghezze $b,c$:
$$
 E(u)=\sum_{\lambda_i>0}\exp[\beta u(\log\lambda_i(T_{b,c})-bcP)] .
$$
Per parti reali in un compatto interno il modulo è limitato uniformemente: prendere il valore alla parte reale, poi interpolare per convessità fra siti. La serie è olomorfa per convergenza normale locale (dominare ai due estremi reali). Cauchy limita tutte le derivate pure, quindi l'interpolazione trilineare sui siti è equicontinua. Estrarre su compatti. Per ogni retta coordinata approssimare i lati trasversi con siti: le estensioni olomorfe convergono localmente per famiglia normale e unicità dai valori reali (errore dell'interpolazione lineare tendente a zero). Convergono pure le derivate lungo rette mobili, per lo stesso argomento di sottosuccessione.

Su un cubetto interno sviluppare il limite in Chebyshev nelle tre variabili. Le ellissi complesse in una variabile possono essere scelte con lo stesso parametro $r>1$ e limite di modulo uniforme per le altre due variabili reali. Spostando il contorno nella variabile di indice massimo ($x=(z+z^{-1})/2$ dopo riscalamento), i coefficienti sono $O(r^{-\max(i,j,k)})$. Quindi la serie converge olomorficamente su ellissi prodotto di parametro $1<s<r^{1/3}$ e coincide sul reale per unicità di Fourier. Il logaritmo è reale analitico perché $E\ge1$ sul reale.

Chiamare $f(t)$ il limite di $\delta$ sulla diagonale. Per simmetria la derivata parziale del logaritmo vale $f'/3$ lì. L'identità spettrale $S_\beta=(1-u\partial_u)\log E$ al cubo dà
$$
 S(t)=f(t)-tf'(t)/3,\qquad D_{q,\infty}(t)=q^3 f(t)-f(qt).
$$
Due limiti uguali su un insieme di unicità per una delle quantità sono uguali per essa ovunque. Nel caso $S$ la differenza delle $f$ sarebbe $Ct^3$, nel caso $D_q$ si moltiplicherebbe per $q^3$ a ogni dilatazione. Entrambe impossibili salvo differenza nulla: il Lemma A e la monotonia di densità, arrotondando il rapporto dei lati all'intero superiore, danno $f(t)=O(t^2)$ all'infinito. Questo conclude la prova.

**Uso per (H⁺).** [D] Lungo $\beta_j=L^j b$ basta O2 puntuale per $D_q$ alle taglie indicate (perdite sommabili anche diverse per ogni taglia). Si ottiene convergenza uniforme sui compatti maggiori, senza tasso. Qui si varia il lato alla stessa $\beta_j$, mentre nella [§3 di Fable](../sa-bridge-routes/README.md#L813) si varia $\beta$ a lato fissato. Una sola fase $b$ resta una sola fase. [C] Provare prima (B) e convergenza di $S_\beta$ a taglie piccole dove le olonomie dominano. [S] L'analiticità propaga dati esatti, con potenziale grave instabilità per dati rumorosi. Un'espansione asintotica a $t=0$ da sola non distingue un termine $e^{-1/t}$.

## 3 · P3 come entropia media

**[D]** Integrando la derivata di $f(t)/t^3$ su ogni sottolimite di §2,
$$
 D_{q,\infty}(t)=3q^3\int_1^q S(tu)u^{-4}\,du,\qquad
 f(t)=3\int_1^\infty S(tu)u^{-4}\,du .
$$
Il secondo bordo sparisce per la crescita d'area. Sul primo intervallo il peso ha massa $q^3-1$. Per $q=2$ basta quindi **media ponderata di $S$ inferiore a $1/140$**. Si evita la sottrazione di energie di vuoto e si usa una sola forma geometrica. Se (B) vale per tutti i $\beta$ grandi e ogni sottolimite passa il test a qualche $t>a$, il gap è uniforme: altrimenti scegliere $\beta_j\to\infty$ senza seme per $n\le j\beta_j$, estrarre e contraddire al $t$ buono. Con unicità basta un solo $t$ per tutti, con $m/g^2>0.306/(4t)$ dal criterio citato. Se il test fallisce ovunque in un limite, $\limsup_{t\to\infty} S(t)\ge1/140$.

**Banco [N].** [Script](test_scalar.py) e [output](out.txt). Scalare reale gaussiano 3D periodico, massa reticolare $m=t/n$. Per modo spaziale $k$ l'energia è $2\,\mathrm{asinh}\sqrt{m^2/4+\sum_i\sin^2(\pi k_i/a_i)}$ sui lati $a_i$, dalla fattorizzazione del determinante temporale in $(1-e^{-nE})^2 e^{nE}$. Uso $G=-\log(1-e^{-z})$, $S=G+z/(e^z-1)$ per $z=nE$. Confronto telescopio esatto reticolare, trapezi sulle entropie cubiche e integrale continuo con $z=\sqrt{(tu)^2+4\pi^2|k|^2}$.

| $t$ | integrale | $\Delta_{128}$ meno integrale | trapezi meno $\Delta_{128}$ |
|---|---:|---:|---:|
|2|2.460559|0.0003062|0.0003347|
|6|0.071946|0.00007584|0.00002657|
|8|0.011953|0.00002528|0.00000653|

[N] Scarti osservati circa divisi per quattro da 64 a 128. Controllo indipendente col determinante a 8 entro $7\,10^{-13}$, variazione del taglio dei modi da 6 a 12 entro $2\,10^{-16}$, stima di quadratura entro $3\,10^{-14}$. Diagnostica double, nessun intervallo certificato. Riproduzione dalla radice:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra/test_scalar.py
```

**Verdetto e prossimo lemma.** Preferisco §2–3. [C] Sotto (B), a $t_k=t_0+h/k$ con $t_0>a,h>0$, provare che per ogni $k$ convergono le somme $\sum_{0\le nE_i\le R} e^{-nE_i}$ per una successione $R\to\infty$ di tagli, con $E_i=-\log(\lambda_i/\lambda_0)$, e le analoghe somme con fattore $nE_i$. [D] Basta per $S_\beta$: scegliendo $a/t_k<c<1$, la coda combinata è al più $\sup_{x>R}(1+x)e^{-(1-c)x}\,\mathrm{Tr}(T/\lambda_0)^{cn}$, con traccia uniformemente limitata da §2 perché $\log\lambda_0\ge n^2P$ per limite di tubo. Testare i primi livelli inclusi i flussi su cubi successivi. Resta da controllare (B), identificare questi dati infrarossi e ottenere la piccolezza a una taglia. Il banco libero non dimostra nessuno di questi input per Wilson.

# English version · The defect from cubes alone

12 December 2026 · Unreviewed. [D] proved, including implications with explicit assumptions, [C] conjecture, [N] numerical, [S] intuition. **The uniform gap remains open.**

**Main result [D].** A finite, even enormous, bound on the defect at one physical size makes every subsequential limit analytic in size at larger sizes. To identify the limits it suffices to have convergence of one spectral number per cube on a set with an interior accumulation point. That number is the von Neumann entropy. Its average over one doubling decides the gap test.

**Local sources consulted.** Conventions and transfer in Sussman–Alpöge, YM3 II, lines 17725–31, comparison C-361-6(1) line 26256, BM(6) statement line 26249 and proof line 27100. BM(6) is a draft claim and is not assumed here. I use the [doubling criterion](../nucleus-state/README.md#L33), [Lemma A](../sa-bridge-routes/README.md#L474) and [RR2 corrections](../review-sa-bridge-routes-2/README.md#L9). The 0.04461 budget concerns a sufficient condition on $W+\Delta^0$ for obtaining $\delta<1/160$. Here I test $\Delta<1/20$ directly.

Write $F=\log Z$ with periodic boundaries, probability Haar measure, action $A=\sum_p(1-\mathrm{tr}(U_p)/2)$, $\delta=F-PV$ with $P=\inf F/V$, $D_q(n)=q^3F(n^3)-F((qn)^3)$, $\Delta=D_2$, $t=n/\beta$, $\ell=4t$. Integers $q\ge2$. All geometric comparisons are at the same $\beta$.

## 1 · (M) at both ends

**[D]** For each fixed $n\ge3$, $D_q'(\beta)>0$ near zero for $\beta>0$ and for sufficiently large $\beta$. More precisely
$$
\lim_{\beta\to\infty}\beta D_q'(\beta)=q^3-1,\qquad
D_q(n)=3q^3n^2(\beta/4)^{4n}+O_n(\beta^{4n+1})\quad(n\ge5,\ \beta\downarrow0)
$$
at fixed $q$. The first coefficient comes from the dimension of the regular vacuum manifold.

**Small $\beta$.** $D_q$ is real analytic, zero at zero and strictly positive for $\beta>0$. Indeed extending one side from $n$ to $qn$ gives $-\log\sum_i p_i^q$ with normalized eigenvalue weights of $T^n$. At least two weights are positive. On the gauge invariant space the transfer is electric convolution between two positive invertible multipliers. The convolution has strictly positive coefficients in every spin by expanding the exponential in the fundamental character and decomposing tensor powers. Hence the first nonzero coefficient is positive.

For the explicit value, removing the electric vacuum scalar, on a spin $k/2$ link the eigenvalue is $(\beta/2)^k/(k+1)!+O(\beta^{k+1})$ (highest spin multiplicity one, division by dimension). On the $a\times b$ section with $a,b\ge5$ every nonempty invariant network contains a cycle since no vertex can have degree one. Minimum cost $\sum k=4$, with $ab$ states, the plaquette boundaries, each with a unique invariant coupling. The remainder costs at least 5 and has trace $O(\beta^5)$: character terms of order $r$ have sum of dimensions with multiplicity $2^r$, so the total tail is dominated by the exponential tail at fixed volume. The multipliers $1+O(\beta)$ change each eigenvalue by a factor $1+O(\beta)$ by min-max (compare $K^{1/2}D^2K^{1/2}$ with $K$). The directional defect starts with $qab(\beta/4)^{4n}$. Sum with weights $q^2,q,1$ on sections $n^2,qn\times n,(qn)^2$.

**Large $\beta$, including singular points.** Fix a spanning tree containing the three axes from the origin without the closing edges. Product Haar measure remains on $2V+1$ links, including three generating holonomies $H_i$. For every other tree generator divide its holonomy by the ordered word in the $H_i$ with the same winding numbers. Call these $2V-2$ residuals $Y$. The measure remains a product and, in Euclidean matrix norm,
$$
 A\asymp_n \sum |Y-1|^2+\sum_{i<j}|H_iH_j-H_jH_i|^2 .
$$
Indeed residuals and commutators are words in the normal subgroup generated by faces (the torus presentation has quotient $\mathbb Z^3$). Conversely setting them to the identity kills all faces. For each of the finitely many words use the triangle inequality on products of conjugates, then square.

Write $H_i$ as quaternions with vector parts $v_i$. The commutators measure $2|v_i\times v_j|$. Away from the eight central triples the zeros are regular of codimension $d=6V-6+4$: fixing a noncentral axis forces the two other elements onto its circle, two transverse constraints each. Comparability gives a positive normal Hessian. In central charts with $r=\max|v_i|<\eta<1/2$, integrate $Y$ first, then for each smaller vector one parallel coordinate of length at most $2r$ and two transverse Gaussians. The contribution to $Z$ is at most
$$
 C_n\beta^{-3V+3}\int_0^\eta r^2 [r/(\beta r^2)]^2\,dr
 = C_n\eta\,\beta^{-3V+1}.
$$
This also holds with insertion $\beta A$ using $x e^{-x}\le C e^{-x/2}$. On the regular part with smooth cutoff, rescale normals by $\sqrt\beta$ and use Gaussian dominated convergence. The limit of $\beta^{d/2} Z$ is positive and finite on removing the cutoff by the estimate above, and the limit with insertion is $d/2$ times as much. Thus $\beta\langle A\rangle\to3V-1$. Subtraction between volumes gives the asserted sign.

**Benchmark and verdict.** [D] In 2D (M) holds for every $\beta$: in the [exact sum](../sa-bridge-routes/README.md#L874) weights are proportional to $(I_j/I_1)^{n^2}$, $j\ge1$. Each ratio $r=I_{j+1}/I_j$ increases: the series give $r'=1-(2j+1)r/\beta-r^2$, positive initially and with $r''>0$ at any zero of $r'$. Thus the score (log derivative of the raw weight) increases with $j$, while weights decrease ($r<1$). The derivative of $-\log\sum p_j^{q^2}$ is $q^2$ times the difference of score averages under $p$ and under the renormalized powered weights, positive by ordering. Factorial series allow differentiation. [C] In 3D test $\beta(\langle A\rangle_{qn}-q^3\langle A\rangle_n)$ against $7$ for $q=2$ and look for intermediate sign changes. The proof has no uniformity in $n$, particularly at $\beta\sim n$.

## 2 · Casimir from a short range of sizes

**[D] Propagation theorem.** Let $\beta\to\infty$ in any family. Assume
$$
 (B)\qquad \sup_\beta D_q(\lfloor a\beta\rfloor;\beta)<\infty,\quad a>0
$$
on the tail of the family. Consider cubes $n=\lfloor t\beta\rfloor$. Every sequence admits a subsequence with locally uniform, real analytic limits on $t>a$ for $\delta(n^3)$, all $D_p(n)$ for integers $p\ge2$ and
$$
 S_\beta(n)=-\mathrm{Tr}\,\rho\log\rho,\qquad \rho=T_{n,n}^n/Z(n^3).
$$
If **one** of $\delta$, $D_q$, $S_\beta$ converges on a set with an accumulation point in $(a,\infty)$, all converge on the whole interval. One may use just $D_q$ on a sequence $t_k\to t_0$ of distinct points, taking the first as $a$ if $a<t_0$. The limit is along the chosen family.

**Proof.** Lemma A gives $\delta(\lfloor a\beta\rfloor^3)\le D_q/(q-1)^3$. On rectangles with rescaled sides in $[a,R]$, monotonicity of the density $F/V$ bounds $\delta$ by a constant depending only on $B,a,R$. Interpolate $E=\exp\delta$ in one coordinate $u$, keeping the other two lengths $b,c$ integral:
$$
 E(u)=\sum_{\lambda_i>0}\exp[\beta u(\log\lambda_i(T_{b,c})-bcP)] .
$$
For real parts in an interior compact set the modulus is uniformly bounded: take the value at the real part, then interpolate by convexity between sites. The series is holomorphic by local normal convergence (dominate at both real endpoints). Cauchy bounds all pure derivatives, hence trilinear interpolation on sites is equicontinuous. Extract on compact sets. For each coordinate line approximate transverse sides by sites: holomorphic extensions converge locally by normal families and uniqueness from real values (vanishing linear interpolation error). Derivatives also converge along moving lines by the same subsequence argument.

On a small interior cube expand the limit in Chebyshev polynomials in three variables. Complex ellipses in one variable can be chosen with common parameter $r>1$ and uniform modulus bound for the other two real variables. Moving the contour in the variable with largest index ($x=(z+z^{-1})/2$ after rescaling), coefficients are $O(r^{-\max(i,j,k)})$. Thus the series converges holomorphically on product ellipses of parameter $1<s<r^{1/3}$ and agrees on the real domain by Fourier uniqueness. The logarithm is real analytic since $E\ge1$ on the real domain.

Call the diagonal limit of $\delta$ $f(t)$. By symmetry the partial derivative of the logarithm there is $f'/3$. The spectral identity $S_\beta=(1-u\partial_u)\log E$ at the cube gives
$$
 S(t)=f(t)-tf'(t)/3,\qquad D_{q,\infty}(t)=q^3 f(t)-f(qt).
$$
Two limits agreeing on a uniqueness set for one quantity agree everywhere for that quantity. For $S$ the difference of the $f$ functions would be $Ct^3$, for $D_q$ it would multiply by $q^3$ at every dilation. Both are impossible unless the difference vanishes: Lemma A and density monotonicity, rounding the side ratio up to the next integer, give $f(t)=O(t^2)$ at infinity. This concludes the proof.

**Use for (H⁺).** [D] Along $\beta_j=L^j b$ pointwise O2 for $D_q$ at the indicated sizes suffices (summable losses may differ for each size). This yields uniform convergence on larger compact sets without a rate. Here one varies side at the same $\beta_j$, whereas [Fable §3](../sa-bridge-routes/README.md#L813) varies $\beta$ at fixed side. One phase $b$ remains one phase. [C] First try to prove (B) and convergence of $S_\beta$ at small sizes where holonomies dominate. [S] Analyticity propagates exact data, with potentially severe instability for noisy data. An asymptotic expansion at $t=0$ alone cannot distinguish an $e^{-1/t}$ term.

## 3 · P3 as mean entropy

**[D]** Integrating the derivative of $f(t)/t^3$ on each subsequential limit of §2,
$$
 D_{q,\infty}(t)=3q^3\int_1^q S(tu)u^{-4}\,du,\qquad
 f(t)=3\int_1^\infty S(tu)u^{-4}\,du .
$$
The second boundary term vanishes by area growth. On the first interval the weight has mass $q^3-1$. For $q=2$ a **weighted mean of $S$ below $1/140$** therefore suffices. This avoids vacuum energy subtraction and uses just one shape. If (B) holds for all large $\beta$ and every subsequential limit passes the test at some $t>a$, the gap is uniform: otherwise choose $\beta_j\to\infty$ without a seed for $n\le j\beta_j$, extract and contradict at the good $t$. With uniqueness one $t$ suffices for all, with $m/g^2>0.306/(4t)$ from the cited criterion. If the test fails everywhere in a limit, $\limsup_{t\to\infty} S(t)\ge1/140$.

**Benchmark [N].** [Script](test_scalar.py) and [output](out.txt). Periodic 3D real Gaussian scalar, lattice mass $m=t/n$. Per spatial mode $k$ the energy is $2\,\mathrm{asinh}\sqrt{m^2/4+\sum_i\sin^2(\pi k_i/a_i)}$ on sides $a_i$, from factoring the temporal determinant as $(1-e^{-nE})^2 e^{nE}$. I use $G=-\log(1-e^{-z})$, $S=G+z/(e^z-1)$ for $z=nE$. I compare the exact lattice telescope, trapezoids on cubic entropies and continuum integral with $z=\sqrt{(tu)^2+4\pi^2|k|^2}$.

| $t$ | integral | $\Delta_{128}$ minus integral | trapezoids minus $\Delta_{128}$ |
|---|---:|---:|---:|
|2|2.460559|0.0003062|0.0003347|
|6|0.071946|0.00007584|0.00002657|
|8|0.011953|0.00002528|0.00000653|

[N] Observed differences roughly quartered from 64 to 128. Independent determinant check at 8 within $7\,10^{-13}$, mode cutoff change from 6 to 12 within $2\,10^{-16}$, quadrature estimate within $3\,10^{-14}$. Double precision diagnostics, no certified intervals. Reproduce from the root:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra/test_scalar.py
```

**Verdict and next lemma.** I favor §2–3. [C] Under (B), at $t_k=t_0+h/k$ with $t_0>a,h>0$, prove that for each $k$ the sums $\sum_{0\le nE_i\le R} e^{-nE_i}$ converge for a sequence $R\to\infty$ of cutoffs, with $E_i=-\log(\lambda_i/\lambda_0)$, as do the analogous sums with factor $nE_i$. [D] This suffices for $S_\beta$: choosing $a/t_k<c<1$, the combined tail is at most $\sup_{x>R}(1+x)e^{-(1-c)x}\,\mathrm{Tr}(T/\lambda_0)^{cn}$, with trace uniformly bounded by §2 since $\log\lambda_0\ge n^2P$ by the tube limit. Test the first levels including fluxes on successive cubes. It remains to control (B), identify these infrared data and establish smallness at one size. The free benchmark proves none of these inputs for Wilson.
