# OSA16 · Un passo attraverso β = 2

**[cert] Certificato con ipotesi, non rivisto.** Per Wilson SU(2) periodico 3D, $n=6$, $0.999958\le\beta\le1.000042$, dunque $t\in[6/1.000042,6/0.999958]$, vale

$$e(6;\beta)\le0.0045,\qquad G(12,\beta)\le e(12;2\beta)\le0.022178458326<0.0228094.$$

È un passo della [regola](../note-continuum-2026/note.tex#L449) sull'intera finestra, fino a $2\beta=2.000084$. Si usa un secondo seme vicino all'arrivo. La linearità serve a estendere quel singolo punto in entrambe le direzioni.

### Ipotesi

[D] Assumo la rappresentazione di trasferimento positiva nelle tre direzioni, con potenze a traccia finita alle taglie usate e simmetria per permutazione. Pongo $F=\log\int\exp(bS)$ con Haar prodotto normalizzato, $S=\sum_p\mathrm{tr}(U_p)/2$, $D(s;a,c)=2F(s,a,c)-F(2s,a,c)$, $e(s;b)=D(s;2s,2s)$. I termini proporzionali al volume si cancellano. Con $p_i=\lambda_i^s/\sum_j\lambda_j^s$ si ha $D=-\log\sum p_i^2\ge0$.

[cert] Assumo due maggioranti, arrotondando il primo verso l'alto.

* [FB corretto](../full-band-corrected/README.md#L13), [dominio](../full-band/README.md#L24) e [ipotesi](../full-band/README.md#L164). Su $[0.50,1.425]$, $e(4)\le8F(4,4,4)-F(8,8,8)\le0.009671$ per telescopio di tre D non negativi e interpolazione FB a celle. Servono correttezza dei kernel e della mappa FF, formule di inserzione e reti di spin, identità twist–traccia, blocchi, raddoppio e stime di Bessel.
* [OSA10 rivisto](../review-seed-3x3/README.md#L157), [ipotesi](../seed-3x3/README.md#L43). Solo $e(3;2)\le0.055111183994$. Si ereditano kernel, identità 6j/9j, simmetrie, copertura e code, ripristino JSON. Per entrambi si assumono i controlli indicati su binary64 al più vicino, subnormali, assenza di overflow, sqrt e fsum corretti e allargamento esterno, senza BLAS per i limiti. Nessun ricalcolo dei semi.

### Prova [D] dati gli ingressi

**Partenza.** Applico il [cambio di taglia](../tail-t25/README.md#L28) con $q=6/4$. Se $\exp D\le A<2$, $p_0=\max p_i\ge1/A>1/2$. Da $1/A\le p_0^2+(1-p_0)^2$ segue $(1-p_0)/p_0\le r$ quando $0\le r<1$ e $A(1+r^2)\le(1+r)^2$, per monotonia. Allungando un lato trasverso da 8 a 12,

$$F(4,12,v)\le qF(4,8,v),\quad F(8,12,v)\ge2q(F(4,8,v)+\log p_0).$$

La prima segue dalla monotonia delle norme, la seconda dal massimo nella sezione $8\times v$. Per $v=8,12$ in successione si aggiorna $A\gets(1+r)^3$. Da $A=\exp(0.009671)$ bastano $r=0.006,0.010$, poi $0.017$ sulla sezione finale. Allungando il tempo da 4 a 6, la somma dei rapporti al massimo scende a non più di $r^q$ per superadditività della potenza. Quindi $e(6)\le2\log(1+r^q)\le0.0045$.

**Varianza.** Nella scatola $3\times6\times6$ ci sono 324 link e 324 placchette. Per ogni link j, $Y_j$ somma i quattro addendi di S incidenti, $4S=\sum_jY_j$. Dati gli altri link, $S-Y_j$ è costante e la legge è Haar inclinata da $\exp(bY_j)$. Il cambio di segno del link inverte $Y_j$, quindi per $b\ge0$ la media condizionata $m_j$ appartiene a $[0,4]$. La sua varianza è al più 4, quella condizionata di $Y_j$ al più 16, usando il quadrato della semilunghezza. Per covarianza totale e Cauchy–Schwarz, con $u^2=\mathrm{Var}(S)$,

$$u^2=\tfrac14\sum_j\left[\mathbb E\mathrm{Var}(Y_j\mid\text{altri})+\mathrm{Cov}(S,m_j)\right]\le1296+162u,\qquad u\le170.$$

Non occorre indipendenza tra link. Per linearità e limitatezza $F''=\mathrm{Var}(S)$, dunque $f(b)=e(3;b)$ soddisfa $f''\le2L^2$, $L=170$, scartando la varianza del cubo. Posto $s=0.23476$, $f(2)\le s^2$. In $2\pm s/L$ la parabola superiore $s^2+f'(2)h+L^2h^2$ deve essere non negativa. Ne segue $|f'(2)|\le2Ls$ e quindi

$$f(2+h)\le(s+L|h|)^2\le0.062020921600\qquad(|h|\le0.000084).$$

**Arrivo.** Per [OSA5](../osare-astra-5/README.md#L13), con $A\ge\exp e(l)$, $W(A)=1/(1-(A-1)^2/2)$, formare $B=A^2W(A)$, $C=B^2W(B)$. Allora $\exp e(2l)\le W(C)$. Infatti a sezione fissa, raddoppiando il tempo, la perdita di purezza è $2\sum_{i<j}(p_ip_j)^2/(\sum p_i^2)^2\le(\exp D-1)^2/2$. Raddoppiando invece un lato trasverso $2l$ si ha $D(l;4l,v)\le2D(l;2l,v)+D(2l;2l,v)$ per positività del difetto lungo quel lato nel numeratore. Si applica due volte, poi si raddoppia il tempo. Tutti gli argomenti di W sono sotto 2. A $2\beta$ i tetti di $\exp e-1$ sono 0.046646687090 e 0.022178458326 per 6 e 12. Con $\log x\le x-1$ ed $e(12;\beta)\ge0$ segue la tesi.

[D] [Script](check.py) e [uscita](check.txt). Frazioni esatte, arrotondamento superiore a 12 decimali, Taylor di grado 6 con coda dal termine 7 in progressione di ragione $x/8$ come maggiorante. Controllo separato più largo con coda dal termine 2 e ragione $x/2$, margine almeno 0.0004094. Dalla radice

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-16/check.py
```

### Priorità

Precedenti diretti sono OSA5, OSA9 [§3](../tail-t25/README.md#L54) (parabola per δ e condizionamento per la media), OSA10 e la [stima di tipo Glaeser](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1651-07.pdf). Qui il condizionamento entra nella covarianza totale per la curvatura di e e basta una sola ancora di arrivo. La [nota Hexagon](https://hexagonmath.org/2612.02333v2) e la [bibliografia locale](../note-continuum-2026/refs.bib) inquadrano il problema. Sussman–Alpöge rr. 18756–18762 assumono il controllo di scatola, vedi anche bibliografia rr. 43207–43217.

Ricerca mirata arXiv 22/12/2025–22/12/2026 (filtro web imperfetto) e Hexagon con Wilson, SU(2), mass gap, purity, variance, coupling interpolation. [Grover](https://arxiv.org/pdf/2611.07400) e [rStation](https://rstation.ai/problems/yang_mills/papers/4), incluse bibliografie, trattano propagazione di purezza. Per [OpenAI](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) solo scheda e [riesame locale](../review-priority-purity/README.md#L11), PDF e bibliografia non verificati direttamente. Nessun riscontro della stessa finestra nei testi controllati. Priorità da verificare.

### Che cosa non è dimostrato

Il passo usa un tetto assoluto all'arrivo. Nessuna stima utile qui da 1.76–1.80 verso 3.52–3.60, nessuna iterazione verso 4, copertura del Lemma 1 o conclusione al continuo. Non si dimostra la regola dalla sola piccolezza del seme iniziale.

## English version

### OSA16 · One step across β = 2

**[cert] Certified with hypotheses, unreviewed.** For periodic 3D Wilson SU(2), $n=6$, $0.999958\le\beta\le1.000042$, hence $t\in[6/1.000042,6/0.999958]$, we have

$$e(6;\beta)\le0.0045,\qquad G(12,\beta)\le e(12;2\beta)\le0.022178458326<0.0228094.$$

This gives one step of the [rule](../note-continuum-2026/note.tex#L449) throughout the window, up to $2\beta=2.000084$. It uses a second seed near the endpoint. Linearity extends that single point in both directions.

### Assumptions

[D] Assume a positive transfer representation in all three directions with trace-class powers at the sizes used and permutation symmetry. Set $F=\log\int\exp(bS)$ with normalized product Haar measure, $S=\sum_p\mathrm{tr}(U_p)/2$, $D(s;a,c)=2F(s,a,c)-F(2s,a,c)$, $e(s;b)=D(s;2s,2s)$. Volume terms cancel. With $p_i=\lambda_i^s/\sum_j\lambda_j^s$ we have $D=-\log\sum p_i^2\ge0$.

[cert] I assume two upper bounds, rounding the first upwards.

* [Corrected FB](../full-band-corrected/README.md#L13), [domain](../full-band/README.md#L24) and [assumptions](../full-band/README.md#L164). On $[0.50,1.425]$, $e(4)\le8F(4,4,4)-F(8,8,8)\le0.009671$ by telescoping three nonnegative D terms and FB cell interpolation. This requires correct kernels and FF map, insertion and spin network formulas, twist–trace identities, blocks, doubling and Bessel bounds.
* [Reviewed OSA10](../review-seed-3x3/README.md#L157), [assumptions](../seed-3x3/README.md#L43). Only $e(3;2)\le0.055111183994$. Inherited inputs include kernels, 6j/9j identities, symmetries, coverage and tails, JSON round trips. Both inputs assume the indicated checks on nearest binary64, subnormals, no overflow, correct sqrt and fsum and outward widening, without BLAS for bounds. Neither seed was recomputed.

### Proof [D] given the inputs

**Start.** Apply the [size change](../tail-t25/README.md#L28) with $q=6/4$. If $\exp D\le A<2$, $p_0=\max p_i\ge1/A>1/2$. From $1/A\le p_0^2+(1-p_0)^2$ we obtain $(1-p_0)/p_0\le r$ whenever $0\le r<1$ and $A(1+r^2)\le(1+r)^2$, by monotonicity. Extending one transverse side from 8 to 12,

$$F(4,12,v)\le qF(4,8,v),\quad F(8,12,v)\ge2q(F(4,8,v)+\log p_0).$$

The first follows from norm monotonicity, the second from the maximum on the $8\times v$ slice. For $v=8,12$ in turn update $A\gets(1+r)^3$. Starting at $A=\exp(0.009671)$ take $r=0.006,0.010$, then $0.017$ on the final slice. Extending time from 4 to 6 reduces the sum of excited-to-leading ratios to at most $r^q$ by superadditivity of the power. Hence $e(6)\le2\log(1+r^q)\le0.0045$.

**Variance.** The $3\times6\times6$ box has 324 links and 324 plaquettes. For each link j let $Y_j$ sum the four incident terms of S, so $4S=\sum_jY_j$. Given the other links, $S-Y_j$ is constant and the law is Haar tilted by $\exp(bY_j)$. Negating the link reverses $Y_j$, so for $b\ge0$ the conditional mean $m_j$ lies in $[0,4]$. Its variance is at most 4 and the conditional variance of $Y_j$ at most 16 by the squared half-range bound. By total covariance and Cauchy–Schwarz, with $u^2=\mathrm{Var}(S)$,

$$u^2=\tfrac14\sum_j\left[\mathbb E\mathrm{Var}(Y_j\mid\text{others})+\mathrm{Cov}(S,m_j)\right]\le1296+162u,\qquad u\le170.$$

No independence between links is required. Linearity and boundedness give $F''=\mathrm{Var}(S)$, so $f(b)=e(3;b)$ satisfies $f''\le2L^2$, $L=170$, dropping the cube variance. Set $s=0.23476$, so $f(2)\le s^2$. At $2\pm s/L$ the upper parabola $s^2+f'(2)h+L^2h^2$ must be nonnegative. Hence $|f'(2)|\le2Ls$ and

$$f(2+h)\le(s+L|h|)^2\le0.062020921600\qquad(|h|\le0.000084).$$

**Endpoint.** By [OSA5](../osare-astra-5/README.md#L13), with $A\ge\exp e(l)$, $W(A)=1/(1-(A-1)^2/2)$, form $B=A^2W(A)$, $C=B^2W(B)$. Then $\exp e(2l)\le W(C)$. Indeed at fixed slice, doubling time gives purity loss $2\sum_{i<j}(p_ip_j)^2/(\sum p_i^2)^2\le(\exp D-1)^2/2$. Doubling a transverse side $2l$ gives $D(l;4l,v)\le2D(l;2l,v)+D(2l;2l,v)$ by nonnegativity of the defect along that side in the numerator. Apply twice, then double time. All arguments of W are below 2. At $2\beta$ the bounds on $\exp e-1$ are 0.046646687090 and 0.022178458326 for 6 and 12. The claim follows from $\log x\le x-1$ and $e(12;\beta)\ge0$.

[D] [Script](check.py) and [output](check.txt). Exact fractions, upward rounding to 12 decimals, degree 6 Taylor with tail bounded from term 7 by a geometric series of ratio $x/8$. Separate looser check with tail from term 2 and ratio $x/2$, margin at least 0.0004094. From the repository root

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice .venv/bin/python -B osare-astra-16/check.py
```

### Priority

Direct precedents include OSA5, OSA9 [§3](../tail-t25/README.md#L54) (parabola for δ and conditioning for the mean), OSA10 and the [Glaeser-type estimate](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1651-07.pdf). Here conditioning enters total covariance for the curvature of e and a single endpoint anchor suffices. The [Hexagon note](https://hexagonmath.org/2612.02333v2) and [local bibliography](../note-continuum-2026/refs.bib) give context. Sussman–Alpöge lines 18756–18762 assume box control, see also bibliography lines 43207–43217.

Targeted arXiv search 22/12/2025–22/12/2026 (imperfect web filter) and Hexagon with Wilson, SU(2), mass gap, purity, variance, coupling interpolation. [Grover](https://arxiv.org/pdf/2611.07400) and [rStation](https://rstation.ai/problems/yang_mills/papers/4), including bibliographies, concern purity propagation. For [OpenAI](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) only the listing and [local review](../review-priority-purity/README.md#L11), PDF and bibliography not checked directly. No match for this window in the texts checked. Priority remains to be verified.

### What is not proved

The step uses an absolute endpoint bound. No useful estimate here from 1.76–1.80 to 3.52–3.60, iteration towards 4, coverage for Lemma 1 or continuum conclusion. The rule is not deduced solely from smallness of the starting seed.
