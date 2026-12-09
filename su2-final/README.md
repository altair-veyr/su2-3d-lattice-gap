# Seme SU(2) a L = 4 e β = 1,5 (SU(2) seed at L = 4 and β = 1.5)
*English version below: [English version](#english-version)*

**Stato certificato a intervalli, alle ipotesi BLAS dichiarate.** Il telescopio dà $\Delta\le0,0390358186$, con margine $0,0109641814$ (21,93%) sotto la soglia $0,050$. Il bilancio in double dava $0,0408042131$. [Log del certificato](certify_joint.log).

## Perdite a energia 8 e gusci superiori

Si usa la notazione di [MG2](../su2-magnetic2/README.md) e [YS](../su2-yshell/README.md). Il dump locale è identico alla copia in workstation_backup, con SHA-256 be6fba6153b9fecba157363329309ef525a944dad55ae9479f5e887704efe94b. Il bilancio riparte da YS con la correzione di [R6](../review-mb-ys/review.md).

Nel settore neutro il complemento a energia 8 contiene 32 coppie di plaquette con un link comune e 32 coppie con un solo vertice comune. Si ricalcolano le transizioni dal vuoto e dalle 16 plaquette fondamentali. Siano $A,B$ le olonomie con base comune, $\chi$ il carattere fondamentale e $P=\chi(A)\chi(B)$.

- Con un link comune, $\mathcal R$ è il carattere del rettangolo. La proiezione di $P$ sul canale banale del link comune è $\mathcal R/2$ per ortogonalità di Schur. Sotto Haar, $P$ ha norma uno perché, fissato il link comune, le due olonomie sono indipendenti e uniformi. Il complemento normalizzato nello spin 1 è $(2P-\mathcal R)/\sqrt3$.
- Con un vertice comune, $J=\chi(AB)$ è il carattere del percorso che visita entrambe le plaquette. Le due olonomie sono indipendenti sotto Haar, $J$ e $P$ hanno norma uno e $\langle P,J\rangle=1/2$ per Schur. La dimensione locale degli invarianti è due, quindi $(2J-P)/\sqrt3$ completa $P$ a una base ortonormale. L'inversione di un ciclo cambia al più il segno del complemento, per $\chi(AB)+\chi(AB^{-1})=P$.
- Per entrambe le ricombinazioni, $|2m_1-m_2|+2e_1+e_2$ maggiora il valore assoluto del numeratore se $m_j,e_j$ sono centri e raggi validi. Si divide per $\sqrt3$, si moltiplica per le radici dei pesi elettrici e si interseca con il tetto YS di colonna. Questo passaggio stringe anche i termini misti di $Y_8$.

Siano $v_i$ il limite YS+MB sul bilancio non pesato $\sum_{E\ge10}|a_{iq}|^2$ e $b_{i,e}$ i tetti dei tre gusci $e=10,12,14$. L'enumerazione per riga usa la selezione di fusione per stato. Siano $d_e=r^e$, $d_*=r^{16}$ e $b_{i,*}=d_*v_i$. Oltre a Cauchy–Schwarz per guscio si usano

$$
(Y_{\ge10})_{ii}\le d_*v_i+\sum_{e=10,12,14}(1-d_*/d_e)b_{i,e},
\qquad
|(Y_{\ge10})_{ij}|\le
\sqrt{v_j\left(\sum_{e=10,12,14}d_e b_{i,e}+d_*b_{i,*}\right)}.
$$

La prima stima segue da $D_q\le d_*+(1-d_*/d_e)D_q$ per $q\in Q_e$ e da $D_q\le d_*$ in coda. La seconda applica Cauchy–Schwarz tra $D_q a_{iq}$ e $a_{jq}$, poi usa $D_q^2\le d_eD_q$. Si intersecano queste stime con quella per $i,j$ scambiati, la somma dei tetti per guscio e il taglio CS sulle diagonali. La variante dominante usa $b_{i,e}=d_ev_i$ sui gusci 12 e 14 per le righe diverse dal vuoto e dalle 16 plaquette fondamentali.

### Filtro magnetico per la singola transizione

Per una sorgente $s_i=\prod_\ell\chi_{n_\ell}(U_\ell)$ su cicli a link disgiunti e un bersaglio normalizzato $t_q$ con spin $m_e$ sul link $e$,

$$
\|s_i t_q\|_2^2
\le\prod_\ell[1+\min(n_\ell,\min_{e\in\ell}m_e)].
$$

Per SU(2), $\chi_n^2=\sum_{k=0}^n\chi_{2k}$. Su un ciclo scegliamo il link di minimo spin $m$ del bersaglio. La compressione sul blocco di Peter–Weyl di quel link annulla $\chi_{2k}$ per $k>m$ e ha norma al più uno altrimenti, per la disuguaglianza MB. Il blocco completo del ciclo si ottiene comprimendo ulteriormente, perché il link scelto compare una sola volta nell'olonomia. Le compressioni sui cicli agiscono su fattori tensoriali disgiunti, quindi le norme si moltiplicano. La forma quadratica del prodotto compresso su $t_q$ è $\|s_i t_q\|_2^2$. Il risultato vale anche con molteplicità di intertwiner. Si usa questo tetto nel ramo Cauchy–Schwarz dell'ampiezza di fusione.

## Termini misti e compressione ortogonale

Oltre ai tetti di MG2, con $Y=XX^*$ e $C\succeq0$,

$$
\begin{aligned}
\operatorname{Tr}(XC^2X^*)&\le
\sqrt{\operatorname{Tr}C^4\,\operatorname{Tr}Y^2},\\
\operatorname{Tr}(HXCX^*)&\le
\sqrt{\operatorname{Tr}(H^2Y)\,\operatorname{Tr}(XC^2X^*)}.
\end{aligned}
$$

La prima è Cauchy–Schwarz di Hilbert–Schmidt tra $C^2$ e $X^*X$, con $\operatorname{Tr}(X^*X)^2=\operatorname{Tr}Y^2$. La seconda è Cauchy–Schwarz tra $HX$ e $XC$. Valgono anche dopo la compressione $H\mapsto H'$, $X\mapsto P'X$ di MG2. Per gli eccitati, $0\preceq H'\preceq bI$ dà $\operatorname{Tr}(H'^2Y')\le b^2\operatorname{Tr}Y$ e $\operatorname{Tr}(H'Y')\le b\operatorname{Tr}Y$. La norma di Frobenius non cresce sotto compressione.

[Il test ALT di grado quattro](moment4.log) applica MB con $b=4\beta$ e peso elettrico $D_q^4$, perché $M^4$ è il peso a $4\beta$ moltiplicato per il rapporto delle normalizzazioni. Il momento diretto limita $\operatorname{Tr}C_{22}^4$, e la sua radice quarta limita $\|C_{22}\|$. I quattro tetti diretti $0,02846$, $0,02281$, $0,02281$, $0,01163$ superano $(P_3)^{4/3}$, quindi restano attivi i tetti MB precedenti su $\operatorname{Tr}C^4$ e $\rho$.

## Rayleigh sul toro 8³

Nel quoziente di [double8.py](../su2-trc4/code/double8.py) il blocco disco–disco è omesso. Se $W$ è la parte disco del vettore ed $e_0$ il vuoto, Cauchy–Schwarz nella forma positiva di $B$ dà $W^*BW\ge |W^*Be_0|^2/(e_0^*Be_0)$. Si conoscono tutti gli elementi misti che entrano nel membro destro. Il vettore iniziale usa gli stessi coefficienti razionalizzati di MG2 con K=4.

Si prova poi ad aggiungere, con coefficiente $66/10^6$, la somma delle configurazioni formate da un domino $2\times1$ e due plaquette fondamentali esterne a bordi disgiunti. Sono ortonormali per Peter–Weyl. Le etichette determinano i bordi modulo 2, che ricostruiscono i siti fino al complementare. L'unico paio adiacente identifica il domino. L'energia 14 con sole etichette fondamentali è assente dallo spazio precedente. Per ogni nuovo stato si conserva il carattere esterno zero nel blocco misto con la parte facce e si considerano le configurazioni facce che evitano i quattro siti del nuovo stato. Il contributo magnetico è $2r_1^2(2r_1)^{2+f}(3r_2)^s$, con $f,s$ i numeri di caratteri fondamentali e di spin 1 della configurazione facce. Segue dalla formula del disco con rappresentazione esterna banale. I contributi scartati sono non negativi per fusione. In un blocco traslazionalmente invariante di $N$ stati con $f+s$ siti marcati, ogni sito compare in $N(f+s)/64$ stati. Il limite di unione lascia almeno $N[1-4(f+s)/64]$ stati ammessi. I coefficienti facce sono non negativi.

La variante extra aggiunge un domino con tre plaquette isolate, due domino disgiunti e cinque plaquette isolate, con coefficienti $5,4\cdot10^{-6}$, $9,4\cdot10^{-5}$ e $3,8\cdot10^{-6}$. I bordi modulo 2 identificano ancora i siti e l'adiacenza determina le componenti. Questo dà l'ortogonalità reciproca e rispetto agli stati precedenti. Lo stesso contributo esterno zero fattorizza anche per due domino. Nel misto si possono ammettere coincidenze fra siti marcati della parte facce e plaquette isolate della parte estesa. I momenti con due inserti soddisfano $1+3r_2\ge(2r_1)^2$ e $2r_1+4r_3\ge(2r_1)(3r_2)$ a $\beta=1,5$. I membri sinistri seguono da fusione. Le disuguaglianze seguono da $1+3r_2-4r_1^2>0$ e $3r_2<1$ ai rapporti calcolati. Nel limite di unione si vietano quindi soltanto i siti interni dei domino.

Siano $F$ la parte facce, $W$ il resto esteso, $a=F^*BF>0$ e $m\ge0$ un minorante di $\operatorname{Re}(W^*BF)$. Allora

$$
\langle F+W,B(F+W)\rangle\ge a+2m+m^2/a.
$$

Infatti $W^*BW\ge |W^*BF|^2/a$ per Cauchy–Schwarz. La norma del vettore cresce del numero di nuovi stati per il quadrato del coefficiente di ciascun gruppo.

## Cuciture rettangolari

I tetti per $d_2,d_3$ restano indiretti. L'enumeratore YS visita prima tutto lo spazio dei cicli di parità. Sul reticolo con $A$ siti, $2A$ link e una componente connessa, tale spazio ha dimensione $2A-(A-1)=A+1$, perché la matrice d'incidenza su $\mathbb F_2$ ha rango $A-1$. Lo stesso schema passerebbe quindi da $2^{17}$ cicli a $2^{33}$ e $2^{65}$ prima del filtro energetico. Si propagano invece i tetti su $Z_0,Z_1$ mediante la compressione MG2 e il nuovo minorante di $\log Z_3$. La somma pesata si confronta con il telescopio $8\log Z_0-\log Z_3$.

## Riproduzione locale

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py > su2-final/budget.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py --dominant > su2-final/budget_dominant.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py --dominant --filter > su2-final/budget_filter.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/moment4.py > su2-final/moment4.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh_base.py --beta 1.5 --K 4 > su2-final/rayleigh_base.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --beta 1.5 --K 4 > su2-final/rayleigh.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --extra --beta 1.5 --K 4 > su2-final/rayleigh_extra.log 2>&1
nice -n 5 .venv/bin/python su2-final/report.py > su2-final/report.log
~~~

Stime preventive sotto 1 GB per i gusci, circa 1,3 GB per il trasferimento ALT e sotto 0,3 GB per ciascun Rayleigh. Il trasferimento ha impiegato 101 s con picco di 1 266 108 KiB. I primi due Rayleigh hanno impiegato 75 s e 84 s, con picco sotto 0,3 GB. Il run dei gusci sulle righe dominanti ha impiegato 261 s con picco di 353 508 KiB. Nel controllo Haar delle due ricombinazioni, lo scarto massimo nei prodotti scalari di riferimento $1,1,1/2$ è stato $1,8\cdot10^{-15}$.

## Bilancio double

Tetti per voce sul toro $4^3$, sommati sui quattro settori. I termini misti nella colonna finale usano i minimi tra i limiti di norma e di Hilbert–Schmidt.

| Voce | MG2 | Questo calcolo |
|---|---:|---:|
| $\operatorname{Tr}H^4$ | 1,5440244203 | 1,5440244203 |
| $4\operatorname{Tr}(H^2Y)$ | 0,0136739656 | 0,0094580060 |
| $2\operatorname{Tr}Y^2$ | 0,0000521848 | 0,0000117557 |
| $4\operatorname{Tr}(HXCX^*)$ | 0,0017883692 | 0,0012243736 |
| $4\operatorname{Tr}(XC^2X^*)$ | 0,0006390611 | 0,0002699518 |
| $\operatorname{Tr}C^4$ | 0,0011244975 | 0,0011244975 |
| Correzione totale | 0,0172780781 | 0,0120885846 |

La correzione scende di un fattore 1,429. La singola voce dominante scende di un fattore 1,446 e vale ancora il 78,2% della correzione. Nel settore neutro il tetto direzionale passa da $2,7502\cdot10^{-3}$ a $1,9025\cdot10^{-3}$. La stima indiretta MC di circa $1,5\cdot10^{-3}$ è un confronto diagnostico ed è esterna al bilancio.

| Tetto o minorante | MG2 | Questo calcolo |
|---|---:|---:|
| Minorante di $\log Z_3$ | 3,4905894574 | 3,4967241738 |
| $d_{1,\rm hi}$ | 0,0024389904 | 0,0018647057 |
| $d_{2,\rm hi}$ | 0,0342282060 | 0,0177055223 |
| $d_{3,\rm hi}$ | 0,0684564120 | 0,0354110447 |
| Somma dei tetti $4d_1+2d_2+d_3$ | 0,1466687854 | 0,0782809123 |
| Telescopio | **0,0735738050** | **0,0408042131** |

Il telescopio scende del 18,39% sotto la soglia. Con il nuovo minorante per $Z_3$ il tetto ammissibile per la correzione è $0,0138783235$, contro $0,0120885846$ raggiunto. Il run a gusci completi senza nuovo filtro ha impiegato 900 s e 1 965 584 KiB, contro 257 s e 352 348 KiB per il bilancio filtrato sulle righe dominanti. Il tempo e il picco della scansione completa superano la stima preliminare, pur restando sotto il tetto operativo.

## Aritmetica del certificato

Il calcolo a intervalli ricostruisce i blocchi e i raggi da zero. Per le contrazioni si usa il motore di [su2-tail/rigorous](../su2-tail/rigorous/README.md) con la geometria estesa da SIDE=3 a SIDE=4. I raggi sono propagati in medio-raggio con $\gamma_n=nu/(1-nu)$, $u=2^{-53}$. La coda di spin omessa dal motore usa razionali esatti. Le ricombinazioni, le sottrazioni delle norme note, i coefficienti ALT, le somme dei gusci, le normalizzazioni e i logaritmi usano estremi interi con scala $10^{48}$ e divisione arrotondata verso l'esterno. La sottrazione delle transizioni usa il quadrato di $\max(0,\ell,-h)$ per un intervallo firmato $[\ell,h]$.

Nei prodotti e nelle riduzioni non negative fuori dal motore strand, gli estremi di ingresso sono convertiti per eccesso. Ogni blocco di operazioni viene maggiorato con il fattore $1+2\cdot10^{-11}$, l'addendo $10^{-285}$ e un ulteriore nextafter verso $+\infty$. Un prodotto scalare ha al più 285 termini; una riduzione della matrice ha al più $285^2=81\,225$ termini. Anche con i prodotti che precedono la riduzione il conteggio effettivo fra due inflazioni è sotto $10^5$, per cui $\gamma_{10^5}<1,12\cdot10^{-11}$. Si assume binary64 round-to-nearest, radice quadrata correttamente arrotondata, BLAS a prodotti scalari ordinari con o senza FMA, senza Strassen, e assenza di overflow. I controlli sulle maggioranti positive richiedono entrate finite. L'addendo copre gli underflow a queste scale. Per la coda cubica si riusano gli estremi superiori già certificati nel [log MB](../su2-magnetic/interval.log) con le sue ipotesi sul trasferimento elettrico.

La positività della troncatura magnetica segue dall'errore relativo $\eta<1$ per plaquette. Il tetto MB su $M^2$ per il moltiplicatore troncato include il fattore $(1+\eta)^{32}$, quello su $M^3$ include $(1+\eta)^{48}$. Il quarto momento piccolo è diviso per $(1-\eta)^{64}$. Il Rayleigh grande divide il quoziente per $(1+\eta)^{64}$ prima di elevarlo all'ottava. Il telescopio combina l'estremo superiore piccolo e l'estremo inferiore grande per sottrazione razionale, con stampa per eccesso.

~~~bash
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --extra --beta 1.5 --K 4 --interval > su2-final/rayleigh_interval.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/certify_small.py > su2-final/certify_small.log 2>&1
nice -n 5 .venv/bin/python su2-final/certify_joint.py > su2-final/certify_joint.log
~~~

Nella coda, il certificato usa nuovamente il filtro magnetico MB stato per stato anche per il blocco $Q_8\to Q_{\ge10}$. Se $D=C_{22}$, $A=C_{11}$, $Z=C_{12}$, $\ell\ge\|D\|$, $h\ge |A|$ e $t_i^2\ge\sum_j|Z_{ij}|^2$, allora $|(ZZ^*)_{ij}|\le t_it_j$ per Cauchy–Schwarz. Dall'identità a blocchi e da $D^k\preceq\ell^k I$ per $k=1,2$,

$$
\operatorname{Tr}C^4\le
\|h^2\|_F^2+4t^\top h^2t+2(t^\top t)^2
+4\ell\,t^\top ht+4\ell^2 t^\top t+\ell P_3 .
$$

Infatti $\operatorname{Tr}D^4\le\ell\operatorname{Tr}D^3\le\ell P_3$, con $\ell=P_3^{1/3}$ arrotondato per eccesso. Il tetto su $\|C\|$ è la radice quarta del membro destro. Si ricostruiscono le righe $t$ mediante $t_i^2\le r^{10}D_i\langle i|M^2|i\rangle$. Questa stima estende la somma in norma a tutto lo spazio sul lato bersaglio. Dove lo stato è un prodotto esplicito di cicli, si prende anche il minimo con la contrazione diretta a $2\beta$. Cento elementi strand del toro $4\times4$ sono stati confrontati con le formule chiuse a intervalli. In tutti i casi le inclusioni si intersecano.

## Esito a intervalli

| Voce | Tetto certificato per eccesso |
|---|---:|
| $\operatorname{Tr}H^4$ | 1,544024420400 |
| $4\operatorname{Tr}(H^2Y)$ | 0,009467271703 |
| $2\operatorname{Tr}Y^2$ | 0,000011631551 |
| $4\operatorname{Tr}(HXCX^*)$ | 0,001102704596 |
| $4\operatorname{Tr}(XC^2X^*)$ | 0,000225803366 |
| $\operatorname{Tr}C^4$ | 0,000937233568 |
| Correzione totale | 0,011744644782 |

Nel [log piccolo](certify_small.log) il tetto non normalizzato è $1,555769065181082749$ e $\log Z_0\le0,441969999048109439$. Il [log grande](rayleigh_interval.log) dà $\log Z_3\ge3,49672417384940$. La sottrazione razionale nel [log congiunto](certify_joint.log) dà **$\Delta\le0,0390358186$** (stampa per eccesso a dieci decimali). Lo scarto di $0,0017684$ rispetto al tetto double deriva soprattutto dal filtro MB su $Q_8\to Q_{\ge10}$ nella ricostruzione di $C$. La voce dominante resta $4\operatorname{Tr}(H^2Y)$, circa l'81% della correzione certificata. Il margine richiesto del 10% è verificato.

Il certificato della traccia piccola ha elaborato 1 200 chiavi strand in 232 s complessivi, con massimo RSS riportato da time di 423 936 KiB. Il Rayleigh a intervalli ha impiegato 71 s con 218 132 KiB. Il certificato riguarda il telescopio. I tre limiti per cucitura della tabella double restano stime separate.

---

## English version

# SU(2) seed at L = 4 and β = 1.5

**Certified status by intervals, under the declared BLAS hypotheses.** The telescope gives $\Delta\le0.0390358186$, with margin $0.0109641814$ (21.93%) below the threshold $0.050$. The double budget gave $0.0408042131$. [Certificate log](certify_joint.log).

## Energy-8 losses and higher shells

Use the notation of [MG2](../su2-magnetic2/README.md) and [YS](../su2-yshell/README.md). The local dump is identical to the copy in workstation_backup, with SHA-256 be6fba6153b9fecba157363329309ef525a944dad55ae9479f5e887704efe94b. The budget restarts from YS with the correction of [R6](../review-mb-ys/review.md).

In the neutral sector the complement at energy 8 contains 32 pairs of plaquettes with one common link and 32 pairs with only one common vertex. The transitions from the vacuum and from the 16 fundamental plaquettes are recomputed. Let $A,B$ be the holonomies with common base, $\chi$ the fundamental character and $P=\chi(A)\chi(B)$.

- With one common link, $\mathcal R$ is the character of the rectangle. The projection of $P$ onto the trivial channel of the common link is $\mathcal R/2$ by Schur orthogonality. Under Haar, $P$ has norm one because, with the common link fixed, the two holonomies are independent and uniform. The normalised complement in spin 1 is $(2P-\mathcal R)/\sqrt3$.
- With one common vertex, $J=\chi(AB)$ is the character of the path visiting both plaquettes. The two holonomies are independent under Haar, $J$ and $P$ have norm one and $\langle P,J\rangle=1/2$ by Schur. The local dimension of the invariants is two, so $(2J-P)/\sqrt3$ completes $P$ to an orthonormal basis. Reversing a cycle changes at most the sign of the complement, since $\chi(AB)+\chi(AB^{-1})=P$.
- For both recombinations, $|2m_1-m_2|+2e_1+e_2$ bounds the absolute value of the numerator if $m_j,e_j$ are valid centres and radii. One divides by $\sqrt3$, multiplies by the roots of the electric weights and intersects with the YS column ceiling. This step also tightens the mixed terms of $Y_8$.

Let $v_i$ be the YS+MB bound on the unweighted budget $\sum_{E\ge10}|a_{iq}|^2$ and $b_{i,e}$ the ceilings of the three shells $e=10,12,14$. The row enumeration uses the fusion selection by state. Let $d_e=r^e$, $d_*=r^{16}$ and $b_{i,*}=d_*v_i$. Besides Cauchy–Schwarz per shell one uses

$$
(Y_{\ge10})_{ii}\le d_*v_i+\sum_{e=10,12,14}(1-d_*/d_e)b_{i,e},
\qquad
|(Y_{\ge10})_{ij}|\le
\sqrt{v_j\left(\sum_{e=10,12,14}d_e b_{i,e}+d_*b_{i,*}\right)}.
$$

The first estimate follows from $D_q\le d_*+(1-d_*/d_e)D_q$ for $q\in Q_e$ and from $D_q\le d_*$ in the tail. The second applies Cauchy–Schwarz between $D_q a_{iq}$ and $a_{jq}$, then uses $D_q^2\le d_eD_q$. One intersects these estimates with the one for $i,j$ interchanged, the sum of the per-shell ceilings and the CS cut on the diagonals. The dominant variant uses $b_{i,e}=d_ev_i$ on shells 12 and 14 for rows other than the vacuum and the 16 fundamental plaquettes.

### Magnetic filter for the single transition

For a source $s_i=\prod_\ell\chi_{n_\ell}(U_\ell)$ on cycles with disjoint links and a normalised target $t_q$ with spin $m_e$ on link $e$,

$$
\|s_i t_q\|_2^2
\le\prod_\ell[1+\min(n_\ell,\min_{e\in\ell}m_e)].
$$

For SU(2), $\chi_n^2=\sum_{k=0}^n\chi_{2k}$. On a cycle we choose the link of minimal spin $m$ of the target. The compression onto the Peter–Weyl block of that link annihilates $\chi_{2k}$ for $k>m$ and has norm at most one otherwise, by the MB inequality. The complete block of the cycle is obtained by compressing further, because the chosen link appears only once in the holonomy. The compressions on the cycles act on disjoint tensor factors, so the norms multiply. The quadratic form of the compressed product on $t_q$ is $\|s_i t_q\|_2^2$. The result also holds with intertwiner multiplicities. This ceiling is used in the Cauchy–Schwarz branch of the fusion amplitude.

## Mixed terms and orthogonal compression

Besides the MG2 ceilings, with $Y=XX^*$ and $C\succeq0$,

$$
\begin{aligned}
\operatorname{Tr}(XC^2X^*)&\le
\sqrt{\operatorname{Tr}C^4\,\operatorname{Tr}Y^2},\\
\operatorname{Tr}(HXCX^*)&\le
\sqrt{\operatorname{Tr}(H^2Y)\,\operatorname{Tr}(XC^2X^*)}.
\end{aligned}
$$

The first is Hilbert–Schmidt Cauchy–Schwarz between $C^2$ and $X^*X$, with $\operatorname{Tr}(X^*X)^2=\operatorname{Tr}Y^2$. The second is Cauchy–Schwarz between $HX$ and $XC$. They also hold after the compression $H\mapsto H'$, $X\mapsto P'X$ of MG2. For the excited states, $0\preceq H'\preceq bI$ gives $\operatorname{Tr}(H'^2Y')\le b^2\operatorname{Tr}Y$ and $\operatorname{Tr}(H'Y')\le b\operatorname{Tr}Y$. The Frobenius norm does not grow under compression.

[The ALT test of degree four](moment4.log) applies MB with $b=4\beta$ and electric weight $D_q^4$, because $M^4$ is the weight at $4\beta$ multiplied by the ratio of the normalisations. The direct moment bounds $\operatorname{Tr}C_{22}^4$, and its fourth root bounds $\|C_{22}\|$. The four direct ceilings $0.02846$, $0.02281$, $0.02281$, $0.01163$ exceed $(P_3)^{4/3}$, so the previous MB ceilings on $\operatorname{Tr}C^4$ and $\rho$ remain active.

## Rayleigh on the 8³ torus

In the quotient of [double8.py](../su2-trc4/code/double8.py) the disk–disk block is omitted. If $W$ is the disk part of the vector and $e_0$ the vacuum, Cauchy–Schwarz in the positive form of $B$ gives $W^*BW\ge |W^*Be_0|^2/(e_0^*Be_0)$. All the mixed elements entering the right-hand side are known. The initial vector uses the same rationalised coefficients of MG2 with K=4.

One then tries to add, with coefficient $66/10^6$, the sum of the configurations formed by a $2\times1$ domino and two fundamental plaquettes external to disjoint boundaries. They are orthonormal by Peter–Weyl. The labels determine the boundaries mod 2, which reconstruct the sites up to the complement. The only adjacent pair identifies the domino. The energy 14 with only fundamental labels is absent from the previous space. For each new state one keeps the external character zero in the mixed block with the face part and considers the face configurations that avoid the four sites of the new state. The magnetic contribution is $2r_1^2(2r_1)^{2+f}(3r_2)^s$, with $f,s$ the numbers of fundamental characters and of spin 1 of the face configuration. It follows from the disk formula with trivial external representation. The discarded contributions are non-negative by fusion. In a translationally invariant block of $N$ states with $f+s$ marked sites, every site appears in $N(f+s)/64$ states. The union bound leaves at least $N[1-4(f+s)/64]$ admissible states. The face coefficients are non-negative.

The extra variant adds a domino with three isolated plaquettes, two disjoint dominoes and five isolated plaquettes, with coefficients $5.4\cdot10^{-6}$, $9.4\cdot10^{-5}$ and $3.8\cdot10^{-6}$. The boundaries mod 2 still identify the sites and the adjacency determines the components. This gives mutual orthogonality and orthogonality with respect to the previous states. The same zero external contribution factorises also for two dominoes. In the mixed block one may allow coincidences between marked sites of the face part and isolated plaquettes of the extended part. The moments with two insertions satisfy $1+3r_2\ge(2r_1)^2$ and $2r_1+4r_3\ge(2r_1)(3r_2)$ at $\beta=1.5$. The left-hand sides follow from fusion. The inequalities follow from $1+3r_2-4r_1^2>0$ and $3r_2<1$ at the computed ratios. In the union bound, therefore, only the internal sites of the dominoes are forbidden.

Let $F$ be the face part, $W$ the extended rest, $a=F^*BF>0$ and $m\ge0$ a lower bound on $\operatorname{Re}(W^*BF)$. Then

$$
\langle F+W,B(F+W)\rangle\ge a+2m+m^2/a.
$$

Indeed $W^*BW\ge |W^*BF|^2/a$ by Cauchy–Schwarz. The norm of the vector grows by the number of new states times the square of the coefficient of each group.

## Rectangular seams

The ceilings for $d_2,d_3$ remain indirect. The YS enumerator first visits the whole space of parity cycles. On the lattice with $A$ sites, $2A$ links and one connected component, that space has dimension $2A-(A-1)=A+1$, because the incidence matrix over $\mathbb F_2$ has rank $A-1$. The same scheme would therefore go from $2^{17}$ cycles to $2^{33}$ and $2^{65}$ before the energy filter. Instead one propagates the ceilings on $Z_0,Z_1$ through the MG2 compression and the new lower bound on $\log Z_3$. The weighted sum is compared with the telescope $8\log Z_0-\log Z_3$.

## Local reproduction

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py > su2-final/budget.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py --dominant > su2-final/budget_dominant.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/budget.py --dominant --filter > su2-final/budget_filter.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/moment4.py > su2-final/moment4.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh_base.py --beta 1.5 --K 4 > su2-final/rayleigh_base.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --beta 1.5 --K 4 > su2-final/rayleigh.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --extra --beta 1.5 --K 4 > su2-final/rayleigh_extra.log 2>&1
nice -n 5 .venv/bin/python su2-final/report.py > su2-final/report.log
~~~

Preventive estimates below 1 GB for the shells, about 1.3 GB for the ALT transfer and below 0.3 GB for each Rayleigh. The transfer took 101 s with a peak of 1,266,108 KiB. The first two Rayleigh runs took 75 s and 84 s, with peak below 0.3 GB. The shell run on the dominant rows took 261 s with a peak of 353,508 KiB. In the Haar check of the two recombinations, the maximum deviation in the reference scalar products $1,1,1/2$ was $1.8\cdot10^{-15}$.

## Double budget

Ceilings per item on the $4^3$ torus, summed over the four sectors. The mixed terms in the final column use the minima between the norm and Hilbert–Schmidt bounds.

| Item | MG2 | This computation |
|---|---:|---:|
| $\operatorname{Tr}H^4$ | 1.5440244203 | 1.5440244203 |
| $4\operatorname{Tr}(H^2Y)$ | 0.0136739656 | 0.0094580060 |
| $2\operatorname{Tr}Y^2$ | 0.0000521848 | 0.0000117557 |
| $4\operatorname{Tr}(HXCX^*)$ | 0.0017883692 | 0.0012243736 |
| $4\operatorname{Tr}(XC^2X^*)$ | 0.0006390611 | 0.0002699518 |
| $\operatorname{Tr}C^4$ | 0.0011244975 | 0.0011244975 |
| Total correction | 0.0172780781 | 0.0120885846 |

The correction drops by a factor 1.429. The single dominant item drops by a factor 1.446 and is still 78.2% of the correction. In the neutral sector the directional ceiling goes from $2.7502\cdot10^{-3}$ to $1.9025\cdot10^{-3}$. The indirect MC estimate of about $1.5\cdot10^{-3}$ is a diagnostic comparison and is external to the budget.

| Ceiling or lower bound | MG2 | This computation |
|---|---:|---:|
| Lower bound on $\log Z_3$ | 3.4905894574 | 3.4967241738 |
| $d_{1,\rm hi}$ | 0.0024389904 | 0.0018647057 |
| $d_{2,\rm hi}$ | 0.0342282060 | 0.0177055223 |
| $d_{3,\rm hi}$ | 0.0684564120 | 0.0354110447 |
| Sum of the ceilings $4d_1+2d_2+d_3$ | 0.1466687854 | 0.0782809123 |
| Telescope | **0.0735738050** | **0.0408042131** |

The telescope drops 18.39% below the threshold. With the new lower bound for $Z_3$ the admissible ceiling for the correction is $0.0138783235$, against $0.0120885846$ achieved. The full-shell run without the new filter took 900 s and 1,965,584 KiB, against 257 s and 352,348 KiB for the budget filtered on the dominant rows. The time and peak of the complete scan exceed the preliminary estimate, while remaining below the operational ceiling.

## Certificate arithmetic

The interval computation reconstructs the blocks and the radii from scratch. For the contractions one uses the engine of [su2-tail/rigorous](../su2-tail/rigorous/README.md) with the geometry extended from SIDE=3 to SIDE=4. The radii are propagated in mid-radius with $\gamma_n=nu/(1-nu)$, $u=2^{-53}$. The spin tail omitted by the engine uses exact rationals. The recombinations, the subtractions of the known norms, the ALT coefficients, the shell sums, the normalisations and the logarithms use integer endpoints with scale $10^{48}$ and outward-rounded division. The subtraction of the transitions uses the square of $\max(0,\ell,-h)$ for a signed interval $[\ell,h]$.

In the products and in the non-negative reductions outside the strand engine, the input endpoints are converted upwards. Every block of operations is bounded with the factor $1+2\cdot10^{-11}$, the addend $10^{-285}$ and a further nextafter towards $+\infty$. A scalar product has at most 285 terms; a matrix reduction has at most $285^2=81\,225$ terms. Even with the products preceding the reduction the effective count between two inflations is below $10^5$, so that $\gamma_{10^5}<1.12\cdot10^{-11}$. One assumes binary64 round-to-nearest, correctly rounded square root, BLAS with ordinary scalar products with or without FMA, without Strassen, and absence of overflow. The checks on the positive majorants require finite inputs. The addend covers underflow at these scales. For the cubic tail one reuses the upper endpoints already certified in the [MB log](../su2-magnetic/interval.log) with its hypotheses on the electric transfer.

The positivity of the magnetic truncation follows from the relative error $\eta<1$ per plaquette. The MB ceiling on $M^2$ for the truncated multiplier includes the factor $(1+\eta)^{32}$, the one on $M^3$ includes $(1+\eta)^{48}$. The small fourth moment is divided by $(1-\eta)^{64}$. The large Rayleigh divides the quotient by $(1+\eta)^{64}$ before raising it to the eighth power. The telescope combines the small upper endpoint and the large lower endpoint by rational subtraction, with upward printing.

~~~bash
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/rayleigh.py --extra --beta 1.5 --K 4 --interval > su2-final/rayleigh_interval.log 2>&1
nice -n 5 /usr/bin/time -v .venv/bin/python su2-final/certify_small.py > su2-final/certify_small.log 2>&1
nice -n 5 .venv/bin/python su2-final/certify_joint.py > su2-final/certify_joint.log
~~~

In the tail, the certificate uses again the MB magnetic filter state by state also for the block $Q_8\to Q_{\ge10}$. If $D=C_{22}$, $A=C_{11}$, $Z=C_{12}$, $\ell\ge\|D\|$, $h\ge |A|$ and $t_i^2\ge\sum_j|Z_{ij}|^2$, then $|(ZZ^*)_{ij}|\le t_it_j$ by Cauchy–Schwarz. From the block identity and from $D^k\preceq\ell^k I$ for $k=1,2$,

$$
\operatorname{Tr}C^4\le
\|h^2\|_F^2+4t^\top h^2t+2(t^\top t)^2
+4\ell\,t^\top ht+4\ell^2 t^\top t+\ell P_3 .
$$

Indeed $\operatorname{Tr}D^4\le\ell\operatorname{Tr}D^3\le\ell P_3$, with $\ell=P_3^{1/3}$ rounded upwards. The ceiling on $\|C\|$ is the fourth root of the right-hand side. The rows $t$ are reconstructed via $t_i^2\le r^{10}D_i\langle i|M^2|i\rangle$. This estimate extends the norm sum to the whole space on the target side. Where the state is an explicit product of cycles, one also takes the minimum with the direct contraction at $2\beta$. One hundred strand elements of the $4\times4$ torus were compared with the closed interval formulas. In all cases the inclusions intersect.

## Interval outcome

| Item | Certified upper bound |
|---|---:|
| $\operatorname{Tr}H^4$ | 1.544024420400 |
| $4\operatorname{Tr}(H^2Y)$ | 0.009467271703 |
| $2\operatorname{Tr}Y^2$ | 0.000011631551 |
| $4\operatorname{Tr}(HXCX^*)$ | 0.001102704596 |
| $4\operatorname{Tr}(XC^2X^*)$ | 0.000225803366 |
| $\operatorname{Tr}C^4$ | 0.000937233568 |
| Total correction | 0.011744644782 |

In the [small log](certify_small.log) the unnormalised ceiling is $1.555769065181082749$ and $\log Z_0\le0.441969999048109439$. The [large log](rayleigh_interval.log) gives $\log Z_3\ge3.49672417384940$. The rational subtraction in the [joint log](certify_joint.log) gives **$\Delta\le0.0390358186$** (upward print to ten decimals). The difference of $0.0017684$ from the double ceiling comes mostly from the MB filter on $Q_8\to Q_{\ge10}$ in the reconstruction of $C$. The dominant item remains $4\operatorname{Tr}(H^2Y)$, about 81% of the certified correction. The required 10% margin is verified.

The certificate of the small trace processed 1,200 strand keys in 232 s in total, with maximum RSS reported by time of 423,936 KiB. The interval Rayleigh took 71 s with 218,132 KiB. The certificate concerns the telescope. The three seam bounds of the double table remain separate estimates.
