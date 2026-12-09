# Momento magnetico cubico SU(2), toro 4×4, β = 1,5 (Cubic magnetic moment for SU(2), 4×4 torus, β = 1.5)
*English version below: [English version](#english-version)*

Siano \(d_j=j+1\) per lo spin raddoppiato \(j\), \(r_j(b)=I_{j+1}(b)/I_1(b)\), \(w_b=e^{b\cos\theta}/c_0(b)\), \(b=3\beta\) e \(K=(c_0(b)/c_0(\beta)^3)^{16}\). Con il peso di Wilson completo \(M^3=K\prod_p w_b(U_p)\) e \(Z=\int M^3=K\sum_j r_j(b)^{16}\). Si calcola direttamente il peso completo, eliminando la conversione tramite \(\eta\) per il momento cubico.

## Maggiorante per stato

Per uno stato normalizzato \(s\) con etichette elettriche \(n_e\), si taglia il toro lungo il supporto \(G=\{e:n_e>0\}\). Si sceglie un albero del grafo duale delle regioni con radice \(R_0\). La regione \(R\) ha \(m_R\) plaquette e, se non è radice, un link \(e_R\) verso il padre. Definisco
\[
 F_m=\sum_{j\ge0}d_j^2r_j(b)^m,\qquad L_{m,n}=\sum_{k=0}^n d_{2k}r_{2k}(b)^m.
\]
\[
 \boxed{\displaystyle \langle s|M^3|s\rangle\le K F_{m_{R_0}}\prod_{R\ne R_0}L_{m_R,n_{e_R}}.}
\]
Il codice radica nella regione più grande e preferisce link con etichetta piccola durante la crescita dell'albero. Oltre le etichette implementate per \(L\) si può usare \(F\).

**Gluing.** Lo stato è indipendente dai link fuori da \(G\). Integrandoli, ogni regione orientabile di genere \(g\) e \(h\) bordi ha peso
\[
 W_R=\sum_{j\ge0}d_j^{2-2g-h}r_j(b)^{m_R}\prod_{\gamma\subset\partial R}\chi_j(U_\gamma).
\]
L'espansione di \(w_b\) ha coefficienti \(d_j r_j(b)\). Per ortogonalità di Schur si accoppiano le due etichette sul link e compare \(1/d_j\) per link interno. La contrazione lascia un \(d_j\) per vertice interno e un carattere per ciclo di bordo. Il conteggio delle dimensioni dà l'Euler \(2-2g-h\). La serie converge assolutamente e \(W_R\ge0\) perché è l'integrale di pesi di Wilson positivi. Applicare \(|\chi_j|\le d_j\) a ogni bordo produce \(W_R\le F_{m_R}\). Il vecchio prodotto dei massimi realizza simultaneamente i massimi dei caratteri anche sulle regioni piccole, dove \(r_j^{m_R}\) attenua poco i contributi non banali.
Per una regione di una plaquette si passa da \(F_1=13{,}1611\) a \(L_{1,1}=2{,}1560\) con un link fondamentale, e per due plaquette da \(4{,}8971\) a \(1{,}4455\). Nel dump \(\eta(\beta)\simeq4{,}86\cdot10^{-33}\). Il guadagno viene dal filtraggio dei caratteri.

**Compressione su un link.** Sia \(\Pi_n\) il proiettore di Peter–Weyl sul blocco \(V_n\otimes V_n^*\). Per \(A\in SU(2)\), la compressione del moltiplicatore \(\chi_j(UA)\) con \(\Pi_n\) è nulla per \(j\) dispari o \(j>2n\); negli altri casi ha norma al più uno. Basta \(A=1\) poiché la traslazione preserva il blocco. Dal prodotto di matrici di rappresentazione, l'operatore compresso è \(\sum_a A_a\otimes\overline{A_a}\) a meno della scelta di identificazione con le matrici. Le \(A_a:V_n\to V_n\) sono le sezioni del coisometrico di Clebsch–Gordan \(V_n\otimes V_j\to V_n\) nella base di \(V_j\). Vale \(\sum_a A_a A_a^*=I\). L'altra somma \(\sum_a A_a^*A_a\) commuta con la rappresentazione irriducibile e ha traccia \(d_n\), quindi è \(I\). Fattorizzando la somma tensoriale come prodotto di una riga per una colonna si ottiene norma al più uno. Gli zeri seguono dall'assenza del canale \(V_n\) nella fusione. L'inversione di \(U\) si riconduce allo stesso caso per ciclicità e \(\chi_j(U^{-1})=\chi_j(U)\).

**Albero.** Si maggiora il peso della radice con \(F_{m_{R_0}}\), poi si visitano i padri prima dei figli. Al passo \(R\), \(U_{e_R}\) compare solo nel peso residuo di \(R\), una volta in un suo carattere di bordo. Fissate le altre variabili, si usa la norma compressa su quel carattere e \(d_j\) sugli altri bordi, lasciando \(d_j^{1-2g}\le d_j\). Ne segue \(\int |s|^2 W_R\,dU_{e_R}\le L_{m_R,n_{e_R}}\int |s|^2\,dU_{e_R}\). I pesi residui sono positivi e indipendenti da \(U_{e_R}\). Le integrazioni già effettuate lasciano una media di quadrati di funzioni ancora nello stesso blocco di spin sulle variabili superstiti. Iterando si conclude con \(\int |s|^2=1\).

**Limite uniforme.** Quattro loop fondamentali sui bordi delle plaquette con origini \((0,0),(2,0),(0,2),(2,2)\) formano uno stato normalizzato a \(E=16\). Lo spin esterno zero dà \(K(1+3r_2(b))^4\) perché \(\chi_1^2=\chi_0+\chi_2\). Gli altri termini hanno integrali non negativi, per fusione e ortogonalità separatamente su ogni loop disgiunto. Quindi \(\langle s|M^3|s\rangle/Z\ge21{,}54\). L'obiettivo 2–5 può essere raggiunto sulla media pesata ALT.

## Somma ALT e coda elettrica

Le etichette fino a \(E=14\) si enumerano con i cicli di parità e gli incrementi pari, controllando a ogni vertice la molteplicità del singoletto. Il peso è \(\dim(\mathrm{Inv})\prod_e r_{n_e}(\beta)^3\). Si usa \(Q_2=\{E\ge10\}\), con la copertura dei gusci bassi stabilita dalla geometria di su2-tail/L4. La bipartizione del toro impone \(E\) pari. ALT su \(Q_2D\) e \(M\) dà \(\operatorname{Tr}(C_{22}^3)\le \operatorname{Tr}(Q_2D^3 M^3)\).

Per \(E\ge16\) si usa \(|s(U)|^2\le\prod_e d_{n_e}\) nella base di spin network con intertwiners normalizzati. Si assorbono le matrici unitarie dei link nei tensori agli estremi, preservando la norma di Frobenius. Hölder per il grafo (ogni indice di contrazione compare in due tensori) limita la contrazione col prodotto delle norme, pari a uno. I fattori \(\sqrt{d_{n_e}}\) vengono dalla normalizzazione di Peter–Weyl. Quindi la coda è maggiorata da \(Z\) per la somma elettrica con un \(d_{n_e}\) in più su ogni link.

Per \(n_e<9\) si usa il trasferimento di riga positivo del codice \(L=4\) con pesi \(d_n r_n(\beta)^3 2^n\). Il kernel contrae gli spin orizzontali con le molteplicità del singoletto e \(\operatorname{Tr}R^4\) chiude i quattro livelli verticali. Si sottrae il prefisso fino a 14 e si divide per \(2^{16}\). Per almeno un link \(n_e\ge9\) si sommano 32 maggioranti, una per link, rilassando la dimensione con Gauss a \(\prod_e d_{n_e}^2\). Il termine è \(32G(\sum_{n<9} d_n^3 r_n^3+G)^{31}\) con \(G\ge\sum_{n\ge9}d_n^3r_n^3\). Si assegna la coda condivisa per intero a ciascun settore.

## Aritmetica e riproduzione

La modalità --interval usa gli intervalli interi a 48 cifre di certify.py per Bessel, prodotti, somme e code. Si usa \(r_j(b)\le(b/2)^j/(j+1)!\), confrontando termine a termine le serie di Bessel, poi una maggiorante geometrica razionale dal primo termine escluso.

Il trasferimento positivo usa binary64 con input maggiorati (nextafter), kernel senza fast-math e margine relativo \(2\cdot10^{-11}\) su \(\operatorname{Tr}R^4\). La catena include i prodotti locali e la loro traccia, due rami del quadrato di matrice (prodotti scalari di lunghezza \(9^4\)), e due riduzioni di lunghezza \(9^4\). Contando anche i rami moltiplicati il numero efficace di arrotondamenti è inferiore a \(10^5\); \(\gamma_{10^5}<1{,}12\cdot10^{-11}\) per \(u=2^{-53}\). L'addendo \(10^{-40}\) copre gli underflow: meno di \(10^{13}\) operazioni, con errore assoluto da underflow inferiore a \(10^{-300}\) per operazione e amplificazione inferiore a \(10^{30}\) (pesi < 2, entrate di \(R\) < 10 e di \(R^2\) < \(10^6\)). Si assume BLAS con prodotti scalari ordinari, con o senza FMA, in round-to-nearest. Il limite è l'estremo superiore decimale; l'estremo inferiore racchiude la valutazione della maggiorante. Il denominatore riusa il dump e i momenti ereditati di su2-trc4, in double.

Sulla workstation da ~/gap_haldene/su2-magnetic:

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
    nice -n 10 g++ -O3 -fno-fast-math -ffp-contract=off -fopenmp -shared -fPIC electric4.cpp -o electric4.so
    nice -n 10 ../.venv/bin/python magnetic.py > double.log
    nice -n 10 ../.venv/bin/python magnetic.py --interval > interval.log
    nice -n 10 ../.venv/bin/python denominator.py interval.log > denominator.log

## Risultati

Il \(P_3\) certificato include un tetto di \(6{,}296071\cdot10^{-5}\) per \(E\ge16\) in ciascun settore. Le dodici dimensioni per i gusci \(E=10,12,14\) coincidono con electric_ref.json di su2-q2mc. La colonna MC riporta la stima raw di \(T_{\rm ALT}\) con errore statistico a \(1\sigma\).

| Settore | Vecchio \(P_3\) | Nuovo \(P_3\), double | Nuovo \(P_3\), limite certificato | MC \(T_{\rm ALT}\) | Vecchio/nuovo |
|---|---:|---:|---:|---:|---:|
| 0 (vuoto) | 0,0301752710 | 0,0017804658 | ≤ 0,0017804842515589 | (1,46 ± 0,22)·10⁻³ | 16,95 |
| 1 | 0,0145613344 | 0,0016121857 | ≤ 0,0016122041174635 | (1,40 ± 0,22)·10⁻³ | 9,03 |
| 2 | 0,0145613344 | 0,0016121857 | ≤ 0,0016122041174635 | (1,34 ± 0,22)·10⁻³ | 9,03 |
| 3 | 0,0011018735 | 0,0009487022 | ≤ 0,0009487206939854 | (0,98 ± 0,22)·10⁻³ | 1,16 |

Rispetto a \(Z\sum_{E\ge10,s}D_s^3\) in ciascun settore, i nuovi limiti corrispondono a fattori al più 2,168 / 1,899 / 1,899 / 1,086. Per questi rapporti si minorano \(Z\) con la somma finita e il peso elettrico con i soli gusci fino a 14. Il limite nel settore 3 è sotto il valore centrale MC di \(0{,}14\sigma\).

Con \(H,Y,h,rt\) e finite del dump invariati, si aggiorna \(P_3\) nella stima diretta di \(\operatorname{Tr}C^4\), nella stima via \(\operatorname{Tr}C^3\) e nella norma \(\rho\). La somma dei limiti su \(\operatorname{Tr}C^4\) scende da 0,0185065 a 0,00112450 e **\(\varepsilon_{\rm hi}\) da 0,05272579 a 0,03254955**. La disuguaglianza magnetica e i nuovi \(P_3\) sono certificati con le ipotesi numeriche sopra. Il valore di \(\varepsilon_{\rm hi}\) è un ricalcolo double che usa i maggioranti ereditati. I log double.log, interval.log e denominator.log riportano i dati per settore.

---

## English version

# Cubic magnetic moment SU(2), 4×4 torus, β = 1.5

Let \(d_j=j+1\) for the doubled spin \(j\), \(r_j(b)=I_{j+1}(b)/I_1(b)\), \(w_b=e^{b\cos\theta}/c_0(b)\), \(b=3\beta\) and \(K=(c_0(b)/c_0(\beta)^3)^{16}\). With the full Wilson weight \(M^3=K\prod_p w_b(U_p)\) and \(Z=\int M^3=K\sum_j r_j(b)^{16}\). One computes the full weight directly, eliminating the conversion through \(\eta\) for the cubic moment.

## Upper bound per state

For a normalised state \(s\) with electric labels \(n_e\), one cuts the torus along the support \(G=\{e:n_e>0\}\). One chooses a spanning tree of the dual graph of the regions with root \(R_0\). The region \(R\) has \(m_R\) plaquettes and, if it is not the root, a link \(e_R\) towards the parent. I define
\[
 F_m=\sum_{j\ge0}d_j^2r_j(b)^m,\qquad L_{m,n}=\sum_{k=0}^n d_{2k}r_{2k}(b)^m.
\]
\[
 \boxed{\displaystyle \langle s|M^3|s\rangle\le K F_{m_{R_0}}\prod_{R\ne R_0}L_{m_R,n_{e_R}}.}
\]
The code roots at the largest region and prefers links with small label while growing the tree. Beyond the labels implemented for \(L\) one can use \(F\).

**Gluing.** The state is independent of the links outside \(G\). Integrating them out, every orientable region of genus \(g\) with \(h\) boundaries has weight
\[
 W_R=\sum_{j\ge0}d_j^{2-2g-h}r_j(b)^{m_R}\prod_{\gamma\subset\partial R}\chi_j(U_\gamma).
\]
The expansion of \(w_b\) has coefficients \(d_j r_j(b)\). By Schur orthogonality the two labels on the link are coupled and \(1/d_j\) appears per internal link. The contraction leaves one \(d_j\) per internal vertex and one character per boundary cycle. Counting dimensions gives the Euler characteristic \(2-2g-h\). The series converges absolutely and \(W_R\ge0\) because it is the integral of positive Wilson weights. Applying \(|\chi_j|\le d_j\) to each boundary yields \(W_R\le F_{m_R}\). The old product of maxima realises the character maxima simultaneously also on the small regions, where \(r_j^{m_R}\) attenuates the nontrivial contributions little.
For a one-plaquette region one goes from \(F_1=13.1611\) to \(L_{1,1}=2.1560\) with one fundamental link, and for two plaquettes from \(4.8971\) to \(1.4455\). In the dump \(\eta(\beta)\simeq4.86\cdot10^{-33}\). The gain comes from the filtering of the characters.

**Compression on one link.** Let \(\Pi_n\) be the Peter–Weyl projector onto the block \(V_n\otimes V_n^*\). For \(A\in SU(2)\), the compression of the multiplier \(\chi_j(UA)\) with \(\Pi_n\) vanishes for \(j\) odd or \(j>2n\); in the other cases it has norm at most one. \(A=1\) suffices since translation preserves the block. From the product of representation matrices, the compressed operator is \(\sum_a A_a\otimes\overline{A_a}\) up to the choice of identification with the matrices. The \(A_a:V_n\to V_n\) are the sections of the Clebsch–Gordan coisometry \(V_n\otimes V_j\to V_n\) in the basis of \(V_j\). One has \(\sum_a A_a A_a^*=I\). The other sum \(\sum_a A_a^*A_a\) commutes with the irreducible representation and has trace \(d_n\), hence it is \(I\). Factoring the tensor sum as a product of a row by a column gives norm at most one. The zeros follow from the absence of the \(V_n\) channel in the fusion. The inversion of \(U\) reduces to the same case by cyclicity and \(\chi_j(U^{-1})=\chi_j(U)\).

**Tree.** One bounds the weight of the root by \(F_{m_{R_0}}\), then visits the parents before the children. At step \(R\), \(U_{e_R}\) appears only in the residual weight of \(R\), once in one of its boundary characters. With the other variables fixed, one uses the compressed norm on that character and \(d_j\) on the other boundaries, leaving \(d_j^{1-2g}\le d_j\). It follows that \(\int |s|^2 W_R\,dU_{e_R}\le L_{m_R,n_{e_R}}\int |s|^2\,dU_{e_R}\). The residual weights are positive and independent of \(U_{e_R}\). The integrations already performed leave an average of squares of functions still in the same spin block over the surviving variables. Iterating concludes with \(\int |s|^2=1\).

**Uniform bound.** Four fundamental loops on the plaquette boundaries with origins \((0,0),(2,0),(0,2),(2,2)\) form a normalised state at \(E=16\). Zero external spin gives \(K(1+3r_2(b))^4\) because \(\chi_1^2=\chi_0+\chi_2\). The other terms have non-negative integrals, by fusion and orthogonality separately on each disjoint loop. Hence \(\langle s|M^3|s\rangle/Z\ge21.54\). The target 2–5 can be reached on the weighted ALT average.

## ALT sum and electric tail

The labels up to \(E=14\) are enumerated with the parity cycles and the even increments, checking the singlet multiplicity at each vertex. The weight is \(\dim(\mathrm{Inv})\prod_e r_{n_e}(\beta)^3\). One uses \(Q_2=\{E\ge10\}\), with the covering of the low shells established by the geometry of su2-tail/L4. The bipartition of the torus forces \(E\) even. ALT on \(Q_2D\) and \(M\) gives \(\operatorname{Tr}(C_{22}^3)\le \operatorname{Tr}(Q_2D^3 M^3)\).

For \(E\ge16\) one uses \(|s(U)|^2\le\prod_e d_{n_e}\) in the spin-network basis with normalised intertwiners. One absorbs the unitary link matrices into the tensors at the ends, preserving the Frobenius norm. Hölder for the graph (each contraction index appears in two tensors) bounds the contraction by the product of the norms, equal to one. The factors \(\sqrt{d_{n_e}}\) come from the Peter–Weyl normalisation. Hence the tail is bounded above by \(Z\) times the electric sum with one extra \(d_{n_e}\) on each link.

For \(n_e<9\) one uses the positive row transfer matrix of the \(L=4\) code with weights \(d_n r_n(\beta)^3 2^n\). The kernel contracts the horizontal spins with the singlet multiplicities and \(\operatorname{Tr}R^4\) closes the four vertical levels. One subtracts the prefix up to 14 and divides by \(2^{16}\). For at least one link \(n_e\ge9\) one sums 32 upper bounds, one per link, relaxing the Gauss dimension to \(\prod_e d_{n_e}^2\). The term is \(32G(\sum_{n<9} d_n^3 r_n^3+G)^{31}\) with \(G\ge\sum_{n\ge9}d_n^3r_n^3\). The shared tail is assigned entirely to each sector.

## Arithmetic and reproduction

The --interval mode uses the 48-digit integer intervals of certify.py for Bessel functions, products, sums and tails. One uses \(r_j(b)\le(b/2)^j/(j+1)!\), comparing the Bessel series term by term, then a rational geometric upper bound from the first excluded term.

The positive transfer matrix uses binary64 with upper-bounded inputs (nextafter), kernel without fast-math and relative margin \(2\cdot10^{-11}\) on \(\operatorname{Tr}R^4\). The chain includes the local products and their trace, two branches of the matrix square (scalar products of length \(9^4\)), and two reductions of length \(9^4\). Counting also the multiplied branches the effective number of roundings is below \(10^5\); \(\gamma_{10^5}<1.12\cdot10^{-11}\) for \(u=2^{-53}\). The addend \(10^{-40}\) covers underflows: fewer than \(10^{13}\) operations, with absolute underflow error below \(10^{-300}\) per operation and amplification below \(10^{30}\) (weights < 2, entries of \(R\) < 10 and of \(R^2\) < \(10^6\)). BLAS is assumed with ordinary scalar products, with or without FMA, in round-to-nearest. The bound is the decimal upper endpoint; the lower endpoint encloses the evaluation of the upper bound. The denominator reuses the dump and the inherited moments of su2-trc4, in double.

On the workstation from ~/gap_haldene/su2-magnetic:

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
    nice -n 10 g++ -O3 -fno-fast-math -ffp-contract=off -fopenmp -shared -fPIC electric4.cpp -o electric4.so
    nice -n 10 ../.venv/bin/python magnetic.py > double.log
    nice -n 10 ../.venv/bin/python magnetic.py --interval > interval.log
    nice -n 10 ../.venv/bin/python denominator.py interval.log > denominator.log

## Results

The certified \(P_3\) includes a ceiling of \(6.296071\cdot10^{-5}\) for \(E\ge16\) in each sector. The twelve dimensions for the shells \(E=10,12,14\) coincide with electric_ref.json of su2-q2mc. The MC column reports the raw estimate of \(T_{\rm ALT}\) with statistical error at \(1\sigma\).

| Sector | Old \(P_3\) | New \(P_3\), double | New \(P_3\), certified bound | MC \(T_{\rm ALT}\) | Old/new |
|---|---:|---:|---:|---:|---:|
| 0 (vacuum) | 0.0301752710 | 0.0017804658 | ≤ 0.0017804842515589 | (1.46 ± 0.22)·10⁻³ | 16.95 |
| 1 | 0.0145613344 | 0.0016121857 | ≤ 0.0016122041174635 | (1.40 ± 0.22)·10⁻³ | 9.03 |
| 2 | 0.0145613344 | 0.0016121857 | ≤ 0.0016122041174635 | (1.34 ± 0.22)·10⁻³ | 9.03 |
| 3 | 0.0011018735 | 0.0009487022 | ≤ 0.0009487206939854 | (0.98 ± 0.22)·10⁻³ | 1.16 |

Compared with \(Z\sum_{E\ge10,s}D_s^3\) in each sector, the new bounds correspond to factors at most 2.168 / 1.899 / 1.899 / 1.086. For these ratios one bounds \(Z\) below with the finite sum and the electric weight with only the shells up to 14. The bound in sector 3 is below the MC central value by \(0.14\sigma\).

With \(H,Y,h,rt\) and finite of the dump unchanged, \(P_3\) is updated in the direct estimate of \(\operatorname{Tr}C^4\), in the estimate via \(\operatorname{Tr}C^3\) and in the norm \(\rho\). The sum of the bounds on \(\operatorname{Tr}C^4\) drops from 0.0185065 to 0.00112450 and **\(\varepsilon_{\rm hi}\) from 0.05272579 to 0.03254955**. The magnetic inequality and the new \(P_3\) are certified with the numerical hypotheses above. The value of \(\varepsilon_{\rm hi}\) is a double recalculation that uses the inherited upper bounds. The logs double.log, interval.log and denominator.log report the data per sector.
