# Monotonia dell'eccesso periodico in SU(2) 3D

## Esito e definizioni

| Lato \(N\) | Intervallo esplicito [cert] | Inclusione per \(0<\beta\) nell'intervallo [cert] |
|---|---|---|
| 2 | \([0,1/5000]\) | \(\delta'_2/\beta^3\in[3/64,9/64]\) |
| 4 | \([0,10^{-19}]\) | \(\delta'_4/\beta^{15}\in[15/134217728,45/134217728]\) |

[D] \(\delta'_N(0)=0\) e, per ogni \(N\ge2\) fisso, \(\beta\delta'_{N,\pm}(\beta)\to1\). Dunque entrambe le derivate unilaterali sono positive da una soglia che dipende da \(N\) e qui resta senza valore esplicito. La fascia tra gli intervalli espliciti e il regime asintotico resta aperta, in particolare la copertura di \([0,10]\) e la ricerca rigorosa di un eventuale cambio di segno. Lo stato di revisione è indicato in fondo al documento.

[D] Pongo \(V=N^3\), \(X_p=\tfrac12\operatorname{tr}U_p\), \(S=\sum_p X_p\), \(Z_N=\int e^{\beta S}\,d\mu\) con Haar di probabilità su ciascun link positivo. Le \(3V\) placchette sono contate con molteplicità geometrica anche per \(N=2\). Definisco \(F_N=\log Z_N\), \(P=\lim_{L\to\infty}F_L/L^3\) ed \(\delta_N=F_N-VP\). La convenzione coincide con [continuum-push, §1 e §4.2](../continuum-push/README.md#1-notazioni-e-fatti-usati). Il limite reale esiste per confronto con scatole aperte. Tassellare con scatole di lato \(m\) ed eliminare le placchette tra scatole cambia \(F/L^3\) al più di \(O(|\beta|/m)\), poiché \(|X_p|\le1\). I resti di una tassellazione e le facce esterne hanno densità nulla a \(m\) fisso e \(L\to\infty\). Il confronto dà anche lo stesso limite per tori pari e per scatole aperte.

[D] \(F_N'=\langle S\rangle_N\), \(e_N=1-\langle S\rangle_N/(3V)\). Per convessità, dove \(P'\) esiste, \(e_\infty=1-P'/3=\lim_{L\to\infty}e_L\) e \(\delta'_N=3V(e_\infty-e_N)\). Altrove la formula vale separatamente con \(P'_\pm\) ed \(e_{\infty,\pm}=1-P'_\pm/3\). La funzione \(\delta_N\) è localmente assolutamente continua. Una differenza \(e_{2N}-e_N\) controlla la derivata del difetto di raddoppio \(8F_N-F_{2N}\), mentre per \(\delta_N\) serve il limite termodinamico. Un fattore scalare per placchetta si cancella in \(\delta_N\). L'integrale qui è periodico, nel settore senza twist.

La normalizzazione per plaquette del manoscritto lascia invariato l’eccesso. BM(6) riguarda il limite a taglia fisica fissa. Sussman–Alpöge, YM3_II, rr. 17731–17733 · Teorema C-361-5(6), r. 26249

## Piccolo \(\beta\) [D, cert]

**Raggio uniforme.** Scrivo \(z\) per l'accoppiamento complesso, \(c(z)=\int e^{zX}\,dU\), \(X=\tfrac12\operatorname{tr} U\), e \(v_p=e^{zX_p}/c(z)-1\). La misura uniforme su \(S^3\) dà \(\int X=0\) e \(\int X^2=1/4\). Per \(|z|\le r=1/41\), \(|c-1|\le q=r^2/[8(1-r)]\) e
\[
 |v_p|\le u=\frac{r+r^2/[2(1-r)]+q}{1-q}.
\]
Le stime seguono termine a termine usando \(1/k!\le1/2\) per \(k\ge2\) e \(|X|^k\le X^2\). Per un sottoinsieme \(W\) di facce, \(\mathcal Z_W=\int\prod_{p\in W}(1+v_p)\) è la somma sulle famiglie di insiemi connessi di facce che non si toccano per link, con attività \(a(A)=\int\prod_{p\in A}v_p\). Se un link appartiene a una sola faccia di \(A\), la sua integrazione annulla \(a(A)\). Due facce distinte possono condividere due link solo per \(N=2\), quando sono complanari e adiacenti lungo una coordinata. Tre facce prive di link liberi richiederebbero un triangolo di tali adiacenze, assente nella griglia \(2\times2\). Quindi le attività non nulle hanno almeno quattro facce.

Fisso \(s=1/125\). Categorizzando le famiglie per l'insieme attivo contenente \(p\) si ha
\[
 \mathcal Z_W=\mathcal Z_{W-p}+\sum_{A\ni p, A\subset W}
          a(A)\mathcal Z_{W-\mathcal N[A]},
\]
dove \(\mathcal N[A]\) è il vicinato chiuso per adiacenza via link. Il grado è al più \(12\), quindi \(|\mathcal N[A]|\le13|A|\). Per induzione su \(|W|\), ogni quoziente \(\mathcal Z_W/\mathcal Z_{W-p}\) dista da \(1\) al più \(s\) se la somma dei maggioranti \(u^{|A|}(1-s)^{-(13|A|-1)}\) è al più \(s\). Il fattore inverso si ottiene eliminando le facce del vicinato una per volta in \(W-p\). Il numero di insiemi con \(k\) facce contenenti \(p\) è maggiorato dal numero di sottoalberi radicati dell'albero a 12 figli. Per l'iniezione si sceglie un albero di visita deterministico e si etichetta ciascun passo con l'indice del vicino nel suo elenco ordinato. Posto \(t=u/(1-s)^{13}\), la serie generatrice \(B=t(1+B)^{12}\) è maggiorata da \(b=49/1000\) per iterazione da zero. Le disuguaglianze \(t(1+b)^{12}\le b\) e \((1-s)(b-t-12t^2-210t^3)\le s\) sono verificate in razionali. Si ottiene \(|\log\mathcal Z_W|\le |W|s/(1-s)\) sommando i logaritmi dei quozienti con il ramo che vale zero a \(z=0\).

La convergenza reale della pressione e la compattezza delle funzioni olomorfe localmente uniformemente limitate danno la convergenza olomorfa di \(L^{-3}\log\mathcal Z_{L^3}\) su \(|z|<r\) lungo i tori pari. Per unicità, tutti i limiti concordano sulla retta reale. Pertanto \(|\delta_N(z)|\le 6Vs/(1-s)\). Il cambio di segno centrale \(U_i(x)\mapsto(-1)^{\sum_{j<i} x_j}U_i(x)\) rovescia tutte le tracce su ogni toro pari. La serie di \(\delta_N\) è pari per \(N=2,4\).

**Termini che attraversano il toro.** Si può marcare ogni \(v_p\) con una variabile e sviluppare il logaritmo come serie formale. Il supporto di un monomio non nullo è connesso per link, perché il logaritmo è additivo sulle componenti che usano link disgiunti. È inoltre unione di supporti di attività non nulle, quindi è privo di link liberi. Il grado in \(z\) è almeno il numero di facce distinte. I coefficienti con un dato supporto dipendono solo dagli integrali sui suoi sottoinsiemi. I supporti che si sollevano a \(\mathbb Z^3\) senza collisioni di vertici si contano con la stessa densità in volume finito e infinito, purché il supporto in \(\mathbb Z^3\) abbia ampiezza strettamente minore di \(N\) in ogni coordinata. Per vedere l'uguaglianza di densità, radicare in una faccia e assegnare a ciascuna radice \(1/|A|\) del contributo del supporto \(A\). Per ogni grado fissato, la stessa regola su un toro sufficientemente grande dà il coefficiente della pressione.

Se il supporto sul toro non si solleva, una curva di link nel supporto ha avvolgimento non nullo in una direzione \(i\). Attraversa tutti gli \(N\) tagli tra strati in tale direzione. In ogni taglio le facce attraversanti sono gli spigoli di un grafo bidimensionale trasverso. Ogni suo vertice incidente ha grado almeno due, altrimenti il corrispondente link in direzione \(i\) sarebbe libero. Un taglio non vuoto richiede almeno \(2\) facce per \(N=2\) (link paralleli distinti) e \(4\) per \(N=4\). In \(\mathbb Z^3\) il minimo è \(4\) per taglio. Un supporto infinito di ampiezza \(\ge4\) richiederebbe almeno \(16\) facce e, all'uguaglianza, tutte sarebbero attraversanti rispetto a \(i\). In quel caso i link trasversi all'estremo del supporto sarebbero liberi. Per ampiezza \(\ge2\) servono almeno \(8\) facce in \(\mathbb Z^3\). Questi fatti giustificano il confronto dei coefficienti fino ai gradi \(4\) e \(16\), rispettivamente, e il confronto con \(N=4\) per i coefficienti termodinamici fino al grado \(6\).

Al grado minimo \(k=N^2\) di un supporto avvolto sul toro, tutti i tagli hanno il minimo di facce e non ci sono facce parallele ai tagli. Perciò il ciclo trasverso deve essere lo stesso in tutti gli strati, altrimenti un link trasverso compare una sola volta. Per \(N=2\) si ottengono i \(6\) piani periodici. Per \(N=4\) i cicli trasversi di lunghezza \(4\) sono quadrati unitari o rette periodiche. Si ottengono \(12\) piani e \(48\) tubi, ciascuno dato dal prodotto del bordo di un quadrato con una direzione periodica. Entrambe le geometrie sono superfici orientabili di genere uno. Un sottoinsieme proprio ha un link libero, quindi al primo ordine il logaritmo assegna l'intera attività a ogni superficie. Con \(v_p=zX_p+O(z^2)\), l'identità di Haar \(\int U_{ab}\overline U_{cd}\,dU=\delta_{ac}\delta_{bd}/2\) produce un fattore \(1/2\) per spigolo e una somma libera di dimensione \(2\) per vertice della superficie. Includendo le mezze tracce, il peso è \(2^{v-e-k}=4^{-k}\) poiché \(v-e+k=0\). Lo script riconta le superfici e verifica i fattori con le identificazioni degli indici agli angoli. Si ricavano \([z^4]\delta_2=3/128\) e \([z^{16}]\delta_4=15/1073741824\).

Per \(N=2\) il peso del piano fino al grado \(6\) è \(r_1(z)^4\), con \(r_1=I_2/I_1=z(1-z^2/24+O(z^4))/4\). Questa espansione segue dai primi termini della serie di Bessel e dall'ortogonalità dei caratteri. L'integrazione impone la stessa rappresentazione sui quattro quadrati e la successiva etichetta di spin entra al grado \(8\). Al grado \(6\), un supporto di cinque facce avrebbe quattro facce di potenza dispari. Il cambio di segno di ogni link impone che queste formino un piano chiuso, e la quinta faccia ha almeno un link fuori dal piano. L'unico altro caso possibile è un insieme di sei facce tutte di potenza uno. Lo script enumera gli insiemi a parità di link pari scegliendo ad ogni passo un link dispari e una faccia incidente che manca. Un sottoinsieme chiuso proprio di un insieme chiuso di sei lascerebbe un altro insieme chiuso di al più due facce, impossibile. Su \(2^3\) e \(4^3\) si trovano rispettivamente \(8\) e \(64\) superfici, peso \(1/1024\) ciascuna. Le densità coincidono, dunque \([z^6]\delta_2=-1/256\).

**Resto.** Sia \(M=6Vs/(1-s)\) e \(d\) l'ultimo grado pari calcolato. Cauchy dà \(|[z^{d+2j}]\delta_N|\le M/r^{d+2j}\). Dopo derivazione, dividendo per \(\beta^{d-1}\), la coda è maggiorata su \(0<\beta\le B_0\) da
\[
 \frac M{r^d}\left(\frac{d x}{1-x}+\frac{2x}{(1-x)^2}\right),
 \qquad x=(B_0/r)^2 .
\]
Per \(N=2\) si usa \(d=6\), poi si moltiplica per \(B_0^2\) e si include \(6|[z^6]\delta_2|B_0^2\) nel raggio attorno a \(3/32\). Per \(N=4\) si usa \(d=16\). I raggi risultano al più metà del termine principale, come verificato dallo script in aritmetica esatta. L'ampiezza piccola degli intervalli, soprattutto per \(N=4\), deriva dal maggiorante di Cauchy indipendente dalla geometria applicato a un coefficiente iniziale dell'ordine di \(4^{-16}\).

## Grande \(\beta\) [D]

Scrivo \(E=\sum_p(1-X_p)\), \(Q_\infty=P-3\beta\) e \(Q_N=F_N-3V\beta\). Dimostro
\[
 Q_\infty=-3\log\beta+C_\infty+o(1),qquad
 Q_N=-(3V-1)\log\beta+\log A_N+o(1),quad 0<A_N<\infty .
\]

**Pressione.** Prendo blocchi aperti di lato \(m=\lceil(\log\beta)^2\rceil\). Sia \(G_m\) l'integrale di \(e^{-\beta E}\) sul blocco e \(G_m^{\partial}\) lo stesso integrale con tutti i link interni appartenenti a una faccia esterna a distanza \(O(\beta^{-1/2})\) dall'identità, con una costante fissa sufficientemente grande. Su un toro multiplo di \(m\), eliminare le placchette tra i blocchi dà \(Q_\infty\le m^{-3}\log G_m\). Per il limite inferiore impongo la stessa vicinanza all'identità sui link tra blocchi. Ogni placchetta che attraversa una giunzione contiene solo link di bordo o link tra blocchi. Il suo \(E_p\) è \(O(1/\beta)\), e imporre la condizione su ciascun link tra blocchi costa un fattore Haar \(\ge c\beta^{-3/2}\). Ci sono \(O(m^2)\) link e facce di giunzione per blocco, quindi \(Q_\infty\ge m^{-3}\log G_m^{\partial}-O((\log\beta)/m)\).

Uso l'albero assiale del blocco con cammini dalla radice che percorrono in ordine le coordinate \(1,2,3\). Il cambio a link con fissaggio d'albero e trasformazioni di gauge ai vertici diversi dalla radice conserva la misura di Haar prodotto, per cambi di variabile successivi lungo l'albero. Restano \(M_m=2m^3-3m^2+1\) link dinamici e le trasformazioni indipendenti. Un link fissato in gauge si identifica con l'olonomia del cammino d'albero di andata, il link stesso e il cammino d'albero di ritorno. Il cammino si riordina scambiando passi adiacenti in direzioni diverse in \(O(m^2)\) mosse di plaquette. L'invarianza della distanza da \(I\) per coniugio e la disuguaglianza triangolare danno \(\max_\ell|U_\ell-I|\le C m^2\sqrt E\). Il corrispondente argomento lineare dà \(\max_\ell |a_\ell|\le C m^2(\sum_p|(da)_p|^2)^{1/2}\), dove \(a_\ell=0\) sull'albero e \(d\) è la somma orientata attorno alle facce. Con \(\sum_\ell |a_\ell|^2\le C m^3\max|a_\ell|^2\) e Cauchy–Schwarz sulle quattro componenti di ogni bordo, lo spettro della forma quadratica è contenuto in \([c m^{-7},C]\).

Nella carta \(U_\ell=\exp(i a_\ell\cdot\sigma)\), con matrici di Pauli \(\sigma\), l'energia è \(\tfrac12\sum_p|(da)_p|^2+O(m^3\max |a|^3)\) e la densità di Haar è \(h_0(1+O(|a_\ell|^2))\) con \(h_0>0\). Tutto il dominio \(E\le\beta^{-9/10}\) cade nel cubo \(\max |a_\ell|\le\beta^{-2/5}\) per \(\beta\) grande. Il logaritmo del rapporto tra integrandi sul cubo (Haar inclusa) e l'integrando gaussiano con densità costante è \(O(m^3\beta^{-1/5})\). Fuori dal cubo l'integrale di Wilson è al più \(e^{-\beta^{1/10}}\). L'integrale gaussiano su tutto lo spazio, incluso il fattore \(h_0^{M_m}\), è
\[
 H_m=h_0^{M_m}\beta^{-3M_m/2} Z_{\mathrm{Max}}(m)^3,
\]
dove \(Z_{\mathrm{Max}}\) è una sola copia reale con peso \(\exp(-\sum_p(da)_p^2/2)\), ad albero fissato. Il limite finito di \(m^{-3}\log Z_{\mathrm{Max}}\) è il teorema 15.2 di Chatterjee. Qui si usa il risultato scalare di Maxwell, con la stessa forma e lo stesso albero. [Chatterjee, §2, §15 e teorema 15.2](https://arxiv.org/pdf/1602.01222v6#page=34)

Per un limite inferiore su \(G_m^{\partial}\), impongo \(|a_\ell|\le\beta^{-1/2}\) sui link dinamici di bordo e costringo le trasformazioni di gauge ai vertici di bordo vicino a \(I\) entro \(\beta^{-1/2}\). Questo garantisce la condizione sui link originari di bordo anche quando appartengono all'albero. La coordinata gaussiana marginale in \(k=O(m^2)\) componenti di bordo ha autovalori di covarianza in \([c/\beta,Cm^7/\beta]\), per compressione della matrice di covarianza. Integrarne la densità sul cubo \([-1/\sqrt{3\beta},1/\sqrt{3\beta}]^k\) dà probabilità \(\ge e^{-C m^2\log m}\) usando il limite superiore al determinante e quello inferiore agli autovalori. Sottrarre la probabilità gaussiana fuori dal cubo globale \(\max |a_\ell|\le\beta^{-2/5}\) perde al più \(C m^3 e^{-c\beta^{1/5}/m^7}\). Il costo delle trasformazioni di gauge al bordo è \(e^{-O(m^2\log\beta)}\). Segue che entrambe le stime di tassellazione differiscono da \(m^{-3}\log H_m\) al più di \(O((\log\beta)/m)+O(\beta^{-1/5})+o(1)\). Per il termine di coda Wilson si usa \(|\log H_m|=O(m^3\log\beta)\), per i limiti spettrali. Infine \(3M_m/(2m^3)=3+O(1/m)\) e \((\log\beta)/m\to0\). Questo prova la prima espansione con resto controllato dalla stima di blocco e dalla convergenza di Maxwell.

**Toro fisso.** Nel fissaggio d'albero al toro la dimensione è \(6V+3\). Il luogo \(E=0\) è parametrizzato dalle triple di olonomie fondamentali \(H_1,H_2,H_3\) che commutano. Infatti, modulo i bordi delle placchette, ogni cammino chiuso è una parola nei tre generatori del toro. In gauge d'albero ogni link dinamico è l'olonomia di un tale cammino. Si può scegliere un albero senza link di riavvolgimento e realizzare una tripla piatta mettendo \(H_i\) sui link di riavvolgimento in direzione \(i\) e \(I\) altrove. Le medesime identità di parole valgono a primo ordine nella regione in cui tutti gli olonomi di plaquette sono \(I+O(t^2)\). Quindi le variazioni di curvatura nulle sono determinate a primo ordine dalle variazioni di \(H_i\), soggette alle relazioni linearizzate di commutazione.

Dove almeno una \(H_i\) è non centrale, la tripla ha un asse comune e tre angoli, con dimensione \(5\) locale. Le due relazioni con l'olonomia non centrale impongono quattro condizioni indipendenti sulle altre due variazioni, poiché \(1-\operatorname{Ad}(H_i)\) è invertibile sul piano ortogonale all'asse. Ne segue che il nucleo dell'Hessiano di \(E\), somma dei quadrati delle curvature linearizzate, è esattamente il tangente a questa varietà. Con un cutoff liscio che esclude intorni delle triple centrali, l'integrazione gaussiana nelle direzioni normali, di dimensione \(6V-2\), dà un limite finito per l'integrale riscalato con \(\beta^{3V-1}\). Si ottiene per cambio di variabili normali \(y\mapsto \beta^{-1/2} y\) e convergenza dominata sui compatti regolari. Il limite è positivo se il cutoff include una regione piatta regolare aperta.

Presso ciascuna delle otto triple centrali uso le parti vettoriali quaternioniche \(x_i=\operatorname{Im}H_i\in\mathbb R^3\) e \(6V-6\) componenti indipendenti \(y\) di logaritmi di olonomie di plaquette come coordinate. La curvatura linearizzata ha nucleo di dimensione \(9\). Il limite superiore segue dalla ricostruzione delle variazioni tramite i periodi e l'uguaglianza segue variando i link di riavvolgimento, poiché i commutatori di elementi vicini al centro iniziano al secondo ordine. Il differenziale congiunto di \(x,y\) è quindi invertibile. In questa carta
\[
 E \ge c_N\left(|y|^2+\sum_{i<j}|x_i\times x_j|^2\right).
\]
Il primo termine è controllato dal quadrato delle curvature. Per il secondo, il commutatore delle olonomie fondamentali è un prodotto di olonomie di plaquette coniugate, usando una superficie \(N\times N\). La norma della sua differenza da \(I\) è maggiorata dalla somma delle deviazioni delle placchette. Per quaternioni unitari tale norma è proporzionale a \(|x_i\times x_j|\). La densità di Haar nella carta è limitata.

Per stimare \(\max_i|x_i|\le\varepsilon\) nella carta, scelgo l'indice dell'olonomia più grande e indico il suo raggio con \(r_*\). Le componenti longitudinali degli altri due vettori contribuiscono \(O(r_*^2)\) in volume. Le quattro componenti trasverse danno \(O(\beta^{-2}r_*^{-4})\) per integrazione gaussiana su tutto \(\mathbb R^4\). La misura del vettore più grande dà \(r_*^2dr_*\), quindi l'integrale dei nove \(x_i\) è \(O(\varepsilon\beta^{-2})\). Integrando \(y\) si ottiene \(O_N(\varepsilon\beta^{-(3V-1)})\). Così la parte centrale, dopo riscalatura, è controllata da \(C_N\varepsilon\), mentre il resto fuori dal luogo piatto e dai suoi intorni è esponenzialmente piccolo. Togliendo il cutoff con \(\varepsilon\to0\) si ottiene un limite \(A_N\) finito e positivo e la seconda espansione. In particolare i modi singolari centrali sono inclusi nella stima del resto.

**Derivate.** Per una funzione convessa \(q(\beta)=-a\log\beta+b+o(1)\), le pendenze delle secanti tra \((1-h)\beta,\beta,(1+h)\beta\), con \(0<h<1\), inquadrano entrambe le derivate unilaterali. Moltiplicando per \(\beta\), prendendo \(\beta\to\infty\) e poi \(h\to0\), si ricava \(\beta q'_\pm\to-a\). Applicando separatamente il risultato a \(Q_N,Q_\infty\), segue \(\beta\delta'_{N,\pm}\to1\), cioè \(\beta N^3(e_{\infty,\pm}-e_N)\to1/3\). Il resto \(o(1)\) dà una soglia di positività per esistenza. Una soglia numerica richiede costanti e tassi espliciti in entrambi i limiti.

## Confronto MC e riproduzione

[N] Differenze dalle medie arrotondate del file MC, in unità \(10^{-6}\). Le incertezze in tabella sono gli errori a blocchi combinati in quadratura e arrotondati per eccesso all'intero. Il file [output.txt](output.txt) include tutti i punti disponibili. [Dati originali](../continuum-push/mc/out_M.txt)

| \(\beta\) | \(e_{12}-e_2\) | \(e_{12}-e_4\) |
|---|---:|---:|
| 0,5 | \(399\pm111\) | \(-71\pm54\) |
| 2 | \(25481\pm144\) | \(35\pm64\) |
| 3 | \(34082\pm101\) | \(556\pm54\) |
| 9 | \(6680\pm29\) | \(1002\pm14\) |
| 14 | \(3838\pm19\) | \(528\pm9\) |

[N] Tutti i punti per \(N=2\) hanno differenza positiva rispetto al lato \(12\). Per \(N=4\) le differenze negative osservate sono entro \(1,4\) errori standard. Nessuna misura cade negli intervalli certificati vicino a zero. Il coefficiente MC \(\beta N^3(e_{12}-e_N)\) a \(\beta=14\) è \(0,4299\pm0,0022\) e \(0,4731\pm0,0082\) per \(N=2,4\). Applicando l'asintotica a due tori finiti si ottiene il limite [D] \((1-N^3/12^3)/3\) per tale coefficiente. L'errore statistico MC non controlla il bias \(e_{12}-e_\infty\). [Dati originali](../continuum-push/mc/out_M.txt)

I codici di trasferimento esaminati racchiudono tracce a valori fissati di \(\beta\), normalizzate per il peso della singola plaquette. Per completare la fascia intermedia occorrerebbe racchiudere su ciascun sottointervallo l'inserzione di \(S\) o le secanti appropriate, sia per \(F_N\) sia per \(P\), con un margine strettamente minore del segnale. Le tracce finite da sole forniscono gli ingressi per \(F_N\). [Reimplementazione del seme, §1–2](../seed-reimpl/README.md) · [Tracce di trasferimento](../su2-traces/README.md) · [Codice 2×2](../full-band-corrected/code/twobytwo.py) · [Codice 4×4](../full-band-corrected/code/fourbyfour.py)

Il comando si esegue dalla radice del progetto con un thread e le dipendenze già presenti.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 \
    .venv/bin/python -B monotonicity-cert/certificate.py
sha256sum -c monotonicity-cert/inputs.sha256
```

[cert] Le parti calcolate usano interi e `Fraction` senza errori di arrotondamento. La prova analitica fornisce i maggioranti usati nello script. [N] Una riesecuzione locale ha impiegato circa 0,11 s e circa 13 MiB RSS.

**Revisione.** GPT-6.1-sol ha riesaminato in modo indipendente gli argomenti analitici e la struttura del calcolo. Nei passaggi esaminati non ha individuato errori matematici bloccanti, ha segnalato un problema di resa LaTeX poi corretto e ha lasciato all’autore la verifica della fonte Maxwell e la riesecuzione dello script.

## English version

# Monotonicity of the periodic excess in 3D SU(2)

## Results and definitions

| Side \(N\) | Explicit interval [cert] | Enclosure for \(0<\beta\) in the interval [cert] |
|---|---|---|
| 2 | \([0,1/5000]\) | \(\delta'_2/\beta^3\in[3/64,9/64]\) |
| 4 | \([0,10^{-19}]\) | \(\delta'_4/\beta^{15}\in[15/134217728,45/134217728]\) |

[D] \(\delta'_N(0)=0\) and for each fixed \(N\ge2\), \(\beta\delta'_{N,\pm}(\beta)\to1\). Both one-sided derivatives are therefore positive above a threshold that depends on \(N\) and has no explicit value here. The range between the explicit intervals and the asymptotic regime remains open, including coverage of \([0,10]\) and a rigorous search for a possible sign change. The review status is at the end of the document.

[D] Set \(V=N^3\), \(X_p=\tfrac12\operatorname{tr}U_p\), \(S=\sum_p X_p\), and \(Z_N=\int e^{\beta S}\,d\mu\) with probability Haar measure on each positive link. The \(3V\) plaquettes are counted with their geometrical multiplicities, including at \(N=2\). Define \(F_N=\log Z_N\), \(P=\lim_{L\to\infty}F_L/L^3\), and \(\delta_N=F_N-VP\). This is the convention in [continuum-push, §1 and §4.2](../continuum-push/README.md#1-notazioni-e-fatti-usati). The real limit exists by comparison with open boxes. Tiling with boxes of side \(m\) and removing plaquettes between boxes changes \(F/L^3\) by at most \(O(|\beta|/m)\), since \(|X_p|\le1\). Leftover sites and external faces have vanishing density at fixed \(m\) as \(L\to\infty\). The comparison also gives the same limit for even tori and open boxes.

[D] \(F_N'=\langle S\rangle_N\) and \(e_N=1-\langle S\rangle_N/(3V)\). By convexity, where \(P'\) exists, \(e_\infty=1-P'/3=\lim_{L\to\infty}e_L\) and \(\delta'_N=3V(e_\infty-e_N)\). Elsewhere the formula holds separately with \(P'_\pm\) and \(e_{\infty,\pm}=1-P'_\pm/3\). The function \(\delta_N\) is locally absolutely continuous. The difference \(e_{2N}-e_N\) determines the derivative of the doubling defect \(8F_N-F_{2N}\), whereas \(\delta_N\) requires the thermodynamic limit. A scalar factor per plaquette cancels in \(\delta_N\). The integral here is periodic and untwisted.

The manuscript’s per-plaquette normalization leaves the excess unchanged. BM(6) concerns the limit at fixed physical size. Sussman–Alpöge, YM3_II, lines 17731–17733 · Theorem C-361-5(6), line 26249

## Small \(\beta\) [D, cert]

**Uniform radius.** Write \(z\) for the complex coupling, \(c(z)=\int e^{zX}\,dU\), \(X=\tfrac12\operatorname{tr} U\), and \(v_p=e^{zX_p}/c(z)-1\). Uniform measure on \(S^3\) gives \(\int X=0\) and \(\int X^2=1/4\). For \(|z|\le r=1/41\), \(|c-1|\le q=r^2/[8(1-r)]\) and
\[
 |v_p|\le u=\frac{r+r^2/[2(1-r)]+q}{1-q}.
\]
The bounds follow term by term using \(1/k!\le1/2\) for \(k\ge2\) and \(|X|^k\le X^2\). For a face subset \(W\), \(\mathcal Z_W=\int\prod_{p\in W}(1+v_p)\) sums over families of connected face sets that share no links with each other, with activity \(a(A)=\int\prod_{p\in A}v_p\). If a link belongs to only one face of \(A\), integrating it gives \(a(A)=0\). Two distinct faces can share two links only for \(N=2\), when they are coplanar and adjacent in one coordinate. Three faces with no free link would require a triangle of such adjacencies, which the \(2\times2\) grid lacks. Nonzero activities therefore have at least four faces.

Set \(s=1/125\). Grouping families by the active set containing \(p\) gives
\[
 \mathcal Z_W=\mathcal Z_{W-p}+\sum_{A\ni p, A\subset W}
          a(A)\mathcal Z_{W-\mathcal N[A]},
\]
where \(\mathcal N[A]\) is the closed neighborhood for link adjacency. The degree is at most \(12\), so \(|\mathcal N[A]|\le13|A|\). By induction on \(|W|\), every quotient \(\mathcal Z_W/\mathcal Z_{W-p}\) lies within \(s\) of \(1\) if the sum of the upper bounds \(u^{|A|}(1-s)^{-(13|A|-1)}\) is at most \(s\). The inverse factor comes from removing the neighborhood faces one at a time in \(W-p\). The number of sets of \(k\) faces containing \(p\) is bounded by the number of rooted subtrees in the tree with 12 children per node. For the injection, choose a deterministic traversal tree and label each step by the neighbor's index in its ordered list. Set \(t=u/(1-s)^{13}\). Iteration from zero bounds the generating function \(B=t(1+B)^{12}\) by \(b=49/1000\). The inequalities \(t(1+b)^{12}\le b\) and \((1-s)(b-t-12t^2-210t^3)\le s\) are checked in rational arithmetic. Summing the logarithms of the quotients with the branch that vanishes at \(z=0\) gives \(|\log\mathcal Z_W|\le |W|s/(1-s)\).

Real pressure convergence and compactness of locally uniformly bounded holomorphic functions give holomorphic convergence of \(L^{-3}\log\mathcal Z_{L^3}\) on \(|z|<r\) along even tori. All limits coincide on the real axis and hence throughout the disk. Thus \(|\delta_N(z)|\le 6Vs/(1-s)\). The center sign change \(U_i(x)\mapsto(-1)^{\sum_{j<i} x_j}U_i(x)\) reverses all plaquette traces on every even torus. The series for \(\delta_N\) is even for \(N=2,4\).

**Terms that wind around the torus.** Mark each \(v_p\) with a variable and expand the logarithm as a formal series. A nonzero monomial has link-connected support because the logarithm is additive over components using disjoint links. Its support is also a union of supports of nonzero activities, so it has no free link. Its order in \(z\) is at least the number of distinct faces. The coefficients with a given support depend only on integrals over its subsets. Supports that lift to \(\mathbb Z^3\) without vertex collisions have the same density in finite and infinite volume when the support in \(\mathbb Z^3\) has width strictly less than \(N\) in every coordinate. To see the equality of densities, root at a face and assign each root \(1/|A|\) of the contribution of the support \(A\). At every fixed degree, the same rule on a sufficiently large torus gives the pressure coefficient.

If a torus support does not lift, a loop of its links has nonzero winding in some direction \(i\). It crosses all \(N\) cuts between layers in that direction. In each cut, the crossing faces are the edges of a transverse two-dimensional graph. Every incident vertex has degree at least two, since degree one would give a free link in direction \(i\). A nonempty cut requires at least \(2\) faces for \(N=2\) (distinct parallel links) and \(4\) for \(N=4\). In \(\mathbb Z^3\) the minimum is \(4\) per cut. An infinite-lattice support of width \(\ge4\) would require at least \(16\) faces and at equality all would cross the cuts in direction \(i\). In this case the transverse links at the end of the support would be free. Width \(\ge2\) requires at least \(8\) faces in \(\mathbb Z^3\). This justifies the coefficient comparison through degrees \(4\) and \(16\), respectively, and the comparison with \(N=4\) for thermodynamic coefficients through degree \(6\).

At the smallest degree \(k=N^2\) of a winding torus support, every cut has the minimum face count and there are no faces parallel to the cuts. The transverse cycle must therefore agree in all layers, since otherwise a transverse link occurs just once. At \(N=2\) this gives the \(6\) periodic planes. At \(N=4\) the transverse cycles of length \(4\) are unit squares or periodic straight lines. This gives \(12\) planes and \(48\) tubes, each the product of a square boundary and a periodic direction. Both geometries are orientable genus-one surfaces. Every proper subset has a free link, so to leading order the logarithm assigns the full activity to each surface. With \(v_p=zX_p+O(z^2)\), the Haar identity \(\int U_{ab}\overline U_{cd}\,dU=\delta_{ac}\delta_{bd}/2\) gives a factor \(1/2\) per edge and one free index sum of dimension \(2\) per surface vertex. Including the half-traces, the weight is \(2^{v-e-k}=4^{-k}\) since \(v-e+k=0\). The script counts the surfaces again and verifies the factors by identifying indices at the corners. The result is \([z^4]\delta_2=3/128\) and \([z^{16}]\delta_4=15/1073741824\).

For \(N=2\) the weight of the plane through degree \(6\) is \(r_1(z)^4\), where \(r_1=I_2/I_1=z(1-z^2/24+O(z^4))/4\). This follows from the first terms of the Bessel series and character orthogonality. Integration forces the same representation on all four squares and the next spin label enters at degree \(8\). At degree \(6\) a support with five faces would have four faces of odd power. The link sign changes force them to form a closed plane, and the fifth face has at least one link outside it. The only other possibility is a set of six faces, all of power one. The script enumerates the sets with even link parity by choosing an odd link and a missing incident face at each step. A proper closed subset of a closed set of six would leave another closed set of at most two faces, which is impossible. On \(2^3\) and \(4^3\) the script finds \(8\) and \(64\) surfaces respectively, each of weight \(1/1024\). Their densities coincide, so \([z^6]\delta_2=-1/256\).

**Remainder.** Let \(M=6Vs/(1-s)\) and let \(d\) be the last even degree computed. Cauchy's estimate gives \(|[z^{d+2j}]\delta_N|\le M/r^{d+2j}\). After differentiation and division by \(\beta^{d-1}\), the tail on \(0<\beta\le B_0\) is bounded above by
\[
 \frac M{r^d}\left(\frac{d x}{1-x}+\frac{2x}{(1-x)^2}\right),
 \qquad x=(B_0/r)^2 .
\]
For \(N=2\) use \(d=6\), multiply by \(B_0^2\), and add \(6|[z^6]\delta_2|B_0^2\) to obtain the error radius around \(3/32\). For \(N=4\) use \(d=16\). The resulting radii are at most half the leading term, as checked by exact arithmetic in the script. The small intervals, especially for \(N=4\), come from applying a geometry-independent Cauchy bound to a leading coefficient of order \(4^{-16}\).

## Large \(\beta\) [D]

Write \(E=\sum_p(1-X_p)\), \(Q_\infty=P-3\beta\), and \(Q_N=F_N-3V\beta\). The two expansions are
\[
 Q_\infty=-3\log\beta+C_\infty+o(1),\qquad
 Q_N=-(3V-1)\log\beta+\log A_N+o(1),\quad 0<A_N<\infty .
\]

**Pressure.** Take open blocks of side \(m=\lceil(\log\beta)^2\rceil\). Let \(G_m\) be the integral of \(e^{-\beta E}\) over the block and \(G_m^\partial\) the same integral with all internal links on an external face within \(O(\beta^{-1/2})\) of identity, with a sufficiently large fixed constant. On a torus whose side is a multiple of \(m\), removing plaquettes between blocks gives \(Q_\infty\le m^{-3}\log G_m\). For the lower bound impose the same proximity to identity on links between blocks. Every plaquette crossing a seam uses only boundary links or links between blocks. Its \(E_p\) is \(O(1/\beta)\), and constraining each link between blocks costs a Haar factor \(\ge c\beta^{-3/2}\). There are \(O(m^2)\) seam links and faces per block, so \(Q_\infty\ge m^{-3}\log G_m^\partial-O((\log\beta)/m)\).

Use the axial tree in the block with paths from the root traversing coordinates \(1,2,3\) in order. The change to tree-gauged links and gauge transformations at vertices other than the root preserves product Haar measure, by successive changes of variables along the tree. There are \(M_m=2m^3-3m^2+1\) dynamical links and independent vertex transformations. A gauge-fixed link is the holonomy of the outward tree path, the link itself, and the return tree path. Reordering steps in different directions takes \(O(m^2)\) plaquette moves. Conjugation invariance of the distance from \(I\) and the triangle inequality give \(\max_\ell\|U_\ell-I\|\le C m^2\sqrt E\). The linear version gives \(\max_\ell |a_\ell|\le C m^2(\sum_p|(da)_p|^2)^{1/2}\), where \(a_\ell=0\) on the tree and \(d\) is the oriented sum around faces. Using \(\sum_\ell |a_\ell|^2\le C m^3\max|a_\ell|^2\) and Cauchy–Schwarz on the four terms in each boundary, the quadratic form has spectrum in \([c m^{-7},C]\).

In the chart \(U_\ell=\exp(i a_\ell\cdot\sigma)\), with Pauli matrices \(\sigma\), the energy is \(\tfrac12\sum_p|(da)_p|^2+O(m^3\max |a|^3)\) and the Haar density is \(h_0(1+O(|a_\ell|^2))\) for \(h_0>0\). The entire domain \(E\le\beta^{-9/10}\) lies in the cube \(\max |a_\ell|\le\beta^{-2/5}\) for large \(\beta\). On the cube the log ratio of the integrand, including Haar density, to its Gaussian counterpart with constant density is \(O(m^3\beta^{-1/5})\). Outside the cube the Wilson integral is at most \(e^{-\beta^{1/10}}\). The Gaussian integral over the full space, including \(h_0^{M_m}\), is
\[
 H_m=h_0^{M_m}\beta^{-3M_m/2} Z_{\mathrm{Max}}(m)^3,
\]
where \(Z_{\mathrm{Max}}\) is a single real copy with weight \(\exp(-\sum_p(da)_p^2/2)\) and the same tree fixed. The finite limit of \(m^{-3}\log Z_{\mathrm{Max}}\) is Chatterjee's theorem 15.2. The input here is the scalar Maxwell result, using the same quadratic form and tree. [Chatterjee, §2, §15 and theorem 15.2](https://arxiv.org/pdf/1602.01222v6#page=34)

For a lower bound on \(G_m^\partial\), impose \(|a_\ell|\le\beta^{-1/2}\) on the dynamical boundary links and constrain gauge transformations at boundary vertices within \(\beta^{-1/2}\) of \(I\). This gives the required proximity to identity for the original boundary links, including tree links. The marginal Gaussian in \(k=O(m^2)\) boundary coordinates has covariance eigenvalues in \([c/\beta,Cm^7/\beta]\), by compression of the covariance matrix. Integrating its density on \([-1/\sqrt{3\beta},1/\sqrt{3\beta}]^k\) gives probability \(\ge e^{-C m^2\log m}\) using the determinant upper bound and the eigenvalue lower bound. Subtracting the Gaussian probability outside the global cube \(\max |a_\ell|\le\beta^{-2/5}\) costs at most \(C m^3 e^{-c\beta^{1/5}/m^7}\). The cost of the boundary gauge transformations is \(e^{-O(m^2\log\beta)}\). Both tiling bounds therefore differ from \(m^{-3}\log H_m\) by at most \(O((\log\beta)/m)+O(\beta^{-1/5})+o(1)\). For the Wilson tail, use \(|\log H_m|=O(m^3\log\beta)\) by the spectral bounds. Finally \(3M_m/(2m^3)=3+O(1/m)\) and \((\log\beta)/m\to0\). This proves the first expansion, with the remainder controlled by the block estimate and Maxwell convergence.

**Fixed torus.** In tree gauge on the torus the dimension is \(6V+3\). The zero set \(E=0\) is parametrized by commuting triples of fundamental holonomies \(H_1,H_2,H_3\). Modulo plaquette boundaries, any closed path is a word in the three torus generators. In tree gauge each dynamical link is the holonomy of such a path. One can choose a tree without wrap links and realize a flat triple by setting wrap links in direction \(i\) to \(H_i\) and other links to \(I\). The same word identities hold to first order when all plaquette holonomies are \(I+O(t^2)\). Thus curvature-zero variations are determined to first order by the variations of the \(H_i\), subject to the linearized commutation relations.

Where at least one \(H_i\) is noncentral, the triple has a common axis and three angles, with local dimension \(5\). The two relations involving the noncentral holonomy impose four independent conditions on the other two variations, since \(1-\operatorname{Ad}(H_i)\) is invertible on the plane perpendicular to the axis. The kernel of the Hessian of \(E\), a sum of squares of linearized curvatures, is therefore precisely the tangent to this manifold. With a smooth cutoff excluding neighborhoods of central triples, Gaussian integration in the \(6V-2\) normal dimensions gives a finite limit for the integral rescaled by \(\beta^{3V-1}\). The change of normal variables \(y\mapsto\beta^{-1/2}y\) and dominated convergence on regular compact sets give this limit. It is positive if the cutoff includes an open regular flat region.

Near each of the eight central triples use the vector parts of the unit quaternions \(x_i=\operatorname{Im}H_i\in\mathbb R^3\) and \(6V-6\) independent components \(y\) of logarithms of plaquette holonomies as coordinates. The linearized curvature has a kernel of dimension \(9\). The upper bound follows from reconstruction of variations by their periods, and equality follows by varying wrap links since the commutators of near-central elements start at second order. The joint differential of \(x,y\) is therefore invertible. In this chart
\[
 E \ge c_N\left(|y|^2+\sum_{i<j}|x_i\times x_j|^2\right).
\]
The first term is bounded by the sum of squares of curvatures. For the second, the commutator of the fundamental holonomies is a product of conjugated plaquette holonomies using an \(N\times N\) surface. The norm of its difference from \(I\) is bounded by the sum of the plaquette deviations. For unit quaternions that norm is proportional to \(|x_i\times x_j|\). The Haar density in the chart is bounded.

To estimate \(\max_i|x_i|\le\varepsilon\) in the chart, select the largest holonomy vector and call its radius \(r_*\). The longitudinal components of the other two vectors contribute \(O(r_*^2)\) in volume. Their four transverse components give \(O(\beta^{-2}r_*^{-4})\) by Gaussian integration over all \(\mathbb R^4\). The measure of the largest vector supplies \(r_*^2dr_*\), so integrating the nine \(x_i\) coordinates gives \(O(\varepsilon\beta^{-2})\). Integrating \(y\) yields \(O_N(\varepsilon\beta^{-(3V-1)})\). After rescaling, the central part is thus bounded by \(C_N\varepsilon\), and the region away from the flat set and its neighborhoods is exponentially small. Removing the cutoff as \(\varepsilon\to0\) gives a finite positive limit \(A_N\) and the second expansion. The remainder estimate thus accounts for the singular central modes.

**Derivatives.** For a convex function \(q(\beta)=-a\log\beta+b+o(1)\), the secant slopes between \((1-h)\beta,\beta,(1+h)\beta\) for \(0<h<1\) bound both one-sided derivatives. Multiply by \(\beta\), take \(\beta\to\infty\), and then \(h\to0\) to get \(\beta q'_\pm\to-a\). Applying this separately to \(Q_N,Q_\infty\) gives \(\beta\delta'_{N,\pm}\to1\), or \(\beta N^3(e_{\infty,\pm}-e_N)\to1/3\). The \(o(1)\) remainder gives existence of a positivity threshold. A numerical threshold requires explicit constants and rates in both limits.

## MC comparison and reproduction

[N] Differences between the rounded MC means are in units of \(10^{-6}\). The table gives block errors combined in quadrature and rounded up to the next integer. [output.txt](output.txt) includes all available points. [Original data](../continuum-push/mc/out_M.txt)

| \(\beta\) | \(e_{12}-e_2\) | \(e_{12}-e_4\) |
|---|---:|---:|
| 0.5 | \(399\pm111\) | \(-71\pm54\) |
| 2 | \(25481\pm144\) | \(35\pm64\) |
| 3 | \(34082\pm101\) | \(556\pm54\) |
| 9 | \(6680\pm29\) | \(1002\pm14\) |
| 14 | \(3838\pm19\) | \(528\pm9\) |

[N] All sampled \(N=2\) differences against side \(12\) are positive. For \(N=4\) the observed negative differences are within \(1.4\) standard errors. No sample falls in the certified intervals near zero. The MC coefficient \(\beta N^3(e_{12}-e_N)\) at \(\beta=14\) is \(0.4299\pm0.0022\) and \(0.4731\pm0.0082\) for \(N=2,4\). Applying the asymptotic formula to both finite tori yields the limit [D] \((1-N^3/12^3)/3\) for this coefficient. MC statistical error does not control the bias \(e_{12}-e_\infty\). [Original data](../continuum-push/mc/out_M.txt)

The transfer codes examined enclose traces at fixed values of \(\beta\), normalized by the single-plaquette weight. Covering the intermediate range would require enclosures for the insertion of \(S\) or suitable secants on each subinterval, for both \(F_N\) and \(P\), with an error strictly smaller than the signal. Finite traces provide inputs for \(F_N\). [Seed reimplementation, §1–2](../seed-reimpl/README.md) · [Transfer traces](../su2-traces/README.md) · [2×2 code](../full-band-corrected/code/twobytwo.py) · [4×4 code](../full-band-corrected/code/fourbyfour.py)

From the repository root, use one thread and the existing dependencies.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 10 \
    .venv/bin/python -B monotonicity-cert/certificate.py
sha256sum -c monotonicity-cert/inputs.sha256
```

[cert] Computed steps use integers and Fraction with exact arithmetic. The analytical proof supplies the bounds checked by the script. [N] One local run took about 0.11 s and about 13 MiB RSS.

**Review.** GPT-6.1-sol independently reviewed the analytical arguments and the structure of the calculation. It found no blocking mathematical error in the steps examined, identified a LaTeX rendering issue that was corrected, and left the Maxwell source and script run to this delivery's author.
