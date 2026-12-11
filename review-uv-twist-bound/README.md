# RUVT — Referee dei limiti UV sui twist

**Verdetto. Corretto con correzioni come programma. U resta aperto.** Revisione GPT. Le deduzioni sotto sono dimostrate alle ipotesi indicate. [Verifica delle fonti e dettagli delle prove](verifiche.md)

- **U e segno.** Se ogni $F_k\le459/140000=0{,}0459/14$, allora $p_0\ge e^{-459/140000}$ e $W\le0{,}0459$, perché i pesi sommano a 14. Con N sulla stessa coppia, $\Delta\le0{,}0499<1/20$. L’errata riporta $0{,}045904$ usando le soglie arrotondate per toro. La soppressione del twist va nel verso opposto a U. [Nucleo, errata e §1](../nucleus-twist/README.md) · [Scala, §3](../scale-question/README.md)
- **Fondo piatto.** Sulla pila il commutatore di $i\sigma_1,i\sigma_2$ è $-I$. Fuori pila i fattori si cancellano. Sul toro $3^3$ lo script trova esattamente tre plaquette $-I$ col twist singolo e sei col doppio. $B_pU_p=I$ ovunque e l’azione firmata minima è zero in entrambi i settori. Il costo di un fondo abeliano curvo manca quindi del carattere di minorante dell’azione.
- **[D].** Confermati l’identità di Hilbert–Schmidt a tempo $2s$, il raddoppio di $q$ con il fattore di purezza e $F^{SU(2)}\le F^{\mathbb Z_2}$ alla stessa normalizzazione di Wilson. Il raddoppio da solo ammette $q(2t)>q(t)$. Le tracce corte coincidono per l’adiacenza piatta **aggiunta**. Sul $3^3$ differiscono già a $m=3$ (486 periodico, 54 twistato). Il determinante dell’adiacenza massiva lascia da trattare vincolo, gauge e modi lenti.
- **[C], finestra di olonomie.** Fissare una riflessione temporale e un evento $G$ gauge-invariante misurabile in un semitoro, ad esempio su un’olonomia spaziale avvolgente smussata con supporto interno. Primo lemma, su cubi $x=N/\beta\le x_0$: costruire $G$ e provare uniformemente $\mathbb P_0(G)\le Cx$ e $\mathbb P_k(G^c),\mathbb P_k((\theta G)^c)\le\eta<1/2$. Schwarz e il limite sull’unione danno $r_k\le Cx/(1-2\eta)$. Occorre dimostrare la localizzazione twistata e l’anticoncentrazione periodica per lo stesso evento. Questo bersaglio stima $F_k$ dal basso.
- **[C], RG.** Primo bersaglio per U: a rapporto di blocco fisso, costruire per l’Hessiano gaussiano **effettivamente vincolato** una rappresentazione con rango comune, raggio $R$ e spettro in $[c,C]$ in unità reticolari, $c>0$ uniforme, e coniugazione locale sui supporti contrattibili. Ciò darebbe una coda esponenziale nel rapporto dei determinanti. Il passo completo richiede anche il confronto dei Jacobiani, dei modi conservati e dei grandi campi nella stessa normalizzazione. Servono un errore unilaterale sommabile, un ingresso $W_J$ con margine e copertura dei cutoff sulle tre geometrie. Per il primo test fisserei blocchi $2^3$, fondi piatti e media covariante per componente: la disuguaglianza di Poincaré intrablocco controlla il modulo Hodge a media zero. Resta da identificare il vincolo Wilson effettivo. RLP3 fornisce controlli sul grosso ai parametri ammessi. [RLP3](../lemma-P-3d/README.md)

Riproduzione dalla radice con un thread. Le verifiche finite usano interi e razionali esatti, con errore di arrotondamento zero.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice timeout 600 .venv/bin/python -B review-uv-twist-bound/check.py
```

[Script](check.py) · [Output](output.txt)

## English version

# RUVT — Referee report on UV twist bounds

**Verdict. Correct with corrections as a research program. U remains open.** GPT review. The deductions below are proved under the stated assumptions. [Source audit and proof details](verifiche.md#english-version)

- **U and sign.** If every $F_k\le459/140000=0.0459/14$, then $p_0\ge e^{-459/140000}$ and $W\le0.0459$, since the weights sum to 14. With N on the same pair, $\Delta\le0.0499<1/20$. The erratum reports $0.045904$ using the rounded per-torus thresholds. Twist suppression goes in the opposite direction from U. [Nucleus, erratum and §1](../nucleus-twist/README.md) · [Scale, §3](../scale-question/README.md)
- **Flat background.** The commutator of $i\sigma_1,i\sigma_2$ is $-I$ on the stack. Away from the stack the factors cancel. On the $3^3$ torus the script finds exactly three $-I$ plaquettes for a single twist and six for a double twist. $B_pU_p=I$ everywhere and the minimum signed action is zero in both sectors. The cost of a curved Abelian background therefore fails as a lower bound on the action.
- **[D].** The Hilbert–Schmidt identity at time $2s$, the doubling bound for $q$ with the purity factor, and $F^{SU(2)}\le F^{\mathbb Z_2}$ with the same Wilson normalization all hold. The doubling bound alone permits $q(2t)>q(t)$. Short traces agree for flat **adjoint** adjacency. On $3^3$ they differ already at $m=3$ (486 periodic, 54 twisted). The massive adjacency determinant leaves the constraint, gauge and slow modes to be treated.
- **[C], holonomy window.** Fix a time reflection and a gauge-invariant event $G$ measurable in a half-torus, for example on a smoothed winding spatial holonomy with interior support. First lemma, on cubes $x=N/\beta\le x_0$: construct $G$ and prove uniformly that $\mathbb P_0(G)\le Cx$ and $\mathbb P_k(G^c),\mathbb P_k((\theta G)^c)\le\eta<1/2$. Cauchy–Schwarz and the union bound give $r_k\le Cx/(1-2\eta)$. Twisted localization and periodic anti-concentration must be proved for the same event. This target bounds $F_k$ from below.
- **[C], RG.** First target for U: at a fixed blocking factor, construct a representation of the **actual constrained** Gaussian Hessian with common rank, range $R$, spectrum in $[c,C]$ in lattice units with uniform $c>0$, and local conjugacy on contractible supports. That would give an exponentially small determinant-ratio remainder. The full step also requires comparing Jacobians, retained modes and large fields with a common normalization. A summable one-sided error, an entry value $W_J$ with slack, and cutoff coverage for the three geometries are needed. For the first test I would fix $2^3$ blocks, flat backgrounds and covariant component averages. The block Poincaré inequality controls the mean-zero Hodge operator. The actual Wilson constraint still needs to be identified. RLP3 gives checks on the coarse side at the admitted parameters. [RLP3](../lemma-P-3d/README.md)

Run from the root with one thread. The finite checks use exact integers and rationals, with zero rounding error.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice timeout 600 .venv/bin/python -B review-uv-twist-bound/check.py
```

[Script](check.py) · [Output](output.txt)
