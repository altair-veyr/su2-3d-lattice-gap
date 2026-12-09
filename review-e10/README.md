# RE10 · Ricontrollo indipendente della sezione E10 (β = 1,75 e 1,80) (RE10 · Independent recheck of section E10 (β = 1.75 and 1.80))
*English version below: [English version](#english-version)*

Review del 2/12/2026. Oggetto: sezione `E10` di `certify-ff/README.md` (md5
`22304a0f…`) e i log `assemble-e10.log` (`13c04b80…`), `temple-e10.log`
(`4b3cd933…`), `refined-temple-e10.log` (`85844fe4…`), `validate-e10.log`
(`840fa744…`), `purity-parallel-1.8-e10.log` (`b4b0817c…`), più
`validate-purity-e10.log` (`123b7fab…`) e `rayleigh-e10.log` (`17c1a595…`).

**Esito in una frase.** Le tre voci richieste sono **riprodotte**: i due
maggioranti FF (0,026726834 a 1,75 e 0,049414318 a 1,80) sono ricostruiti
entro la finestra di arrotondamento dei log, il margine +0,000585682 su 0,050
a 1,80 è confermato, gli intervalli E10 sono contenuti in quelli CFB/CFF4 su
tutti e cinque i β, e i conteggi 208/336/505 e 508 sono riprodotti da un
enumeratore scritto da zero. **Nessun errore di formula, verso di
arrotondamento o aritmetica trovato.** Il punto debole non è il calcolo ma
l'informazione: a 1,80 il margine vale 0,000586, cioè 586 unità dell'ultima
cifra stampata, e dipende quasi interamente da un solo ingresso.

## 1. Ricalcolo del maggiorante FF

Valutatore: `review-cfb/ff_referee.py`, già mio, riusato senza modifiche
(mappa stretta in `fractions.Fraction`, `exp`/`log` per serie con resto,
quantizzazione a 45 decimali verso l'esterno, autocontrollo contro `decimal`).
Script: `ff_e10.py`. Gli ingressi sono i `FF inputs upper` stampati nei log,
cioè valori **arrotondati per eccesso a 9 decimali**: il valore interno di
ciascuno sta in `[stampato − 10⁻⁹, stampato]` e, per monotonia della mappa,
il maggiorante interno sta nella finestra `[FF(stampati − 10⁻⁹), FF(stampati)]`.

| β | variante | tabella README | ricalcolo (12 dec.) | Δ (unità 10⁻⁹) | finestra 9 dp | verdetto |
|---:|---|---:|---:|---:|---|---|
| 1,75 | Rayleigh | 0,026726834 | 0,026726839596 | +5,60 | [0,026726830; 0,026726840] | riprodotto |
| 1,80 | Coda E12 e leve | 0,049414318 | 0,049414320446 | +2,45 | [0,049414310; 0,049414321] | riprodotto |

Il valore di tabella cade nella finestra in entrambi i casi: è uno degli
arrotondamenti a 9 cifre compatibili con i log. La nona cifra **non è
decidibile** dai log (limite di informazione, non disaccordo). Ho ricontrollato
tutte le 14 righe `TABLE` di `assemble-e10.log` (1,75/1,80/1,85/1,90/2,0, tutte
le varianti): **14 su 14 nella finestra**, incluse le due righe `None` a 2,0,
dove il mio valutatore esce effettivamente dal dominio in `c`.

Controlli collaterali:
- `x̂, ŷ, ẑ, R₂` ricostruiti in modo indipendente dalle righe `Z`/`P` stampate
  coincidono con i `FF inputs upper` entro 1,8·10⁻⁹ (arrotondamento dei `P`).
- `R term upper` e `first v upper` ricalcolati coincidono col log entro 4·10⁻⁹.
- La catena `δ₃ → R₂` (`R = 1/(1−Σδ₃/2) − 1`) riproduce i cinque `R₂`
  stampati entro 8·10⁻¹⁰; la media dei due `mixed` di
  `purity-parallel-1.8-e10.log` dà 0,026282984872041 **esatto** (scarto 5·10⁻¹⁶).
- Replay del bilancio E8/CFF4 a 1,75 dentro `assemble-e10.log`: 0,028139595
  nel log, 0,028139602 ricalcolato, dentro la finestra — coerente con il
  valore pubblicato in CFF4.

### Margine a 1,80 e sua robustezza

`FF = 0,049414320` (internamente ≤ 0,049414321) contro 0,050: margine
**+0,000585680** ricalcolato, +0,000585682 nel README, +0,000585679 nel caso
peggiore della finestra. Segno stabile in tutta la finestra di 11 unità.

Sensibilità locale (derivate della mia mappa, altri ingressi fissi):

| ingresso | dFF/d(ingresso) | azzerandolo FF diventa | budget per 0,050 | variazione ammessa |
|---|---:|---:|---:|---:|
| ẑ | 2,617 | 0,008700 | 0,034499 | +0,65 % |
| R₂ | 7,991 | 0,040717 | 0,001161 | +6,74 % |
| r₃ | 0,0859 | 0,048601 | 0,024984 | +30,8 % |
| x̂, ŷ, r₀, r₁, r₄ | < 10⁻⁶ | invariato | > 0,27 | > 100 % |
| r₂ | 6·10⁻⁵ | 0,049414 | 0,0392 | — |

**L'ingresso che decide il margine è ẑ** (= log(P₄₄₂²/P₄₄₄)): azzerarlo
abbassa FF a 0,0087, e di quel residuo 0,0087 è tutto `8log(1+R₂)` (azzerando
R₂ si torna a 0,040717, cioè si guadagnano 0,008697). Il margine però non è
comodo: in unità di ẑ vale solo **+0,000223** (0,65 % relativo), cioè P₄₄₂ può
salire di +0,011 % o P₄₄₄ scendere di −0,022 % prima di perdere la soglia.
Per 0,031 servirebbe ẑ ≤ 0,025954 (ricalcato 0,025955 con bisezione a 10⁻⁶,
coerente col log): mancano 0,0083 di ẑ, cioè un fattore 1,28 sul rapporto
P₄₄₂/P₄₄₄².

**Solidità rispetto agli ingredienti non ricalcolabili.** `r₀…r₄` non sono
ricostruibili dai log (arrivano dai numeratori carichi delle tracce, non
pubblicati): il log stampa solo i loro estremi superiori. Ho verificato la
coerenza interna `0 ≤ rᵢ ≤ min(1, z_hi,i/p_lo,i − 1)`, soddisfatta in tutte le
righe. Dato che dFF/dr₃ = 0,0859, un errore del 30 % su r₃ (+0,0057)
costerebbe 0,00049 di margine: il margine di 0,000586 **resisterebbe a
malapena** a un errore del 30 % su r₃. Gli altri pesi sono irrilevanti.

## 2. Contenimento degli intervalli e coerenza della coda E12

**Contenimento.** Confronto ogni intervallo E10 con la baseline dichiarata
(CFF4 `CFF4 endpoints` a 1,75; CFB `CFF4+CFF3 Temple` a 1,80–1,90; CFF4 a 2,0
come dice il README). Script `ff_e10.py`, sezione [3].

- 8 righe (4 tori × Z,P) per β × 5 β = **40 righe, 0 violazioni**.
- Su **tutte** le 14 varianti stampate (non solo quelle selezionate): **0
  violazioni**; nessuna variante E10 ha un estremo superiore peggiore della
  baseline.
- Le riduzioni a 1,80: P₄₂₂ sup 1,332604 → 1,332064 (Temple), col minorante
  1,324998 invariato; P₄₄₂ sup 1,749678 → 1,748170; P₄₄₄ inf 2,953064 →
  2,953122 (alzato) e sup 3,061372 → 3,056099. A 1,75 P₄₄₂ sup 1,625823 →
  1,625211.

**Coda raffinata E12.** La formula dichiarata è
`α₁₂ = max{r₁¹⁴, max_{E(s)=12, c(s)=0} d_s}` con `d_s = Π r_{n_e}`.
L'ho ricalcolata in razionale (`tail_e10.py`), con `I_n` per serie a termini
positivi e coda geometrica, e pesi `r_n = I_{n+1}/I_1`.

| β | `max d_s` a E=12 (sup) | configurazione | r₁¹⁴ | α₁₂ ricalcolato | log |
|---:|---:|---|---:|---:|---:|
| 1,75 | 3,085218·10⁻⁶ | (1,1,2,1,1,2,2,2) e 5 permutazioni | 1,920867·10⁻⁶ | 3,085218·10⁻⁶ | — (non calcolata a 1,75) |
| 1,80 | 4,075793·10⁻⁶ | idem | 2,625986·10⁻⁶ | 4,075793·10⁻⁶ | 0,00000407579278 |

Il valore del log coincide col mio alla 14ª cifra. **Coerente con la
formula**: a 1,80 il massimo è realizzato dai pesi, non da `r₁¹⁴` (più piccolo
di un fattore 1,55); il massimo `d_s` ha forma chiusa `r₁⁴r₂⁴` ed è realizzato
da 6 configurazioni, quindi il tetto non dipende da una sola configurazione
fortunata. Controllo anche le altre tre code stampate: `r₁¹⁰`,
`α₁₀ = max{r₁¹², max_{E=10} d_s}` e `r₁¹²` riproducono
0,00010322390030 / 0,00003946373392 / 0,00001646403641 (a 1,75:
0,00008256268732 / 0,00003136292636 / 0,00001259333002). Nota: a E=10 il
massimo è `r₁⁷r₃`, non `r₁¹²`, quindi anche `α₁₀` è fissato dai pesi e vale
3,946·10⁻⁵, non 1,646·10⁻⁵.

**Ipotesi `d_s ≤ r₁^E` usata per la coda.** Ho verificato in razionale che
`β/6 ≤ r₁` (0,292 ≤ 0,391 a 1,75; 0,300 ≤ 0,399 a 1,80), che
`I_{m+1}/I_m ≤ r₁` per `m = 2…20` e che `I_{m+1}/I_m ≤ β/(2(m+1))`, la forma
dichiarata in CFF4: **nessuna violazione**, quindi `r_n ≤ r₁ⁿ` per induzione
fino a n = 20, ben oltre l'uso (n ≤ 14).

## 3. Conteggio indipendente della base neutra (fetta 2×2)

Enumeratore scritto da zero (`basis_count.py`): geometria 2×2 ricostruita,
nessun import da `certify-ff/`. Molteplicità del singoletto a quattro gambe
calcolata in **due modi indipendenti** — intersezione dei due intervalli di
accoppiamento a coppie, e conteggio dei percorsi di fusione sequenziale — con
asserzione di uguaglianza su ogni vertice di ogni configurazione.

| E | carica 0 | 1 | 2 | 3 | totale | config. neutre |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 1 | 1 |
| 2 | 0 | 2 | 2 | 0 | 4 | 0 |
| 4 | 10 | 4 | 4 | 12 | 30 | 10 |
| 6 | 24 | 36 | 36 | 16 | 112 | 24 |
| 8 | 134 | 100 | 100 | 136 | 470 | 83 |
| 10 | **336** | 402 | 402 | 336 | 1476 | **208** |
| ≤ 10 | **505** | 544 | 544 | 500 | 2093 | — |

Riproduce esattamente la tabella E10 del README e i 505 stati neutri
(336 a E = 10). Altri controlli:
- nessuna configurazione con E dispari ammette un singoletto a ogni vertice
  (0 casi fino a E = 11): conferma la parità bipartita usata per dire che le
  energie escluse sono ≥ 12;
- E = 12: **508 configurazioni neutre**, come nel log e nel README;
- stati del trial (E < 8 più le 4 plaquette a spin 2) = **39**, residuo
  `Q₁₀ = 505 − 39 = 466`, come in `temple-e10.log`;
- grafi di parità neutri su 2×4 a E = 6, 8, 10: **24, 50, 24**
  (`graphs_e10.py`), come in `purity-parallel-1.8-e10.log`.

## 4. Coerenza delle leve e delle affermazioni del README

Tutte verificate sui numeri stampati (`checks_e10.py`):
- Temple E10 con `r₁¹²`: 0,051050308 (log e README).
- Solo Rayleigh: 0,051020735 (−0,000029573); solo purezza: 0,050840755
  (−0,000209553). Rapporto **7,09**, coerente con "circa sette volte".
- Solo coda raffinata: 0,049648628; coda + leve: 0,049414318. Guadagno della
  coda −0,001402, il maggiore fra le modifiche successive a E10: confermato.
- Minorante di purezza 0,026214460251713 → 0,026282984872041: confermato
  (media dei due `mixed` paralleli). P₄₄₂ sup scende a 1,748622190.
- ẑ ≤ 0,034276291 con tutti gli aggiornamenti: confermato (0,034276292 dai P).
- A 2,0: ẑ ≤ 0,197904618 porta `c` fuori dominio (v_c = 2,68 ricalcolato) e
  `8log(1+R₂)` ≤ 0,093258629: confermato.

## 5. Cosa non è verificato

- **I kernel ereditati.** Non ho rieseguito `strands.py`, il kernel elettrico
  `electric.so` (assente in questo checkout: `basis-e10.py` non parte), né le
  contrazioni a raggi. Restano sotto le ipotesi CFF4 (BLAS binary64 ordinario,
  niente Strassen, FE_UPWARD, identità twist–traccia SU(2)). La mia review è
  numerica e di identità algebrica, non una riverifica dei kernel.
- **I pesi `r₀…r₄`**: solo estremi superiori, non ricostruibili. La sensibilità
  è misurata, non certificata.
- **La nona cifra** dei due FF: non decidibile con ingressi a 9 decimali.
- **L'aritmetica interna** di `assemble-e10.py` (intervalli a 48 decimali):
  ho ricontrollato i valori stampati, non la propagazione interna.
- `purity-1.8-e10.log` (run seriale) non è nel checkout; il controllo
  seriale/parallelo è solo quello di `validate-purity-e10.log` (16 elementi
  per twist), che ho letto ma non posso rieseguire.

## 6. Giudizio per voce

| voce | verdetto | scarto | causa |
|---|---|---|---|
| FF a 1,75 = 0,026726834 | **riprodotto** | +5,6·10⁻⁹ (finestra 10 unità) | arrotondamento ingressi a 9 dp |
| FF a 1,80 = 0,049414318 | **riprodotto** | +2,4·10⁻⁹ (finestra 11 unità) | arrotondamento ingressi a 9 dp |
| margine +0,000585682 a 1,80 | **riprodotto** | +0,000585680 ricalc.; caso peggiore +0,000585679 | arrotondamento; segno stabile |
| contenimento E10 ⊂ CFB/CFF4 | **riprodotto** | 40 righe + 14 varianti, 0 violazioni | — |
| coda α₁₂ = 0,00000407579278 | **riprodotto** | 14ª cifra identica | — |
| conteggi 208 / 336 / 505 / 508 | **riprodotto** | esatto | — |

**Riserva da segnalare al coordinatore.** Il margine a 1,80 su 0,050 è
positivo ma sottile in termini fisici: 0,000586 su 0,050 (1,2 %), che in unità
di ẑ è 0,000223 (0,65 %), e il 30 % di errore su r₃ lo consumerebbe quasi
tutto. Il certificato **regge** come dichiarato ("certificato con ipotesi"),
ma è il punto più fragile della griglia e va tenuto presente se in futuro
cambiano i numeratori carichi delle tracce.

## File

- `ff_e10.py` / `.log` — ricontrollo FF, margini, robustezza, contenimento.
- `robust_e10.py` / `.log` — margine in ẑ, traduzione su P₄₂₂/P₄₄₂/P₄₄₄, budget.
- `tail_e10.py` / `.log` — code di Bessel e α₁₀/α₁₂ in razionale.
- `basis_count.py` / `.log` — enumeratore indipendente della base neutra.
- `graphs_e10.py` / `.log` — grafi di parità neutri su 2×4.
- `checks_e10.py` / `.log` — coerenza interna delle leve e delle tabelle.

Riproduzione (locale, un thread, nessuna installazione):
`.venv/bin/python review-e10/ff_e10.py` e gli altri cinque script.
Tempi **numerici** misurati: `tail_e10.py` 24 s, `ff_e10.py` 20 s,
`robust_e10.py` 15 s, gli altri < 0,3 s; picco RSS ≤ 15 MiB.
Tutto deterministico su due esecuzioni.

---

## English version

# RE10 · Independent re-check of section E10 (β = 1.75 and 1.80)

Review of 2/12/2026. Subject: section `E10` of `certify-ff/README.md` (md5
`22304a0f…`) and the logs `assemble-e10.log` (`13c04b80…`), `temple-e10.log`
(`4b3cd933…`), `refined-temple-e10.log` (`85844fe4…`), `validate-e10.log`
(`840fa744…`), `purity-parallel-1.8-e10.log` (`b4b0817c…`), plus
`validate-purity-e10.log` (`123b7fab…`) and `rayleigh-e10.log` (`17c1a595…`).

**Outcome in one sentence.** The three requested items are **reproduced**: the two
FF upper bounds (0.026726834 at 1.75 and 0.049414318 at 1.80) are reconstructed
within the rounding window of the logs, the margin +0.000585682 on 0.050
at 1.80 is confirmed, the E10 intervals are contained in the CFB/CFF4 ones
at all five β, and the counts 208/336/505 and 508 are reproduced by an
enumerator written from scratch. **No formula, rounding-direction or
arithmetic error found.** The weak point is not the computation but
the information: at 1.80 the margin is 0.000586, i.e. 586 units of the last
printed digit, and it depends almost entirely on a single input.

## 1. Recalculation of the FF upper bound

Evaluator: `review-cfb/ff_referee.py`, already mine, reused without modifications
(tight map in `fractions.Fraction`, `exp`/`log` by series with remainder,
quantization to 45 decimals outward, self-check against `decimal`).
Script: `ff_e10.py`. The inputs are the `FF inputs upper` printed in the logs,
i.e. values **rounded up to 9 decimals**: the internal value of
each lies in `[printed − 10⁻⁹, printed]` and, by monotonicity of the map,
the internal upper bound lies in the window `[FF(printed − 10⁻⁹), FF(printed)]`.

| β | variant | README table | recalculation (12 dec.) | Δ (units 10⁻⁹) | 9 dp window | verdict |
|---:|---|---:|---:|---:|---|---|
| 1.75 | Rayleigh | 0.026726834 | 0.026726839596 | +5.60 | [0.026726830; 0.026726840] | reproduced |
| 1.80 | E12 tail and levers | 0.049414318 | 0.049414320446 | +2.45 | [0.049414310; 0.049414321] | reproduced |

The table value falls in the window in both cases: it is one of the
9-digit roundings compatible with the logs. The ninth digit **is not
decidable** from the logs (an information limit, not a disagreement). I re-checked
all 14 `TABLE` rows of `assemble-e10.log` (1.75/1.80/1.85/1.90/2.0, all
the variants): **14 out of 14 in the window**, including the two `None` rows at 2.0,
where my evaluator does indeed leave the domain in `c`.

Side checks:
- `x̂, ŷ, ẑ, R₂` reconstructed independently from the printed `Z`/`P` rows
  agree with the `FF inputs upper` within 1.8·10⁻⁹ (rounding of the `P`).
- `R term upper` and `first v upper` recalculated agree with the log within 4·10⁻⁹.
- The chain `δ₃ → R₂` (`R = 1/(1−Σδ₃/2) − 1`) reproduces the five printed `R₂`
  within 8·10⁻¹⁰; the average of the two `mixed` of
  `purity-parallel-1.8-e10.log` gives 0.026282984872041 **exactly** (discrepancy 5·10⁻¹⁶).
- Replay of the E8/CFF4 budget at 1.75 inside `assemble-e10.log`: 0.028139595
  in the log, 0.028139602 recalculated, inside the window — consistent with the
  value published in CFF4.

### Margin at 1.80 and its robustness

`FF = 0.049414320` (internally ≤ 0.049414321) against 0.050: margin
**+0.000585680** recalculated, +0.000585682 in the README, +0.000585679 in the worst
case of the window. Stable sign throughout the 11-unit window.

Local sensitivity (derivatives of my map, other inputs fixed):

| input | dFF/d(input) | zeroing it makes FF | budget for 0.050 | allowed variation |
|---|---:|---:|---:|---:|
| ẑ | 2.617 | 0.008700 | 0.034499 | +0.65 % |
| R₂ | 7.991 | 0.040717 | 0.001161 | +6.74 % |
| r₃ | 0.0859 | 0.048601 | 0.024984 | +30.8 % |
| x̂, ŷ, r₀, r₁, r₄ | < 10⁻⁶ | unchanged | > 0.27 | > 100 % |
| r₂ | 6·10⁻⁵ | 0.049414 | 0.0392 | — |

**The input that decides the margin is ẑ** (= log(P₄₄₂²/P₄₄₄)): zeroing it
lowers FF to 0.0087, and of that residual 0.0087 all is `8log(1+R₂)` (zeroing
R₂ brings it back to 0.040717, i.e. one gains 0.008697). The margin, however, is not
comfortable: in units of ẑ it is only **+0.000223** (0.65 % relative), i.e. P₄₄₂ can
rise by +0.011 % or P₄₄₄ fall by −0.022 % before losing the threshold.
For 0.031 one would need ẑ ≤ 0.025954 (recalculated 0.025955 by bisection at 10⁻⁶,
consistent with the log): 0.0083 of ẑ is missing, i.e. a factor 1.28 on the ratio
P₄₄₂/P₄₄₄².

**Robustness with respect to the non-recalculable ingredients.** `r₀…r₄` cannot be
reconstructed from the logs (they come from the loaded numerators of the traces, not
published): the log prints only their upper ends. I checked the
internal consistency `0 ≤ rᵢ ≤ min(1, z_hi,i/p_lo,i − 1)`, satisfied in all the
rows. Since dFF/dr₃ = 0.0859, a 30 % error on r₃ (+0.0057)
would cost 0.00049 of margin: the margin of 0.000586 **would barely
survive** a 30 % error on r₃. The other weights are irrelevant.

## 2. Containment of the intervals and consistency of the E12 tail

**Containment.** I compare every E10 interval with the declared baseline
(CFF4 `CFF4 endpoints` at 1.75; CFB `CFF4+CFF3 Temple` at 1.80–1.90; CFF4 at 2.0
as the README says). Script `ff_e10.py`, section [3].

- 8 rows (4 tori × Z,P) per β × 5 β = **40 rows, 0 violations**.
- On **all** 14 printed variants (not only the selected ones): **0
  violations**; no E10 variant has an upper end worse than the
  baseline.
- The reductions at 1.80: P₄₂₂ sup 1.332604 → 1.332064 (Temple), with the lower bound
  1.324998 unchanged; P₄₄₂ sup 1.749678 → 1.748170; P₄₄₄ inf 2.953064 →
  2.953122 (raised) and sup 3.061372 → 3.056099. At 1.75 P₄₄₂ sup 1.625823 →
  1.625211.

**Refined E12 tail.** The declared formula is
`α₁₂ = max{r₁¹⁴, max_{E(s)=12, c(s)=0} d_s}` with `d_s = Π r_{n_e}`.
I recalculated it in rational arithmetic (`tail_e10.py`), with `I_n` by series with
positive terms and geometric tail, and weights `r_n = I_{n+1}/I_1`.

| β | `max d_s` at E=12 (sup) | configuration | r₁¹⁴ | α₁₂ recalculated | log |
|---:|---:|---|---:|---:|---:|
| 1.75 | 3.085218·10⁻⁶ | (1,1,2,1,1,2,2,2) and 5 permutations | 1.920867·10⁻⁶ | 3.085218·10⁻⁶ | — (not computed at 1.75) |
| 1.80 | 4.075793·10⁻⁶ | idem | 2.625986·10⁻⁶ | 4.075793·10⁻⁶ | 0.00000407579278 |

The log value coincides with mine at the 14th digit. **Consistent with the
formula**: at 1.80 the maximum is realised by the weights, not by `r₁¹⁴` (smaller
by a factor 1.55); the maximum `d_s` has closed form `r₁⁴r₂⁴` and is realised
by 6 configurations, so the ceiling does not depend on a single lucky
configuration. I also check the other three printed tails: `r₁¹⁰`,
`α₁₀ = max{r₁¹², max_{E=10} d_s}` and `r₁¹²` reproduce
0.00010322390030 / 0.00003946373392 / 0.00001646403641 (at 1.75:
0.00008256268732 / 0.00003136292636 / 0.00001259333002). Note: at E=10 the
maximum is `r₁⁷r₃`, not `r₁¹²`, hence also `α₁₀` is fixed by the weights and equals
3.946·10⁻⁵, not 1.646·10⁻⁵.

**Hypothesis `d_s ≤ r₁^E` used for the tail.** I verified in rational arithmetic that
`β/6 ≤ r₁` (0.292 ≤ 0.391 at 1.75; 0.300 ≤ 0.399 at 1.80), that
`I_{m+1}/I_m ≤ r₁` for `m = 2…20` and that `I_{m+1}/I_m ≤ β/(2(m+1))`, the form
declared in CFF4: **no violation**, hence `r_n ≤ r₁ⁿ` by induction
up to n = 20, well beyond the use (n ≤ 14).

## 3. Independent count of the neutral basis (2×2 slice)

Enumerator written from scratch (`basis_count.py`): 2×2 geometry reconstructed,
no import from `certify-ff/`. The multiplicity of the four-leg singlet
computed in **two independent ways** — intersection of the two pairwise
coupling intervals, and counting of sequential fusion paths — with an
equality assertion at every vertex of every configuration.

| E | charge 0 | 1 | 2 | 3 | total | neutral configs |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 1 | 1 |
| 2 | 0 | 2 | 2 | 0 | 4 | 0 |
| 4 | 10 | 4 | 4 | 12 | 30 | 10 |
| 6 | 24 | 36 | 36 | 16 | 112 | 24 |
| 8 | 134 | 100 | 100 | 136 | 470 | 83 |
| 10 | **336** | 402 | 402 | 336 | 1476 | **208** |
| ≤ 10 | **505** | 544 | 544 | 500 | 2093 | — |

It reproduces exactly the E10 table of the README and the 505 neutral
states (336 at E = 10). Other checks:
- no configuration with odd E admits a singlet at every vertex
  (0 cases up to E = 11): this confirms the bipartite parity used to say that the
  excluded energies are ≥ 12;
- E = 12: **508 neutral configurations**, as in the log and in the README;
- trial states (E < 8 plus the 4 spin-2 plaquettes) = **39**, residual
  `Q₁₀ = 505 − 39 = 466`, as in `temple-e10.log`;
- neutral parity graphs on 2×4 at E = 6, 8, 10: **24, 50, 24**
  (`graphs_e10.py`), as in `purity-parallel-1.8-e10.log`.

## 4. Consistency of the levers and of the README statements

All verified on the printed numbers (`checks_e10.py`):
- Temple E10 with `r₁¹²`: 0.051050308 (log and README).
- Rayleigh only: 0.051020735 (−0.000029573); purity only: 0.050840755
  (−0.000209553). Ratio **7.09**, consistent with "about seven times".
- Refined tail only: 0.049648628; tail + levers: 0.049414318. Gain of the
  tail −0.001402, the largest among the changes subsequent to E10: confirmed.
- Purity lower bound 0.026214460251713 → 0.026282984872041: confirmed
  (average of the two parallel `mixed`). P₄₄₂ sup drops to 1.748622190.
- ẑ ≤ 0.034276291 with all the updates: confirmed (0.034276292 from the P).
- At 2.0: ẑ ≤ 0.197904618 takes `c` outside the domain (v_c = 2.68 recalculated) and
  `8log(1+R₂)` ≤ 0.093258629: confirmed.

## 5. What is not verified

- **The inherited kernels.** I did not re-run `strands.py`, the electric kernel
  `electric.so` (absent in this checkout: `basis-e10.py` does not start), nor the
  ray contractions. They remain under the CFF4 hypotheses (ordinary BLAS binary64,
  no Strassen, FE_UPWARD, SU(2) twist–trace identity). My review is
  numerical and of algebraic identity, not a re-verification of the kernels.
- **The weights `r₀…r₄`**: upper ends only, not reconstructable. The sensitivity
  is measured, not certified.
- **The ninth digit** of the two FF: not decidable with inputs at 9 decimals.
- **The internal arithmetic** of `assemble-e10.py` (48-decimal intervals):
  I re-checked the printed values, not the internal propagation.
- `purity-1.8-e10.log` (serial run) is not in the checkout; the serial/parallel check
  is only the one of `validate-purity-e10.log` (16 elements
  per twist), which I read but cannot re-run.

## 6. Judgement per item

| item | verdict | discrepancy | cause |
|---|---|---|---|
| FF at 1.75 = 0.026726834 | **reproduced** | +5.6·10⁻⁹ (10-unit window) | rounding of inputs to 9 dp |
| FF at 1.80 = 0.049414318 | **reproduced** | +2.4·10⁻⁹ (11-unit window) | rounding of inputs to 9 dp |
| margin +0.000585682 at 1.80 | **reproduced** | +0.000585680 recalc.; worst case +0.000585679 | rounding; stable sign |
| containment E10 ⊂ CFB/CFF4 | **reproduced** | 40 rows + 14 variants, 0 violations | — |
| tail α₁₂ = 0.00000407579278 | **reproduced** | 14th digit identical | — |
| counts 208 / 336 / 505 / 508 | **reproduced** | exact | — |

**Reservation to report to the coordinator.** The margin at 1.80 on 0.050 is
positive but thin in physical terms: 0.000586 on 0.050 (1.2 %), which in units
of ẑ is 0.000223 (0.65 %), and the 30 % error on r₃ would consume almost all of it.
The certificate **holds** as declared ("certified with hypotheses"),
but it is the most fragile point of the grid and must be kept in mind if in the future
the loaded numerators of the traces change.

## Files

- `ff_e10.py` / `.log` — FF re-check, margins, robustness, containment.
- `robust_e10.py` / `.log` — margin in ẑ, translation to P₄₂₂/P₄₄₂/P₄₄₄, budget.
- `tail_e10.py` / `.log` — Bessel tails and α₁₀/α₁₂ in rational arithmetic.
- `basis_count.py` / `.log` — independent enumerator of the neutral basis.
- `graphs_e10.py` / `.log` — neutral parity graphs on 2×4.
- `checks_e10.py` / `.log` — internal consistency of the levers and of the tables.

Reproduction (local, one thread, no installation):
`.venv/bin/python review-e10/ff_e10.py` and the other five scripts.
Measured **numerical** times: `tail_e10.py` 24 s, `ff_e10.py` 20 s,
`robust_e10.py` 15 s, the others < 0.3 s; peak RSS ≤ 15 MiB.
Everything deterministic over two runs.
