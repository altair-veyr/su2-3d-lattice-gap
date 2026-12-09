"""Produce the final report from the completed workstation logs (no numerics)."""
import json,math,re
from pathlib import Path
p=Path(__file__).resolve().parent
base={};rows={};floor={}
for line in (p/'run-double.log').read_text().splitlines():
 if line.startswith('{"sector"'):
  v=json.loads(line);rows[v['sector']]=v
 if line.startswith('{"beta"'):
  v=json.loads(line);base[v['beta']]=v
  corr=sum(4*r['trH2Y']+2*r['trY2_bound'] for r in rows.values())
  floor[v['beta']]=8*math.log(v['finite']+corr)-v['large_lo'];rows={}
ref={}
for line in (p/'refine-double.log').read_text().splitlines():
 if '"delta4_refined_hi_double"' in line:
  v=json.loads(line);ref[v['beta']]=v
assert set(base)==set(ref)=={1.5,1.75,2.}
for f in ('run-double.time','refine-double.time'):
 assert 'Exit status: 0' in (p/f).read_text(),f
prior={1.5:.03419540987,1.75:1.044632624,2.:21.41126357}
summary=[dict(delta3_double=prior[b],**ref[b],row_only_diagnostic=floor[b]) for b in sorted(base)]
(p/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
table='\n'.join(f"| {b:.2f} | {prior[b]:.10g} | {base[b]['delta4_hi_double']:.10g} | **{ref[b]['delta4_refined_hi_double']:.10g}** | Double; nessuna soglia | Non avviati | {base[b]['seconds']:.1f} + {ref[b]['seconds']:.1f} |" for b in sorted(base))
costs=[]
for filename,label in [('run-double.time','scansione diretta'),('refine-double.time','affinamento cubico')]:
 txt=(p/filename).read_text()
 elapsed=re.search(r'Elapsed.*?:\s+([^\n]+)',txt).group(1)
 rss=int(re.search(r'Maximum resident set size \(kbytes\):\s+(\d+)',txt).group(1))
 costs.append(f'- {label}: **{elapsed}**, massimo RSS di un processo **{rss/1048576:.3f} GiB**.')
report=f'''# L4 — seme SU(2) 3D con coda strand

27 novembre 2026. **Il seme L=4 provato non migliora il record L=3**:
nessuno dei tre maggioranti double raggiunge δ_s≈0.010257, 0.031 o 0.050.
Non sono stati avviati intervalli, perché manca il margine già in double.
Questa è una conclusione sul maggiorante e sul P/gusci scelti, non sull'assenza del gap.

| β | Δ_hi(3), nuova coda T4 | Δ_hi(4), quarto momento diretto | Δ_hi(4), migliore dopo coda cubica | Stato L4 | Intervalli L4 | Costi per β, s (diretta + affinamento) |
|---:|---:|---:|---:|---|---|---:|
{table}

I costi per β escludono il preprocessing comune dell'affinamento (circa 2–3 minuti).
I valori L=3 provengono da [T4](../../results/T4-su2-tail.md), con link corretto
alla relazione di progetto: [results/T4-su2-tail.md](../../../results/T4-su2-tail.md).
A β=1.5 quel lavoro dà anche l'estremo a intervalli 0.03419510773080,
che passa 0.050 sotto le ipotesi numeriche dichiarate nel relativo README.
Il record rimane quindi L=3, β=1.5, soglia 0.050.

## Metodo e perimetro

Fetta 4×4, 32 link; P=(285,52,52,0); Q1 è l'intero complemento a E=8,
con dimensioni (64,232,232,280), e Q2 parte da E=10 in tutti i settori.
Per il vuoto si mantengono i gusci E=8,10; le altre righe sommano E=8.
L'enumerazione fino a E=14 contiene 220149 configurazioni di etichette valide,
dopo 41588661 candidati; le molteplicità dei singoletti sono contabilizzate a parte.
Le chiavi strand sono 1364 al β di lavoro e 587 a 2β nella scansione completa;
l'affinamento usa solo Q1 (625 e 12 chiavi rispettivamente, se non già in cache).

A L=4 serve Tr B⁴ e al denominatore Tr B₈⁸: non si riutilizza la traccia
cubica come se fosse Z₄. La disuguaglianza a blocchi per il momento quarto,
il trasferimento elettrico 6561×6561 e il minorante Rayleigh sulla fetta 8×8
sono descritti nel [README](README.md). Il quoziente 8×8 usa i prodotti di
plaquette fino a K=4, dischi e stati s di T2; il blocco più grande ha 423152 stati,
ma il calcolo è ridotto per orbite e tipi di incidenza, senza matrice densa su tutti gli stati.

La stima diretta conserva ALT di ordine 4 sul solo Q2. L'affinamento calcola
la nuova coda cubica di T4 su Q1/Q2 e usa Tr C⁴≤(Tr C³)⁴ᐟ³, prendendo
il minimo col limite diretto. Evita la grande coda spin elettrica a t=2 del
primo percorso; il residuo elettrico t=3 è valutato direttamente.
La normalizzazione usa il volume 64 e il denominatore usa la potenza 8.

## Perché fallisce il test

A β=1.5, Tr H_hi⁴=1.5440244203065 e la correzione affinata vale
{ref[1.5]['correction']:.12g}; il minorante log Z₈ è 3.4905894574040.
La parte finita da sola darebbe −0.0154513, senza costituire un limite sul Δ completo.
**Azzerando artificialmente tutti i termini dipendenti da Tr C⁴ nel maggiorante**,
ma mantenendo 4 Tr(H²Y)+2 Tr(Y²) già stimati, rimarrebbe
**{floor[1.5]:.10g}>0.050**. Non basta dunque migliorare soltanto il momento ALT:
servono anche stime più strette delle perdite dalle righe di P e/o un P migliore.
Questo numero diagnostico non è un minorante di Δ.

## Risorse e verifiche

Preventivo prima della scansione: **<10 GB e 0.5–2 ore**, quindi entro 60 GB / 4 ore.
Una matrice elettrica occupa 344373768 byte; la parte principale ne usa due,
con ulteriori temporanei. Il sondaggio geometrico stimava 71 s per E≤14
(136–149 s nelle prove successive sulla macchina condivisa); 24 contrazioni
lunghe del solo P a β=2 richiedevano 0.98 s con 12 processi.

{chr(10).join(costs)}
- RSS aggregata campionata durante i pool della scansione: fino a circa **4.77 GiB**;
  somma conservativa che conta più volte le pagine condivise, non misura continua del picco.
- Tutti i calcoli non banali sulla workstation, `nice -n 5`, 12 worker strand con BLAS a 1 thread,
  oppure 12 thread OpenMP nel kernel elettrico; i due gruppi non calcolano contemporaneamente.
- Nessun pacchetto installato, nessun servizio modificato, nessun commit.
- [Verifiche](validation.log): identità a blocchi e maggiorante su 40 matrici positive;
  confronto indipendente di tutte le entrate elettriche q=2 (errore 2.8·10⁻¹⁷);
  301 elementi strand contro formule note (errore massimo 1.8·10⁻¹⁵),
  60 confronti Cauchy–Schwarz superati. Le prove includono il passaggio cubico→quarto.

## Limiti e artefatti

I numeri sono **maggioranti esplorativi double**, non intervalli certificati.
Le formule strand, i maggioranti degli stati astratti e le stime delle code
magnetiche ereditano i limiti di T4/T2. Il wrapper strand restituisce il valore
centrale; il kernel elettrico e la sottrazione del residuo usano inflazione relativa
2·10⁻¹², senza una prova qui degli arrotondamenti diretti. Non è stato implementato
il percorso a intervalli L4, non essendo emerso alcun β con margine utile.
Non è stata esplorata ogni possibile scelta di P o dei gusci.

Codice e comandi: [README.md](README.md), [run_l4.py](run_l4.py),
[refine_l4.py](refine_l4.py), [electric4.cpp](electric4.cpp),
[strands4.py](strands4.py), [double8.py](double8.py).
Log: [scansione](run-double.log), [affinamento](refine-double.log),
[stima geometrica](feasibility.log), [sondaggio strand](probe-engine.log).
Dati riassunti: [summary.json](summary.json); costi completi: [diretta](run-double.time),
[affinamento](refine-double.time). Le copie locali e workstation dei moduli ereditati
coincidono negli [hash](upstream.sha256); tutti i file nuovi sono in `su2-tail/L4/`.
'''
# Only the project-root relation is valid from this directory.
report=report.replace('da [T4](../../results/T4-su2-tail.md), con link corretto\nalla relazione di progetto: [results/T4-su2-tail.md](../../../results/T4-su2-tail.md).','da [T4](../../../results/T4-su2-tail.md).')
(p/'results.md').write_text(report)
