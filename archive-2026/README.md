# Archivio riproducibile per `paper-2026/paper.tex` / Reproducible archive for the paper

*English version below: [English version](#english-version)*

Preparato il 5 dicembre 2026 (Claude Sonnet 5.5, compito `prompts/ARCH-archivio-sonnet.md`). Ho scritto solo in `archive-2026/`;
nessun commit, nessuna installazione, nessun caricamento o pubblicazione esterna, workstation non contattata.

## Che cosa contiene
Un **manifesto di impronte SHA-256** di 599 file (5,9 MB) che bastano a un revisore per rifare i controlli dell'articolo
(gap e unicità per SU(2) 3D su β ∈ [1,50; 1,80]) e per verificare che i file non siano cambiati.

| File | Contenuto |
|---|---|
| `MANIFEST.sha256` | SHA-256 di ogni file incluso (percorsi relativi alla radice `mass_gap_YM/`) |
| `MANIFEST.md` | a che serve ogni gruppo di file, quale enunciato sostiene, inventario di ciò che manca |
| `ENVIRONMENT.md` | versioni di Python, numpy, scipy, gcc, Lean/Mathlib, SO, BLAS sul portatile; ciò che non si può ricostruire per la workstation |
| `REPRODUCE.md` (inglese) | comandi per rifare ogni verifica, con l'esito atteso (già osservato) |
| `MISSING_LOCAL.txt` | file che esistono solo nel backup della workstation o sulla workstation (non recuperati) |
| `LICENSE-PROPOSAL.md` | proposta di licenza (MIT per il codice, CC BY 4.0 per dati e testo) e materiali di terzi da escludere |
| `list_files.sh`, `gen_manifest.sh`, `make_archive.sh` | regole di inclusione; rigenera il manifesto; crea il tar.gz deterministico (`--list` = prova a secco, `--build` = scrive il file; **non carica nulla**) |

## Stato e limiti (senza esagerare)
- **Verificato ora sul portatile (5 dic 2026), byte per byte contro i log archiviati:** `rebuild_all.py` (23 celle di [1,60; 1,80]:
  3/16/23 superano δ_s/0,031/0,050; 98 s), `ff-opus-replay.py` (408 mappe), `recompute.py` (costanti del §4), `bh_constants.py`
  («FAILED: none»), `lemma_v.py`, `rlv_check.py`, `review-lemma-M/replay.py`; inoltre `lemma-u1` (compilazione di `count_cuts.cpp` + certificato razionale)
  e la compilazione in Lean di `SpectralV.lean`. Le 14 impronte dell'Appendice C del paper coincidono tutte.
- **Non rifatto qui:** controlli esatti di `insertion-proof/` (minuti), test di `seed-reimpl/` (fino a 1 h), ricostruzione di `lemma-M`, `lake build` completo.
- **Non ricostruibile:** i calcoli pesanti (nuclei CFF4/CFB/E10, Temple, purezza, Rayleigh, tracce del Lemma M) sono stati fatti sulla workstation; versioni
  software e librerie BLAS di quella macchina non sono registrate, e parecchi log di fase sono solo lì (`MISSING_LOCAL.txt`). Il Livello 2 di `REPRODUCE.md`
  rigenera i dati ma non è garantito identico bit per bit.
- Le revisioni sono solo di modelli; nessuna revisione umana. L'archivio non verifica la correttezza dei nuclei, solo la coerenza dei certificati razionali/intervallari.
- **Anomalie segnalate** (non corrette, cartelle di sola lettura): `review-sa-bh-gpt/verify.out` è vuoto; vedi `MANIFEST.md` §4.
- Il deposito (per esempio Zenodo) e la licenza spettano al committente.

## Uso rapido
```bash
cd mass_gap_YM && sha256sum -c --quiet archive-2026/MANIFEST.sha256 && echo OK
archive-2026/make_archive.sh --list          # prova a secco
archive-2026/make_archive.sh --build         # crea archive-2026/out/mass_gap_YM-archive.tar.gz (~5 MB)
```

---

## English version

Prepared on 5 Dec 2026 (Claude Sonnet 5.5, task `prompts/ARCH-archivio-sonnet.md`). I wrote only in `archive-2026/`; no commit, no
installation, no external upload or publication, the workstation was not contacted.

### Contents
A **SHA-256 manifest** of 599 files (5.9 MB) sufficient for a referee to redo the checks of the paper (gap and uniqueness for 3D SU(2)
on β ∈ [1.50, 1.80]) and to verify that files are unchanged.

| File | Content |
|---|---|
| `MANIFEST.sha256` | SHA-256 of every included file (paths relative to the root `mass_gap_YM/`) |
| `MANIFEST.md` | purpose of each group of files, statement supported, inventory of what is missing |
| `ENVIRONMENT.md` | versions of Python, numpy, scipy, gcc, Lean/Mathlib, OS, BLAS on the laptop; what cannot be reconstructed for the workstation |
| `REPRODUCE.md` (English) | commands to redo each verification, with expected (already observed) outcome |
| `MISSING_LOCAL.txt` | files that exist only in the workstation backup or on the workstation (not retrieved) |
| `LICENSE-PROPOSAL.md` | licence proposal (MIT for code, CC BY 4.0 for data and text) and third-party material to exclude |
| `list_files.sh`, `gen_manifest.sh`, `make_archive.sh` | inclusion rules; regenerate the manifest; build the deterministic tar.gz (`--list` = dry run, `--build` = writes the file; **uploads nothing**) |

### Status and limits (no overstatement)
- **Rerun now on the laptop (5 Dec 2026), byte for byte against the archived logs:** `rebuild_all.py` (23 cells of [1.60, 1.80]: 3/16/23 pass
  δ_s/0.031/0.050; 98 s), `ff-opus-replay.py` (408 maps), `recompute.py` (constants of §4), `bh_constants.py` ("FAILED: none"), `lemma_v.py`,
  `rlv_check.py`, `review-lemma-M/replay.py`; also `lemma-u1` (compiling `count_cuts.cpp` + rational certificate) and the Lean compilation of
  `SpectralV.lean`. All 14 hashes of Appendix C of the paper match.
- **Not rerun here:** exact checks of `insertion-proof/` (minutes), tests of `seed-reimpl/` (up to 1 h), regeneration of `lemma-M`, full `lake build`.
- **Not reconstructible:** the heavy computations (kernels CFF4/CFB/E10, Temple, purity, Rayleigh, Lemma M traces) ran on the workstation; that machine's software
  and BLAS versions are not recorded, and many stage logs exist only there (`MISSING_LOCAL.txt`). Level 2 of `REPRODUCE.md` regenerates the data but is not guaranteed bit-identical.
- Reviews are by models only; no human review. The archive does not test the correctness of the kernels, only the consistency of the rational/interval certificates.
- **Anomalies reported** (not fixed, folders read-only): `review-sa-bh-gpt/verify.out` is empty; see `MANIFEST.md` item 4.
- Deposit (e.g. Zenodo) and licence are for the principal investigator to decide.

### Quick use
```bash
cd mass_gap_YM && sha256sum -c --quiet archive-2026/MANIFEST.sha256 && echo OK
archive-2026/make_archive.sh --list          # dry run
archive-2026/make_archive.sh --build         # creates archive-2026/out/mass_gap_YM-archive.tar.gz (~5 MB)
```
