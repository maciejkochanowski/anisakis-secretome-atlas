# Anisakis simplex L3 secretome browser

A searchable, filterable browser of the 158 excretory-secretory (ES) proteins of *Anisakis simplex* sensu stricto
L3 larvae identified by LC-MS/MS in:

> Kochanowski M, Dąbrowska J, Różycki M, Sroka J, Karamon J, Bełcik A, Korpysa-Dzirba W, Cencek T. Proteomic
> profiling and in silico characterization of the secretome of *Anisakis simplex* sensu stricto L3 larvae.
> Pathogens. 2022;11(2):246. https://doi.org/10.3390/pathogens11020246

The article reports its annotations in 20 separate supplementary sheets and five tables. This repository joins them
into one row per protein, adds the protein sequences and links to current database records, and presents the result
as a single-page browser, so that a reader can ask questions across annotations (for example which signal-peptide
proteins are also allergen-like, or which essential proteases have no predicted human interaction partner) and
download the answer as a table or as FASTA.

Online: https://maciejkochanowski.github.io/anisakis-secretome-atlas/

Or open `index.html` in any browser. It is a single file with the data embedded and needs no server, no installation
and no internet connection (links to external databases aside).

## What the browser does

- Overview figures that follow the current selection: molecular weight against isoelectric point, abundance rank
  (emPAI), and the number of proteins in each combination of seven functional categories. Clicking a point opens
  the protein; clicking a combination selects exactly those proteins.
- Selection by requiring or excluding any of ten categories, by free-text search over names, genes, GO terms,
  pathways and families, by homology to the excretory-secretory products of five other nematodes, by peptide
  evidence, or by a pasted list of accessions.
- Per-protein view: Mascot evidence in each of the three biological replicates (unique peptides, coverage, score,
  emPAI), the sequence, all annotations with links to QuickGO, KEGG and InterPro, named predicted host partners,
  and links to UniProtKB or UniParc, WormBase ParaSite and the AlphaFold DB structure model.
- Export of the selected proteins as CSV or FASTA, and a link that reproduces any view or opens any protein
  (the selection is stored in the address).

## Contents

| Path | Content |
| --- | --- |
| `index.html` | the browser |
| `data/secretome_annotations.tsv` | the joined table, one row per protein |
| `data/secretome_annotations.json` | the same table with structured detail fields |
| `data/secretome_proteins.fasta` | the 158 protein sequences |
| `raw/Kochanowski2022_FileS1.xlsx` | Supplementary File S1 of the article, unchanged |
| `raw/Kochanowski2022_PMC8879239.xml` | full text of the article (JATS, Europe PMC), source of Tables 4 and 5 |
| `raw/uniprot_sequences.fasta` | sequences retrieved from UniParc |
| `raw/external_records.tsv` | UniProtKB status, UniParc, WormBase ParaSite and AlphaFold DB records, with retrieval date |
| `scripts/build.py` | rebuilds `data/` and `index.html` from `raw/` (offline) |
| `scripts/fetch_external.py` | refreshes the sequences and external records (online) |
| `scripts/template.html` | page template |
| `tests/test_counts.py` | checks the rebuilt table against every count reported in the article |

## Annotations per protein

UniProt accession, protein name, gene, molecular weight, pI; minimum number of unique peptides and mean Mascot score
and emPAI over the three biological replicates (S1.2); OutCyte 1.0 classical prediction (signal peptide,
transmembrane, intracellular; S1.12) and unconventional secretion prediction (S1.11); extracellular vesicle evidence
(six proteins previously reported in *Anisakis* EVs, named in the article, and homologues of EV proteins of
*A. suum*, *B. malayi* and *N. brasiliensis*; S1.10); allergen evidence (WHO/IUIS, FARRP AllergenOnline and
AllerCatPro; Table 5); pathogenicity-related homologues (ProtVirDB, VICTORS, VFDB; Table 4); MEROPS proteases and
protease inhibitors (S1.16); essential proteins (DEG; S1.18); KEGG pathways (S1.17); InterPro families (S1.9);
GO terms and enzyme codes (S1.13); homologues in ES products of *Spirocerca lupi* L3, adult *Ancylostoma caninum*,
*Toxocara canis* larvae, adult *Ascaris suum* and *A. suum* L3 (S1.3 to S1.7); predicted interaction partners in
human and Atlantic herring proteomes (HPIDB 3.0; S1.19, S1.20).

Homology-based annotations use the cut-off stated in the article: BLASTP e-value at most 1e-5 and similarity at
least 70%. All functional annotations are computational predictions.

## Sequences and external records

Sequences were retrieved from UniParc on 30 November 2026, taking the latest sequence version of each accession.
Each sequence reproduces the molecular weight reported in the article (Mascot average mass including the fixed
cysteine modification) to within 0.1%, which is checked by the tests. On the retrieval date 33 of the 158 UniProtKB
entries cited in the article were no longer in UniProtKB (removed because the *A. simplex* proteome is not a
reference proteome); for these the browser links to the archived UniParc record and the entry history. All 158
proteins have a WormBase ParaSite gene record and 139 have a structure model in AlphaFold DB.

## Rebuild and check

```
pip install openpyxl pytest
python scripts/build.py
python -m pytest -q tests
python scripts/fetch_external.py   # optional, refreshes sequences and external records
```

## Differences between Supplementary File S1 and the article text

The tests reproduce the article's counts wherever the supplementary file allows it (158 proteins, 116 below
50 kDa, 107 with pI below 6.6, 143 protein families, 21 signal-peptide and 77 UPS proteins, 25 hydrolases,
44 KEGG pathways, 9 pathogenicity-related proteins, 8 of them from VICTORS, 18 potential allergens plus Ani s 4,
18 Anisakis proteins with predicted human partners, 5 with predicted herring partners and 19 herring partners, and
the counts of homologous proteins in the ES products of *S. lupi*, *A. caninum*, *T. canis* and *A. suum* L3).
The browser follows the supplementary file. Where the two differ, the tests record the value obtained from the file:

| Quantity | Article | Supplementary File S1 |
| --- | --- | --- |
| proteins with at least 2 unique peptides in all replicates | 85 | 88 (Seq(uniq)) or 82 (Seq(uniq+sig)) |
| homologous proteins in adult *A. suum* ES (at least 70% similarity) | 32 | 35 hits, 27 distinct *A. simplex* proteins |
| probable EV-associated proteins | 24 | 23 at the stated cut-off, 20 of them not among the six previously reported |
| MEROPS matches | 36 (27 proteases, 9 inhibitors) | 33 (25 proteases, 8 inhibitors) |
| essential proteins (DEG) | 33 | 32 at 70.0% or more; one more protein at 69.6% |
| proteins assigned to enzyme classes | 72 | 72 class assignments over 65 proteins |
| isoelectric point range | 4 to 8.99 | 4.00 to 9.89; ten proteins above 8.99 |

Two further accessions (TRYP_PIG, RS27A_HUMAN) occur in all three Mascot replicate tables but not in the list of
158 proteins; they are not included.

## Licence

Code: MIT (see `LICENSE`). The data in `raw/` and the tables derived from them come from an open-access article
published under CC BY 4.0 and are redistributed under the same licence; cite the article when using them.

## Citation

See `CITATION.cff`. Please cite both the article and this software
(all versions: https://doi.org/10.5281/zenodo.24699401; version 1.1.0: https://doi.org/10.5281/zenodo.24699402).
