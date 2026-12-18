# elements.json — sources, method and licences

Version of 2026-12-18. 2,929 entries (924 before), of which 2,006 are new. Nothing in this file was
generated or guessed: every entry is an exact stretch of a real public sequence record, and every new
entry carries where it came from — `acc`, up to three accessions of records in which the form was seen,
or `ref`, the reference record and the coordinates of the feature. The `seen` field of every entry is a
frequency measured over one corpus (see "What the frequencies mean").

## Why it was extended

The annotator covered laboratory cloning vectors well and gene-therapy vectors badly, because the viral
parts those are built from were missing. Measured on 400 patent gene-therapy vector records that were not
used to build the database (held out on purpose): 6.4 elements per record and 14.9 % of the molecule
covered, with no element at all found in 210 of the 400. The missing elements were the AAV inverted
terminal repeats, the lentiviral long terminal repeats and their accessory parts (psi, RRE, cPPT, WPRE),
and the adenoviral regions that helper plasmids carry (E1, E2, E3, E4, pIX, VA RNA).

## What was added

| Layer | Entries | Source |
|---|---|---|
| Elements of vectors, harvested from annotated records | 1,008 | GenBank synthetic-construct division |
| Canonical viral elements | 378 | NCBI reference records of 41 viruses |
| Genes of natural plasmids, for the protein-level search | 627 | NCBI RefSeq plasmid records |

The counts are what is left after the checks in "What is left out" below; 923 of the original 924 entries
are kept unchanged, and two are corrected (see the same section).

### Elements harvested from annotated records

51,997 records of the GenBank synthetic-construct division, 1–300 kb, found by 25 searches for the
viruses and transposons that vectors are built from (adeno-associated virus, lentivirus, adenovirus,
retrovirus, woodchuck hepatitis virus, Epstein-Barr virus, herpes simplex virus, baculovirus, vesicular
stomatitis virus, piggyBac, Sleeping Beauty, Tol2). Fetched through the public NCBI E-utilities on
2026-12-15.

The method is the one already used for the att sites: a feature's name is read from its qualifiers
(`label`, `gene`, `standard_name`, `product`, `rpt_family`, `note`, `regulatory_class`), its bases are
extracted exactly as annotated, identical sequences are one form, and the form kept for a name is the
one seen in most records.

Our own decisions, which is what this layer consists of beyond the public records:

- **Frequency is counted over distinct molecules, not records.** A single patent application deposits the
  same construct thousands of times; counted by records, five elements of one Gateway collection came out
  at a frequency of 12,500 and would have outranked everything else in the file. Each record is reduced to
  a strand-independent fingerprint of its whole sequence first.
- **Names.** Entries whose only name is a feature type (`promoter`, `terminator`, `other`, `transposon`)
  or a disclaimer (`hypothetical protein`, `derived from …`) are dropped; prefixes other programs leave in
  a note (`label:`, `Region:`) are stripped; a single letter is not a name.
- **How many forms one name keeps.** At most three, and one for the hypervariable HIV genes (*env*, *vpu*,
  *tat*, *rev*, *nef*, *vif*, *gag*, *pol*), of which GenBank holds hundreds of isolate variants that would
  bloat the file and add nothing: 1,930 forms were dropped by this rule.
- **Nothing shorter than 20 bases** and nothing that is a piece of an element already in the database: a
  17-base fragment of a Gateway site would only ever be shown on top of the whole site. A cassette does not
  count as covering an element — a clean short element inside a backbone entry is exactly what is wanted,
  and the annotator skips the cassette anyway.
- **Cassettes are marked.** 184 added entries wholly contain another element of the database and carry
  `composite: true`, so the core shows their parts instead of one overlapping hit. Entries that were already
  in the file keep the flag they had.

### Canonical viral elements

Where a part is rarely annotated in vector records but is annotated in the virus itself, it was taken from
the virus's own reference record: 41 genomes, among them AAV-1, 2, 4, 5, 6, 8, 9 and rh10, HIV-1 (HXB2
K03455 and NC_001802), HIV-2, SIVmac239, EIAV, FIV, Moloney MLV, MSCV, MPSV, Rous sarcoma virus, MMTV,
HTLV-1, human adenovirus 2, 5 and 35, woodchuck hepatitis virus, hepatitis B, SV40, BK polyomavirus,
HSV-1, Epstein-Barr virus, human cytomegalovirus, EMCV, foot-and-mouth disease virus, Thosea asigna virus,
porcine teschovirus 1, AcMNPV and VSV. This is where the AAV-2 inverted terminal repeat (145 bp), Rep 78,
68, 52 and 40, VP1–VP3 and AAP, the adenoviral E1A, E1B 19K and 55K, E3 and E4 reading frames, pIX, IVa2,
hexon, penton, fibre and protease, the VSV glycoprotein, baculoviral polyhedrin and gp64, and the 2A
peptides of foot-and-mouth disease virus and porcine teschovirus come from. Only the parts that end up in
vectors and helper plasmids were taken; the rest of each genome was left out.

### Genes of natural plasmids

The core can find a gene through its protein when the DNA has diverged too far for a nucleotide search,
but only for genes that are in this file. Those were laboratory genes only, so natural plasmid genes were
added from a sample of 8,000 RefSeq plasmid records (an even sample across all 139,050, so that it is not
one genus). Coding features were grouped by their **protein**, not by their bases: identical proteins are
one gene, and the commonest DNA form of that protein is kept. Kept are the genes found in at least 30
distinct molecules, at most two per name, excluding names that say nothing (`… family protein`,
`… domain-containing protein`, `DUF…`) and genes already in the file under another DNA form. This brings
in conjugal transfer (*tra*, *trb*, *trh*), mobilisation, replication and partition (*repA*, *parM*,
*stbA*), toxin–antitoxin systems (*pemI/pemK*, RelE/ParE, Hok/Gef), insertion-sequence transposases and
resistance genes.

Lowering the threshold from 30 to 15 molecules would add about 650 more genes; it was not done, because
the file and the time the annotator takes grow with it. These 627 genes are 0.6 MB of the file's 2.7 MB
and they are what lifts the coverage of a natural plasmid from 2.9 % to 26.8 % (see below), so the layer
earns its size.

## What is left out

An entry that is correct but useless, or that hides a better one, costs more than it adds. Everything below
was measured on records the database was not built from, and the cost of leaving it out was measured too:
the share of the molecule covered moved by at most 0.2 points on any of the three held-out sets.

- **Nothing shorter than 20 bases among the new entries.** Below that length the identity threshold of 90 %
  still allows one mismatch, and a 15–19 base word with one free mismatch occurs in element-free sequence by
  probability alone. Forty such entries were already in the file — real promoters, operators and tags — and
  they are kept, because the core now looks for a short entry as an exact word (see below).
- **No names from conserved-domain notes.** 229 candidates were named after the notes that the NCBI pipeline
  attaches to parts of a protein (`…; Provisional; Region: PHA03111`, `active site; active site`, `dimer
  interface [polypeptide binding]; other site`). They name a domain or a residue, not an element, and they
  sit on the coding sequence of the same gene, so 51 stretches were getting two labels.
- **No second copy of an element already in the file.** 97 candidates were the same element as an existing
  one under a different name — 98 % identical or wholly contained, at a greater frequency, so the
  established name was being pushed aside (`kanR` shown as `kanamycin resistance protein`).
- **Nothing whose name says no more than its type**, such as `origin of replication` or `multiple cloning
  site`: the file holds the named forms of both, and the generic entry was being shown on top of `pUC ori`.
- **No double labels.** Seven more entries said in their own name that they were the same thing as an entry
  already here and were 95 % or more identical to it over nine tenths of their length (`H2B` beside
  `histone_H2B`, `sacB` beside `SacB`). The names have to agree: close DNA is not enough on its own, since
  `SYFP2` and `mTurquoise2` are 98 % identical and are two different fluorescent proteins.
- **Only real reading frames are typed `CDS`.** 50 entries were a fragment of a gene or a span across
  introns; they mislead a consumer that trusts the type and they feed the protein-level search sequence that
  is not a protein. They are `misc_feature` and are still found through the DNA.
- **Low-complexity proteins are out of the protein search.** 11 entries whose protein is a repeat (the
  Gly-Ala stretch of EBNA1, EBNA-LP, HSV RL1) scored about 30 % against random reading frames. They are
  `misc_feature` for the same reason.

Two entries of the original 924 are corrected rather than left as they were. `SP6 promoter` is extended from
17 to the published 18 bases: in all 51,997 vector records read for this database the 17-base word is
followed by G in every one of the 100 places where a next base exists, and the 18-base form is annotated as
`SP6 promoter` in records of its own (MK909075, MK909077). `rep(pMB1)`, 15 bases, is dropped as a fragment:
the replication origin of pMB1 is in the file in its real lengths of 403, 589 and 620 bases.

## Two rules in the annotator that this database needs

- **A short element counts only as an exact word** (`EXACT_BELOW`, 20 bases): not one mismatch, while a piece
  cut off by the end of a linear record is still found, down to `min_length` bases of it. This is what makes
  the forty short entries of the original file safe to keep: on 15 Mb of uniform random sequence the library
  gives one chance call instead of three.
- **One label per stretch where the DNA and the protein find the same gene.** A `misc_feature` named after a
  gene, found through the DNA, and the coding sequence of that gene, found through the protein, were both
  being shown. Now, where two hits cover more than half of each other and one of them is a protein-level hit:
  if the protein is 95 % identical or more (`PROTEIN_OVER_REGION`) it is the same gene, and the coding
  sequence's own name — the one the record itself uses, `lacZalpha` rather than `Lac-Operon`, `trfA` rather
  than `RK2 trfa(no Esp3I)` — takes the place of the description of the region; below that identity the DNA
  hit stays and the protein hit is dropped. Only a `misc_feature` gives way like this, because that is the
  type a submitter uses for "this stretch is such and such a gene". An origin, an origin of transfer, a
  mobile element or a regulatory region is not a protein, so the gene found inside it is what that region is
  built around rather than another name for it: the two are different things and both are shown
  (`BAC/F/repE` with `repE`, `origin of transfer for conjugation, contains traJ and oriT` with `traJ`,
  `E. Coli IS5 Transposon` with the transposase). The gene carries the name the records use; the region is
  the label added on top of it, and of these three only the origin of transfer says in its own name that it
  holds the gene.

## Measured effect

Three held-out sets, none of whose records were used to build the database. The patent set is from the
patent division, which the harvest never read; from the construct set every accession used in the harvest
was removed; the plasmid set was drawn from the RefSeq plasmids left out of the sample.

| Held-out set | Elements per record | Molecule covered | Records with at least one element |
|---|---|---|---|
| Patent gene-therapy vectors, before | 6.4 | 14.9 % | 190 / 400 |
| Patent gene-therapy vectors, after | 12.9 | 57.5 % | 371 / 400 |
| Ordinary deposited vectors, before | 21.4 | 53.7 % | 400 / 400 |
| Ordinary deposited vectors, after | 23.7 | 61.5 % | 400 / 400 |
| Natural plasmids (RefSeq), before | 3.2 | 2.9 % | 132 / 250 |
| Natural plasmids (RefSeq), after | 21.2 | 26.8 % | 183 / 250 |

The third set is 250 RefSeq plasmid records drawn from the 131,050 that the gene layer was not built from.
It is what that layer is for, and it is where the database was weakest: 2.9 % of a natural plasmid covered
before, 26.8 % after.

The core's test suite passes unchanged (122 tests). The cost: the file grows from 662 kB to 2.69 MB, and
annotating one record takes about 0.25 s instead of 0.05 s on the patent set and 0.37 s instead of 0.16 s
on the construct set (one core, release build).

## Licences and conditions

| Source | Used | Licence | Condition |
|---|---|---|---|
| GenBank / RefSeq nucleotide records (NCBI) | yes, the whole file | Public domain: NLM holds no copyright and asks only for acknowledgement | None that restricts use. |
| UniProt / Swiss-Prot | **no** | CC BY 4.0 | Would oblige attribution in anything derived. Not needed: the protein layer is built from RefSeq, which is public domain. Downloaded nothing. |
| Pfam / InterPro | **no** | CC0 1.0 | No conditions at all. Available if profile-based annotation is ever added. |
| Addgene | **no, and must not be** | Site terms | Forbid automated extraction and any commercial reuse of site content. Cannot go into a database that may be registered or sold. |
| SnapGene common features | **no, and must not be** | Proprietary | Same. Note that where a submitter annotated their own deposited record with SnapGene, the note text is part of the public GenBank record and is used as such — the database is read from GenBank, never from SnapGene. |
| REBASE (`enzymes.json`, `methylation.json`) | in other files, not this one | Citation asked, NEB site terms otherwise | Unchanged by this work; still waiting on NEB. |

## What the frequencies mean

The `seen` field of every entry is the number of **distinct molecules** of one reference corpus in which
that element occurs. The corpus is 239,578 GenBank and RefSeq nucleotide records — laboratory vectors and
constructs, patent sequence listings and RefSeq plasmids — which reduce to **186,629 distinct molecules**
once records that deposit the same molecule are grouped by a strand-independent fingerprint of the whole
sequence. Every record of the corpus was annotated with this database and the occurrences of each element
counted; the annotation settings were the defaults.

Three things follow from how the core reads the file, and they are worth stating because they are easy to
get wrong:

- The core groups entries that share a sequence, strand-independently, and takes the element's frequency
  as the **sum** over the names of that sequence. The measured count therefore belongs to the sequence,
  not to the name: it is split between the entries that share a sequence, in proportion to their previous
  values, so that the sum the core computes is the number that was measured. Copying the sequence's count
  onto each of its names would multiply the frequency of every element that has synonyms.
- The sum of `seen` over the whole file is **2,926,961**, which is the total number of element occurrences
  over the 186,629 distinct molecules. Summed per entry rather than per sequence the same run gives
  3,494,708, which counts a shared sequence once for each of its names; that figure describes the table,
  not the corpus.
- **484 sequences (494 entries) carry 0.** A zero is honest and means "did not occur in these 186,629
  molecules", not "not found in nature". By source they are 185 rare forms harvested from vector records,
  185 parts of viral reference genomes that no vector in the corpus carries, 123 of the original 924
  entries and one plasmid gene. A zero removes nothing from the search — frequency only decides the order
  of the file, which name of a shared sequence is preferred, and which of two nested hits is kept.

Earlier versions of this file carried frequencies on two scales: the 924 original entries had been counted
on a much smaller corpus (their maximum was 134) and the new ones over the 51,997 vector records and 8,000
plasmid records they were harvested from. Those numbers were left as they were rather than quietly
rescaled, and they are now replaced throughout by this one measurement.

## Still open

- The sample of RefSeq plasmids is 8,000 of 139,050. Over the full corpus the gene layer would be both
  larger and better measured.
