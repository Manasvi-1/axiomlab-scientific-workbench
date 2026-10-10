# Third-party components

JaCKandJill code is MIT (LICENSE, Copyright (c) 2026 Anthropic, PBC; created by
Matthew D. Schwartz, code written by Claude (Anthropic) under his supervision).
The written pages are CC BY 4.0 (LICENSE-CONTENT). The components below are
third-party or derived from third-party work; each keeps its own terms, which this
repository does not and cannot change.

## A. Vendored third-party code

None. The directories `phyloexact/quintet/_vendor/` (the exact quintet engine:
`quintet_engine.py`, `qe_*.py`, `ml_rank.py`, `fastbnb.c` and its build script) and
the pinned engines and records under `pins/` (`phylo_jcr_engine`, `phylo_k2p_engine`,
`phylo_k3st_engine`, `phylo_r2_enclosure`, `phylo_r3_package/certified_evidence`,
`phylo_gpu/kit`, `phylo_gkz`, `phylo_bio`, ...) hold IN-HOUSE code written for this
package and the research program it belongs to, copied in and pinned by content
hash; they are MIT like the rest of the repository.

## B. Third-party data shipped

| data | path | source | terms |
|---|---|---|---|
| hominoid mt-tRNA-Phe quintet (human, chimpanzee, gorilla, orangutan, gibbon; 5 x ~71 nt) | `pins/phylo_quintet_real/cases/hominoid5-mt-trnaphe.fasta` (sidecar `hominoid5-mt-trnaphe.provenance.json`: accessions, coordinates, record hashes, fetch URLs, alignment recipe); same alignment as `pins/parity/datasets/hominoid5-mt-trnaphe.fasta` and the `quintet_T_*.nex` cases | NCBI RefSeq NC_012920, NC_001643, NC_001645, NC_001646, NC_002082 (tRNA-Phe features) | NCBI: no use restrictions on the sequence records |
| the eighteen-locus PAIL demonstration: hominid mitochondrial tRNA quartets (human, chimpanzee, gorilla, orangutan), one FASTA per tRNA gene (Ala, Arg, Asn, Asp, Cys, Gln, Glu, Gly, His, Ile, Leu(CUN), Leu(UUR), Met, Pro, Ser(UCN), Trp, Tyr, Val; 66-75 nt per sequence) | `pins/pail_demo/*.quartet.fasta` (18 files; `pins/pail_demo/PAIL_DEMO_JC_R1.json` beside them is this package's own record of the exact evidences computed from them and carries each FASTA's sha256) | NCBI RefSeq mitochondrial genomes NC_012920 (*Homo sapiens*), NC_001643 (*Pan troglodytes*), NC_001645 (*Gorilla gorilla*), NC_001646 (*Pongo pygmaeus*): the tRNA gene features; the accession is in every FASTA header | NCBI RefSeq, a database of the US National Library of Medicine: "NCBI itself places no restrictions on the use or distribution of the data contained therein" (NCBI Website and Data Usage Policies, section Molecular Data Usage, https://www.ncbi.nlm.nih.gov/home/about/policies/, read 2026-10-01; the same page states that information created by or for the US government on the site is in the public domain and that submitters of original data may claim rights in it) |
| tRNA quartet (`trnaq`) and its site-pattern counts | `pins/phylo_gkz/realdata/trnaq_quartet.fasta`, `pins/phylo_gkz/realdata/counts_trnaq_rf00005.json` (the `citation` field carries the full source statement), `pins/parity/datasets/trnaq_quartet.fasta`, `trnaq_*.nex` | four member sequences of the Rfam RF00005 (tRNA) seed alignment (Kalvari et al., Nucleic Acids Res. 49 (2021) D192), GenBank accessions in the FASTA headers | Rfam: CC0 |
| parity datasets: `trna-*.fasta` (archaea, bacteria, crossdomain, fungi, insects, plants, primates, vertebrates), `hominid-mt-trna{leu,lys,phe}.fasta`, `banked-rfam5s.fasta` (Rfam RF00001 members), and the `quartet_Q_*.nex` files (hominid mt-tRNA-Phe quartets in NEXUS form); `banked-lysozyme1997.fasta` in the same directory has its own row below | `pins/parity/datasets/` (inventory and per-file hashes: `pins/parity/PAPER_PARITY_INVENTORY.json`, `pins/parity/PROVENANCE.json`) | GenBank / RefSeq records and Rfam seed-alignment members; accessions with coordinates in the FASTA headers (e.g. `M87833.1/2781-2865`, `X71804.1/109-227`) | public sequence records: unrestricted (INSDC) / CC0 (Rfam) |
| primate lysozyme coding sequences: four of the seven taxa of PAML's small lysozyme example (`Hsa_Human`, `Hla_gibbon`, `Cgu/Can_colobus`, `Cja_marmoset`; 390 nt each, byte-for-byte the sequences of `examples/lysozyme/lysozymeSmall.nuc` in the PAML repository, compared 2026-10-01), the data set of Messier and Stewart, Nature 385 (1997) 151, as analyzed in Yang, Mol. Biol. Evol. 15 (1998) 568 | `pins/parity/datasets/banked-lysozyme1997.fasta` (the exact evidences computed from it, `pins/parity/banks/consA_lysozyme_messier1997_result.json`, are this package's own) | the example files of PAML (Ziheng Yang; Yang 2007, Mol. Biol. Evol. 24:1586), https://github.com/abacus-gene/paml, file `examples/lysozyme/lysozymeSmall.nuc` | PAML is distributed under the GNU General Public License v3.0 (its LICENSE file is the GPL-3.0 text; its README: "distributed under the GNU GPL v3"), so this file is carried under GPL-3.0, whose text is `LICENSE-GPL-3.0` at the root of this repository. It is data the code reads, not code; every source file of this repository remains MIT. The sequences themselves are the public GenBank records of Messier and Stewart (1997) |
| derived measurements only (no sequences shipped): branch-and-bound statistics on ten five-taxon UCE loci | `phyloexact/quintet/_vendor/MATH.md` §2, §4 (numbers only) and GUIDE.md ('Provenance of the quintet rung') | the avian UCE dataset of Zhao, Thom, Faircloth et al. (2026), Syst. Biol. 75:712, doi:10.1093/sysbio/syaf080; the alignments are theirs and are obtained from their data release | no sequence from that release is redistributed here |

Apart from the sequence files listed above (`pins/pail_demo/*.quartet.fasta`,
`pins/parity/datasets/`, `pins/phylo_quintet_real/cases/` and
`pins/phylo_gkz/realdata/`), everything under `pins/` (certificates, calibration
records, measurement records, fixture banks, the exact-evidence records computed
from those sequences such as `pins/pail_demo/PAIL_DEMO_JC_R1.json` and the files
under `pins/parity/banks/`, the `hoatzin_quintet` fuzz cases) is generated by this
package's own code, simulated, or derived from the data above.

## C. External libraries used but NOT bundled (obtain upstream)

| library | how the package uses it | license | note |
|---|---|---|---|
| numpy, scipy, mpmath, sympy | required Python imports | BSD-3-Clause / BSD-3-Clause / BSD-3-Clause / BSD-3-Clause | from PyPI |
| python-flint (FLINT / Arb, MPFR, GMP underneath) | optional import: the R2 enclosure register; a named refusal without it | MIT wrapper; LGPL-3.0 libraries | from PyPI; not bundled, no prebuilt binaries shipped. python-flint (Fredrik Johansson, Oscar Benjamin and contributors) wraps FLINT (Hart 2010) and Arb (Johansson, IEEE Trans. Comput. 66 (2017) 1281); every R2 enclosure in this package is an Arb ball computation, and mpmath (Johansson et al.) is the high-precision arbiter of the Γ discretization — we are grateful to the FLINT/python-flint/mpmath maintainers |
| numba | optional import: the spectral-kit CPU reference engine and the GM kernel | BSD-2-Clause | from PyPI |
| torch + CUDA | optional import: the large-m R1 GPU backend; a named skip without it | BSD-3-Clause (torch); NVIDIA license (CUDA) | not bundled |
| IQ-TREE 2, ASTER / wASTRAL, wQFM (and the other programs named in `phyloexact/hill/conventions.md`) | NOT used, linked or bundled; `phyloexact/hill/` documents their reporting and input-file conventions (`conventions.md`, `weights.py`) so that numbers read from their outputs and weight files written for them are interpreted correctly, citing Minh et al. 2020, Nguyen et al. 2015, Stamatakis 2014, Kozlov et al. 2019, Swofford (PAUP* 4), Ronquist et al. 2012, Bouckaert et al. 2019, Suchard et al. 2018, Fourment & Holmes 2014, Zhang & Mirarab 2022, Mahbub et al. 2021 (full references in `conventions.md` and in GUIDE.md, 'References') | their own upstream licenses | conventions only; no code copied |
