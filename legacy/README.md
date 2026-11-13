# Legacy code

`linda_2026-02-07/` is the last version of the original LINDA scripts written by
Tatsumi Netsu (revised 7 February 2026), kept unchanged for the record.
It is **superseded by LINDA v1.0.0** (`linda/` in the repository root) and is not
maintained. Known problems that were fixed in v1.0.0:

- the mapping step is commented out in `linda_remake.py`, and the SAM/BAM paths lack a directory separator;
- `vcftools --keep-only-indels` removes the symbolic `<DEL>`/`<INS>` records written by Sniffles2, so no indel is left;
- reference segments are taken from a header-stripped one-line genome with `str.find(CHROM)`, so that, e.g., `chr1`
  also matches `chr10` or text in a FASTA description, and coordinates are shifted;
- the template is only ±50 bp around the indel, leaving little room for primers;
- MFEprimer text output is parsed by fixed line numbers, and up to 10 amplicons per genome were accepted;
- Sniffles IDs were matched as substrings (e.g., `DEL.1` also matched `DEL.10`).

The code used in 2022 for the screening reported in Netsu et al. (Hort. J., submitted)
(development versions 0.1 and 0.2) has not survived; v1.0.0 reimplements the algorithm described in that article.
