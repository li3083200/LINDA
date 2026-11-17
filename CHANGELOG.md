# Changelog

## 1.0.0 (2026-11-17)
First public release. The pipeline was reimplemented as a Python package (`linda/`) following the
algorithm described in Netsu et al. (submitted):
- minimap2 mapping with MAPQ and unique-alignment filtering (no secondary, supplementary or split reads);
- Sniffles2 calling with the reference sequence; INS/DEL selection by length, read support and FILTER;
  `--ref-longer-only` keeps only indels at which the reference carries the longer allele;
- Primer3 design on a reference segment of `-a` bp centred on each indel, with a 3′ G/C check;
- MFEprimer evaluation against several genomes in one run: no hairpin or dimer, exactly one amplicon per genome,
  allele assignment from the predicted sizes and the same-allele size filter (`-b`);
- program information (authors, version, date, contact, version history) in `linda/__init__.py`, shown by `--version`,
  at the start of each run and in `run_info.log`;
- `<YYYYMMDD_HHMMSS>_run_info.log`: a plain-text record of each run (status, times, computer, software versions, parameters, inputs, outputs);
- output tables of all candidates (with the reason for rejection) and of passing markers, a JSON summary with
  program versions, parameters and run time; resumable runs; simulated test dataset.

## Development versions (not preserved)
- 0.1 (June–August 2022): 600-bp template; insertions and deletions.
- 0.2 (September 2022): 700-bp template; same-allele size filter; deletions in the reads only.
- Later revisions by T. Netsu until March 2023, and in May 2025 and February 2026 (see `legacy/`).
