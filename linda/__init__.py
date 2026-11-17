"""LINDA (Large INDel Analyzer): design PCR primer pairs for large
insertion/deletion markers from high-fidelity long reads.

Program information (shown by `linda --version`, at the start of every run,
and in <outdir>/run_info.log). Update __version__, __date__ and HISTORY
whenever the program is changed.
"""

__program__ = "LINDA (Large INDel Analyzer)"
__version__ = "1.0.0"
__date__ = "2026-11-17"                      # date of this version: set to the public release date on GitHub
__created__ = "2022"                          # first version written
__author__ = "Tatsumi NETSU and Hiroshi FUJII"
__affiliation__ = "Shizuoka University, Japan"
__email__ = "linda.20250603@gmail.com"       # GitHub-registered address of the maintainer
__maintainer__ = "Hiroshi FUJII"
__license__ = "MIT"
__url__ = "https://github.com/li3083200/LINDA"
__doi__ = ""                                  # Zenodo DOI of this version, when issued
__citation__ = ("Netsu, T. et al. LINDA (Large INDel Analyzer): a program for designing PCR-based "
                "large insertion/deletion markers from high-fidelity long reads. "
                "The Horticulture Journal (submitted).")

# Version history (newest first): (version, date, author(s), changes)
HISTORY = [
    ("1.0.0", "2026-11-17", "T. NETSU, H. FUJII",
     "First public release. Pipeline reimplemented as a Python package following the published "
     "algorithm (read-depth filter -c = DR+DV as in the original); evaluation genomes other than the "
     "reference may lack an amplicon (strict set also reported); run_info.log added; "
     "simulated test dataset; Ubuntu and macOS supported."),
    ("legacy", "2026-02-07", "T. NETSU",
     "Last revision of the original scripts (kept in legacy/; not maintained)."),
    ("legacy", "2025-05-10", "T. NETSU", "Revision of the original scripts."),
    ("0.2", "2022-09", "T. NETSU",
     "700-bp template; same-allele amplicon size filter (-b); reference-longer indels only. "
     "Used for screening rounds R04-R06. Code not preserved."),
    ("0.1", "2022-06", "T. NETSU",
     "First version: 600-bp template; insertions and deletions. Used for rounds R02-R03. Code not preserved."),
]


def about():
    """Multi-line program information."""
    lines = [f"{__program__}  version {__version__} ({__date__})",
             f"Authors     : {__author__}",
             f"Affiliation : {__affiliation__}",
             f"Contact     : {__email__}",
             f"First written: {__created__}",
             f"License     : {__license__}",
             f"URL         : {__url__}"]
    if __doi__:
        lines.append(f"DOI         : {__doi__}")
    lines.append(f"Citation    : {__citation__}")
    return "\n".join(lines)
