

"""
Harmonize AMR gene nomenclature across AMRFinderPlus, ResFinder, and CARD/RGI.
"""

import re

HARMONIZATION_RULES = {
    r"^bla": "",
    r"_\d+$": "",
    r"\.\d+$": "",
    r"\s+": "",
    r"[()]": "",   # tambahkan ini — hapus tanda kurung, "mph(A)" -> "mphA"
}


def harmonize(gene_name: str) -> str:
    name = gene_name.strip()
    for pattern, replacement in HARMONIZATION_RULES.items():
        name = re.sub(pattern, replacement, name, flags=re.IGNORECASE)
    return name.upper()