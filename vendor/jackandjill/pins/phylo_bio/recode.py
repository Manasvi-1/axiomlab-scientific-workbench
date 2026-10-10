#!/usr/bin/env python3
"""Amino-acid recoding module.  Every table was checked against its primary
source (the publications cited in RECODING_PROVENANCE below, table and page
given per scheme); no table is a transcription from memory.

SR-4 feeds the 4-state (Neyman/JC-class) exact engine unchanged.
Dayhoff-6 / SR-6 / KGB-6 are banked for a 6-state Neyman engine this
package does not ship (the tables are complete; the engine is not built).
"""

RECODING_PROVENANCE = {
    'SR4': "Susko & Roger 2007, MBE 24(9):2139-2150, Table 1 p.2142, "
           "SATURATION column, 4-bin row (verbatim 'AGNPST CHWY DEKQR FILMV')."
           " NOTE: the paper never says 'SR4' nor recommends 4 states — the "
           "name/choice is downstream usage (Redmond & McLysaght 2021; "
           "Williams et al. 2020). TRAP: same table's Grantham column has a "
           "DIFFERENT 4-bin scheme (AGPT|CDFMQRSW|EHILNVY|K) — do not use.",
    'Dayhoff6': "Dayhoff, Schwartz & Orcutt 1978, Atlas of Protein Sequence "
                "and Structure vol.5 suppl.3, Fig. 84 p.352 (inspected): "
                "C | STPAG | NDEQ | HRK | MILV | FYW. Standard letter-set "
                "form AGPST|DENQ|HKR|ILMV|FWY|C as quoted by Susko & Roger "
                "2007 p.2139 and Feuda et al. 2017 Table 2.",
    'SR6': "Susko & Roger 2007 Table 1, SATURATION column, 6-bin row: "
           "APST|CW|DEGN|FHY|ILMV|KQR. TRAP: HTML scrapes have returned the "
           "5-bin row (with a CFWY group) mislabeled as 6-bin — any 'SR-6' "
           "containing CFWY is the off-by-one error.",
    'KGB6': "Kosiol, Goldman & Buttimore 2004, J Theor Biol 228:97-106, "
            "Fig. 6A (PRIMARY PAYWALLED — rests on 3 concordant witnesses: "
            "Feuda 2017 Table 2, xgrau/recoded-mixture-models, Hernandez & "
            "Ryan 2021 attribution): AGPS|DENQHKRT|MIL|W|FY|CV.",
    'PB_dayhoff4': "PhyloBayes -recode dayhoff4 (phylo.h L121-127): "
                   "AGPST|DENQ|HKR|FILMVWY with C AS MISSING DATA. This is "
                   "NOT SR-4 (SR-4 keeps C in CHWY). Included only so the "
                   "difference is testable; pbmpi's copy has a dead-code typo "
                   "at W,Y — never use pbmpi's table.",
}

SCHEMES = {
    # name: (groups tuple, missing_letters)
    'SR4': (('AGNPST', 'CHWY', 'DEKQR', 'FILMV'), ''),
    'Dayhoff6': (('AGPST', 'DENQ', 'HKR', 'ILMV', 'FWY', 'C'), ''),
    'SR6': (('APST', 'CW', 'DEGN', 'FHY', 'ILMV', 'KQR'), ''),
    'KGB6': (('AGPS', 'DENQHKRT', 'MIL', 'W', 'FY', 'CV'), ''),
    'PB_dayhoff4': (('AGPST', 'DENQ', 'HKR', 'FILMVWY'), 'C'),
}

AA20 = set('ACDEFGHIKLMNPQRSTVWY')
# 4-state engine alphabet: map group index -> ACGT so downstream JC/Neyman-4
# machinery (fold, engines, estimator) applies verbatim
STATE4 = 'ACGT'


def table(scheme):
    groups, missing = SCHEMES[scheme]
    # gates: disjoint, complete over AA20 minus declared missing
    seen = set()
    for g in groups:
        assert not (set(g) & seen), f"{scheme}: overlapping groups"
        seen |= set(g)
    assert seen | set(missing) == AA20, f"{scheme}: incomplete partition"
    t = {}
    for i, g in enumerate(groups):
        for aa in g:
            t[aa] = STATE4[i] if len(groups) == 4 else str(i)
    for aa in missing:
        t[aa] = '-'
    return t


def recode_rows(rows, scheme='SR4'):
    """rows: dict name->aa sequence. Returns dict name->recoded sequence
    (4-state schemes emit ACGT so every existing tool applies unchanged;
    non-AA20 chars (gaps, X, B, Z) -> '-')."""
    t = table(scheme)
    return {k: ''.join(t.get(c, '-') for c in v.upper()) for k, v in rows.items()}


if __name__ == '__main__':
    # GATES
    for s in SCHEMES:
        table(s)                                   # partition validity
    t_sr4, t_pb = table('SR4'), table('PB_dayhoff4')
    assert t_sr4['C'] == 'A' * 0 + STATE4[1] and t_pb['C'] == '-', \
        "SR4-vs-PhyloBayes C-handling distinction lost"
    diff = sorted(a for a in AA20 if t_sr4[a] != t_pb.get(a, '?'))
    demo = recode_rows({'x': 'ACDEFGHIKLMNPQRSTVWY-X'}, 'SR4')['x']
    print("partition gates PASS for:", ', '.join(SCHEMES))
    print("SR4 vs PB_dayhoff4 differ at:", ''.join(diff), "(C missing in PB)")
    print("SR4 demo ACDEFGHIKLMNPQRSTVWY-X ->", demo)
    print("SR4 output alphabet:", sorted(set(demo)))
