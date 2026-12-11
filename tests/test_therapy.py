from itertools import zip_longest
from typing import Sequence

import pytest
from mutalyzer.description import Description

from gtgt.mutalyzer import init_description
from gtgt.therapy import (
    Therapy,
    TherapyReport,
    _exon_string,
    skip_adjacent_exons,
    sliding_window,
)
from gtgt.transcript import Allele
from gtgt.variant import Variant

EXON_DESCRIPTION = [
    ([2], "exon 2"),
    ([3, 5], "exons 3 and 5"),
    ([3, 4, 5, 6], "exons 3, 4, 5 and 6"),
]


def SDHD_description() -> Description:
    """SDHD, on the forward strand"""
    return init_description("ENST00000375549.8:c.=")


def WT1_description() -> Description:
    """WT1, on the reverse strand"""
    return init_description("ENST00000452863.10:c.=")


@pytest.mark.parametrize("exons, expected", EXON_DESCRIPTION)
def test_exon_string(exons: Sequence[int], expected: str) -> None:
    assert _exon_string(exons) == expected


def test_one_adjacent_exonskip_forward() -> None:
    d = SDHD_description()
    results = [
        # Internal RNA coordinates for ENST00000375549.8:r.53_169del
        Variant(87, 204),
        # Internal RNA coordinates for ENST00000375549.8:c.170_314del
        Variant(204, 349),
    ]
    allele = Allele(rna="ENST00000375549.8:r.=", dna="ENST00000375549.8:c.=")
    for output, expected in zip_longest(skip_adjacent_exons(allele), results):
        assert output.rna_variants == [expected]


def test_two_adjacent_exonskip_SDHD() -> None:
    allele = Allele(rna="ENST00000375549.8:r.=", dna="ENST00000375549.8:c.=")
    results = [
        # Internal RNA coordinates for ENST00000375549.8:c.53_314del",
        Variant(87, 349)
    ]
    for output, expected in zip_longest(
        skip_adjacent_exons(allele, number_to_skip=2), results
    ):
        assert output.rna_variants == [expected]


def test_no_possible_exonskip_SDHD() -> None:
    """
    GIVEN a transcript with 4 exons (2 can be skipped)
    WHEN we try to skip 3 adjacent exons
    THEN we should get an empty list of therapies
    """
    rna = "ENST00000375549.8:r.="
    dna = "ENST00000375549.8:c.="
    allele = Allele(rna=rna, dna=dna)
    assert list(skip_adjacent_exons(allele, number_to_skip=3)) == list()


def test_one_adjacent_exonskip_WT1() -> None:
    results = [
        # ENST00000452863.10:r.662_784del
        [Variant(start=2068, end=2191, inserted="", deleted="")],
        # ENST00000452863.10:r.785_887del
        [Variant(start=1965, end=2068, inserted="", deleted="")],
        # ENST00000452863.10:r.888_965del
        [Variant(start=1887, end=1965, inserted="", deleted="")],
        # ENST00000452863.10:r.966_1016del
        [Variant(start=1836, end=1887, inserted="", deleted="")],
        # ENST00000452863.10:r.1017_1113del
        [Variant(start=1739, end=1836, inserted="", deleted="")],
        # ENST00000452863.10:r.1114_1264del
        [Variant(start=1588, end=1739, inserted="", deleted="")],
        # ENST00000452863.10:r.1265_1354del
        [Variant(start=1498, end=1588, inserted="", deleted="")],
        # ENST00000452863.10:r.1355_1447del
        [Variant(start=1405, end=1498, inserted="", deleted="")],
    ]
    rna = "ENST00000452863.10:r.="
    dna = "ENST00000452863.10:c.="
    allele = Allele(rna=rna, dna=dna)
    for output, expected in zip_longest(skip_adjacent_exons(allele), results):
        assert output.rna_variants == expected


def test_two_adjacent_exonskip_WT1() -> None:
    results = [
        # ENST00000452863.10:r.662_887del
        [Variant(start=1965, end=2191, inserted="", deleted="")],
        # ENST00000452863.10:r.785_965del
        [Variant(start=1887, end=2068, inserted="", deleted="")],
        # ENST00000452863.10:r.888_1016del
        [Variant(start=1836, end=1965, inserted="", deleted="")],
        # ENST00000452863.10:r.966_1113del
        [Variant(start=1739, end=1887, inserted="", deleted="")],
        # ENST00000452863.10:r.1017_1264del
        [Variant(start=1588, end=1836, inserted="", deleted="")],
        # ENST00000452863.10:r.1114_1354del
        [Variant(start=1498, end=1739, inserted="", deleted="")],
        # ENST00000452863.10:r.1265_1447del
        [Variant(start=1405, end=1588, inserted="", deleted="")],
    ]
    rna = "ENST00000452863.10:r.="
    dna = "ENST00000452863.10:c.="
    allele = Allele(rna=rna, dna=dna)
    for output, expected in zip_longest(skip_adjacent_exons(allele, 2), results):
        assert output.rna_variants == expected


def test_sliding_window_size_one() -> None:
    s = "ABCDEF"
    # assert list(sliding_window(s, 1)) == [[x] for x in "A B C D E F".split()]
    assert list(sliding_window(s, 1)) == [["A"], ["B"], ["C"], ["D"], ["E"], ["F"]]


def test_sliding_window_size_2() -> None:
    s = "ABCDEF"
    assert list(sliding_window(s, 2)) == [
        ["A", "B"],
        ["B", "C"],
        ["C", "D"],
        ["D", "E"],
        ["E", "F"],
    ]


def test_TherapyReport_from_Therapy() -> None:
    # Use HGVS to initialize the Allele
    dna = "ENST00000452863.10:c.662_784del"
    rna = "ENST00000452863.10:r.662_784del"
    protein = "ENST00000452863.10:p.222_262del"

    dna_offset = 32_387_774

    allele = Allele(rna=rna, dna=dna, identifier="ENST00000452863.10")
    therapy = Therapy(
        name="Test therapy",
        description="This is a description of this very fancy therapy",
        # These are the variants from the HGVS on their respective internal coordinate systems
        rna_variants=[Variant(start=2068, end=2191, inserted="", deleted="")],
        dna_variants=[Variant(start=40722, end=40845, inserted="", deleted="")],
    )

    report = TherapyReport.from_therapy(therapy, allele)

    assert report.name == therapy.name
    # Check the HGVS descriptions from Allele.dna/ Allele.rna
    assert report.hgvsc == dna
    assert report.hgvsr == rna
    assert report.hgvsp == protein

    # Test that the correct DNA and RNA variants are stored in the TherapyReport
    assert report.dna_variants == [
        Variant(
            start=40722 + dna_offset, end=40845 + dna_offset, inserted="", deleted=""
        )
    ]
    assert report.rna_variants == [
        Variant(start=2068, end=2191, inserted="", deleted="")
    ]
