import pytest

from gtgt.transcript import MiniTranscript
from gtgt.variant import Variant

"""
Tests for getting the HGVS description from MiniTranscript use this fake
example transcript on the reverse strand.
The CDS starts in exon 2, and ends in exon 3

exons = [(110, 125), (160, 172), (208, 241), (300, 348)]
cds = [(163, 235)]

---- : Intron
==== : Exon
|||| : Coding exon
**** : Outside of transcript


100    110      124  140     160  163    171  200   208     234 240  280      300    347
v       v        v    v       v    v      v    v     v      v    v    v        v      v
********==========------------=====||||||||----------||||||||=====-------------========******
          exon4    intron3        exon3     intron2    exon2        intron1      exon1
        ^        ^    ^       ^    ^      ^    ^     ^      ^    ^    ^        ^      ^
        *18      *4   *4-16   *3   36     28   27+8  27     1    -6   -7+20    -7     -54

"""

Range = tuple[int, int]


@pytest.fixture
def mini_transcript() -> MiniTranscript:
    exons = [(110, 125), (160, 172), (208, 241), (300, 348)]
    cds = [(163, 235)]
    return MiniTranscript(
        inverted=True, sequence="", exons=exons, cds=cds, variants=list()
    )


@pytest.mark.parametrize(
    "variants, expected",
    # fmt: off
    [
        (  # No variants
            [],
            [(10, 20), (25, 35), (47, 50)],
        ),
        (  # SNPS don't change the size
            [Variant(10, 11, "A", "T"), Variant(20, 21, "A", "T")],
            [(10, 20), (25, 35), (47, 50)],
        ),
        (  # Variants after the features change nothing
            [Variant(70, 99)],
            [(10, 20), (25, 35), (47, 50)],
        ),
        (  # Insertion of 4 bp before the first feature
            [Variant(5, 5, inserted="ATCG")],
            [(14, 24), (29, 39), (51, 54)],
        ),
        (
            # Insertion of 4 bp just before the start of the second feature
            [Variant(24, 24, inserted="ATCG")],
            [(10, 20), (29, 39), (51, 54)],
        ),
        (
            # Insertion of 4 bp at the start of the second feature
            [Variant(25, 25, inserted="ATCG")],
            [(10, 20), (29, 39), (51, 54)],
        ),
        (
            # Insertion of 4 bp after the start of the second feature
            [Variant(26, 26, inserted="ATCG")],
            [(10, 20), (25, 39), (51, 54)],
        ),
        (
            # Insertion of 4 bp at the start of the second feature
            # Deletion at start of the third feature
            [Variant(25, 25, inserted="ATCG"), Variant(40, 45)],
            [(10, 20), (29, 39), (46, 49)],
        ),
        (
            # Insertion of 4 bp at the start of the second feature
            # Deletion inside the third feature
            [Variant(25, 25, inserted="ATCG"), Variant(48, 50)],
            [(10, 20), (29, 39), (51, 52)],
        ),
        # Deletion which contains the start of the second feature
        (
            [Variant(25,26)],
            [(10, 20), (25,34), (46, 49)]
        ),
        # Larger deletion which contains the start of the second feature
        (
            [Variant(22,26)],
            [(10, 20), (22,31), (43, 46)]
        ),
        # Deletion which contains end of the second feature
        (
            [Variant(35, 36)],
            [(10, 20), (25,35), (46, 49)]
        ),
        # Deletion which full contains the second feature
        (
            [Variant(25, 36)],
            [(10, 20), (25,25), (36, 39)]
        ),
        # Delins of size zero which contains the start of the second feature
        (
            [Variant(25, 26, inserted="A")],
            [(10, 20), (25,35), (47, 50)]
        ),
        # Delins of size +5 which contains the start of the second feature
        (
            [Variant(20, 26, inserted="A"*11)],
            [(10, 20), (20,40), (52, 55)]
        ),
        # Delins of size -5 which contains the start of the second feature
        (
            [Variant(20, 26, inserted="A")],
            [(10, 20), (20,30), (42, 45)]
        ),
        # Delins of size +5 which contains the end of the second feature
        (
            [Variant(20, 26, inserted="A")],
            [(10, 20), (20,30), (42, 45)]
        ),
        # Delins of size -5 which contains the end of the second feature
        (
            [Variant(31, 37, inserted="A")],
            [(10, 20), (25,31), (42, 45)]
        ),
        (
            [Variant(32, 48, inserted="A"*21)],
            [(10, 20), (25,32), (32, 55)]
        ),
        # Delins of size +5 which fully contains the second feature
        (
            [Variant(22, 42, inserted="A"*25)],
            [(10, 20), (22,22), (52, 55)]
        ),
        # Delins of size -5 which fully contains the second feature
        (
            [Variant(25, 37, inserted="A"*7)],
            [(10, 20), (25,25), (42, 45)]
        ),
    ],
    # fmt: on
)
def test_mutate_features(variants: list[Variant], expected: list[Range]) -> None:
    """Test mutating features (such as exons, CDS)"""
    features = [(10, 20), (25, 35), (47, 50)]
    assert MiniTranscript._mutate_features(features, variants) == expected
    # Test the variants in the reverse order
    assert MiniTranscript._mutate_features(features, variants[::-1]) == expected


@pytest.mark.parametrize(
    "variants, expected",
    # fmt: off
    [
        (   # No variants
            [],
            "0123456789"
        ),
        (   # An insertion
            [Variant(0, 0, inserted="A")],
            "A0123456789"
        ),
        (   # A SNPS
            [Variant(4, 5, inserted="A")],
            "0123A56789"
        ),
        (   # A deletion
            [Variant(6, 8)],
            "01234589"
        ),
        (  # Multiple variants
            # Deletion     Delins
            [Variant(0, 3), Variant(5, 9, inserted="AAAT")],
            "34AAAT9",
        ),
        (
            # An insertion at the exact end of the sequence
            [Variant(10, 10, "ATG")],
            "0123456789ATG",
        ),
    ],
)
# fmt: on
def test_mutate_sequence(variants: list[Variant], expected: str) -> None:
    """Test mutating a sequence"""
    sequence = "0123456789"
    assert MiniTranscript._mutate_sequence(sequence, variants) == expected


def test_mutate_sequence_variant_outside() -> None:
    """Test a mutation outside of the sequence"""
    sequence = "0123456789"
    variant = Variant(11, 11, "ATG")
    with pytest.raises(ValueError):
        MiniTranscript._mutate_sequence(sequence, [variant])


def test_mutate_sequence_variants_not_sorted() -> None:
    """Test that we fail if the variants are not sorted"""
    sequence = "0123456789"
    variants = [Variant(5, 5, "ATG"), Variant(1, 2, inserted="ATG")]
    with pytest.raises(ValueError):
        MiniTranscript._mutate_sequence(sequence, variants)


@pytest.mark.parametrize(
    "observed, hgvs",
    [
        # Repeat expansion
        #   vvv
        ("ATGGGCCA", "3_4G[3]"),
        # Repeat contraction
        #   v
        ("ATGCCA", "3_4G[1]"),
        # Repeat deletion
        ("ATCCA", "3_4del"),
        # Regular deletion
        ("AGGCCA", "2del"),
        # Amino acid change
        ("ACGGCCA", "2T>C"),
        # Delins
        ("ATCTGCA", "3_5delinsCTG"),
        # Insertion
        ("ATGGCCGTCGA", "6_7insGTCG"),
        # Multiple variants, insertion + change
        ("AGTGGCCT", "[1_2insG;7A>T]"),
    ],
)
def test_protein_hgvs(observed: str, hgvs: str) -> None:
    reference = "ATGGCCA"
    assert MiniTranscript._protein_hgvs(reference, observed) == hgvs


@pytest.mark.parametrize(
    "inverted, variant, should_raise",
    [
        # Forward, after the start
        (False, Variant(240, 245), False),
        # Forward, just after the start codon
        (False, Variant(166, 166), False),
        # Forward, just before the start codon
        (False, Variant(163, 163), False),
        # Forward, fully containing the start codon
        (False, Variant(160, 170), True),
        # Forward, partially overlapping the start codon (first base)
        (False, Variant(160, 164), True),
        # Forward, partially overlapping the start codon (last base)
        (False, Variant(166, 170), True),
        # Reverse, after the start codon
        (True, Variant(240, 250), False),
        # Reverse, just after the start codon
        (True, Variant(235, 236), False),
        # Reverse, just before the start codon
        (True, Variant(225, 231), False),
        # Reverse, full containing the start codon
        (True, Variant(225, 241), True),
        # Reverse, partially overlapping the start codon (first base)
        (True, Variant(231, 232), True),
        # Reverse, partially overlapping the start codon (last base)
        (True, Variant(233, 234), True),
    ],
)
def test_mutation_of_start_codon_forward(
    inverted: bool, variant: Variant, should_raise: bool
) -> None:
    """Raise an error when the start codon is mutated"""
    exons = [(110, 125), (160, 172), (208, 241), (300, 348)]
    cds = [(163, 235)]
    t = MiniTranscript(
        inverted=inverted, sequence="A" * 400, exons=exons, cds=cds, variants=[variant]
    )

    print()
    if should_raise:
        with pytest.raises(ValueError):
            t.get_coding_sequence()
    else:
        t.get_coding_sequence()
