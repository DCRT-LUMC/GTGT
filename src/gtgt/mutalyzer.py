import dataclasses
import logging
from copy import deepcopy
from typing import Any, Mapping, Sequence, TypeVar

import Levenshtein
import mutalyzer_hgvs_parser
from Bio.Seq import Seq
from mutalyzer.converter.to_hgvs_coordinates import to_hgvs_locations
from mutalyzer.converter.to_rna import to_rna_protein_coordinates
from mutalyzer.converter.variants_de_to_hgvs import (
    delins_to_del,
    delins_to_delins,
    delins_to_duplication,
    delins_to_insertion,
    delins_to_repeat,
    delins_to_substitution,
    get_end,
    get_start,
    is_duplication,
    is_repeat,
)
from mutalyzer.description import Description
from mutalyzer.description_model import (
    get_reference_id,
    get_selector_id,
    variants_to_description,
)
from mutalyzer.protein import (
    extract_sequences,
    get_protein_description,
    in_frame_description,
    slice_seq,
)
from mutalyzer.reference import get_protein_selector_model
from mutalyzer.util import get_inserted_sequence, get_location_length
from mutalyzer_crossmapper import Coding
from mutalyzer_mutator import mutate
from mutalyzer_mutator.util import reverse_complement
from pydantic import BaseModel, model_validator
from typing_extensions import NewType

logger = logging.getLogger(__name__)

from .variant import Variant, combine_variants_deletion

# Mutalyzer Variant dictionary
Variant_Dict = NewType("Variant_Dict", Mapping[str, Any])


def add_trailing_ns(sequence: str) -> str:
    remainder = len(sequence) % 3
    if remainder != 0:
        sequence = sequence + "N" * (3 - len(sequence) % 3)
    return sequence


def chrom_to_nc(chrom: str) -> str:
    """Convert chromosome name (e.g. 11, chr11) to NC

    If the NC cannot be found, it returns chr
    """
    mapping = {
        "chr1": "NC_000001.11",
        "chr2": "NC_000002.12",
        "chr3": "NC_000003.12",
        "chr4": "NC_000004.12",
        "chr5": "NC_000005.10",
        "chr6": "NC_000006.12",
        "chr7": "NC_000007.14",
        "chr8": "NC_000008.11",
        "chr9": "NC_000009.12",
        "chr10": "NC_000010.11",
        "chr11": "NC_000011.10",
        "chr12": "NC_000012.12",
        "chr13": "NC_000013.11",
        "chr14": "NC_000014.9",
        "chr15": "NC_000015.10",
        "chr16": "NC_000016.10",
        "chr17": "NC_000017.11",
        "chr18": "NC_000018.10",
        "chr19": "NC_000019.10",
        "chr20": "NC_000020.11",
        "chr21": "NC_000021.9",
        "chr22": "NC_000022.11",
        "chrX": "NC_000023.11",
        "chrY": "NC_000024.10",
        "chrMT": "NC_012920.1",
        "1": "NC_000001.11",
        "2": "NC_000002.12",
        "3": "NC_000003.12",
        "4": "NC_000004.12",
        "5": "NC_000005.10",
        "6": "NC_000006.12",
        "7": "NC_000007.14",
        "8": "NC_000008.11",
        "9": "NC_000009.12",
        "10": "NC_000010.11",
        "11": "NC_000011.10",
        "12": "NC_000012.12",
        "13": "NC_000013.11",
        "14": "NC_000014.9",
        "15": "NC_000015.10",
        "16": "NC_000016.10",
        "17": "NC_000017.11",
        "18": "NC_000018.10",
        "19": "NC_000019.10",
        "20": "NC_000020.11",
        "21": "NC_000021.9",
        "22": "NC_000022.11",
        "X": "NC_000023.11",
        "Y": "NC_000024.10",
        "MT": "NC_012920.1",
    }

    return mapping.get(chrom, chrom)


CHROMOSOME_ASSEMBLY = {
    "NC_000001.11": "GRCh38",
    "NC_000002.12": "GRCh38",
    "NC_000003.12": "GRCh38",
    "NC_000004.12": "GRCh38",
    "NC_000005.10": "GRCh38",
    "NC_000006.12": "GRCh38",
    "NC_000007.14": "GRCh38",
    "NC_000008.11": "GRCh38",
    "NC_000009.12": "GRCh38",
    "NC_000010.11": "GRCh38",
    "NC_000011.10": "GRCh38",
    "NC_000012.12": "GRCh38",
    "NC_000013.11": "GRCh38",
    "NC_000014.9": "GRCh38",
    "NC_000015.10": "GRCh38",
    "NC_000016.10": "GRCh38",
    "NC_000017.11": "GRCh38",
    "NC_000018.10": "GRCh38",
    "NC_000019.10": "GRCh38",
    "NC_000020.11": "GRCh38",
    "NC_000021.9": "GRCh38",
    "NC_000022.11": "GRCh38",
    "NC_000023.11": "GRCh38",
    "NC_000024.10": "GRCh38",
    "NC_012920.1": "GRCh38",
}


def sequence_from_description(d: Description) -> str:
    """Return the sequence form a description"""
    _id = d.input_model["reference"]["id"]
    sequence: str = d.references[_id]["sequence"]["seq"]
    return sequence


class HGVS(BaseModel):
    description: str

    model_config = {
        "json_schema_extra": {
            "examples": [
                {
                    "description": "ENST00000357033.9:c.6439_6614del",
                }
            ]
        }
    }

    @model_validator(mode="after")
    def hgvs_parser(self) -> "HGVS":
        """Parse the HGVS description with mutalyzer-hgvs-parser"""
        hgvs_error = (
            mutalyzer_hgvs_parser.exceptions.UnexpectedCharacter,
            mutalyzer_hgvs_parser.exceptions.UnexpectedEnd,
        )
        try:
            mutalyzer_hgvs_parser.to_model(self.description)
        except hgvs_error as e:
            raise ValueError(e)
        return self


def de_to_hgvs(variants: Any, sequences: Any) -> Sequence[Variant_Dict]:
    """
    Convert the description extractor variants to an HGVS format (e.g., a
    deletion insertion of one nucleotide is converted to a substitution).

    MODIFIED from mutalyzer to not perform the 3' shift
    """
    if len(variants) == 1 and variants[0].get("type") == "equal":
        new_variant = deepcopy(variants[0])
        new_variant.pop("location")
        return [new_variant]

    new_variants = []
    for variant in variants:
        if variant.get("type") == "inversion":
            new_variants.append(deepcopy(variant))
        elif variant.get("type") == "deletion_insertion":
            inserted_sequence = get_inserted_sequence(variant, sequences)
            if len(inserted_sequence) == 0:
                new_variants.append(delins_to_del(variant))
            elif (
                get_location_length(variant["location"]) == len(inserted_sequence) == 1
            ):
                new_variants.append(delins_to_substitution(variant, sequences))
            elif is_repeat(variant, sequences):
                new_variants.append(delins_to_repeat(variant, sequences))
            elif is_duplication(variant, sequences):
                new_variants.append(delins_to_duplication(variant, sequences))
            elif get_start(variant["location"]) == get_end(variant["location"]):
                new_variants.append(delins_to_insertion(variant))
            else:
                new_variants.append(delins_to_delins(variant))

    return new_variants


def variants_to_hgvs(d: Description, variants: list[Variant]) -> str:
    """Generate HGVS description for the specified variants"""
    # Get the coordinate system
    coordinate = d.corrected_model["coordinate_system"]
    identifier = d.input_description.split(f":{coordinate}.")[0]

    # Convert the variants to delins model for mutalyzer
    delins_model = [v.to_model() for v in variants]

    # Invert the deleted sequence if the transcript is on the reverse strand
    if d.is_inverted():
        for delins in delins_model:
            if "deleted" in delins:
                _del = delins["deleted"][0]
                _del["sequence"] = Variant._reverse_complement(_del["sequence"])
                _del["inverted"] = True

    # I'm not sure this conversion does anything
    variant_models = de_to_hgvs(delins_model, d.get_sequences())

    ref_id = get_reference_id(d.corrected_model)
    selector_id = get_selector_id(d.corrected_model)

    selector_model = get_protein_selector_model(
        reference=d.references[ref_id]["annotations"], selector_id=selector_id
    )

    description_model = {
        "type": "description_dna",
        "reference": {"id": ref_id, "selector": {"id": ref_id}},
        "coordinate_system": "c",
        "variants": variant_models,
    }

    cdot_locations = to_hgvs_locations(
        description_model,
        d.references,
        selector_model=selector_model,
    )["variants"]

    # Get the coordinate system
    coordinate = d.corrected_model["coordinate_system"]
    identifier = d.input_description.split(f":{coordinate}.")[0]

    # Get the variants
    new_variants = variants_to_description(cdot_locations)

    # Create the new HGVS
    new_hgvs = f"{identifier}:{coordinate}.{new_variants}"
    return new_hgvs


def variants_to_protein(d: Description, variants: list[Variant]) -> str:
    """Determine the protein sequence from a list of variants"""

    # We only support RNA variants
    if (coordinate := d.input_model["coordinate_system"]) != "r":
        raise ValueError(f"Protein prediction is not supported for '{coordinate}.'")

    variant_models = [Variant.to_model(v) for v in variants]
    sequences = extract_sequences(d.references)

    # Get reference
    ref_id = d.references["reference"]["annotations"]["id"]
    dna_ref_seq = sequences[ref_id]

    if ref_id.startswith("LRG_"):
        raise ValueError("LRG's are not supported")

    # Get the selector
    selector_id = get_selector_id(d.corrected_model)
    selector_model = get_protein_selector_model(
        d.references[ref_id]["annotations"], selector_id=selector_id
    )

    assert selector_model is not None

    exons = selector_model["exon"]
    cds = [selector_model["cds"][0][0], selector_model["cds"][0][1]]

    cds_seq = slice_seq(dna_ref_seq, exons, cds[0], cds[1])

    if selector_model["inverted"]:
        cds_seq = reverse_complement(cds_seq)
        cds_seq_ext = reverse_complement(slice_seq(dna_ref_seq, exons, 0, cds[1]))
    else:
        cds_seq_ext = slice_seq(dna_ref_seq, exons, cds[0])

    cds_variants, splice_site_hits = to_rna_protein_coordinates(
        variant_models, sequences, selector_model
    )

    cds_obs_seq = mutate({"reference": cds_seq_ext}, cds_variants)
    predicted = str(Seq(add_trailing_ns(cds_obs_seq)).translate())  # type: ignore
    first_stop = predicted.find("*")
    return predicted[: first_stop + 1]


def variants_to_protein_hgvs(d: Description, variants: list[Variant]) -> str:
    """Determine the protein HGVS description from a list of variants"""
    # We only support RNA variants
    if (coordinate := d.input_model["coordinate_system"]) != "r":
        raise ValueError(f"Protein prediction is not supported for '{coordinate}.'")

    return protein_prediction(d, variants)[0]


def to_cdot_hgvs(d: Description, variants: Sequence[Variant]) -> str:
    """Convert a list of _Variants to hgvs representation"""
    delins_model = [v.to_model() for v in variants]

    # Invert the deleted sequence if the transcript is on the reverse strand
    if d.is_inverted():
        for delins in delins_model:
            if "deleted" in delins:
                _del = delins["deleted"][0]
                _del["sequence"] = Variant._reverse_complement(_del["sequence"])
                _del["inverted"] = True

    variant_models = de_to_hgvs(delins_model, d.get_sequences())

    ref_id = get_reference_id(d.corrected_model)
    selector_id = get_selector_id(d.corrected_model)

    selector_model = get_protein_selector_model(
        reference=d.references[ref_id]["annotations"], selector_id=selector_id
    )

    description_model = {
        "type": "description_dna",
        "reference": {"id": ref_id, "selector": {"id": ref_id}},
        "coordinate_system": "c",
        "variants": variant_models,
    }

    cdot_locations = to_hgvs_locations(
        description_model,
        d.references,
        selector_model=selector_model,
    )["variants"]

    hgvs: str = variants_to_description(cdot_locations)
    return hgvs


def init_description(hgvs: str) -> Description:
    """
    Generate and initialize a Description for the specified HGVS

    Doesn't normalize the positions
    """
    d = Description(hgvs, stop_on_error=True)

    d.to_delins()
    d.de_hgvs_internal_indexing_model = d.delins_model
    d.construct_de_hgvs_internal_indexing_model()
    d.construct_de_hgvs_coordinates_model()
    d.construct_normalized_description()
    d.construct_protein_description()

    return d


def get_offset(d: Description) -> int:
    """
    Get the genomic offset for the internal coordinates of the Description

    This is only relevant for ENST transcripts, where the internal coordinate
    system starts from the start of the gene, not the start of the chromosome
    where the transcript is located
    """
    ref_id = get_reference_id(d.corrected_model)
    # Transcript on r. have their introns removed, which means that offset is
    # only valid for the first exon (on the genome, so the last exon for
    # transcripts on the reverse strand)
    if d.corrected_model["coordinate_system"] in "nr":
        raise ValueError(
            f"Offset is not valid for r. descriptions ({d.input_description})"
        )

    offset: int = (
        d.references.get(ref_id, {})
        .get("annotations", {})
        .get("qualifiers", {})
        .get("location_offset", 0)
    )
    return offset


def get_assembly_name(d: Description) -> str:
    """Extract the assembly name from a Description"""
    qualifiers = d.references["reference"]["annotations"]["qualifiers"]
    # ENS
    if "assembly_name" in qualifiers:
        return str(qualifiers["assembly_name"])

    # NC(NM)
    id = d.references["reference"]["annotations"]["id"]
    if id in CHROMOSOME_ASSEMBLY:
        return CHROMOSOME_ASSEMBLY[id]

    # NM
    raise ValueError(f"Unable to determine assembly for {d}")


def get_transcript_name(d: Description) -> str:
    """Extract the transcript name from a description"""
    name = d.get_selector_model()["id"]
    if name is None:
        raise ValueError(f"Unable to determine transcript name for {d}")
    else:
        return str(name)


def get_chrom_name(d: Description) -> str:
    # Try ensembl chromosome
    chrom = _get_ensembl_chrom_name(d)
    if chrom is not None:
        chrom = chrom_to_nc(chrom)
        if chrom is not None:
            return chrom

    # Try NCBI chromosome
    chrom = _get_ncbi_chrom_name(d)
    if chrom is not None:
        chrom = chrom_to_nc(chrom)
        if chrom is not None:
            return chrom

    raise RuntimeError(f"Unable to determine the chromosome for {d}")


def _get_ensembl_chrom_name(d: Description) -> str | None:
    ref_id = get_reference_id(d.corrected_model)
    chrom_name: str | None = (
        d.references.get(ref_id, {})
        .get("annotations", {})
        .get("qualifiers", {})
        .get("chromosome_number")
    )
    return chrom_name


def _get_ncbi_chrom_name(d: Description) -> str | None:
    chrom_name: str | None = d.input_model["reference"].get("id")
    return chrom_name


def get_strand(d: Description) -> str:
    # NM transcripts are on the forward strand by definition, and their strand
    # is not defined in the selector model from mutalyzer. Therefore, we set 1
    # as the default value.
    strand = d.get_selector_model()["location"].get("strand", 1)
    if strand == 1:
        return "+"
    elif strand == -1:
        return "-"
    else:
        raise ValueError(f"Unknown strand for Description object {d}")


def changed_protein_positions(
    reference: str, observed: str
) -> Sequence[tuple[int, int]]:
    """
    Extract the change protein positions (0 based)
    """
    deleted = list()
    for op in Levenshtein.opcodes(reference, observed):
        operation = op[0]
        ref_start = op[1]
        ref_end = op[2]

        if operation == "equal":
            continue
        elif operation == "insert":
            continue
        elif operation == "replace":
            deleted.append((ref_start, ref_end))
        elif operation == "delete":
            deleted.append((ref_start, ref_end))

    return deleted


def protein_prediction(
    d: Description, variants: Sequence[Variant]
) -> tuple[str, str, str]:
    """Call mutalyzer get_protein_description on a Description and list of Variants"""
    # Get required data structures from the Description
    ref_id = get_reference_id(d.corrected_model)
    selector_id = get_selector_id(d.corrected_model)
    selector_model = get_protein_selector_model(
        d.references[ref_id]["annotations"], selector_id=selector_id
    )

    # Convert the Variants to their delins model representation
    delins = [v.to_model() for v in variants]

    description, reference, predicted, *rest = get_protein_description(
        delins, d.references, selector_model
    )

    # If mutalyzer puts in an unknown protein prediction, we overwrite it
    if description.endswith(":p.?"):
        id = description.split(":p.?")[0]
        desc = in_frame_description(reference, predicted)[0]
        description = f"{id}:p.{desc}"

    return description, reference, predicted


def genomic_crossmapper(hgvs: str) -> Coding:
    """Create a genomic crossmapper for the hgvs description"""
    # First, we re-write the hgvs to c. to ensure we have the introns
    h = hgvs.replace(":r.", ":c.")
    d = init_description(h)

    # Get the offset of the exons
    offset = get_offset(d)

    # Get the exons on the genome
    exons = d.get_selector_model()["exon"]
    exons = [(start + offset, end + offset) for start, end in exons]

    # Get the cds on the genome
    cds = d.get_selector_model()["cds"]
    cds_start, cds_end = cds[0]
    cds_start += offset
    cds_end += offset
    cds = cds_start, cds_end

    return Coding(exons, cds, inverted=d.is_inverted())


def protein_to_genomic(
    protein_start: int, protein_end: int, hgvs: str
) -> tuple[int, int]:
    """Convert protein positions to genomic"""
    crossmap = genomic_crossmapper(hgvs)

    start = crossmap.protein_to_coordinate((protein_start + 1, 1, 0, 0, 0))
    end = crossmap.protein_to_coordinate((protein_end, 3, 0, 0, 0)) + 1

    if end < start:
        start, end = end - 1, start + 1

    return start, end


def transcript_crossmapper(d: Description) -> Coding:
    # Get the exons on the genome
    exons = d.get_selector_model()["exon"]
    exons = [(start, end) for start, end in exons]

    # Get the cds on the genome
    cds = d.get_selector_model()["cds"]
    cds_start, cds_end = cds[0]
    cds = cds_start, cds_end

    inverted = d.is_inverted()
    return Coding(exons, cds, inverted)


def range_in_coding(
    start: tuple[int, int, int, int], end: tuple[int, int, int, int]
) -> bool:
    """
    Determine if the specified (start, end) range falls within the coding region

    start, end are tuples from the mutalyzer Coding crossmapper
    """
    # First, we check the start position
    position, offset, region, upstream = start

    # The coding region starts at position 1
    if position < 1:
        return False

    if offset or region or upstream:
        return False

    # Next, we check the end position
    position, offset, region, upstream = end
    # offset can be 1, since the end of the range is non-inclusive
    if offset > 1 or region or upstream:
        return False

    return True


def genomic_to_transcript(
    start: int, end: int, genomic_crossmapper: Coding, transcript_crossmapper: Coding
) -> tuple[int, int]:
    """Convert between genomic and transcript coordinate_system

    Performs additional checks to ensure that the position is in the coding region
    """

    coding_start = genomic_crossmapper.coordinate_to_coding(start)
    coding_end = genomic_crossmapper.coordinate_to_coding(end)

    if not range_in_coding(coding_start, coding_end):
        msg = (
            f"Genomic range g.({start=}, {end=}) c.({coding_start=}, "
            f"{coding_end=}) is not fully inside the Coding region"
        )
        raise ValueError(msg)

    # Position on the internal coordinate system
    i_start = transcript_crossmapper.coding_to_coordinate(coding_start)
    i_end = transcript_crossmapper.coding_to_coordinate(coding_end)

    return i_start, i_end


def mutation_to_cds_effect(
    d: Description, variants: Sequence[Variant]
) -> list[tuple[int, int]]:
    """
    Determine the effect of the specified HGVS description on the CDS, on the genome

    Steps:
    - Use the protein prediction of mutalyzer to determine which protein
      residues are changed
    - Map this back to the genome to determine which protein annotations are no
      longer valid

    NOTE that the positions are 0 based, half open. Not to be confused with
    hgvs g. positions
    """
    # Determine the protein positions that were changed
    protein = protein_prediction(d, variants)
    reference, observed = protein[1], protein[2]

    # Create a crossmapper for the transcript
    crossmap = transcript_crossmapper(d)

    # Keep track of changed positions on the internal coordinate system of the
    # hgvs description
    changed_internal = list()

    for start, end in changed_protein_positions(reference, observed):
        # Calculate the nucleotide changed amino acids into a deletion in HGVS c. format

        start = crossmap.protein_to_coordinate((start + 1, 1, 0, 0, 0))
        end = crossmap.protein_to_coordinate((end, 3, 0, 0, 0)) + 1

        if end < start:
            start, end = end - 1, start + 1

        changed_internal.append((start, end))

    return changed_internal


def get_exons(
    description: Description, in_transcript_order: bool
) -> Sequence[tuple[int, int]]:
    """Get exons from a Mutalyzer Description object

    Positions are in the internal coordinate system
    """
    exons: Sequence[tuple[int, int]] = description.get_selector_model()["exon"]
    if in_transcript_order and description.is_inverted():
        return exons[::-1]

    return exons
