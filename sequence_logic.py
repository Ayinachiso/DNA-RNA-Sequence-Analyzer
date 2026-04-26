from __future__ import annotations

from collections import Counter
from typing import Any, Dict, List, Optional

RNA_CODON_TABLE: Dict[str, str] = {
    "UUU": "Phenylalanine",
    "UUC": "Phenylalanine",
    "UUA": "Leucine",
    "UUG": "Leucine",
    "UCU": "Serine",
    "UCC": "Serine",
    "UCA": "Serine",
    "UCG": "Serine",
    "UAU": "Tyrosine",
    "UAC": "Tyrosine",
    "UAA": "Stop",
    "UAG": "Stop",
    "UGU": "Cysteine",
    "UGC": "Cysteine",
    "UGA": "Stop",
    "UGG": "Tryptophan",
    "CUU": "Leucine",
    "CUC": "Leucine",
    "CUA": "Leucine",
    "CUG": "Leucine",
    "CCU": "Proline",
    "CCC": "Proline",
    "CCA": "Proline",
    "CCG": "Proline",
    "CAU": "Histidine",
    "CAC": "Histidine",
    "CAA": "Glutamine",
    "CAG": "Glutamine",
    "CGU": "Arginine",
    "CGC": "Arginine",
    "CGA": "Arginine",
    "CGG": "Arginine",
    "AUU": "Isoleucine",
    "AUC": "Isoleucine",
    "AUA": "Isoleucine",
    "AUG": "Methionine",
    "ACU": "Threonine",
    "ACC": "Threonine",
    "ACA": "Threonine",
    "ACG": "Threonine",
    "AAU": "Asparagine",
    "AAC": "Asparagine",
    "AAA": "Lysine",
    "AAG": "Lysine",
    "AGU": "Serine",
    "AGC": "Serine",
    "AGA": "Arginine",
    "AGG": "Arginine",
    "GUU": "Valine",
    "GUC": "Valine",
    "GUA": "Valine",
    "GUG": "Valine",
    "GCU": "Alanine",
    "GCC": "Alanine",
    "GCA": "Alanine",
    "GCG": "Alanine",
    "GAU": "Aspartic acid",
    "GAC": "Aspartic acid",
    "GAA": "Glutamic acid",
    "GAG": "Glutamic acid",
    "GGU": "Glycine",
    "GGC": "Glycine",
    "GGA": "Glycine",
    "GGG": "Glycine",
}

AMINO_ACID_DETAILS: Dict[str, Dict[str, Any]] = {
    "Alanine": {
        "three_letter": "Ala",
        "one_letter": "A",
        "group": "Nonpolar",
        "mass": 89.09,
    },
    "Arginine": {
        "three_letter": "Arg",
        "one_letter": "R",
        "group": "Positively charged",
        "mass": 174.20,
    },
    "Asparagine": {
        "three_letter": "Asn",
        "one_letter": "N",
        "group": "Polar",
        "mass": 132.12,
    },
    "Aspartic acid": {
        "three_letter": "Asp",
        "one_letter": "D",
        "group": "Negatively charged",
        "mass": 133.10,
    },
    "Cysteine": {
        "three_letter": "Cys",
        "one_letter": "C",
        "group": "Polar",
        "mass": 121.15,
    },
    "Glutamine": {
        "three_letter": "Gln",
        "one_letter": "Q",
        "group": "Polar",
        "mass": 146.15,
    },
    "Glutamic acid": {
        "three_letter": "Glu",
        "one_letter": "E",
        "group": "Negatively charged",
        "mass": 147.13,
    },
    "Glycine": {
        "three_letter": "Gly",
        "one_letter": "G",
        "group": "Nonpolar",
        "mass": 75.07,
    },
    "Histidine": {
        "three_letter": "His",
        "one_letter": "H",
        "group": "Positively charged",
        "mass": 155.16,
    },
    "Isoleucine": {
        "three_letter": "Ile",
        "one_letter": "I",
        "group": "Nonpolar",
        "mass": 131.17,
    },
    "Leucine": {
        "three_letter": "Leu",
        "one_letter": "L",
        "group": "Nonpolar",
        "mass": 131.17,
    },
    "Lysine": {
        "three_letter": "Lys",
        "one_letter": "K",
        "group": "Positively charged",
        "mass": 146.19,
    },
    "Methionine": {
        "three_letter": "Met",
        "one_letter": "M",
        "group": "Nonpolar",
        "mass": 149.21,
    },
    "Phenylalanine": {
        "three_letter": "Phe",
        "one_letter": "F",
        "group": "Aromatic",
        "mass": 165.19,
    },
    "Proline": {
        "three_letter": "Pro",
        "one_letter": "P",
        "group": "Nonpolar",
        "mass": 115.13,
    },
    "Serine": {
        "three_letter": "Ser",
        "one_letter": "S",
        "group": "Polar",
        "mass": 105.09,
    },
    "Threonine": {
        "three_letter": "Thr",
        "one_letter": "T",
        "group": "Polar",
        "mass": 119.12,
    },
    "Tryptophan": {
        "three_letter": "Trp",
        "one_letter": "W",
        "group": "Aromatic",
        "mass": 204.23,
    },
    "Tyrosine": {
        "three_letter": "Tyr",
        "one_letter": "Y",
        "group": "Aromatic",
        "mass": 181.19,
    },
    "Valine": {
        "three_letter": "Val",
        "one_letter": "V",
        "group": "Nonpolar",
        "mass": 117.15,
    },
}


def normalize_sequence(raw_sequence: str) -> str:
    # People usually paste with spaces/new lines, so I remove that noise first.
    return "".join(base.upper() for base in raw_sequence if not base.isspace())


def detect_sequence_type(sequence: str) -> Dict[str, Any]:
    # If nothing was sent, we stop early and explain it clearly.
    if not sequence:
        return {
            "status": "invalid",
            "sequence_type": "Invalid",
            "invalid_characters": [],
            "explanation": "No nucleotide sequence was provided.",
        }

    sequence_letters = set(sequence)
    dna_letters = set("ATCG")
    rna_letters = set("AUCG")
    allowed_letters = dna_letters | rna_letters

    invalid_characters = sorted(sequence_letters - allowed_letters)
    if invalid_characters:
        # This helps users see exactly why their sequence failed validation.
        invalid_display = ", ".join(invalid_characters)
        return {
            "status": "invalid",
            "sequence_type": "Invalid",
            "invalid_characters": invalid_characters,
            "explanation": (
                "The sequence contains unsupported characters: "
                f"{invalid_display}. Only A, T, C, G, and U are allowed."
            ),
        }

    has_t_base = "T" in sequence_letters
    has_u_base = "U" in sequence_letters
    if has_t_base and has_u_base:
        # Mixed T and U means we cannot safely call it DNA or RNA.
        return {
            "status": "invalid",
            "sequence_type": "Invalid",
            "invalid_characters": ["T/U mix"],
            "explanation": (
                "The sequence contains both T and U, so it cannot be classified as a pure "
                "DNA or RNA strand."
            ),
        }

    if has_u_base:
        return {
            "status": "ok",
            "sequence_type": "RNA",
            "invalid_characters": [],
            "explanation": (
                "The sequence was classified as RNA because it uses RNA nucleotide bases "
                "(A, U, C, and G)."
            ),
        }

    if has_t_base:
        return {
            "status": "ok",
            "sequence_type": "DNA",
            "invalid_characters": [],
            "explanation": (
                "The sequence was classified as DNA because it uses DNA nucleotide bases "
                "(A, T, C, and G)."
            ),
        }

    return {
        "status": "ok",
        "sequence_type": "DNA",
        "invalid_characters": [],
        "explanation": (
            "The sequence contains only A, C, and G. Since there is no U, the analyzer "
            "treats this as DNA by default."
        ),
    }


def transcribe_sequence(
    sequence: str,
    sequence_type: str,
    dna_strand: str = "non-template",
) -> Dict[str, Any]:
    # If input is already RNA, we reuse it directly as mRNA.
    if sequence_type == "RNA":
        return {
            "status": "ok",
            "input_sequence": sequence,
            "mrna_sequence": sequence,
            "dna_strand_used": "not-applicable",
            "explanation": (
                "No transcription was needed because the input was already RNA. The same "
                "sequence is used directly as mRNA."
            ),
        }

    if sequence_type != "DNA":
        return {
            "status": "skipped",
            "input_sequence": sequence,
            "mrna_sequence": "",
            "dna_strand_used": "unknown",
            "explanation": "Transcription was skipped because the sequence type is invalid.",
        }

    strand_choice = dna_strand if dna_strand in {"template", "non-template"} else "non-template"

    if strand_choice == "template":
        dna_to_rna_pair = {"A": "U", "T": "A", "C": "G", "G": "C"}
        mrna_sequence = "".join(dna_to_rna_pair[base] for base in sequence)
        explanation = (
            "Template DNA was used for transcription. Each DNA base was converted to its "
            "RNA complement (A->U, T->A, C->G, G->C)."
        )
    else:
        # Non-template strand is the coding strand, so only T needs to become U.
        mrna_sequence = sequence.replace("T", "U")
        explanation = (
            "Non-template DNA was used for transcription. The coding strand was copied and "
            "all T bases were replaced with U to produce mRNA."
        )

    return {
        "status": "ok",
        "input_sequence": sequence,
        "mrna_sequence": mrna_sequence,
        "dna_strand_used": strand_choice,
        "explanation": explanation,
    }


def _split_codons(mrna_sequence: str, frame_offset: int = 0) -> Dict[str, Any]:
    # This helper lets me split codons from any reading frame, not just base 1.
    frame_text = mrna_sequence[frame_offset:]
    usable_length = len(frame_text) - (len(frame_text) % 3)
    codon_groups = [frame_text[index : index + 3] for index in range(0, usable_length, 3)]
    extra_bases = frame_text[usable_length:]
    leading_bases = mrna_sequence[:frame_offset]
    return {
        "codons": codon_groups,
        "leftover_bases": extra_bases,
        "leading_bases": leading_bases,
    }


def _pick_reading_frame(mrna_sequence: str) -> int:
    # Biologically, ribosome scans for AUG first, then translation follows that frame.
    first_aug_base_index = mrna_sequence.find("AUG")
    if first_aug_base_index == -1:
        return 0
    return first_aug_base_index % 3


def translate_mrna(mrna_sequence: str) -> Dict[str, Any]:
    if not mrna_sequence:
        return {
            "status": "skipped",
            "codon_map": [],
            "amino_acids": [],
            "start_codon_position": None,
            "stop_codon_position": None,
            "leftover_bases": "",
            "explanation": "Translation was skipped because no mRNA sequence was available.",
        }

    reading_frame_offset = _pick_reading_frame(mrna_sequence)
    codon_parts = _split_codons(mrna_sequence, frame_offset=reading_frame_offset)
    codon_list: List[str] = codon_parts["codons"]
    leftover_bases: str = codon_parts["leftover_bases"]
    leading_bases: str = codon_parts["leading_bases"]

    first_start_base_index = mrna_sequence.find("AUG")

    first_start_index: Optional[int] = next(
        (i for i, codon in enumerate(codon_list) if codon == "AUG"),
        None,
    )
    first_stop_index: Optional[int] = None

    codon_map: List[Dict[str, Any]] = []
    amino_acids: List[str] = []
    translation_is_running = False
    stop_was_found = False

    # I only build the protein from AUG until the first in-frame stop codon.
    for index, codon in enumerate(codon_list):
        amino_acid = RNA_CODON_TABLE.get(codon, "Unknown")

        if first_start_index is None:
            role = "No start codon"
        elif stop_was_found:
            role = "After stop codon"
        elif index < first_start_index:
            role = "Before start codon"
        elif index == first_start_index:
            role = "Start codon"
            translation_is_running = True
        elif amino_acid == "Stop":
            role = "Stop codon"
        else:
            role = "Coding codon"

        if translation_is_running and not stop_was_found:
            if amino_acid == "Stop":
                stop_was_found = True
                first_stop_index = index
            elif amino_acid != "Unknown":
                amino_acids.append(amino_acid)

        codon_map.append(
            {
                "position": index + 1,
                "base_start": reading_frame_offset + (index * 3) + 1,
                "codon": codon,
                "amino_acid": amino_acid,
                "role": role,
            }
        )

    if first_start_index is None:
        explanation = (
            "Translation could not build a protein because no AUG (start codon) was found "
            "in the mRNA sequence."
        )
    elif first_stop_index is None:
        explanation = (
            "Translation started at AUG and continued through the available codons. No stop "
            "codon was encountered in-frame."
        )
    else:
        explanation = (
            f"Translation started at codon {first_start_index + 1} and stopped at codon "
            f"{first_stop_index + 1} when a stop codon was reached."
        )

    if first_start_base_index != -1 and reading_frame_offset > 0:
        explanation += (
            f" Reading frame {reading_frame_offset + 1} was used so the first AUG start "
            "codon stayed in frame."
        )

    if leading_bases:
        explanation += (
            f" The first {len(leading_bases)} base(s) were outside the selected frame and "
            "were not translated."
        )

    if leftover_bases:
        # I keep this note so users know we did not silently drop information.
        explanation += (
            f" The final {len(leftover_bases)} base(s) were ignored because translation "
            "uses full codons only."
        )

    return {
        "status": "ok",
        "codon_map": codon_map,
        "amino_acids": amino_acids,
        "start_codon_position": None if first_start_index is None else first_start_index + 1,
        "stop_codon_position": None if first_stop_index is None else first_stop_index + 1,
        "start_base_position": None if first_start_base_index == -1 else first_start_base_index + 1,
        "reading_frame": reading_frame_offset + 1,
        "leftover_bases": leftover_bases,
        "explanation": explanation,
    }


def build_polypeptide_chain(amino_acids: List[str]) -> Dict[str, Any]:
    if not amino_acids:
        return {
            "status": "empty",
            "chain": [],
            "explanation": (
                "No amino acids were produced from translation, so no polypeptide chain "
                "could be formed."
            ),
        }

    # This keeps each residue with short code, one-letter code, class, and mass.
    residue_chain = []
    for position, amino_acid in enumerate(amino_acids, start=1):
        amino_info = AMINO_ACID_DETAILS.get(
            amino_acid,
            {
                "three_letter": "Unk",
                "one_letter": "X",
                "group": "Unknown",
                "mass": 0.0,
            },
        )
        residue_chain.append(
            {
                "position": position,
                "full_name": amino_acid,
                "three_letter": amino_info["three_letter"],
                "one_letter": amino_info["one_letter"],
                "group": amino_info["group"],
                "mass": amino_info["mass"],
            }
        )

    explanation = (
        f"A polypeptide chain of {len(residue_chain)} amino acid residue(s) was assembled from the "
        "translated codons."
    )

    return {"status": "ok", "chain": residue_chain, "explanation": explanation}


def characterize_protein(chain: List[Dict[str, Any]]) -> Dict[str, Any]:
    if not chain:
        return {
            "status": "empty",
            "one_letter_sequence": "",
            "three_letter_sequence": "",
            "length": 0,
            "estimated_molecular_weight": 0.0,
            "group_distribution": {},
            "description": (
                "No protein could be characterized because the amino-acid chain is empty."
            ),
        }

    one_letter_sequence = "".join(residue["one_letter"] for residue in chain)
    three_letter_sequence = "-".join(residue["three_letter"] for residue in chain)
    group_distribution = dict(Counter(residue["group"] for residue in chain))

    # Peptide bonds remove water, so I subtract that to estimate final mass.
    raw_mass = sum(float(residue["mass"]) for residue in chain)
    if len(chain) > 1:
        raw_mass -= 18.015 * (len(chain) - 1)

    # Dominant group gives a quick feel for the overall chemical profile.
    dominant_group = max(group_distribution, key=group_distribution.get)
    description = (
        f"This protein has {len(chain)} residue(s). The dominant amino-acid class is "
        f"{dominant_group.lower()}, and the estimated molecular weight is "
        f"{raw_mass:.2f} Da."
    )

    return {
        "status": "ok",
        "one_letter_sequence": one_letter_sequence,
        "three_letter_sequence": three_letter_sequence,
        "length": len(chain),
        "estimated_molecular_weight": round(raw_mass, 2),
        "group_distribution": group_distribution,
        "description": description,
    }


def analyze_sequence(sequence: str, dna_strand: str = "non-template") -> Dict[str, Any]:
    # This method runs the whole pipeline from start to finish.
    cleaned_sequence = normalize_sequence(sequence)
    detected_type = detect_sequence_type(cleaned_sequence)

    analysis_result: Dict[str, Any] = {
        "normalized_sequence": cleaned_sequence,
        "detection": detected_type,
        "transcription": {
            "status": "skipped",
            "input_sequence": cleaned_sequence,
            "mrna_sequence": "",
            "dna_strand_used": "unknown",
            "explanation": "Transcription has not been performed yet.",
        },
        "translation": {
            "status": "skipped",
            "codon_map": [],
            "amino_acids": [],
            "start_codon_position": None,
            "stop_codon_position": None,
            "leftover_bases": "",
            "explanation": "Translation has not been performed yet.",
        },
        "amino_acids": {
            "status": "empty",
            "chain": [],
            "explanation": "No polypeptide chain has been formed yet.",
        },
        "protein": {
            "status": "empty",
            "one_letter_sequence": "",
            "three_letter_sequence": "",
            "length": 0,
            "estimated_molecular_weight": 0.0,
            "group_distribution": {},
            "description": "No protein has been characterized yet.",
        },
    }

    if detected_type["status"] != "ok":
        # If detection fails, later stages are intentionally skipped with clear reasons.
        analysis_result["transcription"]["explanation"] = (
            "Transcription was skipped because the sequence did not pass validation."
        )
        analysis_result["translation"]["explanation"] = (
            "Translation was skipped because mRNA could not be generated from an invalid "
            "sequence."
        )
        analysis_result["amino_acids"]["explanation"] = (
            "Amino-acid formation was skipped because no translation products were available."
        )
        analysis_result["protein"]["description"] = (
            "Protein characterization was skipped because no amino-acid chain was produced."
        )
        return analysis_result

    transcription_step = transcribe_sequence(
        sequence=cleaned_sequence,
        sequence_type=detected_type["sequence_type"],
        dna_strand=dna_strand,
    )
    translation_step = translate_mrna(transcription_step["mrna_sequence"])
    amino_acid_step = build_polypeptide_chain(translation_step["amino_acids"])
    protein_step = characterize_protein(amino_acid_step["chain"])

    analysis_result["transcription"] = transcription_step
    analysis_result["translation"] = translation_step
    analysis_result["amino_acids"] = amino_acid_step
    analysis_result["protein"] = protein_step
    return analysis_result
