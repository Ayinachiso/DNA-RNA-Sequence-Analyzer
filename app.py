from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path
from typing import Tuple

from flask import Flask, flash, render_template, request
from werkzeug.utils import secure_filename

from database_api import lookup_protein_matches
from sequence_logic import analyze_sequence

# Keep paths close to this file so the app works the same on any machine.
PROJECT_FOLDER = Path(__file__).resolve().parent
UPLOAD_FOLDER = PROJECT_FOLDER / "static" / "uploads"

# I keep uploads limited to text-like sequence files.
ACCEPTED_FILE_TYPES = {"txt", "fasta", "fa", "fna"}

UPLOAD_FOLDER.mkdir(parents=True, exist_ok=True)

app = Flask(__name__)
app.config["SECRET_KEY"] = os.getenv("FLASK_SECRET_KEY", "change-this-secret-key")
app.config["MAX_CONTENT_LENGTH"] = 2 * 1024 * 1024


def _is_allowed_upload(filename: str) -> bool:
    # Small safety check: extension must exist and be in our allowed set.
    return "." in filename and filename.rsplit(".", 1)[1].lower() in ACCEPTED_FILE_TYPES


def _read_upload_as_text(file_bytes: bytes) -> str:
    # Most files are UTF-8, but this fallback avoids breaking on older encodings.
    try:
        return file_bytes.decode("utf-8")
    except UnicodeDecodeError:
        return file_bytes.decode("latin-1")


def _store_uploaded_file(filename: str, file_bytes: bytes) -> str:
    # I keep original name but prefix time so uploads do not overwrite each other.
    safe_filename = secure_filename(filename) or "sequence.txt"
    time_stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    stored_filename = f"{time_stamp}_{safe_filename}"
    (UPLOAD_FOLDER / stored_filename).write_bytes(file_bytes)
    return stored_filename


def _pull_sequence_from_text(raw_text: str) -> str:
    # FASTA headers start with >. I remove headers/comments and keep only sequence letters.
    text_lines = raw_text.splitlines()
    is_fasta = any(line.strip().startswith(">") for line in text_lines)
    if not is_fasta:
        return raw_text

    sequence_only_lines = []
    for raw_line in text_lines:
        line = raw_line.strip()
        if not line or line.startswith(">") or line.startswith(";"):
            continue

        # Some FASTA exports include spaces or numbers; this keeps only letters.
        only_letters = "".join(char for char in line if char.isalpha())
        if only_letters:
            sequence_only_lines.append(only_letters)

    return "".join(sequence_only_lines)


def _collect_user_sequence_input() -> Tuple[str, str]:
    # The user can either type sequence text or upload a file.
    typed_text = request.form.get("sequence", "")
    picked_file = request.files.get("sequence_file")

    if picked_file and picked_file.filename:
        # If a file is given, it has priority over the text box.
        if not _is_allowed_upload(picked_file.filename):
            allowed = ", ".join(sorted(ACCEPTED_FILE_TYPES))
            raise ValueError(f"Unsupported file type. Allowed file extensions: {allowed}.")

        uploaded_bytes = picked_file.read()
        if not uploaded_bytes:
            raise ValueError("The uploaded file is empty. Please upload a file with sequence data.")

        uploaded_text = _read_upload_as_text(uploaded_bytes)
        stored_filename = _store_uploaded_file(picked_file.filename, uploaded_bytes)
        input_source = f"Uploaded file ({stored_filename})"
        return uploaded_text, input_source

    if typed_text.strip():
        # No file was uploaded, so we use direct text input.
        return typed_text, "Direct text input"

    return "", "No input"


@app.route("/", methods=["GET", "POST"])
def index():
    # Defaults keep the form stable on first page load.
    analysis_result = None
    sequence_input_value = ""

    selected_dna_strand = "non-template"
    selected_database_source = "uniprot"

    if request.method == "POST":
        selected_dna_strand = request.form.get("dna_strand", "non-template")
        selected_database_source = request.form.get("database_source", "uniprot")

        try:
            input_text, input_source = _collect_user_sequence_input()
            sequence_input_value = input_text

            # Simple early return when the form is empty.
            if not input_text.strip():
                flash("Provide a sequence by typing text or uploading a file.")
                return render_template(
                    "index.html",
                    result=analysis_result,
                    sequence_input=sequence_input_value,
                    dna_strand=selected_dna_strand,
                    database_source=selected_database_source,
                )

            # If the user gave FASTA text, this strips header lines before analysis.
            cleaned_sequence = _pull_sequence_from_text(input_text)
            analysis_result = analyze_sequence(cleaned_sequence, dna_strand=selected_dna_strand)

            # Database lookup is separate from local analysis, so failures are handled there.
            protein_letters = analysis_result.get("protein", {}).get("one_letter_sequence", "")
            analysis_result["database"] = lookup_protein_matches(
                protein_sequence=protein_letters,
                source=selected_database_source,
            )
            analysis_result["meta"] = {
                "input_source": input_source,
                "dna_strand": selected_dna_strand,
                "database_source": selected_database_source,
            }

        except ValueError as exc:
            flash(str(exc))
        except Exception:
            app.logger.exception("Unexpected failure while processing sequence input.")
            flash("An unexpected error occurred while processing the sequence.")

    return render_template(
        "index.html",
        result=analysis_result,
        sequence_input=sequence_input_value,
        dna_strand=selected_dna_strand,
        database_source=selected_database_source,
    )


if __name__ == "__main__":
    app.run(host="0.0.0.0", port=5000, debug=True)
