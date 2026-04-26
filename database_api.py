from __future__ import annotations

import time
from typing import Any, Dict, List

import requests

UNIPROT_ENDPOINT = "https://rest.uniprot.org/uniprotkb/search"
BLAST_RUN_ENDPOINT = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/run"
BLAST_STATUS_ENDPOINT = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/status/{job_id}"
BLAST_IDS_ENDPOINT = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/result/{job_id}/ids"


def _as_int(value: Any, fallback: int) -> int:
    # I use this tiny helper so bad inputs do not crash lookup settings.
    try:
        return int(value)
    except (TypeError, ValueError):
        return fallback


def lookup_protein_matches(
    protein_sequence: str,
    source: str = "uniprot",
    max_results: int = 3,
    timeout: int = 8,
) -> Dict[str, Any]:
    # I clean the sequence first so only amino-acid letters are sent to APIs.
    clean_protein_sequence = "".join(char for char in protein_sequence.upper() if char.isalpha())
    chosen_source = str(source or "uniprot").strip().lower()
    if chosen_source not in {"uniprot", "blast"}:
        chosen_source = "uniprot"

    safe_max_results = max(1, min(_as_int(max_results, 3), 10))
    safe_timeout = max(3, _as_int(timeout, 8))

    if len(clean_protein_sequence) < 4:
        # Very short proteins produce noisy matches, so we skip politely.
        return {
            "status": "skipped",
            "source": "None",
            "message": "Protein lookup was skipped because the protein sequence is too short.",
            "explanation": (
                "External databases work best with longer protein sequences, so at least "
                "four residues are required before searching."
            ),
            "matches": [],
        }

    try:
        # I keep the source switch explicit so behavior is easy to follow.
        if chosen_source == "blast":
            return _lookup_with_ebi_blast(
                protein_sequence=clean_protein_sequence,
                max_results=safe_max_results,
                timeout=safe_timeout,
            )
        return _lookup_with_uniprot(
            protein_sequence=clean_protein_sequence,
            max_results=safe_max_results,
            timeout=safe_timeout,
        )
    except requests.RequestException as exc:
        return {
            "status": "error",
            "source": "External API",
            "message": "Could not reach the external protein database service.",
            "explanation": (
                "The analyzer completed all local biology steps, but the live database request "
                f"failed: {exc}."
            ),
            "matches": [],
        }
    except Exception as exc:
        return {
            "status": "error",
            "source": "External API",
            "message": "An unexpected database lookup error occurred.",
            "explanation": (
                "The local analysis succeeded, but an unexpected error happened during "
                f"database lookup: {exc}."
            ),
            "matches": [],
        }


def _lookup_with_uniprot(
    protein_sequence: str,
    max_results: int,
    timeout: int,
) -> Dict[str, Any]:
    # UniProt supports direct sequence query through this payload.
    query_params = {
        "query": f"sequence:{protein_sequence}",
        "fields": "accession,protein_name,organism_name,cc_function",
        "size": max_results,
        "format": "json",
    }

    http_response = requests.get(
        UNIPROT_ENDPOINT,
        params=query_params,
        headers={"Accept": "application/json"},
        timeout=timeout,
    )
    http_response.raise_for_status()
    response_data = http_response.json()

    matches = [_format_uniprot_record(item) for item in response_data.get("results", [])]

    if not matches:
        return {
            "status": "empty",
            "source": "UniProt",
            "message": "No UniProt matches were found for this generated protein.",
            "explanation": (
                "The protein sequence was searched against UniProt, but no close sequence "
                "record was returned in the top results."
            ),
            "matches": [],
        }

    return {
        "status": "ok",
        "source": "UniProt",
        "message": f"Found {len(matches)} UniProt match(es).",
        "explanation": (
            "The analyzer searched UniProt with the generated protein sequence and returned "
            "the top records with name, organism, and annotated function."
        ),
        "matches": matches,
    }


def _lookup_with_ebi_blast(
    protein_sequence: str,
    max_results: int,
    timeout: int,
) -> Dict[str, Any]:
    # EBI BLAST expects form data for job submission.
    request_body = {
        "email": "student-project@example.com",
        "program": "blastp",
        "database": "uniprotkb",
        "sequence": protein_sequence,
        "stype": "protein",
    }

    # Step 1: submit BLAST job.
    run_http_response = requests.post(BLAST_RUN_ENDPOINT, data=request_body, timeout=timeout)
    run_http_response.raise_for_status()
    job_id = run_http_response.text.strip()

    if not job_id:
        return {
            "status": "error",
            "source": "BLAST (EBI)",
            "message": "BLAST job submission failed.",
            "explanation": "The BLAST service did not return a job ID.",
            "matches": [],
        }

    # Step 2: wait until BLAST marks job as finished/error.
    blast_status = _poll_blast_status(job_id=job_id, timeout=timeout)
    if blast_status != "FINISHED":
        return {
            "status": "error",
            "source": "BLAST (EBI)",
            "message": "BLAST search did not complete successfully.",
            "explanation": (
                f"BLAST job {job_id} ended with status {blast_status}. "
                "Try UniProt search or run BLAST again later."
            ),
            "matches": [],
        }

    # Step 3: collect top hit IDs.
    ids_http_response = requests.get(BLAST_IDS_ENDPOINT.format(job_id=job_id), timeout=timeout)
    ids_http_response.raise_for_status()

    top_hit_ids = []
    for line in ids_http_response.text.splitlines():
        token = line.strip().split()[0] if line.strip() else ""
        if token:
            top_hit_ids.append(token)

    top_hit_ids = top_hit_ids[:max_results]

    if not top_hit_ids:
        return {
            "status": "empty",
            "source": "BLAST (EBI)",
            "message": "BLAST completed, but no significant hits were returned.",
            "explanation": (
                "The query protein was submitted to BLAST against UniProtKB, but no hit "
                "identifiers were produced in the returned summary."
            ),
            "matches": [],
        }

    matches = [
        {
            "accession": hit_id,
            "protein_name": "BLAST top hit",
            "organism": "See linked record",
            "function": "Retrieved from BLAST hit list against UniProtKB.",
            "url": f"https://www.uniprot.org/uniprotkb/{hit_id}",
        }
        for hit_id in top_hit_ids
    ]

    return {
        "status": "ok",
        "source": "BLAST (EBI)",
        "message": f"BLAST returned {len(matches)} top hit(s).",
        "explanation": (
            f"The protein was submitted to EBI BLAST (job ID: {job_id}) and the top hit "
            "identifiers were collected from the completed run."
        ),
        "matches": matches,
    }


def _poll_blast_status(job_id: str, timeout: int) -> str:
    # I give BLAST a bit more time because remote jobs can be slow.
    stop_waiting_at = time.time() + max(18, timeout * 3)

    while time.time() < stop_waiting_at:
        status_http_response = requests.get(
            BLAST_STATUS_ENDPOINT.format(job_id=job_id),
            timeout=timeout,
        )
        status_http_response.raise_for_status()
        status_text = status_http_response.text.strip().upper()

        if status_text in {"FINISHED", "ERROR", "FAILURE", "NOT_FOUND"}:
            return status_text

        time.sleep(1.5)

    return "TIMEOUT"


def _format_uniprot_record(record: Dict[str, Any]) -> Dict[str, str]:
    accession_id = record.get("primaryAccession", "N/A")
    protein_name = _extract_protein_name(record)
    organism_name = record.get("organism", {}).get("scientificName", "Unknown organism")
    function_text = _extract_function_annotation(record)

    return {
        "accession": accession_id,
        "protein_name": protein_name,
        "organism": organism_name,
        "function": function_text,
        "url": f"https://www.uniprot.org/uniprotkb/{accession_id}",
    }


def _extract_protein_name(record: Dict[str, Any]) -> str:
    description_block = record.get("proteinDescription", {})
    recommended_name = description_block.get("recommendedName", {})
    full_name_block = recommended_name.get("fullName", {})
    preferred_name = full_name_block.get("value")

    if preferred_name:
        return preferred_name

    # Some records only have submission names, so this fallback helps.
    submission_names = description_block.get("submissionNames", [])
    if submission_names:
        submitted_value = submission_names[0].get("fullName", {}).get("value")
        if submitted_value:
            return submitted_value

    return "Unnamed protein"


def _extract_function_annotation(record: Dict[str, Any]) -> str:
    # UniProt comments can be large, so we only pick FUNCTION text when present.
    comment_blocks: List[Dict[str, Any]] = record.get("comments", [])
    for comment_block in comment_blocks:
        if comment_block.get("commentType") == "FUNCTION":
            function_texts = comment_block.get("texts", [])
            if function_texts and function_texts[0].get("value"):
                return function_texts[0]["value"]

    return "Function annotation not available in returned fields."
