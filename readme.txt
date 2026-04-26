============================================================
CSC 442 — PROJECT 2
DNA & RNA SEQUENCE ANALYZER
============================================================

Author: Ayinachiso Nweze
Level: 400
Session: 2025/2026
Semester: Omega Semester

============================================================
PROJECT OVERVIEW
============================================================

This project is a web-based application designed to analyze DNA and RNA sequences and simulate the core processes of molecular biology.

The system accepts a nucleotide sequence and processes it through the following stages:
1. Sequence Detection
2. Transcription
3. Translation
4. Amino Acid Formation
5. Protein Characterization

The application also connects to an external biological database to find real-world matches for the generated protein.

The system is designed to be user-friendly and includes clear explanations at every stage so that even non-biologists can understand the results.

============================================================
PROJECT STRUCTURE
============================================================

project2/
│
├── app.py                  (Flask application)
├── sequence_logic.py       (Core biological logic)
├── database_api.py         (External API integration)
├── templates/
│   └── index.html         (Main web interface)
├── static/
│   └── uploads/           (Uploaded sequence files)
├── requirements.txt
├── Procfile
└── README.txt

============================================================
FEATURES IMPLEMENTED
============================================================

✔ Sequence input (text, file upload, drag & drop)
✔ Automatic DNA/RNA detection
✔ Invalid sequence detection
✔ DNA strand selection (template / non-template)
✔ Transcription (DNA → mRNA)
✔ Translation (mRNA → amino acids)
✔ Codon-to-amino acid mapping
✔ Polypeptide chain display
✔ Protein characterization
✔ External database lookup (UniProt / BLAST)
✔ Plain-English explanations for all steps
✔ Clean and interactive web interface

============================================================
1. SEQUENCE INPUT
============================================================

The system accepts sequence input in three ways:

1. Direct Input:
   - User types or pastes sequence into a text area

2. File Upload:
   - Accepts .txt or .fasta files

3. Drag and Drop:
   - User drags file into the interface

============================================================
2. SEQUENCE TYPE DETECTION
============================================================

The system automatically determines whether the input is:

- DNA (contains A, T, C, G)
- RNA (contains A, U, C, G)
- Invalid (contains unsupported characters)

Detection Logic:
- DNA: Only A, T, C, G present
- RNA: Only A, U, C, G present
- Invalid: Any other character

Explanation Provided:
The system explains how it identified the sequence type in simple terms.

============================================================
3. DNA STRAND TYPE
============================================================

If the sequence is DNA, the user selects:

- Non-template strand (coding strand)
- Template strand (antisense strand)

This selection determines how transcription is performed.

NOTE:
This option is hidden if the input is RNA.

============================================================
4. TRANSCRIPTION
============================================================

Transcription converts DNA into mRNA.

Rules:
- Non-template DNA → Replace T with U
- Template DNA → Complement + replace with RNA bases

Example:
DNA: ATCG
mRNA: AUCG

The system displays:
- Original DNA sequence
- Resulting mRNA sequence
- Explanation of the process

============================================================
5. TRANSLATION
============================================================

Translation converts mRNA into amino acids.

Process:
- mRNA is split into codons (groups of 3 bases)
- Each codon maps to an amino acid

Example:
AUG → Methionine (Start codon)

The system displays:
- Each codon
- Corresponding amino acid

Start and stop codons are handled correctly.

============================================================
6. AMINO ACIDS (POLYPEPTIDE CHAIN)
============================================================

The system builds a chain of amino acids.

For each amino acid:
- Full name is displayed
- Abbreviation is shown

Example:
Methionine (Met)

Explanation Provided:
- What amino acids are
- What a polypeptide chain is
- Their role in protein formation

============================================================
7. PROTEIN CHARACTERIZATION
============================================================

The system combines amino acids into a protein.

Features:
- Displays final protein sequence
- Describes its composition and structure

============================================================
8. DATABASE INTEGRATION
============================================================

The system connects to an external biological database.

Supported APIs:
- UniProt
- BLAST

Functionality:
- Searches for similar protein sequences
- Displays:
  • Protein name
  • Source organism
  • Protein function

Explanation Provided:
- What the database results mean
- How the match relates to the generated protein

============================================================
EXPLANATION REQUIREMENT (CRITICAL)
============================================================

For each stage, the system provides:

✔ What the process is
✔ How it was applied to the user's sequence

Stages Covered:
- Detection
- Transcription
- Translation
- Amino Acids
- Protein

All explanations are written in plain English.

============================================================
MARKING SCHEME COVERAGE
============================================================

Sequence Input              ✔ Completed
Sequence Detection          ✔ Completed
Transcription               ✔ Completed
Translation                 ✔ Completed
Amino Acids                 ✔ Completed
Protein & Database Lookup   ✔ Completed
Overall Quality             ✔ Clean and functional

============================================================
HOSTING
============================================================

The application is deployed online using a free hosting platform.

Recommended Platforms:
- Render
- Railway

Deployment Steps:
1. Push project to GitHub
2. Connect to hosting platform
3. Add requirements.txt
4. Add Procfile
5. Deploy application
6. Access via public URL

Example Procfile:
web: python app.py

============================================================
CONCLUSION
============================================================

This project demonstrates:

- Biological data processing using Python
- String manipulation and algorithm design
- Web application development using Flask
- Integration with external APIs
- User-focused design with clear explanations

The system is fully functional and satisfies all assignment requirements.

============================================================
END OF DOCUMENT
============================================================