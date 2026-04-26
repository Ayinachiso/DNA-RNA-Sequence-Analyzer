(function () {
    // Grab all the UI pieces we need once.
    const sequenceBox = document.getElementById("sequence");
    const dnaOptionBlock = document.getElementById("dna-options");
    const liveTypeBadge = document.getElementById("detected-type");
    const uploadDropZone = document.getElementById("drop-zone");
    const uploadInput = document.getElementById("sequence_file");
    const pickFileButton = document.getElementById("file-trigger");
    const pickedFileLabel = document.getElementById("file-name");
    const allowedExtensions = ["txt", "fasta", "fa", "fna"];

    if (
        !sequenceBox
        || !dnaOptionBlock
        || !liveTypeBadge
        || !uploadDropZone
        || !uploadInput
        || !pickFileButton
        || !pickedFileLabel
    ) {
        return;
    }

    function guessSequenceType(rawValue) {
        // I normalize text first so spaces and line breaks do not affect detection.
        const cleanText = String(rawValue || "").toUpperCase().replace(/\s+/g, "");
        if (!cleanText) {
            return "EMPTY";
        }

        if (/[^ATUCG]/.test(cleanText)) {
            return "INVALID";
        }

        const containsT = cleanText.includes("T");
        const containsU = cleanText.includes("U");

        if (containsT && containsU) {
            return "INVALID";
        }

        if (containsU) {
            return "RNA";
        }

        return "DNA";
    }

    function refreshLiveTypeState() {
        // This updates the small live badge under the form button.
        const guessedType = guessSequenceType(sequenceBox.value);

        if (guessedType === "EMPTY") {
            liveTypeBadge.textContent = "Waiting for input";
            liveTypeBadge.classList.remove("invalid");
            dnaOptionBlock.classList.remove("hidden");
            return;
        }

        if (guessedType === "INVALID") {
            liveTypeBadge.textContent = "Invalid sequence";
            liveTypeBadge.classList.add("invalid");
            dnaOptionBlock.classList.remove("hidden");
            return;
        }

        liveTypeBadge.textContent = guessedType;
        liveTypeBadge.classList.remove("invalid");

        // DNA strand options only matter when sequence type is DNA.
        if (guessedType === "RNA") {
            dnaOptionBlock.classList.add("hidden");
        } else {
            dnaOptionBlock.classList.remove("hidden");
        }
    }

    function readFileIntoSequenceBox(chosenFile) {
        // Reading file content into textarea gives users instant feedback before submit.
        if (!chosenFile) {
            return;
        }

        const reader = new FileReader();
        reader.onload = function () {
            sequenceBox.value = String(reader.result || "");
            refreshLiveTypeState();
        };
        reader.readAsText(chosenFile);
        pickedFileLabel.textContent = chosenFile.name;
    }

    function isAllowedFileType(chosenFile) {
        if (!chosenFile || !chosenFile.name || !chosenFile.name.includes(".")) {
            return false;
        }

        const extension = chosenFile.name.split(".").pop().toLowerCase();
        return allowedExtensions.includes(extension);
    }

    function handlePickedFiles(fileList) {
        if (!fileList || !fileList.length) {
            return;
        }

        const firstFile = fileList[0];

        if (!isAllowedFileType(firstFile)) {
            pickedFileLabel.textContent = "That file type is not allowed. Use .txt, .fasta, .fa, or .fna";
            return;
        }

        // This keeps drag/drop in sync with the real file input used on submit.
        if (window.DataTransfer) {
            const transfer = new DataTransfer();
            transfer.items.add(firstFile);
            uploadInput.files = transfer.files;
        }

        readFileIntoSequenceBox(firstFile);
    }

    pickFileButton.addEventListener("click", function () {
        uploadInput.click();
    });

    uploadInput.addEventListener("change", function () {
        handlePickedFiles(uploadInput.files);
    });

    uploadDropZone.addEventListener("dragover", function (event) {
        event.preventDefault();
        uploadDropZone.classList.add("drag-active");
    });

    uploadDropZone.addEventListener("dragleave", function () {
        uploadDropZone.classList.remove("drag-active");
    });

    uploadDropZone.addEventListener("drop", function (event) {
        event.preventDefault();
        uploadDropZone.classList.remove("drag-active");
        handlePickedFiles(event.dataTransfer.files);
    });

    uploadDropZone.addEventListener("keydown", function (event) {
        if (event.key === "Enter" || event.key === " ") {
            event.preventDefault();
            uploadInput.click();
        }
    });

    sequenceBox.addEventListener("input", refreshLiveTypeState);

    refreshLiveTypeState();
})();
