# template/

`reference-submission.docx` is a **style skeleton, not the paper.** Opening it shows
placeholder words — "Title", "Heading 1", "Abstract" — and that is correct: pandoc reads
only the *style definitions* from this file and applies them to the real content.

It encodes the submission formatting:

- Times New Roman 12 pt, double-spaced body
- US Letter, 1 inch margins
- Black headings (pandoc's default ships them blue)
- Single-spaced abstract, tables and captions
- Centered page number in the footer

The paper itself is built to `../build/GenAI-Augmented-Rare-Variant-Classification.docx`.

To change the look of the paper, edit the styles here, then `bash ../build.sh docx`.
