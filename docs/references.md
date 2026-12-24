# Literature and References

[`references.bib`](../references.bib) holds the verified bibliography for
`main.tex` and `SM.tex`.

## Verification Protocol

1. Verify authors, title, journal, volume, page/article number, year, DOI, and
   arXiv identifier directly against CrossRef, arXiv API, or publisher records.
2. Inspect the full text of open-access PDFs to confirm the paper supports the
   exact claim at each citation site.
3. Never substitute a different paper, thesis, or webpage for a paywalled
   original. Keep the original citation with CrossRef-verified metadata and
   record `unavailable_paywalled` honestly in `local_reference_pdfs/cache-manifest.tsv`.

## Local PDF Cache

`local_reference_pdfs/` is excluded from Git:

| Path | Contents |
|---|---|
| `local_reference_pdfs/manuscript/<key>.pdf` | Verified PDFs for active citations in `main.tex` and `SM.tex` |
| `local_reference_pdfs/candidates/` | Candidate papers evaluated during drafting |
| `local_reference_pdfs/context/` | Writing-style models and background context (e.g., `2410.18854.pdf`) |
| `local_reference_pdfs/cache-manifest.tsv` | Citation key, status, local path, URL, SHA-256, and claim notes |
