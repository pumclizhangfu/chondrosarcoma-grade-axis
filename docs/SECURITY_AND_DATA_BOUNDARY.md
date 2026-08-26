# Public-release security and data boundary

The public package excludes:

- raw CEL, IDAT, FASTQ, BAM, CRAM, H5AD and large expression objects;
- controlled-access human-genetic resources;
- local virtual environments and caches;
- editor correspondence, cover letters and external-review attachments;
- authentication tokens, API keys and private keys;
- machine-specific absolute paths.

The release gate scans text files for common credential patterns, personal absolute paths and prohibited raw-data extensions. The included sample identifiers originate from de-identified public repositories.

