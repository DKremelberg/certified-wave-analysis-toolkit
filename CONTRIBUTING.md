# Contributing

Report a reproducible mathematical or software issue with a minimal exact input, the software version, actual output and expected behavior. Please do not post sensitive datasets, credentials or unpublished manuscripts in public issues.

For a change to the certificate algorithm, include the mathematical inequality or identity establishing the bound, tests against an independent exact or rigorously enclosed solution, and negative tests that exercise new input or certificate checks. A match with a saved numerical output alone is insufficient. Distinguish changes that tighten an enclosure from changes that alter the problem being certified.

Run `python -m unittest discover -s tests -v` in an installed development environment. Do not bypass the explicit validation conditions. Keep dependencies minimal and document supported problem classes, numerical conventions and limits. Clearly acknowledge any third-party code, data or substantial AI assistance.
