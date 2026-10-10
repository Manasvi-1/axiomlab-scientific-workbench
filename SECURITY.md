# Security

## Intended use

AxiomLab is a local research workbench. The dashboard listens on loopback and is intended for one user. Keep it behind that boundary; it does not provide the authentication or isolation needed for a public, multi-user service.

The scientific toolkit runs local code and external programs. Some upstream tools evaluate expressions or load serialized Python objects. Use trusted inputs, and isolate unfamiliar research material before running it.

## What the checks establish

Source hashes detect changes relative to the recorded inventory. Receipt checks help find inconsistent stored records. Neither protects against an attacker who can rewrite the source, inventory, and database together.

Dependency hashes identify downloaded artifacts. They are not a vulnerability assessment. The upstream snapshots have been preserved with their notices, but the complete scientific codebase has not received a security audit.

## Report a vulnerability

Do not post credentials, private datasets, or an exploitable security issue in a public issue. If GitHub's private vulnerability reporting is enabled for the repository, use **Security → Report a vulnerability**. Otherwise, ask the maintainer for a private reporting channel without disclosing the sensitive details publicly.

For an ordinary reproducible bug that contains no sensitive information, use the issue template.
