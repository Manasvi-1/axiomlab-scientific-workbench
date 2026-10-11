# Independently retained audit checkpoints

AxiomLab records an ordered hash-linked event chain in its local SQLite database.
The built-in `audit` command checks hash continuity, embedded content digests,
run transitions and event sequence continuity to detect inconsistent history.
It detects accidental damage and partial manipulation,
but **cannot detect a coordinated rewrite of all database events and hashes**.
An externally retained checkpoint adds a comparison against a previously
observed chain head, assuming the checkpoint is protected separately.

## Record a checkpoint

After creating at least one run, from `apps/axiomlab` run:

```sh
python -m axiomlab anchor --db axiomlab-data.sqlite3 --out checkpoint-2026-10-11.json
```

Copy the JSON checkpoint to a separately access-controlled system or offline
medium. It should not live only beside the database, in the same backup, or in
the same write domain. The command **refuses to overwrite** an existing file.

## Verify later

```sh
python -m axiomlab verify-anchor --db axiomlab-data.sqlite3 --anchor checkpoint-2026-10-11.json
```

The command checks the full current event chain and the archived head at its
original sequence number. New runs after the checkpoint are allowed. A
rewritten or truncated anchored prefix produces a nonzero exit code.

The checkpoint format is `axiomlab-audit-anchor-v1`: it contains the event
sequence, SHA-256 head, creation time and a limitation statement.

## Threat-model boundaries

- This is **not a digital signature**, trusted timestamp, transparency service
  or proof that calculations are scientifically correct.
- If an adversary can modify both the database and the checkpoint, they can
  create a matching counterfeit history.
- A checkpoint proves only consistency with the retained prior local state,
  not that the state was legitimate when recorded.
- Store, rotate and back up checkpoints under independent controls. Reverify
  at recovery time, and treat a mismatch as an investigation trigger.
- Creation and verification reserve SQLite's writer slot with `BEGIN IMMEDIATE`
  while auditing the chain. Cooperating SQLite writers are blocked until the
  operation completes. This does not prevent a privileged process from replacing
  the database file or altering the separately retained checkpoint.
