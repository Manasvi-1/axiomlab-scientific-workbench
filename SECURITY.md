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

## Application controls in 0.4.0

The HTTP listener caps active connection threads at 16 and admitted runs at 32. Queued calculations and synchronous replays share one execution permit, so replay cannot bypass the worker limit. Saturated connections receive 503; a busy replay receives 429 with `Retry-After: 1`. A 10-second socket inactivity timeout and per-calculation deadlines bound common stalls. These limits are per server process, not per operating-system user.

POST bodies must be JSON with one decimal Content-Length, one session token and an allowed Host/Origin. Ambiguous headers, transfer encoding and cross-site browser requests are rejected. Run input is capped at 64 KiB; receipt replay allows 1 MiB while its embedded calculation still obeys the run limit. Duplicate keys, overflowed numbers, excessive nesting and excessive JSON node counts are refused. Command-line files are bounded before decoding.

The dashboard loads scripts and styles from an explicit two-file allowlist. Its Content Security Policy excludes inline scripts, inline styles, plugins, framing, external connections and form submission. Browser tests attempt an inline script injection and require it to be blocked. API tests cover request smuggling ambiguity, admission recovery, cross-site requests, large receipts and invalid tool inputs.

The session token is anti-CSRF protection, not a credential against another process running as the same user. The OS account, local files and upstream executable toolkit are outside this API's isolation boundary. No complete security audit or resistance to a hostile local administrator is claimed.

## Optional HDF5 importer (0.5.0)

Only the local CLI parses HDF5; the HTTP API accepts bounded JSON. A required expected SHA-256 is compared before opening the HDF5 bytes. The adapter limits input to 8 MiB, validates accessed dataset shapes and metadata, and refuses soft/external links, virtual datasets, external raw storage and custom filters. It reads a fixed sample window and requires complete quality coverage. Output creation is exclusive and does not overwrite an existing file.

These controls do not sandbox the native h5py/HDF5 decoder. Use trusted source files and a known expected digest, not attacker-supplied arbitrary HDF5. Optional dependencies have a separate hash-pinned CI environment. A self-declared source URL/hash is not authentication; only the exact bundled reference payload receives the pinned-reference label.

The dashboard forwards the original request JSON text to the API so duplicate-key rejection also applies to pasted and loaded requests.

## Worker containment (0.6.0)

Built-in child workers receive a system-setting environment allowlist, excluding parent service credentials. POSIX workers apply resource bounds; all platforms have deadlines. These controls are not a malicious-code sandbox or filesystem/network isolation. Experiment manifests select only registered built-ins. Resume reproduces cached semantic results before they authorize downstream stages. CLI checkpoint paths and the local workspace remain user-controlled trust boundaries.
