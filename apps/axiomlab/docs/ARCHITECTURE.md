# Architecture and verification boundaries

## Components

```mermaid
flowchart TD
  UI["Local dashboard"] --> API["Loopback HTTP API"]
  Agent["External agent or CLI"] --> Runtime["Deadline-controlled runtime"]
  API --> Queue["Bounded run queue"]
  Queue --> Store["SQLite input and policy event"]
  Queue --> Runtime
  Runtime --> Worker["Isolated calculation process"]
  Worker --> Core["Exact engine and scoped checks"]
  Core --> Receipt["Result, checks and limits"]
  Receipt --> Store
  Store --> UI
```

The subprocess isolates calculation lifetime and permits termination; it is not an untrusted-code security sandbox. Only four allowlisted built-in tool names dispatch to code. There is no eval of input strings. All inputs are parsed as rational numbers, bounded arrays and declared provenance graphs.

## Arithmetic

`Q` is a pair of Python `Fraction` components. Addition, multiplication and division operate exactly. CLI/API JSON floats are rejected by the mathematical parser rather than silently coerced. String parsing caps length, decimal exponents and input numerator/denominator bit size.

### Integration

Route A integrates coefficients using exact polynomial moments. Route B samples on rational nodes, solves for interpolatory quadrature weights and combines the evaluated samples. They share the polynomial moment identity and Fraction implementation, so agreement is explicitly not described as complete independence.

### Linear solution

Route A is pivoted Gauss-Jordan elimination. Route B uses determinant expansion and Cramer's rule. Direct substitution checks both components of a supplied candidate. The small system bound keeps the determinant check feasible. Invertibility is required; singularity is not turned into a spurious answer.

### Fitting

Training and check sets are supplied separately. The selected polynomial degree and exact-equality rule are fixed before calculation. Rational normalization prevents `1`, `1.0` and `2/2` from being treated as distinct coordinates. The declared data graph must be acyclic and have disjoint fit/check ancestor closures. A Vandermonde solve uses only training values. Direct evaluation checks every held-out value's real and imaginary parts. The label only establishes finite-point consistency, not generalization or a theorem.

### Root enclosure

For a nonzero real polynomial, exact signs at two endpoints provide an existence certificate by continuity. Rational bisection shrinks the enclosure. A separate power-sum evaluator rechecks endpoint signs and the output interval's width. No uniqueness claim is made.

## Run integrity

The queue event records the request and policy hash. A worker computes the report; the runtime adds source-file hashes, runtime version and elapsed time. SQLite records both the final row and its event in one transaction. Audit checks event links and also reconciles final rows against their events, catching modifications to a materialized result even if the event table is untouched.

This is local consistency protection. It has no trusted external anchor, digital signature or append-only filesystem guarantee. An attacker with full write access can reconstruct the database and its chain. Source hashes identify local Python bytes; they do not authenticate the Python interpreter or operating system.

## Replay

Replay requires the recorded input digest, current policy and application source fingerprint to agree. It re-executes the request and compares semantic report fields. It excludes elapsed time. A modified source version is refused rather than silently compared under a different implementation. Reproducing a report is evidence of reproducibility, not an additional independent mathematical proof.

## Operational scope

This release is a single-user desktop-local service. It binds only to 127.0.0.1, validates Host and Origin, and requires a per-session token for POSTs. It has no multi-user authentication or public-server deployment support. The dashboard uses text nodes for experiment data and bundles no CDN assets. File locking protects a database from two simultaneous server owners. Queued/running work is explicitly marked interrupted after a restart.

## Extension contract

To add a tool: define supported inputs and resource bounds; register fields and the tool function; specify the exact claim; implement checks and refusal paths; disclose shared foundations; add known-answer and destructive tests. Keep scientific result generation separate from acceptance. Do not promote an unavailable reference or skipped check into VERIFIED.

