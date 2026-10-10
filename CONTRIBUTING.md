# Contributing

Useful contributions make a calculation easier to reproduce, a failure easier to understand, or a result easier to verify.

## Report a problem

Include the component, exact command, a small input, and the result you expected. Attach the relevant part of the test log and the output of `python3 workbench.py doctor`. Remove credentials and private research data first.

For a numerical issue, explain the reference result and the comparison being made: exact equality, a numerical tolerance, or statistical uncertainty. A missing dependency and a failed calculation need different fixes.

## Make a change

Keep changes focused. Add a regression test when it demonstrates a real failure or verifies new behavior, then run:

```sh
python3 -m unittest discover -s tests -v
python3 scripts/release_check.py
(cd apps/axiomlab && python3 -m unittest discover -s tests -v)
```

Run the affected scientific batteries as well. In the pull request, explain the problem, the change, and the evidence that it works. Include any checks that remain blocked.

## Work with upstream source

The `vendor/` directories are pinned snapshots. Keep their source and license notices intact. An upstream update needs a new commit reference, an inventory generated from that published tree, a review of license changes, and fresh results for the affected packages.

Prefer changes in the application or distribution tooling where they belong. If an upstream fix is necessary, preserve a readable patch, identify the original commit, and document the change. Follow that component's contribution rules and license.

Do not replace a failed check with a success flag or use invented data to satisfy a research-data requirement. Any performance or correctness comparison should state the versions, inputs, environment, and limits of the result.

Keep virtual environments, databases, model keys, credentials, and personal datasets out of commits. See [SECURITY.md](SECURITY.md) for the execution boundaries.
