# Contributing to BioKt

Written for: anyone who wants to fix a bug, add a predictor, or improve the documentation.

## Before you start

- Read [docs/getting-started.md](docs/getting-started.md) and make sure the tests pass on your machine.
- Read [docs/architecture.md](docs/architecture.md) to find the right package.
- Read the status of any predictor you change in [docs/models.md](docs/models.md). A change to a model needs its
  evidence updated too.

## What to send

- **Bug fixes** with a failing test that the fix makes pass.
- **New predictors** with: a short KDoc (input, output scale, training data, status), a parity test if the model
  was ported from Python, and a benchmark with a baseline. A predictor without a baseline will not be merged as
  "validated".
- **Documentation** that matches the code. If you find a claim in the docs that the code does not support, report
  it, even if you cannot fix it.
- **Negative results** are welcome. A benchmark that shows a method does not work is useful to the next student.

## What not to send

- Datasets, model weights over 1 MB, generated results, figures or logs. Describe how to obtain or regenerate them
  in the benchmark's README instead.
- Credentials, API keys, or personal paths (for example `C:\Users\<name>\...`). Use environment variables or
  relative paths.
- Changes that remove a warning from an experimental model without new evidence.

## Workflow

1. Fork the repository and create a branch: `git checkout -b fix/short-description`.
2. Make the change and run `sh ./gradlew test` in the `biokt` folder (`gradlew.bat test` on Windows).
3. For Python scripts, run the script's documented command on the small fixture, if it has one.
4. Commit with a message that says what changed and why. Keep one logical change per commit.
5. Open a pull request. Describe the change, the evidence (test output or benchmark table), and any data the reviewer
   needs to reproduce it.

## Code style

- Kotlin: follow the existing style in the package you change. Keep public functions documented with KDoc.
- Python: standard library and the packages in `requirements.txt`. Put the usage in the script's docstring.
- Keep test fixtures under about 50 KB.
- Use relative paths or environment variables. Do not hard-code a machine's paths.

## Scientific claims

Any claim about accuracy, performance or biological meaning must cite its evidence: a test, a benchmark table
with a baseline, or a published paper. Do not describe a heuristic as a prediction or a model as validated without
an independent test.

## Licence

By contributing you agree that your contribution is released under the MIT licence in [LICENSE](LICENSE).
