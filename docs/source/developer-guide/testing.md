# Testing and CI

## Testing

The suite lives in `tests/` and has three layers:

`tests/unit/`
: Catch2 unit tests for the shared library. They link `cneta_core` directly
  and cover the state encoding, the rate and transition matrices, and the
  tree helpers. Built only with `-DCNETA_BUILD_TESTING=ON`.

`tests/e2e/`
: pytest tests that run the compiled programs on a small simulated dataset,
  checking output files, error handling, and reproducibility. Includes smoke
  tests that execute the `run-*.sh` scripts as a user would.

`tests/build_system/`
: pytest tests that configure and compile the project from scratch and check
  `build.sh`'s argument handling.

To run everything, from the top of the repository with the `cneta-build`
environment active (it includes pytest; see
[Installation](../installation/index.md)):

```bash
conda activate cneta-build
OMP_NUM_THREADS=1 pytest tests -m "not build"   # end-to-end and run-script tests
pytest tests -m build                            # build-system tests
cmake -S code -B code/build -DCNETA_BUILD_TESTING=ON
cmake --build code/build -j 4
ctest --test-dir code/build --output-on-failure  # C++ unit tests
```

Without conda, install pytest with `pip install -r tests/requirements.txt`.

`OMP_NUM_THREADS=1` keeps timings comparable and a failure easy to repeat by
hand. `cnetml` parallelises its tree search with OpenMP, but the result does
not depend on the thread count; `test_cnetml.py` checks that.

The regression anchor is `cnetml --mode 2`, which scores a supplied tree with
no RNG and no search and so is reproducible to the digit. Reference values
live in `tests/data/expected.json`. A change there means the likelihood
calculation changed — which is exactly what needs watching during the
`libcneta` refactor.

[Writing a unit test](writing-tests.md) is the walkthrough for adding one of
your own.

`tests/README.md` has the full detail, including what is *not* covered yet and
a list of known failures the suite records but does not fail on.

## Continuous integration

Workflows live in `.github/workflows/`. Currently:

`docs.yml`
: builds the documentation on every pull request into `main`, and
  publishes to GitHub Pages when a pull request is merged.

`ci.yml`
: builds the project and runs the unit and end-to-end tests on
  `ubuntu-latest` and `macos-latest`.

`release-tag.yml`
: runs when a tag starting with `v` is pushed and checks that the tag is
  `v` plus the number in `VERSION` (see [Versions and releases](releases.md)).

`docs.yml` and `ci.yml` run on pull requests into `main` and on pushes to `main` — not on every
pushed commit, so work-in-progress on a branch with no open pull request
costs nothing. Both can also be triggered by hand from the Actions tab
(`workflow_dispatch`).

TODO: container workflow.
