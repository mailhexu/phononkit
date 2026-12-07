# Development and Publishing

Run commands from the repository root in an activated virtual environment.
For setup, see [Installation](user_guide/installation.md).

```bash
python -m pip install -e '.[dev,phbst]'
python -m pytest tests/
```

The `dev` extra includes pytest, pytest-cov, Pyright, and Sphinx. For static
type checking, run `pyright phononkit/`. If Ruff is installed separately,
run `ruff check phononkit/`.

Implementation lives in [`phononkit/`](../phononkit/), tests in [`tests/`](../tests/),
and runnable scripts in [`examples/`](../examples/). See the [API reference](api/index.md)
for the public interfaces and the [worked examples](user_guide/examples.md) for user workflows.

## Publishing to PyPI

From the repository root, run `sh upload_to_pip.sh`. The script uses `uv`
to build fresh distributions and `uvx` to run Twine 7 or newer. It uploads
using the `pypi` repository configured in `~/.pypirc`.
