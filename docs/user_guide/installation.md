# Installation

Phonon Kit requires Python 3.9 through 3.14. Installing it also installs
NumPy, SciPy, ASE, Phonopy, and NetCDF4 for ABINIT PHBST files.

Clone the repository and install into a virtual environment:

```bash
git clone https://github.com/mailhexu/phononkit.git
cd phononkit
python -m venv .venv
. .venv/bin/activate
python -m pip install .
```

PHBST loading and the `phononkit-project` command work with this installation.
See the [`phononkit-project` command reference](../phononkit-project.md) or run `phononkit-project --help`.

Check that the environment can import the installed package. Run this
from outside the checkout so the source tree cannot mask an install failure:

```bash
python -c 'import phononkit; from importlib.metadata import version; print(version("phononkit"))'
```

The command prints the installed release number. Return to the repository
root and follow the [first phonon analysis](getting_started.md). Developers
can follow the [editable install and test instructions](../development.md).
