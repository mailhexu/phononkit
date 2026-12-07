# Installation

Phonon Kit requires Python 3.9 through 3.14. Installing it also installs
NumPy, SciPy, ASE, and Phonopy.

Clone the repository and install into a virtual environment:

```bash
git clone https://github.com/mailhexu/phononkit.git
cd phononkit
python -m venv .venv
. .venv/bin/activate
python -m pip install .
```

For ABINIT PHBST files, use `python -m pip install '.[phbst]'` instead of
the last command. The extra installs the NetCDF reader. If you already
installed the package, run that command in the same environment to add it.
The installed `phononkit-project` command uses this extra; run
`phononkit-project --help` to see its options.

Check that the environment can import the installed package. Run this
from outside the checkout so the source tree cannot mask an install failure:

```bash
python -c 'import phononkit; from importlib.metadata import version; print(version("phononkit"))'
```

The command prints the installed release number. Return to the repository
root and follow the [first phonon analysis](getting_started.md). Developers
can follow the [editable install and test instructions](../development.md).
